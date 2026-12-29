// Optional Vulkan integration test. Build this file with src/gpu/*.cpp,
// Volk and the usual headless flags. Emit the small test shader with
//   ./triangle_scene --shader > probe.slang
//   slangc probe.slang -entry probe -stage compute -target spirv -fvk-use-entrypoint-name -o probe.spv
//   ./triangle_scene probe.spv [device name substring]
#include "gpu/triangle_scene.h"
#include <array>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>

namespace {
using namespace tl;
#define CHECK(test) do { if(!(test)){ std::fprintf(stderr,"FAIL line %d, %s\n",__LINE__,#test); std::abort(); } } while(0)
uint32_t allocations(Gpu& gpu){
    VmaTotalStatistics usage{};
    vmaCalculateStatistics(gpu.allocator,&usage);
    return usage.total.statistics.allocationCount;
}
constexpr auto shader=R"slang(
[[vk::binding(0,0)]] RaytracingAccelerationStructure scene;
[[vk::binding(1,0)]] RWStructuredBuffer<float> result;
[shader("compute")]
[numthreads(3,1,1)]
void probe(uint3 id : SV_DispatchThreadID){
    RayDesc ray;
    ray.Origin=float3(id.x==1 ? 2.0 : 0.0,0.0,id.x==2 ? 4.0 : 0.0);
    ray.Direction=float3(0,0,id.x==2 ? -1.0 : 1.0);
    ray.TMin=0.0;
    ray.TMax=8.0;
    RayQuery<RAY_FLAG_FORCE_OPAQUE> query;
    query.TraceRayInline(scene,RAY_FLAG_NONE,0xff,ray);
    while(query.Proceed()){}
    if(query.CommittedStatus()==COMMITTED_TRIANGLE_HIT)
        result[id.x]=query.CommittedRayT()+10*query.CommittedPrimitiveIndex();
    else result[id.x]=-1;
}
)slang";

void test(Gpu& gpu,const char* path){
    TriangleScene scene;
    const auto initial=allocations(gpu);
    std::array<V3,6> vertices{{{5,-1,1},{7,-1,1},{6,1,1},{-1,-1,1},{1,-1,1},{0,1,1}}};
    const std::array<uint32_t,6> indices{0,1,2,3,4,5};
    CHECK(!scene.ready() && !scene.writeDescriptor(VK_NULL_HANDLE,0));
    CHECK(!scene.build(gpu,vertices,{}));
    CHECK(!scene.build(gpu,vertices,std::span(indices).first(4)));
    CHECK(!scene.build(gpu,std::span(vertices).first(4),indices));
    CHECK(!scene.build(gpu,vertices,indices,1));
    auto invalid=vertices;
    invalid[4].z=std::numeric_limits<float>::infinity();
    CHECK(!scene.build(gpu,invalid,indices));
    CHECK(scene.build(gpu,vertices,indices) && scene.ready());
    CHECK(allocations(gpu)==initial+2); // two levels, both temporary buffers released
    const auto original=scene.handle();
    CHECK(!scene.build(gpu,vertices,indices,scene.residentBytes()) && scene.handle()==original);

    constexpr auto acceleration=VK_DESCRIPTOR_TYPE_ACCELERATION_STRUCTURE_KHR;
    constexpr auto storage=VK_DESCRIPTOR_TYPE_STORAGE_BUFFER;
    auto pool=gpu.createPool(1,{{acceleration,1},{storage,1}});
    auto layout=gpu.createSetLayout({{0,acceleration,1,VK_SHADER_STAGE_COMPUTE_BIT,nullptr},
                                     {1,storage,1,VK_SHADER_STAGE_COMPUTE_BIT,nullptr}});
    CHECK(pool && layout);
    auto set=gpu.allocSet(pool,layout);
    CHECK(set);
    auto result=gpu.createBuffer(3*sizeof(float),VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,VMA_MEMORY_USAGE_GPU_TO_CPU,true);
    CHECK(result.handle && result.mapped);
    VkDescriptorBufferInfo data{result.handle,0,result.size};
    VkWriteDescriptorSet write{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET};
    write.dstSet=set;
    write.dstBinding=1;
    write.descriptorCount=1;
    write.descriptorType=storage;
    write.pBufferInfo=&data;
    vkUpdateDescriptorSets(gpu.device,1,&write,0,nullptr);
    std::ifstream file(path,std::ios::binary|std::ios::ate);
    const auto bytes=file.tellg();
    CHECK(file && bytes>0 && bytes%4==0);
    std::vector<uint32_t> code(size_t(bytes)/4);
    file.seekg(0);
    CHECK(file.read(reinterpret_cast<char*>(code.data()),bytes));
    auto module=gpu.createShader(code.data(),uint32_t(code.size()));
    auto pipelineLayout=gpu.createPipeLayout({layout});
    CHECK(module && pipelineLayout);
    auto pipeline=gpu.makeCompute(pipelineLayout,module,"probe");
    CHECK(pipeline);
    auto trace=[&](float z){
        CHECK(scene.writeDescriptor(set,0));
        gpu.immediateSubmit([&](VkCommandBuffer cmd){
            vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,pipeline);
            vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,pipelineLayout,0,1,&set,0,nullptr);
            vkCmdDispatch(cmd,1,1,1);
            VkMemoryBarrier back{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
            back.srcAccessMask=VK_ACCESS_SHADER_WRITE_BIT;
            back.dstAccessMask=VK_ACCESS_HOST_READ_BIT;
            vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,VK_PIPELINE_STAGE_HOST_BIT,
                                 0,1,&back,0,nullptr,0,nullptr);
        });
        CHECK(vmaInvalidateAllocation(gpu.allocator,result.alloc,0,VK_WHOLE_SIZE)==VK_SUCCESS);
        float values[3];
        std::memcpy(values,result.mapped,sizeof(values));
        // Front and back both see primitive 1. The middle ray misses.
        CHECK(std::abs(values[0]-(10+z))<1e-5f && values[1]==-1 &&
               std::abs(values[2]-(14-z))<1e-5f);
    };
    trace(1);
    for(auto& p:vertices) p.z=2.5f;
    CHECK(scene.build(gpu,vertices,indices));
    trace(2.5f);
    CHECK(!scene.build(gpu,invalid,indices));
    trace(2.5f);

    vkDestroyPipeline(gpu.device,pipeline,nullptr);
    vkDestroyPipelineLayout(gpu.device,pipelineLayout,nullptr);
    vkDestroyShaderModule(gpu.device,module,nullptr);
    vkDestroyDescriptorPool(gpu.device,pool,nullptr);
    vkDestroyDescriptorSetLayout(gpu.device,layout,nullptr);
    gpu.destroyBuffer(result);
    scene.clear();
    scene.clear();
    CHECK(!scene.ready() && scene.residentBytes()==0);
    CHECK(allocations(gpu)==initial);
    CHECK(scene.build(gpu,vertices,indices)); // destructor releases both levels
}
} // namespace

int main(int argc,char** argv){
    if(argc==2 && !std::strcmp(argv[1],"--shader")){ std::puts(shader); return 0; }
    if(argc!=2 && argc!=3) return 2;
    auto filter=argc==3 ? argv[2] : nullptr;
    tl::Gpu gpu;
    CHECK(gpu.init(false,nullptr,filter,true));
    CHECK(!gpu.hasRayQuery);
    tl::TriangleScene disabled;
    std::array<tl::V3,3> vertices{{{0,0,0},{1,0,0},{0,1,0}}};
    CHECK(!disabled.build(gpu,vertices,std::array<uint32_t,3>{0,1,2}));
    gpu.shutdown();
    CHECK(gpu.init(false,nullptr,filter,true,true));
    if(gpu.hasRayQuery){
        const auto initial=allocations(gpu);
        test(gpu,argv[1]);
        CHECK(allocations(gpu)==initial);
        std::puts("PASS ray queries, primitive indices, front and back hits, miss, replacement and release");
    }else{
        CHECK(!disabled.build(gpu,vertices,std::array<uint32_t,3>{0,1,2}));
        std::puts("PASS raster fallback. SKIP ray queries unsupported on this device");
    }
    gpu.shutdown();
    CHECK(!gpu.hasRayQuery);
}
