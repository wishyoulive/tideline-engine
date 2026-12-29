#include "gpu/triangle_scene.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <utility>

namespace tl {
namespace {

using BuildInfo=VkAccelerationStructureBuildGeometryInfoKHR;
using Geometry=VkAccelerationStructureGeometryKHR;
constexpr auto buildStage=VK_PIPELINE_STAGE_ACCELERATION_STRUCTURE_BUILD_BIT_KHR;
constexpr auto accelRead=VK_ACCESS_ACCELERATION_STRUCTURE_READ_BIT_KHR;
constexpr auto accelWrite=VK_ACCESS_ACCELERATION_STRUCTURE_WRITE_BIT_KHR;
constexpr auto addressUsage=VK_BUFFER_USAGE_SHADER_DEVICE_ADDRESS_BIT;

VkDeviceAddress address(Gpu& gpu,const Buf& b){
    VkBufferDeviceAddressInfo info{VK_STRUCTURE_TYPE_BUFFER_DEVICE_ADDRESS_INFO};
    info.buffer=b.handle;
    return vkGetBufferDeviceAddress(gpu.device,&info);
}

BuildInfo buildInfo(const Geometry& geometry,VkAccelerationStructureTypeKHR type){
    BuildInfo info{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_BUILD_GEOMETRY_INFO_KHR};
    info.type=type;
    info.mode=VK_BUILD_ACCELERATION_STRUCTURE_MODE_BUILD_KHR;
    info.flags=VK_BUILD_ACCELERATION_STRUCTURE_PREFER_FAST_TRACE_BIT_KHR;
    info.geometryCount=1;
    info.pGeometries=&geometry;
    return info;
}

VkAccelerationStructureBuildSizesInfoKHR sizes(Gpu& gpu,const BuildInfo& info,uint32_t count){
    VkAccelerationStructureBuildSizesInfoKHR result{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_BUILD_SIZES_INFO_KHR};
    vkGetAccelerationStructureBuildSizesKHR(gpu.device,VK_ACCELERATION_STRUCTURE_BUILD_TYPE_DEVICE_KHR,
                                             &info,&count,&result);
    return result;
}

// The source positions, instance and scratch space are only needed until
// the build completes. All failures before submission are safe to unwind.
struct Build {
    Gpu& gpu;
    Buf inputs,scratch;
    VkCommandBuffer cmd=VK_NULL_HANDLE;
    ~Build(){
        if(cmd) vkFreeCommandBuffers(gpu.device,gpu.cmdPool,1,&cmd);
        gpu.destroyBuffer(scratch);
        gpu.destroyBuffer(inputs);
    }

    bool submit(const BuildInfo& blas,uint32_t triangleCount,const BuildInfo& tlas){
        VkCommandBufferAllocateInfo ai{VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO};
        ai.commandPool=gpu.cmdPool;
        ai.level=VK_COMMAND_BUFFER_LEVEL_PRIMARY;
        ai.commandBufferCount=1;
        if(vkAllocateCommandBuffers(gpu.device,&ai,&cmd)!=VK_SUCCESS) return false;
        VkCommandBufferBeginInfo begin{VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO};
        begin.flags=VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
        if(vkBeginCommandBuffer(cmd,&begin)!=VK_SUCCESS) return false;
        auto issue=[&](const BuildInfo& build,uint32_t count){
            VkAccelerationStructureBuildRangeInfoKHR range{};
            range.primitiveCount=count;
            const auto* data=&range;
            vkCmdBuildAccelerationStructuresKHR(cmd,1,&build,&data);
        };

        // Submission makes the flushed host writes visible. Separate builds
        // let both levels share one aligned scratch range and make the first
        // level available to the second as an instance reference.
        issue(blas,triangleCount);
        VkMemoryBarrier dependency{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        dependency.srcAccessMask=accelWrite;
        dependency.dstAccessMask=accelRead|accelWrite;
        vkCmdPipelineBarrier(cmd,buildStage,buildStage,0,1,&dependency,0,nullptr,0,nullptr);
        issue(tlas,1);
        dependency.dstAccessMask=accelRead;
        vkCmdPipelineBarrier(cmd,buildStage,VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                             0,1,&dependency,0,nullptr,0,nullptr);
        if(vkEndCommandBuffer(cmd)!=VK_SUCCESS) return false;
        VkSubmitInfo submit{VK_STRUCTURE_TYPE_SUBMIT_INFO};
        submit.commandBufferCount=1;
        submit.pCommandBuffers=&cmd;
        if(vkQueueSubmit(gpu.queue,1,&submit,VK_NULL_HANDLE)!=VK_SUCCESS) return false;
        VkResult status=vkQueueWaitIdle(gpu.queue);
        if(status!=VK_SUCCESS && status!=VK_ERROR_DEVICE_LOST)
            status=vkDeviceWaitIdle(gpu.device);
        return status==VK_SUCCESS;
    }
};

} // namespace

bool TriangleScene::build(Gpu& gpu,std::span<const V3> vertices,std::span<const uint32_t> indices,
                          VkDeviceSize maxBuildBytes){
    if(!gpu.initialized || !gpu.hasRayQuery || (owner && owner!=&gpu)) return false;
    if(vertices.empty() || vertices.size()>UINT32_MAX || indices.empty() ||
       indices.size()%3 || indices.size()/3>UINT32_MAX) return false;
    const uint32_t count=uint32_t(indices.size()/3);
    VkPhysicalDeviceMaintenance4Properties limits{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_MAINTENANCE_4_PROPERTIES};
    VkPhysicalDeviceAccelerationStructurePropertiesKHR caps{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_PROPERTIES_KHR};
    VkPhysicalDeviceProperties2 props{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_PROPERTIES_2};
    props.pNext=&caps;
    caps.pNext=&limits;
    vkGetPhysicalDeviceProperties2(gpu.phys,&props);
    const VkDeviceSize alignment=caps.minAccelerationStructureScratchOffsetAlignment;
    if(!caps.maxGeometryCount || !caps.maxInstanceCount || count>caps.maxPrimitiveCount ||
       !alignment || !caps.maxPerStageDescriptorAccelerationStructures || !caps.maxDescriptorSetAccelerationStructures)
        return false;
    auto fits=[&](VkDeviceSize bytes){
        if(!bytes || bytes>limits.maxBufferSize || bytes>maxBuildBytes) return false;
        maxBuildBytes-=bytes;
        return true;
    };
    static_assert(sizeof(V3)==12 && offsetof(V3,y)==4 && offsetof(V3,z)==8);
    // The single packed instance starts at a 16-byte aligned address. All
    // following position and index components are naturally 4-byte aligned.
    const VkDeviceSize bytes=sizeof(VkAccelerationStructureInstanceKHR)+
                             VkDeviceSize(vertices.size_bytes())+indices.size_bytes()+15;
    if(!fits(bytes)) return false;
    for(auto p:vertices) if(!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) return false;
    for(auto id:indices) if(id>=vertices.size()) return false;

    Geometry mesh{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_KHR};
    mesh.geometryType=VK_GEOMETRY_TYPE_TRIANGLES_KHR;
    mesh.flags=VK_GEOMETRY_OPAQUE_BIT_KHR;
    auto& triangles=mesh.geometry.triangles;
    triangles.sType=VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_TRIANGLES_DATA_KHR;
    triangles.vertexFormat=VK_FORMAT_R32G32B32_SFLOAT;
    triangles.vertexStride=sizeof(V3);
    triangles.maxVertex=uint32_t(vertices.size()-1);
    triangles.indexType=VK_INDEX_TYPE_UINT32;
    Geometry instances{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_KHR};
    instances.geometryType=VK_GEOMETRY_TYPE_INSTANCES_KHR;
    instances.geometry.instances.sType=VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_GEOMETRY_INSTANCES_DATA_KHR;
    auto blas=buildInfo(mesh,VK_ACCELERATION_STRUCTURE_TYPE_BOTTOM_LEVEL_KHR);
    auto tlas=buildInfo(instances,VK_ACCELERATION_STRUCTURE_TYPE_TOP_LEVEL_KHR);
    const auto bottomSize=sizes(gpu,blas,count),topSize=sizes(gpu,tlas,1);
    const VkDeviceSize work=std::max<VkDeviceSize>({bottomSize.buildScratchSize,topSize.buildScratchSize,1});
    if(work>VK_WHOLE_SIZE-(alignment-1) || !fits(work+alignment-1) ||
       !fits(bottomSize.accelerationStructureSize) || !fits(topSize.accelerationStructureSize)) return false;

    TriangleScene next;
    next.owner=&gpu;
    auto allocate=[&](Level& level,BuildInfo& info,VkDeviceSize size){
        level.buffer=gpu.createBuffer(size,VK_BUFFER_USAGE_ACCELERATION_STRUCTURE_STORAGE_BIT_KHR|addressUsage,
                                      VMA_MEMORY_USAGE_GPU_ONLY);
        if(!level.buffer.handle) return false;
        VkAccelerationStructureCreateInfoKHR create{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_CREATE_INFO_KHR};
        create.type=info.type;
        create.buffer=level.buffer.handle;
        create.size=size;
        if(vkCreateAccelerationStructureKHR(gpu.device,&create,nullptr,&level.handle)!=VK_SUCCESS){
            level.handle=VK_NULL_HANDLE;
            return false;
        }
        info.dstAccelerationStructure=level.handle;
        return true;
    };
    if(!allocate(next.bottom,blas,bottomSize.accelerationStructureSize) ||
       !allocate(next.top,tlas,topSize.accelerationStructureSize)) return false;

    Build temp{gpu};
    temp.inputs=gpu.createBuffer(bytes,VK_BUFFER_USAGE_ACCELERATION_STRUCTURE_BUILD_INPUT_READ_ONLY_BIT_KHR|addressUsage,
                                 VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    if(!temp.inputs.handle || !temp.inputs.mapped) return false;
    temp.scratch=gpu.createBuffer(work+alignment-1,VK_BUFFER_USAGE_STORAGE_BUFFER_BIT|addressUsage,
                                  VMA_MEMORY_USAGE_GPU_ONLY);
    if(!temp.scratch.handle) return false;
    const auto base=address(gpu,temp.inputs),scratch=address(gpu,temp.scratch);
    if(!base || !scratch) return false;
    // Align the device addresses themselves, not just the VMA offsets.
    const auto padding=(alignment-scratch%alignment)%alignment;
    blas.scratchData.deviceAddress=tlas.scratchData.deviceAddress=scratch+padding;
    auto offset=(16-base%16)%16;
    instances.geometry.instances.data.deviceAddress=base+offset;
    VkAccelerationStructureDeviceAddressInfoKHR ref{VK_STRUCTURE_TYPE_ACCELERATION_STRUCTURE_DEVICE_ADDRESS_INFO_KHR};
    ref.accelerationStructure=next.bottom.handle;
    VkAccelerationStructureInstanceKHR instance{};
    instance.accelerationStructureReference=vkGetAccelerationStructureDeviceAddressKHR(gpu.device,&ref);
    if(!instance.accelerationStructureReference) return false;
    for(int i=0;i<3;++i) instance.transform.matrix[i][i]=1;
    instance.mask=0xff;
    instance.flags=VK_GEOMETRY_INSTANCE_TRIANGLE_FACING_CULL_DISABLE_BIT_KHR;
    auto* mapped=static_cast<uint8_t*>(temp.inputs.mapped);
    std::memcpy(mapped+offset,&instance,sizeof(instance));
    offset+=sizeof(instance);
    triangles.vertexData.deviceAddress=base+offset;
    std::memcpy(mapped+offset,vertices.data(),vertices.size_bytes());
    offset+=vertices.size_bytes();
    triangles.indexData.deviceAddress=base+offset;
    std::memcpy(mapped+offset,indices.data(),indices.size_bytes());
    if(vmaFlushAllocation(gpu.allocator,temp.inputs.alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS ||
       !temp.submit(blas,count,tlas)) return false;

    // The synchronous build also retired all previous uses on this queue.
    release();
    bottom=next.bottom;
    top=next.top;
    owner=std::exchange(next.owner,nullptr);
    return true;
}

bool TriangleScene::writeDescriptor(VkDescriptorSet set,uint32_t binding) const{
    if(!ready() || !set) return false;
    VkWriteDescriptorSetAccelerationStructureKHR acceleration{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET_ACCELERATION_STRUCTURE_KHR};
    acceleration.accelerationStructureCount=1;
    acceleration.pAccelerationStructures=&top.handle;
    VkWriteDescriptorSet write{VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET};
    write.pNext=&acceleration;
    write.dstSet=set;
    write.dstBinding=binding;
    write.descriptorCount=1;
    write.descriptorType=VK_DESCRIPTOR_TYPE_ACCELERATION_STRUCTURE_KHR;
    vkUpdateDescriptorSets(owner->device,1,&write,0,nullptr);
    return true;
}

void TriangleScene::release(){
    if(!owner) return;
    for(auto* level:{&top,&bottom}){
        if(level->handle) vkDestroyAccelerationStructureKHR(owner->device,level->handle,nullptr);
        owner->destroyBuffer(level->buffer);
        *level={};
    }
    owner=nullptr;
}

void TriangleScene::clear(){
    if(owner && ready()) owner->waitIdle();
    release();
}

} // namespace tl
