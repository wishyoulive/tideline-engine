#include "render/forest_draw.h"
#include "render/forest_mesh.h"
#include "render/sun_pages.h"
#include "shaders_embedded.h"
#include <cstdio>
#include <cstring>

namespace tl {

bool ForestDraw::geometry(Gpu& g){
    if(vertices.handle && indices.handle) return true;
    std::vector<ForestVertex> vs;
    std::vector<uint32_t> is;
    for(int i=0;i<ForestView::batches;++i){
        auto variant=i/ForestView::levels;
        auto mesh=buildForestTree(variant>=4,variant%4,i%ForestView::levels);
        if(mesh.vertices.empty() || mesh.indices.empty()) return false;
        meshes[i]={uint32_t(is.size()),uint32_t(mesh.indices.size())};
        for(auto j:mesh.indices) is.push_back(uint32_t(vs.size())+j);
        vs.insert(vs.end(),mesh.vertices.begin(),mesh.vertices.end());
    }
    size_t vb=sizeof(ForestVertex)*vs.size(),ib=sizeof(uint32_t)*is.size();
    vertices=g.createBuffer(vb,VK_BUFFER_USAGE_TRANSFER_DST_BIT|VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
                            VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    indices=g.createBuffer(ib,VK_BUFFER_USAGE_TRANSFER_DST_BIT|VK_BUFFER_USAGE_INDEX_BUFFER_BIT,
                           VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    if(!vertices.handle || !indices.handle) return false;
    g.uploadToBuffer(vertices,vs.data(),vb);
    g.uploadToBuffer(indices,is.data(),ib);
    return true;
}

bool ForestDraw::pipelines(Gpu& g,VkRenderPass main,VkRenderPass sun,VkPipelineLayout layout){
    if(color && depth) return true;
    auto vs=g.createShader(SPV_forest_vs,SPV_forest_vs_size);
    auto fs=g.createShader(SPV_forest_fs,SPV_forest_fs_size);
    auto zs=g.createShader(SPV_forest_depth_fs,SPV_forest_depth_fs_size);
    if(vs && fs && zs){
        std::vector<VkVertexInputBindingDescription> bindings={
            {0,sizeof(ForestVertex),VK_VERTEX_INPUT_RATE_VERTEX},
            {1,sizeof(ForestInstance),VK_VERTEX_INPUT_RATE_INSTANCE}};
        std::vector<VkVertexInputAttributeDescription> attributes={
            {0,0,VK_FORMAT_R32G32B32_SFLOAT,offsetof(ForestVertex,x)},
            {1,0,VK_FORMAT_R32G32B32_SFLOAT,offsetof(ForestVertex,nx)},
            {2,0,VK_FORMAT_R32G32_SFLOAT,offsetof(ForestVertex,u)},
            {3,0,VK_FORMAT_R32G32B32A32_SFLOAT,offsetof(ForestVertex,kind)},
            {4,1,VK_FORMAT_R32G32B32A32_SFLOAT,offsetof(ForestInstance,root)},
            {5,1,VK_FORMAT_R32G32B32A32_SFLOAT,offsetof(ForestInstance,cosine)},
            {6,1,VK_FORMAT_R32_SFLOAT,offsetof(ForestInstance,phase)}};
        auto make=[&](VkRenderPass pass,VkShaderModule module,const char* entry,int colors){
            return g.makeGraphics(pass,layout,vs,"forest_vs_main",module,entry,bindings,attributes,
                    VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,0,true,true,VK_COMPARE_OP_LESS,VK_CULL_MODE_NONE,colors,true);
        };
        color=make(main,fs,"forest_fs_main",1);
        depth=make(sun,zs,"forest_depth_fs_main",0);
    }
    for(auto m:{vs,fs,zs}) if(m) vkDestroyShaderModule(g.device,m,nullptr);
    return color && depth;
}

bool ForestDraw::prepare(Gpu& g,VkRenderPass main,VkRenderPass sun,VkPipelineLayout layout){
    constexpr size_t passes=2+SunClipmaps::count+SunPages::maxUpdates;
    const size_t bytes=sites.size()*sizeof(ForestInstance)*passes;
    if(!bytes){
        g.destroyBuffer(instances);
        return true;
    }
    if(!instances.handle || instances.size<bytes){
        g.destroyBuffer(instances);
        instances=g.createBuffer(bytes,VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    }
    if(!instances.mapped || !geometry(g) || !pipelines(g,main,sun,layout)){
        std::fprintf(stderr,"[forest] Could not create the stand, retaining live trees only\n");
        shutdown(g);
        return false;
    }
    std::fprintf(stderr,"[forest] sites=%zu variants=%d stream=%zu bytes\n",
                 sites.size(),ForestView::variants,bytes);
    return true;
}

void ForestDraw::shutdown(Gpu& g){
    for(auto p:{color,depth}) if(p) vkDestroyPipeline(g.device,p,nullptr);
    color=depth=VK_NULL_HANDLE;
    g.destroyBuffer(instances);
    g.destroyBuffer(vertices);
    g.destroyBuffer(indices);
    sites.reset({},{});
}

void ForestDraw::draw(Gpu& g,VkCommandBuffer cmd,const detail::View& view,
                      const Frustum& frustum,const ForestView::Pass& pass){
    if(!sites.size() || !instances.mapped || pass.range<=0) return;
    const bool shadow=pass.shadowTexel>0;
    sites.select(selected,view,frustum,pass);
    if(!selected.total) return;
    const auto bytes=selected.total*sizeof(ForestInstance);
    const auto offset=written*sizeof(ForestInstance);
    if(offset+bytes>instances.size) return;
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,shadow ? depth : color);
    VkBuffer buffers[]={vertices.handle,instances.handle};
    VkDeviceSize offsets[]={0,0};
    vkCmdBindVertexBuffers(cmd,0,2,buffers,offsets);
    vkCmdBindIndexBuffer(cmd,indices.handle,0,VK_INDEX_TYPE_UINT32);
    const bool report=!shadow && !pass.mirror;
    if(report) counts=selected.counts;
    for(int i=0;i<ForestView::batches;++i){
        const auto& group=selected.groups[i];
        if(group.empty()) continue;
        auto range=meshes[i];
        std::memcpy(static_cast<ForestInstance*>(instances.mapped)+written,
                    group.data(),group.size()*sizeof(ForestInstance));
        vkCmdDrawIndexed(cmd,range.count,uint32_t(group.size()),range.first,0,written);
        written+=uint32_t(group.size());
        if(report) triangles+=uint32_t(group.size())*(range.count/3);
    }
    vmaFlushAllocation(g.allocator,instances.alloc,offset,bytes);
}
} // namespace tl
