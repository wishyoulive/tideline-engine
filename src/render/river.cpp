#include "render/renderer.h"
#include "render/river_mesh.h"
#include "world/surface_river.h"
#include "core/params.h"
#include "shaders_embedded.h"
#include <cstddef>
#include <cstdio>

namespace tl {

// Rebuild only when the resident chart changes. Terrain edits and tide
// changes are evaluated against the current bed and uniforms in the shader.
bool Renderer::rebuildRiver(){
    auto& g=*gpu;
    g.destroyBuffer(riverVB);
    g.destroyBuffer(riverIB);
    riverIndexCount=0;
    auto* rivers=world->rivers();
    if(!rivers || rivers->empty()) return true;
    auto mesh=buildRiverMesh(rivers->strips());
    if(mesh.indices.empty()) return true;

    if(!pipeRiver){
        auto vs=g.createShader(SPV_river_vs,SPV_river_vs_size);
        auto fs=g.createShader(SPV_river_fs,SPV_river_fs_size);
        constexpr auto format=VK_FORMAT_R32G32B32_SFLOAT;
        if(vs && fs)
            pipeRiver=g.makeGraphics(mainRP,scenePipeLayout,vs,"river_vs_main",fs,"river_fs_main",
                {{0,sizeof(RiverVertex),VK_VERTEX_INPUT_RATE_VERTEX}},
                {{0,0,format,offsetof(RiverVertex,x)},
                 {1,0,format,offsetof(RiverVertex,station)},
                 {2,0,VK_FORMAT_R32G32B32A32_SFLOAT,offsetof(RiverVertex,velocityX)}},
                VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,1,true,true,VK_COMPARE_OP_LESS_OR_EQUAL);
        if(vs) vkDestroyShaderModule(g.device,vs,nullptr);
        if(fs) vkDestroyShaderModule(g.device,fs,nullptr);
        if(!pipeRiver) return false;
    }
    const auto vb=mesh.vertices.size()*sizeof(RiverVertex), ib=mesh.indices.size()*sizeof(uint32_t);
    riverVB=g.createBuffer(vb,VK_BUFFER_USAGE_VERTEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT,
                           VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    riverIB=g.createBuffer(ib,VK_BUFFER_USAGE_INDEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT,
                           VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    if(!riverVB.handle || !riverIB.handle) return false;
    g.uploadToBuffer(riverVB,mesh.vertices.data(),vb);
    g.uploadToBuffer(riverIB,mesh.indices.data(),ib);
    riverIndexCount=uint32_t(mesh.indices.size());
    std::fprintf(stderr,"[channel] reaches=%zu triangles=%u overlap=%d\n",
                 rivers->strips().size(),riverIndexCount/3,int(mesh.overlapping));
    return true;
}

void Renderer::drawRiver(VkCommandBuffer cmd) const {
    if(!riverIndexCount || swashInitMode!=SwashInitMode::Beach) return;
    const int view=int(Params::I().get("debug.view",0));
    if(view!=0 && view!=4 && view!=11) return;
    VkDeviceSize offset=0;
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,pipeRiver);
    vkCmdBindVertexBuffers(cmd,0,1,&riverVB.handle,&offset);
    vkCmdBindIndexBuffer(cmd,riverIB.handle,0,VK_INDEX_TYPE_UINT32);
    vkCmdDrawIndexed(cmd,riverIndexCount,1,0,0,0);
}

} // namespace tl
