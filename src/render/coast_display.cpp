#include "render/renderer.h"
#include "sim/coast_remap.h"
#include <cstring>

namespace tl {

// Both grids share a 2 m footprint every eight display cells. The overlaps
// are exact integer lengths on a common lattice with 24 intervals per tile.
float Renderer::displayElevation(int x,int z) const {
    static_assert(SWASH_NX*3==COAST_CPU_NX*8 && SWASH_NZ*3==COAST_CPU_NZ*8);
    const int u=x*3,v=z*3, i=u/8,j=v/8;
    const int ax=std::min(3,8-u%8),az=std::min(3,8-v%8);
    const auto& bed=coast->sim.baseElev;
    auto row=[&](int k){
        return bed[k]*ax+(ax<3 ? bed[k+1]*(3-ax) : 0.0);
    };
    double h=az*row(j*COAST_CPU_NX+i);
    if(az<3) h+=(3-az)*row((j+1)*COAST_CPU_NX+i);
    return float(h/9);
}

bool Renderer::fillCoastStaging(){
    if(!coast || !gpu || !coast->sim.grid) return false;
    const auto& sim=coast->sim;
    if(!displayCells.mapped){
        // The minimum Vulkan limits allow only four storage images in one
        // compute stage. Use the same conservative remap as backend migration.
        std::array<float*,5> planes;
        for(int i=0;i<5;++i) planes[i]=static_cast<float*>(coastStage[i].mapped);
        if(!raiseCoast(sim,planes)) return false;
        for(auto& b:coastStage) vmaFlushAllocation(gpu->allocator,b.alloc,0,VK_WHOLE_SIZE);
        return true;
    }
    const auto& g=*sim.grid;
    auto* dst=static_cast<uint8_t*>(displayCells.mapped);
    for(size_t k=0;k<COAST_CPU_NX*COAST_CPU_NZ;++k){
        F4 cell[5]={
            {float(g.h[k]),float(g.qx[k]),float(g.qy[k]),float(g.foam[k])},
            {float(sim.wetness[k]),float(sim.sediment[k]),float(sim.stranded[k]),float(sim.tke[k])},
            {float(g.Ft[k]),float(g.Fr[k]),float(g.Gb[k]),float(g.Nb[k])},
            {float(sim.foamDx[k]),float(sim.foamDz[k]),float(g.Ns[k]),float(g.foamAge[k])},
            {float(sim.wetness[k]),float(g.bed[k]-sim.baseElev[k]),float(sim.compaction[k]),float(sim.armour[k])}
        };
        std::memcpy(dst+sizeof(cell)*k,cell,sizeof(cell));
    }
    return vmaFlushAllocation(gpu->allocator,displayCells.alloc,0,VK_WHOLE_SIZE)==VK_SUCCESS;
}

void Renderer::recordCoastDisplay(VkCommandBuffer cmd){
    auto& g=*gpu;
    std::array<Img*,5> planes={&swashTex[0],&bedTex[0],&foamTex[0],&foamAuxTex[0],&shoreTex[0]};
    for(auto* im:planes)
        g.transition(cmd,*im,VK_IMAGE_LAYOUT_GENERAL,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
            VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,VK_ACCESS_MEMORY_READ_BIT|VK_ACCESS_MEMORY_WRITE_BIT,
            VK_ACCESS_SHADER_WRITE_BIT);
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,pipeDisplay);
    vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,displayPipeLayout,0,1,&dsetDisplay,0,nullptr);
    vkCmdDispatch(cmd,SWASH_NX/8,SWASH_NZ/8,1);
    for(auto* im:planes)
        g.transition(cmd,*im,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
            VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_ACCESS_SHADER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
}
} // namespace tl
