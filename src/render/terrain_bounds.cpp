#include "render/renderer.h"
#include "render/grid_lod.h"

namespace tl {

// Indices are fixed across sectors, elevations are not. Re-evaluate the
// geometric error as well as visibility when a height sample changes.
// A one-texel tool edit influences only tiles within a bilinear footprint.
void Renderer::updateTerrainErrors(int changed) {
    if(world->surfaceMode() && !world->heights.empty()){
        // Excavation can expose the water plane. A stale lower bound after
        // backfilling is conservative and avoids scanning a million cells.
        minimumTerrain=changed<0 ? *std::min_element(world->heights.begin(),world->heights.end())
                                 : std::min(minimumTerrain,world->heights[size_t(changed)]);
    }
    if(terrainBatches.empty()) return;
    const float cx=World::HM_MIN+(changed%World::HM+0.5f)*World::HM_SPAN/World::HM;
    const float cz=World::HM_MIN+(changed/World::HM+0.5f)*World::HM_SPAN/World::HM;
    const int nx=int(terrainX.size()), nz=int(terrainZ.size());
    std::vector<float> xz,h;
    std::vector<uint32_t> idx;
    size_t k=0;
    for(int z=0;z<nz-1;z+=gridTile) for(int x=0;x<nx-1;x+=gridTile,++k){
        auto& tile=terrainBatches[k];
        if(changed>=0 && (std::abs(tile.x-cx)>tile.halfX+1.01f ||
                          std::abs(tile.z-cz)>tile.halfZ+1.01f)) continue;
        const int x1=std::min(nx-1,x+gridTile), z1=std::min(nz-1,z+gridTile);
        xz.clear();
        h.clear();
        for(int j=z;j<=z1;++j) for(int i=x;i<=x1;++i){
            xz.push_back(terrainX[i]);
            xz.push_back(terrainZ[j]);
            h.push_back(world->heightAt(terrainX[i],terrainZ[j]));
        }
        const auto [lo,hi]=std::minmax_element(h.begin(),h.end());
        tile.y=0.5f*(*lo+*hi);
        tile.halfY=0.5f*(*hi-*lo)+0.12f;
        bool active=terrainX[x]<=128 && terrainX[x1]>=-128 &&
                    terrainZ[z]<=88 && terrainZ[z1]>=-72;
        for(int l=0;l<2;++l){
            tile.level[l]=0;
            if(!tile.reducedSize[l]) continue;
            idx.clear();
            gridLevel(idx,x1-x+1,0,0,x1-x,z1-z,2<<l);
            tile.error[l]=gridError(idx,0,xz,h,x1-x+1)+(active?0.08f:0.003f);
        }
    }
}

} // namespace tl
