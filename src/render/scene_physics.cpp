#include "render/renderer.h"
#include "core/params.h"
#include "world/surface_river.h"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace tl {

phys::SceneQuery Renderer::sceneQuery() {
    phys::SceneQuery scene;
    scene.user = this;
    scene.walkerHeight = foliageWeather.walkerHeight;
    scene.walkerFeet = foliageWeather.walkerFeet;
    scene.walkerVelocity = foliageWeather.walkerVelocity;
    scene.seaLevel = Params::I().get("ocean.tide",0.0);
    scene.gravity = std::max(0.0,Params::I().get("core.gravity",9.81));
    scene.surface = [](void* user, double x, double z) {
        return static_cast<Renderer*>(user)->surfaceAt(x,z);
    };
    scene.overlap = [](void* user, phys::rd::Vec3 p, double radius, phys::Obstacle& out) {
        auto& renderer=*static_cast<Renderer*>(user);
        RockMesh::Hit hit;
        bool stone=renderer.rockAudioMesh.overlap({float(p.x),float(p.y),float(p.z)},float(radius),hit);
        phys::Obstacle timber,frame;
        bool tree=renderer.wood.overlap(p,radius,timber);
        bool camp=renderer.campWood.overlap(p,radius,frame);
        if(camp && (!tree || frame.penetration>timber.penetration)) timber=frame;
        if((tree || camp) && (!stone || timber.penetration>hit.t))
            out=timber;
        else if(stone) out={{hit.normal.x,hit.normal.y,hit.normal.z},hit.t,hit.material};
        else return false;
        return true;
    };
    return scene;
}

phys::Surface Renderer::surfaceAt(double x, double z) const {
    phys::Surface s;
    s.bed = world->heightAt(float(x),float(z));
    V3 n = world->normalAt(float(x),float(z));
    s.normal = {n.x,n.y,n.z};
    s.material = world->materialIndexAt(float(x),float(z));
    s.hard = (uint32_t(world->materialRec(s.material).p[5].x) & MF_ROCK) != 0;
    using Grid=phys::Hydrology;
    if(!catchment.surface.empty() && x>=SWASH_X0 && z>=SWASH_Z0 &&
       x<SWASH_X0+Grid::nx*Grid::dx && z<SWASH_Z0+Grid::nz*Grid::dx){
        const int k=int((z-SWASH_Z0)/Grid::dx)*Grid::nx+int((x-SWASH_X0)/Grid::dx);
        const auto& m=catchment.surface[k];
        s.surfaceC=m.temperatureC;
        s.salinity=m.salinity;
        s.conductivitySm=m.conductivity;
        s.potentialV=m.potential;
        const auto& moisture=catchment.cells[k];
        s.wetness=std::clamp(moisture.water*3,0.0,1.0);
    }
    // Sample the same deformation map as canonicalBedElev in the swash kernel.
    if (footprintStamps && !s.hard) {
        const int u = int((x+80)*FOOTPRINT_RES/160), v = int((z+24)*FOOTPRINT_RES/160);
        if (u>=0 && v>=0 && u<FOOTPRINT_RES && v<FOOTPRINT_RES) {
            const uint8_t* fp = &footprintCpu[(v*FOOTPRINT_RES+u)*4];
            s.bed += (-0.026*fp[0]+0.007*fp[3])/255.0;
        }
    }
    auto apply = [&](double depth, double qx, double qz, double wet, double dz) {
        if (!std::isfinite(depth+qx+qz+wet+dz)) return;
        s.depth = std::max(0.0,depth);
        s.wetness = std::max(s.wetness,std::clamp(wet,0.0,1.0));
        if (!s.hard) s.bed += dz;
        if (depth>0.002) {
            s.current = {qx/depth,0,qz/depth};
            const double speed = phys::rd::length(s.current);
            if (speed>20) s.current *= 20/speed;
        }
    };
    if(const auto* rivers=world->rivers();rivers && swashInitMode==SwashInitMode::Beach){
        const auto& p=Params::I();
        auto r=rivers->water(x,z,s.bed,p.get("ocean.tide",0));
        if(r.depthM>0){
            s.river=true;
            s.depth=r.depthM;
            s.wetness=1;
            s.current={r.velocityMps*r.dirX,0,r.velocityMps*r.dirZ};
            s.salinity=std::clamp(p.get("ocean.salinity",35)*r.oceanBlend,0.,265.);
            s.surfaceC=std::lerp(std::clamp(s.surfaceC,0.,40.),p.get("ocean.temperatureC",18),r.oceanBlend);
            s.conductivitySm=phys::column_detail::liquidSigma(s.salinity,s.surfaceC);
            return s;
        }
    }
    if(openOcean){
        const double h=Params::I().get("ocean.tide",0)-s.bed;
        s.depth=std::max(0.,h+evalWaveHeightCpu(float(x),float(z),waterClock,float(h)));
        if(s.depth>0) s.wetness=1;
        return s;
    }
    if (coastBackend==0 && coast && coast->sim.grid && coast->sim.grid->inDomain(x,z)) {
        const auto& sim = coast->sim;
        const auto& grid = *sim.grid;
        const int i = std::clamp(int((x-sim.x0)/sim.cell),0,sim.nx-1);
        const int j = std::clamp(int((z-sim.z0)/sim.cell),0,sim.ny-1);
        const int k = j*sim.nx+i;
        apply(grid.h[k],grid.qx[k],grid.qy[k],sim.wetness[k],grid.bed[k]-sim.baseElev[k]);
        return s;
    }
    float fx, fz;
    if (coastBackend==1 && swashWorldToCell(float(x),float(z),fx,fz)) {
        for (size_t p=0;p<probes.size();++p) {
            const float u = clampf(fx,0,SWASH_NX-1)-probes[p].x;
            const float v = clampf(fz,0,SWASH_NZ-1)-probes[p].z;
            if (u<0 || v<0 || u>patchSide-1 || v>patchSide-1) continue;
            const int i = std::min(int(u),patchSide-2), j = std::min(int(v),patchSide-2);
            const F4* cells = &probeData[p*patchCells*2+j*patchSide+i];
            double h=0,qx=0,qz=0,wet=0,dz=0;
            // Interpolate conserved momentum before dividing by depth at a wet front.
            for (int b=0;b<2;++b) for (int a=0;a<2;++a) {
                const float w = (a ? u-i : 1-u+i)*(b ? v-j : 1-v+j);
                auto state = cells[b*patchSide+a], shore = cells[patchCells+b*patchSide+a];
                h+=state.x*w; qx+=state.y*w; qz+=state.z*w;
                wet+=shore.x*w; dz+=shore.y*w;
            }
            apply(h,qx,qz,wet,dz);
            return s;
        }
    }
    // First frame, teleports and locations outside the actively simulated area.
    s.depth = std::max(0.0,Params::I().get("ocean.tide",0.0)-s.bed);
    return s;
}

void Renderer::recordProbes(VkCommandBuffer cmd) {
    pendingProbes.clear();
    if (!probeBuffer.mapped) return;
    auto request = [&](float x,float z,int margin=3) {
        float fx,fz;
        if (pendingProbes.size()>=maxPatches || !swashWorldToCell(x,z,fx,fz)) return;
        for (auto p : pendingProbes)
            if (fx>=p.x+margin && fx<=p.x+patchSide-1-margin && fz>=p.z+margin && fz<=p.z+patchSide-1-margin) return;
        pendingProbes.push_back({std::clamp(int(fx)-patchSide/2,0,SWASH_NX-patchSide),
                                 std::clamp(int(fz)-patchSide/2,0,SWASH_NZ-patchSide)});
    };
    if (!headless) request(playerFeet.x,playerFeet.z);
    for (auto& p : foliage.detached) if(!p.held && !p.stowed) request(float(p.pos[0]),float(p.pos[2]));
    for (const auto& b:foliage.branches) request(float(b.pos[0]),float(b.pos[2]));
    for (const auto& p:clasts) if(!p.resting || p.inWater) request(float(p.pos[0]),float(p.pos[2]));
    for (const auto& p:clasts) if(p.resting && !p.inWater) request(float(p.pos[0]),float(p.pos[2]));
    // A newly opened cavity requires actual surface pressure rather than
    // the fallback tide. Give existing actor and clast requests priority.
    for(size_t i=0;i<world->rocks.size() && i<64;++i){
        const auto& r=world->rocks[i];
        if(!r.pad[0].w && !(settlement.state().awake&(uint64_t(1)<<i))) continue;
        float d=1.24f*std::max(r.radiiRot.x,r.radiiRot.z)+0.22f;
        for(int k=0;k<8;++k)
            request(r.centerRad.x+std::sin(k*PI/4)*d,r.centerRad.z-std::cos(k*PI/4)*d);
    }
    // Include all four footings of each lean-to in the nearby bed sample.
    if(!shelterIndices.empty()) for(const auto& p:foliage.plants)
        if(p.construction) request(float(p.x),float(p.z),5);
    // Use the same wet/dry front for foraging and active contact. Keep
    // body, player and cavity requests ahead of wildlife in a crowded tile.
    for(const auto& c:foliage.crabs) if(c.alive) request(float(c.x),float(c.z));
    for(const auto& b:foliage.shorebirds) if(b.alive()) request(float(b.x),float(b.z));
    if (pendingProbes.empty()) return;
    VkBufferImageCopy regions[maxPatches]{};
    auto copy = [&](Img& image, int channel) {
        for (size_t i=0;i<pendingProbes.size();++i) {
            auto& c = regions[i];
            c.bufferOffset = (2*i+channel)*patchCells*sizeof(F4);
            c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
            c.imageOffset = {pendingProbes[i].x,pendingProbes[i].z,0};
            c.imageExtent = {patchSide,patchSide,1};
        }
        gpu->transition(cmd,image,VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
            VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,
            VK_ACCESS_SHADER_WRITE_BIT|VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_TRANSFER_READ_BIT);
        vkCmdCopyImageToBuffer(cmd,image.image,VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
            probeBuffer.handle,uint32_t(pendingProbes.size()),regions);
        gpu->transition(cmd,image,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
            VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
            VK_ACCESS_TRANSFER_READ_BIT,VK_ACCESS_SHADER_READ_BIT);
    };
    copy(swashTex[swashCur],0);
    copy(shoreTex[swashCur],1);
}

void Renderer::consumeProbes() {
    // Called after the existing frame fence. No mapped memory escapes to consumers.
    if (pendingProbes.empty()) return;
    probes.swap(pendingProbes);
    pendingProbes.clear();
    probeData.resize(2*patchCells*probes.size());
    vmaInvalidateAllocation(gpu->allocator,probeBuffer.alloc,0,VK_WHOLE_SIZE);
    std::memcpy(probeData.data(),probeBuffer.mapped,probeData.size()*sizeof(F4));
}

} // namespace tl
