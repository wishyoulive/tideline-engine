#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "physics/engine/fragments.h"
#include "core/params.h"
#include <cstring>

namespace tl {

void Renderer::refreshRocks() {
    gpu->waitIdle();
    // Only rock buffers and the shared collision/acoustics BVH are replaced.
    // Keep the terrain, ocean, foliage and water history intact.
    gpu->destroyBuffer(rockVB);
    gpu->destroyBuffer(rockIB);
    generateMeshes(true);
    uploadWorldData();
    shadowDirty=true;
}

void Renderer::restoreRockStrikes(const Checkpoint& s) {
    // Called once after generating the pristine rocks in a new region.
    if(s.strikes.empty()) return;
    for(const auto& strike:s.strikes)
        fractureRock(*world,strike.rock,strike.point,strike.energy);
    gpu->waitIdle();
    for(const auto& r:world->rocks) if(r.pad[0].z>0) {
        buildMaterialTexture(*world,world->matTex,&r);
        refreshBed(r.centerRad.x,r.centerRad.z,1.6f*std::max(r.radiiRot.x,r.radiiRot.z));
    }
    refreshRocks();
    clasts.clear();
    addClastBodies(0);
    if(s.fragments.size()==clasts.size()){
        for(size_t i=0;i<clasts.size();++i){
            const auto material=clasts[i].contactMaterial;
            const auto mass=clasts[i].massKg, r=clasts[i].radius;
            clasts[i]=s.fragments[i];
            clasts[i].contactMaterial=material;
            clasts[i].massKg=mass;
            clasts[i].radius=r;
            clasts[i].dragArea=phys::rd::kPi*r*r;
        }
    }
    rebuildClasts();
}

const char* Renderer::strikeRock(Checkpoint& s,const CameraState& cam) {
    if(s.survival && s.work.edge<=0) return "Repair the tool before striking rock";
    if(s.strikes.size()>=256) return "Rock strike limit reached in this region";
    V3 f,right,up;
    World::cameraBasis(cam.yawDeg,cam.pitchDeg,f,right,up);
    RockMesh::Hit hit;
    if(!rockAudioMesh.intersect(cam.pos,f,2.6f,hit) || hit.rock<0)
        return "Aim at a nearby boulder";
    for(float t=0;t<=hit.t;t+=0.10f) {
        V3 p=cam.pos+f*t;
        if(p.y<world->heightAt(p.x,p.z)) return "Terrain blocks the strike";
    }
    V3 p=cam.pos+f*hit.t;
    float incidence=std::max(0.20f,-dot(hit.normal,f));
    float energy=(s.survival ? float(40+85*s.work.edge) : 240.f)*incidence*incidence;
    const size_t first=world->clasts.size();
    auto result=fractureRock(*world,uint32_t(hit.rock),p,energy);
    if(!result.massKg) return "No chip released. Try another face";
    s.strikes.push_back({uint32_t(hit.rock),p,energy});
    if(s.survival) s.work.edge=std::max(0.,s.work.edge-0.038);
    const auto& r=world->rocks[hit.rock];
    if(size_t(hit.rock)<pores.size()){
        auto& site=pores[hit.rock];
        int land;
        phys::Hydrology::Forcing forcing;
        forcing.tempC=foliageWeather.airTempC;
        forcing.boundary.seaC=Params::I().get("ocean.temperatureC",18);
        forcing.salinity=Params::I().get("ocean.salinity",35);
        auto boundary=poreBoundary(hit.rock,land,forcing);
        auto flow=site.gas.recut(r,world->materialRec(int(r.ident.y)),boundary);
        if(flow.accepted){
            site.flux.record(flow);
            transferPoreLiquid(land,flow,boundary.waterC);
        }
    }
    buildMaterialTexture(*world,world->matTex,&r);
    refreshRocks();
    addClastBodies(first);
    phys::ejectFragments(std::span(clasts).subspan(first),{p.x,p.y,p.z},
                         {hit.normal.x,hit.normal.y,hit.normal.z},energy,world->seed^uint32_t(first));
    // Project out of adjacent solid features before the first contact tick.
    auto query=sceneQuery();
    for(size_t i=first;i<clasts.size();++i){
        auto& b=clasts[i];
        for(int pass=0;pass<4;++pass){
            b.pos[1]=std::max(b.pos[1],double(world->heightAt(float(b.pos[0]),float(b.pos[2])))+b.radius);
            phys::Obstacle obstacle;
            if(!query.overlap(this,{b.pos[0],b.pos[1],b.pos[2]},b.radius,obstacle)) break;
            for(int k=0;k<3;++k) b.pos[k]+=obstacle.normal[k]*(obstacle.penetration+1e-4);
        }
    }
    rebuildClasts();
    refreshBed(r.centerRad.x,r.centerRad.z,1.6f*std::max(r.radiiRot.x,r.radiiRot.z));
    // The contact synthesizer consumes this frame's strongest impulse.
    constexpr double toolMass=2.5;
    foliage.motion.strongest={{p.x,p.y,p.z},std::sqrt(2*energy/toolMass),toolMass,0.025,hit.material,false};
    return result.ventedAirKg>0 ? "Cavity breached. Vent opened" : "Rock fractured into five clasts";
}
} // namespace tl
