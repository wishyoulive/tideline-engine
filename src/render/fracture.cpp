#include "render/renderer.h"
#include "sim/checkpoint.h"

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
    auto result=fractureRock(*world,uint32_t(hit.rock),p,energy);
    if(!result.massKg) return "No chip released. Try another face";
    s.strikes.push_back({uint32_t(hit.rock),p,energy});
    if(s.survival) s.work.edge=std::max(0.,s.work.edge-0.038);
    const auto& r=world->rocks[hit.rock];
    buildMaterialTexture(*world,world->matTex,&r);
    refreshRocks();
    refreshBed(r.centerRad.x,r.centerRad.z,1.6f*std::max(r.radiiRot.x,r.radiiRot.z));
    // The contact synthesizer consumes this frame's strongest impulse.
    constexpr double toolMass=2.5;
    foliage.motion.strongest={{p.x,p.y,p.z},std::sqrt(2*energy/toolMass),toolMass,0.025,hit.material,false};
    return result.ventedAirKg>0 ? "Cavity breached. Trapped air released" : "Rock fractured into five clasts";
}
} // namespace tl
