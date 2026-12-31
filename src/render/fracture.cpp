#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "physics/engine/fragments.h"
#include "core/params.h"
#include <bit>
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

bool Renderer::restoreRockStrikes(const Checkpoint& s) {
    if(!s.rockMotion.valid(world->rocks.size())) return false;
    bool rewind=!world->clasts.empty() || !settlement.state().rocks.empty();
    if(!rewind && s.strikes.empty() && s.rockMotion.rocks.empty())
        return settlement.restore(*world,s.rockMotion);
    // A cut made after an earlier fall needs the centre used for the
    // original world-space strike, before projecting it into mineral space.
    settlement.rewind(*world);
    for(const auto& hit:s.strikes){
        if(!settlement.poseAtStrike(*world,hit.rock,hit.depth) ||
           !fractureRock(*world,hit.rock,hit.point,hit.energy).massKg) return false;
    }
    if(!settlement.restore(*world,s.rockMotion)) return false;
    gpu->waitIdle();
    for(size_t i=0;i<world->rocks.size();++i){
        const auto& r=world->rocks[i];
        if(!rewind && r.pad[0].z==0 && !s.rockMotion.rocks.count(uint32_t(i))) continue;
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
    return true;
}

void Renderer::publishRockPoses(uint64_t moved) {
    rays.dirty=true;
    rockAudioMesh.refitVertical(world->rocks,moved);
    // Reuse the baked vertices. A moving rock publishes its aggregate
    // record once for all shadow, reflected and primary draws.
    gpu->immediateSubmit([&](VkCommandBuffer cmd){
        for(uint64_t mask=moved;mask;mask&=mask-1){
            unsigned i=std::countr_zero(mask);
            auto r=world->rocks[i];
            r.centerRad.w=r.centerRad.y-settlement.referenceY(i);
            rockMargin=std::max(rockMargin,std::abs(r.centerRad.w));
            vkCmdUpdateBuffer(cmd,worldDataBuf.handle,offsetof(WorldData,rock)+i*sizeof(r),sizeof(r),&r);
        }
        VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        barrier.srcAccessMask=VK_ACCESS_TRANSFER_WRITE_BIT;
        barrier.dstAccessMask=VK_ACCESS_SHADER_READ_BIT;
        vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                             0,1,&barrier,0,nullptr,0,nullptr);
    });
    for(uint64_t mask=moved;mask;mask&=mask-1){
        const auto& r=world->rocks[std::countr_zero(mask)];
        buildMaterialTexture(*world,world->matTex,&r);
        refreshBed(r.centerRad.x,r.centerRad.z,1.6f*std::max(r.radiiRot.x,r.radiiRot.z));
    }
    shadowDirty=true;
}

void Renderer::advanceRocks(double dt) {
    if(!(dt>0) || !settlement.state().awake) return;
    std::array<FallWater,64> water{};
    std::array<float,64> previous{};
    // Probe the water on either side, not the artificially dry column
    // occupied by the stone. Nearby supports can wake within a tick.
    const auto& p=Params::I();
    double density=1000+0.75*std::clamp(p.get("ocean.salinity",35),0.,100.);
    for(size_t i=0;i<world->rocks.size() && i<water.size();++i){
        const auto& r=world->rocks[i];
        previous[i]=r.centerRad.y;
        const double radius=1.24*std::max(r.radiiRot.x,r.radiiRot.z)+0.22;
        int count=0;
        double level=0;
        for(int j=0;j<8;++j){
            double a=j*(double(PI)/4);
            auto sample=surfaceAt(r.centerRad.x+radius*std::sin(a),r.centerRad.z-radius*std::cos(a));
            if(sample.depth>0.006){level+=sample.elevation(); ++count;}
        }
        if(count) water[i]={level/count,density};
    }
    auto result=settlement.advance(*world,dt,std::max(0.,p.get("core.gravity",9.81)),water);
    if(result.moved) publishRockPoses(result.moved);
    for(size_t i=0;i<world->rocks.size() && i<water.size();++i){
        const auto& r=world->rocks[i];
        if(i<pores.size() && previous[i]!=r.centerRad.y)
            pores[i].gas.translate(double(r.centerRad.y)-previous[i]);
        if(result.dragNs[i]>0) {
            // Spread reactions around the wetted perimeter. Never dump a
            // water impulse into the dry obstacle column under the rock.
            double radius=1.24*std::max(r.radiiRot.x,r.radiiRot.z)+0.22;
            for(int j=0;j<8;++j){
                double a=j*(double(PI)/4);
                double x=r.centerRad.x+radius*std::sin(a),z=r.centerRad.z-radius*std::cos(a);
                if(surfaceAt(x,z).depth>0.006) reactions.push_back({x,z,0,0,result.dragNs[i]/8});
            }
        }
        const auto& hit=result.impacts[i];
        auto& loud=foliage.motion.strongest;
        if(hit.relativeSpeed>0.45 && hit.heatJ>loud.energy()){
            double mass=2*hit.heatJ/(hit.relativeSpeed*hit.relativeSpeed);
            loud={{hit.point.x,hit.point.y,hit.point.z},hit.relativeSpeed,mass,
                  r.radiiRot.y,int(r.ident.y),false,2*std::max(r.radiiRot.x,r.radiiRot.z)};
        }
    }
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
    s.strikes.push_back({uint32_t(hit.rock),p,energy,settlement.state().depth(uint32_t(hit.rock))});
    if(s.survival) s.work.edge=std::max(0.,s.work.edge-0.038);
    const auto& r=world->rocks[hit.rock];
    settlement.wake(*world,r.centerRad.x,r.centerRad.z,1.6*std::max(r.radiiRot.x,r.radiiRot.z));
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
    foliage.motion.strongest={{p.x,p.y,p.z},std::sqrt(2*energy/toolMass),toolMass,0.025,hit.material,
                              false,2*std::max(r.radiiRot.x,r.radiiRot.z)};
    return result.ventedAirKg>0 ? "Cavity breached. Vent opened" : "Rock fractured into five clasts";
}
} // namespace tl
