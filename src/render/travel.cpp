#include "render/renderer.h"
#include "world/surface_chart.h"
#include "world/surface_river.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace tl {
namespace {
bool passenger(const phys::fol::DetachedPart& b){ return b.held || b.stowed; }
void movePassenger(phys::fol::DetachedPart& b,const SurfaceTransfer& route,double dy){
    route.move(b.pos[0],b.pos[2]);
    b.pos[1]+=dy;
    b.groundY+=dy;
    if(!route.turnDeg) return;
    route.rotate(b.vel[0],b.vel[2]);
    route.rotate(b.angVel[0],b.angVel[2]);
    using phys::rd::Quat;
    // Yaw increases towards +X from -Z, i.e. the negative right-hand angle.
    const auto q=Quat::fromAxisAngle({0,1,0},-route.turnDeg*phys::wgs84::deg)*
                 Quat{b.quat[3],b.quat[0],b.quat[1],b.quat[2]};
    b.quat[0]=q.x; b.quat[1]=q.y; b.quat[2]=q.z; b.quat[3]=q.w;
}
void reorient(double turnDeg){
    if(!turnDeg) return;
    auto& p=Params::I();
    p.set("sun.azimuth",std::remainder(p.get("sun.azimuth",-9)+turnDeg,360.));
    p.set("wind.angle",std::remainder(p.get("wind.angle",0)-turnDeg*phys::wgs84::deg,2*phys::rd::kPi));
}
}

bool Renderer::streamPlanet(CameraState& cam,Checkpoint* session){
    if(!gpu || !world || !world->isPlanet) return false;
    SurfaceTransfer route;
    const SurfaceLocal here{cam.pos.x,cam.pos.z};
    if(world->surfaceMode()){
        if(!surfaceCrossing(*world,here,cam.yawDeg,route)) return false;
    }else{
        if(std::abs(cam.pos.x)<=96.0f) return false;
        const int shift=cam.pos.x>0 ? 1 : -1;
        route={world->planetSector+shift,here,{here.x-shift*World::sectorWidth,here.z},cam.yawDeg,0};
    }
    return enterRegion(cam,session,route,false);
}

bool Renderer::travelTo(CameraState& cam,Checkpoint& session,double latitude,double longitude){
    if(!gpu || !world || !world->surfaceMode()) return false;
    SurfaceTransfer route;
    if(!surfaceJourney(*world,{cam.pos.x,cam.pos.z},cam.yawDeg,{latitude,longitude},route) ||
       !enterRegion(cam,&session,route,true)) return false;
    std::fprintf(stderr,"[travel] lat=%.9f lon=%.9f region=%lld local=(%.5f, %.5f, %.5f) yaw=%.6f\n",
                 latitude,longitude,(long long)world->planetSector,cam.pos.x,cam.pos.y,cam.pos.z,cam.yawDeg);
    return true;
}

bool Renderer::enterRegion(CameraState& cam,Checkpoint* session,const SurfaceTransfer& route,bool relocate){
    const auto destination=route.destination;
    const float tide=Params::I().getf("ocean.tide",0);
    const double oldG=world->site.gravity;
    auto groundAt=[&](float x,float z){
        float bed=world->heightAt(x,z);
        if(auto* rivers=world->rivers();rivers && swashInitMode==SwashInitMode::Beach){
            auto channel=rivers->water(x,z,bed,tide);
            if(channel.depthM>0) return float(channel.stageM);
        }
        return std::max(tide,bed);
    };
    const float clearance=cam.pos.y-groundAt(cam.pos.x,cam.pos.z);
    auto position=[&](){
        const float oldY=cam.pos.y;
        cam.pos.x=float(route.to.x);
        cam.pos.z=float(route.to.z);
        cam.yawDeg=float(route.yawDeg);
        if(relocate){
            const float ground=std::max(groundAt(cam.pos.x,cam.pos.z),world->rockTopAt(cam.pos.x,cam.pos.z));
            cam.pos.y=ground+std::max(0.15f,clearance);
        }
        if(session){
            session->eye=cam.pos;
            session->yaw=cam.yawDeg;
            session->pitch=cam.pitchDeg;
        }
        return cam.pos.y-oldY;
    };
    if(destination==world->planetSector){
        reorient(route.turnDeg);
        const double dy=position();
        for(auto& b:foliage.detached) if(passenger(b)) movePassenger(b,route,dy);
        if(session) restoreGrip(cam,session->player);
        return true;
    }
    if(session){
        if(!captureSession(*session,cam,session->time) || !session->prepareRegion(destination)) return false;
    }else if(std::any_of(foliage.detached.begin(),foliage.detached.end(),passenger)) return false;
    // prepareRegion has already decoded any cold record into sectors.
    // A new habitat and a pre-canopy save both lack a plant archive.
    const bool newRegion=session && !session->sectors.contains(destination);
    auto& g=*gpu;
    if(vkDeviceWaitIdle(g.device)!=VK_SUCCESS || !world->loadSector(destination)) return false;
    pristineHeights.clear();
    settlement.reset(*world);
    gravel={};
    contacts.clear();
    if(world->surfaceMode() && std::abs(Params::I().get("core.gravity",oldG)-oldG)<1e-6)
        Params::I().set("core.gravity",world->site.gravity);
    std::vector<phys::fol::DetachedPart> pack;
    if(session){
        // Keep the missing leaf at its source, but carry the unique body
        // across regions, including its orientation and angular momentum.
        for(auto& b:session->items) if(passenger(b)){
            if(!b.transported) session->removed.push_back({b.plant,b.leaf,b.shape});
            if(!b.surfaceSeed && b.plant<foliage.plants.size())
                b.surfaceSeed=(foliage.plants[b.plant].seed^(b.leaf*0x9e3779b9u))|1u;
            b.transported=true;
            b.plant=UINT32_MAX;
            pack.push_back(b);
        }
        std::erase_if(session->items,passenger);
        session->enterRegion(destination);
    }
    reorient(route.turnDeg);
    uploadWorldData();
    // Terrain and ocean share grid buffers. Rebuild chart-specific channels,
    // rock geometry and its collision BVH from the resident records.
    g.destroyBuffer(rockVB);
    g.destroyBuffer(rockIB);
    clasts.clear();
    rebuildClasts();
    generateMeshes(true);
    if(!rebuildRiver()) return false;
    foliageAccum = 0;
    foliageRanges.clear();
    foliagePlantRange.clear();
    foliageIndexCount = 0;
    // Habitat selection must never see water or footprints from another sector.
    coast.reset();
    probes.clear();
    pendingProbes.clear();
    footprintStamps=0;
    initFoliage();
    if(session){
        if(!restoreTerrain(*session,true)) return false;
    } else uploadHeightmap();
    // A waypoint can land inside previously excavated or backfilled soil.
    // Compute clearance against that restored height before moving passengers.
    const double dy=position();
    if(session) for(auto& b:pack){
        movePassenger(b,route,dy);
        session->items.push_back(b);
    }
    g.destroyBuffer(particlesBuf);
    initParticles();
    std::fill(footprintCpu.begin(),footprintCpu.end(),0);
    footprintDirty = {0,0,FOOTPRINT_RES-1,FOOTPRINT_RES-1};
    footprintStamps = 0;
    g.immediateSubmit([&](VkCommandBuffer cmd){cmdUploadFootprints(cmd);});
    reactions.clear();
    swAudio = {};
    auto mode=session && session->coast.active() ? SwashInitMode(session->coast.mode) : SwashInitMode::Beach;
    initSwash(swashInitModeName(mode),Params::I().getf("ocean.tide",0),session ? session->time : waterClock);
    if(session && !restoreSession(*session,newRegion)) return false;
    if(session && weatherCoupled()){
        // Cross-sector travel keeps global controls but must not turn the
        // previous sector's measured wind into the new boundary forcing.
        Params::I().set("wind.speed",air.now.wind);
        Params::I().set("wind.angle",air.now.heading);
    }
    writeDescriptors();
    shadowDirty = true;
    return true;
}

} // namespace tl
