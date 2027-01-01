#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include "physics/engine/provision_exchange.h"
#include "physics/engine/oxygen.h"

namespace tl {
namespace {
using namespace phys;
V3 point(rd::Vec3 p){ return {float(p.x),float(p.y),float(p.z)}; }
rd::Vec3 vec(V3 p){ return {p.x,p.y,p.z}; }
int cellAt(float x,float z){
    const double a=(x-SWASH_X0)/Hydrology::dx,b=(z-SWASH_Z0)/Hydrology::dx;
    if(!(a>=0 && a<Hydrology::nx && b>=0 && b<Hydrology::nz)) return -1;
    return int(b)*Hydrology::nx+int(a);
}
const char* drink(Player& p){
    using S=Player::Sip;
    switch(p.drink()){
        case S::Empty: return "No liquid left";
        case S::Frozen: return "Frozen solid. Warm it by a fire";
        case S::Hot: return "Too hot. Let it cool";
        case S::Full: return "Too full to drink";
        case S::Chewing: return "Finish swallowing first";
        case S::Salty: return "Drank salt water. Salt costs water to clear";
        case S::Stale: return "Drank untreated water";
        case S::Drank: return "Took a drink";
    }
    return "Cannot drink";
}
}

double Renderer::carriedOrgans() const {
    double kg=0;
    for(const auto& p:foliage.detached) if(p.held || p.stowed) kg+=p.massKg;
    return kg;
}
bool Renderer::withinReach(const CameraState& cam,V3 target,double limit) const {
    const auto d=target-cam.pos;
    const float distance=length(d);
    if(!(distance<=limit)) return false;
    if(distance<.03f) return true;
    const auto direction=d/distance;
    RockMesh::Hit hit;
    if(rockAudioMesh.intersect(cam.pos,direction,distance-.015f,hit)) return false;
    if(rd::length(wood.reach(vec(cam.pos),vec(target),.015)-vec(target))>.03) return false;
    for(float t=.10f;t<distance-.04f;t+=.10f){
        const auto p=cam.pos+direction*t;
        if(world->heightAt(p.x,p.z)>p.y+.015f) return false;
    }
    return true;
}
CampAccess Renderer::campAccess(const Checkpoint& s,const CameraState& cam,bool rain) const {
    CampAccess a;
    double roof=2.15,fire=1.5;
    for(size_t i=0;i<s.work.camps.size();++i){
        const auto& c=s.work.camps[i];
        double& best=c.roof ? roof : fire;
        const double distance=std::hypot(c.x-cam.pos.x,c.z-cam.pos.z);
        if(distance>best || (!c.roof && !c.fuel)) continue;
        if(!withinReach(cam,{float(c.x),float(c.y+(c.roof?.85:.32)),float(c.z)},c.roof?2.4:2.15))
            continue;
        best=distance;
        if(c.roof){ a.shelter=int(i); a.timber=c.fuel; }
        else { a.fire=int(i); a.fuel=c.fuel; }
    }
    if(rain && a.shelter>=0){
        const auto& c=s.work.camps[a.shelter];
        for(const auto& n:c.membrane.nodes)
            if(n.attached && n.water>0 && n.pos.y>c.y+.35 && withinReach(cam,point(n.pos),1.65))
                a.rainKg+=n.water*n.area;
    }
    return a;
}

void Renderer::advanceCamp(Checkpoint& s,const CameraState& cam,double dt,PlayerEnvironment& env,double bodyY){
    const int fire=s.player.vessel.heating ? campAccess(s,cam).fire : -1;
    auto q=s.work.advance(dt,cam.pos.x,cam.pos.z,env,s.player,bodyY,
                          fire>=0 ? &s.work.camps[fire] : nullptr);
    if(weatherCoupled()){
        // Include these impulses in the next weather tick without adding
        // them to soil evaporation or consuming the catchment pulse twice.
        airWater-=q.vapourKg;
        airHeat-=q.airJ;
    }
}

const char* Renderer::useProvision(Checkpoint& s,const CameraState& cam,int action){
    auto& w=s.work;
    auto& v=s.player.vessel;
    const auto& p=Params::I();
    const double airC=precipitationNow().airTempC;
    const auto access=campAccess(s,cam);
    auto* stock=access.shelter>=0 ? &w.camps[access.shelter] : nullptr;
    const double extra=carriedOrgans();
    const double room=s.survival ? std::max(0.,Fieldwork::packLimit-w.load()-v.mass()-extra) : v.room();
    if(action==1){
        if(!v.nextCost()) return "Canteen already complete";
        if(s.survival && w.available(stock)<v.nextCost())
            return v.level ? "Upgrade needs 0.60 kg of timber" : "Bowl needs 0.35 kg of timber";
        if(!w.craft(v,!s.survival,airC,stock,extra)) return "Make room in the pack";
        if(stock) updateFieldwork(s,0);
        return v.level==1 ? "Carved a bowl" : "Fitted staves and lid";
    }
    if(action==6 || action==7){
        if(!stock) return "Move closer to a shelter";
        if(!w.transfer(*stock,action==6,v.mass()+extra))
            return action==6 ? "No timber or store full" : "No stock or pack full";
        updateFieldwork(s,0);
        return action==6 ? "Stacked timber under shelter" : "Collected timber";
    }
    if(!v.level) return "Carve a bowl first";
    if(action==3) return drink(s.player);
    if(action==4){
        if(v.heating){ v.heating=false; return "Removed from the fire"; }
        if(!v.contents.solvent()) return "Collect water first";
        if(access.fire<0) return "Stand near a lit fire";
        v.heating=true;
        return "Heating with fire stones. Stay close";
    }
    const bool pour=action==5;
    if(pour && !v.hasResidue()) return "Already empty";
    if(!pour && v.room()<ProvisionExchange::minKg) return "Vessel full";
    if(!pour && room<ProvisionExchange::minKg) return "Pack full";
    if(action==8){
        if(!stock) return "Move closer to a shelter";
        auto reachable=[&](rd::Vec3 pos){
            return pos.y>stock->y+.35 && withinReach(cam,point(pos),1.65);
        };
        if(!ProvisionExchange::rain(v,stock->membrane,room,airC,reachable))
            return "No rain in the fabric within reach";
        stageShelters(s,0);
        return "Wrung rainwater from the roof";
    }
    if(action!=2 && !pour) return "Unknown supply action";

    // The hand samples 0.85 m ahead. Open water uses the local estuary
    // blend where available and ocean forcing elsewhere, including offshore.
    const float yaw=radians(cam.yawDeg);
    const float x=cam.pos.x+.85f*std::sin(yaw),z=cam.pos.z-.85f*std::cos(yaw);
    const auto surface=surfaceAt(x,z);
    const int i=cellAt(x,z);
    const double tide=p.get("ocean.tide",0);
    const double oceanSalt=std::clamp(p.get("ocean.salinity",35),0.,265.);
    const bool sea=i>=0 && !catchment.terrain.empty() && catchment.terrain[i]<tide;
    const bool flow=surface.depth>.003;
    const double y=flow ? surface.elevation() : surface.bed;
    if(!withinReach(cam,{x,float(y+.018),z},2.35) || world->rockTopAt(x,z)>y+.025)
        return "Move within reach of clear ground or water";
    if(flow){
        if(pour){ v.empty(); return "Emptied into open water"; }
        const double salt=surface.river ? surface.salinity : oceanSalt;
        const double temp=surface.river ? surface.surfaceC : p.get("ocean.temperatureC",18);
        const double kg=std::min(room,v.room());
        auto q=WaterPortion::solution(kg,salt,temp,surface.river?.32:.08);
        q.traces=salt>0 ? carbonateSeawater(q.waterKg,salt) : carbonateRain(q.waterKg,temp);
        q.traces.oxygen=kg*DissolvedOxygen::saturation(temp,salt);
        if(!v.add(q)) return "Cannot collect here";
        return salt>15 ? "Collected salt water" : salt>1 ? "Collected brackish water" : "Collected river water";
    }
    if(i<0 || sea || catchment.cells.empty()){
        if(!pour) return "Face a puddle or move closer to water";
        v.empty();
        return "Emptied beyond the local catchment";
    }
    if(!ProvisionExchange::film(v,catchment,i,pour,room,{.seaSalinity=oceanSalt}))
        return pour ? "Cannot empty here" : "No pooled water in reach";
    catchmentDirty=true;
    return pour ? "Poured onto the ground" : "Scooped untreated surface water";
}
} // namespace tl
