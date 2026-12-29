#include "sim/mission.h"
#include "core/params.h"
#include "physics/engine/orbit.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <locale>

namespace tl {

void defineMissionParams() {
    auto& p=Params::I();
    p.define("mission.altitude",360000,"m","Initial equatorial platform altitude",160000,2e6);
    p.define("mission.payload",320,"kg","Survey instrument mass",100,1500);
    p.define("mission.array",2,"m2","Photovoltaic panel area",0,20);
    p.define("mission.burn",40,"s","First ignition time since deployment",0,86400);
    p.define("mission.delay",120,"s","Coast duration after stage release",0,86400);
    p.define("mission.pitch",0,"deg","Outward pitch relative to the orbital tangent",-45,45);
    p.define("mission.sample",10,"s","CSV sample period",1,600);
    for(int i=1;i<=2;++i) {
        std::string key="mission.stage"+std::to_string(i);
        p.define(key+".dry",i==1?45:28,"kg","Stage structure mass",1,500);
        p.define(key+".fuel",i==1?14:9,"kg","Initial stage propellant",0,60);
        p.define(key+".thrust",i==1?750:300,"N","Rated vacuum thrust",10,1500);
        p.define(key+".exhaust",i==1?2800:3100,"m/s","Effective exhaust speed",500,5000);
    }
}

int runMission(uint32_t seed, const std::string& path, double seconds) {
    using namespace phys;
    using namespace phys::orbit;
    if(path.empty() || !std::isfinite(seconds) || seconds<1 || seconds>86400) {
        std::fprintf(stderr,"Expected a CSV path and a duration from 1 to 86400 seconds.\n");
        return 1;
    }
    auto& p=Params::I();
    const auto params=p.list("mission.");
    if(params.empty()) return 1;
    for(auto* entry:params) {
        if(!std::isfinite(entry->value) || entry->value<entry->softMin || entry->value>entry->softMax){
            std::fprintf(stderr,"Invalid mission parameter %s\n",entry->path.c_str());
            return 1;
        }
    }
    auto system=System::generate(seed);
    const double initial=system.energyJ();
    Surveyor craft;
    craft.payloadKg=p.get("mission.payload");
    craft.arrayM2=p.get("mission.array");
    craft.burnStart=p.get("mission.burn");
    craft.secondDelay=p.get("mission.delay");
    craft.pitch=p.get("mission.pitch")*wgs84::deg;
    for(unsigned i=0;i<craft.stages.size();++i) {
        auto key="mission.stage"+std::to_string(i+1);
        craft.stages[i]={p.get(key+".dry"),p.get(key+".fuel"),p.get(key+".thrust"),p.get(key+".exhaust")};
    }
    craft.deploy(system,p.get("mission.altitude"));
    std::ofstream out(path,std::ios::binary);
    if(!out){ std::fprintf(stderr,"Cannot write mission CSV %s\n",path.c_str()); return 4; }
    out.imbue(std::locale::classic());
    out<<"time_s,x_m,y_m,z_m,vx_mps,vy_mps,vz_mps,altitude_m,stage,mass_kg,spent_kg,released_kg,"
         "delta_v_mps,irradiance_Wm2,battery_J,blackout_s,skin_K,drag_work_J,star_distance_m,"
         "moon_distance_m,system_energy_drift,surface_contact\n"<<std::setprecision(16);
    // Sample on whole-second boundaries so output cadence cannot change dynamics.
    const double cadence=std::round(p.get("mission.sample"));
    while(out) {
        const auto r=craft.position, v=craft.velocity;
        const auto origin=system.bodies[System::Home].position+r;
        out<<craft.elapsed<<','<<r.x<<','<<r.y<<','<<r.z<<','<<v.x<<','<<v.y<<','<<v.z<<','
           <<craft.altitude(system)<<','<<craft.active+1<<','<<craft.mass()<<','<<craft.fuelUsedKg<<','
           <<craft.releasedKg<<','<<craft.deltaV<<','<<system.irradiance(r)<<','<<craft.batteryJ<<','
           <<craft.blackoutSeconds<<','<<craft.temperatureK<<','<<craft.dragWorkJ<<','
           <<length(system.bodies[System::Star].position-origin)<<','
           <<length(system.bodies[System::Moon].position-origin)<<','
           <<(system.energyJ()-initial)/std::abs(initial)<<','<<int(craft.surfaceContact)<<'\n';
        if(craft.elapsed>=seconds || craft.surfaceContact) break;
        const double prev=craft.elapsed;
        craft.advance(system,std::min(cadence,seconds-prev));
        if(!(craft.elapsed>prev) || !std::isfinite(length(craft.position)+craft.temperatureK)) return 3;
    }
    out.close();
    if(!out) return 4;
    std::fprintf(stderr,"[mission] seed=%u star=%.0fK age=%.3gyr elapsed=%.3fs altitude=%.3fm "
                 "deltaV=%.3fm/s battery=%.0fJ energy_drift=%.3g\n",
                 seed,system.starTemperatureK,system.ageYr,craft.elapsed,craft.altitude(system),
                 craft.deltaV,craft.batteryJ,(system.energyJ()-initial)/std::abs(initial));
    return 0;
}
} // namespace tl
