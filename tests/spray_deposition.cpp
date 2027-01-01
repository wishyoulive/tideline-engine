// Exercise both ends of the weather boundary, including long render
// frames, a manual precipitation override and a freshwater reset.
#include "core/params.h"
#include "render/renderer.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;
using H=phys::Hydrology;
int main(){
    auto& p=Params::I();
    auto define=[&](const char* name,double value){ p.define(name,value,"1","",-1,4000); };
    define("physics.gpu",1);
    define("physics.live",1);
    define("weather.live",1);
    define("weather.airTempC",24);
    define("weather.humidity",1);
    define("weather.timeScale",90);
    define("weather.nuclei",18);
    define("weather.precipitation",-1);
    define("sky.clouds",.95);
    define("sky.cloud.base",325);
    define("ocean.temperatureC",29);
    define("ocean.salinity",35);
    define("wind.speed",6);
    define("swash.enabled",0);
    define("shadow.size",512);
    define("foliage.density",0);
    define("surface.groundwater",0);
    define("surface.chemistry",0);
    define("surface.energy",0);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    Renderer r;
    assert(r.init(gpu,world,160,90,"",true));
    r.initSwash("beach",0);
    auto& h=r.hydrologyState();
    const auto& a=r.atmosphere();
    assert(r.weatherCoupled() && a.now.saltUgM3>0 && a.now.aerosolOpticalDepth>0);
    // Isolate the upper beach from the larger direct splash droplets.
    double area=0;
    for(auto& y:h.terrain) if(y>=0){ y=2; area+=H::dx*H::dx; }
    assert(area>0 && area<H::count*H::dx*H::dx);
    r.stepSwash(0,.025f);
    assert(h.budget.marineSalt==0);
    double t=.025;
    for(int i=0;i<40;++i){
        t+=.375;
        r.stepSwash(t,.375f);
    }
    auto sprayed=a.aerosolBudget();
    const auto water=h.budget.precipitation;
    const auto salt=h.budget.marineSalt;
    auto dose=[&](double kgM2){ return kgM2*area*1000; };
    assert(sprayed.suppliedWetKgM2>0 && sprayed.dryKgM2>0);
    assert(std::abs(salt-dose(sprayed.dryKgM2+sprayed.suppliedWetKgM2))<1e-9);
    assert(std::abs(water-(a.sum.suppliedLiquid+a.sum.suppliedSnow)*H::count*H::dx*H::dx)<1e-8);
    p.set("weather.precipitation",0);
    for(int i=0;i<6;++i){
        t+=.5;
        r.stepSwash(t,.5f);
    }
    const auto clear=a.aerosolBudget();
    assert(clear.dryKgM2>sprayed.dryKgM2 && clear.suppliedWetKgM2>sprayed.suppliedWetKgM2);
    assert(h.budget.precipitation==water);
    assert(std::abs(h.budget.marineSalt-salt-dose(clear.dryKgM2-sprayed.dryKgM2))<1e-9);
    p.set("ocean.salinity",0);
    r.initSwash("beach",0);
    r.stepSwash(1,.5f);
    assert(a.now.saltUgM3==0 && a.now.aerosolOpticalDepth==0 && h.budget.marineSalt==0);
    r.shutdown();
    gpu.shutdown();
    std::printf("PASS marine air delivered %.8g g salt and %.6g kg rain/snow, override and fresh source\n",
                salt,water);
}
