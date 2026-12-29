#pragma once
#include "physics/engine/fracture_gas.h"
#include "physics/engine/water_impulse.h"
#include <array>
#include <vector>
#include <cmath>

namespace tl {

struct PoreLedger {
    // Integrated transfers, signed into pore space except dry air and bubbles.
    double waterKg=0,saltKg=0,energyJ=0,dryAirKg=0,bubbleKg=0;
    double pendingKg=0,emittedM3=0,unresolvedKg=0;
    void record(const phys::GasFlux& f){
        waterKg+=f.waterInKg;
        saltKg+=f.saltInKg;
        energyJ+=f.heatInJ;
        dryAirKg+=f.airOutKg;
        bubbleKg+=f.bubbleKg;
        pendingKg+=f.bubbleKg;
    }
};

struct PoreCheckpoint {
    phys::FractureGas::Snapshot cells{};
    PoreLedger flux;
};

struct PoreSite {
    phys::FractureGas gas;
    PoreLedger flux;
    struct Outlet { double x,z,depth; };
    std::array<Outlet,8> outlets{};
    int count=0;
    // Convert moles of released air to displacement at the receiving depth.
    // Injection radius follows a capillary/buoyancy balance and stays within
    // the range supported by the population solver.
    void release(std::vector<phys::WaterImpulse>& impulses,const phys::GasBoundary& b){
        if(flux.pendingKg<=0) return;
        double mass=flux.pendingKg;
        flux.pendingKg=0;
        if(!count){ flux.unresolvedKg+=mass; return; }
        double rho=1000+0.75*b.salinity;
        for(int j=0;j<count;++j){
            const auto& exit=outlets[j];
            double pressure=b.pressurePa+rho*b.gravity*exit.depth;
            double volume=mass*287.05*(gas.temperatureC()+273.15)/(count*pressure);
            // 0.16 mm effective pore throat. Smaller openings form smaller bubbles.
            double radius=std::clamp(std::cbrt(1.5*0.072*0.00016/(rho*std::max(0.01,b.gravity))),0.0001,0.002);
            double number=volume/(4.18879020478639*radius*radius*radius);
            impulses.push_back({exit.x,exit.z,0,0,0,volume,number});
            flux.emittedM3+=volume;
        }
    }
};

} // namespace tl
