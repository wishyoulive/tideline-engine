// Exercise the live rock geometry, finite-volume gas paths and fluid ledger.
#include "physics/engine/fracture_gas.h"
#include "physics/engine/weather3d.h"
#include "world/world.h"
#include <cassert>
#include <cstdio>
#include <random>

using namespace tl;
using namespace tl::phys;
namespace {
double peakError=0;
int checks=0;
void audit(const FractureGas& g,const GasFlux& f){
    assert(f.accepted);
    GasInventory q=g.inventory();
    double error=std::max({std::abs(f.airErrorKg)/std::max(1e-12,q.airKg),
                          std::abs(f.waterErrorKg)/std::max(1.,q.waterKg),
                          std::abs(f.saltErrorKg)/std::max(1.,q.saltKg),
                          std::abs(f.energyErrorJ)/q.energyJ});
    assert(std::isfinite(error) && error<1e-10);
    assert(f.saturation>=0 && f.saturation<1 && f.bubbleKg>=0);
    assert(f.pressurePa>0 && f.pressurePa<1e6);
    assert(FractureGas::validSnapshot(g.snapshot()));
    ++checks;
    peakError=std::max(peakError,error);
}

void sealed(const RockRec& source,const MaterialRec& material){
    // Two partially intersecting equal pockets. Their scaled intersection
    // is two spherical caps of height r/2 in the normalized rock frame.
    RockRec r=source;
    r.cavity=mk4(0.125f,0,0,0.125f);
    r.cavity2=mk4(0.25f,0,0,0.125f);
    FractureGas g;
    g.reset(r,material);
    const auto a=r.radiiRot;
    const double radius=0.125,h=radius/2;
    double expected=2*w3d::kPi*(4*radius*radius*radius/3-h*h*(radius-h/3))*a.x*a.y*a.z;
    assert(std::abs(g.inventory(1).voidM3-expected)<1e-15 && g.inventory(2).voidM3==0);
    // A contained pocket displaces no additional volume.
    r.cavity2=mk4(0.125f,0,0,0.04f);
    g.reset(r,material);
    double one=g.inventory().voidM3;
    r.cavity2={};
    g.reset(r,material);
    assert(one==g.inventory().voidM3);

    GasBoundary b;
    b.insulated=b.sealed=true;
    auto state=g.snapshot();
    state[4]*=1.45;
    state[7]+=20;
    assert(g.restore(state));
    auto before=g.inventory();
    auto p=g.pressurePa(1),t=g.temperatureC(1),mass=g.inventory(1).airKg;
    for(int j=0;j<40;++j) audit(g,g.advance(0.1,b));
    auto end=g.inventory();
    assert(g.inventory(1).airKg<mass && g.temperatureC(1)<t);
    assert(g.pressurePa(1)<p && g.pressurePa()>101325);
    assert(std::abs(end.airKg-before.airKg)<1e-13 && std::abs(end.energyJ-before.energyJ)<1e-5);

    // Sealed rigid gas, only the integrated heater can increase energy.
    r.cavity={};
    g.reset(r,material);
    before=g.inventory();
    b.heatW=25000;
    auto f=g.advance(3,b);
    audit(g,f);
    assert(f.airOutKg==0 && f.bubbleKg==0 && f.waterInKg==0);
    assert(std::abs(f.heatInJ-75000)<1e-9 && std::abs(g.inventory().energyJ-before.energyJ-75000)<1e-5);
    assert(std::abs(g.pressurePa()/101325-(g.temperatureC()+w3d::T0C)/(15+w3d::T0C))<1e-12);
}

void convergence(RockRec r,const MaterialRec& sandstone){
    // Independent isothermal solution of compressible Darcy flow from
    // a storage volume V to Pa. A finite wall has a small cooling term.
    r.mass.w=sandstone.p[0].w;
    r.cavity=r.cavity2={};
    double radius=std::cbrt(double(r.radiiRot.x)*r.radiiRot.y*r.radiiRot.z);
    double area=4*w3d::kPi*radius*radius*(double(r.centerRad.y)+r.radiiRot.y-r.pad[0].x)/(2*r.radiiRot.y);
    double path=sandstone.p[1].x*area/(0.5*radius);
    double volume=double(r.mass.w)*r.mass.x;
    constexpr double pa=101325, p0=140000, duration=1.6;
    double ratio=(p0-pa)/(p0+pa)*std::exp(-path*pa*duration/(1.82e-5*volume));
    double reference=pa*(1+ratio)/(1-ratio);
    double prev=1e9;
    for(int n:{16,32,64,128,256}){
        FractureGas g;
        GasBoundary b;
        b.insulated=true;
        g.reset(r,sandstone,15,p0);
        for(int j=0;j<n;++j){
            auto f=g.advance(duration/n,b);
            audit(g,f);
            assert(f.airOutKg>0 && f.bubbleKg==0 && f.waterInKg==0);
        }
        double error=std::abs(g.pressurePa()-reference);
        assert(error<0.53*prev && g.temperatureC()<15);
        prev=error;
    }
    assert(prev<20);
    std::printf("Darcy pressure error at 160 Hz %.3f Pa vs %.3f Pa isothermal reference\n",prev,reference);

    // With an open vent, cold water displaces gas. Resolve enthalpy and
    // the simultaneous bubble flux as the time step is halved.
    r.cavity=mk4(0,0.4f,0,0.12f);
    r.pad[0].w=1;
    r.pad[0].z=1;
    r.pad[1]=mk4(0,1,0,0.3f);
    double lastP=0,lastWet=0,dp=1e9,ds=1e9;
    for(int n:{64,128,256,512}){
        FractureGas g;
        GasBoundary b;
        g.reset(r,sandstone);
        b.waterLevel=2.1;
        b.waterC=4.5;
        double bubbles=0;
        for(int j=0;j<n;++j){
            auto f=g.advance(duration/n,b);
            audit(g,f);
            bubbles+=f.bubbleKg;
        }
        assert(bubbles>0 && g.temperatureC(1)<10 && g.saturation(1)>0.5);
        double p=g.pressurePa(1),wet=g.saturation(1);
        assert(std::abs(p-lastP)<0.65*dp && std::abs(wet-lastWet)<0.65*ds);
        dp=std::abs(p-lastP);
        ds=std::abs(wet-lastWet);
        lastP=p;
        lastWet=wet;
    }
    std::printf("Flooded vent 160 to 320 Hz pressure change %.3f Pa, fill change %.6f\n",dp,ds);
}

void strike(World& w){
    auto& r=w.rocks.front();
    const auto& material=w.materialRec(int(r.ident.y));
    r.cavity=mk4(0,0.4f,0,0.12f);
    r.cavity2={};
    FractureGas g;
    g.reset(r,material);
    GasBoundary b;
    b.waterLevel=1.5;
    b.availableWaterKg=1e-6;
    auto f=g.advance(0.1,b);
    audit(g,f);
    assert(f.waterInKg>0 && f.waterInKg<=1.000001e-6);
    assert(std::abs(f.saltInKg/f.waterInKg-35./965)<1e-12);
    b.availableWaterKg=0;
    f=g.advance(0.1,b);
    audit(g,f);
    assert(f.waterInKg==0);
    b.availableWaterKg=-1;
    double reference=0;
    for(int i=0;i<4 && reference==0;++i){
        double p0=g.pressurePa();
        auto old=g.inventory(1);
        float t=rockSurfaceRadius(r,{0,1,0});
        auto chip=fractureRock(w,0,{0,r.centerRad.y+t*r.radiiRot.y,0},240);
        assert(chip.massKg>0);
        reference=chip.ventedAirKg;
        f=g.recut(r,material,b);
        audit(g,f);
        assert(f.chipJ>0 && f.bubbleKg>0 && f.waterInKg<0 && f.saltInKg<0);
        assert(std::abs(p0-g.pressurePa())<1e-8 && g.inventory(1).airKg==old.airKg);
    }
    assert(reference>0 && int(r.pad[0].w)==1);
    // Replaying the same geometry cannot release the same gas twice.
    f=g.recut(r,material,b);
    audit(g,f);
    assert(f.airOutKg==0 && f.bubbleKg==0 && f.chipJ==0);

    double total=0;
    auto start=g.inventory();
    for(int i=0;i<20;++i){
        f=g.advance(0.1,b);
        audit(g,f);
        total+=f.bubbleKg;
    }
    assert(total>0.0001 && std::abs(start.airKg-g.inventory().airKg-total)<1e-12);
    assert(g.saturation(1)>0.3 && g.pressurePa(1)>b.pressurePa);
    auto saved=g.snapshot();
    auto badForcing=b;
    badForcing.heatW=1e14;
    auto rejected=g.advance(0.1,badForcing);
    assert(!rejected.accepted && rejected.airOutKg==0 && rejected.waterInKg==0 && rejected.heatInJ==0);
    badForcing=b;
    badForcing.pressurePa=NAN;
    assert(!g.advance(0.1,badForcing).accepted && !g.advance(-1,b).accepted);
    auto wrong=r;
    wrong.cavity.w*=2;
    assert(!g.recut(wrong,material,b).accepted && g.snapshot()==saved);
    FractureGas replay;
    replay.reset(r,material);
    assert(replay.restore(saved));
    for(int k=0;k<12;++k){
        auto broken=saved;
        broken[k]=NAN;
        assert(!replay.restore(broken) && replay.snapshot()==saved);
    }
    auto bad=saved;
    bad[1]=1e6;
    assert(!replay.restore(bad));
    bad=saved;
    bad[4]=-1;
    assert(!replay.restore(bad));
    assert(!replay.restore(std::span(saved).first(11)) && replay.snapshot()==saved);
    b.waterLevel=-1;
    auto high=g.inventory();
    for(int i=0;i<40;++i){
        f=g.advance(0.1,b);
        audit(g,f);
        auto other=replay.advance(0.1,b);
        assert(g.snapshot()==replay.snapshot() && f.airOutKg==other.airOutKg);
    }
    assert(g.inventory().airKg>high.airKg && g.inventory().waterKg<high.waterKg);
    std::printf("Breach released %.6f g of bubbles over 2 s. Repeatable drainage and refill.\n",1000*total);
}

void pressureStress(){
    World w;
    w.heights.resize(World::HM*World::HM);
    std::mt19937 rng(862566);
    auto u=[&](double a,double b){ return std::uniform_real_distribution<double>(a,b)(rng); };
    for(int k=0;k<24;++k){
        float r=float(std::pow(10.,u(-2.2,0.6)));
        w.boulders.push_back({0,0,r,float(r*u(.12,1.8)),float(r*u(.4,2)),.3f,uint32_t(rng()),4});
    }
    buildRockSpecs(w);
    for(auto& r:w.rocks){
        if(rng()%2) r.pad[0].w=3;
        if(rng()%2){ r.pad[0].z=1; r.pad[1]=mk4(0,1,0,.25f); }
        FractureGas g;
        g.reset(r,w.materialRec(int(r.ident.y)),u(-10,70),u(60000,140000));
        for(int k=0;k<240;++k){
            GasBoundary b;
            b.airC=u(-10,70);
            b.waterC=u(-1,30);
            b.windMs=u(0,50);
            b.gravity=k%5?u(1,20):0;
            b.waterLevel=k%4?u(-2,8):-1e6;
            b.salinity=u(0,250);
            b.wetness=k%4?u(0,1):0;
            b.pressurePa=u(40000,180000);
            b.availableWaterKg=k%3?u(0,1):-1;
            auto f=g.advance(k%3?0.1:std::pow(10.,u(-5,0.4)),b);
            audit(g,f);
            assert(g.restore(g.snapshot()) && f.pressurePa<500000);
            assert(b.availableWaterKg<0 || f.waterInKg<=b.availableWaterKg+1e-12);
        }
    }
}
} // namespace

int main(){
    World w;
    w.heights.resize(World::HM*World::HM);
    w.boulders.push_back({0,0,0.58f,0.46f,0.32f,0.3f,123,4});
    buildRockSpecs(w);
    const RockRec& r=w.rocks.front();
    sealed(r,w.materialRec(int(r.ident.y)));
    convergence(r,w.materialRec(MAT_SANDSTONE));
    strike(w);
    pressureStress();
    std::printf("%d fracture gas ledgers checked, peak normalized residual %.3g\n",checks,peakError);
}
