#include "physics/engine/material_column.h"
#include "physics/engine/hydrology.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>

using namespace tl::phys;
using Cell=Hydrology::Cell;
using M=ColumnMaterial;

static void near(double actual,double expected,double tolerance=1e-10) {
    if(!(std::abs(actual-expected)<=tolerance)) {
        std::fprintf(stderr,"expected %.17g, got %.17g, tolerance %.3g\n",expected,actual,tolerance);
        std::abort();
    }
}

static ColumnForcing insulated() {
    ColumnForcing f;
    f.atmosphere=false;
    return f;
}

static ColumnFlux step(MaterialColumn& s,M m,Cell& c,const ColumnForcing& f,double dt) {
    // Evaluate the production and audited paths from the same state.
    auto sFast=s;
    auto cFast=c;
    auto fast=advanceMaterialColumn<false>(sFast,m,cFast,f,dt);
    const auto before=c;
    const double q=s.chargeCm2;
    const double energy=columnEnergyJm2(s,m,c);
    auto x=advanceMaterialColumn(s,m,c,f,dt);
    near(sFast.surfaceC,s.surfaceC,1e-12);
    near(sFast.deepC,s.deepC,1e-12);
    near(sFast.chargeCm2,s.chargeCm2,1e-18);
    near(cFast.water,c.water,1e-12);
    near(cFast.snow,c.snow,1e-12);
    near(fast.netHeatJm2,x.netHeatJm2,1e-9);
    near(fast.jouleJm2,x.jouleJm2,1e-12);
    near(fast.evaporationKgM2,x.evaporationKgM2,1e-14);
    near(fast.conductivitySm,x.conductivitySm,1e-12);
    near(fast.potentialV,x.potentialV,1e-9);
    near(x.waterErrorKgM2,0,1e-12);
    near(x.saltErrorGm2,0,1e-10);
    near(x.energyErrorJm2,0,6e-8);
    near(x.chargeErrorCm2,0,1e-18);
    // Reassemble boundary terms separately from the integrator's residuals.
    const double heat=x.radiationJm2+x.sensibleJm2+x.vaporJm2+x.precipitationJm2+dt*f.heatWm2;
    near(heat,x.netHeatJm2,1e-8);
    near(columnEnergyJm2(s,m,c)-energy,heat+x.electricalWorkJm2,6e-8);
    near(s.chargeCm2+x.groundChargeCm2,q+dt*f.currentAm2,1e-18);
    near(c.water+c.snow+x.evaporationKgM2,before.water+before.snow,1e-12);
    near(x.crustGm2+x.dissolvedGm2,before.salt,1e-10);
    assert(before.salt==c.salt && before.soil==c.soil && before.brine==c.brine);
    assert(c.water>=0 && c.snow>=0 && x.crustGm2>=0 && x.dissolvedGm2>=0);
    assert(x.conductivitySm>0 && x.jouleJm2>=0);
    if(!f.marine && c.water>1e-12 && c.snow>1e-12) near(s.surfaceC,x.freezingC,1e-9);
    return x;
}

static void heat() {
    Cell c;
    MaterialColumn s{25,5};
    auto f=insulated();
    // Two isolated finite volumes conduct to a common capacity-weighted mean.
    const double mean=(25+12*5)/13.0;
    for(int k=0;k<120;++k) {
        const double prev=s.surfaceC, prevDeep=s.deepC;
        auto x=step(s,M::Sand,c,f,3600);
        assert(s.surfaceC<=prev+1e-12 && s.deepC>=prevDeep-1e-12 && s.surfaceC>=s.deepC-1e-12);
        near(x.conductionJm2,13300*(prev-s.surfaceC),1e-8);
        near(x.conductionJm2,159600*(s.deepC-prevDeep),1e-8);
    }
    near(s.surfaceC,mean);
    near(s.deepC,mean);

    auto sunlight=[&](M m) {
        MaterialColumn col;
        f.solarWm2=800;
        auto x=step(col,m,c,f,1);
        assert(x.radiationJm2>0 && col.surfaceC>15);
        return col.surfaceC;
    };
    const double sand=sunlight(M::Sand), soil=sunlight(M::Soil);
    const double rock=sunlight(M::Rock), water=sunlight(M::Water);
    assert(soil>sand && sand>rock && rock>water);
}

static void phases() {
    auto f=insulated();
    MaterialColumn s{0,0};
    Cell c;
    c.water=2;
    f.heatWm2=-0.30*w3d::Lf0;
    auto x=step(s,M::Sand,c,f,1);
    near(s.surfaceC,0);
    near(c.water,1.70);
    near(x.frozenKgM2,0.30);
    f.heatWm2*=-1;
    step(s,M::Sand,c,f,1);
    near(c.water,2);
    near(c.snow,0);
    f.heatWm2=-3*w3d::Lf0;
    step(s,M::Sand,c,f,1);
    assert(s.surfaceC<0);
    near(c.snow,2);

    // Set the exact enthalpy needed to reach each liquidus breakpoint and
    // both branches of the eutectic plateau, including solid salt formation.
    auto equilibrium=[&](double liquid,double temperature) {
        Cell b;
        b.water=2;
        b.salt=35;
        MaterialColumn col{temperature,temperature};
        const double precipitated=std::max(0.0,35-360*liquid);
        f.heatWm2=-(2-liquid)*(w3d::Lf0+(w3d::Cl-w3d::Ci)*temperature)
                  -precipitated*(3900/58.44277);
        auto flux=step(col,M::Sand,b,f,1);
        near(b.water,liquid);
        near(col.surfaceC,temperature);
        near(flux.crustGm2,precipitated);
        f.heatWm2=0;
        step(col,M::Sand,b,f,1);
        near(b.water,liquid);
        near(col.surfaceC,temperature);
    };
    equilibrium(0.965,-1.9081);
    equilibrium(0.315,-6.1158);
    equilibrium(35.0/233-0.035,-21.1);
    equilibrium(0.10,-21.1);
    equilibrium(0.05,-21.1);

    Cell fresh, saline;
    fresh.water=saline.water=0.965;
    saline.salt=35;
    MaterialColumn a{-1,-1}, b=a;
    step(a,M::Sand,fresh,f,1);
    auto brine=step(b,M::Sand,saline,f,1);
    near(brine.salinity,35);
    near(brine.freezingC,-1.9081);
    assert(saline.snow==0 && fresh.snow>0);
}

static void exchange() {
    auto f=insulated();
    MaterialColumn s{20,20};
    Cell c;
    c.salt=72;
    c.water=0.1;
    f.rainKgM2s=0.1;
    f.airC=20;
    auto rain=step(s,M::Sand,c,f,1);
    near(c.water,0.1); // precipitation was supplied by the transport step
    near(rain.crustGm2,36);
    near(rain.precipitationJm2,-36*3900/58.44277);
    assert(s.surfaceC<20);
    f.rainKgM2s=0;
    auto settled=step(s,M::Sand,c,f,1);
    near(settled.precipitationJm2,0);

    auto vapor=[&](double water,double salt,double humidity,double wind) {
        Cell b;
        b.water=water;
        b.salt=salt;
        MaterialColumn col{20,20};
        ColumnForcing air;
        air.airC=air.skyC=20;
        air.humidity=humidity;
        air.windMs=wind;
        const auto x=step(col,M::Sand,b,air,1);
        if(x.evaporationKgM2>0) assert(col.surfaceC<20);
        if(x.evaporationKgM2<0) assert(col.surfaceC>20);
        return x;
    };
    near(vapor(1,0,1,4).evaporationKgM2,0);
    near(vapor(0,100,0.7,4).evaporationKgM2,0);
    assert(vapor(0,100,0.8,4).evaporationKgM2<0);
    const auto dry=vapor(1,0,0.2,4);
    assert(dry.evaporationKgM2>vapor(1,0,0.2,0).evaporationKgM2);
    assert(dry.evaporationKgM2>vapor(1,35,0.2,4).evaporationKgM2);
    const auto last=vapor(1e-7,4,0,40);
    near(last.evaporationKgM2,1e-7);
    near(last.crustGm2,4);

    f={};
    f.airC=8; f.humidity=0.9; f.skyC=-8;
    c={}; s={-8,-8};
    auto frost=step(s,M::Rock,c,f,1);
    assert(c.snow>0 && c.water==0 && frost.vaporJm2>0);
    f.airC=f.skyC=s.surfaceC;
    f.humidity=0;
    const double start=c.snow;
    auto sublimation=step(s,M::Rock,c,f,1);
    assert(c.snow<start && sublimation.evaporationKgM2>0 && sublimation.vaporJm2<0);

    // Submerged mass goes through the ocean/hydrology interface only.
    c={}; c.water=0.1; c.snow=0.3; c.salt=4;
    s={2,2}; f.marine=true; f.seaC=18;
    auto sea=step(s,M::Rock,c,f,10);
    assert(c.water==0.1 && c.snow==0.3 && sea.evaporationKgM2==0);
    assert(s.surfaceC>2 && s.surfaceC<18 && sea.salinity==35);
}

static void electrical() {
    auto f=insulated();
    Cell c;
    MaterialColumn s;
    const auto dry=inspectMaterialColumn(s,M::Sand,c,f);
    const double eps=4*Constants::eps0;
    const double tau=eps/dry.conductivitySm;
    const double q=eps*1e6;
    s.chargeCm2=q;
    auto discharge=step(s,M::Sand,c,f,tau);
    near(s.chargeCm2,q*std::exp(-1.0),1e-17);
    near(discharge.jouleJm2,q*q*0.1/(2*eps)*(1-std::exp(-2.0)));
    near(discharge.potentialV,1e5*std::exp(-1.0),1e-9);
    assert(s.surfaceC>15);

    s={};
    f.currentAm2=-1e-6;
    const double dt=tau*1.5;
    auto charged=step(s,M::Sand,c,f,dt);
    const double expectedQ=f.currentAm2*tau*(1-std::exp(-1.5));
    near(s.chargeCm2,expectedQ,1e-17);
    const double work=f.currentAm2*f.currentAm2*0.1/dry.conductivitySm*(dt-expectedQ/f.currentAm2);
    near(charged.electricalWorkJm2,work);
    near(charged.jouleJm2,work-expectedQ*expectedQ*0.1/(2*eps));
    assert(charged.potentialV<0);
    f.currentAm2=0;
    const double prev=s.chargeCm2;
    auto tiny=step(s,M::Sand,c,f,1e-12);
    near(tiny.groundChargeCm2,prev*(-std::expm1(-1e-12/tau)),1e-29);

    s={};
    c.soil=5;
    auto damp=inspectMaterialColumn(s,M::Sand,c,f);
    c.brine=150;
    auto salty=inspectMaterialColumn(s,M::Sand,c,f);
    assert(salty.conductivitySm>damp.conductivitySm && damp.conductivitySm>dry.conductivitySm);
    f.marine=true;
    f.currentAm2=1e-6;
    auto sea=inspectMaterialColumn(s,M::Sand,c,f);
    near(sea.conductivitySm,4.2914);
    auto stiff=step(s,M::Sand,c,f,0.1);
    near(stiff.potentialV,0.1*f.currentAm2/4.2914,1e-18);
    assert(stiff.jouleJm2>0);
}

static void convergence() {
    auto run=[](double dt) {
        MaterialColumn s{10,12};
        ColumnForcing f;
        f.airC=18; f.humidity=0.4; f.solarWm2=800; f.windMs=4;
        Cell c;
        c.water=3; c.salt=35;
        const double initial=columnEnergyJm2(s,M::Soil,c);
        double heat=0, water=0;
        for(int i=0;i<int(360/dt);++i) {
            auto x=step(s,M::Soil,c,f,dt);
            heat+=x.netHeatJm2;
            water+=x.evaporationKgM2;
        }
        near(columnEnergyJm2(s,M::Soil,c)-initial,heat,1e-5);
        near(c.water+water,3,1e-11);
        return s.surfaceC;
    };
    const double a=run(0.1), b=run(0.05), c=run(0.025);
    assert(std::abs(b-c)<0.6*std::abs(a-b) && std::abs(a-c)<0.01);
}

static void stress() {
    Cell c;
    c.water=1;
    MaterialColumn s;
    ColumnForcing f;
    const double nan=std::numeric_limits<double>::quiet_NaN();
    for(double dt:{0.,-1.,nan,std::numeric_limits<double>::infinity()}) {
        const auto x=advanceMaterialColumn(s,M::Sand,c,f,dt);
        assert(c.water==1 && s.surfaceC==15 && x.evaporationKgM2==0);
    }
    std::mt19937 rng(239);
    auto u=[&](double a,double b) { return std::uniform_real_distribution<double>(a,b)(rng); };
    double maxE=0, maxW=0, maxS=0, maxQ=0;
    for(int i=0;i<30000;++i) {
        s={u(-60,50),u(-10,40),u(-1e-5,1e-5)};
        c={u(0,20),u(0,20),u(0,4000),u(0,5),u(0,500)};
        if(i%5==1) c.salt=0;
        if(i%3==1) c.water=0;
        if(i%4==1) c.snow=0;
        if(i%7==1) c.salt=std::pow(10,u(-15,2));
        f.windMs=u(0,40); f.airC=u(-30,40); f.solarWm2=u(0,1200); f.skyC=u(-45,25);
        f.heatWm2=u(-10000,10000); f.currentAm2=u(-1e-7,1e-7); f.humidity=u(0,1);
        f.marine=i%11==0;
        auto x=step(s,M(i%4),c,f,std::pow(10,u(-9,1.8)));
        maxE=std::max(maxE,std::abs(x.energyErrorJm2));
        maxW=std::max(maxW,std::abs(x.waterErrorKgM2));
        maxS=std::max(maxS,std::abs(x.saltErrorGm2));
        maxQ=std::max(maxQ,std::abs(x.chargeErrorCm2));
    }
    std::printf("Max residuals per m² over 30000 columns  %.3g J, %.3g kg water, %.3g g salt, %.3g C\n",
                maxE,maxW,maxS,maxQ);
}

int main() {
    heat();
    phases();
    exchange();
    electrical();
    convergence();
    stress();
    std::puts("PASS material heat, phase equilibrium, salt, vapor, electrical work, budgets and convergence");
}
