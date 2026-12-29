#include "physics/engine/carbonate.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>
#include <random>
#include <vector>

namespace {
using namespace tl::phys;
#define CHECK(x) do { if(!(x)) { std::fprintf(stderr,"carbonate line %d failed: %s\n",__LINE__,#x); std::abort(); } } while(false)
constexpr double gasR=8.31446261815324;
int audited=0;
double peakC=0,peakCa=0,peakQ=0,peakE=0;

bool near(double a,double b,double tolerance) { return std::abs(a-b)<=tolerance; }
bool same(const CarbonateState& a,const CarbonateState& b) {
    return a.dic==b.dic && a.alkalinity==b.alkalinity && a.calcium==b.calcium &&
           a.calcite==b.calcite && a.gas==b.gas;
}

// Independent endpoint ledger. Recompute species from committed totals,
// including the final sensible temperature, without using flux residuals.
CarbonateFlux step(CarbonateState& s,CarbonateForcing& f,double dt) {
    const auto old=s;
    const double before=carbonateChemicalJm2(s,f), temp=f.tempC;
    auto x=advanceCarbonate(s,f,dt);
    CHECK(x.water.valid && validCarbonate(s));
    f.tempC=x.tempC;
    const auto w=inspectCarbonate(s,f);
    CHECK(w.valid && w.wet==x.water.wet && near(w.pH,x.water.pH,1e-8));
    if(!w.wet) {
        CHECK(same(old,s) && x.tempC==temp && x.heatJm2==0);
        return x;
    }
    const double mass=f.waterKgM2/(1-0.001*f.salinity);
    const double acid=w.bicarbonate+2*w.carbonate+w.borate+w.hydroxide-w.hydrogen-w.hf;
    const double c=(s.dic-old.dic)+(s.calcite-old.calcite)+(f.airDepthM>0?s.gas-old.gas:-x.absorbed);
    const double ca=(s.calcium-old.calcium)+(s.calcite-old.calcite);
    const double charge=(s.alkalinity-old.alkalinity)-2*(s.calcium-old.calcium);
    const double energy=(carbonateChemicalJm2(s,f)-before)+f.capacityJm2K*(f.tempC-temp)+x.bathJm2;
    CHECK(near((w.bicarbonate+w.co2+w.carbonate)*mass,s.dic,5e-13*(1+s.dic)));
    CHECK(near(acid*mass,s.alkalinity,5e-13*(1+std::abs(s.alkalinity))));
    CHECK(near(s.calcium-old.calcium,x.dissolved,1e-13*(1+s.calcium)));
    CHECK(near(s.dic-old.dic,x.absorbed+x.dissolved,1e-13*(1+s.dic)));
    CHECK(std::abs(c)<1e-12 && std::abs(ca)<1e-12 && std::abs(charge)<1e-12);
    CHECK(std::abs(energy)<2e-6 && std::abs(x.energyErrorJm2)<2e-6);
    CHECK(x.heatJm2==-x.reactionJm2);
    if(f.capacityJm2K==0) CHECK(x.bathJm2==x.heatJm2 && f.tempC==temp);
    else CHECK(x.bathJm2==0 && near(x.heatJm2,x.sensibleJm2,2e-6));
    if(f.airDepthM==0) CHECK(s.gas==old.gas);
    if(f.gasTransferMs==0) CHECK(x.absorbed==0);
    peakC=std::max(peakC,std::abs(c));
    peakCa=std::max(peakCa,std::abs(ca));
    peakQ=std::max(peakQ,std::abs(charge));
    peakE=std::max(peakE,std::abs(energy));
    ++audited;
    return x;
}

void referenceWaters() {
    CarbonateForcing f{.waterKgM2=1,.tempC=25};
    auto pure=inspectCarbonate({},f);
    CHECK(pure.valid && pure.wet && !pure.limited && near(pure.pH,7,0.005));
    auto rain=carbonateRain(1,25,42);
    auto w=inspectCarbonate(rain,f);
    CHECK(near(w.pH,5.6005,0.001) && near(w.pCO2Pa,42,1e-9));
    CHECK(near(w.co2,1.41186e-5,1e-10));
    CHECK(near(-std::log10(w.hydrogen*w.bicarbonate/w.co2),6.35,0.005));
    CHECK(near(-std::log10(w.hydrogen*w.carbonate/w.bicarbonate),10.33,0.005));

    f={.waterKgM2=0.965,.salinity=35,.tempC=25};
    auto sea=carbonateSeawater(0.965);
    CHECK(near(sea.dic,0.002,1e-14) && near(sea.alkalinity,0.0023,1e-14));
    auto b=inspectCarbonate(sea,f);
    CHECK(near(b.pH,8.05,0.01) && near(b.pCO2Pa,39.8,0.2));
    CHECK(near(b.omega,5.10,0.02) && near(b.bicarbonate,0.001777,2e-6));
    CHECK(near(sea.calcium*b.carbonate/b.omega,4.27e-7,1e-9));
    CHECK(near(-std::log10(b.hydrogen*b.bicarbonate/b.co2),5.851,0.001));
    CHECK(near(-std::log10(b.hydrogen*b.carbonate/b.bicarbonate),8.977,0.001));
    CHECK(b.borate>0 && b.hf>0 && b.hf<b.hydrogen);

    // A concentration near 3 M NaCl at 25 C. Convert mol/kg to a Bunsen
    // solubility ratio with representative brine density 1.11 kg/L.
    f.salinity=158;
    auto brine=inspectCarbonate(sea,f);
    const double ratio=(brine.co2/brine.pCO2Pa)/(w.co2/w.pCO2Pa)*1.11;
    CHECK(brine.limited && near(ratio,0.3776/0.7595,0.035));
    f.salinity=44;
    auto edge=inspectCarbonate(sea,f);
    f.salinity+=1e-7;
    auto extended=inspectCarbonate(sea,f);
    CHECK(!edge.limited && extended.limited && near(edge.pH,extended.pH,1e-8));
    CHECK(near(edge.pCO2Pa,extended.pCO2Pa,1e-6));
    CHECK(carbonateGasTransfer(0,25)==0);
    CHECK(near(carbonateGasTransfer(5,20),1.74e-5,5e-7));
    CHECK(carbonateGasTransfer(5,20,0)>carbonateGasTransfer(5,20,35));
}

void reactions() {
    CarbonateForcing f{.waterKgM2=1,.tempC=25};
    auto s=carbonateRain(1,25);
    s.calcite=0.1;
    const auto start=inspectCarbonate(s,f);
    const double area=6*36.9e-6*s.calcite/f.grainDiameterM;
    const double rate=10*area*(std::pow(10.,0.198-444/298.15)*start.hydrogen+
                               std::pow(10.,2.84-2177/298.15)*start.co2+
                               std::pow(10.,-5.86-317/298.15));
    auto a=step(s,f,1e-5);
    CHECK(near(a.dissolved/1e-5,rate,2e-6*rate));
    CHECK(a.heatJm2>0 && a.water.pH>start.pH);
    f.gasTransferMs=0.001;
    for(int i=0;i<5;++i) {
        auto x=step(s,f,1e6);
        CHECK(x.dissolved>=0 && x.water.omega<=1+1e-10);
    }
    auto w=inspectCarbonate(s,f);
    CHECK(near(w.omega,1,1e-6) && near(w.pCO2Pa,42,1e-6));
    CHECK(near(w.pH,8.18,0.01) && near(s.calcium,4.86e-4,4e-6));

    f={.waterKgM2=0.965,.salinity=35,.tempC=25,.capacityJm2K=4184};
    s=carbonateSeawater(0.965);
    auto saved=s;
    CHECK(step(s,f,500).dissolved==0 && same(saved,s)); // no seed crystals
    s.calcite=0.1;
    auto p=step(s,f,1e5);
    CHECK(p.dissolved<0 && p.water.omega>1 && p.water.omega<1.2);
    CHECK(p.tempC<25 && p.heatJm2<0 && p.water.pH<8.0);
    f.grainDiameterM=0;
    saved=s;
    CHECK(step(s,f,1e5).dissolved==0 && same(saved,s));

    f={.waterKgM2=1,.tempC=25,.capacityJm2K=4184};
    s={.alkalinity=-0.01,.calcite=1e-8};
    auto exhausted=step(s,f,1e6);
    CHECK(s.calcite==0 && exhausted.dissolved==1e-8 && f.tempC>25);
    CHECK(step(s,f,100).dissolved==0);
}

void air() {
    CarbonateForcing f{.waterKgM2=1,.tempC=25,.gasTransferMs=1e-4,.airDepthM=0.001};
    CarbonateState s{.gas=42*f.airDepthM/(gasR*298.15)};
    auto x=step(s,f,2);
    const double pressure=s.gas*gasR*298.15/f.airDepthM;
    const double henry=x.water.co2/x.water.pCO2Pa;
    CHECK(x.absorbed>0 && pressure<42 && s.gas>0);
    CHECK(near(x.absorbed,2*0.1*henry*(pressure-x.water.pCO2Pa),1e-18));
    auto balanced=step(s,f,1e7);
    CHECK(near(balanced.water.pCO2Pa,s.gas*gasR*298.15/f.airDepthM,1e-4));
    s.gas=0;
    CHECK(step(s,f,1000).absorbed<0 && s.gas>0);
    f.airDepthM=0;
    f.co2Pa=0;
    CHECK(step(s,f,10).absorbed<0);
    f.co2Pa=42;
    CHECK(step(s,f,10).absorbed>0);
}

void transportAndLimits() {
    auto s=carbonateSeawater(2);
    s.calcite=0.077;
    s.gas=0.04;
    auto old=s;
    auto parcel=s.takeDissolved(0.25);
    CHECK(parcel.calcite==0 && parcel.gas==0 && s.calcite==old.calcite && s.gas==old.gas);
    CHECK(parcel.dic==old.dic*0.25 && parcel.calcium==old.calcium*0.25);
    CHECK(parcel.alkalinity==old.alkalinity*0.25);
    s.addDissolved(parcel);
    CHECK(same(old,s));
    CarbonateForcing f{.gasTransferMs=1e-5};
    CHECK(!step(s,f,10).water.wet);
    f.waterKgM2=2;
    CHECK(step(s,f,0).water.wet && same(old,s));
    for(double bad:{-1., std::numeric_limits<double>::infinity(),
                     std::numeric_limits<double>::quiet_NaN()}) {
        CHECK(!advanceCarbonate(s,f,bad).water.valid && same(old,s));
        f.salinity=bad;
        CHECK(!advanceCarbonate(s,f,1).water.valid && same(old,s));
        f.salinity=0;
        auto damaged=s;
        damaged.calcium=bad;
        CHECK(!validCarbonate(damaged) && !advanceCarbonate(damaged,f,1).water.valid);
        CHECK(!s.takeDissolved(bad).dic && same(old,s));
    }
    auto all=s.takeDissolved(1);
    CHECK(s.dic==0 && s.alkalinity==0 && s.calcium==0 && s.calcite==old.calcite);
    s.addDissolved(all);
    CHECK(same(old,s));
}

void refinement() {
    auto endpoint=[](int n) {
        CarbonateForcing f{.waterKgM2=0.12,.tempC=22,.capacityJm2K=15000,.gasTransferMs=4e-5};
        auto s=carbonateRain(f.waterKgM2,f.tempC);
        s.calcite=0.1;
        for(int i=0;i<n;++i) step(s,f,120./n);
        return s.calcium;
    };
    double ref=endpoint(2048);
    double coarse=std::abs(ref-endpoint(16));
    double medium=std::abs(ref-endpoint(32));
    double fine=std::abs(ref-endpoint(64));
    CHECK(coarse>1.6*medium && medium>1.6*fine && fine>0);
}

void stress(int count) {
    std::mt19937 rng(88443);
    auto sample=[&]() { return (rng()+1.)/4294967297.; };
    auto logSample=[&](double l,double h) { return std::pow(10,l+(h-l)*sample()); };
    for(int i=0;i<count;++i) {
        CarbonateForcing f;
        f.waterKgM2=logSample(-6,3);
        f.salinity=i%3==0 ? 0 : 265*sample();
        f.tempC=sample()*72-15;
        const double m=f.waterKgM2/(1-0.001*f.salinity);
        f.grainDiameterM=logSample(-5,-2);
        f.gasTransferMs=i%5==0 ? 0 : logSample(-7,-2);
        f.airDepthM=i%3 ? 0 : logSample(-4,1);
        f.capacityJm2K=i%2 ? 0 : 13000+4184*m;
        const double dt=logSample(-2,5);
        auto s=i%9 ? CarbonateState{logSample(-9,-1)*m,(i%5?-1:1)*logSample(-8,-1)*m,
                                    logSample(-10,-1)*m,logSample(-6,2),logSample(-7,-1)}
                   : CarbonateState{};
        if(i%3==2) s.alkalinity=logSample(-8,-1)*m;
        step(s,f,dt);
    }
}

void benchmark() {
    using Clock=std::chrono::steady_clock;
    constexpr int count=128*80;
    std::vector<CarbonateForcing> forcing(count);
    std::vector<CarbonateState> state(count);
    for(int mode=0;mode<3;++mode) {
        for(int i=0;i<count;++i) {
            auto& f=forcing[i];
            f.tempC=15+i%18;
            f.salinity=i%44;
            f.waterKgM2=0.01+0.03*(i%29);
            f.capacityJm2K=mode==0 ? 16000 : 0;
            f.gasTransferMs=carbonateGasTransfer(5,f.tempC,f.salinity);
            state[i]=carbonateSeawater(f.waterKgM2,f.salinity);
            state[i].calcite=0.001*(i%100);
            if(mode==2) f.waterKgM2=0;
        }
        std::array<double,13> times,cpu;
        for(size_t j=0;j<times.size();++j) {
            auto start=Clock::now();
            const auto ticks=std::clock();
            for(int i=0;i<count;++i) {
                auto x=advanceCarbonate(state[i],forcing[i],0.5);
                CHECK(x.water.valid);
                forcing[i].tempC=x.tempC;
            }
            cpu[j]=1000.*(std::clock()-ticks)/CLOCKS_PER_SEC;
            times[j]=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        }
        std::sort(times.begin(),times.end());
        std::sort(cpu.begin(),cpu.end());
        std::printf("%s median %.3f ms wall, %.3f ms process per %d cells\n",
                    mode==0?"thermal":mode==1?"isothermal":"dry",times[6],cpu[6],count);
    }
}
} // namespace

int main(int argc,char**) {
    referenceWaters();
    reactions();
    air();
    transportAndLimits();
    refinement();
    stress(argc>1 ? 200000 : 4096);
    std::printf("carbonate: %d wet steps, max |residual| C %.3g Ca %.3g alkalinity %.3g heat %.3g\n",
                audited,peakC,peakCa,peakQ,peakE);
    if(argc>1) benchmark();
}
