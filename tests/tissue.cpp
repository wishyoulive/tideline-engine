#include "physics/engine/foliage.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>

using namespace tl;
using namespace tl::phys::fol;

#ifdef TL_TISSUE_BENCHMARK
// This branch also builds against the pre-transport headers.
int main(){
    using Clock=std::chrono::steady_clock;
    auto elapsed=[](auto start){
        return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    };
    FoliageWeather e;
    e.windSpeed=4.5;
    e.airTempC=22;
    e.sunElevationRad=0.88;
    e.humidity=0.64;
    FoliageSystem base;
    std::vector<PlantPlacement> sites;
    for(unsigned i=0;i<210;++i) sites.push_back({Species(i%10>=4?0:i%10),
        5.+i,1.5,12.-i%30,0.51*i,3000+i,-1});
    auto start=Clock::now();
    base.initialize(sites,e);
    std::printf("Built %u cells, %u nodes in %.3f ms\n",base.totalCells(),base.totalNodes(),elapsed(start));
    detail::View view;
    view.enabled=true;
    view.project({0,1.6f,0},{0,0,-1},1920,1080,60);
    for(bool adaptive:{false,true}){
        auto g=base;
        int deferred=0;
        std::vector<double> ms;
        for(int i=0;i<90;++i){
            e.time=i*0.05;
            start=Clock::now();
            g.stepPlants(0.05,e,1,nullptr,adaptive?&view:nullptr);
            g.updateSnapshot();
            double dt=elapsed(start);
            deferred+=g.deferredPlants;
            if(i>=5) ms.push_back(dt);
        }
        std::sort(ms.begin(),ms.end());
        std::printf("%s median %.3f ms p90 %.3f ms deferred %d/18900\n",
                    adaptive?"Adaptive":"Full",ms[ms.size()/2],ms[9*ms.size()/10],deferred);
    }
}
#else
namespace {
double maxWaterError=0, maxCarbonError=0;
int steps=0;

struct Stores {
    double water,carbon;
    explicit Stores(const Plant& p) : water(p.waterKg), carbon(p.sugarKg+0.45*p.biomassKg) {}
    void check(const Plant& p,double allocation=-1) const {
        const auto& x=p.exchange;
        ++steps;
        assert(x.uptakeKg>=0 && x.transpiredKg>=0 && x.shedWaterKg>=0);
        assert(x.fixedCarbonKg>=0 && x.respiredCarbonKg>=0 && x.growthCarbonKg>=0);
        assert(allocation<0 || x.uptakeKg<=allocation);
        assert(x.latentJ==x.transpiredKg*2.45e6);
        assert(p.sugarKg>=0 && p.sugarKg==p.carbonKg && p.waterKg>=0);
        double dw=std::abs(p.waterKg-water-x.uptakeKg+x.transpiredKg+x.shedWaterKg);
        double dc=std::abs(p.sugarKg+0.45*p.biomassKg-carbon-x.fixedCarbonKg+
                           x.respiredCarbonKg+x.shedCarbonKg);
        maxWaterError=std::max(dw,maxWaterError);
        maxCarbonError=std::max(dc,maxCarbonError);
        assert(dw<1e-11 && dc<1e-11);
        double fluid=0, reserve=0, capacity=0;
        for(const auto& cell:p.cells){
            assert(cell.water>=0 && cell.water<=1 && cell.carbon>=0);
            assert(cell.turgorPa>=0 && cell.turgorPa<=500000);
            fluid+=cell.water*cell.waterCapKg;
            reserve+=cell.carbon;
        }
        for(const auto& t:p.tissues){
            assert(t.sugarKg>=0 && t.waterKg>=0 && t.waterKg<=t.waterCapKg+1e-12);
            capacity+=t.waterCapKg;
        }
        assert(std::abs(capacity-p.waterCapKg)<1e-11);
        assert(std::abs(fluid-p.waterKg)<1e-11 && std::abs(reserve-p.sugarKg)<1e-11);
        for(const auto& l:p.leaves){
            assert(l.stomata>=0 && l.stomata<=1 && l.turgor>=0 && l.turgor<=1);
            assert(std::isfinite(l.temperatureC) && std::isfinite(l.droop));
        }
    }
};

double top(const Plant& p){
    double height=0;
    for(const auto& n:p.nodes){
        const auto& q=n.worldQuat;
        height=std::max(height,n.worldPos[1]-p.y+n.length*(1-2*(q[0]*q[0]+q[2]*q[2])));
    }
    return height;
}

Plant fresh(Species s,const FoliageWeather& weather,double days=-1,double yaw=0,uint32_t seed=143){
    Plant p;
    assert(initPlant(p,{s,0,1,0,yaw,seed,days},weather));
    return p;
}
}

int main(){
    FoliageWeather weather;
    weather.airTempC=24;
    weather.sunElevationRad=1.1;
    weather.humidity=0.54;
    weather.soilMoisture=0.88;
    weather.saltSpray=0;
    weather.windSpeed=2.5;
    // Integrated exchanges balance even as roots exhaust their allocation,
    // shoots grow, leaves fall and irregular frame intervals accumulate.
    int additions=0, losses=0;
    for(int s=0;s<4;++s) for(double age:{1.,30.,-1.}){
        auto p=fresh(Species(s),weather,age);
        int leaves=int(p.leaves.size());
        FoliageLocalEnv soil;
        for(int i=0;i<240;++i){
            auto e=weather;
            e.time=i*60;
            if(i>=120 && i<160) e.sunElevationRad=-0.05;
            if(i>=160){
                e.soilMoisture=0;
                e.humidity=0.05;
                e.airTempC=43;
                e.saltSpray=1;
                e.windSpeed=12;
            }
            soil.availableWaterKg=i>=160?0:(i%3==0?1e-9:0.04);
            Stores before(p);
            stepPlant(p,i<160?(i%4==0?0.05:60):2400,e,100,&soil);
            before.check(p,soil.availableWaterKg);
            if(e.sunElevationRad<=0) assert(p.exchange.fixedCarbonKg==0);
            if(p.dead) assert(p.exchange.uptakeKg==0);
        }
        additions+=int(p.leaves.size())-leaves;
        losses+=int(p.deadLeaves);
    }
    assert(additions>0 && losses>0);

    auto dry=fresh(Species::BeachShrub,weather);
    auto wet=dry;
    FoliageLocalEnv limited;
    limited.availableWaterKg=0;
    auto desert=weather;
    desert.soilMoisture=0;
    desert.humidity=0.19;
    for(int i=0;i<110;++i){
        stepPlant(dry,60,desert,0,&limited);
        stepPlant(wet,60,weather,0);
    }
    assert(dry.waterUptakeKg==0 && wet.waterUptakeKg>0);
    assert(dry.turgor<0.3 && wet.turgor>0.9 && dry.waterKg<wet.waterKg);
    double red=0, green=0;
    auto irrigated=dry;
    for(int i=0;i<120;++i) stepPlant(irrigated,60,weather,0);
    assert(irrigated.waterKg>dry.waterKg && irrigated.turgor>0.85);
    assert(irrigated.leaves[0].droop<dry.leaves[0].droop);
    for(int i=0;i<5;++i){
        stepPlant(dry,30,weather,0,&limited);
        stepPlant(irrigated,30,weather,0);
    }
    for(size_t k=0;k<dry.leaves.size();++k){
        red+=dry.leaves[k].temperatureC;
        green+=irrigated.leaves[k].temperatureC;
    }
    assert(red>green && dry.exchange.latentJ<irrigated.exchange.latentJ);

    // Unavailable water cannot be replaced by a positive storage floor.
    auto empty=fresh(Species::DuneGrass,weather);
    empty.waterKg=empty.sugarKg=empty.carbonKg=0;
    auto night=weather;
    night.sunElevationRad=-0.2;
    Stores initial(empty);
    stepPlant(empty,10,night,0,&limited);
    initial.check(empty,0);
    assert(empty.waterKg==0 && empty.sugarKg==0 && empty.respiredKg==0);

    auto intact=fresh(Species::BeachShrub,weather);
    auto bare=intact;
    auto blanched=intact;
    for(auto& c:bare.cells) if(c.type==CellType::RootHair) c.alive=0;
    for(auto& c:blanched.cells)
        if(c.type==CellType::Palisade || c.type==CellType::Spongy) c.alive=0;
    Stores beforeBare(bare),beforeBlanched(blanched);
    stepPlant(bare,0.05,weather,0);
    stepPlant(intact,0.05,weather,0);
    stepPlant(blanched,0.05,weather,0);
    beforeBare.check(bare);
    beforeBlanched.check(blanched);
    assert(intact.exchange.fixedCarbonKg>0 && blanched.exchange.fixedCarbonKg==0);
    assert(intact.exchange.uptakeKg>10*bare.exchange.uptakeKg);
    // Interrupt one shoot's conducting path. The rest of the crown retains
    // its own supply and the disconnected leaf draws down only local water.
    auto cut=intact;
    auto node=cut.leaves.front().node;
    cut.nodes[node].broken=true;
    for(int i=0;i<80;++i){
        stepPlant(intact,60,weather,0);
        stepPlant(cut,60,weather,0);
    }
    assert(cut.tissues[node].waterKg<intact.tissues[node].waterKg);
    assert(cut.tissues[node].sugarKg>intact.tissues[node].sugarKg);
    assert(std::abs(cut.tissues[0].waterKg-intact.tissues[0].waterKg)<0.001);

    // External consumers withdraw from the soluble pool just once.
    intact.sugarKg=intact.carbonKg=1e-11;
    Stores starving(intact);
    stepPlant(intact,30,night,0);
    starving.check(intact);
    assert(intact.exchange.respiredCarbonKg<=1.0001e-11);
    assert(intact.sugarKg<1e-16);
    FoliageSystem harvest;
    harvest.initialize({{Species::CoconutPalm,0,1,0,0,1337}},weather);
    auto& palm=harvest.plants[0];
    for(int i=0;i<60;++i) stepPlant(palm,60,desert,0,&limited);
    Stores palmBefore(palm);
    const double weight=palm.waterKg+palm.biomassKg;
    assert(harvest.harvestNearest(0,0,0,0)==int(LeafShape::CoconutCluster));
    palmBefore.check(palm);
    assert(palm.exchange.shedWaterKg>=harvest.detached.front().waterKg);
    assert(palm.exchange.shedWaterKg>0 && palm.exchange.shedCarbonKg>0);
    assert(std::abs(weight-palm.waterKg-palm.biomassKg-harvest.detached.front().massKg)<1e-11);

    // The same moment in a rotated scene produces identical branch angles.
    // A coastal breeze can bend twigs without collapsing the entire crown.
    double minHeight=1,maxDeflection=0;
    for(unsigned seed=1;seed<=24;++seed){
        auto a=fresh(Species::BeachShrub,weather,-1,0,seed);
        auto b=fresh(Species::BeachShrub,weather,-1,1.3,seed);
        double base=top(a);
        for(int i=0;i<30;++i){
            auto breeze=night;
            breeze.time=i*0.05;
            breeze.windSpeed=4.5;
            stepPlant(a,0.05,breeze,0);
            breeze.windDirRad+=1.3;
            stepPlant(b,0.05,breeze,0);
        }
        minHeight=std::min(minHeight,top(a)/base);
        for(size_t k=0;k<a.nodes.size();++k){
            const auto& u=a.nodes[k];
            const auto& v=b.nodes[k];
            assert(std::abs(u.bendX-v.bendX)<1e-11 && std::abs(u.bendZ-v.bendZ)<1e-11);
            assert(!u.broken);
            maxDeflection=std::max(maxDeflection,std::hypot(u.bendX,u.bendZ));
        }
    }
    assert(minHeight>0.90 && maxDeflection>1e-4);

    // A deferred interval can be promoted and settled inside the next call.
    // This call's water offer remains a hard cap across both integrations.
    FoliageSystem plants;
    plants.initialize({{Species::DuneGrass,100,2,0,0,22}},weather);
    detail::View view;
    view.enabled=true;
    view.project({0,1,0},{0,0,-1},1920,1080,60);
    std::vector<FoliageLocalEnv> locals(1);
    auto& grass=plants.plants[0];
    int skipped=0;
    double uptake=0,transpired=0;
    for(int i=0;i<200;++i){
        auto e=weather;
        e.time=0.05*i;
        if(i%9==0) e.rainRate=0.012;
        locals[0].availableWaterKg=i%3==0?1e-8:0;
        Stores before(grass);
        plants.stepPlants(0.05,e,0,&locals,&view);
        before.check(grass,locals[0].availableWaterKg);
        uptake+=grass.exchange.uptakeKg;
        transpired+=grass.exchange.transpiredKg;
        if(plants.deferredPlants){
            ++skipped;
            assert(grass.exchange.uptakeKg==0 && grass.exchange.transpiredKg==0);
        }
    }
    assert(skipped>70 && uptake>0 && std::abs(grass.waterUptakeKg-uptake)<1e-14);
    assert(std::abs(grass.transpiredKg-transpired)<1e-14);
    std::printf("PASS %d tissue balances, max residual %.3g kg water, %.3g kg C, "
                "%d new leaves, %d losses, breeze min height %.3f, %d deferred\n",
                steps,maxWaterError,maxCarbonError,additions,losses,minHeight,skipped);
}
#endif
