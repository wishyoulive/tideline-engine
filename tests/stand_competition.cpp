#include "physics/engine/succession.h"
#include "physics/engine/plant_archive.h"
#include "render/forest_view.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

using namespace tl::phys;
using namespace tl::phys::fol;

namespace {
constexpr double day=86400,year=365.25*day;
bool near(double x,double y){return std::abs(x-y)<1e-10*(1+std::abs(y));}
double carbon(const Plant& p){return .45*p.biomassKg+p.sugarKg;}
FoliageWeather summer(){
    FoliageWeather e;
    e.sunElevationRad=rd::kPi/2;
    e.windSpeed=0;
    e.cloudCover=0;
    e.airTempC=24;
    e.humidity=.9;
    e.soilMoisture=.8;
    e.seaLevel=-2;
    return e;
}
FoliageSystem resume(const FoliageSystem& f,char tag='4'){
    const auto bytes=encodePlants(f);
    assert(bytes.size()>4 && bytes[3]==tag && validPlantArchive(bytes,f.crabs,f.detached));
    FoliageSystem g;
    assert(decodePlants(g,bytes) && bindPlantActors(g,f.crabs,f.detached));
    assert(encodePlants(g)==bytes);
    return g;
}
FoliageSystem thicket(Species understorey){
    FoliageSystem f;
    f.initialize({{Species::CoastalPine,1.05,0,0,0,201},
                  {Species::CoastalPine,-1.05,0,0,0,202},
                  {understorey,0,0,0,0,1337}},summer());
    return f;
}

void irradiance(){
    auto e=summer();
    auto f=thicket(Species::DuneGrass);
    f.plants.pop_back();
    auto grass=sampleSeedSite(f,e,{},Species::DuneGrass,0,0);
    auto shrub=sampleSeedSite(f,e,{},Species::BeachShrub,0,0);
    assert(grass.sunlight>0 && grass.sunlight<.25 && near(grass.sunlight,shrub.sunlight));
    assert(shrub.fitness>grass.fitness*2 && grass.fitness>0);

    f=thicket(Species::DuneGrass);
    f.plants[1].fallAngle=1; // an opened gap on the west side
    auto open=f;
    open.plants[0].fallAngle=1;
    advanceCanopy(open,e,day);
    advanceCanopy(f,e,day);
    auto& p=f.plants.back();
    assert(open.plants.back().stand==StandState{});
    assert(p.stand.transmission<.8 && p.stand.gradientX<-.1 && std::abs(p.stand.gradientZ)<1e-6);
    open.stepPlants(.05,e,0,nullptr);
    f.stepPlants(.05,e,0,nullptr);
    const auto& sunny=open.plants.back();
    assert(p.exchange.fixedCarbonKg>0 && p.exchange.fixedCarbonKg<sunny.exchange.fixedCarbonKg);
    assert(p.exchange.transpiredKg<sunny.exchange.transpiredKg);
    double lo=1,hi=0;
    for(size_t i=0;i<p.leaves.size();++i) if(sunny.leaves[i].light>0){
        double ratio=p.leaves[i].light/sunny.leaves[i].light;
        assert(ratio>=0 && ratio<=1);
        lo=std::min(lo,ratio);
        hi=std::max(hi,ratio);
    }
    assert(hi-lo>.1); // individual leaves receive different irradiance
    e.sunAzimuthRad=rd::kPi/2;
    e.sunElevationRad=std::atan((.65*f.plants[0].height-.52*p.height)/1.05);
    advanceCanopy(f,e,day);
    auto shade=p.stand.transmission;
    e.sunAzimuthRad+=rd::kPi;
    advanceCanopy(f,e,day);
    assert(shade+.4<p.stand.transmission);
}

void years(){
    auto e=summer();
    auto f=thicket(Species::DuneGrass);
    auto g=resume(f,'1');
    auto tolerant=thicket(Species::BeachShrub);
    auto& p=f.plants.back();
    const auto initial=encodePlants(f);
    f.plantTick=1;
    assert(!stepSuccession(f,e,{},5000) && p.stand==StandState{});
    f.plantTick=300;
    assert(!stepSuccession(f,e,{},0) && p.stand==StandState{});
    f.plantTick=0;
    assert(encodePlants(f)==initial);
    // One sample per week under constant forcing. Only competition and
    // snag clocks are accelerated. The ordinary solver owns all fluxes.
    for(int week=0;week<156;++week){
        if(week==12 || week==56) g=resume(f);
        advanceCanopy(f,e,7*day);
        advanceCanopy(g,e,7*day);
        advanceCanopy(tolerant,e,7*day);
        if(week==12){
            assert(p.stand.suppression>0 && p.stand.suppression<1);
            auto night=e;
            night.sunElevationRad=-.4;
            auto before=p.stand;
            advanceCanopy(f,night,year);
            assert(p.stand==before);
            auto cleared=f;
            clearCanopyLight(cleared);
            assert(cleared.plants.back().stand.transmission==1);
            assert(cleared.plants.back().stand.suppression==before.suppression);
            cleared.plants[0].fallAngle=cleared.plants[1].fallAngle=1;
            advanceCanopy(cleared,e,.5*year);
            assert(cleared.plants.back().stand==StandState{});
        }
        const double oldC=carbon(p)+p.stand.litterCarbonKg,oldW=p.waterKg+p.stand.litterWaterKg;
        f.stepPlants(.05,e,0,nullptr);
        g.stepPlants(.05,e,0,nullptr);
        tolerant.stepPlants(.05,e,0,nullptr);
        assert(near(oldC+p.exchange.fixedCarbonKg-p.exchange.respiredCarbonKg,
                    carbon(p)+p.stand.litterCarbonKg));
        assert(near(oldW+p.exchange.uptakeKg-p.exchange.transpiredKg,p.waterKg+p.stand.litterWaterKg));
        if(week%26==0) assert(encodePlants(f)==encodePlants(g));
    }
    assert(p.dead && !tolerant.plants.back().dead && p.stand.suppression==1);
    assert(p.stand.litterCarbonKg>0 && p.stand.litterWaterKg>0 && near(p.stand.deadYears,.35));
    assert(std::none_of(p.leaves.begin(),p.leaves.end(),[](auto& l){return l.alive;}));
    assert(encodePlants(f)==encodePlants(g));
    resume(f);
    // The renderer entry point also progresses a full stand, even at cap.
    auto accelerated=thicket(Species::DuneGrass);
    SuccessionLimits limits;
    limits.maxPlants=3;
    for(unsigned i=1;i<=450;++i){
        accelerated.plantTick=i*limits.intervalTicks;
        assert(!stepSuccession(accelerated,e,{},5000,limits));
    }
    assert(accelerated.plants.back().stand.suppression==1);
    accelerated.stepPlants(.05,e,0,nullptr);
    assert(accelerated.plants.back().dead);
}

void strike(FoliageSystem& f,uint32_t slot){
    auto& p=f.plants[slot];
    auto i=std::find_if(p.nodes.begin(),p.nodes.end(),[](auto& n){return n.kind==NodeKind::Branch;});
    assert(i!=p.nodes.end());
    auto& a=i->worldQuat;
    rd::Quat q(a[3],a[0],a[1],a[2]);
    auto point=rd::Vec3{i->worldPos[0],i->worldPos[1],i->worldPos[2]}+q.rotate({0,.9*i->length,0});
    auto impulse=q.rotate({1.2*i->maxStress*.0005/(.9*i->length),0,0});
    assert(f.strikeBranch(slot,uint32_t(i-p.nodes.begin()),point,impulse,.0005));
}

void turnover(){
    auto e=summer();
    FoliageSystem f;
    PlantPlacement original{Species::CoastalPine,0,0,0,0,1633,1700};
    f.initialize({{Species::CoconutPalm,-5,0,0,0,1337},original},e);
    assert(f.harvestNearest(-5,0,0,0)==int(LeafShape::CoconutCluster));
    auto& d=f.detached[0];
    d.pos[0]=.45; d.pos[1]=1; d.pos[2]=0;
    for(int i=0;i<3;++i) d.vel[i]=d.angVel[i]=0;
    for(int i=0;i<100;++i) f.stepDetached(.25,e);
    assert(d.resting && d.stillTime>=15);
    auto& p=f.plants[1];
    p.stand.suppression=1;
    f.stepPlants(.05,e,0,nullptr);
    assert(p.dead && !p.stand.deadYears);
    SuccessionLimits limits;
    limits.intervalTicks=86400;
    limits.maxPlants=2;
    f.plantTick=limits.intervalTicks;
    auto reject=[&](FoliageSystem blocked){
        assert(!stepSuccession(blocked,e,{},1,limits));
        assert(d.massKg==blocked.detached[0].massKg && blocked.plants[1].seed==original.seed);
    };
    reject(f);
    advanceCanopy(f,e,5*year);
    auto other=f;
    other.plants[1].fallAngle=.2;
    reject(other);
    other=f;
    other.branches.emplace_back().plant=1;
    reject(other);
    other=f;
    other.detached.emplace_back().plant=1;
    reject(other);
    other=f;
    other.detached[0].pos[0]=4.2;
    reject(other);
    limits.maxJuveniles=0;
    reject(f);
    limits.maxJuveniles=1;
    const double snagC=carbon(p)+p.stand.litterCarbonKg,snagW=p.waterKg+p.stand.litterWaterKg;
    const auto before=d;
    auto version=f.structureVersion;
    other=resume(f);
    auto event=stepSuccession(f,e,{},1,limits);
    assert(event && event->replaced && event->slot==1 && f.plants.size()==2);
    assert(stepSuccession(other,e,{},1,limits) && encodePlants(f)==encodePlants(other));
    assert(p.species==Species::CoconutPalm && !p.dead && p.seed!=original.seed && near(p.x,d.pos[0]));
    assert(p.stand.replacements==1 && p.stand.originSeed==original.seed);
    assert(near(p.stand.litterCarbonKg,snagC) && near(p.stand.litterWaterKg,snagW));
    assert(near(before.waterKg,d.waterKg+p.waterKg) && near(before.dryFoodKg,d.dryFoodKg+p.biomassKg));
    assert(version+1==f.structureVersion && !f.work[1].seed && !f.work[1].clock.pending);
    other=resume(f);
    tl::ForestView view;
    view.reset({tl::ForestTree{original,6.13f,2.16f,.72f}},e);
    view.reconcile(other);
    assert(view.active()==1 && !view.promote(other,{0,0,0},14,40));
    // A second paid recruit in the same slot still suppresses the distant
    // instance of the original pine. Its history stays bounded.
    assert(f.harvestNearest(-5,0,0,0)==int(LeafShape::CoconutCluster));
    auto& next=f.detached.back();
    next.pos[0]=1.5; next.pos[1]=1; next.pos[2]=0;
    for(int i=0;i<3;++i) next.vel[i]=next.angVel[i]=0;
    for(int i=0;i<100;++i) f.stepDetached(.25,e);
    p.stand.suppression=1;
    f.stepPlants(.05,e,0,nullptr);
    assert(p.dead);
    advanceCanopy(f,e,3*year);
    f.plantTick=2*limits.intervalTicks;
    event=stepSuccession(f,e,{},1,limits);
    assert(event && event->replaced && p.stand.replacements==2);
    assert(p.stand.litterCarbonKg>snagC && p.stand.litterWaterKg>snagW);
    other=resume(f);
    view.reconcile(other);
    assert(view.active()==1 && !view.promote(other,{0,0,0},14,40));
}

void deferred(){
    auto e=summer();
    auto f=thicket(Species::DuneGrass);
    tl::detail::View distant;
    distant.enabled=true;
    distant.project({0,1.6f,2000},{0,0,1},1920,1080,60);
    for(int i=0;i<30;++i){
        f.stepPlants(.05,e,1,nullptr,&distant);
        if(f.work.back().clock.pending>0) break;
    }
    assert(f.work.back().clock.pending>0);
    advanceCanopy(f,e,2*year);
    auto g=resume(f);
    f.stepPlants(.05,e,1,nullptr,&distant);
    g.stepPlants(.05,e,1,nullptr,&distant);
    assert(f.plants.back().dead && !f.work.back().clock.pending && encodePlants(f)==encodePlants(g));
}

void archives(){
    FoliageSystem f;
    auto e=summer();
    f.initialize({{Species::BeachShrub,1,0,0,0,1337},{Species::DuneGrass,0,0,0,0,17}},e);
    double leaves=f.plants[0].leafArea;
    strike(f,0);
    assert(f.plants[0].leafArea<leaves);
    auto g=resume(f,'2');
    advanceCanopy(g,e,day);
    assert(resume(g).branches.size()==1);

    std::vector<PlantPlacement> coast;
    for(unsigned i=0;i<8;++i) coast.push_back({Species::DuneGrass,5.*i,.1,0,0,i+13});
    e.surface=[](void*,double,double){ Surface s; s.bed=.1; s.wetness=.56; return s; };
    e.seaLevel=0;
    f.initialize(coast,e);
    f.seedWildlife(9,e);
    f.seedShorebirds(9,e);
    assert(!f.shorebirds.empty());
    g=resume(f,'3');
    auto legacy=encodePlants(g);
    g.plants[0].stand.suppression=.2;
    auto bytes=encodePlants(g);
    assert(bytes.size()>legacy.size() && bytes.size()-legacy.size()<80*coast.size());
    assert(resume(g).shorebirds==g.shorebirds);
    auto reject=[&](StandState broken,size_t i=0){
        auto saved=g.plants[i].stand;
        g.plants[i].stand=broken;
        assert(encodePlants(g).empty());
        g.plants[i].stand=saved;
    };
    reject({.gradientX=3});
    reject({.suppression=1.01});
    reject({.transmission=std::numeric_limits<float>::quiet_NaN()});
    reject({.deadYears=.1});
    reject({.originSeed=1});
    reject({.replacements=1});
    reject({.suppression=.1},g.shorebirds[0].rig);
    // Truncate a stand row, then repair the checksum to test row validation.
    bytes.erase(bytes.end()-5);
    auto sum=plant_archive::checksum(std::span(bytes).first(bytes.size()-4));
    std::memcpy(bytes.data()+bytes.size()-4,&sum,4);
    assert(!decodePlants(f,bytes) && encodePlants(f)==legacy);
}

void benchmark(unsigned count){
    auto e=summer();
    e.sunElevationRad=.7;
    FoliageSystem f;
    f.plants.resize(count);
    unsigned side=unsigned(std::sqrt(count));
    for(unsigned i=0;i<count;++i){
        auto& p=f.plants[i];
        p.x=i%side*2.5; p.z=i/side*2.5;
        p.height=2+i%9; p.crownArea=8+i%4; p.leafArea=10+i%25;
    }
    auto start=std::chrono::steady_clock::now();
    for(int n=0;n<8;++n) advanceCanopy(f,e,day);
    auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count()/8;
    std::printf("%u crowns, %.0f us/update, %.2f us per 20 Hz tick amortized\n",count,us,us/300);
}
}

int main(){
    irradiance();
    years();
    deferred();
    turnover();
    archives();
    benchmark(384);
    benchmark(4096);
    std::puts("PASS canopy gaps, shade tolerance, three-year competition, turnover, matter and FOL1-4 replay");
}
