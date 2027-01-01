#include "physics/engine/succession.h"
#include "physics/engine/plant_archive.h"
#include "physics/engine/root_water.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace tl::phys;
using namespace tl::phys::fol;

namespace {
constexpr double day=86400;
bool near(double a,double b){return std::abs(a-b)<2e-11*(1+std::abs(b));}
double carbon(const Plant& p){return 0.45*p.biomassKg+p.sugarKg;}
FoliageWeather summer(){
    FoliageWeather e;
    e.airTempC=24;
    e.soilMoisture=0.8;
    e.humidity=0.9;
    e.sunElevationRad=1.2;
    e.seaLevel=-2;
    return e;
}
Hydrology fresh(){
    Hydrology g;
    g.reset();
    for(auto& c:g.columns) c.surfaceC=c.deepC=24;
    for(auto& c:g.cells) c.soil=0.75*g.soilCapacity;
    return g;
}
SeedHabitat map(const Hydrology& g){ return {&g,-128,-80}; }

void habitat(){
    auto e=summer();
    e.windSpeed=0;
    auto g=fresh();
    FoliageSystem f;
    int i=40*g.nx+64;
    auto& c=g.cells[i];
    g.terrain[i]=0.75;
    auto site=[&](Species sp=Species::DuneGrass){return sampleSeedSite(f,e,map(g),sp,0,0);};
    auto open=site();
    assert(open.fitness>0.99 && near(open.bed,0.75) && near(open.moisture,0.75));
    c.brine=Groundwater::solute(c.soil,15);
    assert(near(site().salinity,15) && site().fitness>0 && site().fitness<open.fitness);
    assert(site(Species::CoastalPine).fitness==0);
    c.brine=0;
    c.salt=35*(c.soil+1);
    assert(site().fitness==0);
    c.salt=0;
    c.soil=0;
    assert(site().fitness==0);
    g.aquifer.initialize(g,-2,0,0.7);
    auto& pore=g.aquifer.state.cells[i];
    double water=1000*Groundwater::medium(g.substrate[i]).porosity*(Groundwater::thickness-0.04);
    pore=Groundwater::Parcel::liquid(water,0,24);
    assert(site().moisture>0.95 && site().fitness>0.95);
    pore=Groundwater::Parcel::liquid(water,Groundwater::solute(water,35),24);
    assert(site().fitness==0 && near(site().salinity,35));
    pore={};
    c.soil=g.soilCapacity*0.8;
    c.water=9;
    assert(site().fitness>0 && site().fitness<open.fitness);
    c.water=30;
    assert(site().fitness==0);
    c.water=0;
    c.snow=1;
    assert(site().fitness==0);
    c.snow=0;
    g.columns[i].surfaceC=10;
    assert(site(Species::CoconutPalm).fitness==0 && site(Species::CoastalPine).fitness>0);
    g.columns[i].surfaceC=45;
    assert(site().fitness==0);
    g.columns[i].surfaceC=24;
    for(auto material:{ColumnMaterial::Rock,ColumnMaterial::Water}){
        g.substrate[i]=material;
        assert(site().fitness==0);
    }
    g.substrate[i]=ColumnMaterial::Sand;
    e.seaLevel=1;
    assert(site().fitness==0);
    e.seaLevel=-2;
    e.overlap=[](void*,rd::Vec3,double,Obstacle&){return true;};
    assert(site().fitness==0);
    e.overlap=nullptr;
    e.sunElevationRad=-0.1;
    assert(site().fitness==0);
    e=summer();
    assert(!sampleSeedSite(f,e,map(g),Species::DuneGrass,128,0).fitness);
    assert(!sampleSeedSite(f,e,map(g),Species::DuneGrass,std::nan(""),0).fitness);
    Hydrology uninitialized;
    assert(!sampleSeedSite(f,e,map(uninitialized),Species::DuneGrass,0,0).fitness);
}

void competition(){
    auto e=summer();
    e.windSpeed=12;
    FoliageSystem f;
    e.sunElevationRad=std::atan(1.95/1.5);
    auto site=[&](){return sampleSeedSite(f,e,{},Species::DuneGrass,0,0);};
    auto open=site();
    auto& canopy=f.plants.emplace_back();
    canopy.height=3;
    canopy.species=Species::BeachShrub;
    canopy.z=-1.5;
    canopy.crownArea=rd::kPi;
    canopy.leafArea=8;
    canopy.rootArea=5;
    auto shaded=site();
    assert(shaded.sunlight<open.sunlight*0.6 && shaded.shelter>0.6 && shaded.competition>0);
    assert(shaded.neighbors==1);
    e.sunAzimuthRad=rd::kPi;
    auto sheltered=site();
    e.windDirRad=rd::kPi;
    auto exposed=site();
    assert(sheltered.sunlight>shaded.sunlight && sheltered.fitness>exposed.fitness);
    assert(exposed.shelter==0);
    canopy.z=-0.2;
    assert(site().fitness==0);
    canopy.z=-0.8;
    canopy.construction=true;
    assert(site().fitness==0);
    canopy.construction=false;
    canopy.animal=true;
    assert(near(site().fitness,open.fitness));
    canopy.animal=false;
    SuccessionLimits limit;
    limit.maxNeighbors=1;
    assert(!sampleSeedSite(f,e,{},Species::DuneGrass,0,0,limit).fitness);
}

void conservation(Species sp){
    auto e=summer();
    FoliageSystem f;
    f.initialize({{sp,0,0,0,0,1337}},e);
    auto& p=f.plants[0];
    const Plant before=p;
    assert(!requestSeedling(f,e,{}));
    std::optional<Seedling> seed;
    for(int j=1;j<=600 && !seed;++j){
        f.plantTick=j*300;
        seed=requestSeedling(f,e,{});
    }
    assert(seed && seed->source==0 && seed->item==UINT32_MAX);
    auto& b=seed->plant;
    assert(b.species==sp && !b.dead && near(b.ageS,day) && b.nodes.size()==3);
    assert(near(before.biomassKg,p.biomassKg+b.biomassKg));
    assert(near(before.waterKg,p.waterKg+b.waterKg));
    assert(near(carbon(before),carbon(p)+carbon(b)));
    assert(near(p.exchange.shedCarbonKg,carbon(b)) && near(p.exchange.shedWaterKg,b.waterKg));
    auto& n=p.nodes[seed->node];
    auto& t=p.tissues[seed->node];
    assert(near(before.nodes[seed->node].massKg,n.massKg+b.waterKg+b.biomassKg));
    double w=0,c=0;
    for(uint32_t i=0;i<n.cellCount;++i){
        auto& cell=p.cells[n.firstCell+i];
        w+=cell.water*cell.waterCapKg;
        c+=cell.carbon;
    }
    assert(near(w,t.waterKg) && near(c,t.sugarKg));
    assert(f.plants.size()==1 && p.nodes.size()==before.nodes.size());
    auto g=fresh();
    f.plants.push_back(std::move(b));
    ++f.structureVersion;
    assert(!encodePlants(f).empty());
    g.aquifer.initialize(g,-2,0,0.7);
    RootWater roots;
    roots.prepare(g,f,nullptr,-128,-80);
    f.stepPlants(0.05,e,1,&roots.locals);
    roots.settle(g,f);
    assert(!f.plants[1].dead && f.plants[1].exchange.uptakeKg>0 && roots.lastResidualKg<1e-12);
}

void wind(){
    auto e=summer();
    e.windSpeed=6;
    FoliageSystem a;
    a.initialize({{Species::CoastalPine,0,0,0,0,1337}},e);
    a.plantTick=86400;
    SuccessionLimits limits;
    limits.intervalTicks=uint32_t(a.plantTick);
    auto b=a;
    auto east=requestSeedling(a,e,{},limits);
    e.windDirRad=rd::kPi;
    auto west=requestSeedling(b,e,{},limits);
    assert(east && west && east->node==west->node);
    assert(near(east->plant.x,west->plant.x) && east->plant.z-west->plant.z>3);
}

void coconut(){
    auto e=summer();
    e.windSpeed=0;
    FoliageSystem f;
    f.initialize({{Species::CoconutPalm,0,0,0,0,1337}},e);
    f.plantTick=86400;
    SuccessionLimits limits;
    limits.intervalTicks=uint32_t(f.plantTick);
    assert(!requestSeedling(f,e,{},limits)); // no airborne coconuts
    assert(f.harvestNearest(0,0,0,0)==int(LeafShape::CoconutCluster));
    auto& d=f.detached[0];
    d.pos[0]=5;d.pos[1]=1;d.pos[2]=-3;
    for(int i=0;i<3;++i) d.vel[i]=d.angVel[i]=0;
    for(int i=0;i<100;++i) f.stepDetached(0.25,e);
    assert(d.resting && d.stillTime>=15);
    auto intact=d;
    auto reject=[&](){
        auto snapshot=encodePlants(f);
        double mass=d.massKg;
        assert(!requestSeedling(f,e,{},limits) && mass==d.massKg);
        assert(!snapshot.empty() && encodePlants(f)==snapshot);
        d=intact;
    };
    d.held=true; reject();
    d.stowed=true; reject();
    d.inWater=true; reject();
    d.stillTime=0; reject();
    d.dryFoodKg=0; reject();
    d.saltKg=d.waterKg*0.035; reject();
    d.spoilage=0.8; reject();
    d.pos[1]+=0.1; reject();
    d.massKg-=0.05; reject();
    auto request=requestSeedling(f,e,{},limits);
    assert(request && request->item==0 && request->plant.species==Species::CoconutPalm);
    const auto& b=request->plant;
    assert(near(b.x,d.pos[0]) && near(b.z,d.pos[2]));
    assert(near(intact.waterKg,d.waterKg+b.waterKg));
    assert(near(intact.dryFoodKg,d.dryFoodKg+b.biomassKg));
    assert(near(intact.massKg,d.massKg+b.biomassKg+b.waterKg));
    assert(d.radius<intact.radius && d.dragArea<intact.dragArea && d.saltKg==intact.saltKg);
    assert(f.detached.size()==1 && intact.node==d.node);
    f.plantTick+=limits.intervalTicks;
    assert(!requestSeedling(f,e,{},limits));
    assert(validPlantArchive(encodePlants(f),{},f.detached));
}

void replay(){
    auto e=summer();
    auto g=fresh();
    std::vector<PlantPlacement> initial;
    for(uint32_t j=0;j<12;++j)
        initial.push_back({Species(j%4),double(j)*8-48,0,1,0,j+75});
    FoliageSystem a,b;
    a.initialize(initial,e);
    assert(a.harvestNearest(-48,1,0,0)>=0);
    auto original=a.detached.front();
    auto saved=encodePlants(a);
    assert(decodePlants(b,saved) && bindPlantActors(b,{},a.detached));
    SuccessionLimits limits;
    limits.maxJuveniles=3;
    int count=0;
    for(int j=1;j<=200;++j){
        a.plantTick=b.plantTick=300*j;
        auto next=requestSeedling(a,e,map(g),limits);
        auto other=requestSeedling(b,e,map(g),limits);
        assert(bool(next)==bool(other));
        if(!next) continue;
        assert(next->source==other->source && next->node==other->node);
        insertPlant(a,std::move(next->plant));
        insertPlant(b,std::move(other->plant));
        ++count;
        assert(count<=3);
        saved=encodePlants(a);
        assert(!saved.empty() && saved==encodePlants(b));
        assert(decodePlants(b,saved) && bindPlantActors(b,{},a.detached));
    }
    assert(count==3 && a.detached[0].node==original.node && a.detached[0].plant==original.plant);
    limits.maxJuveniles=20;
    limits.maxPlants=uint32_t(a.plants.size());
    limits.intervalTicks=uint32_t(a.plantTick);
    auto closed=encodePlants(a);
    assert(!requestSeedling(a,e,map(g),limits) && encodePlants(a)==closed);
    limits.maxPlants+=1;
    limits.intervalTicks=0;
    assert(!requestSeedling(a,e,map(g),limits) && encodePlants(a)==closed);
    limits.intervalTicks=uint32_t(a.plantTick);
    e.sunIntensity=0;
    assert(!requestSeedling(a,e,map(g),limits) && encodePlants(a)==closed);
}
void insertion(){
    FoliageSystem f;
    f.plants.resize(4);
    f.plants[2].construction=true;
    f.plants[3].looseOrgan=true;
    f.work.resize(4);
    for(int i=0;i<4;++i){
        f.plants[i].seed=f.work[i].seed=41+i;
        f.detached.emplace_back().plant=i;
        f.branches.emplace_back().plant=i;
        f.crabs.emplace_back().rig=i;
    }
    f.detached.emplace_back().plant=UINT32_MAX;
    f.branches.emplace_back().plant=UINT32_MAX;
    f.crabs.emplace_back().rig=UINT32_MAX;
    auto before=f.structureVersion;
    Plant p;
    p.seed=92;
    auto slot=insertPlant(f,std::move(p));
    assert(slot==2 && f.plants[slot].seed==92 && f.work[slot].seed==0);
    assert(f.plants.size()==5 && f.work.size()==5 && f.structureVersion==before+1);
    assert(f.detached.back().plant==UINT32_MAX && f.branches.back().plant==UINT32_MAX);
    assert(f.crabs.back().rig==UINT32_MAX);
    for(unsigned i=0;i<4;++i){
        unsigned j=i+(i>=slot);
        assert(f.detached[i].plant==j && f.branches[i].plant==j && f.crabs[i].rig==j);
        assert(f.plants[j].seed==41+i && f.work[j].seed==41+i);
    }
}
} // namespace

int main(){
    habitat();
    competition();
    for(auto s:{Species::DuneGrass,Species::BeachShrub,Species::CoastalPine,Species::RiverSedge}) conservation(s);
    wind();
    coconut();
    replay();
    insertion();
    std::puts("PASS five species, wind and stranded fruit, seed mass, roots, aquifer salt, sunlight, competition, limits and replay");
}
