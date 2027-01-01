#include "physics/engine/branch_tool.h"
#include "physics/engine/fieldwork.h"
#include "physics/engine/grip.h"
#include "physics/engine/plant_archive.h"
#include "physics/engine/root_water.h"
#include "physics/engine/succession.h"
#include "render/foliage_geometry.h"
#include "world/river_bank.h"
#include "world/surface_plants.h"
#include "world/world.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;
namespace {
constexpr auto sedge=Species::RiverSedge;
constexpr auto spike=LeafShape::SedgeSpike;
bool near(double a,double b){return std::abs(a-b)<1.e-10*(1+std::abs(b));}
double carbon(const Plant& p){return .45*p.biomassKg+p.sugarKg;}
FoliageWeather summer(){
    FoliageWeather e;
    e.seaLevel=-2; e.airTempC=23; e.humidity=.84; e.saltSpray=0;
    e.soilMoisture=.94; e.sunElevationRad=1.2; e.windSpeed=0;
    return e;
}
FoliageSystem tussock(){
    FoliageSystem f;
    f.initialize({{sedge,0,0,0,0,1337}},summer());
    return f;
}
void stress(){
    auto trial=[](double soil,double depth,double salt,double rain){
        auto e=summer();
        e.rainRate=rain;
        FoliageLocalEnv l;
        l.soilMoisture=soil;
        l.floodM=depth;
        l.salinityGkg=salt;
        auto p=tussock().plants[0];
        const double water=p.waterKg,initial=carbon(p);
        double runoff=0,litter=0;
        for(int i=0;i<360;++i){
            stepPlant(p,10,e,1,&l);
            runoff+=p.exchange.shedWaterKg;
            litter+=p.exchange.shedCarbonKg;
        }
        assert(near(water+p.waterUptakeKg,p.waterKg+p.transpiredKg+runoff));
        assert(near(initial+p.carbonFixedKg,carbon(p)+p.respiredKg+litter));
        return p;
    };
    auto wet=trial(.98,.07,0,0),flood=trial(.98,1.6,0,0),salt=trial(.98,.07,17,0);
    auto dry=trial(.25,0,0,0),rain=trial(.25,0,0,.011);
    std::printf("Fixed carbon (mg) wet %.3f, submerged %.3f, salt %.3f, dry %.3f, rain %.3f\n",
                1e6*wet.carbonFixedKg,1e6*flood.carbonFixedKg,1e6*salt.carbonFixedKg,
                1e6*dry.carbonFixedKg,1e6*rain.carbonFixedKg);
    assert(wet.waterUptakeKg>0 && flood.carbonFixedKg<.40*wet.carbonFixedKg);
    assert(salt.carbonFixedKg<.70*wet.carbonFixedKg && salt.saltBurn>wet.saltBurn);
    assert(rain.soilMoistureLocal>dry.soilMoistureLocal && rain.turgor>dry.turgor);
    auto e=summer();
    Surface surface;
    e.user=&surface;
    e.surface=[](void* p,double,double){return *static_cast<Surface*>(p);};
    auto fitness=[&]{return sampleSeedSite({},e,{},sedge,0,0).fitness;};
    surface.depth=.03;
    assert(fitness()>0 && sampleSeedSite({},e,{},Species::DuneGrass,0,0).fitness==0);
    surface.depth=.10;
    assert(fitness()==0);
    surface.depth=0; surface.salinity=9;
    assert(fitness()==0);
    surface.salinity=0; e.soilMoisture=.34;
    assert(fitness()==0);
}

void harvest(){
    auto f=tussock();
    auto e=summer();
    auto& p=f.plants.front();
    assert(p.height>.82 && p.height<1.7 && p.nodes.size()<=60);
    assert(!Fieldwork{}.chop(p,0,true));
    assert(!aimBranch(f,{0,.03,-1},{0,0,1},2));
    auto brushed=p;
    e.playerX=.25;
    e.playerRadius=.35;
    e.playerPush=.28;
    stepPlant(brushed,.05,e,0);
    assert(std::any_of(brushed.nodes.begin(),brushed.nodes.end(),[](const auto& n){
        return !n.broken && std::hypot(n.bendX,n.bendZ)>.001;
    }));
    e=summer();
    double before=p.biomassKg+p.waterKg;
    assert(f.harvestNearest(0,0,0,0)==int(spike));
    auto d=f.detached.front();
    assert(near(before,p.biomassKg+p.waterKg+d.massKg));
    assert(d.dryFoodKg>0 && d.waterKg>0 && d.massKg>d.servingKg());
    auto held=d;
    held.held=true;
    Grip rig;
    GripInput view;
    view.eye={0,1.6,0};
    view.target={.1,1.4,-.65};
    for(unsigned i=0;i<60;++i) assert(rig.advance(1./60,held,view));
    assert(rig.pose.count==1 && rig.pose.radius<.004 && near(rig.pose.halfLength,.054));
    auto bytes=encodePlants(f);
    assert(bytes.size()>4 && bytes[3]=='5' && validPlantArchive(bytes,{},f.detached));
    auto retag=[](std::vector<uint8_t> b,char tag){
        b[3]=tag;
        auto sum=plant_archive::checksum(std::span(b).first(b.size()-4));
        std::memcpy(b.data()+b.size()-4,&sum,4);
        return b;
    };
    for(char tag='1';tag<'5';++tag) assert(!validPlantArchive(retag(bytes,tag)));
    f.plants[0].leaves[0].shape=LeafShape::BroadLeaf;
    assert(encodePlants(f).empty());
    f.initialize({{Species::DuneGrass,0,0,0,0,3}},e);
    f.plants[0].stand.transmission=.73f;
    auto old=encodePlants(f);
    assert(old[3]=='4' && validPlantArchive(old) && !validPlantArchive(retag(old,'5')));
    auto& slot=f.plants[0].stand;
    slot.originSpecies=sedge;
    slot.originSeed=123;
    slot.replacements=1;
    slot.litterCarbonKg=.2;
    auto replaced=encodePlants(f);
    assert(replaced[3]=='5' && validPlantArchive(replaced) && !validPlantArchive(retag(replaced,'4')));
    // On a second visit only the detached organ retains its species.
    FoliageSystem loose;
    d.plant=UINT32_MAX; d.transported=true;
    d.pos[0]=d.pos[2]=0; d.pos[1]=d.radius;
    d.ageS=d.stillTime=20;
    d.resting=true;
    assert(bindPlantActors(loose,{},std::span(&d,1)));
    auto item=encodePlants(loose);
    assert(item[3]=='5' && validPlantArchive(item,{},loose.detached));
    SuccessionLimits limits;
    loose.plantTick=limits.intervalTicks=86400;
    auto child=requestSeedling(loose,e,{},limits);
    assert(child && child->plant.species==sedge && child->item==0);
    auto& left=loose.detached[0];
    assert(near(d.massKg,left.massKg+child->plant.waterKg+child->plant.biomassKg));
    assert(near(d.dryFoodKg,left.dryFoodKg+child->plant.biomassKg));
    assert(near(d.waterKg,left.waterKg+child->plant.waterKg));
}

void deferred(){
    auto a=tussock();
    auto e=summer();
    detail::View view;
    view.enabled=true;
    view.maxStride=8;
    view.project({0,0,-200},{0,0,-1},960,540,56);
    std::vector<FoliageLocalEnv> water(1);
    water[0].floodM=.09;
    water[0].salinityGkg=3.7;
    a.stepPlants(.05,e,1,&water,&view);
    assert(a.deferredPlants==1 && a.work[0].clock.pending>0);
    auto saved=encodePlants(a);
    FoliageSystem b;
    assert(decodePlants(b,saved) && b.work[0].ground.floodM==.09 && b.work[0].ground.salinityGkg==3.7);
    for(int i=0;i<40;++i){
        water[0].floodM=i>11?.27:.094;
        water[0].salinityGkg=i>18?11:3.6;
        a.stepPlants(.05,e,1,&water,&view);
        b.stepPlants(.05,e,1,&water,&view);
    }
    auto direct=encodePlants(a);
    assert(!direct.empty() && direct==encodePlants(b));
    b.work[0].ground.floodM=-.001;
    assert(encodePlants(b).empty());
    b.work[0].ground.floodM=0;
    b.work[0].ground.salinityGkg=std::nan("");
    assert(encodePlants(b).empty());
}

void geometry(){
    for(unsigned k=1;k<64;++k) for(bool seed:{false,true}){
        std::vector<float> v;
        std::vector<uint32_t> full,coarse;
        canopy::OrganMesh mesh{v,full,coarse,0,0,1,seed?.041f:.025f,k};
        if(seed) mesh.make(spike,k);
        else mesh.sedgeBlade();
        for(auto x:v) assert(std::isfinite(x));
        auto point=[&](uint32_t i){
            assert(12*i+11<v.size());
            return V3{v[12*i],v[12*i+1],v[12*i+2]};
        };
        for(const auto* stream:{&full,&coarse}){
            assert(stream->size()%3==0 && !stream->empty());
            assert(stream->size()<=3*(seed?130u:11u));
            for(size_t j=0;j<stream->size();j+=3){
                auto a=point((*stream)[j]),b=point((*stream)[j+1]),c=point((*stream)[j+2]);
                assert(length(cross(b-a,c-a))>1e-10f);
            }
        }
    }
}

void banks(double lat,double lon,double eyeX,double eyeZ){
    World w;
    SurfaceFrame frame;
    assert(w.generateSurface(1337,lat,lon) && w.chartFrame(frame) && w.rivers());
    auto season=summer();
    auto generate=[&](uint32_t limit=384){
        return surfacePlants(w,*w.planet(),frame,1,limit,&season,w.rivers());
    };
    auto plants=generate();
    std::vector<PlantPlacement> marsh;
    std::set<uint32_t> occupied;
    int close=0,wet=0;
    for(const auto& p:plants){
        assert(occupied.insert(p.seed).second);
        if(p.species!=sedge){ assert(marsh.empty()); continue; }
        auto r=w.rivers()->sample(p.x,p.z);
        assert(r.cell>=0 && r.oceanBlend<=.15 && r.bankM<=2 && std::hypot(p.x,p.z)<=70.);
        assert(p.y-r.stageM>=-.170 && p.y-r.stageM<=.31);
        assert(std::abs(p.y-w.heightAt(float(p.x),float(p.z))+.010)<1e-6);
        assert(w.rockTopAt(float(p.x),float(p.z))<p.y);
        auto flags=unsigned(w.materialRec(w.materialIndexAt(float(p.x),float(p.z))).p[5].x);
        assert(!(flags&(MF_ROCK|MF_CLIFF)));
        for(const auto& other:marsh) assert(std::hypot(p.x-other.x,p.z-other.z)>=.42);
        close+=std::hypot(eyeX-p.x,eyeZ-p.z)<30;
        wet+=r.bankM<0 && r.stageM>p.y+.010;
        marsh.push_back(p);
    }
    assert(marsh.size()>40 && marsh.size()<=110 && close>6 && wet>0);
    auto clipped=generate(unsigned(plants.size()-1));
    assert(clipped.size()+1==plants.size());
    for(size_t i=0;i<clipped.size();++i) assert(clipped[i].seed==plants[i].seed);
    auto bare=surfacePlants(w,*w.planet(),frame);
    for(auto& p:bare) assert(p.species!=sedge);

    Hydrology g;
    g.reset();
    for(int j=0;j<g.nz;++j) for(int i=0;i<g.nx;++i){
        int k=j*g.nx+i;
        float x=float(SHORE_X0+(i+.5)*g.dx),z=float(SHORE_Z0+(j+.5)*g.dx);
        g.terrain[k]=w.heightAt(x,z);
        unsigned flags=unsigned(w.materialRec(w.materialIndexAt(x,z)).p[5].x);
        g.substrate[k]=flags&(MF_ROCK|MF_CLIFF)?ColumnMaterial::Rock:ColumnMaterial::Soil;
        g.columns[k].surfaceC=g.columns[k].deepC=22;
    }
    g.aquifer.initialize(g,0,35,season.soilMoisture);
    initialRiverGroundwater(g,*w.rivers(),SHORE_X0,SHORE_Z0,0,35);
    size_t shallow=0;
    for(int k=0;k<g.count;++k){
        const auto& q=g.aquifer.state.cells[k];
        assert(Groundwater::valid(q));
        double d=Groundwater::waterDepth(q,g.substrate[k]);
        assert(d>=-1.e-9 && d<=4);
        shallow+=d<.4;
    }
    assert(shallow>10);
    FoliageSystem f;
    f.initialize(marsh,season);
    auto e=summer();
    e.windSpeed=3.4;
    e.user=&w;
    e.surface=[](void* raw,double x,double z){
        auto& world=*static_cast<World*>(raw);
        Surface s;
        s.bed=world.heightAt(float(x),float(z));
        auto river=world.rivers()->water(x,z,s.bed,0);
        s.depth=river.depthM;
        s.salinity=35*river.oceanBlend;
        s.river=s.depth>0;
        s.wetness=s.river?1:0;
        return s;
    };
    std::vector<FoliageLocalEnv> forcing(f.plants.size());
    for(size_t i=0;i<f.plants.size();++i){
        auto& p=f.plants[i];
        auto s=e.sample(p.x,p.z);
        forcing[i].floodM=s.depth;
        forcing[i].salinityGkg=s.salinity;
    }
    RootWater roots;
    auto start=std::chrono::steady_clock::now();
    double uptake=0;
    for(int i=0;i<50;++i){
        roots.prepare(g,f,&forcing,SHORE_X0,SHORE_Z0);
        f.stepPlants(.05,e,1,&roots.locals);
        roots.settle(g,f);
        assert(roots.lastResidualKg<1e-12);
        for(size_t j=0;j<f.plants.size();++j){
            assert(roots.locals[j].availableWaterKg>=0);
            uptake+=f.plants[j].exchange.uptakeKg;
        }
    }
    double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count()/50;
    assert(uptake>0 && near(uptake,g.aquifer.state.uptake.water));
    auto before=f.plants.size();
    SuccessionLimits limits;
    limits.intervalTicks=86400;
    for(int i=1;i<=20 && f.plants.size()==before;++i){
        f.plantTick=i*limits.intervalTicks;
        stepSuccession(f,e,{&g,SHORE_X0,SHORE_Z0},1,limits);
    }
    assert(f.plants.size()>before && f.plants.back().species==sedge);
    std::printf("%.4f bank, %zu tussocks (%d within 30m, %d emerged), %.7f kg, %.2f ms/tick\n",
                lat,marsh.size(),close,wet,uptake,ms);
    assert(validPlantArchive(encodePlants(f)));

    // Remove the asymmetric boulder window, rotate the entire chart by
    // a half-turn and inspect the station-derived identity and yaw.
    w.rocks.clear();
    w.matTex.clear();
    auto first=generate();
    frame.zBearingDeg+=180;
    std::reverse(w.heights.begin(),w.heights.end());
    SurfaceRivers rotated;
    assert(rotated.build(*w.planet(),frame));
    auto second=surfacePlants(w,*w.planet(),frame,1,384,nullptr,&rotated);
    std::map<uint32_t,PlantPlacement> lookup;
    for(auto& p:second) if(p.species==sedge) lookup[p.seed]=p;
    unsigned compared=0;
    double maxXZ=0,maxY=0;
    for(auto& p:first) if(p.species==sedge){
        const auto& q=lookup.at(p.seed);
        maxXZ=std::max(maxXZ,std::hypot(p.x+q.x,p.z+q.z));
        maxY=std::max(maxY,std::abs(p.y-q.y));
        assert(std::abs(std::remainder(p.yaw-q.yaw+rd::kPi,2*rd::kPi))<1e-5);
        ++compared;
    }
    std::printf("Rotated %u clumps, max %.3g m horizontal / %.3g m bed\n",compared,maxXZ,maxY);
    assert(compared>40 && compared==lookup.size() && maxXZ<1.e-4 && maxY<.001);
}
} // namespace
int main(){
    geometry();
    stress();
    harvest();
    deferred();
    banks(27.51422482502,-27.49544837798,-15.437,20.084);
    banks(-11.72275642933,-37.96850692575,-.235,9.016);
    std::puts("PASS wetland physiology, seed transfer, geometry and archive");
}
