#include "sim/checkpoint.h"
#include "sim/atmosphere.h"
#include "core/pack.h"
#include <cassert>
#include <cstdio>
#include <fstream>
#include <iterator>
#include "world/surface_region.h"
#include "sim/state_block.h"
#include "physics/engine/plant_archive.h"
using namespace tl;
static std::string read(const char* path){
    std::ifstream file(path,std::ios::binary);
    return {std::istreambuf_iterator<char>(file),{}};
}

static void harvestedSedge(){
    using namespace phys::fol;
    FoliageSystem f;
    f.initialize({{Species::RiverSedge,1,0,2,0,24}},{});
    assert(f.harvestNearest(1,2,0,0)==int(LeafShape::SedgeSpike));
    auto bytes=encodePlants(f);
    assert(!bytes.empty());
    Checkpoint state,reload;
    state.canopy=packState(bytes);
    state.items=f.detached;
    assert(state.save("sedge.sav") && reload.load("sedge.sav"));
    assert(reload.canopy==state.canopy && reload.items.size()==1);
    assert(reload.items[0].shape==uint8_t(LeafShape::SedgeSpike));
    assert(reload.save("sedge2.sav") && read("sedge.sav")==read("sedge2.sav"));
    state.items[0].shape=uint8_t(LeafShape::SeedHead);
    assert(!state.save("sedge.sav") && reload.load("sedge.sav"));
    std::remove("sedge.sav");
    std::remove("sedge2.sav");
}

static void collapsedRoof(){
    Checkpoint s,resume;
    auto& w=s.work;
    assert(w.build(0,0,0,true,true));
    auto& c=w.camps.front();
    phys::SceneQuery pit;
    pit.surface=[](void*,double x,double){
        phys::Surface sample;
        sample.bed=x<0 ? -0.35 : 0.0;
        return sample;
    };
    phys::CampFrame::Loads load;
    load.wind={1,0,3};
    assert(c.advanceRoof(1./60,pit,load));
    assert(c.frame.failed() && !c.frame.settled());
    phys::PlayerEnvironment weather;
    weather.rain=1;
    w.advance(0.01,0,0,weather,s.player);
    assert(!w.sheltered && weather.rain==1);
    assert(s.save("fold.sav") && resume.load("fold.sav"));
    auto& r=resume.work.camps.front();
    for(int i=0;i<240;++i){
        assert(!c.advanceRoof(1./60,pit,load));
        assert(!r.advanceRoof(1./120,pit,load));
        assert(!r.advanceRoof(1./120,pit,load));
    }
    assert(c.frame.snapshot()==r.frame.snapshot());
    assert(c.frame.settled());
    assert(c.membrane.snapshot()==r.membrane.snapshot());
    assert(!w.mend(c,false));
    w.timber=c.frame.repairKg()+1;
    assert(w.mend(c,false) && !c.frame.failed() && std::abs(w.timber-1)<1.e-8);
    assert(!w.mend(c,true));
    assert(s.save("restored.sav") && resume.load("restored.sav"));
    c.membrane.nodes.front().pos.y+=0.02;
    assert(!s.save("restored.sav") && resume.load("restored.sav"));
}
static void regionalStorm(){
    Atmosphere air,replay;
    Atmosphere::Site site;
    site.regional=true;
    site.noxPpb=15;
    site.cover=.51;
    air.init(site,{});
    assert(air.advance(.1,{}));
    Checkpoint s,loaded;
    s.planet=true;
    s.sector=surfaceRegionTag;
    s.earthworks.volume[s.sector][2821]=-.25;
    s.atmosphere=air.snapshot();
    assert(s.atmosphere.front()==4);
    for(int i=1;i<6;++i){
        assert(s.prepareRegion(surfaceRegionTag+i));
        s.enterRegion(surfaceRegionTag+i);
    }
    assert(s.save("storm.sav") && loaded.load("storm.sav"));
    assert(loaded.prepareRegion(surfaceRegionTag));
    loaded.enterRegion(surfaceRegionTag);
    assert(loaded.atmosphere==air.snapshot() && replay.restore(loaded.atmosphere));
    assert(air.advance(.1,{}) && replay.advance(.1,{}) && air.snapshot()==replay.snapshot());
    loaded.atmosphere.pop_back();
    assert(!loaded.save("storm.sav"));
    std::remove("storm.sav");
}

int main(){
    regionalStorm();
    collapsedRoof();
    {
        Checkpoint high,readback;
        high.planet=true;
        high.sector=surfaceRegionTag+surfaceFaceSize*4;
        high.sectors[high.sector+1].work.elevation[3]=4730.5f;
        assert(high.save("alpine.sav") && readback.load("alpine.sav"));
        assert(readback.sector==high.sector && readback.sectors.at(high.sector+1).work.elevation.at(3)==4730.5f);
        high.sectors[9]={};
        assert(!high.save("alpine.sav"));
        high.sectors.clear();
        high.planet=false;
        assert(!high.save("alpine.sav"));
        high.planet=high.river=true;
        assert(!high.save("alpine.sav"));
    }
    Params p;
    p.define("wind",2.25,"","",0,10);
    assert(exportPack("params.pack",p));
    p.set("wind",1);
    assert(loadPack("params.pack",p) && p.get("wind")==2.25);
    std::ofstream("invalid.pack")<<"tideline-pack 1\nwind 7\nunknown 5\n";
    assert(!loadPack("invalid.pack",p) && p.get("wind")==2.25);
    Checkpoint s;
    s.seed=999; s.planet=true; s.river=true; s.latitude=5.5; s.longitude=-179.8; s.sector=-1;
    s.player.waterKg=1.4; s.survival=true;
    auto& w=s.work;
    assert(!w.build(1,0,0,true,false));
    assert(w.earthwork(11,3,1650,0.2,false,false));
    assert(std::abs((3-w.elevation[11])*1650-w.sand)<1e-4);
    assert(w.earthwork(11,w.elevation[11],1650,0.2,true,false));
    assert(w.sand<0.001 && std::abs(w.elevation[11]-3)<1e-6);
    phys::fol::Plant tree;
    tree.species=phys::fol::Species::CoastalPine;
    auto& trunk=tree.nodes.emplace_back();
    trunk.radiusBase=trunk.radiusTip=0.1;
    trunk.length=4;
    for(int n=0;n<10 && w.timber==0;++n) assert(w.chop(tree,0,false));
    assert(w.timber>4 && !w.chop(tree,0,false));
    assert(!w.build(1,0,0,true,false));
    ++tree.seed;
    for(int n=0;n<10 && w.timber<13;++n) assert(w.chop(tree,0,false));
    const double harvested=w.timber;
    assert(w.build(1,0,0,true,false) && w.build(-0.8,0,0,false,false));
    assert(std::abs(harvested-w.timber-phys::CampFrame::standardKg-0.65)<1e-9);
    auto& roof=w.camps.front().membrane;
    phys::CampFrame::Loads storm;
    storm.wind={1,0,-5};
    storm.rainKgM2s=0.003;
    storm.snowKgM2s=0.001;
    storm.airTempC=-0.5;
    for(int i=0;i<20;++i) assert(!w.camps.front().advanceRoof(1.0/60.0,{},storm));
    assert(w.camps.front().frame.snowKg()>0);
    assert(roof.wetness()>0 && roof.covered(1,1,0));
    phys::PlayerEnvironment weather;
    weather.rain=1; weather.airTempC=0;
    w.advance(1,0.1,0,weather,s.player);
    assert(w.sheltered && w.warmth>0 && weather.rain<0.1 && w.camps.back().fuel<0.65);
    auto high=w;
    high.advance(0.01,0.1,0,weather,s.player,5.0);
    assert(!high.sheltered);
    s.player.stomachFoodKg=0.081;
    s.player.stomachWaterKg=0.042;
    s.player.stomachSaltKg=0.001;
    s.player.digestion.lipidKg=0.019;
    s.player.digestion.proteinKg=0.006;
    s.player.digestion.residueKg=0.005;
    s.player.digestion.saltLoadKg=0.002;
    auto& item=s.items.emplace_back();
    item.stowed=true;
    item.surfaceSeed=19123551;
    item.film=0.78;
    item.shape=uint8_t(phys::fol::LeafShape::PineCone);
    s.removed.push_back({3,22,item.shape});
    s.strikes.push_back({3,{1,2,3},90,0.2});
    s.rockMotion.awake=8;
    s.rockMotion.elapsed=0.002;
    s.rockMotion.rocks[3]={0.95,1.3};
    auto& crab=s.crabs.emplace_back();
    crab.x=-17.3;
    crab.alert=.75; crab.retreatX=.6; crab.retreatZ=.8; crab.feeding=.3; crab.detour=-.6;
    s.reservoirs[150].snow=0.127;
    s.columns.resize(phys::Hydrology::count);
    s.columns[150]={-7.5,1.25,-0.3e-8};
    s.hydroBudget.jouleJ=650;
    s.hydroBudget.externalJ=-1300;
    phys::Hydrology shore;
    shore.reset();
    shore.terrain.assign(shore.count,0.12);
    shore.cells[123].water=0.15;
    assert(shore.enableCarbonate());
    s.carbonate=shore.carbonate.state;
    s.footprints[27]=0xa23fee;
    s.sectors[1].work.elevation[7]=0.0625;
    assert(s.save("test.sav") && s.save("test.sav"));
    Checkpoint loaded;
    assert(loaded.load("test.sav"));
    assert(loaded.work.camps.at(0).membrane.snapshot()==roof.snapshot());
    assert(loaded.work.camps.at(0).frame.snapshot()==w.camps[0].frame.snapshot());
    assert(loaded.survival && loaded.seed==999 && loaded.sector==-1 && loaded.items[0].stowed);
    assert(loaded.planet && loaded.river);
    assert(loaded.items[0].surfaceSeed==item.surfaceSeed && loaded.items[0].film==item.film);
    assert(loaded.strikes.size()==1 && loaded.strikes[0].rock==3 && loaded.strikes[0].energy==90);
    assert(loaded.strikes[0].depth==0.2 && loaded.rockMotion.rocks.at(3).speed==1.3);
    assert(loaded.rockMotion.depth(3)==0.95 && loaded.rockMotion.elapsed==0.002 && loaded.rockMotion.awake==8);
    assert(loaded.player.waterKg==1.4 && loaded.crabs[0].x==-17.3);
    assert(loaded.crabs[0].alert==crab.alert && loaded.crabs[0].retreatX==crab.retreatX &&
           loaded.crabs[0].retreatZ==crab.retreatZ && loaded.crabs[0].feeding==crab.feeding &&
           loaded.crabs[0].detour==crab.detour);
    assert(loaded.reservoirs[150].snow==0.127 && loaded.footprints[27]==0xa23fee);
    assert(loaded.sectors[1].work.elevation[7]==0.0625);
    assert(loaded.columns.size()==phys::Hydrology::count && loaded.columns[150].surfaceC==-7.5);
    assert(loaded.columns[150].deepC==1.25 && loaded.columns[150].chargeCm2==-0.3e-8);
    assert(loaded.hydroBudget.jouleJ==650 && loaded.hydroBudget.externalJ==-1300);
    assert(loaded.carbonate.cells.size()==shore.count && loaded.carbonate.cells[123].film.dic>0);
    assert(loaded.save("copy.sav"));
    loaded.strikes[0].depth=1;
    assert(!loaded.save("copy.sav"));
    loaded.strikes=s.strikes;
    loaded.rockMotion.awake=0;
    assert(!loaded.save("copy.sav"));
    loaded.rockMotion=s.rockMotion;
    loaded.crabs[0].retreatZ=0;
    assert(!loaded.save("copy.sav"));
    loaded.crabs[0]=crab;
    assert(loaded.player.pendingEnergyJ()==s.player.pendingEnergyJ());
    assert(loaded.player.usableWaterKg()==s.player.usableWaterKg());
    auto continued=loaded.player, reference=s.player;
    for(int i=0;i<90;++i){
        continued.advance(0.1,0.36,0.02,3,weather);
        reference.advance(0.1,0.36,0.02,3,weather);
    }
    assert(continued.energyJ==reference.energyJ && continued.waterKg==reference.waterKg);
    loaded.player.digestion.residueKg=0.08;
    assert(!loaded.save("copy.sav"));
    loaded.player=s.player;
    loaded.player.stomachSaltKg=loaded.player.stomachWaterKg+0.001;
    assert(!loaded.save("copy.sav"));
    loaded.player=s.player;
    loaded.items[0].saltKg=loaded.items[0].waterKg+0.001;
    assert(!loaded.save("copy.sav"));
    loaded.items[0].saltKg=s.items[0].saltKg;
    loaded.items[0].film=1.2;
    assert(!loaded.save("copy.sav"));
    loaded.items[0].film=item.film;
    loaded.carbonate.cells[123].film.dic+=0.1;
    assert(!loaded.save("copy.sav"));
    loaded.carbonate=s.carbonate;
    loaded.carbonate.phase=phys::CarbonateField::groups;
    assert(!loaded.save("copy.sav"));
    loaded.carbonate=s.carbonate;
    loaded.columns.pop_back();
    assert(!loaded.save("copy.sav"));
    loaded.columns.push_back({});
    loaded.hydroTime=phys::Hydrology::interval;
    assert(!loaded.save("copy.sav"));
    loaded.hydroTime=0;
    loaded.sectors[150001]={};
    assert(!loaded.save("copy.sav"));
    loaded.sectors.erase(150001);
    loaded.work.camps.front().x+=1;
    assert(!loaded.save("copy.sav")); // anchors do not match the frame
    auto bytes=read("test.sav");
    assert(bytes==read("copy.sav"));
    bytes[20]^=1;
    std::ofstream("corrupt.sav",std::ios::binary).write(bytes.data(),bytes.size());
    assert(!loaded.load("corrupt.sav") && loaded.seed==999);
    harvestedSedge();
    for(auto name:{"test.sav","copy.sav","corrupt.sav","params.pack","invalid.pack"}) std::remove(name);
    std::printf("PASS excavation, felling, heat, shelter, atomic pack import, corruption rejection and %zu-byte exact checkpoint round trip\n",bytes.size());
}
