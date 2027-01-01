// c++ -std=c++20 -O2 -Isrc tests/player.cpp src/physics/engine/{foliage,ecology,shorebird,scene_motion,rigid_dem}.cpp -o build/test-player
#include "physics/engine/player.h"
#include <cassert>
#include <cstdio>
using namespace tl::phys;

static fol::FoliageSystem palm(){
    fol::FoliageSystem plants;
    fol::PlantPlacement place;
    place.species = fol::Species::CoconutPalm;
    place.seed = 1337;
    plants.initialize({place},{});
    assert(plants.plants.size()==1);
    return plants;
}

int main(){
    auto plants = palm();
    fol::FoliageWeather calm;
    calm.seaLevel = -1;
    calm.windSpeed = 0;
    plants.step(0.05,calm,0);
    assert(plants.detached.empty());
    assert(plants.harvestNearest(100,100,0,0) < 0);
    assert(plants.harvestNearest(0,0,0,0) == int(fol::LeafShape::CoconutCluster));
    auto& part = plants.detached.at(0);
    assert(part.waterKg > 0 && part.dryFoodKg > 0 && part.servingKg() < part.massKg);
    for(int i=0;i<180;++i) plants.stepDetached(0.025,calm);
    assert(part.resting && !Player::reachable(plants.detached,10,1,10));
    assert(Player::reachable(plants.detached,part.pos[0],1,part.pos[2])==&part);
    Player::grip(part,2,1,3);
    plants.step(0.05,calm,0);
    assert(part.held && part.pos[0]==2 && part.pos[1]==1 && part.pos[2]==3);
    assert(!Player::reachable(plants.detached,2,1,3));
    auto index = plants.snapshot.plantNodeBase[part.plant]+part.node;
    double start = part.massKg, food = part.servingKg();
    Player player;
    assert(player.eat(part)==Player::Bite::Ate);
    assert(player.eat(part)==Player::Bite::Chewing);
    plants.updateDetachedTransforms();
    const double scale = plants.snapshot.nodes[index].scale;
    assert(scale<0 && std::abs(scale+std::cbrt(part.massKg/start))<1e-6);
    double ingested = player.stomachFoodKg + player.stomachWaterKg;
    assert(std::abs(part.massKg + ingested - start) < 1e-10);
    assert(std::abs(part.servingKg() + ingested - food) < 1e-10);
    double beforeWater = player.waterKg, beforeEnergy = player.energyJ;
    for(int i=0;i<600;++i) player.advance(0.05,0,0,part.massKg,{});
    assert(player.waterKg > beforeWater && player.energyJ > beforeEnergy);
    Player::release(part,0.6,0);
    plants.stepDetached(0.05,calm);
    assert(part.pos[0]>2 && part.pos[1]<1 && !Player::held(plants.detached));
    assert(player.eat(part)==Player::Bite::Empty);
    Player::grip(part,0,1,0);
    int bites = 0;
    while(player.eat(part)==Player::Bite::Ate){
        ++bites;
        assert(bites<50);
        player.advance(120,0,0,part.massKg,{});
    }
    assert(part.servingKg() < 1e-8);
    assert(std::abs(part.massKg - (start-food)) < 1e-9);
    // Surface film responds independently of the missing pulp. It should
    // survive packing and dry again after the rain stops.
    assert(part.surfaceSeed==((plants.plants[part.plant].seed^(part.leaf*0x9e3779b9u))|1u));
    part.film=0;
    auto rain=calm;
    rain.rainRate=0.016;
    auto split=plants;
    plants.stepDetached(1.,rain);
    for(int j=0;j<60;++j) split.stepDetached(1./60.,rain);
    assert(part.film>0.3 && std::abs(split.detached.front().film-part.film)<1e-12);
    auto covered=plants;
    covered.detached.front().stowed=true;
    covered.detached.front().held=false;
    covered.stepDetached(0.5,rain);
    assert(covered.detached.front().film<=part.film);
    double soaked=part.film;
    plants.stepDetached(1,calm);
    assert(part.film<soaked && part.film>0 && part.servingKg()<1e-8);
    plants.updateSnapshot();
    auto idx=plants.snapshot.plantNodeBase[part.plant]+part.node;
    assert(((plants.snapshot.nodes[idx].optics[0]>>16)&255)==unsigned(part.film*255+0.5));

    // A different cell composition changes a body of the same shape and mass.
    auto dry = palm();
    for(auto& c : dry.plants[0].cells) if(c.type==fol::CellType::Fruit) c.water=0;
    assert(dry.harvestNearest(0,0,0,0)>=0);
    assert(dry.detached[0].waterKg==0 && dry.detached[0].dryFoodKg>0);
    auto gale = palm();
    fol::FoliageWeather gust = calm;
    gust.windSpeed=60;
    for(int i=0;i<100;++i){ gust.time=0.05*i; gale.step(0.05,gust,0); }
    assert(!gale.detached.empty());
    for(const auto& d : gale.detached) assert(std::isfinite(d.pos[0]+d.pos[1]+d.pos[2]));

    Player rested, run, repeat, wading;
    PlayerEnvironment cold;
    cold.rain = 1; cold.windSpeed = 12; cold.airTempC = 4; cold.depth = 0.55;
    for(int i=0;i<400;++i){
        rested.advance(0.05,0,0,0,{});
        run.advance(0.05,0.35,0,0,{});
        repeat.advance(0.05,0.35,0,0,{});
        wading.advance(0.05,0.35,0.02,3,cold);
    }
    assert(run.fatigue == repeat.fatigue && run.energyJ == repeat.energyJ);
    assert(run.fatigue>0 && run.waterKg < rested.waterKg && run.energyJ < rested.energyJ);
    assert(wading.energyJ < run.energyJ && wading.wetness > 0.9 && wading.chill > 0);
    assert(wading.speedFactor(3,0.55)<run.speedFactor(0,0));
    for(int i=0;i<600;++i) run.advance(0.05,0,0,0,{});
    assert(run.fatigue==0);
    std::puts("PASS generated harvest, wind fall, grip, release, food mass, digestion, wetness, load and recovery");
}
