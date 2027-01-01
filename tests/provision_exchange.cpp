#include "physics/engine/provision_exchange.h"
#include "sim/checkpoint.h"
#include "world/surface_region.h"
#include <cassert>
#include <cstdio>
#include <fstream>

using namespace tl;
using namespace tl::phys;
using Transfer=ProvisionExchange;
static void near(double a,double b,double eps=1e-9){
    if(!(std::abs(a-b)<=eps*std::max({1.,std::abs(a),std::abs(b)}))){
        std::fprintf(stderr,"%.16g differs from %.16g\n",a,b);
        std::abort();
    }
}
static void camp(){
    Fieldwork w;
    auto& camps=w.camps;
    Player p;
    PlayerEnvironment env;
    w.timber=24;
    assert(w.build(0,0,0,true,false));
    auto& roof=camps[0];
    for(int i=0;i<6;++i) assert(w.transfer(roof,true)==2);
    assert(roof.fuel==12 && !w.timber && !w.transfer(roof,true));
    assert(w.craft(p.vessel,false,20,&roof) && p.vessel.level==1);
    assert(w.craft(p.vessel,false,20,&roof) && p.vessel.level==2);
    assert(!w.craft(p.vessel,false,20,&roof));
    near(roof.fuel,11.05);
    w.edge=.5;
    assert(w.repair(&roof) && !w.repair(&roof));
    near(roof.fuel,10.8);
    w.sand=24;
    near(w.transfer(roof,false,p.vessel.mass()),.05);
    near(w.transfer(roof,false,p.vessel.mass()),0);
    w.sand=0;
    auto& cloth=roof.membrane;
    for(auto& n:cloth.nodes) n.water=.12;
    auto half=[](rd::Vec3 a){return a.x<0;};
    const auto before=cloth.massKg();
    auto q=Transfer::rain(p.vessel,cloth,1.,10,half);
    near(before-cloth.massKg(),q);
    near(p.vessel.contents.mass(),q);
    assert(q>.1 && q<.38);
    assert(!Transfer::rain(p.vessel,cloth,1.,10,half));
    for(const auto& n:cloth.nodes) if(n.pos.x>0) assert(n.water==.12);
    assert(!w.build(1,0,0,false,false,&roof));
    near(roof.fuel,10.75);
    assert(w.build(1.9,0,0,false,false,&roof));
    near(camps[0].fuel,10.15);
    const double start=camps[1].fuel;
    p.vessel.heating=true;
    auto t=w.advance(10,1,0,env,p,.85,&camps[1]);
    near(camps[0].powerW,0);
    near(camps[1].powerW*10+t.fireJ,(start-camps[1].fuel)*16e6);
    assert(t.fireJ>0 && p.vessel.contents.tempC>12);
    assert(w.advance(1,7,0,env,p,.85,&camps[1]).fireJ==0 && !p.vessel.heating);
    auto reference=w;
    PlayerEnvironment wet;
    wet.rain=1;
    double energy=0;
    for(int i=0;i<200;++i){
        auto local=wet;
        reference.advance(1,10,0,local,p,.85);
        energy+=reference.camps[1].powerW;
    }
    w.advance(200,10,0,wet,p,.85);
    near(energy,camps[1].powerW*200);
    assert(!camps[1].fuel && camps[0].fuel>10);
    for(int i=2;i<64;++i) assert(w.build(i*2,0,0,false,true));
    assert(!w.build(150,0,0,false,false,&camps[0]));
    assert(w.build(1.9,0,0,false,false,&camps[0]));
    near(camps[0].fuel,9.5);
    assert(camps.size()==64 && !w.transfer(camps[1],true));
}
static void liquid(){
    constexpr int i=43;
    Hydrology grid;
    grid.reset();
    auto& c=grid.cells[i];
    c.water=.08; c.salt=3;
    grid.columns[i].surfaceC=18;
    assert(grid.enableCarbonate());
    grid.refresh();
    grid.image[i].runoff=.018f;
    const auto old=grid.carbonate.totals();
    WaterVessel v;
    double wood=1;
    assert(v.craft(wood,false,15));
    const auto wall=v.heatJ(),heat=grid.energyJ()+wall;
    assert(!Transfer::film(v,grid,i,false,0,{}));
    assert(!Transfer::film(v,grid,i,false,.4,{.marine=true}));
    assert(Transfer::film(v,grid,i,false,.15,{}));
    assert(grid.image[i].runoff==.018f && grid.image[i].liquid==float(c.water));
    near(v.contents.mass(),.15);
    near(grid.energyJ()+v.heatJ()-heat,0,1e-4);
    near(grid.budget.carriedKg,v.contents.waterKg);
    assert(Transfer::film(v,grid,i,false,.5,{}));
    assert(!c.water && !c.salt && grid.budget.runoff==0);
    near(v.contents.waterKg,.32);
    near(v.contents.saltKg,.012);
    near(grid.budget.carriedSaltG,12);
    near(grid.carbonate.totals().oxygen+v.contents.traces.oxygen,old.oxygen);
    near(grid.carbonate.totals().carbon+v.contents.traces.dic,old.carbon);
    assert(CarbonateField::valid(grid.carbonate.state));
    assert(!Transfer::film(v,grid,i,false,.5,{}));
    assert(Transfer::film(v,grid,i,true,0,{}));
    assert(!v.hasResidue() && !Transfer::film(v,grid,i,true,0,{}));
    near(grid.budget.carriedKg,0);
    near(grid.budget.carriedSaltG,0);
    near(grid.budget.exportedJ-grid.budget.externalJ,v.heatJ()-wall);
    near(grid.energyJ()+v.heatJ()-heat,0,1e-4);
    near(c.water,.08);
    near(c.salt,3);
    assert(CarbonateField::valid(grid.carbonate.state));
    // Solid residue and ice can be tipped onto a different cell.
    assert(Transfer::film(v,grid,i,false,.5,{}));
    auto loss=v.advance(86400,-35,10,0);
    assert(v.contents.iceKg>.31);
    assert(Transfer::film(v,grid,i+1,true,0,{}));
    near(grid.energyJ()+v.heatJ()+loss.airJ-heat,0,1e-4);
    assert(CarbonateField::valid(grid.carbonate.state));
}

static std::string bytes(const char* name){
    std::ifstream f(name,std::ios::binary);
    return {std::istreambuf_iterator<char>(f),{}};
}
static void journey(){
    Checkpoint s,r;
    s.planet=true;
    s.sector=surfaceRegionTag;
    assert(s.save("old_kit.sav"));
    auto& p=s.player;
    s.work.timber=20;
    assert(s.work.craft(p.vessel,false,18));
    assert(s.work.build(1,0,1,true,false));
    assert(s.work.transfer(s.work.camps.front(),true)==2);
    Hydrology h;
    h.reset();
    h.cells[90]={0,1.3,23};
    assert(h.enableCarbonate());
    assert(Transfer::film(p.vessel,h,90,false,.5,{}));
    p.illness.expose(.5);
    p.illness.advance(25);
    p.vessel.advance(14000,-10,3,0);
    p.vessel.heating=true;
    s.hydroBudget=h.budget;
    s.carbonate=h.carbonate.state;
    s.reservoirs[90]=h.cells[90];
    assert(p.vessel.contents.iceKg>0 && p.vessel.contents.waterKg>0);
    const double heat=p.vessel.heatJ();
    auto go=[](Checkpoint& game,int n){
        assert(game.prepareRegion(surfaceRegionTag+n));
        game.enterRegion(surfaceRegionTag+n);
    };
    for(int i=1;i<=11;++i) go(s,i);
    assert(s.work.camps.empty() && !s.hydroBudget.carriedKg);
    assert(s.save("equip.sav") && bytes("equip.sav")[4]==20 && r.load("equip.sav"));
    assert(r.save("equip2.sav") && bytes("equip.sav")==bytes("equip2.sav"));
    go(r,0);
    auto& v=r.player.vessel;
    assert(v.level==1 && v.heating && v.heatJ()==heat);
    assert(r.work.camps.size()==1 && r.work.camps.front().fuel==2);
    assert(r.hydroBudget.carriedKg==h.budget.carriedKg);
    assert(v.contents.traces.dic==h.carbonate.state.budget.carried.carbon);
    assert(r.carbonate.budget.carried.oxygen==h.carbonate.state.budget.carried.oxygen);
    assert(r.player.illness.severity==p.illness.severity && r.player.illness.onset==p.illness.onset);
    assert(CarbonateField::valid(r.carbonate));
    v.level=9;
    assert(!r.save("equip2.sav"));
    v.level=1;
    r.player.illness.severity=2;
    assert(!r.save("equip2.sav"));
    assert(r.load("old_kit.sav") && !v.level && !r.player.illness.severity);
    // With no kit the cold budget must still select v20.
    s.player={};
    assert(s.save("equip2.sav") && bytes("equip2.sav")[4]==20);
    assert(r.load("equip2.sav"));
    go(r,0);
    assert(r.hydroBudget.carriedKg==h.budget.carriedKg);
    for(auto f:{"old_kit.sav","equip.sav","equip2.sav"}) std::remove(f);
}
int main(){
    camp();
    liquid();
    journey();
    std::puts("PASS camp stocks, rain collection, finite brine and heat, mixed v19/v20 cold archives, corruption and legacy migration");
}
