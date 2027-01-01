#include "physics/engine/player.h"
#include <cassert>
#include <cstdio>
#include <random>

using namespace tl::phys;
static void near(double a,double b,double eps=1.e-9){
    if(!(std::abs(a-b)<=eps*std::max({1.,std::abs(a),std::abs(b)}))){
        std::fprintf(stderr,"expected %.16g ~ %.16g, tolerance %.3g\n",a,b,eps);
        std::abort();
    }
}
static WaterVessel make(double salinity=0,double c=20,double risk=1){
    WaterVessel v;
    double wood=.34;
    assert(!v.craft(wood,false,20) && wood==.34);
    wood=1;
    assert(v.craft(wood,false,c));
    near(wood,.65);
    auto q=WaterPortion::solution(.5,salinity,c,risk);
    q.traces=carbonateSeawater(q.waterKg,salinity);
    assert(v.add(q) && !v.add(q));
    near(v.contents.tempC,c);
    near(v.contents.salinity(),salinity);
    return v;
}
static void passage(){
    Player p;
    assert(p.drink()==Player::Sip::Empty);
    p.vessel=make(35);
    auto& v=p.vessel;
    double wood=1;
    const auto h=v.heatJ();
    assert(v.craft(wood,false,36));
    near(h+.6*36*1700,v.heatJ());
    near(wood,.4);
    assert(!v.craft(wood,false,36));
    const double old=v.heatJ(), dic=v.contents.traces.dic;
    auto rain=WaterPortion::solution(1.1,0,5,0);
    assert(v.add(rain));
    near(old+rain.heatJ(),v.heatJ());
    near(v.contents.traces.dic,dic);
    near(v.contents.salinity(),35*.5/1.6);
    assert(p.drink()==Player::Sip::Stale);
    near(p.stomachWaterKg,.22);
    near(p.stomachSaltKg,.22*35e-3*.5/1.6);
    near(v.contents.traces.dic,dic*(1-.22/1.6));
    assert(p.drink()==Player::Sip::Chewing && p.illness.onset>0);
    auto control=p; control.illness={};
    p.advance(130,0,0,v.mass(),{});
    control.advance(130,0,0,v.mass(),{});
    assert(p.speedFactor(1,0)<control.speedFactor(1,0) && p.usableWaterKg()<control.usableWaterKg());
    assert(p.energyJ<control.energyJ && p.illness.severity>.05 && p.validNutrition());
    p.stomachFoodKg=Player::stomachCapacity-p.stomachWaterKg;
    assert(p.drink()==Player::Sip::Full);
    p.advance(18000,0,0,v.mass(),{});
    assert(p.illness.severity<1.e-9);
    auto q=v.empty();
    near(q.mass(),1.38);
    assert(!v.hasResidue() && !v.heating && v.valid());
    p.vessel=make(35);
    assert(p.drink()==Player::Sip::Salty);
    p.vessel=make(0,90);
    assert(p.drink()==Player::Sip::Hot);
}
static void thermal(){
    for(double salt:{0.,1.,35.,150.,235.,260.}){
        Player p;
        auto& v=p.vessel;
        v=make(salt,12);
        const double solvent=v.contents.waterKg;
        auto q=v.advance(86400,-26,5,0);
        assert(v.valid() && !v.contents.waterKg && q.vapourKg==0 && !q.fireJ);
        assert(p.drink()==Player::Sip::Frozen);
        near(v.contents.iceKg,solvent);
        near(v.contents.tempC,-26);
        near(v.contents.saltKg,salt*.0005);
        v.heating=true;
        const double before=v.heatJ();
        auto transfer=v.advance(400,-20,2,1400);
        near(v.heatJ()+transfer.airJ+transfer.vapourJ,before+transfer.fireJ);
        near(v.contents.waterKg+transfer.vapourKg,solvent);
        near(v.contents.saltKg,salt*.0005);
        near(v.contents.tempC,100);
        assert(v.contents.untreated<.001 && v.valid() && transfer.vapourKg>0);
        q=v.advance(3600,10,0,1400);
        assert(!v.contents.solvent() && !v.heating && v.valid() && q.fireJ<3600*1400);
        near(q.vapourKg+transfer.vapourKg,solvent);
        near(v.contents.saltKg,salt*.0005);
        assert(!v.draw(1).mass());
        auto rain=WaterPortion::solution(.35,0,12,0);
        const auto h=v.heatJ();
        assert(v.add(rain));
        near(v.heatJ(),rain.heatJ()+h);
        auto draw=v.draw(.18);
        near(v.heatJ()+draw.heatJ(),rain.heatJ()+h);
    }
    auto one=make(35),many=one;
    one.advance(3600,-18,5,0);
    for(int i=0;i<3600;++i) many.advance(1,-18,5,0);
    assert(one.valid() && one.contents.iceKg>.01 && one.contents.salinity()>35);
    near(one.contents.iceKg,many.contents.iceKg,.0002);
    const auto initial=one.heatJ();
    auto brine=one.draw(1);
    near(brine.heatJ()+one.heatJ(),initial);
    assert(one.valid() && brine.salinity()>35);
    auto all=make(260),steps=all;
    all.heating=steps.heating=true;
    auto boil=all.advance(1200,22,8,1200);
    double vap=0,heat=0;
    for(int i=0;i<1200;++i){
        const auto q=steps.advance(1,22,8,1200);
        vap+=q.vapourKg;
        heat+=q.fireJ;
    }
    near(vap,boil.vapourKg);
    near(boil.fireJ,heat);
    near(all.heatJ(),steps.heatJ());
}
static void randomCycles(){
    std::mt19937 rng(34);
    std::uniform_real_distribution<double> U;
    WaterVessel v=make(35);
    for(int i=0;i<12000;++i){
        if(v.room()>.1){
            auto q=WaterPortion::solution(v.room(),250*U(rng),96*U(rng),U(rng));
            assert(v.add(q));
        }
        if(i%42==0) v.empty();
        if(i%7==0) v.draw(.4*U(rng));
        const double h=v.heatJ(), mass=v.contents.mass(), salt=v.contents.saltKg;
        const double dt=std::exp(11*U(rng)-.5);
        v.heating=v.contents.solvent() && U(rng)<.2;
        auto out=v.advance(dt,130*U(rng)-70,20*U(rng),2000*U(rng));
        if(!v.valid()){
            auto& q=v.contents;
            std::fprintf(stderr,"cycle %d liquid %.12g ice %.12g salt %.12g T %.12g\n",
                         i,q.waterKg,q.iceKg,q.saltKg,q.tempC);
            std::abort();
        }
        near(v.heatJ()+out.vapourJ+out.airJ,h+out.fireJ,.00000001);
        near(v.contents.mass()+out.vapourKg,mass);
        near(v.contents.saltKg,salt);
        assert(out.fireJ>=0 && out.fireJ<=dt*1400+1.e-8 && out.vapourKg>=0);
    }
    assert(!v.add({-1,0}) && !v.add({0,0}) && !v.draw(NAN).mass());
    v.contents.iceKg=-.001;
    assert(!v.valid());
}
int main(){
    passage();
    thermal();
    randomCycles();
    std::puts("PASS portable water, salt rejection, heating and boiling, dry residue, digestion, illness and 12000 thermal cycles");
}
