// c++ -std=c++20 -O2 -Isrc tests/nutrition.cpp -o build/nutrition
#ifdef NDEBUG
#undef NDEBUG // Keep bite actions and their checks active in optimized test builds.
#endif
#include "physics/engine/player.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace tl::phys;
using Shape=fol::LeafShape;
using Bite=Player::Bite;

namespace {
constexpr double nanValue=std::numeric_limits<double>::quiet_NaN();

void near(double a,double b,double tol=3e-12){
    if(!(std::isfinite(a+b) && std::abs(a-b)<=tol*(1+std::max(std::abs(a),std::abs(b))))){
        std::fprintf(stderr,"Mismatch %.16g vs %.16g, tol %.3g\n",a,b,tol);
        assert(false);
    }
}

Player::Part parcel(Shape shape,double dry,double wet,double salt=0,double spoilage=0){
    Player::Part p;
    p.held=true;
    p.shape=uint8_t(shape);
    p.massKg=p.originalMassKg=wet+dry+0.10;
    p.waterKg=wet;
    p.dryFoodKg=dry;
    p.saltKg=salt;
    p.spoilage=spoilage;
    return p;
}

double solvent(const Player& p){return p.waterKg+(p.stomachWaterKg-p.stomachSaltKg);}
double salt(const Player& p){return p.stomachSaltKg+p.digestion.saltLoadKg;}
double energy(const Player& p){return p.energyJ+p.pendingEnergyJ();}

NutritionFlux step(Player& p,double dt,double distance=0,double climb=0,
                   double load=0,const PlayerEnvironment& env={}){
    assert(p.validNutrition());
    const Player before=p;
    auto q=p.advance(dt,distance,climb,load,env);
    assert(p.validNutrition());
    near(before.stomachFoodKg,p.stomachFoodKg+q.dryOutKg());
    near(solvent(before),solvent(p)+q.waterOutKg());
    near(salt(before),salt(p)+q.saltOutKg);
    near(energy(before),energy(p)+q.spentJ+q.spillJ);
    near(before.energyJ+q.absorbedJ(),p.energyJ+q.spentJ+q.spillJ);
    near(before.waterKg+q.solventKg,p.waterKg+q.waterOutKg());
    near(q.clearanceWaterKg,q.saltOutKg*Digestion::clearanceRatio);
    assert(q.starchKg>=0 && q.proteinKg>=0 && q.lipidKg>=0 && q.residueKg>=0);
    assert(q.sweatKg>=0 && q.saltOutKg>=0 && q.clearanceWaterKg>=0 && q.spillWaterKg>=0);
    assert(q.spentJ>=0 && q.spentJ<=q.demandJ && q.spillJ>=0);
    return q;
}

void ownership(){
    Player p;
    auto food=parcel(Shape::CoconutCluster,.22,.62,.0035);
    const auto before=food;
    food.stowed=true;
    assert(p.eat(food)==Bite::Empty);
    food.stowed=false;
    food.held=false;
    assert(p.eat(food)==Bite::Empty);
    food.held=true;
    food.spoilage=1;
    assert(p.eat(food)==Bite::Spoiled);
    food.spoilage=nanValue;
    assert(p.eat(food)==Bite::Spoiled);
    food.spoilage=0;
    assert(p.stomachWaterKg==0 && p.stomachFoodKg==0 && food.massKg==before.massKg);
    for(int i=0;i<8;++i){
        const double oldFood=food.massKg;
        assert(p.eat(food)==Bite::Ate);
        near(oldFood-food.massKg,Player::biteKg);
        assert(p.eat(food)==Bite::Chewing && food.held && !food.stowed);
        near(std::pow(food.radius/before.radius,3),food.massKg/before.massKg);
        near(food.dragArea/before.dragArea,std::pow(food.radius/before.radius,2));
        for(int frame=0;frame<30;++frame) step(p,1./30);
    }
    assert(p.eat(food)==Bite::Ate);
    near(p.stomachWaterKg+p.stomachFoodKg,Player::stomachCapacity);
    step(p,1);
    assert(p.eat(food)==Bite::Full);
    step(p,500);
    while(food.servingKg()>0){
        assert(p.eat(food)==Bite::Ate);
        step(p,10);
    }
    near(food.massKg,before.massKg-before.servingKg());
    assert(food.saltKg==0 && p.eat(food)==Bite::Empty);
}

Player consume(Shape shape,double damage=0){
    Player p;
    auto meal=parcel(shape,0.04,0.035,0.00025,damage);
    double start=meal.massKg;
    const double fuel=p.energyJ, water=p.waterKg;
    assert(p.eat(meal)==Bite::Ate);
    assert(meal.servingKg()==0 && meal.saltKg==0);
    near(meal.massKg+p.stomachFoodKg+p.stomachWaterKg,start);
    near(p.stomachWaterKg,0.035);
    near(p.stomachSaltKg,0.00025);
    near(p.stomachFoodKg,0.04);
    assert(p.energyJ==fuel && p.waterKg==water && p.validNutrition());
    return p;
}

void composition(){
    auto seed=consume(Shape::SeedHead);
    auto nut=consume(Shape::CoconutCluster);
    auto cone=consume(Shape::PineCone);
    assert(nut.pendingEnergyJ()>cone.pendingEnergyJ() && cone.pendingEnergyJ()>seed.pendingEnergyJ());
    auto spoiled=consume(Shape::CoconutCluster,0.8);
    near(spoiled.pendingEnergyJ(),0.36*nut.pendingEnergyJ());
    assert(spoiled.digestion.residueKg>nut.digestion.residueKg);
    assert(seed.digestion.starchKg(seed.stomachFoodKg)>cone.digestion.starchKg(cone.stomachFoodKg));
    auto a=step(seed,60);
    auto b=step(nut,60);
    assert(a.starchKg>b.starchKg && b.lipidKg>a.lipidKg);
    assert(a.absorbedJ()>b.absorbedJ()); // more early energy, lower total
    auto c=step(cone,60);
    assert(c.proteinKg>a.proteinKg && c.proteinKg>b.proteinKg);
    auto residue=step(spoiled,86400);
    assert(residue.residueKg>0.025 && spoiled.stomachFoodKg<1e-12);
    Player old;
    old.stomachFoodKg=.06; old.stomachWaterKg=.4; old.stomachSaltKg=.001;
    near(old.pendingEnergyJ(),.06*Player::fuelPerKg);
    step(old,540);
    near(old.stomachFoodKg,.06/std::exp(1.));
}

void saltyWater(){
    Player fresh,brine;
    fresh.waterKg=brine.waterKg=.45;
    auto water=parcel(Shape::CoconutCluster,0,0.08);
    auto salty=parcel(Shape::CoconutCluster,0,0.08,0.0028);
    assert(fresh.eat(water)==Bite::Ate && brine.eat(salty)==Bite::Salty);
    auto first=step(brine,75);
    step(fresh,75);
    assert(first.saltOutKg>0 && brine.digestion.saltLoadKg>0);
    assert(brine.speedFactor(0,0)<fresh.speedFactor(0,0));
    step(brine,7200);
    step(fresh,7200);
    near(fresh.waterKg-brine.waterKg,40*.0028);
    assert(salt(brine)<1e-14);

    // Salt cannot leave a depleted body for free. Subsequent water can
    // remove it, and the solvent debit must occur exactly once.
    Player dry;
    dry.waterKg=0;
    auto load=parcel(Shape::CoconutCluster,0,.001,.000035);
    assert(dry.eat(load)==Bite::Salty);
    auto held=step(dry,600);
    assert(dry.waterKg==0 && held.saltOutKg==0 && dry.digestion.saltLoadKg>0);
    auto drink=parcel(Shape::CoconutCluster,0,.08);
    assert(dry.eat(drink)==Bite::Ate);
    auto paid=step(dry,7200/8.);
    assert(paid.clearanceWaterKg>0 && salt(dry)<1e-6 && dry.waterKg>0);
}

void bounds(){
    Player full=consume(Shape::CoconutCluster);
    full.waterKg=Player::waterCapacity;
    full.energyJ=Player::fuelCapacity;
    auto rejected=step(full,60);
    assert(rejected.spillJ>0 && rejected.spillWaterKg>0);
    assert(full.energyJ==Player::fuelCapacity && full.waterKg==Player::waterCapacity);
    Player empty;
    empty.waterKg=empty.energyJ=0;
    auto depleted=step(empty,40,120,3,5);
    assert(depleted.demandJ>0 && !depleted.spentJ && !depleted.sweatKg);
    assert(empty.waterKg==0 && empty.energyJ==0);

    Player p;
    auto food=parcel(Shape::PineCone,.04,.02,.03);
    assert(p.eat(food)==Bite::Empty);
    food.saltKg=0;
    food.dryFoodKg=nanValue;
    assert(p.eat(food)==Bite::Empty);
    food.dryFoodKg=food.massKg;
    assert(p.eat(food)==Bite::Empty);
    auto regular=consume(Shape::PineCone);
    const auto old=regular;
    step(regular,-1); step(regular,0); step(regular,nanValue); step(regular,1,-1);
    step(regular,1,0,nanValue); step(regular,1,0,0,-1);
    PlayerEnvironment invalid;
    invalid.groundC=nanValue;
    step(regular,1,1,1,0,invalid);
    assert(energy(old)==energy(regular) && solvent(old)==solvent(regular) && old.biteCooldown==regular.biteCooldown);
    for(auto ptr:{&Digestion::lipidKg,&Digestion::proteinKg,&Digestion::residueKg,&Digestion::saltLoadKg}){
        auto bad=regular;
        bad.digestion.*ptr=-.01;
        assert(!bad.validNutrition());
        bad.digestion.*ptr=nanValue;
        assert(!bad.validNutrition());
    }
    auto bad=regular;
    bad.stomachSaltKg=1;
    assert(!bad.validNutrition());
    bad=regular; bad.digestion.proteinKg=1;
    assert(!bad.validNutrition());
}

Player hike(int fps){
    Player p;
    p.waterKg=.65;
    p.energyJ=900000;
    PlayerEnvironment weather{4,.86,5,.7,.22,9.81,16,13};
    for(int i=0;i<180*fps;++i){
        if(i%(20*fps)==0){
            auto food=parcel(i%(40*fps)?Shape::PineCone:Shape::SeedHead,.018,.02,.00022,0.13);
            assert(p.eat(food)==Bite::Ate);
        }
        const bool run=i%(10*fps)<6*fps;
        step(p,1./fps,(run?3.9:1.1)/fps,(run?.04:-.04)/fps,3,weather);
    }
    return p;
}

void cadence(){
    auto a=hike(30), b=hike(60), c=hike(120);
    std::printf("30/60 Hz deltas: %.6g J, %.6g kg, %.6g fatigue, %.6g chill\n",
                std::abs(a.energyJ-b.energyJ),std::abs(a.waterKg-b.waterKg),
                std::abs(a.fatigue-b.fatigue),std::abs(a.chill-b.chill));
    for(auto x:{a,b}){
        near(x.energyJ,c.energyJ,1e-8);
        near(x.waterKg,c.waterKg,1e-10);
        near(x.stomachWaterKg,c.stomachWaterKg);
        near(x.stomachFoodKg,c.stomachFoodKg);
        near(x.pendingEnergyJ(),c.pendingEnergyJ(),2e-10);
        near(x.digestion.saltLoadKg,c.digestion.saltLoadKg);
        near(x.fatigue,c.fatigue,1e-6);
        near(x.chill,c.chill,1e-7);
    }

    // A single hour at full reserves must lose the same early surplus
    // as small steps. An uncapped integral would spend it later.
    auto skip=consume(Shape::CoconutCluster);
    skip.waterKg=Player::waterCapacity;
    skip.energyJ=Player::fuelCapacity;
    auto reference=skip;
    auto total=step(skip,3600);
    NutritionFlux fine;
    for(int i=0;i<36000;++i) fine+=step(reference,0.1);
    near(skip.waterKg,reference.waterKg,1e-7);
    near(skip.energyJ,reference.energyJ,1e-8);
    near(total.spillWaterKg,fine.spillWaterKg,1e-7);
    near(total.spillJ,fine.spillJ,1e-8);
}
} // namespace

int main(){
    ownership(); composition(); saltyWater(); bounds(); cadence();
    std::puts("PASS edible mass, profiles, spoilage, salt debt, overflow and sustained movement");
}
