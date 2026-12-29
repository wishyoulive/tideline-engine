// Deterministic encounter tests using the ordinary habitat and rig builder.
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl::phys;
using namespace tl::phys::fol;

namespace {
#define CHECK(expr) do { if(!(expr)) { std::fprintf(stderr,"%s:%d %s\n",__FILE__,__LINE__,#expr); std::abort(); } } while(false)
constexpr double floorY=0.10;
constexpr double dt=0.05;
double sq(double x){return x*x;}

struct Shore {
    double wall=0,ridge=0,depth=0;
    int probes=0;
    FoliageWeather weather(){
        FoliageWeather e;
        e.sunElevationRad=rd::kPi/2;
        e.sunIntensity=1;
        e.cloudCover=e.windSpeed=0;
        e.user=this;
        e.surface=[](void* user,double x,double) {
            auto& shore=*static_cast<Shore*>(user);
            Surface s;
            s.bed=floorY+(std::abs(x-0.55)<0.09?shore.ridge:0.);
            s.depth=shore.depth;
            return s;
        };
        e.overlap=[](void* user,rd::Vec3 p,double r,Obstacle&) {
            auto& shore=*static_cast<Shore*>(user);
            ++shore.probes;
            if(!shore.wall) return false;
            double dx=std::max(0.,std::abs(p.x-0.55)-0.09);
            double dz=std::max(0.,std::abs(p.z)-0.22);
            double dy=std::max(0.,p.y-floorY-shore.wall);
            return sq(dx)+sq(dy)+sq(dz)<sq(r);
        };
        return e;
    }
};

FoliageSystem habitat(bool graze=false) {
    FoliageSystem f;
    Shore coast;
    auto e=coast.weather();
    PlantPlacement site;
    site.y=floorY;
    site.seed=123;
    f.initialize({site},e);
    f.seedWildlife(1337,e);
    CHECK(f.crabs.size()==1 && f.crabs.front().x==0 && f.crabs.front().z==0);
    auto& c=f.crabs.front();
    c.yaw=c.gait=0;
    c.trait=1;
    f.plants.front().dead=!graze;
    return f;
}

DetachedPart food(double x,double z=0) {
    DetachedPart m;
    m.shape=uint8_t(LeafShape::SeedHead);
    m.radius=0.07;
    m.massKg=m.originalMassKg=0.025;
    m.waterKg=0.01;
    m.dryFoodKg=0.0006;
    m.saltKg=0.0002;
    m.pos[0]=x; m.pos[1]=floorY+m.radius; m.pos[2]=z;
    return m;
}

void same(const Crab& a,const Crab& b) {
    CHECK(a.x==b.x && a.z==b.z && a.vx==b.vx && a.vz==b.vz && a.yaw==b.yaw && a.gait==b.gait);
    CHECK(a.alert==b.alert && a.retreatX==b.retreatX && a.retreatZ==b.retreatZ && a.detour==b.detour);
    CHECK(a.feeding==b.feeding && a.reserveKg==b.reserveKg && a.wasteKg==b.wasteKg);
    CHECK(a.age==b.age && a.alive==b.alive && a.validEncounter());
}

void sensing(){
    Shore shore;
    auto e=shore.weather();
    auto visible=[&](FoliageSystem f,DetachedPart target) {
        auto quiet=f;
        f.detached.push_back(target);
        f.stepWildlife(dt,e);
        quiet.stepWildlife(dt,e);
        return f.crabs[0].vx!=quiet.crabs[0].vx || f.crabs[0].vz!=quiet.crabs[0].vz;
    };
    auto f=habitat();
    CHECK(visible(f,food(2.35)));
    shore.wall=1.5;
    CHECK(!visible(f,food(2.35)));
    shore.wall=0;
    shore.ridge=0.24;
    CHECK(!visible(f,food(2.35)));
    shore.ridge=0;
    e.cloudCover=1;
    CHECK(!visible(f,food(2.35)));
    e.cloudCover=0;
    Plant crown;
    crown.y=floorY;
    crown.height=4.2;
    crown.crownArea=4;
    crown.leafArea=40;
    f.plants.push_back(crown);
    CHECK(!visible(f,food(2.35)));
    f.plants.back().x=25;
    CHECK(visible(f,food(2.35)));
    e.sunElevationRad=-0.35;
    CHECK(!visible(f,food(2.35)));
    e.windSpeed=5;
    e.windDirRad=-rd::kPi/2;
    CHECK(visible(f,food(2.35)));
    f.plants.back().x=1;
    CHECK(!visible(f,food(2.35)));
    f.plants.back().dead=true;
    e.windDirRad=rd::kPi/2;
    CHECK(!visible(f,food(2.35)));
    CHECK(visible(f,food(0.2)));
    for(int i=0;i<9;++i) {
        auto part=food(0.04);
        if(i==0) part.held=true;
        if(i==1) part.stowed=true;
        if(i==2) part.spoilage=1;
        if(i==3) part.pos[1]+=0.8;
        if(i==4) part.vel[0]=1.4;
        if(i==5) part.dryFoodKg=0;
        if(i==6) part.pos[1]=floorY-0.05;
        if(i==7) part.massKg=part.dryFoodKg;
        if(i==8) part.angVel[1]=25;
        CHECK(!visible(f,part));
    }
    auto many=habitat();
    many.detached.assign(1280,food(2.35));
    shore.wall=1.5;
    shore.probes=0;
    e.sunElevationRad=1.5;
    many.stepWildlife(dt,e);
    CHECK(shore.probes<100);
}

void escape(){
    auto f=habitat();
    Shore shore;
    auto e=shore.weather();
    e.playerRadius=0.60;
    e.playerX=2.9;
    e.walkerFeet={2.9,floorY,0};
    e.walkerHeight=1.68;
    e.walkerVelocity={4.0,0,0};
    f.stepWildlife(dt,e);
    CHECK(f.crabs[0].alert==0);
    e.walkerVelocity.x=-4.0;
    shore.wall=1.5;
    f.stepWildlife(dt,e);
    CHECK(f.crabs[0].alert==0);
    shore.wall=0;
    f.stepWildlife(dt,e);
    const auto& c=f.crabs.front();
    CHECK(c.alert>0.65 && c.retreatX<-0.98 && c.vx<0);
    e.playerRadius=0;
    f.detached.push_back(food(c.x,c.z));
    f.stepWildlife(dt,e);
    CHECK(c.alert>0.35 && c.vx<0 && c.feeding==0 && f.detached[0].dryFoodKg==0.0006);

    auto replay=habitat();
    replay.restoreWildlife(f.crabs);
    replay.detached=f.detached;
    for(int i=0;i<120;++i) {
        f.stepWildlife(dt,e);
        replay.stepWildlife(dt,e);
        same(c,replay.crabs.front());
        CHECK(f.detached[0].massKg==replay.detached[0].massKg);
    }
    CHECK(c.alert==0 && f.detached[0].dryFoodKg<0.0006);
    auto bad=f.crabs;
    bad[0].alert=1;
    bad[0].retreatX=0;
    bad[0].retreatZ=0;
    CHECK(!bad[0].validEncounter());
    replay.restoreWildlife(bad);
    same(c,replay.crabs.front());
    bad[0].detour=std::numeric_limits<double>::quiet_NaN();
    CHECK(!bad[0].validEncounter());
    e.playerRadius=0.6;
    e.playerX=c.x;
    e.playerZ=c.z;
    e.walkerVelocity={};
    f.stepWildlife(dt,e);
    CHECK(c.alert>0.9 && c.validEncounter());
}

void reach(){
    Shore shore;
    auto e=shore.weather();
    auto f=habitat();
    f.detached.push_back(food(1.20));
    auto& c=f.crabs[0];
    auto& item=f.detached[0];
    auto ledger=[&](){return item.massKg+c.reserveKg+c.wasteKg;};
    const double initial=ledger(),energy=c.energyJ();
    const auto before=item;
    // Low lip obstructs the shell, but leaves the eye ray open.
    shore.wall=0.015;
    int around=0,pinches=0;
    const auto initialNodes=f.plants[c.rig].nodes;
    for(int i=0;i<260;++i) {
        const double remaining=item.dryFoodKg;
        f.stepWildlife(dt,e);
        CHECK(c.validEncounter() && c.reserveKg>=0 && c.reserveKg<=Crab::capacityKg);
        CHECK(std::abs(initial-ledger())<3e-15);
        CHECK(item.waterKg==before.waterKg && item.saltKg==before.saltKg);
        CHECK(std::abs((before.massKg-item.massKg)-(before.dryFoodKg-item.dryFoodKg))<3e-15);
        CHECK(item.dryFoodKg<=remaining && remaining-item.dryFoodKg<=1.2e-5*dt+1e-16);
        CHECK(std::hypot(c.x-c.homeX,c.z-c.homeZ)<=7);
        Obstacle obstacle;
        CHECK(!e.overlap(e.user,{c.x,floorY+0.05,c.z},0.09,obstacle));
        if(std::abs(c.z)>0.28 && c.detour!=0) ++around;
        if(c.feeding>0.5) {
            ++pinches;
            CHECK(std::hypot(c.x-item.pos[0],c.z-item.pos[2])<item.radius+0.1);
            const auto& rig=f.plants[c.rig];
            if(pinches==1) {
                auto relaxed=habitat();
                auto snapshot=f.crabs;
                snapshot[0].feeding=0;
                relaxed.restoreWildlife(snapshot);
                const auto& bones=relaxed.plants[c.rig].nodes;
                CHECK(rig.nodes[0].worldPos[1]==bones[0].worldPos[1]);
                CHECK(std::abs(rig.nodes[9].worldPos[1]-bones[9].worldPos[1])+
                      std::abs(rig.nodes[21].worldPos[1]-bones[21].worldPos[1])>0.002);
            }
            for(size_t k=0;k<rig.nodes.size();++k)
                CHECK(rig.nodes[k].length==initialNodes[k].length);
        }
    }
    CHECK(around>0 && pinches>15 && c.energyJ()>energy);
    const double shrink=item.radius/before.radius;
    CHECK(std::abs(shrink*shrink*shrink-item.massKg/before.massKg)<5e-14);
    CHECK(std::abs(shrink*shrink-item.dragArea/before.dragArea)<5e-14);
    std::printf("Detour ticks %d, feeding ticks %d, consumed %.6f g\n",
                around,pinches,1000*(before.dryFoodKg-item.dryFoodKg));

    // Restored encounter and detached matter advance on the same fixed
    // 20 Hz clock whether the caller batches or presents each tick.
    auto split=f;
    f.stepWildlife(0.25,e);
    for(int i=0;i<5;++i) split.stepWildlife(dt,e);
    same(f.crabs[0],split.crabs[0]);
    CHECK(f.detached[0].dryFoodKg==split.detached[0].dryFoodKg);
}

void competition(){
    Shore shore;
    auto e=shore.weather();
    auto f=habitat();
    f.crabs[0].z=f.crabs[0].homeZ=-0.16;
    Crab neighbour=f.crabs[0];
    neighbour.z=neighbour.homeZ=0.16;
    neighbour.rig=uint32_t(f.plants.size());
    auto rig=f.plants[f.crabs[0].rig];
    rig.z=0.16;
    f.plants.push_back(std::move(rig));
    f.crabs.push_back(neighbour);
    f.detached.push_back(food(1));
    auto& a=f.crabs[0];
    auto& b=f.crabs[1];
    const auto& item=f.detached[0];
    const double total=item.massKg+a.reserveKg+b.reserveKg;
    double minGap=1;
    bool ateA=false,ateB=false;
    for(int i=0;i<360;++i){
        f.stepWildlife(dt,e);
        minGap=std::min(minGap,std::hypot(a.x-b.x,a.z-b.z));
        CHECK(std::abs(total-(item.massKg+a.reserveKg+b.reserveKg+a.wasteKg+b.wasteKg))<1e-14);
        ateA|=a.feeding>0.4;
        ateB|=b.feeding>0.4;
    }
    CHECK(minGap>=0.124 && minGap<0.13);
    CHECK(ateA && ateB);
}

void resources(){
    Shore shore;
    auto e=shore.weather();
    auto f=habitat();
    f.detached.push_back(food(0));
    auto& item=f.detached[0];
    item.dryFoodKg=0.000000013;
    const double mass=item.massKg,water=item.waterKg;
    const auto before=f.crabs[0];
    f.stepWildlife(dt,e);
    auto& c=f.crabs[0];
    CHECK(item.dryFoodKg==0 && item.massKg==mass-0.000000013 && item.waterKg==water);
    CHECK(std::abs(c.reserveKg+c.wasteKg-before.reserveKg-0.000000013)<1e-17);
    item=food(c.x,c.z);
    c.reserveKg=Crab::capacityKg-1e-8;
    f.stepWildlife(dt,e);
    CHECK(std::abs(item.dryFoodKg-(0.0006-1e-8/0.75))<1e-16);
    CHECK(c.reserveKg<Crab::capacityKg && c.reserveKg>Crab::capacityKg-1e-8);
    shore.depth=0.12;
    const auto dry=item.dryFoodKg;
    f.stepWildlife(dt,e);
    CHECK(item.dryFoodKg==dry);

    // A bite debits one tissue immediately, including cell stores. Sugar
    // in the plant is kg carbon, unlike the animal's kg dry equivalent.
    shore.depth=0;
    auto plants=habitat(true);
    auto& grazer=plants.crabs[0];
    grazer.reserveKg=0.0003;
    const auto& p=plants.plants[0];
    const double initial=p.sugarKg+0.40*(grazer.reserveKg+grazer.wasteKg);
    const auto initialTissues=p.tissues;
    plants.stepWildlife(dt,e);
    CHECK(grazer.feeding>0 && p.sugarKg==p.carbonKg);
    CHECK(std::abs(initial-p.sugarKg-0.40*(grazer.reserveKg+grazer.wasteKg))<1e-15);
    unsigned count=0;
    for(size_t k=0;k<p.nodes.size();++k) if(p.tissues[k].sugarKg!=initialTissues[k].sugarKg) {
        ++count;
        CHECK(p.nodes[k].kind!=NodeKind::Root);
        CHECK(p.tissues[k].sugarKg<initialTissues[k].sugarKg);
        for(size_t j=0;j<p.nodes[k].cellCount;++j) {
            const auto& cell=p.cells[p.nodes[k].firstCell+j];
            CHECK(cell.carbon==p.tissues[k].sugarKg*cell.sugarShare);
        }
    }
    CHECK(count==1);
}
}

int main(){
    sensing();
    escape();
    reach();
    resources();
    competition();
    std::puts("PASS crab sight, wind and canopy, evasion, obstacles, replay, claws and carbon accounting");
}
