#include "physics/engine/plant_archive.h"
#include "physics/engine/succession.h"
#include "render/shorebird_mesh.h"
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

using namespace tl::phys;
using namespace tl::phys::fol;
using Bird=Shorebird;
using rd::Vec3;

namespace {
FoliageWeather beach() {
    FoliageWeather e;
    e.surface=[](void*,double,double){
        Surface s;
        s.bed=.1; s.wetness=.56;
        return s;
    };
    return e;
}
FoliageSystem habitat(unsigned n=5,bool birds=true) {
    FoliageSystem f;
    std::vector<PlantPlacement> sites;
    for(unsigned i=0;i<n;++i) sites.push_back({Species::DuneGrass,5.*i,.1,0,0,i+13});
    auto e=beach();
    f.initialize(sites,e);
    f.seedWildlife(9,e);
    if(birds) f.seedShorebirds(9,e);
    return f;
}
double budget(const FoliageSystem& f) {
    double total=0;
    for(const auto& b:f.shorebirds) total+=b.reserveKg+b.wasteKg;
    for(const auto& c:f.crabs) total+=c.reserveKg+c.wasteKg;
    for(const auto& p:f.plants) total+=p.sugarKg/.40;
    for(const auto& item:f.detached) total+=item.dryFoodKg;
    return total;
}
Vec3 pos(const SkeletonNode& n) {
    return {n.worldPos[0],n.worldPos[1],n.worldPos[2]};
}
rd::Quat rotation(const SkeletonNode& n) {
    auto q=n.worldQuat;
    return {q[3],q[0],q[1],q[2]};
}
void checkPose(const FoliageSystem& f) {
    for(const auto& b:f.shorebirds){
        auto& p=f.plants[b.rig];
        assert(p.isShorebird() && p.dead!=b.alive());
        assert(std::hypot(b.x-p.x,b.z-p.z)<=Bird::range+1e-10);
        assert(std::hypot(b.vx,b.vz)<=6.60001 && std::abs(b.vy)<=4);
        assert(b.reserveKg>=0 && b.reserveKg<=Bird::capacityKg);
        assert(std::abs(b.reserveKg+b.wasteKg-Bird::startKg-b.ingestedKg)<1e-13);
        for(auto& n:p.nodes) assert(plant_archive::rotation(n.worldQuat));
        auto link=[&](unsigned joint,Vec3 offset) {
            auto& n=p.nodes[joint];
            assert(length(pos(n)+rotation(n).rotate(offset)-pos(p.nodes[joint+1]))<1e-10);
        };
        link(Bird::Neck,{0,Bird::throat,0});
        for(auto j:{Bird::LeftLeg,Bird::RightLeg}){
            link(j,{0,Bird::upper,0});
            link(j+1,{0,Bird::lower,0});
        }
        link(Bird::LeftWing,{-Bird::arm,0,0});
        link(Bird::RightWing,{Bird::arm,0,0});
    }
}
FoliageSystem roundTrip(const FoliageSystem& f,char version='3') {
    auto bytes=encodePlants(f);
    assert(bytes.size()>4 && bytes[3]==version);
    assert(validPlantArchive(bytes,f.crabs,f.detached));
    FoliageSystem g;
    assert(decodePlants(g,bytes) && bindPlantActors(g,f.crabs,f.detached));
    assert(g.shorebirds==f.shorebirds && encodePlants(g)==bytes);
    return g;
}
void habitatTest() {
    auto f=habitat(18,false);
    assert(f.crabs.size()==18);
    auto old=encodePlants(f);
    auto e=beach();
    e.surface=[](void*,double,double){ Surface s; s.bed=.1; return s; };
    f.seedShorebirds(9,e);
    assert(f.shorebirds.empty() && encodePlants(f)==old);
    e.surface=[](void*,double,double){ Surface s; s.depth=.2; return s; };
    f.seedShorebirds(9,e);
    assert(f.shorebirds.empty());
    e=beach();
    e.overlap=[](void*,Vec3,double,Obstacle&){return true;};
    f.seedShorebirds(9,e);
    assert(f.shorebirds.empty() && habitat(2).shorebirds.empty());
    assert(roundTrip(f,'1').shorebirds.empty());
    f.seedShorebirds(9,beach());
    assert(f.shorebirds.size()==Bird::maxCount && f.plants.size()==39);
    auto before=encodePlants(f);
    f.seedShorebirds(321,beach());
    assert(before==encodePlants(f));
    for(auto& b:f.shorebirds) {
        assert(f.snapshot.plants[b.rig].b[3]==-2);
        for(auto& other:f.shorebirds)
            if(&b!=&other) assert(std::hypot(b.x-other.x,b.z-other.z)>=15);
    }
    checkPose(f);
    auto g=roundTrip(f);
    auto t=std::chrono::steady_clock::now();
    for(int i=0;i<2000;++i) g.stepWildlife(.05,beach());
    double micros=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count()/2000;
    std::printf("18 crab territories and 3 shorebirds, %.1f us/tick\n",micros);
    assert(std::abs(budget(f)-budget(g))<1e-12);
    checkPose(g);
}
void feedingTest() {
    auto f=habitat();
    auto e=beach();
    assert(f.shorebirds.size()==1);
    auto& b=f.shorebirds[0];
    auto version=f.structureVersion;
    double total=budget(f);
    bool warning=false;
    for(int i=0;i<600 && b.probe==0;++i) {
        f.stepWildlife(.05,e);
        for(auto& c:f.crabs) warning|=c.alive && c.alert>.3 && c.validEncounter();
        checkPose(f);
    }
    assert(warning && b.probe>0 && !b.captures);
    auto g=roundTrip(f); // halfway through the physical strike
    Crab* prey=nullptr;
    for(int i=0;i<50 && !prey;++i) {
        auto prior=f.crabs;
        f.stepWildlife(.05,e);
        g.stepWildlife(.05,e);
        for(size_t j=0;j<prior.size();++j)
            if(prior[j].alive && !f.crabs[j].alive) prey=&f.crabs[j];
    }
    assert(prey && !prey->reserveKg && b.captures==1 && b.cooldown>=95 && b.ingestedKg>0);
    auto& head=f.plants[b.rig].nodes[Bird::Head];
    auto tip=pos(head)+rotation(head).rotate(Bird::billTip);
    assert(length(tip-Vec3{prey->x,f.plants[prey->rig].y+.044,prey->z})<=.058);
    f.updateSnapshot();
    assert(f.snapshot.nodes[f.snapshot.plantNodeBase[prey->rig]].scale==0);
    assert(encodePlants(f)==encodePlants(g) && f.shorebirds==g.shorebirds);
    assert(std::abs(total-budget(f))<1e-13 && f.structureVersion==version);
    assert(b.reserveKg>=Bird::feedBelowKg);
    // Digestion has finished, but reserves still suppress wasteful hunts.
    for(int i=0;i<700;++i) f.stepWildlife(.25,e);
    assert(!b.cooldown && b.captures==1 && std::abs(total-budget(f))<1e-12);
    roundTrip(f);
}
void barriersTest() {
    auto f=habitat();
    auto e=beach();
    auto& b=f.shorebirds[0];
    b.cooldown=0; b.yaw=rd::kPi/2; b.probe=1; b.x=-.15; b.z=0;
    f.crabs[0].x=.1;
    e.overlap=[](void*,Vec3 p,double r,Obstacle&){return std::abs(p.x)<r;};
    f.stepShorebirds(.05,e);
    assert(!b.captures && b.probe<1); // wall between bill and shell
    b.probe=1;
    e=beach();
    e.surface=[](void*,double x,double){Surface s; s.bed=.1; s.depth=x>0?.085:0.; return s;};
    f.stepShorebirds(.05,e);
    assert(!b.captures);
    e=beach(); e.sunElevationRad=-.4;
    for(int i=0;i<300;++i) f.stepWildlife(.05,e);
    assert(!b.captures);
    b.wasteKg+=b.reserveKg-1e-15;
    b.reserveKg=1e-15;
    f.stepWildlife(.05,e);
    f.updateSnapshot();
    assert(!b.alive() && f.snapshot.nodes[f.snapshot.plantNodeBase[b.rig]].scale==0);
    f.seedShorebirds(9,beach());
    assert(f.shorebirds.size()==1 && !b.alive());
    roundTrip(f);
}
void reachTest() {
    auto f=habitat();
    auto& b=f.shorebirds[0];
    auto e=beach();
    auto crabs=f.crabs;
    crabs[0].yaw=0;
    f.restoreWildlife(crabs); // approach the narrow axis of the shell
    b.cooldown=0; b.probe=1; b.yaw=0; b.x=0; b.z=-.277;
    f.stepShorebirds(.001,e);
    auto& head=f.plants[b.rig].nodes[Bird::Head];
    auto tip=pos(head)+rotation(head).rotate(Bird::billTip);
    // Inside a shell-width bounding sphere, but short of the front edge.
    assert(length(tip-Vec3{0,.144,0})<.058 && !b.captures);
    b.z=-.232;
    f.stepShorebirds(.001,e);
    assert(b.captures==1 && !f.crabs[0].alive);
}
void flightTest() {
    auto f=habitat();
    auto e=beach();
    auto& b=f.shorebirds[0];
    double start=b.x, wall=start+1;
    e.user=&wall;
    e.overlap=[](void* u,Vec3 p,double r,Obstacle&){return std::abs(p.x-*static_cast<double*>(u))<r;};
    e.playerX=start-.65; e.playerZ=b.z; e.playerRadius=.4;
    e.walkerHeight=1.8; e.walkerFeet={e.playerX,.1,e.playerZ};
    e.walkerVelocity={1,0,0};
    for(int i=0;i<8;++i) {
        f.stepWildlife(.05,e);
        checkPose(f);
        assert(b.x+.135<=wall && !b.captures);
    }
    assert(b.x>start && b.alert>.4 && b.spread==1 && f.plants[b.rig].y>.5);
    auto g=roundTrip(f);
    e=beach();
    for(int i=0;i<80;++i) {
        f.stepWildlife(.05,e); g.stepWildlife(.05,e);
        checkPose(f);
    }
    assert(f.shorebirds==g.shorebirds && encodePlants(f)==encodePlants(g));
    assert(!b.spread && f.plants[b.rig].y==.1);
    e.surface=[](void*,double,double){Surface s; s.depth=.48; return s;};
    for(int i=0;i<80;++i) f.stepWildlife(.25,e);
    assert(b.spread==1 && f.plants[b.rig].y>.48 && !b.captures);
    checkPose(f);
}
void archiveTest() {
    auto f=habitat(18);
    auto invalid=[&](auto damage) {
        auto copy=f;
        damage(copy);
        assert(encodePlants(copy).empty());
    };
    invalid([](auto& g){g.shorebirds[0].rig=g.shorebirds[1].rig;});
    invalid([](auto& g){g.shorebirds[0].rig=0;});
    invalid([](auto& g){g.shorebirds.clear();});
    invalid([](auto& g){g.shorebirds[0].reserveKg+=1e-6;});
    invalid([](auto& g){g.shorebirds[0].vx=8;});
    invalid([](auto& g){g.shorebirds[0].x+=20;});
    invalid([](auto& g){g.shorebirds[0].vy=std::numeric_limits<double>::quiet_NaN();});
    invalid([](auto& g){g.plants[g.shorebirds[0].rig].dead=true;});
    auto bytes=encodePlants(f);
    auto corrupt=[&](auto mutate){
        auto bad=bytes;
        mutate(bad);
        uint32_t hash=plant_archive::checksum(std::span(bad).first(bad.size()-4));
        std::memcpy(bad.data()+bad.size()-4,&hash,4);
        assert(!decodePlants(f,bad) && bytes==encodePlants(f));
    };
    corrupt([](auto& data){data[3]='2';});
    corrupt([](auto& data){data[3]='1';});
    corrupt([](auto& data){data.pop_back();});
    assert(!validPlantArchive(bytes,std::span(f.crabs).first(f.crabs.size()-1),{}));
    auto mismatched=f.crabs;
    mismatched[0].alive=false;
    mismatched[0].reserveKg=0;
    assert(!validPlantArchive(bytes,mismatched,{}));
    // Exercise both a shifted rig index and a detached branch in FOL3.
    auto h=habitat(5,false);
    h.plants.emplace_back().construction=true;
    h.plants.back().nodes.emplace_back();
    h.seedShorebirds(9,beach());
    unsigned old=h.shorebirds.front().rig;
    FoliageSystem source;
    source.initialize({{Species::BeachShrub,1,.1,-1,0,1337}},beach());
    auto slot=insertPlant(h,std::move(source.plants[0]));
    assert(slot==old-1 && h.shorebirds.front().rig==old+1);
    auto& nodes=h.plants[slot].nodes;
    auto n=std::find_if(nodes.begin(),nodes.end(),[](auto& item){return item.kind==NodeKind::Branch;});
    assert(n!=nodes.end());
    auto at=pos(*n)+rotation(*n).rotate({0,.9*n->length,0});
    auto force=rotation(*n).rotate({1.2*n->maxStress*.0005/(.9*n->length),0,0});
    assert(h.strikeBranch(uint32_t(slot),uint32_t(n-nodes.begin()),at,force,.0005));
    h.step(.05,beach(),0);
    assert(roundTrip(h).branches.size()==1);
}
void meshTest() {
    std::vector<float> vertices;
    std::vector<uint32_t> full,coarse;
    bool bill=false;
    for(unsigned i=0;i<Bird::joints;++i) {
        size_t first=vertices.size()/12,a=full.size(),b=coarse.size();
        tl::canopy::OrganMesh mesh{vertices,full,coarse,float(i),37,1,1,9};
        tl::canopy::shorebirdPart(mesh,i);
        auto point=[&](uint32_t k){auto v=vertices.data()+12*k; return Vec3{v[0],v[1],v[2]};};
        assert(vertices.size()%12==0);
        for(size_t j=first;j<vertices.size()/12;++j){
            auto v=vertices.data()+j*12;
            for(int k=0;k<12;++k) assert(std::isfinite(v[k]));
            assert(std::abs(length(Vec3{v[3],v[4],v[5]})-1)<1e-5);
            assert(v[8]==i && v[9]==37 && v[10]>0 && v[10]<.5 && v[10]!=.25 && v[10]!=.375);
            assert(v[11]>0 && v[11]<=1);
            if(i==Bird::Head && length(point(uint32_t(j))-Bird::billTip)<1e-7) bill=true;
        }
        auto check=[&](auto& stream,size_t start) {
            assert(start<stream.size() && stream.size()%3==0);
            for(size_t j=start;j<stream.size();j+=3) {
                for(size_t n=j;n<j+3;++n) assert(stream[n]>=first && stream[n]<vertices.size()/12);
                Vec3 p=point(stream[j]);
                assert(length(cross(point(stream[j+1])-p,point(stream[j+2])-p))>1e-11);
            }
        };
        check(full,a);
        check(coarse,b);
    }
    assert(bill && full.size()/3<2500 && coarse.size()<full.size()/2);
    std::printf("Shorebird mesh %zu vertices, %zu full and %zu coarse triangles\n",
                vertices.size()/12,full.size()/3,coarse.size()/3);
}
} // namespace

int main() {
    meshTest();
    habitatTest();
    feedingTest();
    barriersTest();
    reachTest();
    flightTest();
    archiveTest();
    std::puts("PASS shorebird habitat, contact feeding, flight, mass, replay and mesh");
}
