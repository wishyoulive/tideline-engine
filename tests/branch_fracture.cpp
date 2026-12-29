#include "physics/engine/plant_archive.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

using namespace tl::phys;
using namespace tl::phys::fol;
using rd::Vec3;
using rd::Quat;

namespace {
constexpr double tick=SceneMotion::interval;
FoliageWeather still(){
    FoliageWeather e;
    e.windSpeed=0;
    e.seaLevel=-50;
    e.groundAt=[](void*,double,double){ return 0.; };
    return e;
}
template<class T> Vec3 vec(const T* v){ return {v[0],v[1],v[2]}; }
Quat quat(const double* v){ return {v[3],v[0],v[1],v[2]}; }
bool near(double a,double b,double tolerance=1e-10){
    return std::abs(a-b)<tolerance*(1+std::abs(b));
}
bool near(Vec3 a,Vec3 b,double tolerance=1e-10){
    return near(rd::length(a-b),0,tolerance);
}
double carbon(const Plant& p){ return p.sugarKg+0.45*p.biomassKg; }

struct Blow {
    uint32_t node;
    Vec3 point,impulse;
    double dt;
    explicit Blow(const Plant& p,uint32_t target):node(target){
        auto& n=p.nodes[node];
        dt=0.0005;
        auto q=quat(n.worldQuat);
        point=vec(n.worldPos)+q.rotate({0,0.9*n.length,0});
        impulse=q.rotate({1.2*n.maxStress*dt/(0.9*n.length),0,0});
    }
    bool hit(FoliageSystem& f,double scale=1) const {
        return f.strikeBranch(0,node,point,impulse*scale,dt);
    }
};

void checkOwnership(const FoliageSystem& f){
    const auto& p=f.plants[0];
    std::vector<uint8_t> seen(p.nodes.size());
    for(auto& b:f.branches){
        assert(b.plant==0 && b.root==b.pieces.front().node);
        auto q=quat(b.quat);
        for(auto& part:b.pieces){
            assert(part.node<seen.size() && !seen[part.node]++);
            const auto& n=p.nodes[part.node];
            assert(n.separated() && (part.node==b.root || (n.parent>=0 && seen[n.parent])));
            const auto& t=p.tissues[part.node];
            assert(t.waterKg==0 && t.waterCapKg==0 && t.sugarKg==0 && t.biomassKg==0);
            for(uint32_t j=0;j<n.cellCount;++j) assert(!p.cells[n.firstCell+j].alive);
            if(n.kind==NodeKind::Leaf) assert(p.leaves[n.leafIndex].abscised);
            auto& gpu=f.snapshot.nodes[f.snapshot.plantNodeBase[0]+part.node];
            assert(gpu.scale<0 && near(vec(gpu.pos),vec(b.pos)+q.rotate(part.offset),2e-5));
            if(n.kind!=NodeKind::Leaf) assert(gpu.sizeM[0]==float(b.root+1));
        }
    }
    for(size_t i=0;i<seen.size();++i){
        const auto& n=p.nodes[i];
        assert(n.separated()==bool(seen[i]));
        if(n.parent>=0 && seen[n.parent] && !seen[i])
            assert(n.kind==NodeKind::Leaf && p.leaves[n.leafIndex].abscised);
    }
}
void compare(const FoliageSystem& a,const FoliageSystem& b){
    auto bytes=encodePlants(a);
    assert(bytes.size()>4 && bytes==encodePlants(b));
    assert(a.snapshot.nodes.size()==b.snapshot.nodes.size());
    assert(!std::memcmp(a.snapshot.nodes.data(),b.snapshot.nodes.data(),
                        a.snapshot.nodes.size()*sizeof(FoliageGpuNode)));
}
void checkArchive(const FoliageSystem& f){
    auto saved=encodePlants(f);
    assert(saved.size()>64 && saved[3]=='2');
    FoliageSystem after;
    assert(decodePlants(after,saved));
    compare(f,after);
    auto bad=[&](size_t at,auto value){
        auto copy=saved;
        std::memcpy(copy.data()+at,&value,sizeof(value));
        uint32_t hash=plant_archive::checksum(std::span(copy).first(copy.size()-4));
        std::memcpy(copy.data()+copy.size()-4,&hash,4);
        assert(!decodePlants(after,copy));
        compare(f,after);
    };
    // Each part ends in a raw node index and mass. Recompute the checksum
    // to exercise membership and mass validation independently.
    bad(saved.size()-16,UINT32_MAX);
    bad(saved.size()-16,f.branches.back().root);
    bad(saved.size()-12,std::numeric_limits<double>::quiet_NaN());
    bad(saved.size()-12,0.125);
    after.branches.clear();
    assert(encodePlants(after).empty());
}

double impactTest(){
    auto e=still();
    FoliageSystem f;
    f.initialize({{Species::BeachShrub,1,2.5,-1,0,1337}},e);
    auto old=encodePlants(f);
    assert(old.size()>4 && old[3]=='1');
    auto& p=f.plants[0];
    const Plant before=p;
    auto i=std::find_if(p.nodes.begin(),p.nodes.end(),[](auto& n){return n.kind==NodeKind::Branch;});
    assert(i!=p.nodes.end());
    Blow hit(p,uint32_t(i-p.nodes.begin()));
    assert(!f.strikeBranch(0,hit.node,hit.point,hit.impulse,0));
    assert(!f.strikeBranch(0,hit.node,hit.point+Vec3{0,10,0},hit.impulse,hit.dt));
    FoliageSystem weak;
    assert(decodePlants(weak,old) && !hit.hit(weak,0.3));
    auto& joint=weak.plants[0].nodes[hit.node];
    assert(weak.branches.empty() && !joint.broken && std::abs(joint.bendVZ)>0);
    // Axial loads lack the transverse lever arm.
    assert(!f.strikeBranch(0,hit.node,hit.point,
           quat(i->worldQuat).rotate({0,rd::length(hit.impulse),0}),hit.dt));
    assert(hit.hit(f) && f.branches.size()==1 && !hit.hit(f));
    auto& b=f.branches[0];
    assert(b.root==hit.node && b.pieces.size()>4 && b.supports.size()>2);
    assert(near(b.waterKg+p.waterKg,before.waterKg) && near(b.biomassKg+p.biomassKg,before.biomassKg));
    assert(near(b.sugarKg+p.sugarKg,before.sugarKg) && near(b.carbonKg+carbon(p),carbon(before)));
    assert(near(b.waterKg,p.exchange.shedWaterKg) && near(b.carbonKg,p.exchange.shedCarbonKg));
    assert(near(b.massKg,b.waterKg+b.biomassKg));
    assert(p.deadLeaves>0 && p.leafArea<before.leafArea && !p.dead);
    assert(p.nodes.size()==before.nodes.size() && p.cells.size()==before.cells.size());
    for(size_t j=0;j<p.nodes.size();++j) assert(p.nodes[j].parent==before.nodes[j].parent);
    assert(near(b.impulse,hit.impulse) && near(b.massKg*vec(b.vel),b.impulse));
    assert(near(b.angularImpulse,rd::cross(hit.point-b.origin,hit.impulse)));
    assert(near(b.inertia*vec(b.angVel),b.angularImpulse));
    double budget=0.5*(rd::dot(b.impulse,vec(b.vel))+rd::dot(b.angularImpulse,vec(b.angVel)))+
                  b.massKg*e.gravity*b.origin.y;
    checkOwnership(f);
    // A moving parent contributes to both momenta at the same instant.
    FoliageSystem moving;
    assert(decodePlants(moving,old));
    auto& base=moving.plants[0].nodes[i->parent];
    base.bendVZ=1.1;
    Vec3 omega=quat(base.worldQuat).rotate({0,0,base.bendVZ});
    assert(hit.hit(moving));
    auto& c=moving.branches[0];
    assert(near(c.impulse,b.impulse+c.massKg*rd::cross(omega,c.origin-vec(base.worldPos))));
    assert(near(c.angularImpulse,b.angularImpulse+c.inertia*omega));

    f.stepDetached(0.5*tick,e);
    checkArchive(f);
    FoliageSystem replay;
    assert(decodePlants(replay,encodePlants(f)));
    bool touched=false;
    double peak=0;
    for(int j=0;j<720;++j){
        for(auto* s:{&f,&replay}){
            s->stepDetached(tick,e);
            s->updateDetachedTransforms();
        }
        if(j%60==0){compare(f,replay);checkOwnership(f);}
        if(f.motion.strongest.energy()>0){
            assert(!f.motion.strongest.water);
            peak=std::max(peak,f.motion.strongest.energy());
            if(!touched){
                touched=true;
                // Resume with a contact already in progress.
                assert(decodePlants(replay,encodePlants(f)));
            }
        }
        for(auto& support:b.supports){
            Vec3 point=vec(b.pos)+quat(b.quat).rotate(support.center);
            assert(point.y>=support.radius-2e-6);
        }
    }
    assert(touched && peak>0.1 && peak<=budget && b.resting && f.motion.sleeping==1);
    assert(decodePlants(replay,encodePlants(f)));
    for(auto* s:{&f,&replay}){
        s->stepDetached(2*tick,e);
        assert(s->motion.sleeping==1);
        s->updateDetachedTransforms();
    }
    compare(f,replay);
    auto savedY=b.pos[1];
    e.groundAt=[](void*,double,double){ return -2.; };
    f.stepDetached(4*tick,e);
    assert(!b.resting && f.motion.sleeping==0 && b.pos[1]<savedY);
    return peak;
}

void splitStem(){
    auto e=still();
    FoliageSystem f;
    f.initialize({{Species::CoconutPalm,1,0,-1,0,1337}},e);
    auto& p=f.plants[0];
    double initial=p.biomassKg+p.waterKg;
    assert(f.harvestNearest(p.x,p.z,0,0)>=0 && f.detached.size()==1);
    const auto fruit=f.detached.front();
    auto tip=std::find_if(p.nodes.rbegin(),p.nodes.rend(),[](auto& n){return n.kind==NodeKind::Stem;});
    assert(tip!=p.nodes.rend());
    Blow hit(p,uint32_t(tip.base()-p.nodes.begin()-1));
    assert(hit.hit(f) && f.branches.size()==1);
    auto& b=f.branches[0];
    int stump=p.nodes[b.root].parent;
    assert(stump>=0 && p.nodes[stump].kind==NodeKind::Stem && !p.nodes[stump].separated());
    assert(near(initial,p.biomassKg+p.waterKg+b.massKg+fruit.massKg));
    assert(!p.nodes[fruit.node].separated() && p.dead && f.harvestNearest(p.x,p.z,0,0)<0);
    auto fixed=vec(f.snapshot.nodes[stump].pos);
    auto crown=vec(f.snapshot.nodes[hit.node].pos);
    for(int j=0;j<24;++j) f.step(tick,e,0);
    assert(near(fixed,vec(f.snapshot.nodes[stump].pos)));
    assert(rd::length(crown-vec(f.snapshot.nodes[hit.node].pos))>0.05);
    checkOwnership(f);
    FoliageSystem replay;
    auto bytes=encodePlants(f);
    assert(decodePlants(replay,bytes) && bindPlantActors(replay,{},f.detached));
    compare(f,replay);
}

void extendedContacts(){
    auto e=still();
    SceneMotion island;
    RoundBody rod;
    rod.pos[1]=rod.radius=0.05;
    rod.massKg=1;
    rod.resting=true;
    rod.stillTime=1;
    RoundBody* objects[]={&rod};
    SupportSphere ends[]={{{-1,0,0},0.05},{{1,0,0},0.05}};
    auto inertia=rd::Mat3::diagonal({1./800,1./3,1./3});
    BodyGeometry geometry[]={{ends,&inertia}};
    island.advance(tick,objects,e,{},geometry);
    assert(island.sleeping==1);
    // Erode the bed under only the right-hand support. The left end is
    // still touching the bed but cannot balance the gravitational torque.
    e.groundAt=[](void*,double x,double){ return x>0.5 ? -1. : 0.; };
    island.advance(3*tick,objects,e,{},geometry);
    assert(!rod.resting && !island.sleeping && rod.angVel[2]<0 && rod.pos[1]<0.05);

    island={};
    e=still();
    e.overlap=[](void*,Vec3 center,double radius,Obstacle& o){
        double depth=center.x+radius-1.05;
        if(depth<=0) return false;
        o={{-1,0,0},depth,rd::RIGID_GRANITE};
        return true;
    };
    rod={};
    rod.massKg=1;
    rod.vel[0]=2;
    rod.pos[1]=1;
    ends[0].center.y=-0.4;
    ends[1].center.y=0.4;
    // Only the tip reaches the vertical rock face. A single COM sphere
    // would have missed this collision and generated no angular impulse.
    island.advance(3*tick,objects,e,{},geometry);
    assert(island.strongest.material==rd::RIGID_GRANITE && !island.strongest.water);
    assert(island.strongest.energy()>0 && island.strongest.energy()<=2.01);
    assert(rod.angVel[2]>0 && rod.vel[0]<2 && rod.pos[0]<0.05);
}

size_t storm(){
    auto e=still();
    FoliageSystem f;
    f.initialize({{Species::CoastalPine,0,0,0,0,99}},e);
    auto& p=f.plants.front();
    for(int j=0;j<80;++j){
        e.time+=0.05;
        e.windSpeed=j<40 ? 0 : 6;
        f.stepPlants(0.05,e,0,nullptr);
    }
    assert(f.branches.empty());
    FoliageSystem replay;
    assert(decodePlants(replay,encodePlants(f)));
    e.windSpeed=44;
    for(int j=0;j<40;++j){
        e.time+=0.05;
        double water=p.waterKg,c=carbon(p);
        for(auto* s:{&f,&replay}) s->stepPlants(0.05,e,0,nullptr);
        auto x=p.exchange;
        assert(near(water+x.uptakeKg,p.waterKg+x.transpiredKg+x.shedWaterKg));
        assert(near(c+x.fixedCarbonKg,carbon(p)+x.respiredCarbonKg+x.shedCarbonKg));
    }
    f.updateSnapshot(); replay.updateSnapshot();
    assert(f.branches.size()>1 && f.branches.size()==replay.branches.size());
    checkOwnership(f);
    compare(f,replay);
    return f.branches.size();
}
} // namespace

int main(){
    double impact=impactTest();
    splitStem();
    extendedContacts();
    size_t branches=storm();
    std::printf("PASS branch load path, mass, moments, rigid pose, %.3f J peak impact, sleep, FOL1/2 replay and %zu storm releases\n",impact,branches);
}
