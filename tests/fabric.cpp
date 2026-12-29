#include "physics/engine/fabric.h"
#include "world/rock_mesh.h"
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>

using namespace tl::phys;
using namespace tl::phys::rd;

static void close(double a,double b,double tolerance=1e-9){
    assert(std::isfinite(a) && std::abs(a-b)<tolerance);
}

static void validate(const Fabric& f){
    assert(f.nodes.size()<=f.maxNodes());
    for(const auto& n:f.nodes){
        assert(std::isfinite(length(n.pos)) && std::isfinite(length(n.vel)));
        close(length(n.normal),1);
        assert(n.area>0 && n.water>=0);
        if(n.pinned) assert(lengthSq(n.vel)==0);
    }
    for(auto i:f.indices) assert(i<f.nodes.size());
}

static void elasticity(){
    // Unit square. Isolate the work of each mode with and without its
    // contribution. No time integration is involved in these checks.
    Fabric::Material m;
    auto work=[](Fabric::Material m,double du,double shear,double curve){
        Fabric f(m);
        assert(f.grid({},{1,0,0},{0,0,1},2,2,0));
        for(auto& p:f.nodes){
            p.pos.x+=du*p.u+shear*p.v;
            p.pos.y=curve*p.u*(1-p.u);
        }
        return f.energyJ(0);
    };
    m.shear=0; m.bending=0;
    close(work(m,0.01,0,0),0.5*m.warp*0.01*0.01);
    const double baseline=work(m,0,0.001,0);
    m.shear=630;
    close(work(m,0,0.001,0)-baseline,0.5*m.shear*1e-6);
    const double extension=work(m,0,0,0.1);
    m.bending=0.008;
    close(work(m,0,0,0.1)-extension,m.bending*0.01);
}

static void freeMotion(){
    Fabric::Material m;
    m.normalDrag=m.skinDrag=0;
    Fabric f(m);
    assert(!f.grid({},{1,0,0},{1,0,0},2,2,0));
    assert(!f.grid({},{1,0,0},{0,0,1},0,4,0));
    assert(f.grid({0,2,0},{1,0,0},{0,0,0.5},4,2,0));
    assert(f.nodes.size()==15 && f.indices.size()==48);
    close(f.massKg(),0.5*m.arealMass);
    for(auto& n:f.nodes) n.vel={4,0,1};
    auto start=f.nodes;
    f.advance(0.25,{},{}); // exact 30 physical ticks
    assert(f.ticks==30 && !f.dropped);
    for(size_t i=0;i<f.nodes.size();++i){
        close(f.nodes[i].pos.x-start[i].pos.x,1);
        close(f.nodes[i].pos.y-start[i].pos.y,-0.5*9.81*0.25*0.25,0.0015);
        close(f.nodes[i].pos.z-start[i].pos.z,0.25);
        close(f.nodes[i].vel.y,-9.81*0.25);
    }
    close(f.maxStrain(),0);
    SceneQuery space;
    space.gravity=0;
    for(auto& n:f.nodes) n.vel={};
    f.nodes[7].vel={0,1,0};
    const double energy=f.energyJ(0);
    const double momentum=f.nodes[7].area*m.arealMass;
    f.advance(0.1,space,{});
    Vec3 sum{};
    for(auto& n:f.nodes) sum+=n.vel*(n.area*m.arealMass);
    close(sum.y,momentum);
    close(sum.x,0); close(sum.z,0);
    assert(f.energyJ(0)<energy);
    auto state=f.snapshot();
    f.advance(-1,{},{}); f.advance(NAN,{},{}); f.advance(1,{},{0,INFINITY,0});
    assert(f.snapshot()==state);
    f.advance(1,{},{});
    assert(f.dropped==90);
    validate(f);
}

static double sag(int subdivisions){
    Fabric f;
    assert(f.shelter({}));
    const double energy=f.energyJ(9.81), rest=f.nodes[60].pos.y;
    auto start=f.nodes;
    auto before=std::chrono::steady_clock::now();
    double deflection=0, peak=0;
    for(int tick=0;tick<1200;++tick){
        f.advance(1./120,{}, {},0,subdivisions);
        if(tick>=840) deflection+=(rest-f.nodes[60].pos.y)/360;
        peak=std::max(peak,f.maxStrain());
        assert(f.energyJ(9.81)<=energy+1e-6);
    }
    double us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-before).count()/1200;
    assert(f.energyJ(9.81)<energy-0.2 && deflection>0.04 && deflection<0.09);
    assert(peak<0.02 && !f.ruptures());
    for(size_t i=0;i<start.size();++i)
        if(start[i].pinned) close(length(f.nodes[i].pos-start[i].pos),0);
    std::printf("substeps %d, dry sag %.2f mm, peak strain %.5f, %.1f us/tick incl. audits\n",
                subdivisions,deflection*1000,peak,us);
    return deflection;
}

static void weather(double dry){
    Fabric f;
    assert(f.shelter({}));
    assert(f.covered(0,0,0) && !f.covered(0,3,0) && !f.covered(1.1,0,0));
    const double mass=f.massKg(),rest=f.nodes[60].pos.y;
    f.advance(Fabric::interval,{},{},0.1);
    close(f.massKg()-mass,0.1*2.08*1.84*Fabric::interval);
    double wet=0;
    for(int tick=1;tick<1200;++tick){
        f.advance(Fabric::interval,{},{},0.1);
        if(tick>=840) wet+=(rest-f.nodes[60].pos.y)/360;
    }
    close(f.wetness(),1);
    close(f.massKg()/mass,0.60/0.36);
    assert(wet>dry+0.006);
    for(int i=0;i<4;++i) f.advance(0.25,{},{});
    close(f.wetness(),std::exp(-1./300));
    assert(f.shelter({}));
    for(int i=0;i<8;++i) f.advance(0.25,{},{0,0,15});
    double lift=f.nodes[60].pos.y-rest;
    for(int i=0;i<8;++i) f.advance(0.25,{},{0,0,-15});
    double drop=f.nodes[60].pos.y-rest;
    assert(lift>0.08 && drop<-0.08 && f.maxStrain()<0.04 && f.ruptures()==0);
    f.translate({128,-0.5,-28});
    assert(!f.covered(0,0,0) && f.covered(128,0,-28));
    validate(f);
    Fabric rebased;
    assert(rebased.shelter({128,-0.5,-28}) && rebased.restore(f.snapshot()));
    assert(rebased.snapshot()==f.snapshot());
    auto invalid=f.snapshot();
    invalid[invalid.size()-7*(121-60)]+=1000;
    assert(!rebased.restore(invalid));
    std::printf("wet sag %.2f mm, 15 m/s wind reversal %+.1f to %+.1f mm\n",1000*wet,1000*lift,1000*drop);
}

static void contacts(){
    // An open triangle patch from the same BVH used by the game. Even a
    // 10 m/s descending sheet crosses many contact radii per physical tick.
    tl::RockMesh mesh;
    std::vector<float> verts(4*12);
    for(int i=0;i<4;++i) {
        verts[i*12]=(i&1)?2.f:-2.f; verts[i*12+1]=0.75f;
        verts[i*12+2]=(i&2)?2.f:-2.f; verts[i*12+11]=-1;
    }
    mesh.build(verts,{0,2,1,1,2,3},{tl::RockRec{}},{tl::MaterialRec{}});
    SceneQuery scene;
    scene.user=&mesh;
    scene.overlap=[](void* m,Vec3 p,double r,Obstacle& o){
        tl::RockMesh::Hit hit;
        if(!static_cast<tl::RockMesh*>(m)->overlap({float(p.x),float(p.y),float(p.z)},float(r),hit))
            return false;
        o={{hit.normal.x,hit.normal.y,hit.normal.z}, hit.t, hit.material};
        return true;
    };
    Fabric f;
    assert(f.grid({0,0.8,0},{1,0,0},{0,0,1},4,4,0));
    for(auto& n:f.nodes) n.vel.y=-10;
    f.advance(0.2,scene,{});
    for(auto& n:f.nodes) close(n.pos.y,0.758,1e-6);
    scene.overlap=nullptr;
    scene.groundAt=[](void*,double x,double){return 0.1+0.1*x;};
    for(int i=0;i<5;++i) f.advance(0.2,scene,{});
    for(auto& n:f.nodes) assert(n.pos.y-0.1-0.1*n.pos.x>=0.00799);
    scene.groundAt=nullptr;
    scene.surface=[](void*,double,double){
        Surface s; s.depth=1; s.current={2,0,0}; return s;
    };
    f.advance(0.1,scene,{});
    assert(f.wetness()>0.99 && f.nodes[12].vel.x>1.0);
    assert(f.shelter({}));
    scene={}; scene.walkerHeight=1.9;
    f.advance(0.1,scene,{});
    for(auto& n:f.nodes){
        Vec3 c=scene.walkerFeet;
        c.y=std::clamp(n.pos.y,0.28,1.62);
        assert(length(n.pos-c)>=0.28799);
    }
    validate(f);
}

static void replay(){
    Fabric a,b;
    assert(a.shelter({}) && b.shelter({}));
    for(int i=0;i<30;++i){
        a.advance(1./30,{},{0,0,7},0.003);
        for(int k=0;k<4;++k) b.advance(1./120,{},{0,0,7},0.003);
    }
    assert(a.snapshot()==b.snapshot());
    assert(a.shelter({}));
    const double mass=a.massKg();
    for(int i=0;i<8;++i) a.advance(0.25,{},{0,0,80});
    assert(a.ruptures()>0 && a.nodes.size()>121 && a.indices.size()==600);
    close(a.massKg(),mass);
    bool gap=false;
    for(int i=0;i<10;++i) for(int j=0;j<10;++j)
        gap|=!a.covered(i*0.2-0.9,0,j*0.18-0.81);
    assert(gap);
    a.advance(0.002,{},{}); // fractional tick is part of the save
    auto state=a.snapshot();
    assert(state.size()<=3072 && b.restore(state));
    assert(b.snapshot()==state && a.indices==b.indices);
    std::printf("storm ruptures %zu, vertices %zu, mass error %.3g kg\n",
                a.ruptures(),a.nodes.size(),a.massKg()-mass);
    for(int i=0;i<60;++i){
        a.advance(1./60,{},{1,0,-12},0.003);
        b.advance(1./60,{},{1,0,-12},0.003);
    }
    assert(a.snapshot()==b.snapshot());
    assert(a.indices==b.indices);
    validate(b);
    auto good=b.snapshot();
    for(size_t i:{size_t(0),state.size()/2,state.size()-1}){
        auto bad=state; bad[i]=std::numeric_limits<double>::quiet_NaN();
        assert(!b.restore(bad));
    }
    auto bad=state;
    bad.back()=-1;
    assert(!b.restore(bad));
    bad=state; bad.pop_back();
    assert(!b.restore(bad) && b.snapshot()==good);
    b.translate({10,0,0});
    assert(!b.restore(good));
    for(int i=0;i<8;++i) b.advance(0.25,{},{0,0,1000});
    validate(b);
}

static void movingRim(){
    Fabric::Material weak;
    weak.tearStrain=1e-6;
    weak.tearTime=0.001;
    Fabric cloth(weak);
    Fabric::Mount rest{{0,3,0},{1,0,0},{0,0,1}}, raised{{0,4,1},{1,0,0},{0,0.6,0.8}};
    assert(cloth.grid(rest.corner,rest.u,rest.v,5,5,Fabric::U0));
    close(cloth.supported().fraction,1);
    for(int k=0;k<30;++k) cloth.advance(Fabric::interval,{}, {0,40,0});
    const auto carried=cloth.supported();
    assert(carried.fraction>0 && carried.fraction<1);
    close(carried.massKg,carried.fraction*cloth.massKg());
    const auto original=cloth;
    cloth.follow(rest,raised);
    close(original.maxStrain(),cloth.maxStrain());
    for(size_t i=0;i<cloth.nodes.size();++i){
        auto& n=cloth.nodes[i];
        if(n.pinned) close(length(n.pos-raised.point(n.u,n.v)),0);
        if(!n.attached) close(length(n.pos-original.nodes[i].pos),0);
    }
    auto check=original;
    assert(!check.restore(cloth.snapshot()));
    assert(check.restore(cloth.snapshot(),&raised));
    close(check.supported().fraction,carried.fraction);
    close(check.supported().massKg,carried.massKg);
    check.follow(raised,rest);
    for(size_t i=0;i<check.nodes.size();++i){
        close(length(check.nodes[i].pos-original.nodes[i].pos),0);
        close(length(check.nodes[i].vel-original.nodes[i].vel),0);
    }
}

int main(){
    elasticity();
    movingRim();
    freeMotion();
    const double dry=sag(8),medium=sag(16),fine=sag(32);
    assert(std::abs(dry-fine)<0.006 && std::abs(medium-fine)<0.002);
    assert(std::abs(medium-fine)<std::abs(dry-fine));
    weather(dry);
    contacts();
    replay();
    std::puts("Deformable fabric tests passed");
}
