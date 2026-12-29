#include "physics/engine/scene_motion.h"
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>

using namespace tl::phys;
using rd::Vec3;

struct Shore {
    int samples=0, overlaps=0;
    double bed=0, water=0;
    Vec3 current{};
    bool rock=false;
    SceneQuery scene;
    Shore() {
        scene.user=this;
        scene.surface=[](void* self,double,double){
            auto& q=*static_cast<Shore*>(self);
            Surface s;
            ++q.samples;
            s.bed=q.bed; s.depth=q.water; s.current=q.current;
            return s;
        };
        scene.overlap=[](void* self,Vec3 p,double r,Obstacle& o){
            auto& q=*static_cast<Shore*>(self);
            ++q.overlaps;
            o.normal={1,0,0};
            o.penetration=r-p.x;
            return q.rock && o.penetration>0;
        };
    }
};

static RoundBody piece(double x=0, double z=0){
    RoundBody p;
    p.radius=0.1;
    p.massKg=2;
    p.pos[0]=x;
    p.pos[1]=0.099999;
    p.pos[2]=z;
    p.dragArea=0.02;
    return p;
}
static void wake(int trigger){
    RoundBody p=piece();
    RoundBody* ptrs[]={&p};
    Shore shore;
    SceneMotion m;
    auto& query=shore.scene;
    for(int i=0;i<32;i++) m.advance(1./60,ptrs,query,{});
    assert(p.resting && m.sleeping==1 && m.ticks==64);
    Vec3 wind{};
    switch(trigger){
    case 0: shore.water=0.45; break;
    case 1: shore.bed=-0.3; break;
    case 2: shore.rock=true; break;
    case 3: wind={22,0,0}; break;
    case 4: p.vel[0]=3; break;
    case 5: query.walkerFeet={-0.26,0,0}; query.walkerHeight=1.7;
            query.walkerVelocity={3,0,0}; break;
    case 6: p.held=true; break;
    case 7: p.stowed=true; break;
    case 8: shore.water=0.05; shore.current={4,0,0}; break;
    case 9: p.pos[1]=0.5; break;
    }
    m.advance(1./30,ptrs,query,wind);
    assert(!m.sleeping);
    if(trigger==0) assert(p.inWater && p.vel[1]>0);
    if(trigger==1 || trigger==9) assert(p.vel[1]<0);
    if(trigger==2) assert(p.pos[0]>0.095);
    if(trigger==3 || trigger==4 || trigger==5 || trigger==8) assert(p.vel[0]>0.01);
    if(trigger==6 || trigger==7) assert(!p.resting && p.stillTime==0);
}

static void chain(){
    SceneMotion m;
    Shore shore;
    std::vector<RoundBody> items;
    for(int i=0;i<8;i++) items.push_back(piece(i*0.2));
    items.push_back(piece(4,1));
    // Spare initially stowed collider. A new launch enters the sleeping row.
    items.push_back(piece(-0.32));
    items.back().stowed=true;
    std::vector<RoundBody*> ptrs;
    for(auto& p:items) ptrs.push_back(&p);
    for(int i=0;i<40;i++) m.advance(1./60,ptrs,shore.scene,{});
    assert(m.sleeping==9);
    items.back().stowed=false;
    items.back().vel[0]=4;
    m.advance(1./24,ptrs,shore.scene,{});
    std::printf("asleep=%zu v0=%g v7=%g v9=%g\n",m.sleeping,items[0].vel[0],items[7].vel[0],items[9].vel[0]);
    assert(m.sleeping==1 && items[0].vel[0]>0.01 && items[7].vel[0]>0);
}
static void bench(){
    constexpr int n=512;
    Shore shore;
    SceneMotion m;
    std::vector<RoundBody> items;
    for(int i=0;i<n;++i) items.push_back(piece((i%32)*0.45,(i/32)*0.45));
    std::vector<RoundBody*> ptrs;
    for(auto& p:items) ptrs.push_back(&p);
    for(int i=0;i<20;i++) m.advance(1./60,ptrs,shore.scene,{});
    auto run=[&](bool sleep){
        m.allowSleep=sleep;
        shore.samples=shore.overlaps=0;
        const auto begin=std::chrono::steady_clock::now();
        for(int i=0;i<30;++i) m.advance(1./30,ptrs,shore.scene,{});
        const double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
        std::printf("%s %.3f ms, %d surface, %d overlaps, %zu asleep\n",
                    sleep?"rest":"full",ms,shore.samples,shore.overlaps,m.sleeping);
        for(auto& p:items) assert(p.resting && p.vel[1]==0 && std::abs(p.pos[1]-p.radius)<0.0001);
        return shore.samples;
    };
    const auto before=run(false);
    const auto after=run(true);
    assert(after==30*n && after*4<=before);
    assert(m.sleeping==n && m.ticks==280);
    // With one more body in motion the remote field must keep sleeping.
    items[0].vel[1]=2.2;
    m.advance(1./60,ptrs,shore.scene,{});
    assert(m.sleeping==n-1);
}

int main(){
    for(int i=0;i<10;i++) wake(i);
    chain();
    bench();
    std::puts("PASS dry contact sleep, wake sources, chains and mixed islands");
}
