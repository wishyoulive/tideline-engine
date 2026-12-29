#include "physics/engine/fragments.h"
#include <array>
#include <cassert>
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static auto launch(double work,rd::Vec3 n) {
    std::array<RoundBody,5> chips;
    for(int i=0;i<5;++i){
        auto& c=chips[i];
        c.massKg=0.15*(5-i);
        c.radius=std::cbrt(0.75*c.massKg/(rd::kPi*2600));
        c.dragArea=rd::kPi*c.radius*c.radius;
        c.contactMaterial=rd::RIGID_BASALT;
    }
    ejectFragments(chips,{0,2,0},n,work,71);
    return chips;
}
static double energy(const RoundBody& c) {
    double sum=0;
    for(int i=0;i<3;++i) sum+=c.massKg*(0.5*c.vel[i]*c.vel[i]+0.20*c.radius*c.radius*c.angVel[i]*c.angVel[i]);
    return sum;
}
int main(){
    for(int j=0;j<=360;j+=3) for(double e:{0.0001,10.,30.,62.,200.,1300.}) {
        rd::Vec3 normal=rd::normalized({std::cos(j*0.01),std::sin(j*0.01),std::cos(j*0.08)});
        auto bodies=launch(e,normal);
        double total=0;
        for(auto& p:bodies){
            total+=energy(p);
            assert(rd::dot(normal,{p.vel[0],p.vel[1],p.vel[2]})>0);
            for(auto& q:bodies) if(&p!=&q){
                rd::Vec3 d{p.pos[0]-q.pos[0],p.pos[1]-q.pos[1],p.pos[2]-q.pos[2]};
                assert(rd::length(d)>p.radius+q.radius);
            }
        }
        assert(total>0 && total<=e*0.0600001);
        if(e<500) assert(std::abs(total/e-0.06)<1e-10);
    }
    auto run=[](int hz){
        auto bodies=launch(150,{0,1,0});
        SceneMotion motion;
        SceneQuery scene;
        scene.seaLevel=0.45;
        std::vector<RoundBody*> parts;
        for(auto& c:bodies) parts.push_back(&c);
        double impulse=0;
        for(int i=0;i<4*hz;++i){
            motion.advance(1.0/hz,parts,scene,{0,0,0});
            for(auto& b:bodies){
                impulse+=b.entryImpulse;
                assert(b.pos[1]>=b.radius-0.001 && std::isfinite(energy(b)));
            }
        }
        assert(impulse>0);
        for(auto& b:bodies){
            assert(b.inWater && b.pos[1]<0.08 && energy(b)<0.003);
        }
        return bodies;
    };
    auto a=run(30), b=run(144);
    for(int i=0;i<5;i++) for(int k=0;k<3;k++) assert(std::abs(a[i].pos[k]-b[i].pos[k])<1e-6);
    std::puts("Fracture energy, launch separation, water entry, settling and render-rate independence passed");
}
