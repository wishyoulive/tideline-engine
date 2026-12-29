#include "physics/engine/branch_tool.h"
#include <cassert>
#include <cstdio>

using namespace tl::phys;
using namespace tl::phys::fol;
int main(){
    FoliageWeather env;
    env.windSpeed=0;
    FoliageSystem f;
    f.initialize({{Species::BeachShrub,0,0,0,0,1337}},env);
    const auto& p=f.plants.front();
    assert(!aimBranch(f,{0,5,0},{0,-1,0},1));
    assert(!aimBranch(f,{0,0,0},{},1));
    unsigned hits=0,detached=0;
    double peak=0;
    for(const auto& n:p.nodes){
        if(n.kind!=NodeKind::Branch) continue;
        const auto* q=n.worldQuat;
        rd::Quat rot(q[3],q[0],q[1],q[2]);
        rd::Vec3 aim=rot.rotate({1,0,0});
        rd::Vec3 target=rd::Vec3(n.worldPos[0],n.worldPos[1],n.worldPos[2])
                        +rot.rotate({0,0.85*n.length,0});
        auto hit=aimBranch(f,target-aim*0.65,aim,1.2);
        assert(hit && hit->distance<=0.7);
        if(hit->trunk) continue;
        ++hits;
        assert(branchBlow(p,*hit,0).impulseNs==0);
        const auto blow=branchBlow(p,*hit,1);
        assert(blow.impulseNs>0 && blow.impulseNs<9 && blow.workJ>0 && blow.workJ<45);
        peak=std::max(peak,blow.workJ);
        FoliageSystem copy=f;
        if(copy.strikeBranch(0,hit->node,hit->point,hit->direction*blow.impulseNs,blow.durationS)){
            ++detached;
            assert(copy.branches.size()==1 && copy.plants[0].nodes[hit->node].separated());
            assert(branchBlow(copy.plants[0],*hit,1).impulseNs==0);
            const auto& body=copy.branches.front();
            double energy=0.5*(rd::dot(body.impulse,body.impulse)/body.massKg+
                          rd::dot(body.angularImpulse,body.inertia.inverse()*body.angularImpulse));
            assert(energy<45 && std::isfinite(energy));
        }
    }
    std::printf("%u aimed contacts, %u broken limbs, maximum delivered energy %.5f J\n",hits,detached,peak);
    fflush(stdout);
    assert(hits>2 && detached>0);
}
