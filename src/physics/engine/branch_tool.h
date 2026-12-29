#pragma once
#include "physics/engine/foliage.h"
#include <algorithm>
#include <optional>

namespace tl::phys::fol {

// Sweep the head of the tool along the view ray. The closest visible
// woody segment blocks the strike, including a trunk in front of a branch.
struct BranchHit {
    uint32_t plant=0,node=0;
    double distance=0;
    rd::Vec3 point{},direction{};
    bool trunk=false;
};

inline std::optional<BranchHit> aimBranch(const FoliageSystem& forest,rd::Vec3 eye,
                                        rd::Vec3 aim,double reach){
    if(!(rd::lengthSq(aim)>0 && reach>0)) return {};
    rd::Vec3 dir=rd::normalized(aim);
    std::optional<BranchHit> hit;
    for(uint32_t i=0;i<forest.plants.size();++i){
        const Plant& p=forest.plants[i];
        if(p.animal || p.construction || p.looseOrgan || p.dead || p.fallAngle>0 ||
           p.species==Species::DuneGrass || p.nodes.size()!=p.tissues.size()) continue;
        for(uint32_t k=0;k<p.nodes.size();++k){
            const auto& n=p.nodes[k];
            if(n.separated() || n.kind==NodeKind::Root || n.kind==NodeKind::Leaf ||
               !(p.tissues[k].waterCapKg>0 && n.length>0)) continue;
            rd::Vec3 base{n.worldPos[0],n.worldPos[1],n.worldPos[2]};
            const auto* q=n.worldQuat;
            auto axis=rd::Quat(q[3],q[0],q[1],q[2]).rotate({0,1,0});
            rd::Vec3 diff=base-eye;
            double length=n.length,dotDA=rd::dot(dir,axis);
            double d=rd::dot(diff,dir),a=rd::dot(diff,axis);
            // Closest pair on a segment and a finite ray. If a ray end
            // clips the solution, project that end back onto the segment.
            double t=std::clamp((dotDA*d-a)/std::max(1e-12,1-dotDA*dotDA),0.,length);
            double distance=std::clamp(d+t*dotDA,0.,reach);
            t=std::clamp(dotDA*distance-a,0.,length);
            auto point=base+t*axis;
            double gap2=rd::lengthSq(point-eye-distance*dir);
            double radius=std::lerp(n.radiusBase,n.radiusTip,t/length)+0.036;
            if(gap2>radius*radius || distance<0.02) continue;
            // Narrow branches should win over the large uncertainty
            // envelope only when the tool would actually reach them.
            const double entry=std::max(0.,distance-std::sqrt(radius*radius-gap2));
            if(hit && hit->distance<=entry) continue;
            hit=BranchHit{i,k,entry,point,dir,n.kind==NodeKind::Stem};
        }
    }
    return hit;
}

struct BranchBlow {
    double impulseNs=0, durationS=0, workJ=0;
};

// Reduced mass at the contact, including rotation of the supported shoot.
// The blade moves along the aim direction. Only momentum transferred to
// this limb is passed to the fracture model, even for very light twigs.
inline BranchBlow branchBlow(const Plant& p,const BranchHit& hit,double edge){
    if(hit.node>=p.nodes.size() || p.nodes.size()!=p.tissues.size() ||
       p.nodes[hit.node].separated() || !(edge>0)) return {};
    ShedBranch moving;
    moving.root=hit.node;
    std::vector<bool> included(p.nodes.size());
    for(uint32_t k=hit.node;k<p.nodes.size();++k){
        const auto& n=p.nodes[k];
        const auto& t=p.tissues[k];
        if(n.separated() || t.waterCapKg<=0 || n.kind==NodeKind::Root) continue;
        if(k!=hit.node && (n.parent<0 || uint32_t(n.parent)>=k || !included[n.parent])) continue;
        included[k]=true;
        moving.pieces.push_back({k,t.waterKg+t.biomassKg,{},{}});
    }
    if(!moving.rebuildGeometry(p)) return {};
    constexpr double bladeKg=0.9;
    const double speed=10*std::sqrt(std::min(1.,edge));
    auto arm=rd::cross(hit.point-moving.origin,hit.direction);
    double inverse=1/moving.massKg+rd::dot(arm,moving.inertia.inverse()*arm);
    if(!(inverse>0 && std::isfinite(inverse))) return {};
    double impulse=speed/(1/bladeKg+inverse);
    // Model the sharp edge loading over the first few millimetres of cut.
    double duration=std::clamp(0.16*p.nodes[hit.node].radiusBase,0.0015,0.007)/speed;
    return {impulse,duration,0.5*inverse*impulse*impulse};
}

} // namespace tl::phys::fol
