#include "world/rock_dynamics.h"
#include "world/world.h"
#include <algorithm>
#include <bit>

namespace tl {

void RockDynamics::reset(const World& w) {
    reference=w.rocks;
    current={};
    solver.clear();
}

void RockDynamics::rewind(World& w) {
    w.rocks=reference;
    w.clasts.clear();
    current={};
    solver.clear();
}

void RockDynamics::apply(World& w,uint32_t id,double depth) const {
    const RockRec& base=reference[id];
    auto& r=w.rocks[id];
    r.centerRad.y=float(base.centerRad.y-depth);
    r.pad[0].x=float(base.pad[0].x-depth);
    r.pad[0].y=float(base.pad[0].y-depth);
}

bool RockDynamics::poseAtStrike(World& w,uint32_t id,double depth) const {
    if(id>=reference.size() || id>=w.rocks.size() || !(depth>=0 && depth<=4100)) return false;
    apply(w,id,depth);
    return true;
}

bool RockDynamics::restore(World& w,const RockMotionState& state) {
    if(w.rocks.size()!=reference.size() || !state.valid(reference.size())) return false;
    current=state;
    for(uint32_t i=0;i<reference.size();++i) apply(w,i,state.depth(i));
    return true;
}

uint64_t RockDynamics::nearby(const World& w,double x,double z,double radius) const {
    uint64_t mask=0;
    for(uint32_t id=0;id<w.rocks.size() && id<64;++id) {
        const auto& r=w.rocks[id];
        const double reach=radius+1.6*std::max(r.radiiRot.x,r.radiiRot.z);
        if(std::abs(x-r.centerRad.x)<=reach && std::abs(z-r.centerRad.z)<=reach)
            mask|=uint64_t(1)<<id;
    }
    return mask;
}

void RockDynamics::wake(const World& w,double x,double z,double radius) {
    if(reference.size()!=w.rocks.size() || radius<0 || !std::isfinite(x+z+radius)) return;
    current.awake|=nearby(w,x,z,radius);
}

RockMotionResult RockDynamics::advance(World& w,double dt,double gravity,const std::array<FallWater,64>& water) {
    RockMotionResult result;
    if(!current.awake || w.rocks.size()!=reference.size() ||
       !(dt>0 && gravity>=0 && gravity<=1e6 && std::isfinite(dt))) return result;
    // The active coast runs in real time. Bound work even if the caller
    // sends a geological time jump to this local contact step.
    constexpr double h=RockMotionState::interval;
    current.elapsed+=std::min(dt,4096*h);
    while(current.awake && current.elapsed+1e-12>=h) {
        current.elapsed=std::max(0.,current.elapsed-h);
        tick(w,gravity,water,result);
    }
    if(!current.awake) current.elapsed=0;
    return result;
}

void RockDynamics::tick(World& w,double g,const std::array<FallWater,64>& water,RockMotionResult& result) {
    constexpr double h=RockMotionState::interval;
    // Lower supports move first. Ties retain index order across replays.
    std::array<uint32_t,64> order{};
    size_t n=0;
    for(uint64_t bits=current.awake;bits;bits&=bits-1) order[n++]=std::countr_zero(bits);
    std::sort(order.begin(),order.begin()+n,[&](uint32_t a,uint32_t b) {
        auto ya=w.rocks[a].centerRad.y,yb=w.rocks[b].centerRad.y;
        return ya==yb?a<b:ya<yb;
    });
    current.awake=0;
    for(size_t k=0;k<n;++k) {
        uint32_t id=order[k];
        auto& r=w.rocks[id];
        auto& base=reference[id];
        uint64_t bit=uint64_t(1)<<id;
        const double mass=r.mass.y;
        const auto s=solver.evaluate(w,id);
        auto it=current.rocks.find(id);
        const double v=it==current.rocks.end()?0.:it->second.speed;
        if(!s.valid || !(mass>0)) {
            if(v>0) current.awake|=bit;
            continue;
        }
        if(!(s.dropM>0 || v>0)) continue;
        if(g==0 && v==0) {
            current.awake|=bit;
            continue;
        }
        RockFall& motion=current.rocks[id];
        const double y=double(base.centerRad.y)-motion.depth;
        const double gap=s.dropM>0 ? std::max(0.,s.dropM+y-r.centerRad.y) : 0.;

        // Submerged volume of an ellipsoidal cap. Use the remaining
        // measured volume and mass after fracture, not the bounding box.
        FallWater sea=water[id];
        if(!std::isfinite(sea.level+sea.density)) sea={};
        const double ry=std::max(1e-6,double(r.radiiRot.y));
        const double wet=std::clamp((sea.level-y+ry)/(2*ry),0.,1.);
        const double frac=wet*wet*(3-2*wet);
        const double density=std::clamp(sea.density,0.,1600.);
        const double buoyancy=g*std::min(1.,density*r.mass.x*frac/mass);
        const double area=0.75*r.mass.x/ry*(wet<0.5?4*wet*(1-wet):1.);
        const double drag=0.5*density*area*0.95/mass;
        // Implicit midpoint with quadratic drag. The positive root is
        // written without subtracting nearly equal floating-point values.
        const double a=g-buoyancy;
        const double rhs=2*v+h*a;
        double mid=rhs/(1+std::sqrt(1+h*drag*rhs));
        double resistance=std::min(drag*mid*mid,a+v/h);
        double acceleration=a-resistance;
        double freeStep=std::max(0.,h*(v+0.5*h*acceleration));
        double travel=std::min(gap,freeStep);
        double end=std::sqrt(std::max(0.,v*v+2*acceleration*travel));
        double duration=v+end>0 ? 2*travel/(v+end):0;
        result.workJ+=mass*g*travel;
        result.buoyancyJ+=mass*buoyancy*travel;
        result.dragJ+=mass*resistance*travel;
        result.dragNs[id]+=mass*resistance*duration;
        motion.depth+=travel;
        motion.speed=end;
        if(travel>0) {
            apply(w,id,motion.depth);
            result.moved|=bit;
        }
        if(gap>freeStep) {
            // Re-evaluate previously supported neighbours. A lower stone
            // can open clearance for a previously immobile one above it.
            wake(w,r.centerRad.x,r.centerRad.z,1.6*std::max(r.radiiRot.x,r.radiiRot.z));
            continue;
        }
        // At impact, keep common downward momentum if the lower support
        // is moving. A grounded support passes the impulse into the bed.
        auto lower=current.rocks.find(uint32_t(s.onRock));
        const bool falling=s.onRock>=0 && lower!=current.rocks.end() && lower->second.speed>0;
        const double relative=falling ? std::max(0.,end-lower->second.speed) : end;
        const double reduced=falling ? mass/(1+mass/w.rocks[s.onRock].mass.y) : mass;
        if(falling) {
            lower->second.speed+=reduced*relative/w.rocks[s.onRock].mass.y;
            motion.speed=end-reduced*relative/mass;
            current.awake|=bit|(uint64_t(1)<<s.onRock);
        } else motion.speed=0;
        double loss=0.5*reduced*relative*relative;
        result.impactJ+=loss;
        if(loss>result.impacts[id].heatJ) result.impacts[id]={s.contact,s.onRock,relative,loss};
        if(travel>0) current.awake|=nearby(w,r.centerRad.x,r.centerRad.z,
                                        1.6*std::max(r.radiiRot.x,r.radiiRot.z))&~bit;
    }
}

} // namespace tl
