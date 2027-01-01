#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::fol {
namespace {
using rd::Vec3;
using rd::Quat;
using Bird=Shorebird;
constexpr double turn=2*rd::kPi, efficiency=.76;
double sq(double x) { return x*x; }
double unit(uint32_t x) {
    x^=x>>16; x*=0x7feb352du; x^=x>>15; x*=0x846ca68bu;
    return double(x^(x>>16))/4294967296.;
}
Quat pitch(double a) { return Quat::fromAxisAngle({1,0,0},a); }
Quat yaw(double a) { return Quat::fromAxisAngle({0,1,0},a); }
Quat roll(double a) { return Quat::fromAxisAngle({0,0,1},a); }

// Both rendering and feeding use this kinematic chain. The tip reaches
// the prey only after the legs crouch and the neck and head pitch down.
Vec3 pose(Plant& p,const Bird& b,Vec3 normal) {
    p.dead=!b.alive();
    const double flight=b.spread, fold=1-flight;
    normal=rd::safeNormalized(normal*fold+Vec3{0,flight,0},{0,1,0});
    const Quat basis=Quat{1+normal.y,normal.z,0,-normal.x}.normalized()*yaw(b.yaw);
    const Vec3 root{b.x,p.y,b.z};
    auto set=[&](unsigned i,Vec3 local,Quat joint) {
        auto& node=p.nodes[i];
        const Vec3 at=root+basis.rotate(local);
        auto q=(basis*joint).normalized();
        node.worldPos[0]=at.x; node.worldPos[1]=at.y; node.worldPos[2]=at.z;
        node.worldQuat[0]=q.x; node.worldQuat[1]=q.y; node.worldQuat[2]=q.z; node.worldQuat[3]=q.w;
    };
    const double step=std::min(1.,std::hypot(b.vx,b.vz)*3)*fold;
    const Vec3 body{0,.193+.006*step*std::cos(2*b.stride)-.056*b.probe,0};
    const double lean=.23*b.probe-.09*flight;
    set(Bird::Body,body,pitch(lean));
    set(Bird::Tail,body+Vec3{0,.009,-.078},pitch(-.14*fold+lean+.06*std::sin(b.beat)*flight));
    const Vec3 neck=body+Vec3{0,.025,.066};
    const Quat neckQ=pitch(.42+1.4*b.probe+.92*flight);
    const Vec3 head=neck+neckQ.rotate({0,Bird::throat,0});
    const Quat headQ=yaw(.16*std::sin(b.age*2.3)*(1-b.probe)*fold)*
                     pitch(.55*b.probe+.034*step*std::sin(2*b.stride));
    set(Bird::Neck,neck,neckQ);
    set(Bird::Head,head,headQ);
    for(double sign:{-1.,1.}) {
        // Two fixed links connect hip and foot. The ankle folds backwards.
        // Feet alternate between a planted sweep and lifted recovery.
        const int leg=sign<0?Bird::LeftLeg:Bird::RightLeg;
        const double phase=b.stride+(sign<0?rd::kPi:0.);
        const Vec3 hip=body+Vec3{sign*.024,-.015,-.009};
        const Vec3 foot{hip.x,.005+.037*step*std::max(0.,-std::sin(phase))+.092*flight,
                       .058*step*std::cos(phase)-.157*flight};
        auto offset=foot-hip;
        double d=length(offset);
        double along=(sq(d)+sq(Bird::upper)-sq(Bird::lower))/(2*d);
        Vec3 back=normalized(Vec3{0,-offset.z,offset.y});
        Vec3 ankle=hip+offset*(along/d)+back*std::sqrt(std::max(0.,sq(Bird::upper)-sq(along)));
        auto link=[](Vec3 v){ return pitch(std::atan2(v.z,v.y)); };
        set(leg,hip,link(ankle-hip));
        set(leg+1,ankle,link(foot-ankle));
        set(leg+2,foot,pitch(2.44*flight));

        // Wrist folds forward for walking, the primaries sweep back and
        // lie against the flanks. The wrist lags the shoulder in flight.
        const int wing=sign<0?Bird::LeftWing:Bird::RightWing;
        const Vec3 shoulder=body+Vec3{sign*.051,.041-.012*flight,-.045+.060*flight};
        // The secondaries tuck beneath the primaries when the wrist
        // folds. Their trailing edge turns inwards against the body.
        auto hinge=[&](double sweep,double beat,double twist) {
            return roll(sign*flight*beat)*yaw(sign*sweep)*pitch(-twist*fold);
        };
        auto arm=hinge(-1.44*fold,.23+.77*std::sin(b.beat),2.65);
        auto hand=hinge(1.75*fold+.20*flight,.13+.98*std::sin(b.beat-.52),1.60);
        set(wing,shoulder,arm);
        set(wing+1,shoulder+arm.rotate({sign*Bird::arm,0,0}),hand);
    }
    return root+basis.rotate(head+headQ.rotate(Bird::billTip));
}

bool clearBody(const SceneQuery& scene,double x,double y,double z) {
    Obstacle hit;
    return !scene.overlap || !scene.overlap(scene.user,{x,y+.17,z},.135,hit);
}

// Wet sand or a shallow margin must be near a usable, exposed resting
// site. Low vegetation on dry inland terrain alone is insufficient.
bool shore(const SceneQuery& scene,double x,double z,const Surface& s) {
    if(s.hard || s.normal.y<.91 || s.depth>.045 || s.bed-scene.seaLevel>.48 ||
       !clearBody(scene,x,s.bed,z)) return false;
    if(s.depth>.005 || s.wetness>.32) return true;
    auto down=rd::safeNormalized({s.normal.x,0,s.normal.z},{0,0,-1});
    auto edge=scene.sample(x+5*down.x,z+5*down.z,s.bed);
    return edge.depth>.01 || edge.bed<scene.seaLevel-.01;
}

struct Target {
    Crab* prey=nullptr;
    Vec3 point{};
};

Vec3 position(const SkeletonNode& n) {
    return {n.worldPos[0],n.worldPos[1],n.worldPos[2]};
}

// Crab pose stores the four tapered halves of the carapace first. Test
// the rounded bill end against their actual axes, including gait bounce
// and ground tilt. A bounding sphere alone can count a near miss as food.
bool touchesShell(Vec3 tip,const Plant& crab) {
    constexpr double radius=.0016;
    for(unsigned i=0;i<4;++i) {
        const auto& n=crab.nodes[i];
        const auto& q=n.worldQuat;
        Vec3 axis=Quat{q[3],q[0],q[1],q[2]}.rotate({0,1,0});
        Vec3 delta=tip-position(n);
        double t=dot(delta,axis);
        if(t< -radius || t>n.length+radius) continue;
        t=std::clamp(t,0.,n.length);
        double r=std::lerp(n.radiusBase,n.radiusTip,t/n.length);
        if(lengthSq(delta-axis*t)<=sq(r+radius)) return true;
    }
    return false;
}

Target spot(FoliageSystem& f,const Bird& b,const FoliageWeather& e) {
    const double light=std::clamp(3*std::sin(e.sunElevationRad)*e.sunIntensity,0.,1.);
    if(light<.04 || b.reserveKg>=Bird::feedBelowKg || b.cooldown>0 ||
       b.alert>.10 || b.spread>.1) return {};
    const auto& p=f.plants[b.rig];
    double radius=(1.6+4.6*light)/(1+60*std::max(0.,e.rainRate));
    // Only the three closest eligible targets need expensive visibility rays.
    std::array<Crab*,3> nearest{};
    std::array<double,3> distances{sq(radius),sq(radius),sq(radius)};
    for(auto& c:f.crabs) {
        if(!c.alive || c.rig>=f.plants.size() || !(c.reserveKg>0) ||
           c.reserveKg>Crab::capacityKg || b.reserveKg+c.reserveKg*efficiency>Bird::capacityKg ||
           sq(c.x-p.x)+sq(c.z-p.z)>sq(Bird::range-.3)) continue;
        auto d=sq(c.x-b.x)+sq(c.z-b.z);
        if(d>=distances.back()) continue;
        size_t at=nearest.size()-1;
        while(at && d<distances[at-1]) {
            distances[at]=distances[at-1]; nearest[at]=nearest[at-1]; --at;
        }
        distances[at]=d; nearest[at]=&c;
    }
    for(auto* c:nearest) {
        if(!c) break;
        const auto& rig=f.plants[c->rig];
        if(rig.dead || !rig.animal || rig.nodes.size()!=32) continue;
        auto s=e.sample(c->x,c->z,rig.y);
        if(s.depth>.075 || s.hard) continue;
        Vec3 point=position(rig.nodes.front());
        if(wildlifeRay(e,{b.x,p.y+.27,b.z},point)) return {c,point};
    }
    return {};
}

// Sweep the body in short segments, including in fast low flight. A
// blocked bird can turn around a boulder, but cannot tunnel through it.
Surface move(const FoliageSystem& f,Bird& b,Plant& p,const FoliageWeather& e,
             Surface at,double dt,bool flying) {
    const Vec3 step{b.vx*dt,0,b.vz*dt};
    const int slices=std::max(1,int(std::ceil(length(step)/.09)));
    for(double angle:{0.,.82,-.82,1.54,-1.54}) {
        Vec3 delta=yaw(angle).rotate(step)*(angle==0?1.:.78);
        double x=b.x+delta.x,z=b.z+delta.z;
        if(sq(x-p.x)+sq(z-p.z)>sq(Bird::range)) continue;
        Surface ground=at;
        double y=p.y;
        bool clear=true;
        for(int i=1;i<=slices;++i) {
            double t=double(i)/slices,u=b.x+t*delta.x,v=b.z+t*delta.z;
            auto s=e.sample(u,v,ground.bed);
            if(!flying && (std::abs(s.bed-ground.bed)>.075 || s.normal.y<.82 ||
               s.hard || s.depth>std::max(.11,at.depth))) { clear=false; break; }
            y=flying ? std::max(s.bed,p.y+t*b.vy*dt) : s.bed;
            if((flying && (s.bed>p.y+t*b.vy*dt+.08 || (y-s.bed<.08 && s.hard && !at.hard))) ||
               !clearBody(e,u,y,v)) { clear=false; break; }
            for(const auto& other:f.shorebirds) {
                if(&other==&b || !other.alive() || other.rig>=f.plants.size()) continue;
                double dy=f.plants[other.rig].y;
                double distance=sq(u-other.x)+sq(v-other.z)+sq(y-dy);
                if(distance<sq(.22) && distance<=sq(b.x-other.x)+sq(b.z-other.z)+sq(p.y-dy))
                    clear=false;
            }
            if(!clear) break;
            ground=s;
        }
        if(clear) {
            b.x=x; b.z=z; b.vx=delta.x/dt; b.vz=delta.z/dt;
            p.y=y;
            if(y<=ground.bed && b.vy<0) b.vy=0;
            return ground;
        }
    }
    b.vx=b.vz=b.vy=0;
    return at;
}
} // namespace

void FoliageSystem::seedShorebirds(uint32_t seed,const SceneQuery& scene) {
    if(!shorebirds.empty() || crabs.size()<3) return;
    unsigned live=0;
    for(const auto& c:crabs) live+=c.alive;
    if(live<3) return;
    const auto limit=std::min(Bird::maxCount,1+(live-3)/5);
    for(const auto& c:crabs) {
        if(shorebirds.size()>=limit || crabs.size()+shorebirds.size()>=64) break;
        if(!c.alive || c.rig>=plants.size()) continue;
        const auto key=seed^plants[c.rig].seed^0x69cb546du;
        for(int k=0;k<8;++k) {
            double phase=turn*(unit(key)+k/8.),d=2.5+unit(key+1);
            double x=c.x+d*std::sin(phase),z=c.z+d*std::cos(phase);
            auto s=scene.sample(x,z,plants[c.rig].y);
            if(!shore(scene,x,z,s)) continue;
            bool crowded=false;
            for(const auto& a:shorebirds) if(sq(a.x-x)+sq(a.z-z)<225) crowded=true;
            for(const auto& a:crabs) if(a.alive && sq(a.x-x)+sq(a.z-z)<1) crowded=true;
            if(crowded) continue;
            auto& b=shorebirds.emplace_back();
            b.rig=uint32_t(plants.size());
            b.x=x; b.z=z; b.yaw=std::atan2(c.x-x,c.z-z);
            b.beat=turn*unit(key+2);
            // Stagger the first search so birds on one shore don't all
            // make their final dash on the same tick after a region loads.
            b.cooldown=.5+7*unit(key+3);
            auto& p=plants.emplace_back();
            p.seed=key; p.animal=true;
            p.x=x; p.y=s.bed; p.z=z;
            p.nodes.resize(Bird::joints);
            pose(p,b,s.normal);
            break;
        }
    }
    if(!shorebirds.empty()) { ++structureVersion; updateSnapshot(); }
}

void FoliageSystem::stepShorebirds(double dt,const FoliageWeather& e) {
    if(!(dt>0 && dt<=.050001)) return;
    for(auto& b:shorebirds) {
        if(!b.alive() || b.rig>=plants.size() || !plants[b.rig].isShorebird()) continue;
        auto& p=plants[b.rig];
        const double initialY=p.y;
        auto s=e.sample(b.x,b.z,p.y);
        p.y=std::max(p.y,s.bed);
        b.age+=dt;
        b.cooldown=std::max(0.,b.cooldown-dt);
        b.alert*=std::exp(-1.3*dt);
        Vec3 away{b.x-e.playerX,0,b.z-e.playerZ};
        if(e.playerRadius>0 && lengthSq(away)<sq(6.2)) {
            double approach=std::max(0.,dot(away,e.walkerVelocity)/std::max(.1,length(away)));
            double distance=length(away)-e.playerRadius-std::min(1.5,.42*approach);
            double eye=e.walkerHeight>0?e.walkerFeet.y+.72*e.walkerHeight:p.y+1.1;
            if(distance<4.1 && wildlifeRay(e,{b.x,p.y+.28,b.z},{e.playerX,eye,e.playerZ}))
                b.alert=std::max(b.alert,std::clamp(1.23-.20*distance,0.,1.));
        }
        const bool flooded=s.depth>.11;
        const bool lift=b.alert>.68 || flooded || s.hard || s.normal.y<.82;
        const bool flying=lift || p.y>s.bed+.005 || b.vy>0;
        if(flying) {
            double y=s.bed+(lift?s.depth+.63+.42*b.alert:0);
            double g=std::clamp(e.gravity,.1,25.);
            b.vy+=dt*std::clamp(23*(y-p.y)-7*b.vy,-g,1.65*g);
            b.vy=std::clamp(b.vy,-4.,4.);
        } else b.vy=0;
        const auto target=flying?Target{}:spot(*this,b,e);
        Vec3 forward{std::sin(b.yaw),0,std::cos(b.yaw)};
        Vec3 home{p.x-b.x,0,p.z-b.z};
        Vec3 aim,velocity;
        bool peck=false;
        if(target.prey) {
            const auto& c=*target.prey;
            aim={c.x-b.x,0,c.z-b.z};
            double d=length(aim);
            peck=d<.46 && dot(aim,forward)>.85*d;
            velocity=rd::safeNormalized(aim,forward)*(7*(d-.232))+Vec3{c.vx,0,c.vz};
            // Stalk slowly, sprint only inside the crab's warning range.
            double limit=.57+1.48*std::clamp((1.48-d)*2,0.,1.);
            if(lengthSq(velocity)>sq(limit)) velocity=normalized(velocity)*limit;
        } else {
            if(b.alert>.12) aim=rd::safeNormalized(away,forward);
            else if(flooded) aim=rd::safeNormalized({-s.normal.x,0,-s.normal.z},home);
            else {
                const double phase=.19*b.age+turn*unit(p.seed);
                aim=home+Vec3{3.2*std::cos(phase),0,2.6*std::sin(1.7*phase)};
            }
            if(lengthSq(home)>sq(9)) aim+=normalized(home)*(length(home)-9);
            double speed=flying?5.4:b.alert>.12?1.52:.36;
            velocity=rd::safeNormalized(aim,forward)*speed;
            if(flying) velocity+=Vec3{std::sin(e.windDirRad),0,std::cos(e.windDirRad)}*
                                 std::clamp(.11*e.windSpeed,0.,1.2);
        }
        double response=-std::expm1(-(target.prey?17.:7.)*dt);
        b.vx+=response*(velocity.x-b.vx);
        b.vz+=response*(velocity.z-b.vz);
        auto ground=move(*this,b,p,e,s,dt,flying);
        double speed=std::hypot(b.vx,b.vz);
        if(!target.prey && speed>.02) aim={b.vx,0,b.vz};
        if(lengthSq(aim)>1e-9) {
            double error=std::remainder(std::atan2(aim.x,aim.z)-b.yaw,turn);
            b.yaw=std::remainder(b.yaw+std::clamp(error,-8*dt,8*dt),turn);
        }
        b.probe=std::clamp(b.probe+(peck?6.:-4.)*dt,0.,1.);
        b.spread=std::clamp(b.spread+(flying?7.:-4.)*dt,0.,1.);
        b.stride=std::fmod(b.stride+turn*dt*std::min(4.,speed/.24),turn);
        b.beat=std::fmod(b.beat+turn*dt*(4.5+.6*b.alert)*b.spread,turn);
        auto tip=pose(p,b,ground.normal);
        if(peck && b.probe>.95 && touchesShell(tip,plants[target.prey->rig]) &&
           wildlifeRay(e,tip,target.point)) {
            auto& c=*target.prey;
            b.ingestedKg+=c.reserveKg;
            b.reserveKg+=efficiency*c.reserveKg;
            b.wasteKg+=(1-efficiency)*c.reserveKg;
            c.reserveKg=0;
            c.alive=false;
            plants[c.rig].dead=true;
            ++b.captures;
            b.cooldown=95+65*unit(p.seed+b.captures);
        }
        // Metabolic power plus positive gravitational work at 23%
        // efficiency. Account for every dry-matter equivalent consumed.
        double watts=1.3+.05*std::max(0.,14-e.airTempC)+.48*sq(speed)+12*b.spread;
        double climb=.39*std::max(0.,e.gravity)*std::max(0.,p.y-initialY)/.23;
        double burn=std::min(b.reserveKg,(watts*dt+climb)/Crab::joulesPerKg);
        b.reserveKg-=burn;
        b.wasteKg+=burn;
        p.dead=!b.alive();
    }
}
} // namespace tl::phys::fol
