#include "physics/engine/canopy_exposure.h"
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::fol {
namespace {
using rd::Vec3;
using rd::Quat;
constexpr double pi=rd::kPi;
constexpr double sq(double x){ return x*x; }
double unit(uint32_t x) {
    x ^= x>>16; x*=0x7feb352du;
    x ^= x>>15; x*=0x846ca68bu;
    x ^= x>>16;
    return double(x)/4294967296.0;
}

// Reuse the tapered stem primitive for a segmented shell, stalk eyes, claws and
// eight articulated walking legs. Each segment has constant length and radii.
// The mesh only needs building once, including for dormant offspring slots.
void pose(Plant& p,const Crab& c,Vec3 normal) {
    // Culling cells are baked when the mesh is built. Keep the cell anchor
    // stable across mesh rebuilds while the actual joints follow the animal.
    p.x=c.homeX; p.z=c.homeZ;
    p.dead=!c.alive;
    int next=0;
    normal=rd::safeNormalized(normal,{0,1,0});
    Quat slope=Quat{1+normal.y,normal.z,0,-normal.x}.normalized();
    Quat basis=slope*Quat::fromAxisAngle({0,1,0},c.yaw);
    auto section=[&](Vec3 a,Vec3 b,double r,double end) {
        if(next==int(p.nodes.size())) {
            auto& n=p.nodes.emplace_back();
            n.kind=NodeKind::Stem;
            n.length=length(b-a);
            n.radiusBase=r; n.radiusTip=end;
        }
        auto& node=p.nodes[next++];
        Vec3 dir=normalized(b-a);
        Quat turn=(dir.y < -0.999999 ? Quat{0,1,0,0} : Quat{1+dir.y,dir.z,0,-dir.x}.normalized());
        Quat q=basis*turn;
        Vec3 pos=basis.rotate(a)+Vec3{c.x,p.y,c.z};
        node.worldPos[0]=pos.x; node.worldPos[1]=pos.y; node.worldPos[2]=pos.z;
        node.worldQuat[0]=q.x; node.worldQuat[1]=q.y;
        node.worldQuat[2]=q.z; node.worldQuat[3]=q.w;
    };
    const double bounce=0.002*std::sin(2*c.gait);
    Vec3 body{0,0.044+bounce,0};
    auto local=[&](double x,double y,double z){return body+Vec3{x,y,z};};
    for(double side:{-1.,1.}) {
        section(body,local(0.038*side,0,0),0.033,0.03);
        section(local(0.038*side,0,0),local(0.058*side,0,0),0.03,0.001);
    }
    for(double side:{-1.,1.}) {
        Vec3 eye=local(side*0.028,0.039,0.031);
        section(local(side*0.023,0.01,0.015),eye,0.004,0.0048);
        section(eye,eye+Vec3{0,0.008,0},0.006,0.003);
    }
    for(double side:{-1.,1.}) {
        // Rotate each link about its own joint. Eating alternates pinches
        // while carrying material toward the mouth, preserving bone length.
        const double cycle=side*std::sin(c.age*(2*pi*1.7));
        const double flex=c.feeding*(0.5+0.5*cycle);
        auto bend=[](Vec3 v,double pitch) {
            return Quat::fromAxisAngle({1,0,0},pitch).rotate(v);
        };
        const Vec3 shoulder=local(0.034*side,0,0.012);
        const Vec3 elbow=shoulder+bend({0.034*side,-0.012,0.028},0.30*flex);
        const Vec3 wrist=elbow+bend({-0.014*side,0.014,0.026},0.72*flex);
        section(shoulder,elbow,0.008,0.006);
        section(elbow,wrist,0.006,0.012);
        for(double d:{-1.,1.}) {
            const double angle=0.37*flex+d*(0.58*flex-0.26*c.feeding);
            Vec3 tip=wrist+bend({-0.019*side,0.002+d*0.006,0.015},angle);
            section(wrist,tip,0.008,0.001);
        }
        for(int i=0;i<4;++i) {
            // Opposite legs alternate stance. Solve both lengths to the foot
            // target in the sagittal plane, with a short lifted return stroke.
            double phase=c.gait+pi*(i+(side>0 ? 1 : 0));
            double spread=(i-1.5)*0.017;
            Vec3 hip=local(0.039*side,0,spread);
            Vec3 foot{side*0.095+0.017*std::cos(phase),0.002+0.018*std::max(0.0,-std::sin(phase)),spread*2};
            Vec3 delta=foot-hip;
            double d=length(delta), upper=0.044, lower=0.060;
            double along=(sq(d)+sq(upper)-sq(lower))/(2*d);
            Vec3 up=normalized(cross(delta,Vec3{0,0,-side}));
            Vec3 knee=hip+delta*(along/d)+up*std::sqrt(std::max(0.0,sq(upper)-sq(along)));
            section(hip,knee,0.004,0.005);
            section(knee,foot,0.004,0.0005);
        }
    }
}

bool accessible(const SceneQuery& scene,double x,double z,const Surface& s) {
    if(s.hard || s.normal.y<0.78) return false;
    Obstacle obstacle;
    return !scene.overlap || !scene.overlap(scene.user,{x,s.bed+0.05,z},0.09,obstacle);
}

} // namespace

// Sample along the actual sloping eye ray. A sphere covers the space
// between neighbouring probes against the same rocks that stop locomotion.
// This is also a conservative barrier for the local odour cue. There is no
// detection through terrain or a rock by consulting the target list alone.
bool wildlifeRay(const SceneQuery& env,Vec3 start,Vec3 end) {
    const Vec3 delta=end-start;
    const double d=length(delta);
    if(!(d<=8.0)) return false;
    if(d<0.001 || (!env.surface && !env.groundAt && !env.overlap)) return true;
    const int count=std::max(1,int(std::ceil(d/(env.overlap?0.076:0.12))));
    const double reach=0.5*d/count+0.001;
    for(int i=0;i<count;++i) {
        Vec3 p=start+delta*((i+0.5)/count);
        if((env.surface || env.groundAt) && env.sample(p.x,p.z).bed>=p.y) return false;
        Obstacle obstacle;
        if(env.overlap && env.overlap(env.user,p,reach,obstacle)) return false;
    }
    return true;
}

namespace {
// Sort the strongest cues before querying terrain. Stable ties follow
// material order, so even a storm deposition has bounded ray query cost.
template<class Source>
struct Candidates {
    struct Cue { Source* source=nullptr; double score=0; };
    std::array<Cue,4> best{};
    void add(Source& p,double score) {
        if(score<=best.back().score) return;
        size_t k=best.size()-1;
        while(k && score>best[k-1].score) {best[k]=best[k-1]; --k;}
        best[k]={&p,score};
    }
};

struct Perception {
    Candidates<Plant> graze;
    Candidates<DetachedPart> fruit;
    Vec3 wind;
    double light,advection;
    Perception()=default;
    explicit Perception(const FoliageWeather& e) {
        wind={std::sin(e.windDirRad),0,std::cos(e.windDirRad)};
        light=std::clamp(std::sin(e.sunElevationRad)*3,0.,1.)*
              std::clamp(e.sunIntensity,0.,1.)*(1-0.78*std::clamp(e.cloudCover,0.,1.));
        advection=std::clamp(e.windSpeed/5,0.,1.)/(1+80*std::max(0.,e.rainRate));
    }
};

// The scene generates at most 18 territories and admits 64 in an archive.
// Skip exposure entirely on quiet ticks. When there are cues, sweep crowns
// once over a sorted set of observers, preserving plant order per eye.
struct Observers {
    static constexpr size_t capacity=64;
    Perception open;
    std::array<Perception,capacity> local;
    Observers(FoliageSystem& colony,const FoliageWeather& e):open(e) {
        local.fill(open);
        const bool loose=std::any_of(colony.detached.begin(),colony.detached.end(),[](const auto& p){
            return !p.held && !p.stowed && p.dryFoodKg>0 && p.spoilage<1;
        });
        struct Eye {
            double x,y,z;
            size_t index;
            CanopyExposure exposure;
        };
        std::array<Eye,capacity> observers;
        size_t n=0;
        double low=1e9;
        for(size_t i=0;i<std::min(capacity,colony.crabs.size());++i) {
            const auto& c=colony.crabs[i];
            if(!c.alive || c.rig>=colony.plants.size()) continue;
            if(!loose && c.reserveKg>=0.0006 && (e.playerRadius<=0 ||
               sq(c.x-e.playerX)+sq(c.z-e.playerZ)>sq(e.playerRadius+3.2))) continue;
            const double eye=colony.plants[c.rig].y+0.083;
            low=std::min(low,eye);
            observers[n++]={c.x,eye,c.z,i,{}};
        }
        if(!n) return;
        auto first=observers.begin(),last=first+n;
        std::sort(first,last,[](const Eye& a,const Eye& b){return a.x<b.x;});
        auto nearby=[&](double x,double reach,auto visit) {
            if(first->x>x+reach || (last-1)->x<x-reach) return;
            auto eye=std::lower_bound(first,last,x-reach,[](const Eye& a,double left){return a.x<left;});
            for(;eye<last && eye->x<=x+reach;++eye) visit(*eye);
        };
        const CanopyForcing forcing(e);
        // Direct shadow displacement and the six-height wind wake widened
        // by 0.16 m per metre. Include the full Gaussian cutoff in both.
        const double slope=std::max(std::abs(forcing.sx),6*(std::abs(forcing.wx)+0.16*std::sqrt(8.0)));
        for(auto& p:colony.plants) {
            if(p.animal || p.dead || p.construction || p.looseOrgan) continue;
            const double height=CanopyExposure::crownHeight(p)-low;
            const double radius2=CanopyExposure::crownRadius2(p);
            const double shadow=height>0 && p.leafArea>0 ? std::sqrt(8*radius2)+height*slope : 0.;
            const double range=p.sugarKg>1e-9 ? 2.30 : 0.;
            if(shadow<=0 && range<=0) continue;
            nearby(p.x,std::max(range,shadow),[&](Eye& eye) {
                const double dx=eye.x-p.x,dz=eye.z-p.z,d2=dx*dx+dz*dz;
                eye.exposure.add(forcing,p,dx,dz,d2,radius2,eye.y);
                if(d2<sq(range) && colony.crabs[eye.index].reserveKg<0.0006)
                    local[eye.index].graze.add(p,1/(0.01+d2));
            });
        }
        for(auto it=first;it!=last;++it) {
            auto& s=local[it->index];
            s.light*=it->exposure.transmission(forcing);
            s.advection*=1-it->exposure.shelter();
        }
        if(!loose) return;
        for(auto& part:colony.detached) {
            if(part.held || part.stowed || !(part.dryFoodKg>0) || part.spoilage>=1 ||
               !(part.massKg>part.servingKg() && part.massKg>1e-6) || !(part.radius>0.001)) continue;
            // A tumbling or falling object cannot be held by the claws.
            const double speed2=sq(part.vel[0])+sq(part.vel[1])+sq(part.vel[2]);
            const double spin2=sq(part.angVel[0])+sq(part.angVel[1])+sq(part.angVel[2]);
            if(speed2+sq(part.radius)*spin2>sq(0.35)) continue;
            const double reach=4.5+part.radius;
            nearby(part.pos[0],reach,[&](const Eye& eye) {
                Vec3 delta{eye.x-part.pos[0],0,eye.z-part.pos[2]};
                const double d2=lengthSq(delta);
                if(d2>sq(reach)) return;
                auto& senses=local[eye.index];
                const double d=std::sqrt(d2);
                const double distance=std::max(0.,d-part.radius);
                const double freshness=1-part.spoilage;
                const double amount=std::clamp(part.dryFoodKg/0.0002,0.,1.);
                const double downwind=std::max(0.,dot(senses.wind,delta)/std::max(0.001,d));
                const double scent=0.46+3.9*senses.advection*sq(downwind)*amount*freshness;
                const double vision=0.48+3.38*senses.light;
                if(distance>std::max(vision,scent)) return;
                senses.fruit.add(part,(0.23+0.77*amount)*(0.34+0.66*freshness)/(0.14+distance));
            });
        }
    }
    const Perception& operator[](size_t index) const {
        return index<capacity ? local[index] : open;
    }
};

// Estimate a near encounter before the player actually reaches the animal.
// A passing or departing walker has less influence at the same range.
void senseWalker(Crab& c,const FoliageWeather& env,Vec3 eye,double light,double dt) {
    c.alert*=std::exp(-2.8*dt);
    if(c.alert<1e-5) c.alert=c.retreatX=c.retreatZ=0;
    if(!(env.playerRadius>0)) return;
    const Vec3 away{c.x-env.playerX,0,c.z-env.playerZ};
    const Vec3 velocity{env.walkerVelocity.x,0,env.walkerVelocity.z};
    const double d=length(away);
    const double closing=std::max(0.,dot(velocity,away)/std::max(0.001,d));
    const double range=env.playerRadius+0.55+1.24*light+std::min(1.4,0.32*closing);
    if(d>=range) return;
    const double height=env.walkerHeight>0?env.walkerFeet.y+0.65*env.walkerHeight:eye.y+0.98;
    if(d>0.12 && !wildlifeRay(env,eye,{env.playerX,height,env.playerZ})) return;
    const double t=std::clamp(dot(velocity,away)/std::max(0.001,lengthSq(velocity)),0.,0.30);
    Vec3 fallback{std::cos(c.yaw),0,-std::sin(c.yaw)};
    Vec3 retreat=rd::safeNormalized(away-velocity*t*0.85,rd::safeNormalized(away,fallback));
    c.alert=std::clamp(1.12-0.57*d/range+0.06*closing,0.,1.);
    c.retreatX=retreat.x;
    c.retreatZ=retreat.z;
}

struct Meal {
    DetachedPart* fruit=nullptr;
    Plant* plant=nullptr;
    size_t node=0;
    Vec3 point{};
    double radius=0;
    explicit operator bool() const { return fruit || plant; }
};

Meal seek(const Crab& c,Vec3 eye,const FoliageWeather& env,const Perception& senses) {
    for(const auto& candidate:senses.fruit.best) {
        auto* part=candidate.source;
        if(!part) break;
        if(!(part->dryFoodKg>0 && part->radius>0.001)) continue; // already eaten this tick
        Vec3 centre{part->pos[0],part->pos[1],part->pos[2]};
        // Test settling relative to the target's own bed, including the
        // height of a rolling item on a slope or one borne by shallow water.
        const auto ground=env.sample(centre.x,centre.z,part->groundY);
        if(ground.depth>0.09 || centre.y<ground.bed ||
           centre.y>ground.bed+part->radius+0.09) continue;
        if(wildlifeRay(env,eye,centre)) return {part,nullptr,0,centre,part->radius};
    }
    if(c.reserveKg>=0.0006) return {};
    // Grazing is restricted to exposed living tissue close to the ground.
    // Never tap the soluble pool of an inaccessible crown or a buried root.
    for(const auto& candidate:senses.graze.best) {
        if(!candidate.source) break;
        auto& p=*candidate.source;
        if(p.sugarKg<=1e-9 || sq(p.x-c.x)+sq(p.z-c.z)>sq(0.55+1.75*senses.light)) continue;
        for(size_t k=0;k<p.nodes.size() && k<p.tissues.size();++k) {
            const auto& n=p.nodes[k];
            if(n.kind==NodeKind::Root || n.separated() || p.tissues[k].sugarKg<=0) continue;
            if(n.kind==NodeKind::Leaf && (n.leafIndex>=p.leaves.size() ||
               !p.leaves[n.leafIndex].alive || p.leaves[n.leafIndex].abscised)) continue;
            const double r=std::max(0.003,n.radiusBase);
            Vec3 point{n.worldPos[0],n.worldPos[1]+std::min(0.035,0.5*n.length),n.worldPos[2]};
            if(point.y-p.y>0.12+r || point.y<p.y-0.01) continue;
            if(wildlifeRay(env,eye,point)) return {nullptr,&p,k,point,r};
            break;
        }
    }
    return {};
}

constexpr double carbonFraction=0.40; // carbohydrate dry equivalent
constexpr double maxIntake=1.2e-5;    // dry kg/s
constexpr double efficiency=0.75;
double eat(Crab& c,const Meal& meal,double dt) {
    double dry=std::min(maxIntake*dt,std::max(0.,Crab::capacityKg-c.reserveKg)/efficiency);
    if(meal.fruit) {
        auto& part=*meal.fruit;
        // Select only accessible dry tissue. Retain the shell, water and
        // dissolved salt. Keep the contact radius above the archive floor.
        const double ratio=0.001/part.radius;
        const double removable=part.massKg*(1-ratio*ratio*ratio);
        dry=std::min({dry*(1-part.spoilage),part.dryFoodKg,removable,part.massKg-1e-6});
        if(!(dry>0)) return 0;
        const double scale=std::cbrt(1-dry/part.massKg);
        part.massKg-=dry;
        part.dryFoodKg-=dry;
        part.radius=std::max(0.001,part.radius*scale);
        part.dragArea*=scale*scale;
    } else {
        auto& p=*meal.plant;
        auto& t=p.tissues[meal.node];
        const auto& n=p.nodes[meal.node];
        const double carbon=std::min({dry*carbonFraction,p.sugarKg,t.sugarKg});
        if(!(carbon>0)) return 0;
        p.sugarKg-=carbon;
        p.carbonKg=p.sugarKg;
        t.sugarKg-=carbon;
        if(n.kind==NodeKind::Leaf && n.leafIndex<p.leaves.size())
            p.leaves[n.leafIndex].carbon=t.sugarKg;
        for(size_t i=n.firstCell;i<size_t(n.firstCell)+n.cellCount && i<p.cells.size();++i)
            p.cells[i].carbon=t.sugarKg*p.cells[i].sugarShare;
        dry=carbon/carbonFraction;
    }
    c.reserveKg+=efficiency*dry;
    c.wasteKg+=(1-efficiency)*dry;
    return dry;
}

bool freeSpace(const std::vector<Crab>& crabs,const Crab& c,double x,double z,bool exiting=true) {
    for(const auto& neighbour:crabs) if(&neighbour!=&c && neighbour.alive) {
        const double d2=sq(x-neighbour.x)+sq(z-neighbour.z);
        if(d2<sq(0.124) && (!exiting || d2<=sq(c.x-neighbour.x)+sq(c.z-neighbour.z))) return false;
    }
    return true;
}

// Keep turning in the same sense while skirting an obstruction. This tries
// only local alternatives. Each candidate must obey the same depth, step,
// home and body constraints, including when the animal is startled.
Surface moveCrab(Crab& c,const Surface& s,const FoliageWeather& env,
             const std::vector<Crab>& crabs,double dt) {
    const Vec3 trial{c.vx*dt,0,c.vz*dt};
    c.detour*=std::exp(-3.2*dt);
    if(std::abs(c.detour)<1e-4) c.detour=0;
    Surface ground;
    auto attempt=[&](Vec3 step) {
        const double x=c.x+step.x,z=c.z+step.z;
        if(sq(x-c.homeX)+sq(z-c.homeZ)>49 || !freeSpace(crabs,c,x,z)) return false;
        const auto sample=env.sample(x,z,s.bed);
        if(sample.depth>std::max(0.09,s.depth) || std::abs(sample.bed-s.bed)>0.085 ||
           !accessible(env,x,z,sample)) return false;
        c.x=x; c.z=z;
        c.vx=step.x/dt; c.vz=step.z/dt;
        ground=sample;
        return true;
    };
    if(attempt(trial)) return ground;
    if(lengthSq(trial)>1e-12) {
        const double preferred=c.detour!=0 ? std::copysign(1.,c.detour) : (c.rig%2?1.:-1.);
        for(double sign:{preferred,-preferred}) {
            for(int k=1;k<=4;++k) {
                const double a=sign*k*(pi/6);
                const double co=std::cos(a)*0.88,si=std::sin(a)*0.88;
                if(attempt({trial.x*co-trial.z*si,0,trial.z*co+trial.x*si})) {
                    c.detour=sign;
                    return ground;
                }
            }
        }
    }
    c.vx=c.vz=0;
    return s;
}

} // namespace

void FoliageSystem::seedWildlife(uint32_t seed,const SceneQuery& scene) {
    if(!crabs.empty()) return;
    const size_t plantsBefore=plants.size();
    // Choose habitat downhill from low-growing vegetation. Limit home ranges
    // to the culling margin of their original scene cell.
    for(size_t i=0;i<plantsBefore && crabs.size()<18;++i) {
        const auto& root=plants[i];
        if(root.dead || root.construction || root.animal || root.looseOrgan || root.y>scene.seaLevel+1.2) continue;
        const uint32_t key=root.seed^(seed*2654435761u);
        auto ground=scene.sample(root.x,root.z,root.y);
        Vec3 downhill=rd::safeNormalized({ground.normal.x,0,ground.normal.z},{0,0,-1});
        double x=root.x, z=root.z;
        double score=1e9;
        for(int j=0;j<10;++j) {
            const double d=j*(0.92+0.24*unit(key));
            const double u=root.x+downhill.x*d, v=root.z+downhill.z*d;
            auto s=scene.sample(u,v,root.y);
            double cost=std::abs(s.bed-scene.seaLevel-0.10);
            if(cost>=score || s.depth>0.02 || !accessible(scene,u,v,s)) continue;
            x=u; z=v; score=cost;
        }
        if(score>0.56) continue;
        bool occupied=false;
        for(const Crab& c:crabs) if(sq(x-c.x)+sq(z-c.z)<sq(4.5)) occupied=true;
        if(occupied) continue;
        Crab c;
        c.homeX=c.x=x; c.homeZ=c.z=z;
        c.yaw=2*pi*unit(key+1); c.trait=0.85+0.30*unit(key+2);
        c.rig=uint32_t(plants.size());
        c.alive=crabs.size()%4!=3;
        if(!c.alive) c.reserveKg=0;
        auto& p=plants.emplace_back();
        p.animal=true;
        p.seed=key;
        auto s=scene.sample(x,z);
        p.y=s.bed;
        pose(p,c,s.normal);
        crabs.push_back(c);
    }
    if(!crabs.empty()){ ++structureVersion; updateSnapshot(); }
}

void FoliageSystem::restoreWildlife(const std::vector<Crab>& state) {
    if(state.size()!=crabs.size()) return;
    for(size_t i=0;i<state.size();++i){
        auto& c=crabs[i];
        auto copy=state[i];
        if(!copy.validEncounter() || copy.reserveKg>Crab::capacityKg || c.rig>=plants.size()) continue;
        if(!std::isfinite(copy.x+copy.z+copy.vx+copy.vz+copy.yaw+copy.gait+copy.trait+
                          copy.reserveKg+copy.wasteKg+copy.age) || copy.age<0 ||
           std::hypot(copy.x-c.homeX,copy.z-c.homeZ)>7 || copy.trait<0.65 || copy.trait>1.4 ||
           copy.reserveKg<0 || copy.wasteKg<0 || std::hypot(copy.vx,copy.vz)>4) continue;
        copy.rig=c.rig; copy.homeX=c.homeX; copy.homeZ=c.homeZ;
        c=copy;
        pose(plants[c.rig],c,{0,1,0});
    }
}

void FoliageSystem::stepWildlife(double dt,const FoliageWeather& env) {
    if(!(dt>0) || !std::isfinite(dt) || (crabs.empty() && shorebirds.empty())) return;
    // Bound a panic sprint to less than one collision radius per step.
    // The ordinary 20 Hz plant clock takes a single iteration.
    dt=std::min(dt,0.25);
    const int count=std::max(1,int(std::ceil(20*dt)));
    dt/=count;
    const double activity=std::clamp((env.airTempC+4)/20,0.12,1.0);
    const double cover=1/(1+80*std::max(0.0,env.rainRate)+0.015*std::max(0.,env.windSpeed));
    const double maintenance=0.38*std::exp2(std::clamp((env.airTempC-20)/10,-3.0,3.0));
    for(int step=0;step<count;++step) {
        const Observers observers(*this,env);
        for(size_t i=0;i<crabs.size();++i) {
            auto& c=crabs[i];
            const auto& senses=observers[i];
            if(!c.alive || c.rig>=plants.size()) continue;
            auto& p=plants[c.rig];
            c.age+=dt;
            const auto s=env.sample(c.x,c.z,p.y);
            const Vec3 eye{c.x,s.bed+0.083,c.z};
            senseWalker(c,env,eye,senses.light,dt);
            // A moving silhouette prompts a dash. A crab in deep shade
            // or behind a rock gets less warning of an approaching bill.
            for(const auto& bird:shorebirds) {
                if(!bird.alive() || bird.rig>=plants.size()) continue;
                Vec3 away{c.x-bird.x,0,c.z-bird.z};
                double d2=lengthSq(away),range=.41+.51*senses.light;
                if(d2>=range*range || d2<1e-12) continue;
                Vec3 body{bird.x,plants[bird.rig].y+.19,bird.z};
                double danger=.92-.42*d2/(range*range);
                if(danger<=c.alert || std::abs(body.y-eye.y)>1.1 || !wildlifeRay(env,eye,body)) continue;
                c.alert=danger;
                c.retreatX=away.x/std::sqrt(d2);
                c.retreatZ=away.z/std::sqrt(d2);
            }
            const bool flee=c.alert>0.14, flooded=s.depth>0.045;
            bool eating=false, handling=false;
            Vec3 goal{};
            double speed=0.21*cover;
            if(flee || flooded) {
                if(flee) goal={c.retreatX,0,c.retreatZ};
                if(flooded) {
                    // Favor an uphill exit even when the player approaches.
                    const Vec3 shore{-s.normal.x,0,-s.normal.z};
                    const Vec3 flow{s.current.x,0,s.current.z};
                    const Vec3 fallback=rd::safeNormalized({c.homeX-c.x,0,c.homeZ-c.z},senses.wind);
                    goal+=rd::safeNormalized(shore+flow*0.05,fallback)*(flee?1.35:1.);
                }
                speed=flooded?1.25:0.34+0.91*c.alert;
            } else {
                Meal meal;
                if(c.reserveKg<Crab::capacityKg-1e-10) meal=seek(c,eye,env,senses);
                if(meal) {
                    const Vec3 mouth{c.x,s.bed+0.044,c.z};
                    const Vec3 offset=meal.point-mouth;
                    goal={offset.x,0,offset.z};
                    const double gap=length(offset)-meal.radius;
                    handling=gap<=0.094;
                    if(handling) {
                        speed=0;
                        Vec3 front{std::sin(c.yaw),0,std::cos(c.yaw)};
                        // A dropped item can already cover the mouth. At
                        // full reach turn the claws toward the shell first.
                        if((gap<0.032 || dot(goal,front)>=0.74*length(goal)) &&
                           wildlifeRay(env,mouth,meal.point)) eating=eat(c,meal,dt)>0;
                    } else speed=std::min(speed,6.0*(gap-0.082));
                } else {
                    const double phase=c.age*0.36+unit(p.seed)*2*pi;
                    goal={c.homeX+1.8*std::sin(phase)-c.x,0,
                          c.homeZ+1.5*std::cos(phase*0.71)-c.z};
                }
            }
            const Vec3 desired=rd::safeNormalized(goal,{})*(speed*activity*c.trait);
            const double k=-std::expm1(-dt*(handling?18:10));
            c.vx+=k*(desired.x-c.vx);
            c.vz+=k*(desired.z-c.vz);
            const auto ground=moveCrab(c,s,env,crabs,dt);
            const double travel=std::hypot(c.vx,c.vz);
            if(handling || travel>0.02) {
                double target=handling ? std::atan2(goal.x,goal.z) : std::atan2(-c.vz,c.vx);
                double turn=std::remainder(target-c.yaw,2*pi);
                c.yaw=std::remainder(c.yaw+std::clamp(turn,-9*dt,9*dt),2*pi);
            }
            c.gait=std::fmod(c.gait+2*pi*travel*dt/0.12,2*pi);
            c.feeding+=(double(eating)-c.feeding)*(-std::expm1(-12*dt));

            // Reserve is dry food equivalent. Respiration, mechanical
            // work and losses are accounted in the same waste ledger.
            const double climb=0.085*std::max(0.,env.gravity)*std::max(0.,ground.bed-s.bed);
            const double watts=maintenance+1.8*sq(travel)+1.2*std::clamp(s.depth*8,0.,1.);
            const double burn=std::min(c.reserveKg,(dt*watts+climb/0.24)/Crab::joulesPerKg);
            c.reserveKg-=burn;
            c.wasteKg+=burn;
            if(c.reserveKg<=0) c.alive=false;
            p.y=ground.bed;
            pose(p,c,ground.normal);
        }
        if(!shorebirds.empty()) stepShorebirds(dt,env);
        // Transfer only after the motion pass. Offspring start at their
        // home with no inherited panic, detour or unfinished feeding pose.
        for(auto& c:crabs) if(c.alive && c.reserveKg>=0.00165 && c.age>120 && c.rig<plants.size()) {
            for(auto& child:crabs) {
                if(child.alive || child.rig>=plants.size() ||
                   std::hypot(child.homeX-c.x,child.homeZ-c.z)>=16) continue;
                auto& p=plants[child.rig];
                auto home=env.sample(child.homeX,child.homeZ,p.y);
                if(home.depth>0.045 || !accessible(env,child.homeX,child.homeZ,home) ||
                   !freeSpace(crabs,child,child.homeX,child.homeZ,false)) continue;
                child.generation=c.generation+1;
                child.trait=std::clamp(c.trait+0.08*(unit(plants[c.rig].seed^child.generation)-0.5),0.65,1.4);
                child.x=child.homeX; child.z=child.homeZ;
                child.age=child.vx=child.vz=child.gait=0;
                child.alert=child.retreatX=child.retreatZ=child.feeding=child.detour=0;
                child.yaw=2*pi*unit(p.seed+child.generation);
                child.reserveKg=0.00072;
                child.alive=true;
                c.reserveKg-=child.reserveKg;
                p.y=home.bed;
                pose(p,child,home.normal);
                break;
            }
        }
    }
}

} // namespace tl::phys::fol
