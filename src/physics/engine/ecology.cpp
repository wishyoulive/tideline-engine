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
        Vec3 elbow=local(0.068*side,-0.012,0.04), wrist=local(0.054*side,0.002,0.066);
        section(local(0.034*side,0,0.012),elbow,0.008,0.006);
        section(elbow,wrist,0.006,0.012);
        for(double d:{-1.,1.})
            section(wrist,local(0.035*side,0.004+d*0.006,0.081),0.008,0.001);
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

void FoliageSystem::seedWildlife(uint32_t seed,const SceneQuery& scene) {
    if(!crabs.empty()) return;
    const size_t plantsBefore=plants.size();
    // Choose habitat downhill from low-growing vegetation. Limit home ranges
    // to the culling margin of their original scene cell.
    for(size_t i=0;i<plantsBefore && crabs.size()<18;++i) {
        const auto& root=plants[i];
        if(root.dead || root.construction || root.y>scene.seaLevel+1.2) continue;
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
    if(!(dt>0) || !std::isfinite(dt)) return;
    dt=std::min(dt,0.25);
    for(auto& c:crabs) {
        if(!c.alive) continue;
        auto& p=plants[c.rig];
        c.age+=dt;
        auto s=env.sample(c.x,c.z,p.y);
        // Seek dry land on a flood, evade approaching walkers, otherwise
        // scavenge fallen plant tissue and graze available plant sugars.
        double dx=c.x-env.playerX,dz=c.z-env.playerZ;
        const bool flee=env.playerRadius>0 && std::hypot(dx,dz)<1.5+env.playerRadius;
        const bool flooded=s.depth>0.045;
        bool eating=false;
        if(!flee && flooded) {
            dx=-s.normal.x+0.05*s.current.x;
            dz=-s.normal.z+0.05*s.current.z;
        } else if(!flee) {
            const double phase=c.age*0.36+unit(p.seed)*2*pi;
            dx=c.homeX+1.8*std::sin(phase)-c.x;
            dz=c.homeZ+1.5*std::cos(phase*0.71)-c.z;
            double range=4.0;
            DetachedPart* food=nullptr;
            Plant* forage=nullptr;
            for(auto& item:detached){
                if(item.held || item.stowed || item.dryFoodKg<=0 || item.massKg<=1e-6 || item.spoilage>=1) continue;
                if(std::abs(item.pos[1]-s.bed)>item.radius+0.16) continue;
                double d=std::hypot(c.x-item.pos[0],c.z-item.pos[2])-item.radius;
                if(d<range){range=d; food=&item; dx=item.pos[0]-c.x; dz=item.pos[2]-c.z;}
            }
            if(!food && c.reserveKg<0.0006) for(auto& plant:plants) {
                if(plant.animal || plant.construction || plant.dead || plant.sugarKg<=1e-7) continue;
                double d=std::hypot(c.x-plant.x,c.z-plant.z);
                if(d<range){range=d; forage=&plant; dx=plant.x-c.x; dz=plant.z-c.z;}
            }
            if(range<0.14 && c.reserveKg<0.002) {
                double uptake=std::min(0.000012*dt,0.002-c.reserveKg);
                if(food) {
                    uptake=std::min({uptake,food->dryFoodKg,std::max(0.0,food->massKg-1e-6)});
                    const double scale=std::cbrt(1-uptake/food->massKg);
                    food->massKg-=uptake; food->dryFoodKg-=uptake;
                    food->radius*=scale; food->dragArea*=scale*scale;
                } else if(forage) {
                    uptake=std::min(uptake,forage->sugarKg);
                    forage->sugarKg-=uptake;
                    forage->carbonKg=forage->sugarKg;
                }
                c.reserveKg+=0.75*uptake;
                c.wasteKg+=0.25*uptake;
                eating=true;
            }
        }
        const double activity=std::clamp((env.airTempC+4)/20,0.12,1.0);
        const double cover=1/(1+80*std::max(0.0,env.rainRate)+0.015*env.windSpeed);
        const double speed=eating ? 0 : (flee || flooded ? 1.25 : 0.21*cover)*activity*c.trait;
        double distance=std::hypot(dx,dz);
        const double v=distance>0 ? speed/distance : 0;
        double k=-std::expm1(-dt*10);
        c.vx+=k*(v*dx-c.vx); c.vz+=k*(v*dz-c.vz);
        double x=c.x+c.vx*dt,z=c.z+c.vz*dt;
        auto ground=env.sample(x,z,p.y);
        if(std::hypot(x-c.homeX,z-c.homeZ)>7 || !accessible(env,x,z,ground) ||
           ground.depth>std::max(0.09,s.depth) || std::abs(ground.bed-s.bed)>0.085) {
            c.vx=c.vz=0;
            ground=s;
        } else {
            c.x=x; c.z=z;
        }
        const double travel=std::hypot(c.vx,c.vz);
        if(travel>0.02) {
            double turn=std::remainder(std::atan2(-c.vz,c.vx)-c.yaw,2*pi);
            c.yaw+=std::clamp(turn,-9*dt,9*dt);
            c.gait=std::fmod(c.gait+2*pi*travel*dt/0.12,2*pi);
        }
        // Budget is dry food equivalent. Maintenance and locomotion convert it
        // to respired organic equivalent. Brood investment transfers reserves.
        const double watts=0.38*std::exp2(std::clamp((env.airTempC-20)/10,-3.0,3.0))
                         + 1.8*sq(travel)+1.2*std::min(1.0,s.depth*8);
        double burn=std::min(c.reserveKg,dt*watts/16.7e6);
        c.reserveKg-=burn;
        c.wasteKg+=burn;
        if(c.reserveKg<=0) c.alive=false;
        if(c.reserveKg>=0.00165 && c.age>120) {
            for(auto& child:crabs) if(!child.alive && std::hypot(child.homeX-c.x,child.homeZ-c.z)<16) {
                child.generation=c.generation+1;
                child.trait=std::clamp(c.trait+0.08*(unit(p.seed^child.generation)-0.5),0.65,1.4);
                child.x=child.homeX; child.z=child.homeZ;
                child.age=child.vx=child.vz=0;
                child.reserveKg=0.00072;
                child.alive=true;
                c.reserveKg-=child.reserveKg;
                break;
            }
        }
        p.y=ground.bed;
        pose(p,c,ground.normal);
    }
}

} // namespace tl::phys::fol
