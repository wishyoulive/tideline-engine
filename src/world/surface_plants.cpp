#include "world/surface_plant_sites.h"
#include "world/surface_river.h"
#include "world/world.h"
#include <array>
#include <cmath>

namespace tl {
namespace plantSites {
namespace {
using namespace phys;
constexpr double step=4,halfLayer=1.5,outerLayer=3.5,halo=5;
constexpr double climatePitch=1000;
static_assert(maxRadiusM+halo+1<climatePitch);

// Anchor climate in Earth-fixed kilometre cells. The growing habitat is
// independent of view position and is shared by the live and distant trees.
Habitat habitat(const PlanetTerrain& planet,int i,int j,int k) {
    const Vec3 u=normalized({i+0.5,j+0.5,k+0.5});
    const auto climate=planet.climateSummary(u);
    const auto soil=planet.soilAt(u);
    auto [low,high]=std::minmax_element(climate.monthlyTempC,climate.monthlyTempC+12);
    double rain=climate.annualPrecipM;
    double storage=ramp(0.,0.16,soil.depthM*(soil.fieldCapacity-soil.wiltingPoint));
    double cover=ramp(2,9,*high)*(1-ramp(35,45,*high))*
                 ramp(0.02,0.60,rain)*ramp(0.08,0.56,climate.aridityIndex);
    double forest=ramp(0.5,1.3,climate.aridityIndex)*ramp(0.45,1.6,rain)*ramp(9,14,*high);
    double palm=ramp(12,20,*low)*ramp(16,24,*high);
    double pine=(1-ramp(9,17,*low))*ramp(9.5,12,*high);
    return {i,j,k,*high,storage,rain,cover,forest,palm,pine,soil.sandFrac,climate.elevationM,soil.depthM};
}

struct Candidate {
    Site site;
    double priority;
    int next=-1;
};

double exclusion(Species a,Species b){
    if(a==Species::DuneGrass || b==Species::DuneGrass) return a==b?0.35:0.55;
    if(a==Species::BeachShrub || b==Species::BeachShrub) return a==b?1.25:1.55;
    return a==Species::CoconutPalm && b==a?4.6:3.6;
}

bool solid(const World& world,double x,double z,double base) {
    for(const auto& r:world.rocks){
        double dx=x-r.centerRad.x,dz=z-r.centerRad.z;
        double reach=1.6*std::max(r.radiiRot.x,r.radiiRot.z)+base;
        if(dx*dx+dz*dz<reach*reach) return true;
    }
    return false;
}

// Preserve the live seed stream. The outer shell uses a disjoint seed
// range, packing eight bits per coordinate for a 1 km diameter footprint.
uint32_t plantSeed(int x,int y,int z,uint64_t key,bool outer) {
    if(outer){
        static_assert(2*(maxRadiusM+halo+outerLayer+1)/step<255);
        uint32_t pos=(uint32_t(x)&255)|((uint32_t(y)&255)<<8)|((uint32_t(z)&255)<<16);
        return hash32(0x40000000u|(uint32_t(key)&0x3f000000u)|pos);
    }
    static_assert(2*(surfacePlantRadiusM+halo+halfLayer)/step+2<64);
    uint32_t pos=(uint32_t(x)&63)|((uint32_t(y)&63)<<6)|((uint32_t(z)&63)<<12);
    return hash32(0x80000000u|(uint32_t(key)&0x7ffc0000u)|pos);
}

// Jitter a cubic lattice and keep a thin shell around the ellipsoid. Solve
// the tangent slab along its dominant axis to avoid a cubic search. The
// 6 cm margin bounds curvature over the enclosing box, even at the poles.
template<class Probe> void visitShell(Vec3 o,Vec3 up,double radius,double layer,Probe probe){
    double reach=radius+layer+1;
    std::array<double,3> origin{o.x,o.y,o.z},n{up.x,up.y,up.z};
    int axis=0;
    for(int i=1;i<3;++i) if(std::abs(n[i])>std::abs(n[axis])) axis=i;
    int u=(axis+1)%3,v=(axis+2)%3;
    double slab=layer+0.06+0.5*step*(std::abs(up.x)+std::abs(up.y)+std::abs(up.z));
    double span=slab/(step*std::abs(n[axis]));
    auto lo=[&](int a){return int(std::floor((origin[a]-reach)/step));};
    auto hi=[&](int a){return int(std::floor((origin[a]+reach)/step));};
    int cell[3];
    for(int j=lo(v);j<=hi(v);++j) for(int i=lo(u);i<=hi(u);++i){
        cell[u]=i; cell[v]=j;
        double offset=((i+0.5)*step-origin[u])*n[u]+((j+0.5)*step-origin[v])*n[v];
        double center=(origin[axis]-offset/n[axis])/step-0.5;
        for(int k=int(std::ceil(center-span));k<=center+span;++k){
            cell[axis]=k;
            probe(cell[0],cell[1],cell[2]);
        }
    }
}
} // namespace

std::vector<Site> sample(const World& world,const phys::PlanetTerrain& planet,const SurfaceFrame& frame,
    double density,const SurfaceRivers* rivers,double radius,std::span<const PlantPlacement> live,
    Recruit recruit,phys::fol::FoliageWeather* establishment) {
    auto& geo=frame.origin;
    if(!(density>0 && std::isfinite(density)) || !(radius>0 && radius<=maxRadiusM) ||
       !(std::abs(geo.latDeg)<=90 && std::abs(geo.lonDeg)<=180) ||
       !std::isfinite(frame.zBearingDeg) || !std::isfinite(geo.heightM) ||
       world.heights.size()!=size_t(World::HM)*World::HM) return {};
    density=std::min(density,3.);
    if(rivers && rivers->empty()) rivers=nullptr;
    const auto basis=localFrameAt(geo.latDeg,geo.lonDeg);
    const auto o=basis.originEcef;
    double angle=std::remainder(frame.zBearingDeg,360.)*wgs84::deg;
    auto ex=basis.east*std::cos(angle)-basis.north*std::sin(angle);
    auto ez=basis.north*std::cos(angle)+basis.east*std::sin(angle);
    std::array<Habitat,27> cells{};
    size_t count=0;
    auto site=[&](Vec3 p)->const Habitat&{
        int i=int(std::floor(p.x/climatePitch)),j=int(std::floor(p.y/climatePitch));
        int k=int(std::floor(p.z/climatePitch));
        for(size_t n=0;n<count;++n) if(cells[n].i==i && cells[n].j==j && cells[n].k==k) return cells[n];
        cells[count]=habitat(planet,i,j,k);
        return cells[count++];
    };
    auto moisture=[](const Habitat& s,double rain){
        return std::clamp(0.18+0.16*s.storage+0.65*rain/(rain+0.55),0.06,0.98);
    };
    if(establishment){
        auto& s=site(o);
        double rain=world.site.annualRainM>0?world.site.annualRainM:s.rain;
        establishment->airTempC=std::round(s.summer);
        establishment->soilMoisture=std::round(20*moisture(s,rain))/20;
    }

    const double extent=radius+halo;
    double layer=halfLayer;
    if(recruit){
        if(std::none_of(world.heights.begin(),world.heights.end(),[](float h){return h>0.27f;}))
            return {};
        // Avoid the extra shell in dry lowlands. Check all intersecting
        // climate cells so the answer is independent of the crop centre.
        bool trees=false;
        double d=extent+1;
        for(double z:{-d,0.,d}) for(double y:{-d,0.,d}) for(double x:{-d,0.,d}){
            auto& s=site({o.x+x,o.y+y,o.z+z});
            if(s.cover>0 && s.palms+s.pines>0){
                trees=true;
                if(s.canopy>0) layer=outerLayer;
            }
        }
        if(!trees) return {};
    }
    std::vector<Candidate> candidates;
    candidates.reserve(size_t(extent*extent*(layer>halfLayer?0.17:0.035))+live.size());
    for(auto& a:live) if(a.x*a.x+a.z*a.z<=extent*extent) candidates.push_back({{a,0},-1});
    const uint64_t seed=splitmix64(world.seed^planet.params().detailSeed^0xe9b1538c375e54d7ull);
    visitShell(o,basis.up,extent,layer,[&](int i,int j,int k){
        uint64_t key=phys::hash3i(i,j,k,seed);
        auto uniform=[&](int salt){return hashToUnit(splitmix64(key+salt));};
        Vec3 p{(i+uniform(0))*step,(j+uniform(1))*step,(k+uniform(2))*step};
        double r=std::sqrt(p.x*p.x+p.y*p.y+p.z*p.z/(1-wgs84::e2));
        double distance=std::abs(r-wgs84::a);
        if(distance>=layer) return;
        bool outer=distance>=halfLayer;
        p=p*(wgs84::a/r);
        double x=dot(p-o,ex),z=dot(p-o,ez);
        if(x*x+z*z>extent*extent) return;
        double h=world.heightAt(float(x),float(z));
        if(!(h>0.08 && std::isfinite(h))) return;
        const auto& s=site(p);
        double draw=uniform(4);
        if(!(s.cover>0) || (!outer && draw>=density*s.cover*0.55)) return;

        double grove=gradientNoise3D(p*(1./29),seed);
        Species type;
        double weight;
        if(outer){
            weight=recruit(s,h,grove,uniform(3),type);
        } else {
            double patch=std::clamp(1+1.8*gradientNoise3D(p*(1./8),seed+1),0.06,1.95);
            double trees=std::clamp(s.canopy+0.52*grove,0.,1.);
            double grass=(0.15-0.067*trees)*patch;
            double shrub=(0.036+0.016*s.storage)*(1+0.5*grove)*ramp(0.15,0.48,h);
            double wood=(0.007+0.062*trees)*(0.63+0.37*s.storage)*ramp(0.27,0.9,h);
            double palm=wood*s.palms*(0.85+0.35*s.sand);
            double pine=wood*s.pines*ramp(0.65,1.1,h);
            weight=grass+shrub+palm+pine;
            double pick=uniform(3)*weight;
            type=pick<grass ? Species::DuneGrass : pick<grass+shrub ? Species::BeachShrub :
                 pick<grass+shrub+palm ? Species::CoconutPalm : Species::CoastalPine;
        }
        if(!(weight>0)) return;
        double rank=draw/(s.cover*weight);
        if(!(rank<density)) return;
        bool small=type==Species::DuneGrass;
        double slope=world.slope(float(x),float(z));
        double limit=type==Species::CoastalPine ? 0.78 : small ? 0.42 : 0.35;
        double base=small?0.08:0.28;
        if(!(slope<=limit) || solid(world,x,z,base)) return;
        if(rivers){
            auto water=rivers->sample(x,z);
            if(water.cell>=0 && (water.bankM<base || h<=water.stageM)) return;
        }
        // Project a tangent vector fixed at the plant, preserving crown
        // orientation under chart rotation and meridian convergence.
        Vec3 up=normalized({p.x,p.y,p.z/(1-wgs84::e2)});
        Vec3 a=normalized(cross(up,std::abs(up.z)<0.85 ? Vec3{0,0,1}:Vec3{1,0,0}));
        double turn=uniform(5)*360*wgs84::deg;
        Vec3 axis=a*std::cos(turn)+cross(up,a)*std::sin(turn);
        double yaw=std::atan2(dot(axis,ex),dot(axis,ez));
        constexpr double days[]={240,340,1800,2200};
        double age=days[int(type)]*(0.2+0.95*uniform(6));
        PlantPlacement plant{type,x,h+(small?0.025:0.03),z,yaw,plantSeed(i,j,k,key,outer),age};
        candidates.push_back({{plant,moisture(s,s.rain)},rank+(outer?3:0)});
    });

    // Matérn type II thinning. Even a rejected neighbour suppresses a
    // younger site, so a fixed 5 m halo handles all boundary interactions.
    // Live roots rank first, original seed bank next, then forest recruits.
    std::sort(candidates.begin(),candidates.end(),[](const Candidate& a,const Candidate& b){
        return a.priority==b.priority ? a.site.plant.seed<b.site.plant.seed : a.priority<b.priority;
    });
    int side=1+int(2*extent/halo);
    std::vector<int> first(side*side,-1);
    std::vector<Site> result;
    result.reserve(candidates.size()/(recruit?2:1));
    for(size_t n=0;n<candidates.size();++n){
        auto& a=candidates[n].site.plant;
        int i=int((a.x+extent)/halo),j=int((a.z+extent)/halo);
        bool occupied=false;
        for(int y=std::max(0,j-1);y<=std::min(side-1,j+1);++y)
            for(int x=std::max(0,i-1);x<=std::min(side-1,i+1);++x)
                for(int k=first[y*side+x];k>=0;k=candidates[k].next){
                    const auto& b=candidates[k].site.plant;
                    double dx=a.x-b.x,dz=a.z-b.z,d=exclusion(a.species,b.species);
                    if(dx*dx+dz*dz<d*d) occupied=true;
                }
        candidates[n].next=first[j*side+i];
        first[j*side+i]=int(n);
        if(!occupied && candidates[n].priority>=0 && a.x*a.x+a.z*a.z<=radius*radius &&
           (!recruit || a.species>=Species::CoconutPalm)) result.push_back(candidates[n].site);
    }
    return result;
}
} // namespace plantSites

std::vector<phys::fol::PlantPlacement> surfacePlants(
    const World& world,const phys::PlanetTerrain& planet,const SurfaceFrame& frame,
    double density,uint32_t cap,phys::fol::FoliageWeather* establishment,const SurfaceRivers* rivers) {
    if(!cap) return {};
    auto sites=plantSites::sample(world,planet,frame,density,rivers,surfacePlantRadiusM,{},nullptr,establishment);
    std::vector<phys::fol::PlantPlacement> result;
    result.reserve(std::min<size_t>(cap,sites.size()));
    for(auto& s:sites){
        result.push_back(s.plant);
        if(result.size()==cap) break;
    }
    return result;
}
} // namespace tl
