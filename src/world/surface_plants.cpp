#include "world/surface_plants.h"
#include "world/world.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace tl {
namespace {
using namespace phys;
using fol::PlantPlacement;
using fol::Species;

constexpr double step=4,halfLayer=1.5,halo=5;
constexpr double radius=surfacePlantRadiusM+halo;
constexpr int side=1+int(2*radius/halo);
constexpr double climatePitch=1000;
static_assert(2*(radius+1)<climatePitch);

double ramp(double lo,double hi,double x) {
    double u=std::clamp((x-lo)/(hi-lo),0.,1.);
    return u*u*(3-2*u);
}

// Each climate sample is anchored to an Earth-fixed kilometre cell. One
// window can touch at most eight. The water table, sun and live competition
// continue to control the tissue solver after establishment.
struct Habitat {
    int i,j,k;
    double summer,storage,rain,cover,canopy,palms,pines,sand;
};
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
    return {i,j,k,*high,storage,rain,cover,forest,palm,pine,soil.sandFrac};
}

struct Candidate {
    PlantPlacement plant;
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

// Local uniqueness survives a different query window. Any two 4 m source
// cells seen together differ by fewer than 64 indices on each axis.
uint32_t plantSeed(int x,int y,int z,uint64_t key) {
    static_assert(2*(radius+halfLayer)/step+2<64);
    uint32_t position=(uint32_t(x)&63)|((uint32_t(y)&63)<<6)|((uint32_t(z)&63)<<12);
    return hash32(0x80000000u|(uint32_t(key)&0x7ffc0000u)|position);
}
} // namespace

std::vector<phys::fol::PlantPlacement> surfacePlants(
    const World& world,const phys::PlanetTerrain& planet,const SurfaceFrame& frame,
    double density,uint32_t cap,phys::fol::FoliageWeather* establishment) {
    auto& geo=frame.origin;
    if(!cap || !(density>0 && std::isfinite(density)) ||
       !(std::abs(geo.latDeg)<=90 && std::abs(geo.lonDeg)<=180) ||
       !std::isfinite(frame.zBearingDeg) || !std::isfinite(geo.heightM) ||
       world.heights.size()!=size_t(World::HM)*World::HM) return {};
    density=std::min(density,3.);
    const auto basis=localFrameAt(geo.latDeg,geo.lonDeg);
    const auto o=basis.originEcef;
    double angle=std::remainder(frame.zBearingDeg,360.)*wgs84::deg;
    auto ex=basis.east*std::cos(angle)-basis.north*std::sin(angle);
    auto ez=basis.north*std::cos(angle)+basis.east*std::sin(angle);
    std::array<Habitat,8> cells{};
    size_t count=0;
    auto site=[&](Vec3 p)->const Habitat&{
        int i=int(std::floor(p.x/climatePitch)),j=int(std::floor(p.y/climatePitch));
        int k=int(std::floor(p.z/climatePitch));
        for(size_t n=0;n<count;++n) if(cells[n].i==i && cells[n].j==j && cells[n].k==k) return cells[n];
        cells[count]=habitat(planet,i,j,k);
        return cells[count++];
    };
    if(establishment){
        auto& s=site(o);
        // The annual mean can be subzero even in an ice-free growing season.
        double rain=world.site.annualRainM>0?world.site.annualRainM:s.rain;
        establishment->airTempC=std::round(s.summer);
        establishment->soilMoisture=std::round(20*std::clamp(
            0.18+0.16*s.storage+0.65*rain/(rain+0.55),0.06,0.98))/20;
    }
    std::vector<Candidate> candidates;
    candidates.reserve(std::min<size_t>(cap,1024));
    const uint64_t seed=splitmix64(world.seed^planet.params().detailSeed^0xe9b1538c375e54d7ull);
    auto probe=[&](int i,int j,int k){
        uint64_t key=phys::hash3i(i,j,k,seed);
        auto uniform=[&](int salt){return hashToUnit(splitmix64(key+salt));};
        Vec3 p{(i+uniform(0))*step,(j+uniform(1))*step,(k+uniform(2))*step};
        double r=std::sqrt(p.x*p.x+p.y*p.y+p.z*p.z/(1-wgs84::e2));
        if(std::abs(r-wgs84::a)>=halfLayer) return;
        p=p*(wgs84::a/r);
        double x=dot(p-o,ex),z=dot(p-o,ez);
        if(x*x+z*z>radius*radius) return;
        double h=world.heightAt(float(x),float(z));
        if(!(h>0.08 && std::isfinite(h))) return;
        const auto& s=site(p);
        if(!(s.cover>0)) return;

        // Correlated open patches and woody groves. The same location has
        // the same score at every detail setting and in every map window.
        double grove=gradientNoise3D(p*(1./29),seed);
        double patch=std::clamp(1+1.8*gradientNoise3D(p*(1./8),seed+1),0.06,1.95);
        double trees=std::clamp(s.canopy+0.52*grove,0.,1.);
        double grass=(0.15-0.067*trees)*patch;
        double shrub=(0.036+0.016*s.storage)*(1+0.5*grove)*ramp(0.15,0.48,h);
        double wood=(0.007+0.062*trees)*(0.63+0.37*s.storage)*ramp(0.27,0.9,h);
        double palm=wood*s.palms*(0.85+0.35*s.sand);
        double pine=wood*s.pines*ramp(0.65,1.1,h);
        double total=grass+shrub+palm+pine;
        double draw=uniform(3)*total;
        Species type=draw<grass ? Species::DuneGrass : draw<grass+shrub ? Species::BeachShrub :
                     draw<grass+shrub+palm ? Species::CoconutPalm : Species::CoastalPine;
        double rank=uniform(4)/(s.cover*total);
        if(!(rank<density)) return;
        bool small=type==Species::DuneGrass;
        double slope=world.slope(float(x),float(z));
        double limit=type==Species::CoastalPine ? 0.78 : small ? 0.42 : 0.35;
        if(!(slope<=limit) || solid(world,x,z,small?0.08:0.28)) return;

        // Project a tangent vector fixed at the plant, preserving crown
        // orientation under chart rotation and meridian convergence.
        Vec3 up=normalized({p.x,p.y,p.z/(1-wgs84::e2)});
        Vec3 a=normalized(cross(up,std::abs(up.z)<0.85 ? Vec3{0,0,1}:Vec3{1,0,0}));
        double turn=uniform(5)*360*wgs84::deg;
        Vec3 axis=a*std::cos(turn)+cross(up,a)*std::sin(turn);
        double yaw=std::atan2(dot(axis,ex),dot(axis,ez));
        constexpr double days[]={240,340,1800,2200};
        double age=days[int(type)]*(0.2+0.95*uniform(6));
        candidates.push_back({{type,x,h+(small?0.025:0.03),z,yaw,plantSeed(i,j,k,key),age},rank});
    };
    // Jitter a 3-D lattice in a thin shell around the ellipsoid, then
    // project it radially. A tangent-plane bound skips distant cells
    // before hashing. Curvature over this box is below a centimetre.
    constexpr double reach=radius+halfLayer+1;
    auto lo=[](double x){return int(std::floor((x-reach)/step));};
    auto hi=[](double x){return int(std::floor((x+reach)/step));};
    Vec3 up=basis.up;
    double slab=halfLayer+0.01+0.5*step*(std::abs(up.x)+std::abs(up.y)+std::abs(up.z));
    for(int k=lo(o.z);k<=hi(o.z);++k) for(int j=lo(o.y);j<=hi(o.y);++j){
        double offset=((j+0.5)*step-o.y)*up.y+((k+0.5)*step-o.z)*up.z;
        for(int i=lo(o.x);i<=hi(o.x);++i)
            if(std::abs(offset+((i+0.5)*step-o.x)*up.x)<=slab) probe(i,j,k);
    }

    // Matérn type II thinning. Even a rejected neighbour suppresses a
    // younger site, so a fixed 5 m halo handles all boundary interactions.
    std::sort(candidates.begin(),candidates.end(),[](const Candidate& a,const Candidate& b){
        return a.priority==b.priority ? a.plant.seed<b.plant.seed : a.priority<b.priority;
    });
    std::array<int,side*side> first;
    first.fill(-1);
    std::vector<PlantPlacement> result;
    result.reserve(std::min<size_t>(cap,candidates.size()));
    for(size_t n=0;n<candidates.size();++n){
        auto& a=candidates[n].plant;
        int i=int((a.x+radius)/halo),j=int((a.z+radius)/halo);
        bool occupied=false;
        for(int y=std::max(0,j-1);y<=std::min(side-1,j+1);++y)
            for(int x=std::max(0,i-1);x<=std::min(side-1,i+1);++x)
                for(int k=first[y*side+x];k>=0;k=candidates[k].next){
                    const auto& b=candidates[k].plant;
                    double dx=a.x-b.x,dz=a.z-b.z,d=exclusion(a.species,b.species);
                    if(dx*dx+dz*dz<d*d) occupied=true;
                }
        candidates[n].next=first[j*side+i];
        first[j*side+i]=int(n);
        if(!occupied && a.x*a.x+a.z*a.z<=surfacePlantRadiusM*surfacePlantRadiusM){
            result.push_back(a);
            if(result.size()==cap) break;
        }
    }
    return result;
}
} // namespace tl
