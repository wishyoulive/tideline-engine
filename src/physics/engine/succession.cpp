#include "physics/engine/succession.h"
#include "physics/engine/canopy_exposure.h"
#include "physics/engine/hydrology.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace tl::phys::fol {
namespace {
constexpr double day=86400;
constexpr double year=365.25*day;
constexpr double sq(double v){return v*v;}
double unit(double v){return std::clamp(v,0.,1.);}
double rise(double from,double to,double x){
    double t=unit((x-from)/(to-from));
    return t*t*(3-2*t);
}
uint32_t mix(uint32_t v){
    v^=v>>16; v*=0x7feb352d;
    v^=v>>15; v*=0x846ca68b;
    return v^(v>>16);
}
double draw(uint32_t key){return (mix(key)+0.5)/4294967296.;}
bool biological(const Plant& p){return !p.animal && !p.construction && !p.looseOrgan;}

// Phenomenological parameters for the simulated canopy archetypes.
// Distance and speed are in m and m/s. Salinity is g/kg of solution.
struct Habit {
    LeafShape source;
    double spacing, terminal, openingSpeed, ripeDays, saltLimit, coldC;
    // Fraction of open light below which chronic suppression accumulates,
    // years in deep shade to dieback, years to a reclaimable dead stem.
    double light, patience, retention;
};
constexpr Habit habit[]={
    {LeafShape::SeedHead,       0.32,1.35,1.1,  6,27, 3, .32,.42,.35},
    {LeafShape::FlowerCluster,  0.62,3.20,1.6, 14,18, 5, .09,2.8,1.2},
    {LeafShape::CoconutCluster, 1.65,0,   0,    0,24,14, .18,1.6,2.5},
    {LeafShape::PineCone,       1.25,1.65,0.8, 30,10, 1, .24,2.0,4.5},
    {LeafShape::SedgeSpike,     0.42,1.90,0.7, 12, 8, 4, .23,.70,.45}
};

// Orthographic crown footprints for one sky direction. Sorting projected
// centres lets us include distant, low-angle shadows without searching all
// trees for every leaf. Slot order resolves coincident centres deterministically.
struct Crown {
    double x,z,y,radius2,extinction;
    uint32_t slot;
};
using Samples=std::array<double,5>; // centre, east, west, north, south
struct CrownField {
    std::vector<Crown> trees;
    double sx,sz,reach=0;
    CrownField(const FoliageSystem& f,double dx,double dz,double elevation):sx(dx),sz(dz){
        trees.reserve(f.plants.size());
        for(uint32_t i=0;i<f.plants.size();++i){
            const auto& p=f.plants[i];
            if(!biological(p) || p.dead || p.fallAngle>0 || !(p.leafArea>0)) continue;
            double h=CanopyExposure::crownHeight(p),r2=CanopyExposure::crownRadius2(p);
            double lai=p.leafArea/(rd::kPi*r2);
            trees.push_back({p.x-h*sx,p.z-h*sz,h,r2,.58*lai/elevation,i});
            reach=std::max(reach,std::sqrt(8*r2));
        }
        std::sort(trees.begin(),trees.end(),[](const auto& a,const auto& b){
            return a.x==b.x?a.slot<b.slot:a.x<b.x;
        });
    }
    Samples light(const Plant& p,uint32_t slot,double arm) const {
        Samples tau{};
        double y=p.y+.52*p.height, x=p.x-y*sx, z=p.z-y*sz;
        auto it=std::lower_bound(trees.begin(),trees.end(),x-reach-arm,
                                 [](const Crown& c,double at){return c.x<at;});
        for(;it!=trees.end() && it->x<=x+reach+arm;++it){
            const auto& c=*it;
            if(c.slot==slot || c.y<=y) continue;
            double dx=x-c.x,dz=z-c.z;
            if(sq(std::max(0.,std::abs(dz)-arm))>=8*c.radius2) continue;
            double r2=dx*dx+dz*dz;
            Samples distance{r2,r2+arm*(arm+2*dx),r2+arm*(arm-2*dx),
                             r2+arm*(arm+2*dz),r2+arm*(arm-2*dz)};
            for(size_t k=0;k<tau.size();++k)
                if(distance[k]<8*c.radius2 && tau[k]<20)
                    tau[k]+=c.extinction*std::exp(-distance[k]/c.radius2);
            // Additional extinction changes transmission by at most 2e-9.
            if(tau[0]>=20 && tau[1]>=20 && tau[2]>=20 && tau[3]>=20 && tau[4]>=20) break;
        }
        for(auto& t:tau) t=std::exp(-t);
        return tau;
    }
};

// A previously harvested or fractured tree may still own physical parts.
// Reusing it would silently redirect those references to the new recruit.
bool vacant(const Plant& p){
    return p.dead && biological(p) && p.fallAngle==0 && p.species<=Species::RiverSedge &&
           p.stand.replacements!=UINT32_MAX && p.stand.deadYears>=habit[int(p.species)].retention;
}

// Shallow-root salinity and capillary reach follow the same two stores as
// RootWater. Surface salt crust can redissolve during imbibition.
bool soil(SeedSite& site,const SeedHabitat& map,const FoliageWeather& e,double x,double z,bool sedge){
    const auto* g=map.catchment;
    int i=-1;
    if(g){
        double u=(x-map.x0)/g->dx,v=(z-map.z0)/g->dx;
        if(!(u>=0 && u<g->nx && v>=0 && v<g->nz)) return false;
        i=int(v)*g->nx+int(u);
        if(g->cells.size()!=g->count || g->terrain.size()!=g->count ||
           g->columns.size()!=g->count || g->substrate.size()!=g->count) return false;
        auto mat=g->substrate[i];
        if(mat==ColumnMaterial::Rock || mat==ColumnMaterial::Water) return false;
    }
    auto s=e.sample(x,z,g?g->terrain[i]:0.);
    if(s.hard || !(s.normal.y>0.80) || !(std::abs(s.bed)<1e5)) return false;
    Obstacle obstacle;
    if(e.overlap && e.overlap(e.user,{x,s.bed+0.045,z},0.055,obstacle)) return false;
    site.bed=s.bed;
    site.depth=s.depth;
    site.temperatureC=e.airTempC;
    site.moisture=unit(e.soilMoisture+(1-e.soilMoisture)*unit(s.wetness));
    site.salinity=std::max(0.,s.salinity);
    if(g){
        const auto& c=g->cells[i];
        const auto mat=g->substrate[i];
        site.temperatureC=g->columns[i].surfaceC;
        site.depth=std::max(site.depth,c.water*0.001);
        if(c.snow>0.1) return false;
        double film=unit(c.soil/g->soilCapacity);
        double deep=0,deepSalt=0;
        if(g->aquifer.state.cells.size()==g->count){
            const auto& pore=g->aquifer.state.cells[i];
            double depth=std::max(0.,Groundwater::waterDepth(pore,mat)-0.03);
            double capillary=mat==ColumnMaterial::Soil?0.85:0.34;
            if(pore.water>0) deep=(1-film)/(1+sq(depth/capillary));
            deepSalt=pore.salinity();
        }
        site.moisture=film+deep;
        double shallow=c.soil>0 ? c.brine/(c.soil+c.brine*0.001) : 0.;
        double salt=(shallow*film+deepSalt*deep)/std::max(1e-12,site.moisture);
        double crust=std::max(0.,c.salt-columnSolubility*c.water);
        salt+=crust/(0.5+c.soil+0.001*crust);
        site.salinity=std::max(salt,site.salinity*unit(s.wetness+site.depth/0.01));
    }
    return std::isfinite(site.temperatureC+site.depth+site.moisture+site.salinity) &&
           site.depth>=0 && site.depth<(sedge?.065:.015);
}

// One opportunity per reproductive organ. The deterministic reservoir
// caps expensive site probes regardless of canopy or inventory size.
struct Source {
    uint32_t plant,node,item,key;
    Species species;
    double vigor;
};
struct Sources {
    std::array<Source,12> slots{};
    size_t size=0;
    void add(Source source){
        if(size<slots.size()){slots[size++]=source; return;}
        auto& last=*std::max_element(slots.begin(),slots.end(),
                                     [](auto& a,auto& b){ return a.key<b.key; });
        if(source.key<last.key) last=source;
    }
};

void standing(Sources& out,const Plant& p,uint32_t index,uint32_t event){
    // A coconut must actually fall and come to rest. A shrub's mature
    // flower cluster represents the dry seed-bearing head after flowering.
    if(p.species==Species::CoconutPalm || p.species>Species::RiverSedge ||
       p.dead || p.fallAngle>0 || p.health<0.45 || p.turgor<0.4 ||
       p.nodes.size()!=p.tissues.size()) return;
    const auto& h=habit[int(p.species)];
    for(const auto& l:p.leaves){
        if(l.shape!=h.source || !l.alive || l.abscised || l.health<0.55 ||
           l.node<0 || size_t(l.node)>=p.nodes.size() || l.firstCell>=p.cells.size()) continue;
        const auto& c=p.cells[l.firstCell];
        const auto& t=p.tissues[l.node];
        if(!c.alive || c.age<h.ripeDays*day || p.nodes[l.node].broken || t.waterCapKg<=0 ||
           t.waterKg<=0 || t.biomassKg<=0.4*t.waterCapKg || t.sugarKg<=0) continue;
        auto key=mix(event^p.seed^mix(uint32_t(l.node)+1));
        out.add({index,uint32_t(l.node),UINT32_MAX,key,p.species,
                 unit(l.health*l.turgor*(1-l.saltBurn))});
    }
}

void fallen(Sources& out,const FoliageSystem& f,uint32_t event){
    for(uint32_t j=0;j<f.detached.size();++j){
        const auto& d=f.detached[j];
        if(d.held || d.stowed || d.inWater || !d.resting || d.stillTime<15 || d.ageS<15 ||
           d.spoilage>=0.5 || d.plant>=f.plants.size() || d.dryFoodKg<=0 || d.waterKg<=0) continue;
        const auto& p=f.plants[d.plant];
        if(d.node>=p.nodes.size() || d.leaf>=p.leaves.size() || p.nodes[d.node].separated()) continue;
        const auto& l=p.leaves[d.leaf];
        if(!l.abscised || l.node!=int(d.node) || uint8_t(l.shape)!=d.shape) continue;
        // Resolve transported items from the organ, since a loose rig has
        // no parent species. A partly eaten coconut has lost its embryo.
        Species species;
        if(l.shape==LeafShape::CoconutCluster){
            if(!(d.originalMassKg>0 && d.originalMassKg==d.massKg)) continue;
            species=Species::CoconutPalm;
        } else if(l.shape==LeafShape::SeedHead) species=Species::DuneGrass;
        else if(l.shape==LeafShape::SedgeSpike) species=Species::RiverSedge;
        else if(l.shape==LeafShape::PineCone) species=Species::CoastalPine;
        else continue;
        auto key=mix(event^p.seed^mix(d.node+1)^0xf1bbcdcbU);
        double salt=1000*d.saltKg/d.waterKg;
        double vigor=(1-2*d.spoilage)*(1-rise(2,habit[int(species)].saltLimit,salt));
        if(vigor>0) out.add({d.plant,d.node,j,key,species,vigor});
    }
}

rd::Vec3 landing(const FoliageSystem& f,const FoliageWeather& e,const Source& from){
    if(from.item!=UINT32_MAX){
        const auto& d=f.detached[from.item];
        return {d.pos[0],d.pos[1],d.pos[2]};
    }
    const auto& p=f.plants[from.plant];
    const auto& n=p.nodes[from.node];
    const auto& h=habit[int(from.species)];
    auto q=n.worldQuat;
    double along=from.species==Species::CoastalPine?0.35:0.68;
    rd::Vec3 pos=rd::Vec3{n.worldPos[0],n.worldPos[1],n.worldPos[2]}+
                 rd::Quat(q[3],q[0],q[1],q[2]).rotate({0,along*n.length,0});
    // Solve the vertical quadratic-drag fall to the source bed. Horizontal
    // velocity relaxes from the release kick toward the local wind.
    double height=std::clamp(pos.y-p.y,0.01,64.);
    double tau=h.terminal/e.gravity;
    double u=height/(tau*h.terminal);
    double flight=tau*(u+std::log1p(std::sqrt(-std::expm1(-2*u))));
    double initial=-tau*std::expm1(-flight/tau);
    double az=2*rd::kPi*draw(from.key+1);
    double kick=h.openingSpeed*std::sqrt(draw(from.key+2));
    double wind=e.windSpeed*std::pow(std::max(0.05,height/10),0.14);
    rd::Vec3 air{std::sin(e.windDirRad),0,std::cos(e.windDirRad)};
    return pos+air*(wind*(flight-initial))+rd::Vec3{std::sin(az),0,std::cos(az)}*(initial*kick);
}

// Transfer matter only after the complete one-day embryo and its site
// have been validated. The donor retains its husk and its stable node ID.
bool transfer(FoliageSystem& f,const Source& from,const Plant& seed){
    double water=seed.waterKg,dry=seed.biomassKg,sugar=seed.sugarKg;
    if(!(water>0 && dry>0 && sugar>0)) return false;
    if(from.item!=UINT32_MAX){
        auto& d=f.detached[from.item];
        if(!(d.dryFoodKg>=dry && d.waterKg>=water+d.saltKg && d.massKg>dry+water+1e-6))
            return false;
        double left=d.massKg-(dry+water);
        double scale=std::cbrt(left/d.massKg);
        if(!(d.radius*scale>=0.001)) return false;
        d.massKg=left;
        d.dryFoodKg-=dry;
        d.waterKg-=water;
        d.radius*=scale;
        d.dragArea*=scale*scale;
        return true;
    }
    auto& p=f.plants[from.plant];
    auto& t=p.tissues[from.node];
    auto& n=p.nodes[from.node];
    if(!(t.biomassKg>=dry+0.4*t.waterCapKg && t.waterKg>=water && t.sugarKg>=sugar &&
         p.biomassKg>dry && p.waterKg>=water && p.sugarKg>=sugar)) return false;
    t.biomassKg-=dry; t.waterKg-=water; t.sugarKg-=sugar;
    n.massKg=t.biomassKg+t.waterKg;
    p.biomassKg-=dry; p.waterKg-=water; p.sugarKg-=sugar;
    p.carbonKg=p.sugarKg;
    p.leaves[n.leafIndex].carbon=t.sugarKg;
    for(uint32_t k=0;k<n.cellCount;++k){
        auto& c=p.cells[n.firstCell+k];
        c.carbon=t.sugarKg*c.sugarShare;
        c.water=unit(t.waterKg/t.waterCapKg);
    }
    p.exchange.shedWaterKg+=water;
    p.exchange.shedCarbonKg+=0.45*dry+sugar;
    return true;
}
} // namespace

void clearCanopyLight(FoliageSystem& f){
    for(auto& p:f.plants){
        p.stand.transmission=1;
        p.stand.gradientX=p.stand.gradientZ=0;
    }
}

void advanceCanopy(FoliageSystem& f,const FoliageWeather& e,double seconds){
    if(!(seconds>0 && seconds<1e12) || !std::isfinite(e.sunElevationRad+e.sunAzimuthRad+
       e.sunIntensity+e.cloudCover) || f.plants.size()>18432) return;
    const double elapsed=seconds/year;
    for(auto& p:f.plants) if(p.dead && biological(p) && p.fallAngle==0 && p.species<=Species::RiverSedge){
        p.stand.deadYears=std::min(habit[int(p.species)].retention,p.stand.deadYears+elapsed);
    }
    // Night is not evidence of crowding. Remember the last daylight field.
    const CanopyForcing sun(e);
    if(sun.elevation<.04 || e.sunIntensity<=0) return;
    const CrownField sky(f,0,0,1),beam(f,sun.sx,sun.sz,std::max(.15,sun.elevation));
    for(uint32_t i=0;i<f.plants.size();++i){
        auto& p=f.plants[i];
        if(!biological(p) || p.dead || p.fallAngle>0 || p.species>Species::RiverSedge) continue;
        auto& state=p.stand;
        double arm=.65*std::sqrt(CanopyExposure::crownRadius2(p));
        auto skyLight=sky.light(p,i,arm),light=beam.light(p,i,arm);
        for(size_t k=0;k<light.size();++k)
            light[k]=std::lerp(light[k],skyLight[k],sun.diffuse);
        // A first-order irradiance field follows lateral competition while
        // the deforming leaves still integrate their own canopy internally.
        double mean=.4*light[0]+.15*(light[1]+light[2]+light[3]+light[4]);
        state.transmission=float(unit(mean));
        state.gradientX=float((light[1]-light[2])/(2*arm));
        state.gradientZ=float((light[3]-light[4])/(2*arm));
        if(state.suppression>=1) continue;
        const auto& h=habit[int(p.species)];
        double loss=(1-rise(0,h.light,mean))/h.patience;
        double recovery=rise(h.light,1.7*h.light,mean)*2;
        state.suppression=unit(state.suppression+elapsed*(loss-recovery));
    }
}

SeedSite sampleSeedSite(const FoliageSystem& f,const FoliageWeather& e,const SeedHabitat& map,
                        Species species,double x,double z,const SuccessionLimits& limits){
    SeedSite site;
    const bool sedge=species==Species::RiverSedge;
    if(species>Species::RiverSedge || !(std::abs(x)<1e5 && std::abs(z)<1e5) ||
       !(e.sunElevationRad>0 && e.sunIntensity>0 && limits.spacingScale>0) ||
       !soil(site,map,e,x,z,sedge)) return site;
    const auto& h=habit[int(species)];
    const CanopyForcing forcing(e);
    const double light=std::min(2.,e.sunIntensity)*forcing.elevation*(1-0.58*unit(e.cloudCover));
    if(!(light>0.01 && site.moisture>0.12 && site.salinity<h.saltLimit)) return site;
    CanopyExposure exposure;
    double roots=0;
    for(const auto& p:f.plants){
        double dx=x-p.x,dz=z-p.z,r2=dx*dx+dz*dz;
        if(p.construction && r2<sq(1.35)) return site;
        if(!biological(p) || p.species>Species::RiverSedge) continue;
        if(p.dead || p.fallAngle>0){ if(r2<sq(0.15)) return site; continue; }
        double spacing=0.5*(h.spacing+habit[int(p.species)].spacing)*limits.spacingScale;
        if(r2<sq(spacing)) return site;
        if(r2<16 && ++site.neighbors>=limits.maxNeighbors) return site;

        // Root competition is independent of the direction of sunlight.
        const double R2=CanopyExposure::crownRadius2(p);
        double root2=std::max(R2,0.5*p.rootArea);
        if(r2<8*root2) roots+=p.rootArea/(rd::kPi*root2)*std::exp(-r2/root2);
        exposure.add(forcing,p,dx,dz,r2,R2,site.bed);
    }
    site.transmission=exposure.transmission(forcing);
    site.sunlight=light*site.transmission;
    site.shelter=exposure.shelter();
    site.competition=roots/(1+roots);
    double wind=e.windSpeed*(1-site.shelter);
    double temperature=rise(h.coldC,h.coldC+10,site.temperatureC)*(1-rise(32,44,site.temperatureC));
    // An emerged adult can ventilate inundated roots. A cotyledon
    // still needs enough light and air to reach the water surface.
    double moisture=sedge ? rise(.48,.86,site.moisture)*(1-rise(.01,.065,site.depth))
                          : rise(0.12,0.55,site.moisture)*(1-rise(0.002,0.015,site.depth));
    double salt=1-rise(0.12*h.saltLimit,h.saltLimit,site.salinity);
    double sun=rise(.16*h.light,1.25*h.light,site.sunlight);
    site.fitness=temperature*moisture*salt*sun*(1-site.competition)/(1+sq(wind/11));
    return site;
}

namespace {
std::optional<Seedling> tryRecruit(FoliageSystem& f,const FoliageWeather& e,
                               const SeedHabitat& map,const SuccessionLimits& limits,
                               uint32_t* replacement){
    if(!limits.intervalTicks || !f.plantTick || f.plantTick%limits.intervalTicks ||
       !limits.maxPlants || !limits.maxJuveniles || !limits.maxNeighbors || f.plants.size()>18432 ||
       !(e.sunElevationRad>0 && e.sunIntensity>0 && e.gravity>0 && e.gravity<100 &&
         e.windSpeed>=0 && e.windSpeed<1000 && std::isfinite(e.windDirRad))) return {};
    const uint32_t event=mix(uint32_t(f.plantTick)^mix(uint32_t(f.plantTick>>32)));
    Sources sources;
    std::vector<uint32_t> gaps;
    uint32_t plants=0,juveniles=0;
    for(uint32_t i=0;i<f.plants.size();++i){
        const auto& p=f.plants[i];
        if(!biological(p)) continue;
        if(++plants>limits.maxPlants) return {};
        if(replacement && vacant(p)) gaps.push_back(i);
        if(!p.dead && p.ageS<30*day && ++juveniles>=limits.maxJuveniles) return {};
        standing(sources,p,i,event);
    }
    bool full=plants>=limits.maxPlants || f.plants.size()==18432;
    if(!gaps.empty()){
        std::vector<bool> owned(f.plants.size());
        for(const auto& b:f.branches) if(b.plant<owned.size()) owned[b.plant]=true;
        for(const auto& d:f.detached) if(d.plant<owned.size()) owned[d.plant]=true;
        std::erase_if(gaps,[&](uint32_t i){return owned[i];});
    }
    if(full && gaps.empty()) return {};
    fallen(sources,f,event);
    // Draw in ticket order to avoid permanently favoring the first plant.
    std::sort(sources.slots.begin(),sources.slots.begin()+sources.size,
              [](auto& a,auto& b){return a.key<b.key;});
    for(size_t i=0;i<sources.size;++i){
        const auto& source=sources.slots[i];
        auto pos=landing(f,e,source);
        // The biological cap can reopen only at a local gap. A clearing
        // on one side of the map cannot pay for growth on the other side.
        double nearest=16;
        uint32_t gap=UINT32_MAX;
        for(auto index:gaps){
            const auto& old=f.plants[index];
            double d2=sq(pos.x-old.x)+sq(pos.z-old.z);
            if(d2<nearest){nearest=d2;gap=index;}
        }
        if(full && gap==UINT32_MAX) continue;
        auto site=sampleSeedSite(f,e,map,source.species,pos.x,pos.z,limits);
        if(!(site.fitness>0)) continue;
        if(source.item!=UINT32_MAX){
            auto& d=f.detached[source.item];
            if(std::abs(pos.y-site.bed-d.radius)>0.025) continue;
        }
        // Rates model a compressed developmental clock. Integrate the
        // hazard over the actual number of elapsed 20 Hz plant ticks.
        double seconds=0.05*limits.intervalTicks;
        double interval=source.item==UINT32_MAX?240.:80.;
        double chance=-std::expm1(-seconds*site.fitness*source.vigor/interval);
        if(!(draw(source.key+3)<chance)) continue;
        uint32_t seed=mix(source.key+4);
        if(!seed || std::any_of(f.plants.begin(),f.plants.end(),[seed](const auto& p){
            return p.seed==seed || (p.stand.replacements && p.stand.originSeed==seed);
        })) continue;
        Seedling recruit;
        recruit.source=source.plant;
        recruit.node=source.node;
        recruit.item=source.item;
        recruit.site=site;
        PlantPlacement at{source.species,pos.x,site.bed,pos.z,2*rd::kPi*draw(source.key+5),seed,1};
        FoliageWeather germination=e;
        germination.sunIntensity=0.75; // a cotyledon even under peak noon irradiance
        germination.soilMoisture=site.moisture;
        germination.airTempC=site.temperatureC;
        if(!initPlant(recruit.plant,at,germination)) continue;
        recruit.plant.soilMoistureLocal=site.moisture;
        if(!transfer(f,source,recruit.plant)) continue;
        if(replacement) *replacement=gap;
        return recruit;
    }
    return {};
}
} // namespace

std::optional<Seedling> requestSeedling(FoliageSystem& f,const FoliageWeather& e,
                                        const SeedHabitat& map,const SuccessionLimits& limits){
    return tryRecruit(f,e,map,limits,nullptr);
}

std::optional<Establishment> stepSuccession(FoliageSystem& f,const FoliageWeather& e,
                                            const SeedHabitat& map,double growth,
                                            const SuccessionLimits& limits){
    if(!limits.intervalTicks || !f.plantTick || f.plantTick%limits.intervalTicks ||
       !(growth>0 && growth<=5000)) return {};
    advanceCanopy(f,e,.05*limits.intervalTicks*growth);
    uint32_t gap=UINT32_MAX;
    auto seed=tryRecruit(f,e,map,limits,&gap);
    if(!seed) return {};
    auto& state=seed->plant.stand;
    state.transmission=float(seed->site.transmission);
    if(gap==UINT32_MAX){
        auto slot=insertPlant(f,std::move(seed->plant));
        return Establishment{slot,false,seed->site};
    }
    auto& old=f.plants[gap];
    const auto& history=old.stand;
    state.litterCarbonKg=history.litterCarbonKg+.45*old.biomassKg+old.sugarKg;
    state.litterWaterKg=history.litterWaterKg+old.waterKg;
    // A promoted tree must stay absent from the distant draw after reload,
    // even if its former slot changes species and position several times.
    state.originSeed=history.replacements?history.originSeed:old.seed;
    state.originSpecies=history.replacements?history.originSpecies:old.species;
    state.originX=history.replacements?history.originX:old.x;
    state.originZ=history.replacements?history.originZ:old.z;
    state.replacements=history.replacements+1;
    old=std::move(seed->plant);
    if(gap<f.work.size()) f.work[gap]={};
    ++f.structureVersion;
    return Establishment{gap,true,seed->site};
}

size_t insertPlant(FoliageSystem& f,Plant&& p){
    auto it=std::find_if(f.plants.begin(),f.plants.end(),[](const Plant& q){return q.construction || q.looseOrgan;});
    const size_t slot=it-f.plants.begin();
    // A transported item can lack a source in this region. Advancing
    // UINT32_MAX would spuriously attach it to the first plant.
    auto shift=[&](uint32_t& index){ if(index!=UINT32_MAX && index>=slot) ++index; };
    for(auto& item:f.detached) shift(item.plant);
    for(auto& branch:f.branches) shift(branch.plant);
    for(auto& crab:f.crabs) shift(crab.rig);
    for(auto& bird:f.shorebirds) shift(bird.rig);
    if(slot<f.work.size()) f.work.insert(f.work.begin()+slot,FoliageSystem::PlantWork{});
    f.plants.insert(it,std::move(p));
    ++f.structureVersion;
    return slot;
}

} // namespace tl::phys::fol
