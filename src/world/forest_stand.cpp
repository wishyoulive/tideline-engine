#include "world/forest_stand.h"
#include "world/surface_plant_sites.h"
#include <cmath>

namespace tl {
namespace {
using namespace plantSites;

// Probability of a woody recruit in a gap. The extra shell supplies one
// candidate per 16 m² on average, before suitability and crown competition.
// Open ground persists where water, soil depth or summer warmth is limiting.
double recruitTree(const Habitat& s,double h,double grove,double draw,Species& type) {
    double palm=s.palms*(0.85+0.35*s.sand)*ramp(0.27,0.9,h);
    double pine=s.pines*ramp(0.65,1.1,h);
    type=draw*(palm+pine)<palm ? Species::CoconutPalm : Species::CoastalPine;
    double summer=s.summer-0.0065*(h-s.elevation);
    double warmth=ramp(9,13,summer)*(1-ramp(35,45,summer));
    double roots=ramp(0.1,0.8,s.depth)*(0.64+0.36*s.storage);
    double gaps=ramp(-0.56,0.12,grove);
    return s.canopy*warmth*roots*gaps*std::min(1.,palm+pine);
}

double distanceSquared(const ForestTree& tree) { return tree.x*tree.x+tree.z*tree.z; }
} // namespace

std::vector<ForestTree> forestStand(
    const World& world,const phys::PlanetTerrain& planet,const SurfaceFrame& frame,
    std::span<const phys::fol::PlantPlacement> live,double density,
    double radiusM,double cloud,const SurfaceRivers* rivers) {
    if(!std::isfinite(radiusM) || !std::isfinite(cloud)) return {};
    auto sites=plantSites::sample(world,planet,frame,density,rivers,
                                  std::min(radiusM,plantSites::maxRadiusM),live,recruitTree);
    std::vector<ForestTree> result;
    result.reserve(sites.size());
    for(auto& site:sites){
        const auto& p=site.plant;
        bool palm=p.species==phys::fol::Species::CoconutPalm;
        // Fit to the mature internodes and outer leaf tips of initPlant.
        // Age affects early growth. Transient cloud reduces evaporative
        // demand without moving roots or selecting another species.
        double age=std::min(1.,p.ageDays/600);
        double water=std::clamp(site.moisture+0.08*(std::clamp(cloud,0.,1.)-0.16),0.,1.);
        double vigor=(0.90+0.10*age)*(0.92+0.10*site.moisture);
        double h=(palm?8.0:6.13)*vigor*(0.89+0.22*phys::hashToUnit(phys::splitmix64(p.seed)));
        double r=(palm?4.5:2.16)*vigor*(0.83+0.34*phys::hashToUnit(phys::splitmix64(p.seed+1u)));
        result.push_back({p,float(h),float(r),float(water)});
    }
    std::sort(result.begin(),result.end(),[](const ForestTree& a,const ForestTree& b){
        return distanceSquared(a)<distanceSquared(b);
    });
    return result;
}
} // namespace tl
