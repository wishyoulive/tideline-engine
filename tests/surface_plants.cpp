#include "world/surface_plants.h"
#include "world/surface_relief.h"
#include "world/world.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;
#define CHECK(test) do { if(!(test)){ \
    std::fprintf(stderr,"surface_plants line %d: %s\n",__LINE__,#test); std::abort(); \
} } while(false)
namespace {
constexpr uint32_t seed=1337;
constexpr SurfaceFrame rain{{0,-15},3},forest{{45,-30},82},prairie{{-15,15},35},
    desert{{-25,-45},3},tundra{{-60,-180},5},coast{{0,-173.728953645914},0};
using Plants=std::vector<PlantPlacement>;
using Counts=std::array<size_t,4>;
using Clock=std::chrono::steady_clock;
double millis(Clock::time_point start){
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}
World patch(const PlanetTerrain& planet,SurfaceFrame frame){
    World w;
    w.seed=seed;
    auto climate=planet.climateSummary(geodeticToUnit(frame.origin.latDeg,frame.origin.lonDeg));
    w.site.annualRainM=climate.annualPrecipM;
    w.site.annualTempC=climate.annualTempK-273.15;
    // Crop enough of the normal metre grid to include the competition halo.
    constexpr int n=232,edge=(World::HM-n)/2;
    std::vector<float> h;
    CHECK(surfaceRelief(planet,seed,frame,-0.5*(n-1),-0.5*(n-1),n,n,h));
    w.heights.resize(World::HM*World::HM);
    for(int j=0;j<n;++j)
        std::copy_n(&h[j*n],n,&w.heights[(j+edge)*World::HM+edge]);
    return w;
}
bool equal(const PlantPlacement& a,const PlantPlacement& b){
    return a.seed==b.seed && a.species==b.species && a.x==b.x && a.y==b.y && a.z==b.z &&
        a.yaw==b.yaw && a.ageDays==b.ageDays;
}
void prefix(const Plants& small,const Plants& big){
    CHECK(small.size()<=big.size());
    CHECK(std::equal(small.begin(),small.end(),big.begin(),equal));
}
Counts examine(const World& w,const Plants& plants) {
    Counts counts{};
    std::map<uint32_t,int> unique;
    for(const auto& plant:plants){
        CHECK(plant.seed && ++unique[plant.seed]==1);
        CHECK(plant.ageDays>0 && std::isfinite(plant.yaw));
        CHECK(std::hypot(plant.x,plant.z)<=surfacePlantRadiusM);
        auto ground=w.heightAt(float(plant.x),float(plant.z));
        CHECK(ground>0.08 && plant.y>ground && plant.y<ground+0.031);
        ++counts[int(plant.species)];
    }
    for(size_t i=0;i<plants.size();++i) for(size_t j=0;j<i;++j){
        const auto& a=plants[i]; const auto& b=plants[j];
        const bool crowns=a.species>=Species::CoconutPalm && b.species>=Species::CoconutPalm;
        CHECK(std::hypot(a.x-b.x,a.z-b.z)>=(crowns?3.6:0.35));
    }
    return counts;
}
Counts biome(const PlanetTerrain& planet,SurfaceFrame f,const char* name,double density=1){
    auto w=patch(planet,f);
    FoliageWeather env;
    auto start=Clock::now();
    auto trees=surfacePlants(w,planet,f,density,2048,&env);
    double placement=millis(start);
    auto counts=examine(w,trees);
    start=Clock::now();
    FoliageSystem living;
    living.initialize(trees,env);
    CHECK(living.plants.size()==trees.size());
    size_t nodes=0,cells=0,timber=0;
    for(const auto& p:living.plants){
        CHECK(!p.dead && p.nodes.size()==p.tissues.size());
        CHECK(p.biomassKg>0 && p.leafArea>0 && p.waterKg>0);
        nodes+=p.nodes.size();
        cells+=p.cells.size();
        if(p.species>=Species::CoconutPalm) timber+=p.nodes.size();
    }
    std::printf("%-12s %.2fx %4zu plants (%zu grass %zu shrub %zu palm %zu pine), "
        "%zu cells, %zu nodes (%zu woody), %.2f ms scatter, %.2f ms tissue\n",
        name,density,trees.size(),counts[0],counts[1],counts[2],counts[3],
        cells,nodes,timber,placement,millis(start));
    return counts;
}
void bounds(const PlanetTerrain& p){
    auto w=patch(p,rain);
    FoliageWeather growth;
    growth.windSpeed=7;
    auto normal=surfacePlants(w,p,rain,1,384,&growth);
    auto dense=surfacePlants(w,p,rain,3,4096);
    auto thin=surfacePlants(w,p,rain,0.25,4096);
    CHECK(!thin.empty() && thin.size()<normal.size() && normal.size()<=384 && dense.size()>384);
    CHECK(growth.windSpeed==7 && growth.airTempC>20 && growth.soilMoisture>0.5);
    prefix(thin,normal);
    prefix(normal,dense);
    auto replay=surfacePlants(w,p,rain);
    CHECK(replay.size()==normal.size());
    prefix(replay,normal);
    auto capped=surfacePlants(w,p,rain,3,17);
    CHECK(capped.size()==17);
    prefix(capped,dense);
    auto altitude=rain;
    altitude.origin.heightM=4500;
    prefix(dense,surfacePlants(w,p,altitude,4,4096));
    CHECK(surfacePlants(w,p,rain,-1).empty() && surfacePlants(w,p,rain,1,0).empty());
    CHECK(surfacePlants(w,p,rain,std::numeric_limits<double>::quiet_NaN()).empty());
    CHECK(surfacePlants(w,p,{{-91,0},5}).empty());
    auto centre=normal.front();
    auto& rock=w.rocks.emplace_back();
    rock.centerRad=mk4(float(centre.x),float(centre.y),float(centre.z),0);
    rock.radiiRot=mk4(3,3,3,0);
    for(const auto& a:surfacePlants(w,p,rain)){
        CHECK(a.seed!=centre.seed && std::hypot(a.x-centre.x,a.z-centre.z)>3);
    }
    w.rocks.clear();
    ++w.seed;
    CHECK(!equal(normal[0],surfacePlants(w,p,rain).at(0)));
    w.heights.pop_back();
    CHECK(surfacePlants(w,p,rain).empty());
}
void regions(const PlanetTerrain& planet){
    size_t compared=0,missed=0;
    double maxDistance=0,maxHeight=0,maxYaw=0;
    for(auto point:{rain,forest,coast,tundra,SurfaceFrame{{-50,-45},11}}){
        SurfaceFrame a,b;
        CHECK(surfaceFrame(surfaceRegion(point.origin),a));
        CHECK(surfaceMove(a,{83.,21.},b));
        CHECK(surfaceFrame(surfaceRegion(b.origin),b));
        CHECK(surfaceRegion(a.origin)!=surfaceRegion(b.origin));
        // Add chart rotation to the canonical overlap.
        b.zBearingDeg+=67;
        auto left=surfacePlants(patch(planet,a),planet,a,3,2048);
        auto right=surfacePlants(patch(planet,b),planet,b,3,2048);
        std::map<uint32_t,PlantPlacement> sites;
        for(const auto& v:right) sites[v.seed]=v;
        for(const auto& u:left){
            SurfaceLocal pos{u.x,u.z};
            double yaw=180-u.yaw/wgs84::deg;
            CHECK(surfaceRebase(a,b,pos,yaw));
            if(std::hypot(pos.x,pos.z)>=surfacePlantRadiusM-0.001) continue;
            if(!sites.count(u.seed)){++missed; continue;}
            const auto& v=sites[u.seed];
            CHECK(u.species==v.species && u.ageDays==v.ageDays);
            maxDistance=std::max(maxDistance,std::hypot(v.x-pos.x,v.z-pos.z));
            maxHeight=std::max(maxHeight,std::abs(v.y-u.y));
            maxYaw=std::max(maxYaw,std::abs(std::remainder(180-yaw-v.yaw/wgs84::deg,360.)));
            ++compared;
        }
    }
    std::printf("%zu matching sites, %zu threshold changes, max horizontal %.3g m, bed %.3g m, heading %.3g deg\n",
                compared,missed,maxDistance,maxHeight,maxYaw);
    CHECK(compared>500 && missed*500<compared);
    CHECK(maxDistance<2e-6 && maxHeight<0.02 && maxYaw<1.e-5);
}

void polarGrowth(const PlanetTerrain& initial){
    // The default poles are submerged. Expose the northern shelf, warm
    // its summer and check geographic stability even with living tissue.
    auto options=initial.params();
    options.quantileSeaLevel=false;
    options.seaLevelOffsetM=initial.seaLevelRawM()+initial.elevationM(90,0)-120;
    options.precipitationScale=2;
    options.solarConstantWm2=1450;
    PlanetTerrain planet(options);
    const SurfaceFrame north{{90,0},0},alias{{90,90},90};
    auto a=surfacePlants(patch(planet,north),planet,north);
    auto b=surfacePlants(patch(planet,alias),planet,alias);
    CHECK(a.size()>100 && a.size()==b.size());
    for(size_t i=0;i<a.size();++i){
        auto& p=a[i];
        auto& q=b[i];
        CHECK(p.seed==q.seed && p.species==q.species && p.ageDays==q.ageDays);
        CHECK(std::hypot(p.x-q.x,p.z-q.z)<1.e-6 && std::abs(p.y-q.y)<1.e-5);
        CHECK(std::abs(std::remainder(p.yaw-q.yaw,360*wgs84::deg))<1.e-8);
    }
    options.precipitationScale=0;
    PlanetTerrain dry(options);
    CHECK(surfacePlants(patch(dry,north),dry,north).empty());
}
} // namespace

int main(){
    PlanetTerrain p(PlanetParams{.seed=splitmix64(seed),.detailSeed=splitmix64(seed+1)});
    auto wet=biome(p,rain,"rainforest");
    auto warm=biome(p,prairie,"savanna");
    auto pine=biome(p,forest,"temperate");
    auto cold=biome(p,tundra,"tundra");
    auto dry=biome(p,desert,"desert");
    auto beach=biome(p,coast,"foreshore");
    CHECK(wet[2]>15 && !wet[3] && pine[3]>15 && !pine[2]);
    CHECK(warm[0]>2*warm[2] && cold[0]>0 && !cold[2] && !cold[3]);
    CHECK(dry[0]<wet[0]/2 && !dry[2] && !dry[3] && beach[0]>0);
    CHECK(biome(p,{{90,0},0},"north pole")==Counts{});
    CHECK(biome(p,{{-90,78},18},"south pole")==Counts{});
    biome(p,forest,"thin stand",0.25);
    biome(p,forest,"dense stand",3);
    bounds(p);
    regions(p);
    polarGrowth(p);
    return 0;
}
