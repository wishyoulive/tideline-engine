#include "world/forest_stand.h"
#include "physics/engine/tree_form.h"
#include "world/surface_relief.h"
#include "world/surface_river.h"
#include "world/world.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;
#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"forest_stand line %d: %s\n",__LINE__,#condition); \
    std::exit(1); } } while(false)

namespace {
constexpr uint32_t seed=1337;
constexpr double invalid=std::numeric_limits<double>::quiet_NaN();
using Trees=std::vector<ForestTree>;
using Clock=std::chrono::steady_clock;
using Index=std::map<uint32_t,PlantPlacement>;

SurfaceFrame region(GeoPoint p){
    SurfaceFrame f;
    CHECK(surfaceFrame(surfaceRegion(p),f));
    return f;
}

World terrain(const PlanetTerrain& p,const SurfaceFrame& f){
    World w;
    w.seed=seed;
    constexpr double origin=World::HM_MIN+0.5;
    CHECK(surfaceRelief(p,seed,f,origin,origin,World::HM,World::HM,w.heights));
    return w;
}

bool same(const PlantPlacement& a,const PlantPlacement& b) {
    return a.seed==b.seed && a.species==b.species && a.ageDays==b.ageDays &&
           a.x==b.x && a.y==b.y && a.z==b.z && a.yaw==b.yaw;
}

Index census(const Trees& stand,std::span<const PlantPlacement> live){
    Index sites;
    for(auto& a:stand) CHECK(a.seed && sites.emplace(a.seed,a.placement()).second);
    for(auto& a:live) if(a.species==Species::CoconutPalm || a.species==Species::CoastalPine)
        CHECK(sites.emplace(a.seed,a).second);
    return sites;
}

void woodland(const PlanetTerrain& planet,const SurfaceFrame& f,Species species) {
    auto w=terrain(planet,f);
    FoliageWeather env;
    env.sunIntensity=6;
    env.humidity=0.62;
    auto live=surfacePlants(w,planet,f,1,384,&env);
    auto start=Clock::now();
    auto trees=forestStand(w,planet,f,live);
    double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    auto sites=census(trees,live);
    CHECK(trees.size()>7500 && trees.size()<23000 && sites.size()>trees.size());
    size_t near=0,forward=0;
    double last=0,actual=0,predicted=0;
    for(auto& a:trees){
        double d=std::hypot(a.x,a.z);
        CHECK(d>=last && d<=500 && a.species==species);
        last=d;
        double ground=w.heightAt(float(a.x),float(a.z));
        CHECK(ground>0.27 && std::abs(a.y-ground-0.03)<1.e-6);
        CHECK(a.height>4 && a.height<10 && a.radius>1 && a.radius<6);
        CHECK(a.moisture>0 && a.moisture<=1 && std::isfinite(a.yaw));
        double x=a.x+7.91358,z=a.z+24.20288;
        if(std::hypot(x,z)<30 && std::abs(std::remainder(std::atan2(x,-z)/wgs84::deg-51.31,360.))<43.4)
            ++forward;
        if(d>=30) continue;
        auto v=a.placement();
        for(auto& b:live){
            double space=b.species==Species::DuneGrass?0.55:b.species==Species::BeachShrub?1.55:3.6;
            CHECK(std::hypot(a.x-b.x,a.z-b.z)>=space);
        }
        Plant p;
        CHECK(initPlant(p,v,env) && !p.dead && p.height>0 && p.leafArea>0);
        actual+=p.height;
        predicted+=a.height;
        live.push_back(v);
        ++near;
    }
    CHECK(near>15 && near<96 && std::abs(predicted/actual-1)<0.1);
    if(species==Species::CoastalPine) CHECK(forward>=5);
    std::printf("species %d, %zu trees, %zu nearby, %zu in forward view, "
                "mean height %.2f m (grown %.2f), %.2f ms\n",
                int(species),trees.size(),near,forward,predicted/near,actual/near,ms);

    // Promotion removes exactly the returned roots. The original live
    // cohort plus the proxies must match a single unpartitioned query.
    auto cropped=forestStand(w,planet,f,live,1,150,0.95);
    auto all=forestStand(w,planet,f,{},1,150);
    auto unionSites=census(cropped,live);
    CHECK(unionSites.size()==all.size());
    for(auto& a:all) CHECK(same(a,unionSites.at(a.seed)));
    CHECK(cropped.size()+near<trees.size());
    for(size_t i=0;i<cropped.size();++i){
        auto& a=cropped[i];
        auto& b=trees[i+near];
        CHECK(same(a,b) && a.height==b.height && a.radius==b.radius && a.moisture>b.moisture);
    }
    auto sparse=forestStand(w,planet,f,{},0.25,150);
    auto dense=forestStand(w,planet,f,{},3,150);
    CHECK(!sparse.empty() && sparse.size()<all.size() && all.size()<dense.size());
    CHECK(forestStand(w,planet,f,{},0).empty() && forestStand(w,planet,f,{},invalid).empty());
    CHECK(forestStand(w,planet,f,{},1,invalid).empty() && forestStand(w,planet,f,{},1,-1).empty());
    CHECK(forestStand(w,planet,f,{},1,50,invalid).empty());

    if(species==Species::CoconutPalm) return;
    SurfaceFrame g;
    CHECK(surfaceMove(f,{83,21},g));
    g=region(g.origin);
    g.zBearingDeg+=67;
    CHECK(surfaceRegion(g.origin)!=surfaceRegion(f.origin));
    auto other=terrain(planet,g);
    auto active=surfacePlants(other,planet,g);
    auto next=census(forestStand(other,planet,g,active),active);
    size_t common=0,missing=0;
    double maxError=0,maxHeading=0;
    for(auto& [id,a]:sites) {
        SurfaceLocal local{a.x,a.z};
        double yaw=180-a.yaw/wgs84::deg;
        CHECK(surfaceRebase(f,g,local,yaw));
        if(std::hypot(local.x,local.z)>499.999) continue;
        if(!next.count(id)){ ++missing; continue; }
        auto& b=next.at(id);
        CHECK(a.species==b.species && a.ageDays==b.ageDays && std::abs(a.y-b.y)<0.02);
        maxError=std::max(maxError,std::hypot(local.x-b.x,local.z-b.z));
        maxHeading=std::max(maxHeading,std::abs(std::remainder(180-yaw-b.yaw/wgs84::deg,360.)));
        ++common;
    }
    std::printf("adjacent rotated regions: %zu shared trees, %zu missing, %.3g m, %.3g degrees\n",
                common,missing,maxError,maxHeading);
    CHECK(common>10000 && missing==0 && maxError<1e-5 && maxHeading<1e-5);
}

void rejection(const PlanetTerrain& planet) {
    World w;
    w.seed=seed;
    auto f=region({45,-30});
    w.heights.assign(World::HM*World::HM,-1.f);
    CHECK(forestStand(w,planet,f,{}).empty());
    for(int j=0;j<World::HM;++j) for(int i=0;i<World::HM;++i)
        w.heights[j*World::HM+i]=float(i+1);
    CHECK(forestStand(w,planet,f,{},1,70).empty());
    std::fill(w.heights.begin(),w.heights.end(),150.f);
    auto& rock=w.rocks.emplace_back();
    rock.centerRad=mk4(0,150,0,0);
    rock.radiiRot=mk4(8,8,8,0);
    auto stands=forestStand(w,planet,f,{},1,70);
    CHECK(stands.size()>100);
    for(auto& tree:stands) CHECK(std::hypot(tree.x,tree.z)>13);
    w.rocks.clear();
    CHECK(forestStand(w,planet,region({-60,-180}),{}).empty());
    CHECK(forestStand(w,planet,region({-25,-45}),{}).size()<100);
    CHECK(forestStand(w,planet,region({-15,15}),{}).size()<3000);

    auto valley=region({-30.64215460561,-33.13556135380});
    auto bed=terrain(planet,valley);
    SurfaceRivers rivers;
    CHECK(rivers.build(planet,valley) && !rivers.empty());
    CHECK(rivers.carve(-511.5,-511.5,World::HM,World::HM,bed.heights));
    auto wet=[&](const PlantPlacement& a) {
        auto q=rivers.sample(a.x,a.z);
        return q.cell>=0 && q.bankM<0;
    };
    auto raw=surfacePlants(bed,planet,valley,3,2048);
    auto live=surfacePlants(bed,planet,valley,3,2048,nullptr,&rivers);
    CHECK(std::any_of(raw.begin(),raw.end(),wet));
    CHECK(std::any_of(live.begin(),live.end(),wet));
    for(auto& a:live) if(wet(a)) CHECK(a.species==Species::RiverSedge);
    auto trees=forestStand(bed,planet,valley,live,3,500,0.16,&rivers);
    CHECK(!trees.empty() && std::none_of(trees.begin(),trees.end(),wet));
}
} // namespace

int main(){
    for(uint32_t key:{0u,1u,1337u,0x1927db51u,0xffffffffu}){
        auto size=tree::scale(key,600,0);
        CHECK(size.height==.92*(.89+.22*hashToUnit(splitmix64(key))));
        CHECK(size.radius==.92*(.83+.34*hashToUnit(splitmix64(key+1u))));
    }
    PlanetTerrain planet(PlanetParams{.seed=splitmix64(seed),.detailSeed=splitmix64(seed+1)});
    woodland(planet,region({45,-30}),Species::CoastalPine);
    woodland(planet,region({0,-15}),Species::CoconutPalm);
    rejection(planet);
}
