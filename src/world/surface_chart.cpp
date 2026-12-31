#include "world/surface_chart.h"
#include "world/surface_relief.h"
#include "world/surface_river.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <set>

namespace tl {
namespace {
using phys::wgs84::deg;

// Project onto the two strongest tangents of the current cube face.
// Split large Earth-fixed coordinates into integer 128 m offsets and
// small floats so the sediment shader can resolve individual grains.
void materialFrame(PlanetSite& site,const SurfaceFrame& frame,int64_t region){
    const auto f=phys::localFrameAt(frame.origin.latDeg,frame.origin.lonDeg);
    const double a=frame.zBearingDeg*deg;
    const auto x=f.east*std::cos(a)-f.north*std::sin(a);
    const auto z=f.east*std::sin(a)+f.north*std::cos(a);
    const int face=int((region-surfaceRegionTag)/surfaceFaceSize);
    const double sign=face%2 ? -1. : 1.;
    auto u=[&](phys::Vec3 v){ return face<2 ? -sign*v.z : face<4 ? v.x : sign*v.x; };
    auto v=[&](phys::Vec3 p){ return face>=2 && face<4 ? -sign*p.z : p.y; };
    site.basis={float(u(x)),float(u(z)),float(v(x)),float(v(z))};
    const double ox=u(f.originEcef),oz=v(f.originEcef);
    constexpr double span=World::sectorWidth;
    site.tileX=int32_t(std::round(ox/span));
    site.tileZ=int32_t(std::round(oz/span));
    site.offset={float(ox-span*site.tileX),float(oz-span*site.tileZ),
                 float(std::remainder(ox,8192.)),float(std::remainder(oz,8192.))};
}

void sampleShore(World& w) {
    // This legacy 1D projection only guides the scattering of beach debris.
    // The water surface and habitat sampler use the entire 2D elevation field.
    w.shoreSamples.resize(World::HM+1);
    for(int i=0;i<World::HM;++i){
        float last=w.heights[i];
        float nearest=last>0 ? World::HM_MIN : -World::HM_MIN;
        for(int j=1;j<World::HM;++j){
            float next=w.heights[j*World::HM+i];
            if((next>0)!=(last>0)){
                const float z=World::HM_MIN+j-0.5f+last/(last-next);
                if(std::abs(z)<std::abs(nearest)) nearest=z;
            }
            last=next;
        }
        w.shoreSamples[i]=nearest;
    }
    w.shoreSamples.back()=w.shoreSamples[World::HM-1];
}

void scatterRocks(World& w,const SurfaceFrame& frame) {
    // Place clusters in their own canonical chart. Adjacent views must
    // agree on the mineral seed, shape, orientation and geographic centre.
    std::set<int64_t> nearby;
    for(int j=-8;j<=8;++j) for(int i=-8;i<=8;++i){
        SurfaceFrame point;
        if(surfaceMove(frame,{i*22.,j*22.},point)) nearby.insert(surfaceRegion(point.origin));
    }
    std::vector<Boulder> candidates;
    for(auto key:nearby){
        SurfaceFrame home;
        if(!surfaceFrame(key,home)) continue;
        RNG rng(phys::hash3i(key,0,0,w.seed));
        for(int i=0;i<3;++i){
            SurfaceLocal p{rng.range(-21,21),rng.range(-21,21)};
            float r=i==0 ? rng.range(0.37f,2.15f) : rng.range(0.08f,0.65f);
            float ry=r*rng.range(0.38f,0.88f);
            float rz=r*rng.range(0.58f,1.29f);
            double a=rng.range(-180,180);
            uint32_t seed=rng.u32()&0xFFFFFFu;
            if(!surfaceRebase(home,frame,p,a) || std::hypot(p.x,p.z)>145) continue;
            float x=float(p.x),z=float(p.z);
            if(w.heightAt(x,z)<-36) continue;
            candidates.push_back({x,z,r,ry,rz,float(a*deg),seed,r>0.7f ? 4 : 3});
        }
    }
    auto distance=[](const Boulder& b){return b.x*b.x+b.z*b.z;};
    std::stable_sort(candidates.begin(),candidates.end(),[&](const Boulder& a,const Boulder& b){
        return distance(a)<distance(b);
    });
    w.boulders.clear();
    for(const auto& b:candidates){
        if(w.boulders.size()==64) break;
        w.boulders.push_back(b);
    }
}

bool projectArrival(SurfaceLocal local,double yaw,const SurfaceFrame& arrival,SurfaceTransfer& out) {
    const int64_t id=surfaceRegion(arrival.origin);
    SurfaceFrame frame;
    SurfaceLocal endpoint{};
    double nextYaw=yaw;
    if(!surfaceFrame(id,frame) || !surfaceRebase(arrival,frame,endpoint,nextYaw)) return false;
    out={id,local,endpoint,nextYaw,std::remainder(nextYaw-yaw,360.)};
    return true;
}
} // namespace

void SurfaceTransfer::rotate(double& x,double& z) const {
    const double a=turnDeg*deg,c=std::cos(a),s=std::sin(a);
    const double before=x;
    x=c*x-s*z;
    z=s*before+c*z;
}
void SurfaceTransfer::move(double& x,double& z) const {
    x-=from.x; z-=from.z;
    rotate(x,z);
    x+=to.x; z+=to.z;
}

bool surfaceCrossing(const World& world,SurfaceLocal local,double yaw,SurfaceTransfer& transfer,
                     double hysteresisM) {
    if(!(hysteresisM>=0 && hysteresisM<=2)) return false;
    SurfaceFrame frame,eye;
    if(!world.chartFrame(frame) || !surfaceMove(frame,local,eye) ||
       surfaceRegion(eye.origin)==world.planetSector) return false;
    // Require a short distance over the boundary to avoid oscillation under
    // single precision camera motion, even on a corner of three cube faces.
    if(hysteresisM>0){
        const double distance=std::hypot(local.x,local.z);
        if(!(distance>hysteresisM)) return false;
        const double s=1-hysteresisM/distance;
        SurfaceFrame prior;
        if(!surfaceMove(frame,{local.x*s,local.z*s},prior) ||
           surfaceRegion(prior.origin)==world.planetSector) return false;
    }
    return projectArrival(local,yaw,eye,transfer);
}

bool surfaceJourney(const World& world,SurfaceLocal local,double yaw,
                    const phys::GeoPoint& destination,SurfaceTransfer& transfer) {
    SurfaceFrame frame,eye,arrival;
    return world.chartFrame(frame) && surfaceMove(frame,local,eye) &&
           surfaceInterpolate(eye,destination,1,arrival) && projectArrival(local,yaw,arrival,transfer);
}

bool buildSurfaceChart(World& world,const phys::PlanetTerrain& planet,int64_t region) {
    SurfaceFrame frame;
    if(!surfaceFrame(region,frame)) return false;
    const double first=World::HM_MIN+0.5;
    auto rivers=std::make_shared<SurfaceRivers>();
    std::vector<float> heights;
    if(!surfaceRelief(planet,world.seed,frame,first,first,World::HM,World::HM,heights) ||
       !rivers->build(planet,frame) ||
       !rivers->carve(first,first,World::HM,World::HM,heights)) return false;
    world.heights.swap(heights);
    world.planetSector=region;
    auto& site=world.site;
    site={};
    if(!rivers->empty()) site.courses=std::move(rivers);
    site.coastLat=frame.origin.latDeg;
    site.coastLon=frame.origin.lonDeg;
    auto centre=phys::geodeticToUnit(site.coastLat,site.coastLon);
    auto climate=planet.climateSummary(centre);
    auto soil=planet.soilAt(centre);
    site.annualTempC=climate.annualTempK-273.15;
    site.annualRainM=climate.annualPrecipM;
    site.biome=phys::biomeName(climate.biome);
    site.soil=phys::soilTextureName(soil.texture);
    site.gravity=phys::gravitySomiglianaMps2(site.coastLat,std::max(0.,climate.elevationM));
    site.convergencePerMyr=planet.tectonicState(centre).convergencePerMyr;
    site.sandFraction=soil.sandFrac;
    site.aridity=climate.aridityIndex;
    materialFrame(site,frame,region);
    sampleShore(world);
    scatterRocks(world,frame);
    world.finishTerrain();
    // A new visit starts at the exact coordinate, not the containing tile's
    // centre. Other regions still offer local orbit and surface presets.
    SurfaceLocal start{};
    phys::GeoPoint point{world.latitude,world.longitude};
    if(surfaceRegion(point)==region) surfaceLocal(frame,point,start);
    for(int k=0;k<int(world.presets.size());++k){
        auto& c=world.presets[k];
        if(k==0){
            c.x=float(start.x); c.z=float(start.z);
            c.name=site.biome;
        }else c.name=k==1?"Low traverse":k==2?"Ground detail":"Surface overview";
        const float h=world.heightAt(c.x,c.z);
        float floor=std::max({h,world.rockTopAt(c.x,c.z),0.0f});
        if(world.rivers() && h>0){
            auto channel=world.rivers()->sample(c.x,c.z);
            if(channel.depthM>0) floor=std::max(floor,float(channel.stageM));
        }
        c.eyeHeight+=floor-h+(k==3?35.0f:0.0f);
        c.pitchDeg=k==3?-29.0f:c.pitchDeg;
    }
    std::fprintf(stderr,"[surface] region=%lld centre=(%.10f, %.10f) z_bearing=%.7f biome=%s soil=%s "
                 "ground=%.3f m gravity=%.6f m/s2\n",(long long)region,site.coastLat,site.coastLon,
                 frame.zBearingDeg,site.biome.c_str(),site.soil.c_str(),world.heightAt(0,0),site.gravity);
    return true;
}
} // namespace tl
