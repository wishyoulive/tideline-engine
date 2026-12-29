#include "world/surface_relief.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl;
using namespace tl::phys;
#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"surface_relief line %d: %s\n",__LINE__,#condition); std::abort(); \
} } while(false)

namespace {
constexpr uint32_t seed=1337;
const SurfaceFrame shore{{0,-173.728953645914},0};
using Heights=std::vector<float>;
Heights grid(const PlanetTerrain& p,SurfaceFrame f,int n,uint32_t s=seed) {
    Heights h;
    CHECK(surfaceRelief(p,s,f,-0.5*(n-1),-0.5*(n-1),n,n,h));
    CHECK(h.size()==size_t(n*n));
    for(float v:h) CHECK(std::isfinite(v));
    return h;
}
double sample(const Heights& h,int n,SurfaceLocal pos) {
    double x=pos.x+0.5*(n-1),z=pos.z+0.5*(n-1);
    CHECK(x>=0 && z>=0 && x<n-1 && z<n-1);
    int i=int(x),j=int(z);
    auto q=&h[j*n+i];
    return std::lerp(std::lerp(q[0],q[1],x-i),std::lerp(q[n],q[n+1],x-i),z-j);
}

void inputs(const PlanetTerrain& planet) {
    Heights h{33,88};
    double bad=std::numeric_limits<double>::quiet_NaN();
    for(auto f:{SurfaceFrame{{92,0},0},SurfaceFrame{{1,181},0},SurfaceFrame{{0,0},bad}})
        CHECK(!surfaceRelief(planet,seed,f,0,0,1,1,h));
    CHECK(!surfaceRelief(planet,seed,shore,0,bad,1,1,h));
    CHECK(!surfaceRelief(planet,seed,shore,0,0,0,1,h));
    CHECK(!surfaceRelief(planet,seed,shore,-1,0,2049,1,h));
    CHECK(!surfaceRelief(planet,seed,shore,0,2048,1,2,h));
    CHECK(h==Heights({33,88}));
    CHECK(surfaceRelief(planet,seed,shore,-2048,2048,2048,1,h));
    CHECK(h.size()==2048 && std::isfinite(h.front()) && std::isfinite(h.back()));
}

void overlap(const PlanetTerrain& planet) {
    double corner=std::atan(1/((1-wgs84::f)*std::sqrt(2.)))/wgs84::deg;
    double edge=45-std::asin(0.02/std::sqrt(2.))/wgs84::deg;
    const SurfaceFrame frames[]={shore,{{45,-136.112468210631},32},{{0,180},57},
        {{90,50},133},{{-90,-176},-9},{{-60,135},20},{{0,edge},0},{{corner,45},45}};
    constexpr int n=193;
    double worst=0,sum=0,point=0,peakSlope=0;
    int count=0;
    for(auto f:frames) {
        auto a=grid(planet,f,n);
        // The same window requested as a small crop at a different eye altitude.
        SurfaceFrame eye=f;
        eye.origin.heightM=7834;
        Heights crop;
        CHECK(surfaceRelief(planet,seed,eye,-53,4,39,31,crop));
        for(int j=0;j<31;++j) for(int i=0;i<39;++i)
            CHECK(crop[j*39+i]==a[(100+j)*n+43+i]);

        SurfaceFrame g;
        CHECK(surfaceMove(f,{31.7,-27.3},g));
        g.zBearingDeg+=34.8;
        auto b=grid(planet,g,n);
        for(int j=-34;j<=34;j+=4) for(int i=-34;i<=34;i+=4) {
            SurfaceLocal loc{double(i),double(j)};
            double yaw=0;
            CHECK(surfaceRebase(f,g,loc,yaw));
            double dh=sample(b,n,loc)-a[(96+j)*n+96+i];
            sum+=dh*dh;
            ++count;
            worst=std::max(worst,std::abs(dh));
        }
        // Compare the continuous reconstruction directly, before interpolation
        // in a second 1 m grid. Include the outermost allowed coordinate.
        for(SurfaceLocal loc: {SurfaceLocal{511.5,-511.5},SurfaceLocal{-2048,2048}}) {
            SurfaceFrame endpoint;
            CHECK(surfaceMove(f,loc,endpoint));
            endpoint.zBearingDeg+=71;
            Heights single;
            CHECK(surfaceRelief(planet,seed,f,loc.x,loc.z,1,1,single));
            point=std::max(point,std::abs(double(single[0])-grid(planet,endpoint,1)[0]));
        }
        for(int j=1;j<n;++j) for(int i=1;i<n;++i) {
            auto p=&a[j*n+i];
            peakSlope=std::max(peakSlope,std::hypot(double(p[0])-p[-1],double(p[0])-p[-n]));
        }
    }
    double rms=std::sqrt(sum/count);
    std::printf("%d rotated overlaps, rms %.6g m, max %.6g m, direct %.6g m, max grade %.6g\n",
                count,rms,worst,point,peakSlope);
    CHECK(rms<0.003 && worst<0.018 && point<=0.0005 && peakSlope<0.8);
    CHECK(grid(planet,{{0,-180},44},91)==grid(planet,{{0,180},44},91));
    CHECK(grid(planet,{{90,0},0},91)==grid(planet,{{90,90},90},91));
    CHECK(grid(planet,{{-90,0},0},91)==grid(planet,{{-90,90},-90},91));
}

void environment(const PlanetTerrain& planet) {
    const SurfaceFrame rain{{0,-15},12},ice{{-60,135},46};
    for(auto f:{rain,ice,SurfaceFrame{{90,0},0},SurfaceFrame{{45,-30},0}}) {
        auto h=grid(planet,f,97);
        auto climate=planet.climateSummary(geodeticToUnit(f.origin.latDeg,f.origin.lonDeg));
        CHECK(std::abs(h[h.size()/2]-climate.elevationM)<16);
        auto mm=std::minmax_element(h.begin(),h.end());
        CHECK(*mm.second-*mm.first>0.2 && *mm.second-*mm.first<50);
        CHECK(h!=grid(planet,f,97,seed+1));
    }
    // Hold the planetary datum fixed while changing the soil or rainfall.
    PlanetParams p=planet.params();
    p.quantileSeaLevel=false;
    p.seaLevelOffsetM=planet.seaLevelRawM();
    auto a=grid(planet,rain,91);
    p.baseSoilDepthM=0.02;
    CHECK(a!=grid(PlanetTerrain(p),rain,91));
    p.baseSoilDepthM=planet.params().baseSoilDepthM;
    p.precipitationScale=0;
    CHECK(a!=grid(PlanetTerrain(p),rain,91));
    p.precipitationScale=1;
    p.seaLevelOffsetM+=100;
    CHECK(std::abs(grid(planet,ice,1)[0]-grid(PlanetTerrain(p),ice,1)[0]-100)<0.1);
}
} // namespace

int main() {
    PlanetTerrain planet(PlanetParams{.seed=splitmix64(seed),.detailSeed=splitmix64(seed+1)});
    inputs(planet);
    overlap(planet);
    environment(planet);
    auto t=std::chrono::steady_clock::now();
    auto h=grid(planet,shore,1024);
    double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t).count();
    auto mm=std::minmax_element(h.begin(),h.end());
    CHECK(*mm.first<-4 && *mm.second>4);
    CHECK(std::abs(sample(h,1024,{0,0}))<0.5);
    CHECK(h==grid(planet,shore,1024));
    std::printf("1024 x 1024 coast %.3f..%.3f m, %.2f ms\n",*mm.first,*mm.second,ms);
}
