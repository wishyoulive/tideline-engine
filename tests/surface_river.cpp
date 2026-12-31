#include "world/surface_river.h"
#include "world/surface_relief.h"
#include "world/drainage.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl;
using namespace tl::phys;
#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"FAIL surface_river.cpp line %d: %s\n",__LINE__,#condition); \
    std::exit(1); } } while(false)

namespace {
constexpr uint32_t seed=1337;
constexpr double bad=std::numeric_limits<double>::quiet_NaN();
constexpr GeoPoint creek{27.51408573480,-27.49557583849};
constexpr GeoPoint valley{-30.64215460561,-33.13556135380};
constexpr GeoPoint dateline{-29.6414399033,-180};
int crossSections=0,overlaps=0;
double maxDepthError=0,maxAngleError=0;

void ingredients(const PlanetTerrain& planet) {
    SurfaceRivers rivers;
    CHECK(rivers.empty());
    std::vector<float> raw{33};
    CHECK(!rivers.carve(0,0,1,1,raw));
    CHECK(rivers.build(planet,{creek,37}));
    auto sample=rivers.sample(0,0);
    CHECK(sample.cell==197 && sample.depthM>1 && sample.widthM>23 && sample.widthM<26);
    CHECK(sample.velocityMps>0.5 && sample.stageM>20 && sample.stageM<21);
    CHECK(!rivers.build(planet,{creek,bad}));
    CHECK(!rivers.build(planet,{{91,0}}));
    CHECK(!rivers.build(planet,{{0,181}}));
    CHECK(!rivers.build(planet,{valley},2049));
    CHECK(!rivers.build(planet,{valley},0));
    CHECK(!rivers.build(planet,{valley},bad));
    CHECK(rivers.sample(0,0).depthM==sample.depthM);
    CHECK(rivers.sample(0,bad).cell<0 && rivers.sample(513,0).cell<0);
    CHECK(!rivers.carve(0,0,2,2,raw));
    CHECK(!rivers.carve(bad,0,1,1,raw));
    CHECK(!rivers.carve(512.5,0,1,1,raw));
    CHECK(!rivers.carve(0,0,0,0,raw));
    CHECK(raw[0]==33);
    raw.push_back(float(bad));
    CHECK(!rivers.carve(0,0,2,1,raw) && raw[0]==33);
    CHECK(rivers.build(planet,{{0,0}}) && rivers.empty());
    CHECK(rivers.sample(0,0).cell<0);
}

void sections(const PlanetTerrain& planet,SurfaceFrame f) {
    SurfaceRivers rivers;
    CHECK(rivers.build(planet,f));
    CHECK(rivers.strips().size()==1);
    const auto& strip=rivers.strips().front();
    auto graph=planetDrainage(planet);
    const auto& cell=graph->cells().at(strip.cell);
    CHECK(strip.receiver==cell.receiver && strip.order==cell.order);
    CHECK(strip.dischargeM3s==cell.dischargeM3s && strip.lengthM<=cell.lengthM);
    int count=0;
    for(size_t k=1;k<strip.points.size();++k) {
        const auto& a=strip.points[k-1];
        const auto& b=strip.points[k];
        CHECK(a.stationM<b.stationM && a.stageM>=b.stageM && b.stageM>=0);
        CHECK((b.x-a.x)*a.dirX+(b.z-a.z)*a.dirZ>0);
        CHECK(std::abs(std::hypot(a.dirX,a.dirZ)-1)<1e-12);
        if(a.stationM<0 || b.stationM>strip.lengthM) continue;
        CHECK(std::abs(a.widthM*a.depthM*a.velocityMps*(2./3.)/strip.dischargeM3s-1)<1e-12);
        for(double t:{0.,0.371}) {
            auto point=[&](double u){
                auto p=a.edge(u),q=b.edge(u);
                return SurfaceLocal{std::lerp(p.x,q.x,t),std::lerp(p.z,q.z,t)};
            };
            auto within=[](SurfaceLocal p){return std::abs(p.x)<511 && std::abs(p.z)<511;};
            if(!within(point(-1)) || !within(point(1))) continue;
            // Simpson integration is exact for a skewed parabola. Include
            // inter-station samples and both banks from the mesh itself.
            double sum=0;
            auto centre=point(0);
            auto mid=rivers.sample(centre.x,centre.z);
            CHECK(mid.cell==strip.cell && mid.depthM>0 && mid.velocityMps>0);
            for(int j=0;j<=8;++j) {
                double u=j/4.-1;
                auto p=point(u);
                auto s=rivers.sample(p.x,p.z);
                CHECK(s.cell==strip.cell && std::abs(s.stageM-mid.stageM)<1e-9);
                CHECK(std::abs(s.acrossM-0.5*u*mid.widthM)<1e-8);
                if(j==0 || j==8) CHECK(std::abs(s.bankM)<1e-8 && s.depthM<1e-8);
                else CHECK(s.depthM>0 && s.bankM<0);
                sum+=s.velocityMps*s.depthM*((j==0 || j==8) ? 1 : (j%2 ? 4 : 2));
            }
            CHECK(std::abs(sum*mid.widthM/24/strip.dischargeM3s-1)<1e-9);
            ++count;
        }
    }
    CHECK(count>40);
    crossSections+=count;
}

void overlapsAndCarving(const PlanetTerrain& planet,SurfaceFrame f) {
    SurfaceFrame shifted;
    CHECK(surfaceMove(f,{69.21,-41.75},shifted));
    shifted.zBearingDeg+=73.25;
    shifted.origin.heightM=11500;
    SurfaceRivers a,b;
    CHECK(a.build(planet,f) && b.build(planet,shifted));
    constexpr int n=321;
    std::vector<float> raw;
    CHECK(surfaceRelief(planet,seed,f,-160,-160,n,n,raw));
    auto bed=raw;
    CHECK(a.carve(-160,-160,n,n,bed));
    // Reconstruct the same terrain on an exact crop, including a strip
    // of pre-existing deep water down the middle of the channel.
    std::vector<float> crop(81*81);
    for(int j=0;j<81;++j) for(int i=0;i<81;++i)
        crop[j*81+i]=i==40 ? -125.f : raw[(120+j)*n+120+i];
    CHECK(a.carve(-40,-40,81,81,crop));
    for(int j=0;j<81;++j) for(int i=0;i<81;++i)
        CHECK(crop[j*81+i]==(i==40 ? -125.f : bed[(120+j)*n+120+i]));

    int wet=0;
    for(int j=-160;j<=160;j+=5) for(int i=-160;i<=160;i+=5) {
        size_t k=(160+j)*n+160+i;
        auto s=a.sample(i,j);
        CHECK(std::isfinite(bed[k]));
        if(s.cell<0) continue;
        if(s.depthM>0 && raw[k]>0) {
            CHECK(bed[k]==float(s.stageM-s.depthM));
            ++wet;
        }
        double yaw=std::atan2(s.dirX,-s.dirZ)/wgs84::deg;
        SurfaceLocal p{double(i),double(j)};
        CHECK(surfaceRebase(f,shifted,p,yaw));
        auto q=b.sample(p.x,p.z);
        CHECK(s.cell==q.cell);
        CHECK(std::abs(s.stageM-q.stageM)<1e-4);
        CHECK(std::abs(s.bankM-q.bankM)<0.001);
        double depth=std::abs(s.depthM-q.depthM);
        double angle=std::abs(std::remainder(std::atan2(q.dirX,-q.dirZ)/wgs84::deg-yaw,360.));
        maxDepthError=std::max(maxDepthError,depth);
        maxAngleError=std::max(maxAngleError,angle);
        CHECK(depth<0.0001 && angle<0.0002);
        ++overlaps;
    }
    CHECK(wet>100);
}

void nodes(const PlanetTerrain& planet) {
    auto graph=planetDrainage(planet);
    auto& cells=graph->cells();
    SurfaceRivers rivers;
    for(int cell:{24,30,31}) {
        CHECK(rivers.build(planet,{cells[cell].center,137}));
        CHECK(rivers.strips().size()>=3);
        for(const auto& strip:rivers.strips()) {
            CHECK(strip.cell==cell || strip.receiver==cell);
            auto& p=strip.points;
            auto it=std::find_if(p.begin(),p.end(),[&](const auto& s){
                return s.stationM==(strip.cell==cell ? 0. : strip.lengthM);
            });
            CHECK(it!=p.end() && std::hypot(it->x,it->z)<1e-4);
            CHECK(it->stageM==cells[cell].filledM);
        }
    }
    for(int cell:{19,27,28}) {
        auto mouth=graph->refineMouth(planet,cell);
        CHECK(rivers.build(planet,{mouth.position,13}));
        CHECK(rivers.strips().size()==1);
        auto& strip=rivers.strips().front();
        CHECK(strip.cell==cell && strip.outlet);
        const auto& p=strip.points.back();
        CHECK(p.stationM==strip.lengthM && p.stageM==0 && std::hypot(p.x,p.z)<0.02);
        CHECK(rivers.sample(p.x+p.dirX,p.z+p.dirZ).cell<0);
        CHECK(strip.mouthWeight(p.stationM)==1 && strip.mouthWeight(p.stationM-170)==0);
        bool mixing=false;
        for(const auto& q:strip.points) {
            double blend=strip.mouthWeight(q.stationM);
            if(blend<0.01 || blend>0.99) continue;
            auto w=rivers.water(q.x,q.z,-5,-1);
            CHECK(w.depthM>0 && std::abs(w.oceanBlend-blend)<1.e-6);
            CHECK(std::abs(w.stageM-(q.stageM-blend))<1.e-6);
            CHECK(!rivers.water(q.x,q.z,q.stageM+1,-1).depthM);
            CHECK(!rivers.water(q.x,q.z,-1,q.stageM/(1-blend)+2).depthM);
            mixing=true;
        }
        CHECK(mixing);
    }
    CHECK(rivers.build(planet,{cells[5586].center,42}));
    CHECK(rivers.sample(0,0).depthM>0 && cells[5586].center.latDeg<-80);
}

void clipping(const PlanetTerrain& planet) {
    auto graph=planetDrainage(planet);
    const auto& cells=graph->cells();
    // Compare clipped scanlines against independent single-cell requests,
    // including dry gaps, a three-reach junction and near-vertical banks.
    for(auto f:{SurfaceFrame{creek,0},SurfaceFrame{valley,90},
                SurfaceFrame{cells[31].center,0},SurfaceFrame{cells[20].center,119.5}}) {
        SurfaceRivers rivers;
        CHECK(rivers.build(planet,f,160) && !rivers.empty());
        constexpr int nx=231,nz=131;
        constexpr double x0=-112.335,z0=-59.852;
        auto stage=rivers.sample(0,0).stageM;
        std::vector<float> raw(nx*nz);
        for(int j=0;j<nz;++j) for(int i=0;i<nx;++i)
            raw[j*nx+i]=float(stage+0.2*(i%17)-0.7*(j%8));
        auto result=raw;
        CHECK(rivers.carve(x0,z0,nx,nz,result));
        for(int j=0;j<nz;j+=3) for(int i=0;i<nx;i+=3) {
            float h=raw[j*nx+i];
            CHECK(rivers.carve(x0+i,z0+j,1,1,std::span<float>(&h,1)));
            CHECK(h==result[j*nx+i]);
        }
    }
}

} // namespace

int main() {
    PlanetTerrain planet(PlanetParams{.seed=splitmix64(seed),.detailSeed=splitmix64(seed+1ull)});
    ingredients(planet);
    for(auto f:{SurfaceFrame{creek,32},SurfaceFrame{valley,69},SurfaceFrame{dateline,225}}) {
        sections(planet,f);
        overlapsAndCarving(planet,f);
    }
    nodes(planet);
    clipping(planet);
    std::printf("PASS surface rivers, %d discharge sections and %d overlaps, max depth error %.4g m, "
                "max flow angle error %.4g deg\n",crossSections,overlaps,maxDepthError,maxAngleError);
}
