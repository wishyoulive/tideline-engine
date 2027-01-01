// Revisit geodetic cuts from translated and rotated multiresolution windows.
#include "world/earthworks.h"
#include "world/surface_route.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <set>

using namespace tl;
using namespace tl::phys;
#define CHECK(c) do { if(!(c)){ std::fprintf(stderr,"earthworks:%d: %s\n",__LINE__,#c); std::abort(); } } while(false)

namespace {
constexpr unsigned n=Earthworks::side;
constexpr unsigned mid=(n/2)*n+n/2;
using Window=Earthworks::Window;

void levels(const Earthworks& e,SurfaceFrame f,double amount){
    Window a,b;
    CHECK(e.project(f,0,a));
    CHECK(std::abs(a.netVolume()-amount)<1e-8);
    for(unsigned l=1;l<Earthworks::levels;l++){
        CHECK(e.project(f,l,b));
        CHECK(b.pitch==(1<<l));
        CHECK(a.charts==b.charts && b.charts>0);
        CHECK(std::abs(b.netVolume()-amount)<1e-8);
        // Compare each coarse pixel with its four children independently.
        unsigned w=n/a.pitch;
        Earthworks::Cells errors=b.depth;
        for(auto [key,h]:a.depth){
            CHECK(key<w*w);
            errors[(key/w/2)*(w/2)+key%w/2]-=h*.25;
        }
        double total=0;
        for(auto [index,diff]:errors) total+=std::abs(diff);
        CHECK(total*b.pitch*b.pitch<1e-8);
        a=std::move(b);
    }
    CHECK(a.depth.size()==1 && a.depth.begin()->first==0);
}

void crop(){
    const auto id=surfaceRegion({19,-150});
    SurfaceFrame f,g;
    CHECK(surfaceFrame(id,f));
    Earthworks e;
    CHECK(e.change(id,mid,-.25));
    Window w;
    // Centre the west and south boundaries on the stroke.
    CHECK(surfaceMove(f,{512.5,0},g));
    CHECK(e.project(g,0,w) && std::abs(w.netVolume()+.125)<1e-8);
    CHECK(surfaceMove(f,{512.5,512.5},g));
    CHECK(e.project(g,0,w) && std::abs(w.netVolume()+.0625)<1e-8);
    CHECK(surfaceMove(f,{513.5,0},g));
    CHECK(e.project(g,0,w) && w.depth.empty());
    CHECK(surfaceMove(f,{.5,.5},g));
    g.zBearingDeg+=45;
    CHECK(e.project(g,0,w) && w.depth.size()==4);
    for(auto [k,v]:w.depth) CHECK(std::abs(v+.0625)<1e-8);
    // Check handedness using a basis change with known locations.
    f.zBearingDeg+=90;
    CHECK(e.project(f,0,w) && std::abs(w.depth[mid-1]+.25)<1e-8);
    const auto old=w.depth;
    CHECK(!e.project(f,11,w) && !e.project(-1,0,w) && w.depth==old);
    f.origin.latDeg=-91;
    CHECK(!e.project(f,0,w) && w.depth==old);
    CHECK(!e.change(0,mid,1) && !e.change(id,n*n,1) && !e.change(id,0,32001));
    CHECK(!e.change(id,mid,std::numeric_limits<double>::infinity()));
    CHECK(e.change(id,mid,.25) && e.volume.empty());
}

void crossings(){
    std::mt19937_64 random(41);
    // All eight face corners, each pole, Greenwich and the antimeridian.
    for(double s:{1.,-1.}) for(int k=0;k<6;k++){
        double corner=std::atan2(1.,(1-wgs84::e2)*std::sqrt(2.))/wgs84::deg;
        SurfaceFrame f{{k<4 ? s*corner : k==4 ? s*90 : 0.,
                        k<4 ? 45.+90*(k-2) : k==4 ? 77. : s*180},41.15};
        Earthworks e;
        std::set<int> faces;
        for(int angle=0;angle<360;angle+=10){
            SurfaceFrame g;
            CHECK(surfaceTravel(f,angle,177,g));
            auto src=surfaceRegion(g.origin);
            faces.insert(int((src-surfaceRegionTag)/surfaceFaceSize));
            for(int j=0;j<5;++j){
                unsigned key=mid+(random()%157)*n+(random()%129)-78*n-64;
                CHECK(e.change(src,key,(random()%7+1)*(j<2 ? -.015625 : .03125)));
            }
        }
        CHECK(faces.size()==(k<4 ? 3 : 1));
        double amount=e.netVolume();
        levels(e,f,amount);
        // Decades of play on the rest of the globe should neither cost a
        // full scan nor add material to this field.
        Window a,b;
        CHECK(e.project(f,0,a) && a.charts==e.volume.size());
        for(int i=0;i<8000;++i){
            const int64_t key=surfaceRegionTag+(random()%(6*surfaceFaceSize));
            CHECK(e.change(key,random()%(n*n),.25));
        }
        CHECK(e.project(f,0,b) && b.depth==a.depth && b.charts==a.charts);
    }
}

void route(){
    Earthworks e;
    std::mt19937_64 random(13);
    SurfaceFrame f{{-40,179.9999},30};
    auto id=surfaceRegion(f.origin);
    for(int i=0;i<4096;i++){
        unsigned k=mid+(random()%361)*n+(random()%361)-180*n-180;
        CHECK(e.change(id,k,(i%4==0 ? -.25 : .125)));
    }
    auto before=e.volume.at(id);
    Window w;
    CHECK(e.project(id,0,w) && w.depth==before);
    SurfaceFrame step;
    CHECK(surfaceFrame(id,f) && surfaceMove(f,{137.6,-70.4},step));
    step.zBearingDeg-=179.47;
    levels(e,step,e.netVolume());
    // Record edits along a path spanning more than the planet's circumference.
    // Revisit the original survey after crossing longitude and latitude seams.
    for(int j=0;j<6000;j++){
        CHECK(surfaceTravel(step,step.zBearingDeg,13247,step));
        auto key=surfaceRegion(step.origin);
        CHECK(e.change(key,mid,.5));
        CHECK(e.project(key,j%11,w) && w.charts==1 && w.netVolume()==.5);
    }
    CHECK(e.project(id,0,w) && w.depth==before && w.charts==1);
}
} // namespace

int main(){
    crop();
    crossings();
    route();
    std::puts("PASS earthworks: signed volume at 11 resolutions, six faces, polar and dateline cuts, 6000 visits");
}
