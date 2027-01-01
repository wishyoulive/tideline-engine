#include "world/ground_cover.h"
#include "world/surface_river.h"
#include "world/world.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>

using namespace tl;
#define CHECK(x) do { if(!(x)) { std::fprintf(stderr,"ground_cover line %d: %s\n",__LINE__,#x); std::exit(1); } } while(false)

namespace {
using Clock=std::chrono::steady_clock;
using Tile=std::vector<GroundTuft>;
using Census=std::map<float,GroundTuft>;
constexpr int pitch=GroundCoverField::tileSize;
constexpr double deg=phys::wgs84::deg;

World flat(float elevation=8) {
    World w;
    w.heights.assign(World::HM*World::HM,elevation);
    return w;
}

void valid(const World& w,const GroundTuft& g,int i,int j) {
    CHECK(g.x>=i*pitch && g.x<(i+1)*pitch && g.z>=j*pitch && g.z<(j+1)*pitch);
    CHECK(g.y==w.heightAt(g.x,g.z) && g.y>.12f);
    auto normal=w.normalAt(g.x,g.z);
    CHECK(g.nx==normal.x && g.nz==normal.z && normal.y>.91f);
    CHECK(g.height>0 && g.height<.45f && g.width>0 && g.width<.45f);
    CHECK(g.yaw>=0 && g.yaw<6.284f && g.seed>=0 && g.seed<1);
    CHECK(g.kind==0 || g.kind==1 || g.kind==2);
    CHECK(g.moisture>=0 && g.moisture<=1 && g.shade>=0 && g.shade<=1);
    CHECK(w.materialIndexAt(g.x,g.z)<MAT_SANDSTONE);
}

Census census(const GroundCoverField& field,const World& w,SurfaceLocal near={},int radius=2,float density=1) {
    Census result;
    Tile out;
    int x=int(std::floor(near.x/pitch)),z=int(std::floor(near.z/pitch));
    for(int j=z-radius;j<=z+radius;++j) for(int i=x-radius;i<=x+radius;++i) {
        field.tile(w,i,j,out,density);
        for(const auto& g:out) {
            valid(w,g,i,j);
            CHECK(result.emplace(g.seed,g).second);
        }
    }
    return result;
}

void coverage() {
    auto w=flat();
    auto& r=w.rocks.emplace_back();
    r.centerRad=mk4(1,8,2,0);
    r.radiiRot=mk4(1,1,2,1.5);
    auto& clast=w.clasts.emplace_back();
    clast.center={-4,8,-3};
    clast.radius=.3f;
    GroundCoverField f;
    std::array crowns{GroundCrown{7,4,3},GroundCrown{10,5,4}};
    f.reset(w,crowns);
    auto all=census(f,w);
    auto sparse=census(f,w,{},2,.25f);
    CHECK(all.size()>5000 && sparse.size()>.2*all.size() && sparse.size()<.3*all.size());
    for(auto& [id,g]:sparse) CHECK(std::memcmp(&g,&all.at(id),sizeof(g))==0);
    int shade=0;
    for(auto& [id,g]:all) {
        CHECK(std::hypot(g.x-1,g.z-2)>=3.2f && std::hypot(g.x+4,g.z+3)>.3f);
        CHECK(std::hypot(g.x-7,g.z-4)>.25f && std::hypot(g.x-10,g.z-5)>.25f);
        shade+=g.shade>.75f;
    }
    CHECK(shade>20);
    std::reverse(crowns.begin(),crowns.end());
    f.reset(w,crowns);
    auto repeat=census(f,w);
    CHECK(repeat.size()==all.size());
    for(auto& [id,g]:repeat) CHECK(std::memcmp(&g,&all.at(id),sizeof(g))==0);
    Tile t(1);
    for(auto d:{-1.f,0.f,std::numeric_limits<float>::quiet_NaN()}) {
        f.tile(w,0,0,t,d);
        CHECK(t.empty());
    }
    f.tile(w,std::numeric_limits<int>::min(),0,t);
    CHECK(t.empty());
    // Exercise both clamped edges of the cached heightfield apron.
    for(int i=0;i<int(w.heights.size());++i) w.heights[i]=5.f+.006f*(i%13);
    for(int j:{-64,63}) for(int i:{-64,63}) {
        f.tile(w,i,j,t);
        CHECK(!t.empty());
        for(const auto& g:t) valid(w,g,i,j);
    }
    std::fill(w.heights.begin(),w.heights.end(),.12f);
    CHECK(census(f,w).empty());
    for(int i=0;i<int(w.heights.size());++i) w.heights[i]=float(i%World::HM);
    CHECK(census(f,w).empty());
    w.heights.clear();
    f.reset(w);
    CHECK(census(f,w).empty());
}

void dryRiver() {
    auto w=flat();
    w.isPlanet=true;
    w.site.annualTempC=21;
    w.site.annualRainM=0;
    GroundCoverField field;
    field.reset(w);
    CHECK(census(field,w).empty());
    auto& r=w.site.river;
    r.outlet=10;
    r.sourceZ=-100;
    r.widthM=12;
    field.reset(w);
    auto banks=census(field,w);
    CHECK(banks.size()>100);
    for(const auto& [id,g]:banks) {
        double clearance=std::abs(g.x-r.centerX(g.z))-.5*r.widthAt(g.z);
        CHECK(clearance>=.12 && clearance<3);
    }
}

void rebase() {
    auto w=flat();
    w.isPlanet=true;
    w.site.annualRainM=1.4;
    w.site.annualTempC=22;
    GroundCoverField field;
    // Opposite sides of the cube edge use different local headings.
    const phys::GeoPoint seam{0,45};
    SurfaceFrame a,b;
    SurfaceLocal x,y;
    w.planetSector=surfaceRegion({0,44.99999});
    CHECK(w.chartFrame(a) && surfaceLocal(a,seam,x));
    field.reset(w);
    auto before=census(field,w,x);
    w.planetSector=surfaceRegion({0,45.00001});
    CHECK(w.chartFrame(b) && surfaceLocal(b,seam,y));
    CHECK(std::abs(a.zBearingDeg-b.zBearingDeg)>45);
    field.reset(w);
    auto after=census(field,w,y);
    int count=0;
    double error=0,heading=0;
    for(const auto& [id,g]:before) {
        if(std::hypot(g.x-x.x,g.z-x.z)>12) continue;
        CHECK(after.count(id));
        const auto& h=after.at(id);
        SurfaceLocal local{g.x,g.z};
        double yaw=180-g.yaw/deg;
        CHECK(surfaceRebase(a,b,local,yaw));
        error=std::max(error,std::hypot(local.x-h.x,local.z-h.z));
        heading=std::max(heading,std::abs(std::remainder((180-yaw)*deg-h.yaw,360*deg)));
        CHECK(g.kind==h.kind && g.width==h.width && g.height==h.height);
        ++count;
    }
    std::printf("Rotated charts share %d tufts, max error %.3g m, heading %.3g rad\n",count,error,heading);
    CHECK(count>1000 && error<2e-5 && heading<2e-6);

    // Long coastal strips also need the low bits of the world coordinate.
    w.planetSector=149998;
    field.reset(w);
    Tile one,two;
    field.tile(w,16,0,one);
    ++w.planetSector;
    field.reset(w);
    field.tile(w,0,0,two);
    CHECK(one.size()>100 && one.size()==two.size());
    for(size_t i=0;i<one.size();++i) {
        CHECK(std::abs(one[i].x-128-two[i].x)<1e-5 && one[i].z==two[i].z);
        CHECK(one[i].seed==two[i].seed && one[i].yaw==two[i].yaw);
    }
}

void island() {
    World w;
    w.generate(1337);
    GroundCoverField f;
    f.reset(w);
    auto roots=census(f,w,{0,24},3);
    int shore=0,dune=0;
    for(const auto& [id,g]:roots) {
        CHECK(w.rockTopAt(g.x,g.z)<g.y+.002f);
        shore+=g.y<.28f;
        dune+=g.y>=.35f && g.y<1.35f;
    }
    int beach=0,high=0;
    for(int z=0;z<56;++z) for(int x=-24;x<32;++x) {
        float h=w.heightAt(x+.5f,z+.5f);
        beach+=h>=0 && h<.28f;
        high+=h>=.35f && h<1.35f;
    }
    double flatRate=shore/double(beach),duneRate=dune/double(high);
    std::printf("Island shore %.3f, dune shoulder %.3f tufts/m²\n",flatRate,duneRate);
    CHECK(flatRate<.12 && duneRate>.3 && duneRate<2.);
}

void forest(World& w) {
    std::vector<GroundCrown> canopy;
    for(int z=-256;z<256;z+=4) for(int x=-256;x<256;x+=4)
        canopy.push_back({float(x),float(z),2.3f});
    GroundCoverField f;
    auto t=Clock::now();
    f.reset(w,canopy);
    auto ready=Clock::now();
    size_t count=0,peak=0;
    std::array<int,3> types{};
    Tile tile;
    for(int j=-4;j<4;++j) for(int i=-4;i<4;++i) {
        f.tile(w,i,j,tile);
        peak=std::max(peak,tile.size());
        count+=tile.size();
        for(const auto& g:tile) ++types[int(g.kind)];
    }
    auto done=Clock::now();
    const double density=count/4096.;
    std::printf("%s %.2f/m², peak tile %zu, grass/herb/litter %d/%d/%d, reset %.3f ms, 64 tiles %.3f ms\n",
        w.site.biome.c_str(),density,peak,types[0],types[1],types[2],
        std::chrono::duration<double,std::milli>(ready-t).count(),
        std::chrono::duration<double,std::milli>(done-ready).count());
    CHECK(density>=3 && density<=10 && peak<1500);
    CHECK(types[0]>types[1] && types[0]>types[2] && types[1]>500 && types[2]>500);
    f.reset(w);
    CHECK(census(f,w).size()>3200);
}

void planet() {
    World w;
    CHECK(w.generateSurface(1337,45,-30));
    forest(w);
    CHECK(w.loadSector(surfaceRegion({0,-15})));
    forest(w);
    CHECK(w.loadSector(surfaceRegion({-30.64215460561,-33.13556135380})));
    CHECK(w.rivers() && !w.rivers()->empty());
    GroundCoverField f;
    f.reset(w);
    auto roots=census(f,w,{},4);
    for(const auto& [id,g]:roots) {
        auto q=w.rivers()->sample(g.x,g.z);
        CHECK(q.cell<0 || (q.bankM>=.12 && g.y>q.stageM));
    }
}
} // namespace

int main() {
    coverage();
    dryRiver();
    rebase();
    island();
    planet();
    std::puts("PASS ground vegetation, climate, obstacles, density, coverage and rotated charts");
}
