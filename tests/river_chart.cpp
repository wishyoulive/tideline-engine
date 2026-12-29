#include "world/world.h"
#include "world/drainage.h"
#include "sim/river.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <limits>

using namespace tl;
#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"FAIL river_chart.cpp line %d: %s\n",__LINE__,#condition); \
    std::exit(1); } } while(false)

namespace {
constexpr double west=SHORE_X0,east=SHORE_X0+SHORE_NX*SHORE_CELL;
constexpr int span=World::sectorWidth;
static_assert(east-west==2*span);

bool near(double a,double b,double tolerance=2e-12) {
    return std::abs(a-b)<=tolerance*std::max({1.,std::abs(a),std::abs(b)});
}

double ms(std::clock_t start) { return 1000.*(std::clock()-start)/CLOCKS_PER_SEC; }

void audit(const World& w,const PlanetDrainage& d) {
    CHECK(w.riverMode() && w.planetSector==0 && w.isPlanet);
    const RiverChart& r=w.site.river;
    const auto& c=d.cells().at(r.outlet);
    CHECK(c.outlet==r.outlet && r.order==c.order);
    CHECK(c.dischargeM3s==r.dischargeM3s && c.catchmentM2==r.catchmentM2);
    CHECK(r.sourceZ==SHORE_Z0+SHORE_NZ*SHORE_CELL && r.sourceZ==88);
    CHECK(r.sourceX==r.centerX(r.sourceZ) && r.mouthX==r.centerX(0));
    CHECK(r.widthAt(r.sourceZ)==r.widthM && r.widthAt(0)>r.widthM && r.widthM>=8);
    CHECK(r.velocityMps>0 && r.slope>0 && r.depthM>0);
    CHECK(near(r.sourceDxDz,(r.centerX(r.sourceZ+0.01)-r.centerX(r.sourceZ-0.01))/0.02,1e-6));
    CHECK(near(r.fluxM2s(r.sourceX),r.velocityMps*r.depthM));
    CHECK(near(r.depthAt(r.sourceX),r.depthM));
    CHECK(near(r.velocityMps*r.widthM*r.depthM*2/3,r.dischargeM3s));
    CHECK(near(r.fluxM3s(r.sourceX-r.widthM,r.sourceX+r.widthM),r.dischargeM3s));
    CHECK(r.fluxM3s(east,west)==0 && r.fluxM3s(west,west)==0);
    CHECK(r.fluxM3s(r.sourceX+r.widthM,r.sourceX+2*r.widthM)==0);
    CHECK(r.fluxM3s(west,std::numeric_limits<double>::quiet_NaN())==0);
    CHECK(r.fluxM2s(r.sourceX-r.widthM)==0 && r.depthAt(r.sourceX+r.widthM)==0);

    const double visible=r.fluxM3s(west,east);
    CHECK(visible>0 && visible<=r.dischargeM3s);
    auto inlet=riverInlet(r,1);
    CHECK(near(inlet.vz,-r.velocityMps) && near(inlet.vx,inlet.vz*r.sourceDxDz));
    RiverSection section(r,r.sourceZ,1);
    double depth=0,qx=0,qz=0;
    section.apply(r.sourceX,r.sourceZ*r.slope-r.depthM,0,depth,qx,qz);
    CHECK(near(depth,r.depthM) && near(qz,-r.fluxM2s(r.sourceX)));
    CHECK(near(qx,qz*r.sourceDxDz,1e-5));
    // Equal integrated inflow for the 2 m, CPU and GPU control volumes.
    for(int count:{128,384,1024}) {
        double sum=0;
        for(int i=0;i<count;++i) {
            double dx=(east-west)/count;
            double x=west+i*dx;
            double q=r.fluxM3s(x,x+dx);
            CHECK(q>=0);
            CHECK(near(q,inlet.meanFlux(x,dx)*dx,1e-10));
            sum+=q;
        }
        CHECK(near(sum,visible));
    }
    // Partition the whole river into disjoint 128 m sectors, including
    // the water outside the current window of a very large estuary.
    int first=int(std::floor((r.sourceX-r.widthM/2)/span));
    int last=int(std::ceil((r.sourceX+r.widthM/2)/span));
    double all=0;
    for(int i=first;i<last;++i) all+=r.fluxM3s(i*span,(i+1)*span);
    CHECK(near(all,r.dischargeM3s));

    // The 1 m height map resolves the analytical source shape to centimetres.
    int tested=0;
    for(int x=int(west);x<int(east);++x) {
        if(std::abs(x-r.sourceX)>0.5*r.widthM-1) continue;
        double bed=w.heightAt(float(x),float(r.sourceZ));
        CHECK(std::abs(bed-(r.slope*r.sourceZ-r.depthAt(x)))<0.025);
        ++tested;
    }
    CHECK(tested>=5);
    for(int z=int(SHORE_Z0);z<=int(r.sourceZ);++z) {
        double center=r.centerX(z);
        if(std::abs(center)<World::HM_SPAN/2-1)
            CHECK(w.heightAt(float(center),float(z))<0);
    }
    for(float h:w.heights) CHECK(std::isfinite(h));
    for(const auto& view:w.presets) {
        float h=w.heightAt(view.x,view.z);
        CHECK(h>0 && h+view.eyeHeight>1.6f && w.rockTopAt(view.x,view.z)<h+0.1f);
        CHECK(std::isfinite(view.yawDeg) && std::isfinite(view.pitchDeg));
    }
    std::printf("    outlet %d at %.6f %.6f, width %.2f m, depth %.2f m, flow %.3f/%.3f m3/s\n",
                r.outlet,r.mouthLat,r.mouthLon,r.widthM,r.depthM,visible,r.dischargeM3s);
}

struct Snapshot {
    std::vector<float> heights,shore;
    std::vector<uint8_t> materials;
    std::vector<Boulder> boulders;
    RiverChart river;
    explicit Snapshot(const World& w) :
        heights(w.heights),shore(w.shoreSamples),materials(w.matTex),boulders(w.boulders),river(w.site.river) {}
    void same(const World& w) const {
        CHECK(heights==w.heights && shore==w.shoreSamples && materials==w.matTex);
        CHECK(river.outlet==w.site.river.outlet && river.sourceX==w.site.river.sourceX);
    }
};

void overlap(const Snapshot& a,const Snapshot& b) {
    const int n=World::HM,shift=int(span/SHORE_CELL);
    for(int j=0;j<n;++j) {
        auto offset=j*n;
        CHECK(std::equal(a.heights.begin()+offset+span,a.heights.begin()+offset+n,b.heights.begin()+offset));
    }
    CHECK(std::equal(a.shore.begin()+span,a.shore.end(),b.shore.begin()));
    int mismatches=0;
    for(int j=0;j<SHORE_NZ;++j) for(int i=0;i<SHORE_NX-shift;++i) {
        int left=(j*SHORE_NX+i+shift)*4,right=(j*SHORE_NX+i)*4;
        if(!std::equal(a.materials.begin()+left,a.materials.begin()+left+4,b.materials.begin()+right)) {
            if(mismatches<3) std::fprintf(stderr,"mismatch texel %d %d: %d vs %d\n",
                                          i,j,a.materials[left],b.materials[right]);
            ++mismatches;
        }
    }
    CHECK(mismatches==0);
    for(const auto& rock:a.boulders) {
        if(rock.x<0 || rock.x>=span) continue;
        auto match=std::find_if(b.boulders.begin(),b.boulders.end(),[&](auto& other){
            return rock.seed==other.seed && double(rock.x)-span==other.x && rock.z==other.z;
        });
        CHECK(match!=b.boulders.end());
        CHECK(rock.rx==match->rx && rock.ry==match->ry && rock.rz==match->rz && rock.rot==match->rot);
    }
    if(a.river.outlet<0) return;
    CHECK(near(a.river.sourceX-span,b.river.sourceX));
    CHECK(near(a.river.mouthX-span,b.river.mouthX));
    for(int z=-72;z<=88;++z) CHECK(near(a.river.centerX(z)-span,b.river.centerX(z)));
    for(int x=0;x<span;++x) CHECK(near(a.river.fluxM3s(x,x+1),b.river.fluxM3s(x-span,x+1-span)));
}

} // namespace

int main() {
    using namespace tl::phys;
    constexpr uint32_t seed=1337;
    World w;
    CHECK(!w.riverMode() && w.site.river.fluxM3s(west,east)==0);
    auto start=std::clock();
    CHECK(w.generatePlanet(seed,19.5,-154.9,0,true));
    double cold=ms(start);
    PlanetTerrain planet(PlanetParams{.seed=splitmix64(seed),.detailSeed=splitmix64(seed+1)});
    auto d=planetDrainage(planet);
    CHECK(d);
    audit(w,*d);
    Snapshot first(w);
    CHECK(!w.generatePlanet(seed,91,0,0,true) && !w.loadSector(150001));
    first.same(w);
    start=std::clock();
    CHECK(w.loadSector(1));
    double move=ms(start);
    overlap(first,Snapshot(w));
    CHECK(w.loadSector(-1));
    overlap(Snapshot(w),first);
    CHECK(w.loadSector(0));
    first.same(w);

    // Reaching the same refined outlet directly yields the same chart.
    start=std::clock();
    CHECK(w.generatePlanet(seed,first.river.mouthLat,first.river.mouthLon,0,true));
    double warm=ms(start);
    first.same(w);

    CHECK(w.generatePlanet(seed,-88,-179,0,true));
    audit(w,*d);
    CHECK(w.site.river.mouthLat < -75);
    Snapshot polar(w);
    CHECK(w.loadSector(1));
    overlap(polar,Snapshot(w));

    auto largest=std::max_element(d->mouths().begin(),d->mouths().end(),
        [](auto& a,auto& b){ return a.dischargeM3s<b.dischargeM3s; });
    auto target=d->refineMouth(planet,largest->cell);
    CHECK(w.generatePlanet(seed,target.position.latDeg,target.position.lonDeg,0,true));
    audit(w,*d);
    CHECK(w.site.river.widthM>World::HM_SPAN);
    CHECK(w.site.river.fluxM3s(west,east)<w.site.river.dischargeM3s);
    CHECK(w.loadSector(std::lround(w.site.river.sourceX/span)));
    CHECK(w.site.river.fluxM3s(west,east)>0 && w.heightAt(0,20)<0);
    for(const auto& view:w.presets)
        CHECK(w.heightAt(view.x,view.z)+view.eyeHeight>1.6f);
    CHECK(w.loadSector(-3));
    CHECK(w.riverMode() && w.site.river.fluxM3s(west,east)==0);

    // Near the lower resolution limit the cross section is only eight
    // terrain samples wide. Verify the channel still opens to the ocean.
    auto narrow=target;
    for(const auto& m:d->mouths())
        if(7.2*std::sqrt(m.dischargeM3s)>=8 && m.dischargeM3s<narrow.dischargeM3s) narrow=m;
    target=d->refineMouth(planet,narrow.cell);
    CHECK(w.generatePlanet(seed,target.position.latDeg,target.position.lonDeg,0,true));
    CHECK(w.site.river.outlet==narrow.cell && w.site.river.widthM<10);
    audit(w,*d);
    Snapshot tiny(w);
    CHECK(w.loadSector(1));
    overlap(tiny,Snapshot(w));

    CHECK(w.generatePlanet(seed,19.5,-154.9));
    CHECK(!w.riverMode() && w.site.river.fluxM3s(west,east)==0);
    Snapshot coast(w);
    CHECK(w.loadSector(1));
    overlap(coast,Snapshot(w));
    CHECK(w.loadSector(-1));
    overlap(Snapshot(w),coast);
    std::printf("PASS river chart geometry, boundaries, geodetic selection, plain coast, exact overlaps"
                " (CPU %.0f ms cold, %.0f ms warm, %.0f ms shift)\n",cold,warm,move);
}
