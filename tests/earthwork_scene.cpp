// Dig across overlapping WGS84 charts, save and come back. Water is
// initialized once per chart. No time passes after the first cut.
#include "core/params.h"
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "sim/cpu_coast_archive.h"
#include "world/surface_chart.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>

using namespace tl;
namespace {
constexpr unsigned n=World::HM;
uint32_t edit(Renderer& r,World& w,Checkpoint& s,CameraState& eye,SurfaceLocal target){
    const bool first=s.earthworks.volume.empty();
    for(int d=0;d<32;++d) for(int j=-d;j<=d;++j) for(int i=-d;i<=d;++i){
        if(std::max(std::abs(i),std::abs(j))!=d) continue;
        const float x=float(std::floor(target.x)+i+.5),z=float(std::floor(target.z)+j+.5);
        const auto q=r.surfaceAt(x,z);
        if(q.hard || q.river || q.depth>1 || w.rockTopAt(x,z)>q.bed) continue;
        eye={{x,float(q.bed+1.7),z+1.6f},0,-30,62};
        const auto k=unsigned(z-World::HM_MIN)*n+unsigned(x-World::HM_MIN);
        const double h=w.heights[k];
        const auto volume=s.earthworks.netVolume();
        const auto result=r.useTool(s,eye,'Q');
        if(std::strcmp(result,"Sand excavated")!=0) continue;
        assert(w.heights[k]<h && s.work.elevation.empty());
        assert(s.earthworks.netVolume()==volume+(double(w.heights[k])-h));
        assert(std::abs(r.surfaceAt(x,z).bed-q.bed-(w.heights[k]-h))<1e-6);
        if(first){
            assert(!std::strcmp(r.useTool(s,eye,'B'),"Sand deposited"));
            assert(!std::strcmp(r.useTool(s,eye,'Q'),"Sand excavated"));
            assert(s.earthworks.netVolume()==double(w.heights[k])-h);
        }
        return k;
    }
    assert(false && "no loose sand in solver overlap");
    return 0;
}

void verify(World& w,const std::vector<float>& base,const Earthworks& e){
    auto reference=base;
    Earthworks::Window cells;
    assert(e.project(w.planetSector,0,cells));
    assert(std::abs(cells.netVolume()-e.netVolume())<1.e-10);
    double integrated=0;
    for(auto [k,dz]:cells.depth){
        reference[k]=float(base[k]+dz);
        integrated+=double(w.heights[k])-base[k];
    }
    assert(std::abs(integrated-e.netVolume())<1.e-5);
    assert(reference==w.heights);
}
void compareWater(const World& w,const CoastCheckpoint& pre,const CoastCheckpoint& post){
    assert(pre.backend==post.backend && pre.frame==post.frame);
    if(pre.backend==1){
        // GPU storage has an independent elevation texture. All five
        // serialized dynamic planes must be identical.
        assert(pre.planes==post.planes);
        return;
    }
    CoastWorldSim a,b;
    assert(a.init(w,"beach",0,.2) && b.init(w,"beach",0,.2));
    auto current=b.sim.baseElev;
    assert(decodeCpuCoast(a.sim,pre.cpu) && decodeCpuCoast(b.sim,post.cpu));
    const auto &g=*a.sim.grid,&h=*b.sim.grid;
    assert(g.h==h.h && g.qx==h.qx && g.qy==h.qy && a.sim.sediment==b.sim.sediment);
    assert(a.sim.baseElev!=current && b.sim.baseElev==current);
    for(size_t i=0;i<current.size();i++){
        assert(std::abs((g.bed[i]-a.sim.baseElev[i])-(h.bed[i]-current[i]))<1.e-10);
    }
}
}

int main(int argc,char**){
    const bool cpu=argc>1;
    auto& p=Params::I();
    p.define("physics.gpu",cpu?0:1,"1","",0,1);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("foliage.density",0,"1","",0,1);
    p.define("ocean.tide",0,"m","",-5,5);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    constexpr double lon=-173.728953645914;
    World world,other;
    assert(world.generateSurface(1337,0,lon));
    const auto base=world.heights;
    const int64_t home=world.planetSector;
    SurfaceFrame here,moved,there;
    assert(world.chartFrame(here) && surfaceMove(here,{100,0},moved));
    const int64_t next=surfaceRegion(moved.origin);
    assert(next!=home && surfaceFrame(next,there));
    assert(other.generateSurface(1337,0,lon,next));
    Renderer r;
    assert(r.init(gpu,world,320,180,"",true));
    r.initSwash("beach",0);
    CameraState cam{{0,5,20},0,-12,62};
    assert(r.renderFrame(cam,0,1.f/60,true));
    Checkpoint session;
    auto k=edit(r,world,session,cam,{45,10});
    auto after=world.heights;
    assert(r.restoreTerrain(session) && world.heights==after);
    assert(r.restoreTerrain(session) && world.heights==after);
    verify(world,base,session.earthworks);
    assert(r.travelTo(cam,session,there.origin.latDeg,there.origin.lonDeg));
    assert(world.planetSector==next);
    verify(world,other.heights,session.earthworks);
    SurfaceLocal target{k%n+.5-n/2,k/n+.5-n/2};
    double yaw=0;
    assert(surfaceRebase(here,there,target,yaw));
    edit(r,world,session,cam,target);
    assert(session.earthworks.volume.size()==2);
    assert(r.captureSession(session,cam,1));
    const char* path=cpu?"build/earthwork-cpu.sav":"build/earthwork-gpu.sav";
    assert(session.save(path));
    Checkpoint loaded;
    assert(loaded.load(path));
    std::remove(path);
    assert(loaded.earthworks.volume==session.earthworks.volume);
    const auto& old=session.sectors.at(home).coast;
    assert(r.travelTo(cam,loaded,0,lon) && world.planetSector==home);
    verify(world,base,session.earthworks);
    assert(world.heights!=after);
    assert(r.captureSession(loaded,cam,1));
    compareWater(world,old,loaded.coast);
    assert(r.renderFrame(cam,1,1.f/60,true));
    r.shutdown();
    gpu.shutdown();
    std::printf("PASS %s shovel, signed volume %.9g m^3 across two charts, no extra water, sediment or duplicate edits\n",
                cpu?"CPU":"GPU",loaded.earthworks.netVolume());
}
