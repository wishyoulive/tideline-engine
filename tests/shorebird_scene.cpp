// First visits and old saves both have no canopy record. Only the first
// should keep the new habitat's initial shorebird population.
#include "core/params.h"
#include "render/renderer.h"
#include "physics/engine/plant_archive.h"
#include "sim/checkpoint.h"
#include "sim/state_block.h"
#include <cassert>
#include <cstdio>
using namespace tl;
using namespace tl::phys::fol;

static FoliageSystem population(const Checkpoint& session){
    FoliageSystem f;
    std::vector<uint8_t> bytes;
    assert(unpackState(session.canopy,bytes,plant_archive::maxBytes));
    assert(decodePlants(f,bytes));
    assert(bindPlantActors(f,session.crabs,session.items));
    return f;
}

int main(){
    auto& p=Params::I();
    p.define("physics.gpu",1,"1","",0,1);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("ecology.enabled",1,"1","",0,1);
    p.define("ecology.succession",0,"1","",0,1);
    p.define("sun.elevation",33,"deg","",0,90);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World w;
    assert(w.generatePlanet(1337,19.5,-154.9));
    Renderer r;
    assert(r.init(gpu,w,480,270,"",true));
    r.initSwash("beach",0);
    Checkpoint session;
    CameraState camera{{0,2,15},0,-7,60};
    assert(r.captureSession(session,camera,0));
    const auto home=w.planetSector;
    std::printf("Home %zu crabs, %zu birds\n",session.crabs.size(),population(session).shorebirds.size());
    auto cross=[&](int direction){
        const auto before=w.planetSector;
        camera.pos.x=97.f*direction;
        assert(r.streamPlanet(camera,&session));
        assert(w.planetSector==before+direction);
        assert(r.renderFrame(camera,0,0,true));
        assert(r.captureSession(session,camera,0));
        auto f=population(session);
        std::printf("Sector %lld, %zu crabs and %zu birds\n",
                    (long long)session.sector,f.crabs.size(),f.shorebirds.size());
        return f;
    };
    auto first=cross(1);
    assert(!first.shorebirds.empty());
    const auto saved=session.canopy;
    cross(-1);
    assert(w.planetSector==home);
    auto again=cross(1);
    assert(again.shorebirds.size()==first.shorebirds.size());
    assert(session.canopy==saved);
    // Simulate a pre-canopy checkpoint at this same location.
    session.canopy.clear();
    assert(r.restoreSession(session));
    assert(r.captureSession(session,camera,0));
    auto legacy=population(session);
    assert(legacy.shorebirds.empty() && legacy.crabs.size()==again.crabs.size());
    assert(legacy.plants.size()+again.shorebirds.size()==again.plants.size());
    r.shutdown();
    gpu.shutdown();
    std::puts("PASS new shorebird habitat, revisits and pre-canopy population");
}
