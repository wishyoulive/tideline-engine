// Exercise root exposure with a real generated palm and the same terrain
// upload used to restore an excavated site. Link via tests/root_visual.py.
#include "render/renderer.h"
#include "render/foliage_geometry.h"
#include "physics/engine/plant_archive.h"
#include "sim/state_block.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>
#include <string>
using namespace tl;
using namespace tl::phys::fol;

// The axis centres and terminal radii must coincide with the contact solver,
// independent of leaf geometry, plant yaw or which index stream is selected.
static void checkRoots(const FoliageSystem& f) {
    int woody=0, fine=0;
    for(const auto& p:f.plants) {
        if(p.animal || p.construction || p.looseOrgan) continue;
        float collar=0;
        for(const auto& n:p.nodes) if(n.parent<0 && n.kind==NodeKind::Stem)
            collar=std::max(collar,float(n.radiusBase));
        for(size_t j=0;j<p.nodes.size();++j) {
            const auto& n=p.nodes[j];
            if(n.kind!=NodeKind::Root) continue;
            std::vector<float> v;
            std::vector<uint32_t> full,coarse;
            canopy::OrganMesh mesh{v,full,coarse,float(j),0,float(n.length),2*float(n.radiusBase),
                                   (p.seed ^ (uint32_t(j)*0x9e3779b9u)) | 1u};
            mesh.root(n,collar);
            assert(v.size()%12==0 && !full.empty());
            bool structural=n.radiusBase>=0.012;
            if(structural) {
                ++woody;
                assert(!coarse.empty() && coarse.size()<full.size());
            } else {
                ++fine;
                assert(coarse.empty());
            }
            auto pos=[&](uint32_t i) {
                assert(i<v.size()/12);
                return V3{v[12*i],v[12*i+1],v[12*i+2]};
            };
            for(size_t k=0;k<v.size();k+=12) {
                V3 normal{v[k+3],v[k+4],v[k+5]};
                assert(std::abs(length(normal)-1)<1e-5f);
                assert(v[k+8]==float(j) && v[k+10]==0.25f && v[k+11]>0);
            }
            for(const auto* stream:{&full,&coarse}) {
                if(stream->empty()) continue;
                assert(stream->size()%3==0);
                for(size_t i=0;i<stream->size();i+=3) {
                    V3 a=pos((*stream)[i]), b=pos((*stream)[i+1]), c=pos((*stream)[i+2]);
                    assert(length(cross(b-a,c-a))>1e-10f);
                }
                // Both end caps and at least one point on each measured ring.
                auto base=(*stream)[0], tip=base+1;
                assert(std::find(stream->begin(),stream->end(),tip)!=stream->end());
                assert(length(pos(base))<1e-6f);
                assert(length(pos(tip)-V3{0,float(n.length),0})<1e-6f);
                assert(std::abs(length(pos((*stream)[1]))-n.radiusBase)<1e-6);
                assert(std::abs(length(pos((*stream)[4])-pos(tip))-n.radiusTip)<1e-6);
            }
        }
    }
    assert(woody>20 && fine>20);
    std::printf("Checked %d structural and %d fine roots\n",woody,fine);
}

int main(int argc, char** argv) {
    assert(argc>=2);
    auto& p=Params::I();
    auto control=[&](const char* key, double value) { p.define(key,value,"","",-180,180); };
    control("physics.gpu",1);
    control("wind.speed",0);
    control("sun.elevation",36);
    control("sun.azimuth",134);
    control("sun.intensity",5);
    control("post.grain",0);
    control("render.culling",1);
    control("lod.enabled",1);
    control("sky.clouds",0);
    // The coverage test uses bare sand as its photometric reference.
    // Dark leaf litter and blades belong to the ground-cover fixture.
    control("foliage.groundCover",0);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    Renderer r;
    assert(r.init(gpu,world,960,540,"",true));
    r.initSwash("beach",0);
    Checkpoint session;
    CameraState cam;
    assert(r.renderFrame(cam,0,0,false));
    assert(r.captureSession(session,cam,0));
    std::vector<uint8_t> bytes;
    FoliageSystem f;
    assert(unpackState(session.canopy,bytes,plant_archive::maxBytes) && decodePlants(f,bytes));
    checkRoots(f);
    // Use the fourth generated palm, a clear patch free of boulders.
    int index=0;
    const Plant* palm=nullptr;
    for(const auto& tree:f.plants) {
        if(tree.species!=Species::CoconutPalm || tree.animal || tree.construction || tree.looseOrgan) continue;
        if(index++==3) { palm=&tree; break; }
    }
    assert(palm);
    const float x=float(palm->x), z=float(palm->z), h=float(palm->y);
    cam.yawDeg=-24;
    cam.pitchDeg=-24;
    V3 dir,right,up;
    World::cameraBasis(cam.yawDeg,cam.pitchDeg,dir,right,up);
    cam.pos=V3{x,h-0.046f,z}-dir*1.34f;
    printf("Root camera --camera %.8g %.8g %.8g %.8g %.8g\n",cam.pos.x,cam.pos.y,cam.pos.z,cam.yawDeg,cam.pitchDeg);
    auto original=world.heights;
    auto terrain=[&](float dz) {
        int cx=int(x-World::HM_MIN), cz=int(z-World::HM_MIN);
        for(int i=cx-2;i<=cx+2;++i) for(int j=cz-2;j<=cz+2;++j) {
            int k=j*World::HM+i;
            session.work.elevation[k]=original[k]+dz;
        }
        r.restoreTerrain(session);
    };
    auto shot=[&](const char* name) {
        assert(r.renderFrame(cam,0,0,false));
        assert(r.saveLdrPng(std::string(argv[1])+"/"+name+".png"));
    };
    shot("base");
    terrain(-0.31f);
    shot("excavated");
    assert(p.set("render.culling",0));
    shot("unculled");
    assert(p.set("render.culling",1));
    terrain(0.17f);
    shot("buried");
    terrain(0);
    shot("restored");
    r.shutdown();
    gpu.shutdown();
}
