// Exercise a real transported organ through grip, view, pause and release.
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>
#include <cstring>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;

static DetachedPart cargo(LeafShape shape,V3 eye){
    DetachedPart body;
    body.shape=uint8_t(shape);
    body.plant=UINT32_MAX;
    body.transported=true;
    double center=0.68;
    switch(shape){
        case LeafShape::CoconutCluster:
            body.width=.30; body.length=.48; body.radius=.16; body.massKg=3.2; center=-.56; break;
        case LeafShape::PineCone:
            body.width=.095; body.length=.17; body.radius=.07; body.massKg=.12; center=.35; break;
        case LeafShape::SeedHead:
            body.width=.030; body.length=.55; body.radius=.08; body.massKg=.045; break;
        default:
            body.width=.08; body.length=.10; body.radius=.07; body.massKg=.03; break;
    }
    body.originalMassKg=body.massKg;
    body.centerLocal[1]=center*body.length;
    body.quat[3]=1;
    body.pos[0]=eye.x; body.pos[1]=eye.y-.45; body.pos[2]=eye.z-.67;
    return body;
}

int main(int argc,char** argv){
    bool cpu=argc>1 && std::strcmp(argv[1],"cpu")==0;
    auto& p=Params::I();
    p.define("physics.gpu",!cpu,"1","",0,1);
    p.define("wind.speed",1,"m/s","",0,80);
    p.define("sun.elevation",32,"deg","",0,90);
    p.define("sun.azimuth",128,"deg","",-180,180);
    p.define("sun.intensity",6,"1","",0,10);
    p.define("render.hands",1,"1","",0,1);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    Renderer r;
    assert(r.init(gpu,world,argc>2?1280:480,argc>2?720:270,"",true));
    r.initSwash("beach",0);
    Checkpoint session;
    CameraState cam;
    cam.pos={2,world.heightAt(2,16)+1.68f,16};
    cam.yawDeg=18;
    cam.pitchDeg=-8;
    auto frame=[&](const char* name){
        assert(r.renderFrame(cam,1,0,false));
        if(argc>2 && name) assert(r.saveLdrPng(std::string(argv[2])+"-"+name+".png"));
    };
    frame(nullptr);
    assert(r.captureSession(session,cam,1));
    for(auto shape:{LeafShape::CoconutCluster,LeafShape::SeedHead,LeafShape::PineCone,LeafShape::FlowerCluster})
        session.items.push_back(cargo(shape,cam.pos));
    for(auto& item:session.items) item.stowed=true;
    assert(r.restoreSession(session));
    auto& parts=r.harvestedParts();
    assert(parts.size()>=4);
    size_t base=parts.size()-4;
    const char* names[]={"coconut","seed","cone","flowers"};
    Checkpoint saved;
    for(int i=0;i<4;++i){
        auto& b=parts[base+i];
        b.stowed=false;
        for(int j=0;j<65;++j) assert(r.carry(b,cam,{},session.player,1./60));
        assert(b.held && !b.stowed && r.gripPose().count==(i?1:2));
        assert(rd::length(r.gripPose().center-rd::Vec3{b.pos[0],b.pos[1],b.pos[2]})<1e-6);
        assert(b.pos[1]>=r.surfaceAt(b.pos[0],b.pos[2]).bed+b.radius-1e-5);
        frame(names[i]);
        if(i==0){
            assert(r.captureSession(saved,cam,1));
            p.set("render.hands",0);
            assert(r.carry(b,cam,{},session.player,0));
            frame("hidden");
            p.set("render.hands",1);
        }
        b.stowed=true; b.held=false;
        r.clearGrip();
        assert(r.gripPose().count==0);
    }
    assert(r.restoreSession(saved));
    auto* held=Player::held(r.harvestedParts());
    assert(held && held->shape==uint8_t(LeafShape::CoconutCluster));
    assert(r.gripPose().count==2);
    for(int i=0;i<3;++i) assert(held->pos[i]==saved.items[base].pos[i] && held->vel[i]==saved.items[base].vel[i]);
    frame("resumed");
    Player::release(*held,1,0);
    r.clearGrip();
    assert(!Player::held(r.harvestedParts()));
    r.shutdown(); gpu.shutdown();
    std::printf("PASS %s four articulated grasps, hide, stow, paused restore and release\n",cpu?"cpu":"gpu");
}
