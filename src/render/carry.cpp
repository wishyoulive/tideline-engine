#include "render/renderer.h"
#include "core/params.h"
#include "physics/engine/player.h"

namespace tl {
namespace {
phys::rd::Vec3 vec(V3 p){return {p.x,p.y,p.z};}
V3 point(phys::rd::Vec3 p){return {float(p.x),float(p.y),float(p.z)};}
}

void Renderer::clearGrip(){
    grip.clear();
    if(!handMesh.indices.empty()) shadowDirty=true;
    handMesh.indices.clear();
    handMesh.vertices.clear();
    handUpload=false;
}

// Acquire the actual detached body. Resolve the target and the inertial path
// independently so a lift beside a boulder cannot project through its face.
bool Renderer::carry(phys::fol::DetachedPart& part, const CameraState& cam, V3 velocity,
                     const phys::Player& player, double dt){
    V3 forward,right,up;
    World::cameraBasis(cam.yawDeg,cam.pitchDeg,forward,right,up);
    const bool both=phys::Grip::twoHands(part);
    const float reach=both ? 0.67f : 0.62f;
    const float halfH=std::tan(radians(cam.fovDeg)*0.5f)*reach;
    float side=both ? 0.f : std::min(0.24f,0.48f*halfH*W/std::max(1,H));
    using Shape=phys::fol::LeafShape;
    bool stem=part.shape==uint8_t(Shape::SeedHead) || part.shape==uint8_t(Shape::FlowerCluster) ||
              part.shape==uint8_t(Shape::SedgeSpike);
    V3 target=cam.pos + forward*reach + right*side - up*((stem ? 0.28f : 0.43f)*halfH);
    const float radius=float(part.radius);
    // The sphere around the grains omits the stalk below it. Allow space
    // for closed fingers when the pickup path runs along the ground.
    float clearance=radius;
    if(stem) clearance=std::max(clearance,0.25f*float(part.length)*std::max(up.y,0.f)+0.045f);
    if(part.shape==uint8_t(Shape::PineCone)) clearance=std::max(clearance,0.088f);
    const auto scene=sceneQuery();
    auto separate=[&](V3 p){
        RockMesh::Hit hit;
        const V3 delta=p-cam.pos;
        if(length(delta)>1e-5f && rockAudioMesh.intersect(cam.pos,normalize(delta),length(delta)+radius,hit))
            p=cam.pos+normalize(delta)*std::max(0.0f,hit.t-radius);
        p=point(wood.reach(vec(cam.pos),vec(p),radius));
        if(campWood.size()) p=point(campWood.reach(vec(cam.pos),vec(p),radius));
        for(int j=0;j<3;++j){
            p.y=std::max(p.y,float(surfaceAt(p.x,p.z).bed)+clearance);
            phys::Obstacle block;
            if(!scene.overlap(scene.user,vec(p),radius,block)) break;
            p+=point(block.normal*block.penetration);
        }
        return p;
    };
    target=separate(target);
    phys::GripInput input{vec(target),vec(cam.pos),vec(forward),vec(right),vec(up),vec(velocity),
                          Params::I().get("core.gravity",9.81),player.wetness,player.fatigue,player.chill};
    if(!grip.advance(dt,part,input)){
        clearGrip();
        return false;
    }
    grip.correct(part,vec(separate(point(grip.pose.center))));
    stageHands(player.wetness);
    return true;
}

void Renderer::stageHands(double wetness){
    bool visible=!handMesh.indices.empty();
    const auto& settings=Params::I();
    if(settings.get("render.hands",1)>0.5 && settings.get("foliage.enabled",1)>0.5)
        handMesh.build(grip.pose,float(wetness));
    else handMesh.indices.clear();
    handUpload=!handMesh.indices.empty();
    if(visible!=handUpload) shadowDirty=true;
}

// Rebuild a paused view at the stored position, without advancing the lift
// or mutating checkpointed body velocities or orientation.
void Renderer::restoreGrip(const CameraState& cam,const phys::Player& player){
    clearGrip();
    auto* item=phys::Player::held(foliage.detached);
    if(!item) return;
    auto copy=*item;
    const phys::rd::Vec3 center{item->pos[0],item->pos[1],item->pos[2]};
    if(carry(copy,cam,{},player,0)){
        grip.correct(copy,center);
        stageHands(player.wetness);
    }
}
} // namespace tl
