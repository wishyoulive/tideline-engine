// CPU coverage for the world-space hand stream, independent of Vulkan.
#include "render/grip_mesh.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;
using namespace tl::phys;

namespace {
using Shape=fol::LeafShape;
using Vec=rd::Vec3;

struct Organ {
    Shape shape;
    double width,length,radius,mass;
};

Vec position(V3 p){ return {p.x,p.y,p.z}; }

void checkMesh(const GripMesh& mesh,const GripPose& pose,float wet){
    assert(!mesh.vertices.empty() && !mesh.indices.empty() && mesh.indices.size()%3==0);
    unsigned materials=0,nails=0;
    bool onNail=false;
    for(const auto& v:mesh.vertices){
        assert(std::isfinite(v.p.x+v.p.y+v.p.z+v.uvWet.x+v.uvWet.y));
        assert(std::abs(dot(v.n,v.n)-1)<1e-4f);
        assert(v.uvWet.z==wet);
        assert(v.info.x>=0 && v.info.x<=3 && std::floor(v.info.x)==v.info.x);
        assert(v.info.y>=0 && v.info.y<=1 && v.info.z>0 && v.info.z<1.5f);
        materials|=1u<<unsigned(v.info.x);
        // Each separate nail must ride its own distal bone as the
        // fingers close, including the mirrored hand and opposed thumbs.
        if(v.info.x==1){
            if(!onNail) ++nails;
            assert(nails<=pose.count*5);
            const auto& finger=pose.hands[(nails-1)/5].fingers[(nails-1)%5];
            Vec axis=finger.joint[3]-finger.joint[2];
            Vec diff=position(v.p)-finger.joint[2];
            double t=rd::dot(diff,axis)/rd::lengthSq(axis);
            double height=rd::length(diff-axis*t);
            assert(t>0.25 && t<1.2);
            assert(height>0.8*finger.radius[3] && height<1.1*finger.radius[2]);
        }
        onNail=v.info.x==1;
    }
    assert(materials==15 && nails==pose.count*5);
    for(auto index:mesh.indices) assert(index<mesh.vertices.size());
    for(size_t i=0;i<mesh.indices.size();i+=3){
        const auto& a=mesh.vertices[mesh.indices[i]];
        const auto& b=mesh.vertices[mesh.indices[i+1]];
        const auto& c=mesh.vertices[mesh.indices[i+2]];
        assert(a.info.x==b.info.x && a.info.x==c.info.x);
        auto face=cross(b.p-a.p,c.p-a.p);
        assert(length(face)>1e-10f);
        assert(dot(face,a.n+b.n+c.n)>0);
    }
}

void pickup(Organ organ,double scale,double pitch){
    GripInput view;
    auto camera=rd::Quat::fromAxisAngle({0,1,0},1.1)*rd::Quat::fromAxisAngle({1,0,0},pitch);
    view.eye={88,1.6,-74};
    view.up=camera.rotate({0,1,0});
    view.right=camera.rotate({1,0,0});
    view.forward=camera.rotate({0,0,-1});
    view.target=view.eye+camera.rotate({0.14,-0.18,-0.64});
    view.wetness=scale<1?1:0;
    fol::DetachedPart part;
    part.shape=uint8_t(organ.shape);
    part.width=organ.width;
    part.length=organ.length;
    part.radius=organ.radius*scale;
    part.originalMassKg=organ.mass;
    part.massKg=organ.mass*scale*scale*scale;
    Vec start=view.eye+Vec{0.35,-1.35,-0.55};
    for(int j=0;j<3;++j) part.pos[j]=start[j];
    // Approach an inverted organ. Its rotation must not turn the arm
    // upside down, even when looking straight past the pickup.
    auto q=camera*rd::Quat::fromAxisAngle({1,0,0},rd::kPi);
    part.quat[0]=q.x; part.quat[1]=q.y; part.quat[2]=q.z; part.quat[3]=q.w;
    Grip rig;
    GripMesh mesh;
    std::vector<uint32_t> topology;
    for(int frame=0;frame<=60;++frame){
        assert(rig.advance(frame==0?0:1./60,part,view));
        const auto& pose=rig.pose;
        assert(pose.count==(organ.shape==Shape::CoconutCluster?2u:1u));
        for(unsigned j=0;j<pose.count;++j){
            const auto& hand=pose.hands[j];
            assert(rd::dot(view.forward,hand.forward)>0.999);
            assert(rd::dot(view.up,hand.across)>0.9);
            if(pose.closure==1 && pose.radius<0.005){
                // The curled fingers pass behind the stem and return on
                // the camera side, keeping the nail plates facing out.
                for(int k=1;k<5;++k){
                    const auto& f=hand.fingers[k];
                    assert(f.touching && rd::dot(f.joint[1]-pose.anchor,view.forward)>0);
                    assert(rd::dot(f.joint[3]-pose.anchor,view.forward)<0);
                }
            }
        }
        mesh.build(pose,float(view.wetness));
        checkMesh(mesh,pose,float(view.wetness));
        if(frame==0) topology=mesh.indices;
        else assert(mesh.indices==topology);
    }
    auto held=rd::Quat{part.quat[3],part.quat[0],part.quat[1],part.quat[2]};
    assert(rd::dot(held.rotate({0,1,0}),view.up)>0.999);
    mesh.build(rig.pose,-1);
    checkMesh(mesh,rig.pose,0);
    auto dry=mesh.vertices;
    mesh.build(rig.pose,2);
    checkMesh(mesh,rig.pose,1);
    assert(mesh.vertices.size()==dry.size());
    for(size_t i=0;i<dry.size();++i){
        assert(length(mesh.vertices[i].p-dry[i].p)==0);
        assert(length(mesh.vertices[i].n-dry[i].n)==0);
    }
    rig.clear();
    mesh.build(rig.pose,0);
    assert(mesh.vertices.empty() && mesh.indices.empty());
}
} // namespace

int main(){
    constexpr Organ organs[]={
        {Shape::SeedHead,0.03,0.55,0.08,0.045},
        {Shape::FlowerCluster,0.08,0.1,0.07,0.03},
        {Shape::PineCone,0.095,0.17,0.07,0.12},
        {Shape::CoconutCluster,0.30,0.48,0.16,3.2}};
    for(auto organ:organs)
        for(double scale:{0.8,1.})
            for(double pitch:{-1.5,0.,1.5}) pickup(organ,scale,pitch);
    std::puts("PASS inverted pickups, curled stems, mirrored nails, normals, winding and wetness");
}
