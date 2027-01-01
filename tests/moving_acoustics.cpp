// CPU regression for posed triangle occlusion. No device or audio driver required.
#include "audio/acoustics.h"
#include "audio/contact_sources.h"
#include "audio/moving_mesh.h"
#include "render/foliage_geometry.h"
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;
using Node=MovingMesh::Node;
using Hit=AcousticGeometry::Hit;
namespace {
constexpr MovingMesh::Wind calm{0,0,1,{1,0}};
constexpr uint32_t tri[]{0,1,2};

Node at(float x,float y,float z){
    Node n{};
    n.pos[0]=x; n.pos[1]=y; n.pos[2]=z;
    n.scale=n.quat[3]=n.sizeM[0]=1;
    return n;
}

std::array<float,36> triangle(V3 a,V3 b,V3 c,float tissue=0){
    std::array<float,36> v{};
    size_t i=0;
    for(V3 p:{a,b,c}){
        v[i]=p.x; v[i+1]=p.y; v[i+2]=p.z;
        v[i+10]=tissue;
        i+=12;
    }
    return v;
}

void canopyPose(){
    MovingMesh m;
    Node nodes[]{at(2,1,0)};
    auto leaf=triangle({0,0,-1},{0,1,0},{0,0,1},1);
    m.addOrgan(leaf,tri,0.34f);
    auto ray=[&](float z=0){
        Hit h{};
        m.intersect({0,1.7f,z},{1,0,0},4,h);
        return h;
    };
    m.begin(nodes,calm);
    assert(!ray(0.7f).t); // inside its bounds, outside the blade
    assert(ray().t==2 && ray().normal.x==-1 && ray().kgM2==0.34f);
    assert(ray().t==2); // already posed
    auto gust=calm;
    gust.speed=15;
    m.begin(nodes,gust);
    assert(ray().t>2.05f);
    nodes[0].scale=-1; // detached bodies no longer bend
    m.begin(nodes,gust);
    assert(ray().t==2);
    nodes[0].pos[2]=1;
    m.begin(nodes,gust);
    assert(!ray().t && ray(1).t==2);
    nodes[0].scale=0;
    m.begin(nodes,gust);
    assert(!ray(1).t);
    nodes[0]=at(2,1,0);
    m.inspection(triangle({1,0,-1},{1,1,0},{1,0,1},5),tri);
    m.begin(nodes,calm,nullptr,nullptr,0);
    assert(ray().t==3); // visible close-up replaces the original
    m.begin(nodes,calm);
    assert(ray().t==2);
    m.clearCanopy();
    m.begin(nodes,calm);
    assert(!ray().t);
    m.addOrgan(triangle({-1,0,-1},{0,0,1},{1,0,-1},1),tri);
    auto high=[](const void*,float,float,float){ return 9.f; };
    m.begin(nodes,calm,nullptr,high);
    Hit hit;
    // Raised well outside the rest-pose sphere, even after a first miss.
    assert(!m.intersect({2,2,0},{0,-1,0},2,hit));
    assert(m.intersect({2,10,0},{0,-1,0},2,hit) && std::abs(hit.t-0.997f)<1e-6f);
}

void canopyEdit(){
    MovingMesh m;
    Node nodes[]{at(2,1,0),at(2,1,0)};
    auto blade=triangle({0,0,-1},{0,1,0},{0,0,1},1);
    // Fill more than one page, then exercise both a short and a long trim.
    for(int i=0;i<6000;++i) m.addOrgan(blade,tri,0.1f);
    uint32_t retained=m.partCount();
    m.inspection(triangle({1,0,-1},{1,1,0},{1,0,1},5),tri);
    m.trimCanopy(retained);
    for(int i=0;i<3;++i) blade[12*i+8]=1;
    m.addOrgan(blade,tri,0.2f);
    // Both leaves lie in the same plane. A new, earlier spatial bin
    // must win the tie even though its vertices came last.
    m.orderOrgan(retained,m.partCount(),0.7f);
    m.orderOrgan(0,retained,0.5f);
    auto ray=[&]{
        Hit h{};
        m.begin(nodes,calm,nullptr,nullptr,0);
        assert(m.intersect({0,1.7f,0},{1,0,0},4,h) && h.t==2);
        return h.kgM2;
    };
    assert(ray()==0.7f);
    // A removed inspection must no longer hide the source organ.
    nodes[1].pos[0]=3;
    assert(ray()==0.5f);
    m.trimCanopy(1);
    m.orderOrgan(0,1,0.8f);
    assert(ray()==0.8f);
}

void timber(){
    MovingMesh m;
    Node nodes[]{at(0,0,0),at(2,1,0)};
    nodes[0].quat[1]=nodes[0].quat[3]=std::sqrt(0.5f);
    float tube[]{1,0.5f,1,1,1.f/256}; // child's bottom ring uses parent yaw
    m.addTubes(triangle({1,0,0},{0,0,1},{0,1,0},-1),tri,tube);
    m.begin(nodes,calm);
    Hit h;
    assert(m.intersect({0,1.2f,-0.3f},{1,0,0},5,h) && std::abs(h.t-2.5f)<1e-6f);
    nodes[1].sizeM[0]=2; // snapped joint, independent rigid piece
    nodes[1].scale=-1;
    m.begin(nodes,calm);
    assert(!m.intersect({0,1.2f,-0.3f},{1,0,0},5,h));
    assert(m.intersect({0,1.2f,0.3f},{1,0,0},5,h));
    assert(!m.intersect({0,1.2f,0.3f},{1,0,0},2,h));
}

void frond(){
    // Every triangle of a generated palm, including all leaflet seams and
    // the last partial group, must survive partitioning and two-sided tracing.
    std::vector<float> vertices;
    std::vector<uint32_t> full,coarse;
    canopy::OrganMesh leaf{vertices,full,coarse,0,0,3.6f,1.1f,1337};
    leaf.palm(0.5f);
    MovingMesh mesh;
    mesh.addOrgan(vertices,full,0.34f);
    Node nodes[]{at(0,0,0)};
    mesh.begin(nodes,calm);
    auto point=[&](size_t i){
        auto v=vertices.data()+12*full[i];
        return V3{v[0],v[1],v[2]};
    };
    for(size_t i=0;i<full.size();i+=3){
        V3 a=point(i),b=point(i+1),c=point(i+2);
        V3 centre=(a+b+c)/3, normal=normalize(cross(b-a,c-a));
        for(float sign:{-1.f,1.f}){
            Hit h;
            assert(mesh.intersect(centre+normal*(sign*0.005f),normal*(-sign),0.0051f,h));
        }
    }
}

void fragments(){
    MovingMesh m;
    phys::RoundBody bodies[1]{};
    auto& b=bodies[0];
    b.pos[0]=3; b.pos[1]=1;
    auto rest=triangle({0,-1,-1},{0,1,0},{0,-1,1});
    uint32_t first[]{0,3};
    auto update=[&](){
        m.begin({},calm);
        m.addClasts(bodies,rest,first);
    };
    update();
    Hit h;
    assert(m.intersect({0,1,0},{1,0,0},5,h) && h.t==3);
    m.addTriangle({1,0,-1},{1,2,0},{1,0,1});
    assert(m.intersect({0,1,0},{1,0,0},5,h) && h.t==1); // nearer hand
    b.quat[1]=b.quat[3]=std::sqrt(0.5);
    update();
    assert(!m.intersect({0,1,0},{1,0,0},5,h));
    assert(m.intersect({3,1,-2},{0,0,1},5,h) && h.t==2 && h.normal.z<0);
    b.stowed=true;
    update();
    assert(!m.intersect({3,1,-2},{0,0,1},5,h));
}

void propagation(){
    struct Probe final : AcousticGeometry {
        mutable int calls=0;
        MovingMesh mesh;
        bool intersect(V3 o,V3 d,float lim,Hit& hit,bool solid) const override {
            ++calls;
            return mesh.intersect(o,d,lim,hit,solid);
        }
    } probe;
    AcousticScene scene{};
    scene.seaLevel=-100;
    scene.surfSourceCount=1;
    scene.surfSources[0]={4,1,0,1,-1,{}};
    float listener[]{0,1,0};
    auto snapshot=[&](){
        acoustics::PropSnapshot out;
        assert(acoustics::buildPropagationSnapshot(scene,listener,0,out));
        return out;
    };
    auto contact=[&](){
        return localContact(scene,{{4,1,0},ContactMaterial::Timber,2,1,0},{0,1,0},{1,0,0},20);
    };
    auto clear=snapshot();
    assert(contact().occlusion==0);
    scene.moving=&probe;
    auto& mesh=probe.mesh;
    mesh.begin({},calm);
    mesh.addTriangle({1,0,-1},{1,2,0},{1,0,1},0.12f);
    auto thin=snapshot();
    auto g=[&](int b){ return thin.surf[0].gain[0][b]/clear.surf[0].gain[0][b]; };
    assert(g(0)<1 && g(0)>g(3) && g(3)>0);
    float sheet=contact().occlusion;
    mesh.addTriangle({2,-2,-3},{2,4,0},{2,-2,3});
    auto solid=snapshot();
    assert(sheet>0 && contact().occlusion>sheet);
    assert(solid.surf[0].gain[0][1]<thin.surf[0].gain[0][1]);
    assert(solid.meanReflect!=clear.meanReflect);
    AudioEngine audio;
    assert(audio.init());
    audio.updateAcousticScene(scene,listener,0);
    int before=probe.calls;
    std::array<float,4096> samples{};
    audio.renderOffline(samples.data(),samples.size()/2);
    assert(before==probe.calls); // no scene pointers dereferenced by the mixer
    mesh.begin({},calm);
    auto restored=snapshot();
    assert(contact().occlusion==0);
    for(int b=0;b<acoustics::kBands;++b)
        assert(restored.surf[0].gain[0][b]==clear.surf[0].gain[0][b]);

    // A submerged fragment blocks only the first leg of the bottom bounce.
    scene.seaLevel=2;
    scene.surfSources[0].y=2;
    scene.heightAt=[](void*,float,float){ return -2.f; };
    auto bottom=snapshot();
    assert(bottom.underwater && bottom.tapCount==1);
    mesh.addTriangle({1,-1,-1},{1,-0.5f,0},{1,-1,1});
    auto screened=snapshot();
    assert(screened.tapCount==0);
    assert(screened.surf[0].gain[0][2]==bottom.surf[0].gain[0][2]);
}
} // namespace

int main(){
    canopyPose();
    canopyEdit();
    frond();
    timber();
    fragments();
    propagation();
    std::puts("Posed foliage, joint rings, clast motion, sheets, occlusion and snapshot isolation passed");
}
