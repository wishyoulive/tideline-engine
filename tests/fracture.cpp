#include "world/world.h"
#include "world/rock_mesh.h"
#include <cassert>
#include <cstdio>
#include <cstring>

using namespace tl;

int main() {
    World w;
    w.heights.resize(World::HM*World::HM);
    w.boulders.push_back({0,0,0.58f,0.46f,0.32f,0.3f,123,4});
    buildRockSpecs(w);
    RockRec& rock=w.rocks.front();
    // Place one sealed pocket directly below the intended strike.
    rock.cavity=mk4(0,0.4f,0,0.12f);
    rock.cavity2={};
    buildMaterialTexture(w,w.matTex);
    World original=w;
    RockMesh mesh;
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    auto rebuild=[&](const World& source) {
        generateRockMeshData(source,vertices,indices);
        mesh.build(vertices,indices,source.rocks,source.materials);
    };
    rebuild(w);
    V3 eye{0,2,0},down{0,-1,0};
    RockMesh::Hit hit;
    assert(mesh.intersect(eye,down,3,hit) && hit.rock==0 && hit.material==int(rock.ident.y));
    float t0=hit.t,top0=w.rockTopAt(0,0);
    V3 start=eye+down*t0;
    assert(!fractureRock(w,99,start,100).massKg);
    assert(!fractureRock(w,0,start,0).massKg);
    assert(!fractureRock(w,0,eye,100).massKg);
    assert(!fractureRock(w,0,{NAN,0,0},100).massKg);
    assert(!std::memcmp(&rock,&original.rocks[0],sizeof rock));
    assert(w.clasts.empty());
    World weak=w;
    float weakMass=fractureRock(weak,0,start,30).massKg;
    float mass0=rock.mass.y;
    float vented=0;
    std::vector<V3> strikes;
    for(int k=0;k<4;++k) {
        V3 point=eye+down*hit.t;
        auto result=fractureRock(w,0,point,240);
        assert(result.massKg>0);
        if(k==0) assert(result.massKg>weakMass && weakMass>0);
        vented+=result.ventedAirKg;
        strikes.push_back(point);
        rebuild(w);
        assert(mesh.intersect(eye,down,3,hit));
        assert(hit.t>t0 && hit.rock==0);
        assert(w.rockTopAt(0,0)<top0);
        assert(!mesh.overlap(start,0.01f,hit));
    }
    auto a=rock.radiiRot;
    float air=1.225f*4*PI/3*0.12f*0.12f*0.12f*a.x*a.y*a.z;
    assert(std::fabs(vented-air)<1e-6f && rock.pad[0].w==1);
    float mass=rock.mass.y;
    assert(w.clasts.size()==5*strikes.size());
    for(auto& f:w.clasts) {
        mass+=f.massKg;
        assert(f.parent==0 && f.radius>0 && f.center.y>=0);
    }
    assert(std::fabs(mass0-mass)<1e-3f);
    assert(std::fabs(rock.mass.y-rock.mass.x*rock.mass.z)<1e-4f);
    for(auto p:strikes) assert(fractureRock(original,0,p,240).massKg>0);
    assert(!std::memcmp(&rock,&original.rocks[0],sizeof rock));
    // Regional edits must match a fresh full shoreline material bake.
    buildMaterialTexture(w,w.matTex,&rock);
    buildMaterialTexture(original,original.matTex);
    assert(w.matTex==original.matTex);
    auto saved=vertices;
    rebuild(original);
    assert(vertices==saved);
    // A loose chip keeps its material and collides, but cannot be mistaken
    // for the parent boulder by the tool.
    auto fragment=w.clasts.front();
    V3 ray=fragment.center+V3{0,fragment.radius,0};
    assert(mesh.intersect(ray,down,fragment.radius*2,hit));
    assert(hit.rock==-1 && hit.material==int(rock.ident.y));
    // Fill all remaining cut records at different points on the equator.
    for(int i=4;i<15;++i) {
        float theta=TAU*float(i-4)/11.f;
        V3 d{std::cos(theta),0,std::sin(theta)};
        auto a=rock.radiiRot;
        float r=rockSurfaceRadius(rock,d);
        V3 p=V3{rock.centerRad.x,rock.centerRad.y,rock.centerRad.z}+V3{
            a.x*d.x*std::cos(a.w)+a.z*d.z*std::sin(a.w),0,
            -a.x*d.x*std::sin(a.w)+a.z*d.z*std::cos(a.w)}*r;
        assert(fractureRock(w,0,p,50).massKg>0);
        if(i==14) assert(fractureRock(w,0,p,50).massKg==0);
    }
    assert(rock.pad[0].z==15 && w.clasts.size()==75);
    buildRockSpecs(w);
    assert(w.clasts.empty() && w.rocks[0].pad[0].z==0);
    std::puts("Rock fracture, contact geometry, trapped air, mass balance and replay passed.");
}
