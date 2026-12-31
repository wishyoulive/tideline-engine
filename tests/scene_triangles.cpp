#include "render/scene_triangles.h"
#include "world/rock_mesh.h"
#include "world/world.h"
#include <array>
#include <cassert>
#include <cstdio>

namespace {
using namespace tl;
using Face=std::array<float,9>;

Face positions(V3 a,V3 b,V3 c){
    return {a.x,a.y,a.z,b.x,b.y,b.z,c.x,c.y,c.z};
}

void checkGrid(){
    World w;
    w.heights.assign(World::HM*World::HM,3.25f);
    RockMesh mesh;
    SceneTriangles s;
    constexpr float x[]{-7,-4,-2,0,0.5f,2.5f,5};
    constexpr float z[]{-5,-2.5f,-0.5f,0,2,6};
    const V3 centre{0.25f,400,-0.25f};
    constexpr size_t bytes=16*sizeof(V3)+18*3*sizeof(uint32_t);
    assert(s.gather(w,mesh,x,z,centre,2.25f,bytes));
    assert(s.groundTriangles==18 && s.bytes()==bytes && s.vertices.size()==16);
    for(int j=0;j<4;++j) for(int i=0;i<4;++i){
        auto p=s.vertices[4*j+i];
        assert(p.x==x[i+2] && p.z==z[j+1] && p.y==3.25f);
        if(i==3 || j==3) continue;
        const uint32_t n=4*j+i;
        const uint32_t faces[]{n,n+1,n+4,n+1,n+5,n+4};
        assert(std::equal(faces,faces+6,s.indices.begin()+6*(j*3+i)));
    }
    // An excavation is visible in both a partially covered cell and
    // its neighbour. Use the same bilinear values as the finest grid.
    const int edit=511*World::HM+512;
    w.heights[edit]-=1;
    assert(s.gather(w,mesh,x,z,centre,0.5f,bytes));
    assert(s.groundTriangles==18 && s.vertices[6].y==2.25f && s.vertices[5].y==2.75f);
    assert(!s.gather(w,mesh,x,z,centre,0.5f,bytes-1));
    assert(s.vertices.empty() && s.indices.empty() && !s.groundTriangles);
    assert(!s.gather(w,mesh,x,z,{90,0,90},1,bytes));
    assert(!s.gather(w,mesh,x,z,centre,0,bytes));
    assert(!s.gather(w,mesh,x,z,{0,NAN,0},1,bytes));
    const float bad[]{1,2,2,3};
    assert(!s.gather(w,mesh,bad,z,centre,1,bytes));
    assert(!s.gather(w,mesh,x,{},centre,1,bytes));
    w.heights[edit]=NAN;
    assert(!s.gather(w,mesh,x,z,centre,2.25f,bytes));
    assert(!s.bytes());
}

void checkCrossing(){
    // All three vertices are outside the request. The middle still casts a shadow.
    World w;
    w.materials.resize(1);
    w.rocks.resize(1);
    std::vector<float> stream(36);
    stream[0]=-2; stream[2]=-2;
    stream[12]=2; stream[14]=-2;
    stream[26]=2;
    RockMesh mesh;
    mesh.build(stream,{0,1,2},w.rocks,w.materials);
    constexpr float axis[]{4,5};
    SceneTriangles s;
    assert(s.gather(w,mesh,axis,axis,{},0.1f,128,stream));
    assert(s.rockTriangles==1 && s.clastTriangles==1 && !s.groundTriangles);
    assert(s.vertices.size()==3 && s.indices.size()==6);
    int calls=0;
    auto stop=[&](V3,V3,V3,int,int){++calls; return false;};
    assert(mesh.visitTriangles({-1,1,-1},{1,2,1},stop) && calls==0);
    assert(!mesh.visitTriangles({-1,-1,-1},{1,1,1},stop) && calls==1);
    assert(!s.gather(w,mesh,axis,axis,{},0.1f,128,std::span(stream).first(35)));
    assert(!s.bytes() && !s.rockTriangles && !s.clastTriangles);
    stream[12]=INFINITY;
    assert(!s.gather(w,mesh,axis,axis,{},0.1f,128,stream));
    assert(!s.bytes());
    stream.assign(36,0);
    assert(!s.gather(w,RockMesh{},axis,axis,{},1,128,stream));
}

void checkScene(){
    World w;
    w.heights.resize(World::HM*World::HM);
    w.boulders={{0,0,0.8f,0.64f,0.72f,0.21f,101,3},{5,4,1,1,0.7f,0.18f,303,3}};
    buildMaterialTable(w.materials);
    buildRockSpecs(w);
    RockMesh mesh;
    GravelGeometry gravel;
    std::vector<float> raster,clasts;
    std::vector<uint32_t> indices;
    constexpr float axis[]{-25,-2,0,1,3,25};
    constexpr size_t budget=8u<<20;
    SceneTriangles s;
    auto rebuild=[&](){
        generateRockMeshData(w,raster,indices,false,&gravel);
        mesh.build(raster,indices,w.rocks,w.materials,&gravel);
    };
    auto compare=[&](V3 centre,float radius){
        assert(s.gather(w,mesh,axis,axis,centre,radius,budget,clasts));
        assert(s.groundTriangles+s.rockTriangles+s.gravelTriangles+s.clastTriangles==s.indices.size()/3);
        for(auto i:s.indices) assert(i<s.vertices.size());
        // Compare actual visible triangles, not only their count. Retain
        // winding while ignoring the order imposed by the BVH partition.
        std::vector<Face> expected,actual;
        auto keep=[&](V3 a,V3 b,V3 c) {
            auto lo=vmin(a,vmin(b,c)),hi=vmax(a,vmax(b,c));
            if(lo.x>centre.x+radius || lo.z>centre.z+radius ||
               hi.x<centre.x-radius || hi.z<centre.z-radius) return;
            auto n=cross(b-a,c-a);
            if(dot(n,n)>0) expected.push_back(positions(a,b,c));
        };
        auto point=[](const auto& v,size_t i){return V3{v[i],v[i+1],v[i+2]};};
        for(size_t i=0;i<indices.size();i+=3)
            keep(point(raster,12*indices[i]),point(raster,12*indices[i+1]),point(raster,12*indices[i+2]));
        for(size_t i=0;i<clasts.size();i+=36)
            keep(point(clasts,i),point(clasts,i+12),point(clasts,i+24));
        for(size_t i=s.groundTriangles*3;i<s.indices.size();i+=3)
            actual.push_back(positions(s.vertices[s.indices[i]],s.vertices[s.indices[i+1]],s.vertices[s.indices[i+2]]));
        std::sort(expected.begin(),expected.end());
        std::sort(actual.begin(),actual.end());
        assert(expected==actual);
    };
    rebuild();
    compare({},2);
    const auto before=s.rockTriangles;
    assert(before>0);
    const auto& r=w.rocks[0];
    V3 point{r.centerRad.x,r.centerRad.y+r.radiiRot.y*rockSurfaceRadius(r,{0,1,0}),r.centerRad.z};
    assert(fractureRock(w,0,point,65).massKg>0);
    rebuild();
    for(const auto& fragment:w.clasts){
        std::vector<float> local;
        std::vector<uint32_t> ids;
        generateRockClastMeshData(w,fragment,local,ids);
        for(auto i:ids){
            const auto v=local.data()+12*i;
            clasts.insert(clasts.end(),v,v+12);
            clasts[clasts.size()-12]+=fragment.center.x;
            clasts[clasts.size()-11]+=fragment.center.y;
            clasts[clasts.size()-10]+=fragment.center.z;
        }
    }
    compare({},2);
    assert(s.rockTriangles>before && s.clastTriangles>0);
    const auto after=s.rockTriangles;
    // Settle one rock, lower the gravel and move every chip independently.
    // The other boulder's baked positions must remain unchanged.
    const float bakedY=w.rocks[0].centerRad.y;
    w.rocks[0].centerRad.y-=0.42f;
    for(auto& p:gravel.pieces) p.offset=-0.01f;
    mesh.refitVertical(w.rocks,1,&gravel);
    for(size_t i=0;i<raster.size();i+=12){
        if(raster[i+11]<0) raster[i+1]-=0.01f;
        else if(raster[i+10]==0) raster[i+1]+=w.rocks[0].centerRad.y-bakedY;
    }
    for(size_t i=0;i<clasts.size();i+=12){
        clasts[i]+=8.25f;
        clasts[i+1]-=0.7f;
    }
    compare({},2);
    assert(s.rockTriangles==after && !s.clastTriangles);
    compare({8.25f,0,0},1);
    assert(s.clastTriangles>0 && !s.rockTriangles);
    compare({0,0,1},20);
    assert(s.rockTriangles>after && s.gravelTriangles && s.clastTriangles);
    const auto bytes=s.bytes();
    const auto original=s.indices;
    const auto originalPoints=s.vertices;
    // The conservative reservation and the exact count path must agree.
    assert(s.vertices.capacity()*sizeof(V3)+s.indices.capacity()*sizeof(uint32_t)<=budget);
    assert(!s.gather(w,mesh,axis,axis,{0,0,1},20,bytes-1,clasts));
    assert(!s.bytes() && !s.rockTriangles && !s.groundTriangles && !s.gravelTriangles && !s.clastTriangles);
    assert(s.gather(w,mesh,axis,axis,{0,0,1},20,bytes,clasts));
    assert(s.bytes()==bytes && s.indices==original);
    assert(std::equal(originalPoints.begin(),originalPoints.end(),s.vertices.begin(),s.vertices.end(),
        [](V3 a,V3 b){return a.x==b.x && a.y==b.y && a.z==b.z;}));
    std::printf("Rock faces %u before, %u after cutting, %u gravel, %u chips, %zu bytes\n",
                before,after,s.gravelTriangles,s.clastTriangles,bytes);
}
} // namespace

int main(){
    checkGrid();
    checkCrossing();
    checkScene();
    std::puts("PASS clipped scene triangles, edits, BVH refit, clast motion and exact budget limits");
}
