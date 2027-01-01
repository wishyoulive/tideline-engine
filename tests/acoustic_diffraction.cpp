// Propagation through known vertical profiles. No audio device or renderer.
#undef NDEBUG // Keep the checks active in optimized cross builds.
#include "audio/acoustics.h"
#include "audio/contact_sources.h"
#include "audio/moving_mesh.h"
#include "audio/rock_mesh.h"
#include "render/shorebird_mesh.h"
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <vector>

using namespace tl;
using namespace tl::acoustics;
namespace {
using Bands=std::array<float,kBands>;
constexpr V3 left{0,1,0},right{16,1,0};
constexpr MovingMesh::Wind calm{0,0,1,{1,0}};

PropSnapshot snapshot(AcousticScene scene,V3 a,V3 b){
    scene.surfSourceCount=1;
    scene.surfSources[0]={b.x,b.y,b.z,1,-1,{}};
    float listener[]{a.x,a.y,a.z};
    PropSnapshot p;
    assert(buildPropagationSnapshot(scene,listener,0,p) && p.surfCount==1);
    return p;
}

// Cancel spreading, HRTF and air absorption against an identical clear path.
Bands transmission(AcousticScene scene,V3 a=left,V3 b=right){
    scene.seaLevel=-100;
    auto p=snapshot(scene,a,b);
    scene.rockMesh=nullptr; scene.moving=nullptr; scene.heightAt=nullptr;
    scene.obstacleCount=0;
    auto clear=snapshot(scene,a,b);
    const auto& src=p.surf[0];
    const auto& ref=clear.surf[0];
    assert(src.delayL==ref.delayL && src.delayR==ref.delayR);
    Bands gains{};
    for(int k=0;k<kBands;++k){
        gains[k]=src.gain[0][k]/ref.gain[0][k];
        assert(gains[k]>0 && gains[k]<=1);
        assert(std::abs(gains[k]-src.gain[1][k]/ref.gain[1][k])<1e-6f);
    }
    return gains;
}

void expect(const char* what,Bands actual,Bands target,float tolerance=2.e-6f){
    for(int k=0;k<kBands;++k) if(std::abs(actual[k]-target[k])>tolerance){
        std::fprintf(stderr,"%s, %.0f Hz: got %.8f, expected %.8f\n",
                     what,kBandCenterHz[k],actual[k],target[k]);
        std::exit(1);
    }
}

// Independent pressure ratio for the known path excess and edge spacing.
Bands reference(double excess,double between=0){
    Bands gains{};
    for(int k=0;k<kBands;++k){
        double lambda=airSoundSpeed(20)/kBandCenterHz[k];
        double q=between>0?std::pow(5*lambda/between,2):0;
        double c3=between>0?(1+q)/(1./3+q):1;
        gains[k]=std::max(std::pow(10.,-1.4),1/std::sqrt(3+40*c3*excess/lambda));
    }
    return gains;
}

struct Ridge { float x,top; };
struct Terrain {
    std::array<Ridge,3> ridges{};
    static float height(void* user,float x,float){
        for(auto p:static_cast<Terrain*>(user)->ridges)
            if(std::abs(p.x-x)<.1f) return p.top;
        return 0;
    }
};

void rocks(AcousticRockMesh& mesh,std::initializer_list<Ridge> ridges){
    std::vector<float> v;
    std::vector<uint32_t> idx;
    for(auto p:ridges){
        for(V3 q:{V3{p.x,0,-2},V3{p.x,0,2},V3{p.x,p.top,0}}){
            idx.push_back(uint32_t(v.size()/12));
            v.insert(v.end(),{q.x,q.y,q.z,0,0,0,0,0,0,1,0,0});
        }
    }
    mesh.build(v,idx,{RockRec{}},{MaterialRec{}});
}

void addWall(MovingMesh& mesh,Ridge p,float mass=0){
    mesh.addTriangle({p.x,0,-2},{p.x,0,2},{p.x,p.top,0},mass);
}

void profiles(){
    const Bands open{1,1,1,1};
    const double side=std::hypot(4.,.4);
    const Bands one=reference(side+std::hypot(12.,.4)-16);
    const Bands two=reference(2*side+8-16,8);
    const double middle=2*std::hypot(4.,.25);
    const Bands three=reference(2*side+middle-16,middle);
    for(int i=0;i<kBands;++i) assert(three[i]<two[i] && two[i]<one[i]);
    constexpr Ridge a{4,1.4f},b{12,1.4f},low{8,1.2f},high{8,1.65f};

    AcousticScene sc;
    Terrain ground;
    sc.heightUser=&ground;
    sc.heightAt=Terrain::height;
    expect("clear ground",transmission(sc),open);
    ground.ridges={a};
    expect("one ridge",transmission(sc),one);
    ground.ridges={a,b};
    expect("two ridges",transmission(sc),two);
    ground.ridges={a,b,low};
    expect("hidden ridge",transmission(sc),two);
    ground.ridges={a,b,high};
    expect("three exposed ridges",transmission(sc),three);
    expect("reversed ridges",transmission(sc,right,left),three);

    // The excess of a sloped path uses all three physical segment lengths.
    const V3 raised{16,2,0};
    double span=std::hypot(8.,.5);
    auto slope=reference(std::hypot(4.,.65)+span+std::hypot(4.,.15)-std::hypot(16.,1.),span);
    ground.ridges={Ridge{4,1.65f},Ridge{12,2.15f}};
    expect("sloping terrain",transmission(sc,left,raised),slope);

    sc.heightAt=nullptr;
    AcousticRockMesh mesh;
    sc.rockMesh=&mesh;
    rocks(mesh,{{0,2},{16,2},{8,.9f}});
    expect("endpoint exclusion",transmission(sc),open);
    rocks(mesh,{{4,1.65f},{12,2.15f}});
    expect("sloping mesh",transmission(sc,left,raised),slope,.001f);
    rocks(mesh,{a});
    expect("single rock",transmission(sc),one,.001f);
    rocks(mesh,{a,b,low});
    expect("two rocks",transmission(sc),two,.001f);
    rocks(mesh,{a,high,b});
    expect("three rocks",transmission(sc),three,.001f);
    expect("reversed rocks",transmission(sc,right,left),three,.001f);
    rocks(mesh,{a});
    ground.ridges={b};
    sc.heightAt=Terrain::height;
    expect("rock and ridge",transmission(sc),two,.001f);

    MovingMesh moving;
    moving.begin({},calm);
    sc.moving=&moving;
    addWall(moving,high);
    expect("rock, ridge and moving wall",transmission(sc),three,.001f);
    moving.begin({},calm);
    addWall(moving,a);
    expect("coincident walls",transmission(sc),two,.001f);
    sc.rockMesh=nullptr; sc.heightAt=nullptr;
    expect("one moving wall",transmission(sc),one,.001f);
    addWall(moving,b);
    expect("two moving walls",transmission(sc),two,.001f);
    auto direct=transmission(sc);
    addWall(moving,{2,2},.09f);
    auto throughSheet=transmission(sc);
    assert(throughSheet[0]<direct[0] && throughSheet[3]<direct[3]);
    moving.begin({},calm);
    expect("cleared walls",transmission(sc),open);
    AcousticObstacle domes[]={{4,1,0,.25f,.4f,.25f},{12,1,0,.25f,.4f,.25f}};
    sc.obstacles=domes; sc.obstacleCount=2;
    expect("two analytic obstacles",transmission(sc),two);
    sc.obstacleCount=0;

    // A vertical ray sees the same cross section turned through 90 degrees.
    for(float y:{4.f,12.f})
        moving.addTriangle({-1,y,-2},{-1,y,2},{.4f,y,0});
    expect("vertical ray",transmission(sc,{0,0,0},{0,16,0}),two,.001f);
    std::printf("700 Hz pressure ratio, one edge %.5f, two %.5f, three %.5f\n",one[1],two[1],three[1]);
}

void canopyAndActors(){
    // Fill a cell and part of a second with transmitting organs. These
    // groups can be skipped only on solid rays, never on the first ray.
    MovingMesh mesh;
    MovingMesh::Node node{};
    node.quat[3]=node.scale=node.sizeM[0]=1;
    node.pos[0]=1;
    std::vector<float> v;
    for(V3 q:{V3{0,0,-1},V3{0,2,0},V3{0,0,1}})
        v.insert(v.end(),{q.x,q.y,q.z,0,0,0,0,0,0,0,1,0});
    constexpr uint32_t idx[]{0,1,2};
    for(int i=0;i<257;++i) mesh.addOrgan(v,idx,.2f);
    auto begin=[&](){ mesh.begin({&node,1},calm); };
    auto ray=[&](bool solids){
        AcousticGeometry::Hit h;
        return mesh.intersect(left,{1,0,0},16,h,solids)?h.t:0;
    };
    begin();
    assert(ray(true)==0 && ray(false)==1);

    // Actor triangles arrive after the canopy update. Moving, removing
    // and replacing them must work even when no foliage group is solid.
    for(int i=0;i<256;++i) addWall(mesh,{2,2},.2f);
    addWall(mesh,{3,2});
    assert(ray(true)==3);
    begin();
    addWall(mesh,{5,2});
    assert(ray(true)==5);
    begin();
    assert(ray(true)==0);

    // The live shorebird uses the same organ stream as foliage. Put its
    // body between leaves in the first group, then move and retire its node.
    std::vector<float> bird;
    std::vector<uint32_t> full,coarse;
    canopy::OrganMesh body{bird,full,coarse,1,0,1,1,1337};
    canopy::shorebirdPart(body,phys::fol::Shorebird::Body);
    auto birdIndex=mesh.partCount();
    mesh.addOrgan(bird,full,0);
    mesh.orderOrgan(0,1,.2f);
    mesh.orderOrgan(birdIndex,mesh.partCount(),0);
    mesh.orderOrgan(1,birdIndex,.2f);
    MovingMesh::Node poses[]{node,node};
    poses[1].pos[1]=1.01f;
    poses[1].pos[2]=.01f;
    for(float x:{4.f,6.f}){
        poses[1].pos[0]=x;
        mesh.begin(poses,calm);
        float t=ray(true);
        assert(ray(false)==1 && t>x-.08f && t<x-.04f);
    }
    poses[1].scale=0;
    mesh.begin(poses,calm);
    assert(ray(true)==0);
    mesh.trimCanopy(birdIndex);

    // A solid organ in the partial group must survive. Reordering or
    // changing a leaf to zero sheet mass rebuilds the mask on the next batch.
    for(int i=0;i<3;++i){ v[i*12]=3; v[i*12+10]=0; }
    mesh.addOrgan(v,idx,.2f);
    begin();
    assert(ray(false)==1 && ray(true)==4);
    mesh.trimCanopy(1);
    mesh.orderOrgan(0,1,0);
    begin();
    assert(ray(true)==1);
}

void bounds(){
    struct Probe final:AcousticGeometry {
        mutable unsigned calls=0;
        MovingMesh mesh;
        bool intersect(V3 o,V3 d,float limit,Hit& h,bool solid) const override {
            ++calls;
            return mesh.intersect(o,d,limit,h,solid);
        }
    } probe;
    AcousticScene sc;
    sc.moving=&probe;
    auto query=[&](){
        probe.calls=0;
        return localContact(sc,{right,ContactMaterial::Timber,1,1,0},left,{1,0,0},20).occlusion;
    };
    probe.mesh.begin({},calm);
    assert(query()==0 && probe.calls==1);
    for(int i=1;i<=70;++i) addWall(probe.mesh,{.05f*i,2},.0001f);
    float leaves=query();
    assert(probe.calls==33 && leaves<.01f);
    for(int i=0;i<50;++i) addWall(probe.mesh,{4+.22f*i,1.5f-.0007f*(i-25)*(i-25)});
    float screened=query();
    // 32 sheets, one solid query, up to four 16+9 lift searches and six legs.
    assert(screened>.5f && probe.calls<=139);
    unsigned calls=probe.calls;
    assert(query()==screened && calls==probe.calls);
    // Fill the terrain profile while both meshes add their own crests.
    AcousticRockMesh mesh;
    rocks(mesh,{{16,1.5f},{32,1.5f},{48,1.5f},{64,1.5f}});
    sc.rockMesh=&mesh;
    int samples=0;
    sc.heightUser=&samples;
    sc.heightAt=[](void* user,float,float){
        ++*static_cast<int*>(user);
        return 1.05f;
    };
    auto path=localContact(sc,{{128,1,0},ContactMaterial::Timber,1,1,0},left,{1,0,0},20);
    assert(samples==79 && path.occlusion>0 && path.occlusion<=1);
    std::printf("Dense contact profile, %u mesh queries, occlusion %.5f\n",calls,screened);
}
} // namespace

int main(){
    profiles();
    canopyAndActors();
    bounds();
    std::puts("PASS terrain and mesh diffraction, wildlife, sheet transmission and query budgets");
    return 0;
}
