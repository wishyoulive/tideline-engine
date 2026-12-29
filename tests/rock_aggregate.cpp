#include "world/rock_aggregate.h"
#include "world/rock_mesh.h"
#include "world/world.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <map>

using namespace tl;

static V3 unpack(F4 p) { return {p.x,p.y,p.z}; }

static World fixture() {
    World w;
    w.heights.resize(World::HM*World::HM);
    int x=0;
    for (uint32_t seed : {101u,303u,707u,808u}) {
        w.boulders.push_back({float(x),0,0.60f,0.50f,0.36f,0.27f,seed,3});
        x+=4;
    }
    buildRockSpecs(w);
    return w;
}

static void checkInterior(const World& w) {
    RNG random(35702);
    int materials=0, poreCount=0;
    for (const auto& r:w.rocks) {
        int minerals=0, interfaces=0, enclaves=0, empty=0;
        materials|=1<<int(r.ident.y);
        assert(r.mass.x>0 && r.mass.z>1750 && r.mass.z<3200);
        assert(!rockSolidLocal(r,unpack(r.cavity)));
        assert(rock::sample(r,unpack(r.cavity)).density==0);
        // The quick single-cell test agrees with a full nearest-site search
        // and the occupancy query, even far below the boulder surface.
        RockRec body=r;
        body.cavity=body.cavity2={};
        for (int i=0; i<8192; ++i) {
            V3 q{random.range(-0.24f,0.24f),random.range(-0.24f,0.24f),random.range(-0.24f,0.24f)};
            auto a=rock::sample(body,q);
            assert(a.mineral<4 && a.host<4 && a.porosity>=0 && a.porosity<1);
            assert(a.boundary>=0 && a.boundary<=1 && a.inclusion>=0 && a.inclusion<=1);
            assert(rockSolidLocal(body,q)==(a.density>0));
            if (!a.density) { assert(a.strength==0 && a.poreRadius>0); ++empty; continue; }
            assert(a.density>1000 && a.density<=3120 && a.strength>0 && a.strength<2);
            minerals|=1<<a.mineral;
            interfaces+=a.boundary>0.75f;
            enclaves+=a.inclusion>0.8f;
        }
        assert(minerals==15 && interfaces>50 && enclaves>10);
        if (int(r.ident.y)==MAT_BASALT) assert(empty>20);
        poreCount+=empty;
    }
    assert(materials==((1<<MAT_GRANITE)|(1<<MAT_GNEISS)|(1<<MAT_SANDSTONE)|(1<<MAT_BASALT)));
    std::printf("Four lithologies, 32768 interior samples and %d resolved pore samples.\n",poreCount);
}

static void checkIntegratedMass(const RockRec& r) {
    // Independent Cartesian cubature of one vesicular body. This includes
    // cavities, changing mineral density and the occupied outer envelope.
    constexpr int n=68;
    constexpr float side=2.8f/n;
    double density=0;
    int cells=0;
    for (int x=0; x<n; ++x) for (int y=0; y<n; ++y) for (int z=0; z<n; ++z) {
        V3 q{(x+0.5f)*side-1.4f,(y+0.5f)*side-1.4f,(z+0.5f)*side-1.4f};
        if (!rockSolidLocal(r,q)) continue;
        density+=rock::sample(r,q).density;
        ++cells;
    }
    double cellVolume=side*side*side*r.radiiRot.x*r.radiiRot.y*r.radiiRot.z;
    assert(std::abs(density*cellVolume/r.mass.y-1)<0.025);
    assert(std::abs(cells*cellVolume/r.mass.x-1)<0.025);
}

static void checkRotatedObstacle() {
    World w;
    w.heights.resize(World::HM*World::HM);
    w.boulders.push_back({0.125f,0.125f,1.8f,0.7f,0.3f,PI/2,0xffffffffu,3});
    buildRockSpecs(w);
    const auto& r=w.rocks[0];
    assert(r.ident.x<16777216.f);
    float x=0.125f,z=1.125f;
    assert(w.rockTopAt(x,z)>0 && w.rockTopAt(x,z)==rockTopAtWorld(r,x,z));
    buildMaterialTexture(w,w.matTex);
    assert(w.materialIndexAt(x,z)==int(r.ident.y));
    assert(!rockSolidLocal(r,{NAN,0,0}));
}

static void checkInsideRecovery(const World& w) {
    RockMesh mesh;
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    generateRockMeshData(w,vertices,indices);
    mesh.build(vertices,indices,w.rocks,w.materials);
    const auto& r=w.rocks[0];
    auto a=r.radiiRot;
    auto world=[&](V3 q) {
        return unpack(r.centerRad)+transformDir(rotY(a.w),vmul(unpack(a),q));
    };
    V3 p=world({0,0.35f,0}), up{0,1,0};
    RockMesh::Hit deep,outer,near;
    assert(rockSolidLocal(r,rock::localPoint(r,p)));
    assert(mesh.intersect(p,up,2,outer) && outer.rock==0);
    assert(mesh.overlap(p,0.005f,deep) && deep.rock==0 && deep.normal.y>0.999f);
    assert(std::abs(deep.t-outer.t-0.005f)<1e-5f && deep.t>0.05f);
    assert(!mesh.overlap(p+up*(deep.t+0.01f),0.005f,near));
    assert(mesh.overlap(p+up*(outer.t-0.002f),0.01f,near));
    assert(near.t>0.01f && near.normal.y>0);
    assert(!mesh.overlap(world(unpack(r.cavity)),0.001f,near));
}

static void checkBondLaw(const RockRec& r) {
    auto bed=rock::rockBed(r,{0.1f,0.2f,0.3f});
    auto cluster=rock::rockCell({1.23f,0.27f,0.13f},rock::rockClusterSeed(r));
    auto grain=rock::rockCell({3.45f,0.31f,0.77f},uint32_t(r.ident.x));
    cluster.offset={0.51f,0,0};
    cluster.gap=grain.gap=0.3f;
    auto bonded=rock::rockConstituents(r,bed,cluster,grain);
    grain.gap=0;
    auto boundary=rock::rockConstituents(r,bed,cluster,grain);
    assert(boundary.strength<bonded.strength && boundary.roughness>bonded.roughness);
    assert(boundary.porosity>bonded.porosity && boundary.density<bonded.density);
    RockRec cemented=r;
    cemented.clast.w=0.68f;
    assert(rock::rockConstituents(cemented,bed,cluster,grain).strength>boundary.strength);
}

static void checkFracture(World initial) {
    // Isolate the mineral effect at identical geometry, mass and tool work.
    World hard=initial, weak=initial;
    hard.rocks[0].mineralMix=mk4(1,0,0,0);
    weak.rocks[0].mineralMix=mk4(0,0,1,0);
    const auto& r=initial.rocks[0];
    V3 up{0,1,0};
    V3 point=unpack(r.centerRad)+up*(r.radiiRot.y*rockSurfaceRadius(r,up));
    auto quartz=fractureRock(hard,0,point,65);
    auto mica=fractureRock(weak,0,point,65);
    assert(quartz.massKg>0 && mica.massKg>quartz.massKg);
    assert(rockSurfaceRadius(weak.rocks[0],up)<rockSurfaceRadius(hard.rocks[0],up));

    World w=initial;
    auto result=fractureRock(w,0,point,65);
    assert(result.massKg>0 && w.clasts.size()==5);
    assert(w.rocks[0].mass.z!=r.mass.z);
    double sum=w.rocks[0].mass.y;
    std::vector<float> v;
    std::vector<uint32_t> idx;
    for (const auto& clast:w.clasts) {
        sum+=clast.massKg;
        assert(rockSolidLocal(r,clast.sourceQ));
        assert(!rockSolidLocal(w.rocks[0],clast.sourceQ));
        generateRockClastMeshData(w,clast,v,idx);
        assert(idx.size()==60 && v.size()==12*idx.size());
        V3 mean{};
        for (size_t k=0; k<idx.size(); ++k) {
            assert(idx[k]==k);
            const float* p=&v[12*k];
            assert(p[10]==clast.parent && p[11]==-2);
            V3 local{p[6],p[7],p[8]}, offset{p[0],p[1],p[2]};
            assert(length(vmul(local-clast.sourceQ,unpack(r.radiiRot))-offset)<1e-6f);
            mean+=offset;
        }
        assert(length(mean)<1e-5f);
    }
    assert(std::abs(sum-r.mass.y)<1e-3);
    generateRockMeshData(w,v,idx,false);
    assert(v.size()/12<idx.size()/2);
    // Both sides of each adaptive edge must be present and oppositely wound.
    std::map<std::pair<uint32_t,uint32_t>,int> edges;
    int exposed=0;
    for (size_t t=0; t<idx.size(); t+=3) {
        auto first=&v[12*idx[t]];
        assert(first[11]!=-2);
        if (first[10]!=0 || first[11]<0) continue;
        for (int k=0; k<3; ++k) {
            auto a=idx[t+k], b=idx[t+(k+1)%3];
            assert(a!=b);
            ++edges[std::make_pair(a,b)];
            assert(edges.at(std::make_pair(a,b))==1);
            const float* p=&v[12*a];
            assert(p[9]>=0.25f && p[9]<=1 && p[10]==0);
            V3 q{p[6],p[7],p[8]};
            assert(length(q-rock::localPoint(r,{p[0],p[1],p[2]}))<1e-5f);
            if (p[11]>0.9f) {
                auto old=rock::sample(r,q), now=rock::sample(w.rocks[0],q);
                assert(now.density==old.density && now.mineral==old.mineral);
                ++exposed;
            }
        }
    }
    assert(exposed>30);
    for (auto item:edges) assert(edges.count({item.first.second,item.first.first})==1);
    RockMesh mesh;
    mesh.build(v,idx,w.rocks,w.materials);
    RockMesh::Hit hit;
    V3 eye{0,2,0};
    assert(mesh.intersect(eye,-up,3,hit) && hit.rock==0);
    auto local=rock::sample(r,rock::localPoint(r,eye-up*hit.t));
    assert(hit.porosity==local.porosity && hit.resistivity>0);
    // Visual detail must leave mass, coordinates and break response unchanged.
    initial.boulders[0].subdiv=5;
    assert(fractureRock(initial,0,point,65).massKg==result.massKg);
    assert(!std::memcmp(&initial.rocks[0],&w.rocks[0],sizeof(RockRec)));
}

int main() {
    World w=fixture();
    checkInterior(w);
    checkIntegratedMass(w.rocks[2]);
    checkRotatedObstacle();
    checkBondLaw(w.rocks[0]);
    checkInsideRecovery(w);
    checkFracture(w);
    std::puts("Aggregate composition, bonds, fracture, mesh closure, acoustic hits and chip coordinates passed.");
}
