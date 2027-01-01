// CPU coverage of each shape used by Renderer::rebuildFoliageMesh.
#include "render/foliage_geometry.h"
#include <array>
#include <cassert>
#include <cstdio>

using namespace tl;
using phys::fol::LeafShape;

namespace {
struct Sample {
    LeafShape shape;
    float length, width;
    float areaFraction; // one-sided lamina area divided by L*W
};

struct Mesh {
    std::vector<float> vertices;
    std::vector<uint32_t> full, coarse;

    void build(const Sample& sample, uint32_t seed, uint32_t leaf) {
        vertices.clear();
        full.clear();
        coarse.clear();
        canopy::OrganMesh organ{vertices, full, coarse, 113, 19,
                                sample.length, sample.width, seed};
        organ.make(sample.shape,leaf);
    }

    V3 vertex(uint32_t i) const {
        size_t k=size_t(i)*12;
        assert(k+11<vertices.size());
        return {vertices[k],vertices[k+1],vertices[k+2]};
    }

    double area(const std::vector<uint32_t>& indices) const {
        assert(!indices.empty() && indices.size()%3==0);
        double sum=0;
        for(size_t j=0;j<indices.size();j+=3) {
            V3 a=vertex(indices[j]),b=vertex(indices[j+1]),c=vertex(indices[j+2]);
            float area=0.5f*length(cross(b-a,c-a));
            assert(area>1e-11f && std::isfinite(area));
            sum+=area;
        }
        return sum;
    }

    void validate() const {
        assert(vertices.size()%12==0 && coarse.size()<=full.size());
        for(size_t j=0;j<vertices.size();j+=12) {
            const float* p=vertices.data()+j;
            for(int i=0;i<12;++i) assert(std::isfinite(p[i]));
            assert(std::abs(length(V3{p[3],p[4],p[5]})-1)<1e-5);
            assert(p[8]==113 && p[9]==19 && p[11]>=0 && p[11]<=1);
        }
    }
};
} // namespace

int main() {
    constexpr int variants=1000;
    std::array<double,4> area{}, distant{};
    Mesh mesh, replay;
    uint32_t rng=2137;
    auto random=[&]() {
        rng=1664525u*rng+1013904223u;
        return (rng>>8)*(1.0f/16777216);
    };
    for(int i=0;i<variants;++i) {
        float palm=2.65f+random()*1.75f;
        float leaf=0.13f+random()*0.12f;
        float pine=0.38f+random()*0.34f;
        const Sample shapes[]={
            {LeafShape::GrassBlade,0.40f+0.82f*random(),0.020f+0.014f*random(),0.62f},
            {LeafShape::BroadLeaf,leaf,leaf*(0.62f+0.28f*random()),0.68f},
            {LeafShape::PalmFrond,palm,palm*(0.27f+0.08f*random()),0.52f},
            {LeafShape::PineCluster,pine,pine*(i%2?.72f:.50f),.68f},
            {LeafShape::FlowerCluster,0.075f+0.055f*random(),0.07f+0.05f*random(),0},
            {LeafShape::SeedHead,0.42f+0.26f*random(),0.03f,0},
            {LeafShape::CoconutCluster,0.38f+0.17f*random(),0.30f,0},
            {LeafShape::PineCone,0.13f+0.08f*random(),0.095f,0}
        };
        for(const Sample& sample:shapes) {
            uint32_t seed=(rng^uint32_t(i))|1u;
            mesh.build(sample,seed,i%19);
            mesh.validate();
            double full=mesh.area(mesh.full), coarse=mesh.area(mesh.coarse);
            if(i<64 && (sample.shape==LeafShape::CoconutCluster || sample.shape==LeafShape::PineCone)) {
                Mesh held;
                canopy::OrganMesh organ{held.vertices,held.full,held.coarse,113,19,
                                        sample.length,sample.width,seed};
                bool coconut=sample.shape==LeafShape::CoconutCluster;
                organ.fruit(coconut,true);
                held.validate();
                double area=held.area(held.full);
                assert(area>0.98*full && area<6*full);
                assert(held.full.size()>mesh.full.size()*8 && held.full.size()<60000);
                double distantArea=held.area(held.coarse);
                assert(distantArea>0.7*area && distantArea<1.10*area);
                unsigned scales=0;
                for(size_t off=0;off<held.vertices.size();off+=12)
                    scales+=held.vertices[off+10]==8.25f;
                assert(coconut?scales==0:scales==3*86*9);
            }
            if(sample.shape==LeafShape::PineCluster) {
                // Pairs sharing a sheath must diverge out of plane.
                unsigned checked=0;
                for(size_t j=0;j+5<mesh.full.size();j+=3) {
                    auto* q=mesh.full.data()+j;
                    if(q[0]!=q[3] || q[1]!=q[4]) continue;
                    V3 a=mesh.vertex(q[0]),axis=mesh.vertex(q[1])-a;
                    V3 n=normalize(cross(axis,mesh.vertex(q[2])-a));
                    V3 m=normalize(cross(axis,mesh.vertex(q[5])-a));
                    assert(dot(n,m)<0.99f);
                    ++checked;
                }
                assert(checked>0);
            }
            if(i%64==0) {
                replay.build(sample,seed,i%19);
                assert(mesh.full==replay.full && mesh.coarse==replay.coarse);
                assert(mesh.vertices==replay.vertices);
            }
            if(sample.areaFraction==0) continue;
            // Compare to botany's leaf-area convention, not to a screenshot.
            double reference=sample.areaFraction*sample.length*sample.width;
            assert(full/reference>0.80 && full/reference<1.20);
            size_t index=size_t(sample.shape);
            area[index]+=full/reference/variants;
            distant[index]+=coarse/reference/variants;
        }
    }
    for(size_t i=0;i<area.size();++i) {
        std::printf("shape %zu mean area ratio %.4f, coarse %.4f\n",i,area[i],distant[i]);
        assert(std::abs(area[i]-1)<0.05 && std::abs(distant[i]-1)<0.09);
    }
    std::puts("PASS 8000 organs, 128 held clusters, both index streams, area, normals and deterministic replay");
}
