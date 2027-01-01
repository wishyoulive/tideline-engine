#include "forest_projection.h"
#include "physics/engine/plant_archive.h"
#include "physics/engine/tree_form.h"
#include "physics/engine/woody_contact.h"
#include "render/foliage_geometry.h"
#include <cassert>
#include <cstdio>

using namespace tl;
using namespace tl::phys::fol;
namespace {
namespace rd=tl::phys::rd;
rd::Vec3 point(const SkeletonNode& n,rd::Vec3 local){
    const auto& q=n.worldQuat;
    return rd::Vec3{n.worldPos[0],n.worldPos[1],n.worldPos[2]}+
           rd::Quat(q[3],q[0],q[1],q[2]).rotate(local);
}

// Compile the very same local blades used in the live vertex stream.
// Undo the site dimensions so the comparison is in prototype metres.
ForestMesh crown(const Plant& p,tree::Scale scale){
    ForestMesh out;
    std::vector<float> vertices;
    std::vector<uint32_t> coarse;
    for(const auto& leaf:p.leaves){
        if(leaf.shape!=LeafShape::PineCluster && leaf.shape!=LeafShape::PalmFrond) continue;
        const auto& n=p.nodes[leaf.node];
        const auto seed=(p.seed^(n.leafIndex*0x9e3779b9u))|1u;
        const auto start=out.indices.size();
        canopy::OrganMesh organ{vertices,out.indices,coarse,0,0,float(leaf.length),float(leaf.width),seed};
        organ.make(leaf.shape,n.leafIndex);
        const size_t triangles=(out.indices.size()-start)/3;
        const size_t points=vertices.size()/12-out.vertices.size();
        if(leaf.shape==LeafShape::PineCluster) assert(triangles==32 && points==58);
        else assert(triangles<=444 && points<=614);
        for(size_t i=out.vertices.size()*12;i<vertices.size();i+=12){
            auto v=point(n,{vertices[i],vertices[i+1],vertices[i+2]});
            out.vertices.push_back({float((v.x-p.x)/scale.radius),float((v.y-p.y)/scale.height),
                                    float((v.z-p.z)/scale.radius),0,0,1,0,0,1,1,0,0});
        }
    }
    return out;
}

void structure(const FoliageSystem& f,tree::Scale scale,bool palm){
    const auto& p=f.plants.front();
    WoodyContact wood;
    wood.rebuild(f);
    int leaders=0;
    double tip=0;
    for(size_t i=0;i<p.nodes.size();++i){
        const auto& n=p.nodes[i];
        assert(n.parent<int(i));
        if(n.parent>=0){
            const auto& parent=p.nodes[n.parent];
            assert(n.attach[1]>=0 && n.attach[1]<=parent.length+1e-10);
            const auto joint=point(parent,{n.attach[0],n.attach[1],n.attach[2]});
            assert(rd::length(point(n,{})-joint)<1e-10);
            if(n.kind==NodeKind::Stem) assert(parent.radiusTip==n.radiusBase);
            if(n.kind==NodeKind::Leaf && parent.kind==NodeKind::Stem &&
               p.leaves[n.leafIndex].shape==LeafShape::PineCluster) ++leaders;
        }
        if(n.kind==NodeKind::Stem){
            if(n.parent<0) assert(n.worldPos[1]==p.y);
            tip=std::max(tip,point(n,{0,n.length,0}).y-p.y);
        }
        if(n.kind==NodeKind::Stem || (n.kind==NodeKind::Branch && n.radiusBase>=.02)){
            tl::phys::Obstacle hit;
            assert(wood.overlap(point(n,{0,n.length*.5,0}),.01,hit));
            assert(hit.material==WoodyContact::material && hit.penetration>.01);
        }
    }
    assert(std::abs(tip/scale.height-(palm?tree::palmStem:tree::pineStem))<1e-8);
    if(!palm) assert(leaders>=3);
    auto saved=encodePlants(f);
    FoliageSystem resumed;
    assert(decodePlants(resumed,saved) && encodePlants(resumed)==saved);
}

void compare(bool palm){
    constexpr int samples=24;
    const float height=palm?8.f:6.13f,radius=palm?4.5f:2.16f;
    double overlap=0,coverage=0,error=0;
    int views=0;
    for(unsigned seed=0;seed<samples;++seed){
        PlantPlacement site{palm?Species::CoconutPalm:Species::CoastalPine,1,17,-3,0,hash32(1337+seed)};
        FoliageWeather env;
        env.soilMoisture=.33+.55*seed/(samples-1);
        FoliageSystem f;
        f.initialize({site},env);
        auto scale=tree::scale(site.seed,site.ageDays,env.soilMoisture);
        structure(f,scale,palm);
        const auto& p=f.plants.front();
        auto live=crown(p,scale);
        auto proxy=buildForestTree(palm,(site.seed>>16)&3,0);
        float high=0;
        for(const auto& v:live.vertices){
            assert(v.y>0 && std::hypot(v.x,v.z)<1.36f*radius);
            high=std::max(high,v.y);
        }
        assert(std::abs(p.height/scale.height-high)<.12*height);
        error+=std::abs(high/height-1);
        for(float yaw:{.0f,1.25f,2.5f,3.75f}) for(float elevation:{.1f,.62f}){
            auto a=projections::project(live,yaw,elevation,height,radius,true);
            auto b=projections::project(proxy,yaw,elevation,height,radius,true);
            overlap+=(a&b).count()/double((a|b).count());
            coverage+=a.count()/double(b.count());
            ++views;
        }
    }
    std::printf("%s %d views, mean overlap %.3f, area %.3f, relative height error %.3f\n",
                palm?"Palm":"Pine",views,overlap/views,coverage/views,error/samples);
    assert(overlap/views>.36 && coverage/views>.56 && coverage/views<1.18);
    assert(error/samples<.06);
}
} // namespace

int main(){
    compare(false);
    compare(true);
    std::puts("PASS crown dimensions, live vs instanced silhouettes, contacts and save replay");
}
