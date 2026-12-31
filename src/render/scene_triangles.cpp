#include "render/scene_triangles.h"
#include "render/grid_lod.h"
#include "world/rock_mesh.h"
#include "world/world.h"
#include <array>
#include <bit>
#include <limits>
#include <new>

namespace tl {
namespace {

bool finite(V3 v){
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

// Select all cells intersecting the interval, including the two possibly
// partial cells. Keep the exact nonuniform raster coordinates at each edge.
bool crop(std::span<const float>& axis,float lo,float hi){
    if(axis.size()<2 || axis.size()>INT32_MAX) return false;
    float previous=-std::numeric_limits<float>::infinity();
    for(float x:axis){
        if(!(x>previous && std::abs(x)<=World::HM_SPAN)) return false;
        previous=x;
    }
    if(lo>=axis.back() || hi<=axis.front()){axis={};return true;}
    auto first=std::upper_bound(axis.begin(),axis.end(),lo);
    if(first!=axis.begin()) --first;
    auto last=std::lower_bound(first,axis.end(),hi);
    if(last!=axis.end()) ++last;
    axis={first,last};
    return true;
}

// BVH neighbours usually share vertices. The cache only reuses identical
// positions. A hash collision costs another vertex and never moves a face.
struct Entry {
    V3 point;
    uint32_t index=UINT32_MAX;
};
uint32_t key(V3 p){
    return hash32(std::bit_cast<uint32_t>(p.x)^std::rotl(std::bit_cast<uint32_t>(p.y),11)^
                  std::rotl(std::bit_cast<uint32_t>(p.z),22));
}

} // namespace

bool SceneTriangles::gather(const World& world,const RockMesh& mesh,std::span<const float> xs,
                            std::span<const float> zs,V3 center,float radius,size_t maxBytes,
                            std::span<const float> clasts){
    *this={};
    const float inf=std::numeric_limits<float>::max();
    const V3 low{center.x-radius,-inf,center.z-radius}, high{center.x+radius,inf,center.z+radius};
    if(!finite(center) || !finite(low) || !finite(high) || !(low.x<high.x && low.z<high.z) ||
       clasts.size()%36 || !crop(xs,low.x,high.x) || !crop(zs,low.z,high.z)) return false;
    const uint64_t nx=xs.size(),nz=zs.size();
    const uint64_t groundVertices=nx*nz;
    if(groundVertices>INT32_MAX ||
       (groundVertices && world.heights.size()!=World::HM*World::HM)) return false;
    SceneTriangles out;
    out.groundTriangles=groundVertices ? uint32_t(2*(nx-1)*(nz-1)) : 0;
    auto fits=[&](uint64_t points,uint64_t faces){
        return points<=UINT32_MAX && faces<=UINT32_MAX &&
               points*sizeof(V3)+faces*3*sizeof(uint32_t)<=maxBytes;
    };
    if(!fits(groundVertices,out.groundTriangles)) return false;

    uint64_t points=0,faces=0;
    auto collect=[&](bool write){
        std::array<Entry,1024> cache{};
        points=groundVertices;
        faces=out.groundTriangles;
        auto face=[&](V3 a,V3 b,V3 c,uint32_t& tally){
            if(!finite(a) || !finite(b) || !finite(c)) return false;
            V3 n=cross(b-a,c-a);
            if(!finite(n)) return false;
            if(dot(n,n)==0) return true;
            for(V3 p:{a,b,c}){
                auto& slot=cache[key(p)%cache.size()];
                if(slot.index==UINT32_MAX || slot.point.x!=p.x || slot.point.y!=p.y || slot.point.z!=p.z){
                    slot={p,uint32_t(points++)};
                    if(write) out.vertices.push_back(p);
                }
                if(write) out.indices.push_back(slot.index);
            }
            if(write) ++tally;
            return fits(points,++faces);
        };
        if(!mesh.visitTriangles(low,high,[&](V3 a,V3 b,V3 c,int,int target){
            return face(a,b,c,target<0 ? out.gravelTriangles : out.rockTriangles);
        })) return false;
        for(size_t i=0;i<clasts.size();i+=36){
            auto at=[&](size_t k){return V3{clasts[k],clasts[k+1],clasts[k+2]};};
            V3 a=at(i),b=at(i+12),c=at(i+24);
            if(!finite(a) || !finite(b) || !finite(c)) return false;
            V3 lo=vmin(a,vmin(b,c)),hi=vmax(a,vmax(b,c));
            if(hi.x<low.x || hi.z<low.z || lo.x>high.x || lo.z>high.z) continue;
            if(!face(a,b,c,out.clastTriangles)) return false;
        }
        return true;
    };
    // Walk the BVH once if even the unshared, uncropped mesh fits. For
    // tighter budgets, count the exact local triangles and unique slots
    // first. Never truncate occluders to fit a partly populated scene.
    const uint64_t possible=mesh.triangleCount()+clasts.size()/36;
    faces=out.groundTriangles+possible;
    points=groundVertices+3*possible;
    if(!fits(points,faces) && !collect(false)) return false;
    if(!faces || points>out.vertices.max_size() || 3*faces>out.indices.max_size()) return false;
    try{
        out.vertices.reserve(size_t(points));
        out.indices.reserve(size_t(3*faces));
    }catch(const std::bad_alloc&){ return false; }
    if(groundVertices){
        for(float z:zs) for(float x:xs){
            float y=world.heightAt(x,z);
            if(!std::isfinite(y)) return false;
            out.vertices.push_back({x,y,z});
        }
        gridLevel(out.indices,int(nx),0,0,int(nx)-1,int(nz)-1,1);
    }
    if(!collect(true) || !faces) return false;
    *this=std::move(out);
    return true;
}

} // namespace tl
