#pragma once
#include "core/math.h"
#include "render/forest_mesh.h"
#include <bitset>

namespace tl::projections {
// Parallel projection catches both edge-on collapses and changes in
// coverage. Test the geometry independently of colour and alpha cutouts.
constexpr int N=96;
using Mask=std::bitset<N*N>;
inline Mask project(const ForestMesh& m,float yaw,float elevation,float height,float radius,
                    bool leavesOnly=false) {
    V3 right{std::cos(yaw),0,std::sin(yaw)};
    V3 up{std::sin(elevation)*right.z,std::cos(elevation),-std::sin(elevation)*right.x};
    float margin=leavesOnly ? 1.17f:1.02f;
    float pixels=N/(margin*std::max(2*radius,height*std::cos(elevation)+2*radius*std::sin(elevation)));
    std::vector<V2> p;
    for(const auto& v:m.vertices) {
        V3 local{v.x,v.y-height/2,v.z};
        p.push_back({N*.5f+dot(local,right)*pixels,N*.5f+dot(local,up)*pixels});
    }
    Mask mask;
    auto edge=[](V2 a,V2 b){return a.x*b.y-a.y*b.x;};
    for(size_t i=0;i<m.indices.size();i+=3){
        if(leavesOnly && m.vertices[m.indices[i]].kind==0) continue;
        V2 a=p[m.indices[i]],b=p[m.indices[i+1]],c=p[m.indices[i+2]];
        float det=edge(b-a,c-a);
        if(std::abs(det)<1e-5f) continue;
        for(int y=std::max(0,int(std::min({a.y,b.y,c.y})));y<=std::min(N-1,int(std::max({a.y,b.y,c.y})));++y){
            for(int x=std::max(0,int(std::min({a.x,b.x,c.x})));x<=std::min(N-1,int(std::max({a.x,b.x,c.x})));++x){
                V2 d{x+0.5f-a.x,y+0.5f-a.y};
                float u=edge(d,c-a)/det,v=edge(b-a,d)/det;
                if(u>=0 && v>=0 && u+v<=1) mask.set(y*N+x);
            }
        }
    }
    return mask;
}
} // namespace tl::projections
