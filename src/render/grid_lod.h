#pragma once
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <vector>

namespace tl {

// Nested uniform-grid index sets with an invariant, full-resolution perimeter.
// Coarse cells on the perimeter fan to their centre and keep every outer edge.
// This works for any combination of neighbouring tile levels, without skirts.
inline void gridLevel(std::vector<uint32_t>& idx, int nx, int x0, int z0,
                      int x1, int z1, int stride) {
    if((x1-x0)%stride || (z1-z0)%stride) stride=1;
    auto vertex=[&](int i,int j){ return uint32_t(j*nx+i); };
    for(int j=z0;j<z1;j+=stride) for(int i=x0;i<x1;i+=stride){
        int r=i+stride,b=j+stride;
        if(stride==1 || (i>x0 && j>z0 && r<x1 && b<z1)){
            auto a=vertex(i,j), top=vertex(r,j), left=vertex(i,b), d=vertex(r,b);
            idx.insert(idx.end(),{a,top,left,top,d,left});
            continue;
        }
        const auto center=vertex(i+stride/2,j+stride/2);
        auto prev=vertex(i,j);
        auto edge=[&](uint32_t next){
            idx.insert(idx.end(),{center,prev,next});
            prev=next;
        };
        if(j==z0) for(int u=i+1;u<r;u++) edge(vertex(u,j));
        edge(vertex(r,j));
        if(r==x1) for(int v=j+1;v<b;v++) edge(vertex(r,v));
        edge(vertex(r,b));
        if(b==z1) for(int u=r-1;u>i;u--) edge(vertex(u,b));
        edge(vertex(i,b));
        if(i==x0) for(int v=b-1;v>j;v--) edge(vertex(i,v));
        edge(vertex(i,j));
    }
}

// Maximum deviation of full-resolution height samples from the coarser
// triangles. Compute fan errors with barycentric coordinates as well, since
// the axes may be nonuniform. The caller passes a single coarse index range.
inline float gridError(const std::vector<uint32_t>& indices, uint32_t first,
                       const std::vector<float>& xz, const std::vector<float>& y, int nx) {
    float error=0;
    for(size_t k=first; k<indices.size(); k+=3){
        const int a=indices[k], b=indices[k+1], c=indices[k+2];
        const float ax=xz[2*a], az=xz[2*a+1];
        const float bx=xz[2*b]-ax, bz=xz[2*b+1]-az;
        const float cx=xz[2*c]-ax, cz=xz[2*c+1]-az;
        const float inv=1.0f/(bx*cz-bz*cx);
        int right=std::max({a%nx,b%nx,c%nx}), bottom=std::max({a/nx,b/nx,c/nx});
        for(int j=std::min({a/nx,b/nx,c/nx}); j<=bottom; ++j)
        for(int i=std::min({a%nx,b%nx,c%nx}); i<=right; ++i){
            const int n=j*nx+i;
            const float dx=xz[2*n]-ax, dz=xz[2*n+1]-az;
            const float u=(dx*cz-dz*cx)*inv, v=(dz*bx-dx*bz)*inv;
            if(u>=-1e-5f && v>=-1e-5f && u+v<=1.00001f){
                const float plane=y[a]+u*(y[b]-y[a])+v*(y[c]-y[a]);
                error=std::max(error,std::abs(plane-y[n]));
            }
        }
    }
    return error;
}
} // namespace tl
