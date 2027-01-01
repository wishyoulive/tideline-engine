#include "world/earthworks.h"
#include "world/surface_route.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <utility>

namespace tl {
namespace {

constexpr int extent=Earthworks::side;
constexpr double half=extent*.5;
constexpr int faceWidth=1<<surfaceRegionLevel;
using Point=SurfaceLocal;

// A square clipped to an axis-aligned pixel has at most eight vertices.
// All clipping uses coordinates relative to the destination cell so small
// slivers at the outer edge do not subtract large, near-equal areas.
struct Polygon {
    std::array<Point,12> p;
    int size=0;
    void clip(bool x,double boundary,bool upper){
        if(size==0) return;
        auto distance=[&](Point a){ return ((x ? a.x : a.z)-boundary)*(upper ? -1 : 1); };
        Polygon out;
        auto prev=p[size-1];
        double before=distance(prev);
        for(int i=0;i<size;++i){
            auto here=p[i];
            double after=distance(here);
            if((before<0 && after>0) || (before>0 && after<0)){
                double t=before/(before-after);
                out.p[out.size++]={std::lerp(prev.x,here.x,t),std::lerp(prev.z,here.z,t)};
            }
            if(after>=0) out.p[out.size++]=here;
            prev=here;
            before=after;
        }
        *this=out;
    }
    double area() const {
        if(size<3) return 0;
        double twice=0;
        for(int i=0,j=size-1;i<size;j=i++) twice+=p[j].x*p[i].z-p[j].z*p[i].x;
        return .5*std::abs(twice);
    }
};

void distribute(Earthworks::Window& result,Point centre,double yaw,double volume){
    const double angle=yaw*phys::wgs84::deg;
    const double c=.5*std::cos(angle), s=.5*std::sin(angle);
    const double span=std::abs(c)+std::abs(s);
    const int step=result.pitch, n=extent/step;
    centre.x+=half;
    centre.z+=half;
    if(centre.x+span<=0 || centre.z+span<=0 || centre.x-span>=extent || centre.z-span>=extent) return;
    int x0=std::max(0,int(std::floor((centre.x-span)/step)));
    int z0=std::max(0,int(std::floor((centre.z-span)/step)));
    int x1=std::min(n,int(std::ceil((centre.x+span)/step)));
    int z1=std::min(n,int(std::ceil((centre.z+span)/step)));
    for(int iz=z0;iz<z1;++iz) for(int ix=x0;ix<x1;++ix){
        double x=centre.x-ix*step,z=centre.z-iz*step;
        Polygon cell;
        cell.p[0]={x-c+s,z-s-c};
        cell.p[1]={x+c+s,z+s-c};
        cell.p[2]={x+c-s,z+s+c};
        cell.p[3]={x-c-s,z-s+c};
        cell.size=4;
        cell.clip(true,0,false);
        cell.clip(true,step,true);
        cell.clip(false,0,false);
        cell.clip(false,step,true);
        double area=cell.area();
        if(area>0) result.depth[iz*n+ix]+=volume*area/(step*step);
    }
}

// Cull by rows of the geocentric cube map. Two overlapping windows have
// centres at most two half-diagonals apart. Bound each face ratio using
// the corresponding chord on the unit sphere, including edge/corner ties.
template<class Visit>
bool nearby(const Earthworks& edits,const SurfaceFrame& frame,Visit visit){
    constexpr double reach=1.415*extent/6.3e6;
    const auto r=phys::geodeticToUnit(frame.origin.latDeg,frame.origin.lonDeg);
    const double dominant=std::max({std::abs(r.x),std::abs(r.y),std::abs(r.z)});
    for(int face=0;face<6;++face){
        const double sign=face&1 ? -1. : 1.;
        double d=sign*(face<2 ? r.x : face<4 ? r.y : r.z);
        if(d+2*reach<dominant) continue;
        double u=face<2 ? -sign*r.z : face<4 ? r.x : sign*r.x;
        double v=face>=2 && face<4 ? -sign*r.z : r.y;
        auto bound=[&](double x,int direction){
            double mid=x/d, pad=(1+std::abs(mid))*reach/(d-reach);
            auto k=int(std::floor((mid+1+direction*pad)*(faceWidth/2)));
            return std::clamp(k+direction,0,faceWidth-1);
        };
        int x0=bound(u,-1),x1=bound(u,1),y0=bound(v,-1),y1=bound(v,1);
        const int64_t base=surfaceRegionTag+face*surfaceFaceSize;
        for(int y=y0;y<=y1;){
            const int64_t row=base+int64_t(y)*faceWidth;
            auto it=edits.volume.lower_bound(row+x0);
            while(it!=edits.volume.end() && it->first<=row+x1){
                if(!visit(it->first,it->second)) return false;
                ++it;
            }
            if(it==edits.volume.end() || it->first>=base+surfaceFaceSize) break;
            y=std::max(y+1,int((it->first-base)/faceWidth));
        }
    }
    return true;
}

bool rasterize(const Earthworks& edits,const SurfaceFrame& frame,int64_t home,
               unsigned level,Earthworks::Window& out){
    if(level>=Earthworks::levels || !surfaceRegion(frame.origin) || !std::isfinite(frame.zBearingDeg)) return false;
    Earthworks::Window result;
    result.pitch=1<<level;
    if(!edits.volume.empty() && !nearby(edits,frame,[&](int64_t source,const Earthworks::Cells& changes){
        SurfaceFrame origin;
        if(!surfaceFrame(source,origin)) return false;
        ++result.charts;
        for(auto [index,volume]:changes){
            if(index>=extent*extent || !std::isfinite(volume)) return false;
            auto x=index%extent,z=index/extent;
            if(home==source){
                // On the source grid this is a sum, with no interpolation.
                unsigned bin=(z>>level)*(extent>>level)+(x>>level);
                result.depth[bin]+=volume/(result.pitch*result.pitch);
                continue;
            }
            Point point{x+.5-half,z+.5-half};
            double yaw=0;
            if(!surfaceRebase(origin,frame,point,yaw)) return false;
            distribute(result,point,yaw,volume);
        }
        return true;
    })) return false;
    out=std::move(result);
    return true;
}
} // namespace

bool Earthworks::change(int64_t chart,uint32_t index,double cubicMetres){
    if(!surfaceRegionValid(chart) || index>=side*side || !std::isfinite(cubicMetres)) return false;
    if(!cubicMetres) return true;
    auto& cells=volume[chart];
    auto [it,inserted]=cells.try_emplace(index,0);
    double value=it->second+cubicMetres;
    if(std::abs(value)>maxVolume){
        if(inserted) cells.erase(it);
        if(cells.empty()) volume.erase(chart);
        return false;
    }
    if(value) it->second=value;
    else cells.erase(it);
    if(cells.empty()) volume.erase(chart);
    return true;
}

double Earthworks::netVolume() const {
    double sum=0;
    for(auto& [key,cells]:volume) for(auto [index,v]:cells) sum+=v;
    return sum;
}
double Earthworks::Window::netVolume() const {
    double sum=0;
    for(auto [index,v]:depth) sum+=v;
    return sum*pitch*pitch;
}
bool Earthworks::project(int64_t chart,unsigned level,Window& out) const {
    SurfaceFrame frame;
    return surfaceFrame(chart,frame) && rasterize(*this,frame,chart,level,out);
}
bool Earthworks::project(const SurfaceFrame& frame,unsigned level,Window& out) const {
    return rasterize(*this,frame,0,level,out);
}

} // namespace tl
