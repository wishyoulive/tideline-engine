#include "render/river_mesh.h"
#include "world/surface_river.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <unordered_map>

namespace tl {
namespace {
using Point=SurfaceLocal;
Point operator+(Point a,Point b){ return {a.x+b.x,a.z+b.z}; }
Point operator-(Point a,Point b){ return {a.x-b.x,a.z-b.z}; }
Point operator*(Point p,double f){ return {p.x*f,p.z*f}; }
double dot(Point a,Point b){ return a.x*b.x+a.z*b.z; }
double cross(Point a,Point b){ return a.x*b.z-a.z*b.x; }

using Polygon=std::vector<Point>;
struct Plane {
    Point normal;
    double offset;
    double at(Point p) const {
        double d=dot(p,normal)+offset;
        // Repeated cuts at the same bank must agree at a shared corner.
        return std::abs(d)<1e-8*(std::abs(normal.x)+std::abs(normal.z)) ? 0 : d;
    }
};

// Keep the positive half-plane. Split edges in double precision before
// rounding to local float coordinates on upload.
Polygon clip(const Polygon& polygon,Plane plane) {
    Polygon result;
    if(polygon.empty()) return result;
    auto a=polygon.back();
    double da=plane.at(a);
    for(auto b:polygon){
        double db=plane.at(b);
        if((da<0 && db>0) || (da>0 && db<0))
            result.push_back(a+(b-a)*(da/(da-db)));
        if(db>=0) result.push_back(b);
        a=b; da=db;
    }
    return result;
}

// Each source section is parallel to the next, so station and stage
// are affine over a reach. Add one band beyond each real bank, keeping
// both banks and the centre line as explicit longitudinal edges.
struct Segment {
    const SurfaceRiverPoint *a,*b;
    Point axis;
    double pitch;
    std::array<Point,5> lo,hi;
    double x0,x1,z0,z1;
    Plane level;

    bool init(const SurfaceRiverPoint& p,const SurfaceRiverPoint& q,double extent){
        a=&p; b=&q;
        auto valid=[](const SurfaceRiverPoint& r){
            return r.widthM>=0 && std::isfinite(r.stationM) && std::isfinite(r.stageM) &&
                   std::isfinite(r.velocityMps) && std::isfinite(r.widthM);
        };
        if(!(q.stationM>p.stationM && valid(p) && valid(q))) return false;
        const auto& wide=p.widthM>q.widthM ? p : q;
        auto size=std::hypot(wide.halfX,wide.halfZ);
        if(!(size>0)) return false;
        const Point right{wide.halfX/size,wide.halfZ/size};
        axis={-right.z,right.x};
        pitch=dot(axis,{q.x-p.x,q.z-p.z});
        if(!(pitch>0 && dot(axis,{p.dirX,p.dirZ})>0 && dot(axis,{q.dirX,q.dirZ})>0)) return false;
        auto section=[&](const SurfaceRiverPoint& r){
            Point centre{r.x,r.z};
            // Account for oblique flow: width is measured normal to
            // the current, which need not align with the strip axis.
            double normal=right.x*r.dirZ-right.z*r.dirX;
            Point apron=right*(1.5/normal);
            return std::array{r.edge(-1)-apron,r.edge(-1),centre,r.edge(1),r.edge(1)+apron};
        };
        lo=section(p); hi=section(q);
        x0=x1=p.x; z0=z1=p.z;
        for(auto r:{lo[0],lo[4],hi[0],hi[4]}){
            if(!std::isfinite(r.x) || !std::isfinite(r.z)) return false;
            x0=std::min(x0,r.x); x1=std::max(x1,r.x);
            z0=std::min(z0,r.z); z1=std::max(z1,r.z);
        }
        Point slope=axis*((q.stageM-p.stageM)/pitch);
        level={slope,p.stageM-dot(slope,lo[2])};
        return x0<extent && x1>-extent && z0<extent && z1>-extent;
    }
    // The axis-aligned box of a wide diagonal section can cover hundreds
    // of neighbouring sections. Reject those outside either station range.
    bool spans(const Segment& s) const {
        double d0=dot(s.lo[0]-lo[2],axis),d1=dot(s.lo[4]-lo[2],axis);
        double d2=dot(s.hi[0]-lo[2],axis),d3=dot(s.hi[4]-lo[2],axis);
        return std::max({d0,d1,d2,d3})>0 && std::min({d0,d1,d2,d3})<pitch;
    }
    bool overlaps(const Segment& s) const {
        return x0<s.x1 && s.x0<x1 && z0<s.z1 && s.z0<z1 && spans(s) && s.spans(*this);
    }

    RiverVertex vertex(Point p,const SurfaceRiverStrip& strip) const {
        double t=std::clamp(dot(p-lo[2],axis)/pitch,0.,1.);
        auto mix=[&](double x,double y){ return std::lerp(x,y,t); };
        Point centre{mix(a->x,b->x),mix(a->z,b->z)};
        Point flow{mix(a->dirX,b->dirX),mix(a->dirZ,b->dirZ)};
        flow=flow*(1/std::hypot(flow.x,flow.z));
        auto half=Point{mix(a->halfX,b->halfX),mix(a->halfZ,b->halfZ)};
        auto v=flow*mix(a->velocityMps,b->velocityMps);
        double station=mix(a->stationM,b->stationM);
        // A full reach can be hundreds of kilometres long. Split off a
        // common block before rounding so millimetre ripples still move.
        double base=256*std::floor(strip.points.front().stationM/256);
        double blend=mix(strip.mouthWeight(a->stationM),strip.mouthWeight(b->stationM));
        return {float(p.x),float(mix(a->stageM,b->stageM)),float(p.z),
                float(station-base),float(cross(p-centre,flow)),float(cross(half,flow)),
                float(v.x),float(v.z),float(blend),float(base)};
    }
};

struct Ribbon {
    const SurfaceRiverStrip* strip;
    std::vector<Segment> segments;
};

// A convex channel footprint, optionally limited to the side where
// its stage is higher. Rounded caps have a zero-length edge at the tip.
struct Mask {
    std::array<Plane,5> planes{};
    int count=0;
    Mask(const Segment& s,bool apron){
        int l=apron ? 0 : 1, r=4-l;
        std::array outline{s.lo[l],s.lo[r],s.hi[r],s.hi[l]};
        Point a=outline.back();
        for(auto b:outline){
            Point n{a.z-b.z,b.x-a.x};
            if(n.x || n.z) planes[count++]={n,-dot(a,n)};
            a=b;
        }
    }
    // Subtract the footprint, retaining the outside pieces. A missed
    // cut must leave the original face intact, without a new seam.
    void subtract(const Polygon& src,std::vector<Polygon>& dst) const {
        size_t start=dst.size();
        Polygon inside=src;
        for(int k=0;k<count;k++){
            auto plane=planes[k];
            bool positive=false,negative=false;
            for(auto p:inside){
                double d=plane.at(p);
                positive|=d>0;
                negative|=d<0;
            }
            if(!positive){
                dst.resize(start);
                dst.push_back(src);
                return;
            }
            if(!negative) continue;
            dst.push_back(clip(inside,{plane.normal*(-1),-plane.offset}));
            inside=clip(inside,plane);
        }
    }
};

bool emit(RiverMesh& mesh,const std::vector<Ribbon>& ribbons,double extent,bool resolve){
    const std::array<Plane,4> window{{{{1,0},extent},{{-1,0},extent},{{0,1},extent},{{0,-1},extent}}};
    // Avoid quadratic work and unbounded polygon splitting on charts
    // with pathological crossings. The ordinary depth pass can handle
    // the uncut strips if we exceed either budget.
    int comparisons=2000000,fragments=65536;
    for(const auto& ribbon:ribbons){
        std::unordered_map<uint64_t,uint32_t> ids;
        for(const auto& s:ribbon.segments){
            auto index=[&](Point p){
                uint64_t key=(uint64_t(std::bit_cast<uint32_t>(float(p.x)))<<32) |
                             std::bit_cast<uint32_t>(float(p.z));
                auto [it,added]=ids.emplace(key,uint32_t(mesh.vertices.size()));
                if(added) mesh.vertices.push_back(s.vertex(p,*ribbon.strip));
                return it->second;
            };
            std::vector<Mask> wet,apron;
            if(resolve) for(const auto& other:ribbons){
                if(&other==&ribbon) continue;
                for(const auto& q:other.segments){
                    if(--comparisons<0) return false;
                    if(!s.overlaps(q)) continue;
                    if(wet.size()>=256) return false;
                    bool priority=&other<&ribbon;
                    // Water takes precedence over any bank apron. Break
                    // ties in flat pools by discharge, then by cell ID.
                    apron.emplace_back(q,priority);
                    auto& mask=wet.emplace_back(q,false);
                    mask.planes[mask.count++]={q.level.normal-s.level.normal,
                        q.level.offset-s.level.offset+(priority ? 1e-9 : -1e-9)};
                }
            }
            for(int k=0;k<4;++k){
                Polygon p{s.lo[k],s.lo[k+1],s.hi[k+1],s.hi[k]};
                if(s.x0<-extent || s.z0<-extent || s.x1>extent || s.z1>extent)
                    for(auto plane:window) p=clip(p,plane);
                if(p.size()<3) continue;
                std::vector<Polygon> pieces,next;
                pieces.push_back(std::move(p));
                for(const auto& mask:(k==0 || k==3) ? apron : wet){
                    next.clear();
                    for(const auto& piece:pieces) mask.subtract(piece,next);
                    if(next.size()>128 || (fragments-=int(next.size()))<0) return false;
                    pieces.swap(next);
                    if(pieces.empty()) break;
                }
                for(auto& polygon:pieces){
                    // Drop triangles collapsing at a tip, a chart corner
                    // or after rounding to the actual GPU coordinates.
                    auto pos=[](Point p){ return Point{float(p.x),float(p.z)}; };
                    for(size_t i=2;i<polygon.size();++i){
                        Point a=polygon[0],b=polygon[i-1],c=polygon[i];
                        if(cross(pos(b)-pos(a),pos(c)-pos(a))>1e-9)
                            mesh.indices.insert(mesh.indices.end(),{index(a),index(b),index(c)});
                    }
                }
            }
        }
    }
    return true;
}
} // namespace

RiverMesh buildRiverMesh(std::span<const SurfaceRiverStrip> strips,float extentM){
    if(!(extentM>0 && extentM<=2048)) return {};
    std::vector<Ribbon> ribbons;
    for(const auto& strip:strips){
        if(!std::isfinite(strip.dischargeM3s) || !std::isfinite(strip.lengthM)) continue;
        Ribbon ribbon{&strip,{}};
        for(size_t i=1;i<strip.points.size();++i){
            Segment segment;
            if(segment.init(strip.points[i-1],strip.points[i],extentM))
                ribbon.segments.push_back(segment);
        }
        if(!ribbon.segments.empty()) ribbons.push_back(std::move(ribbon));
    }
    std::stable_sort(ribbons.begin(),ribbons.end(),[](const auto& a,const auto& b){
        return a.strip->dischargeM3s==b.strip->dischargeM3s ? a.strip->cell<b.strip->cell :
               a.strip->dischargeM3s>b.strip->dischargeM3s;
    });
    RiverMesh mesh;
    if(!emit(mesh,ribbons,extentM,true)){
        mesh={};
        emit(mesh,ribbons,extentM,false);
        mesh.overlapping=true;
    }
    return mesh;
}

} // namespace tl
