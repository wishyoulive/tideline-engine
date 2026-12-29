#include "world/rock_support.h"
#include "world/world.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace tl {
namespace {
constexpr double infinity=std::numeric_limits<double>::infinity();
constexpr double gridOrigin=World::HM_MIN+0.5;
constexpr int probes=40; // area diagnostic only, never used to limit travel
constexpr double contactBand=0.001;

struct Point {
    double x,y,z; // x,z world metres, y relative to the centre of a rock
};

Point interpolate(Point a,Point b,double t) {
    return {a.x+(b.x-a.x)*t,a.y+(b.y-a.y)*t,a.z+(b.z-a.z)*t};
}

struct Box {
    double x0=infinity,z0=infinity,x1=-infinity,z1=-infinity;
    void add(Point p) {
        x0=std::min(x0,p.x); x1=std::max(x1,p.x);
        z0=std::min(z0,p.z); z1=std::max(z1,p.z);
    }
    bool overlaps(const Box& other) const {
        return x0<other.x1 && x1>other.x0 && z0<other.z1 && z1>other.z0;
    }
};

double side(Point a,Point b,Point p) {
    return (b.x-a.x)*(p.z-a.z)-(b.z-a.z)*(p.x-a.x);
}

struct Face {
    Point a,b,c;
    Box box;
    double area;
    double height(Point p) const {
        return a.y+((b.y-a.y)*side(c,a,p)+(c.y-a.y)*side(a,b,p))/area;
    }
    bool contains(Point p) const {
        return side(a,b,p)>=0 && side(b,c,p)>=0 && side(c,a,p)>=0;
    }
};

// Intersect the projected triangle with a grid cell or another triangle.
// A convex clip adds at most one vertex per half-plane.
struct Polygon {
    std::array<Point,8> p;
    int count=3;
    explicit Polygon(const Face& face) { p[0]=face.a; p[1]=face.b; p[2]=face.c; }

    template<class Distance>
    void clip(Distance distance) {
        if(count==0) return;
        Point clipped[8];
        int n=0;
        Point a=p[count-1];
        double da=distance(a);
        for(int i=0;i<count;++i) {
            Point b=p[i];
            double db=distance(b);
            if((da>0 && db<0) || (da<0 && db>0))
                clipped[n++]=interpolate(a,b,da/(da-db));
            if(db>=0) clipped[n++]=b;
            a=b;
            da=db;
        }
        std::copy_n(clipped,n,p.begin());
        count=n;
    }
};

struct Terrain {
    int x0=0,z0=0,nx=0,nz=0;
    std::vector<float> samples;
    bool valid=false;
    double gap=infinity;
    Point contact{};
    double sampledY=infinity,area=0;
    struct Patch {
        double x,z,h,hx,hz,hxz;
        double height(Point p) const {
            return h+hx*(p.x-x)+(hz+hxz*(p.x-x))*(p.z-z);
        }
    };

    static int cell(double x) { return int(std::floor(x-gridOrigin)); }
    Patch patch(int x,int z) const {
        const float* a=&samples[(z-z0)*nx+x-x0];
        double h=a[0],hx=a[1]-h,hz=a[nx]-h;
        return {gridOrigin+x,gridOrigin+z,h,hx,hz,a[nx+1]-h-hx-hz};
    }
    double height(Point p) const { return patch(cell(p.x),cell(p.z)).height(p); }

    void minimize(const Face& f) {
        const int xMin=cell(f.box.x0),xMax=cell(f.box.x1);
        const int zMin=cell(f.box.z0),zMax=cell(f.box.z1);
        for(int z=zMin;z<=zMax;++z) for(int x=xMin;x<=xMax;++x) {
            auto t=patch(x,z);
            Polygon poly(f);
            if(xMin!=xMax) {
                poly.clip([&](Point p){return p.x-t.x;});
                poly.clip([&](Point p){return t.x+1-p.x;});
            }
            if(zMin!=zMax) {
                poly.clip([&](Point p){return p.z-t.z;});
                poly.clip([&](Point p){return t.z+1-p.z;});
            }
            if(!poly.count) continue;
            // Plane minus bilinear height has no strict interior minimum.
            // On an edge the gap is quadratic and may be least between
            // vertices, including on a ridge near the edge of a crater.
            auto consider=[&](Point p) {
                double h=t.height(p);
                if(p.y-h<gap) {
                    gap=p.y-h;
                    contact={p.x,h,p.z};
                }
            };
            Point a=poly.p[poly.count-1];
            for(int i=0;i<poly.count;++i) {
                Point b=poly.p[i];
                consider(b);
                double dx=b.x-a.x,dz=b.z-a.z;
                double quadratic=-t.hxz*dx*dz;
                if(quadratic>0) {
                    double linear=b.y-a.y-dx*(t.hx+t.hxz*(a.z-t.z))-dz*(t.hz+t.hxz*(a.x-t.x));
                    if(linear<0 && -linear<2*quadratic)
                        consider(interpolate(a,b,-linear/(2*quadratic)));
                }
                a=b;
            }
        }
    }

    bool refresh(const World& w,const Box& box,const std::vector<Face>& bottom) {
        x0=cell(box.x0); z0=cell(box.z0);
        nx=cell(box.x1)-x0+2; nz=cell(box.z1)-z0+2;
        samples.resize(size_t(nx)*nz);
        bool dirty=!valid;
        for(int z=0;z<nz;++z) for(int x=0;x<nx;++x) {
            int i=std::clamp(x+x0,0,World::HM-1),j=std::clamp(z+z0,0,World::HM-1);
            float height=w.heights[j*World::HM+i];
            if(!std::isfinite(height)) { valid=false; return false; }
            auto& previous=samples[z*nx+x];
            dirty|=height!=previous;
            previous=height;
        }
        if(dirty) {
            gap=infinity;
            sampledY=infinity;
            for(const Face& f:bottom) minimize(f);
            valid=std::isfinite(gap);
        }
        return valid;
    }
};

// Each overlap of an upward and a downward face spans an interval of
// relative centre heights. Within it, the surfaces intersect. This lets a
// lower rock fall away from an upper rock without falsely supporting it.
struct Interval {
    double low=infinity,high=-infinity;
    Point contact{}; // y relative to the supporting rock
};

struct Pair {
    uint64_t version=0;
    std::vector<Interval> ranges;
};

struct Grid {
    Box bounds;
    int n=0;
    int x(double p) const { return int(std::clamp((p-bounds.x0)*n/(bounds.x1-bounds.x0),0.,n-1.)); }
    int z(double p) const { return int(std::clamp((p-bounds.z0)*n/(bounds.z1-bounds.z0),0.,n-1.)); }
    Point center(int i,int j) const {
        return {bounds.x0+(i+0.5)*(bounds.x1-bounds.x0)/n,0,
                bounds.z0+(j+0.5)*(bounds.z1-bounds.z0)/n};
    }
};

struct Shape {
    uint64_t version=0;
    RockRec key{};
    Box box;
    std::vector<Face> bottom,top;
    std::vector<Point> footprint;
    double probeArea=0;
    Terrain terrain;
    Grid index;
    std::vector<std::vector<int>> bins;
    std::array<Pair,64> pairs;

    bool build() {
        std::vector<V3> offsets;
        std::vector<uint32_t> faces;
        rockContactMesh(key,offsets,faces);
        auto vertex=[&](size_t i) {
            auto p=offsets[faces[i]];
            return Point{key.centerRad.x+p.x,p.y,key.centerRad.z+p.z};
        };
        bottom.reserve(faces.size()/6);
        top.reserve(faces.size()/6);
        for(size_t i=0;i<faces.size();i+=3) {
            Face f{vertex(i),vertex(i+1),vertex(i+2),{},0};
            f.area=side(f.a,f.b,f.c);
            if(!std::isfinite(f.area+f.a.y+f.b.y+f.c.y)) return false;
            if(f.area==0) continue;
            f.box.add(f.a); f.box.add(f.b); f.box.add(f.c);
            box.add(f.a); box.add(f.b); box.add(f.c);
            // The generated surface winds outward. Positive projected
            // XZ area is the negative Y component of its normal.
            if(f.area>0) bottom.push_back(f);
            else {
                std::swap(f.b,f.c);
                f.area=-f.area;
                top.push_back(f);
            }
        }
        if(bottom.empty() || top.empty()) return false;
        // Resolve the lower envelope once for area diagnostics, including
        // overhangs. Contacts themselves use the complete triangles above.
        Grid g{box,probes};
        std::array<double,probes*probes> floor;
        floor.fill(infinity);
        for(const auto& f:bottom) {
            for(int j=g.z(f.box.z0);j<=g.z(f.box.z1);++j)
                for(int i=g.x(f.box.x0);i<=g.x(f.box.x1);++i) {
                    auto p=g.center(i,j);
                    auto& y=floor[j*probes+i];
                    if(f.contains(p)) y=std::min(y,f.height(p));
                }
        }
        for(int j=0;j<probes;++j) for(int i=0;i<probes;++i) {
            auto p=g.center(i,j);
            p.y=floor[j*probes+i];
            if(std::isfinite(p.y)) footprint.push_back(p);
        }
        probeArea=(box.x1-box.x0)*(box.z1-box.z0)/(probes*probes);
        return true;
    }

    void indexTop() {
        if(!bins.empty()) return;
        index={box,std::clamp(int(std::sqrt(double(top.size()))),4,128)};
        bins.resize(index.n*index.n);
        for(int k=0;k<int(top.size());++k) {
            const auto& b=top[k].box;
            for(int j=index.z(b.z0);j<=index.z(b.z1);++j)
                for(int i=index.x(b.x0);i<=index.x(b.x1);++i)
                    bins[j*index.n+i].push_back(k);
        }
    }

    bool touchesTop(Point p,double y) const {
        for(int i:bins[index.n*index.z(p.z)+index.x(p.x)]) {
            const Face& f=top[i];
            if(f.contains(p) && std::abs(f.height(p)-y)<=contactBand) return true;
        }
        return false;
    }
};

void intersect(const Face& a,const Face& b,std::vector<Interval>& hits) {
    if(!a.box.overlaps(b.box)) return;
    Polygon poly(a);
    poly.clip([&](Point p){return side(b.a,b.b,p);});
    poly.clip([&](Point p){return side(b.b,b.c,p);});
    poly.clip([&](Point p){return side(b.c,b.a,p);});
    if(poly.count<3) return;
    // The difference of two planes is linear. Its extrema over their
    // projected intersection occur at the vertices of that intersection.
    Interval hit;
    for(int i=0;i<poly.count;++i) {
        const Point& p=poly.p[i];
        double top=b.height(p);
        double offset=top-p.y;
        hit.low=std::min(offset,hit.low);
        if(offset>hit.high) {
            hit.high=offset;
            hit.contact={p.x,top,p.z};
        }
    }
    hits.push_back(hit);
}

void prepare(Pair& pair,const Shape& subject,Shape& support) {
    if(pair.version==support.version) return;
    support.indexTop();
    const Grid& grid=support.index;
    std::vector<int> visited(support.top.size(),-1);
    std::vector<Interval> hits;
    for(int k=0;k<int(subject.bottom.size());++k) {
        const Face& a=subject.bottom[k];
        if(!a.box.overlaps(support.box)) continue;
        for(int z=grid.z(a.box.z0);z<=grid.z(a.box.z1);++z)
            for(int x=grid.x(a.box.x0);x<=grid.x(a.box.x1);++x)
                for(int j:support.bins[z*grid.n+x]) {
                    if(visited[j]==k) continue;
                    visited[j]=k;
                    intersect(a,support.top[j],hits);
                }
    }
    std::sort(hits.begin(),hits.end(),[](const Interval& a,const Interval& b){
        return a.low<b.low || (a.low==b.low && a.high<b.high);
    });
    pair.ranges.clear();
    for(auto& hit:hits) {
        if(pair.ranges.empty() || hit.low>pair.ranges.back().high) pair.ranges.push_back(hit);
        else if(hit.high>pair.ranges.back().high) {
            pair.ranges.back().high=hit.high;
            pair.ranges.back().contact=hit.contact;
        }
    }
    pair.version=support.version;
}

bool suitable(const RockRec& r) {
    auto c=r.centerRad;
    // The contact mesh generator validates all shape parameters on
    // construction. Check the current pose even on a vertical cache hit.
    return std::isfinite(c.y) && std::isfinite(r.mass.y) && r.mass.y>=0 &&
           std::abs(c.x)<=World::HM_SPAN && std::abs(c.z)<=World::HM_SPAN &&
           r.ident.w>=0 && r.ident.w<=6 && r.ident.w==std::floor(r.ident.w) &&
           std::isfinite(r.pad[0].x) && std::isfinite(r.pad[0].y);
}

double roundoff(double y,double target) {
    return 2*std::numeric_limits<float>::epsilon()*std::max({1.,std::abs(y),std::abs(target)});
}

} // namespace

struct RockSupportSolver::Cache {
    std::array<std::unique_ptr<Shape>,64> shapes;
    uint64_t version=0;
    Shape* get(const World& w,size_t i) {
        auto& stored=shapes[i];
        RockRec key=w.rocks[i];
        // The displayed mesh can override its tessellation independently
        // of the aggregate's material and recorded subdivision.
        if(i<w.boulders.size()) key.ident.w=float(w.boulders[i].subdiv);
        // Vertical translation affects no triangle offsets. A fresh cut or
        // a change in the horizontal transform must invalidate intersections.
        key.centerRad.y=0;
        key.pad[0].x=key.pad[0].y=0;
        if(!stored || std::memcmp(&stored->key,&key,sizeof(key))!=0) {
            auto next=std::make_unique<Shape>();
            next->key=key;
            next->version=++version;
            if(!next->build()) return nullptr;
            stored=std::move(next);
        }
        return stored.get();
    }
};

RockSupportSolver::RockSupportSolver()=default;
RockSupportSolver::~RockSupportSolver()=default;
RockSupportSolver::RockSupportSolver(RockSupportSolver&&) noexcept=default;
RockSupportSolver& RockSupportSolver::operator=(RockSupportSolver&&) noexcept=default;

void RockSupportSolver::clear() noexcept { cache_.reset(); }

RockSupport RockSupportSolver::evaluate(const World& w,uint32_t id) {
    const double gravity=w.isPlanet ? w.site.gravity : 9.81;
    if(w.heights.size()!=World::HM*World::HM || w.rocks.size()>64 ||
       id>=w.rocks.size() || !suitable(w.rocks[id]) ||
       !std::isfinite(gravity) || gravity<0) return {};
    if(!cache_) cache_=std::make_unique<Cache>();
    auto* shape=cache_->get(w,id);
    if(!shape || !shape->terrain.refresh(w,shape->box,shape->bottom)) return {};
    const RockRec& rock=w.rocks[id];
    const double y=rock.centerRad.y;
    RockSupport result;
    result.valid=true;
    result.footprintM2=shape->probeArea*shape->footprint.size();
    Point contact=shape->terrain.contact;
    double gap=y+shape->terrain.gap;
    result.terrainDropM=gap>roundoff(y,-shape->terrain.gap) ? gap : 0;
    result.dropM=result.terrainDropM;

    for(size_t j=0;j<w.rocks.size() && result.dropM>0;++j) {
        if(j==id) continue;
        const RockRec& other=w.rocks[j];
        const auto& center=other.centerRad;
        const auto& radius=other.radiiRot;
        double reach=1.5*std::max(radius.x,radius.z);
        if(center.x+reach<shape->box.x0 || center.x-reach>shape->box.x1 ||
           center.z+reach<shape->box.z0 || center.z-reach>shape->box.z1) continue;
        double separation=y-center.y;
        double extent=1.5*(radius.y+rock.radiiRot.y);
        if(separation>result.dropM+extent || separation < -extent) continue;
        if(!suitable(other)) return {};
        Shape* support=cache_->get(w,j);
        if(!support) return {};
        if(!shape->box.overlaps(support->box)) continue;
        auto& pair=shape->pairs[j];
        prepare(pair,*shape,*support);
        const double epsilon=roundoff(y,center.y);
        for(auto i=pair.ranges.rbegin();i!=pair.ranges.rend();++i) {
            if(i->low>separation+epsilon) continue;
            double d=separation-i->high;
            if(d<result.dropM) {
                result.dropM=d>epsilon ? d : 0;
                result.onRock=int(j);
                contact=i->contact;
                contact.y+=center.y;
            }
            break;
        }
    }

    // Repeated queries for a stationary rock on the ground need only
    // check the underlying height samples. A supporting rock can move
    // independently, so its area is always measured at the current pose.
    auto& ground=shape->terrain;
    if(result.dropM==0 && result.onRock<0 && ground.sampledY==y) {
        result.supportM2=ground.area;
    } else if(result.dropM==0) {
        int count=0;
        for(auto p:shape->footprint) {
            double underside=y+p.y;
            bool held=underside<=shape->terrain.height(p)+contactBand;
            int r=result.onRock;
            if(!held && r>=0)
                held=cache_->shapes[r]->touchesTop(p,underside-w.rocks[r].centerRad.y);
            count+=held;
        }
        result.supportM2=shape->probeArea*count;
        if(result.onRock<0) {
            ground.sampledY=y;
            ground.area=result.supportM2;
        }
    }
    result.contact={float(contact.x),float(contact.y),float(contact.z)};
    result.workJ=rock.mass.y*gravity*result.dropM;
    if(!std::isfinite(result.workJ)) return {};
    return result;
}

} // namespace tl
