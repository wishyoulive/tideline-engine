#include "world/surface_river.h"
#include "world/drainage.h"
#include <algorithm>
#include <cmath>
#include <utility>

namespace tl {
namespace {
using namespace phys;
constexpr double radius=wgs84::R_authalic;
constexpr double tau=360*wgs84::deg;
constexpr double maxBank=2048;
constexpr int capSteps=12;

double fade(double x) {
    x=std::clamp(x,0.,1.);
    return x*x*(3-2*x);
}

// Follow the same equal-area great circles as PlanetDrainage. Invert
// authalic latitude on sin(phi) so meridians and poles need no unwrap.
Vec3 sphere(const GeoPoint& p) {
    const double lat=authalicLatitudeRad(p.latDeg),lon=p.lonDeg*wgs84::deg;
    return {std::cos(lat)*std::cos(lon),std::cos(lat)*std::sin(lon),std::sin(lat)};
}

GeoPoint geographic(Vec3 v) {
    const double e=std::sqrt(wgs84::e2);
    auto q=[&](double s) {
        return (1-wgs84::e2)*(s/(1-wgs84::e2*s*s)+std::atanh(e*s)/e);
    };
    const double target=q(1)*v.z;
    double s=v.z;
    for(int k=0;k<3;++k) {
        double d=1-wgs84::e2*s*s;
        s+=(target-q(s))*d*d/(2*(1-wgs84::e2));
    }
    return {std::asin(std::clamp(s,-1.,1.))/wgs84::deg,std::atan2(v.y,v.x)/wgs84::deg};
}

struct Arc {
    Vec3 start,tangent,left;
    Vec3 at(double s) const {
        return std::cos(s/radius)*start+std::sin(s/radius)*tangent;
    }
    Vec3 bend(double s,double right) const {
        return std::cos(right/radius)*at(s)-std::sin(right/radius)*left;
    }
};

// The graph samples elevations hundreds of kilometres apart. Fit the
// intervening terrain by pooled adjacent violators (least squares subject
// to non-increasing stage), pinned to the same spill levels at junctions.
// A small fraction of the end-to-end grade preserves flow across pools.
struct Profile {
    std::vector<double> levels;
    double lengthM=0,cutM=0;
    bool outlet=false;
    double stage(double s) const {
        double t=s/lengthM;
        double f=t*(levels.size()-1);
        size_t i=std::min(size_t(f),levels.size()-2);
        double local=std::lerp(levels[i],levels[i+1],f-i);
        return std::lerp(local,std::lerp(levels.front(),levels.back(),t),0.04);
    }
};

Profile fit(const PlanetTerrain& planet,const Arc& arc,const PlanetDrainage::Cell& a,
            const PlanetDrainage::Cell& b) {
    auto height=[&](double s) {
        auto p=geographic(arc.at(s));
        return planet.elevationM(p.latDeg,p.lonDeg);
    };
    Profile result;
    result.lengthM=a.lengthM;
    const int steps=int(std::ceil(a.lengthM/1024));
    std::vector<double> raw;
    raw.reserve(steps);
    // Resolve intervening bays even when both graph vertices are on land.
    // Only continue as far as the first resolved sea crossing.
    for(int i=1;i<=steps;++i) {
        double s=a.lengthM*i/steps;
        double h=i==steps ? b.center.heightM : height(s);
        if(h<0) {
            double lo=a.lengthM*(i-1)/steps;
            while(s-lo>0.005) {
                const double mid=0.5*(s+lo);
                if(height(mid)<0) s=mid;
                else lo=mid;
            }
            result.lengthM=lo;
            result.outlet=true;
            break;
        }
        if(i<steps) raw.push_back(h);
    }
    if(result.lengthM<1) return result;
    // Resample the last (possibly truncated) reach to regular spacing.
    if(result.outlet) {
        for(size_t i=0;i<raw.size();++i)
            raw[i]=height(result.lengthM*(i+1)/(raw.size()+1));
    }
    struct Block {double sum; int count;};
    std::vector<Block> blocks;
    for(double h:raw) {
        Block next{h,1};
        while(!blocks.empty()) {
            auto prev=blocks.back();
            if(prev.sum*next.count>=next.sum*prev.count) break;
            next.sum+=prev.sum;
            next.count+=prev.count;
            blocks.pop_back();
        }
        blocks.push_back(next);
    }
    const double end=result.outlet ? 0 : b.filledM;
    result.levels.reserve(raw.size()+2);
    result.levels.push_back(a.filledM);
    for(const auto& block:blocks)
        result.levels.insert(result.levels.end(),block.count,
                             std::clamp(block.sum/block.count,end,a.filledM));
    result.levels.push_back(end);
    result.cutM=std::max(a.filledM-a.center.heightM,end-std::max(0.,b.center.heightM));
    for(size_t i=0;i<raw.size();++i) {
        double s=result.lengthM*(i+1)/(raw.size()+1);
        result.cutM=std::max(result.cutM,std::abs(raw[i]-result.stage(s)));
    }
    return result;
}

struct Projection {
    Vec3 origin,x,z;
    SurfaceLocal operator()(Vec3 u) const {
        auto g=geographic(u);
        const auto delta=geodeticToEcef(g.latDeg,g.lonDeg)-origin;
        return {dot(delta,x),dot(delta,z)};
    }
};

// Return both wavelengths to the exact graph node at each junction.
// The bank-normal width varies slightly with bend and local confinement.
// Scale depth reciprocally to keep the parabolic section area unchanged.
struct Bend {
    double width,phase,span;
    struct Shape {double right,scale,skew;};
    Shape shape(double s) const {
        const double u=tau*s/width;
        const double w=fade(std::min(s,span-s)/(2.8*width));
        const double bend=std::sin(u/11+phase);
        const double ripple=std::sin(u/4.9+phase*3);
        return {width*w*(0.32*bend+0.046*ripple),
                1+w*(0.06*std::sin(u/8.1+phase)+0.035*bend*ripple),
                w*(0.16*bend+0.06*ripple)};
    }
};

bool prefer(const SurfaceRiverSample& a,const SurfaceRiverSample& b) {
    if(a.cell<0) return false;
    if(b.cell<0) return true;
    if(a.depthM>0 && b.depthM>0) {
        if(a.stageM!=b.stageM) return a.stageM>b.stageM;
        return a.depthM>b.depthM;
    }
    return a.bankM<b.bankM;
}

} // namespace

bool SurfaceRivers::build(const phys::PlanetTerrain& planet,const SurfaceFrame& frame,double extentM) {
    const auto& o=frame.origin;
    if(!(extentM>0 && extentM<=2048 && std::abs(o.latDeg)<=90 && std::abs(o.lonDeg)<=180)
        || !std::isfinite(frame.zBearingDeg) || !std::isfinite(o.heightM)) return false;
    auto graph=planetDrainage(planet);
    if(!graph) return false;
    auto basis=localFrameAt(o.latDeg,o.lonDeg);
    double theta=std::remainder(frame.zBearingDeg,360.)*wgs84::deg;
    double sn=std::sin(theta),cs=std::cos(theta);
    Projection project{basis.originEcef,basis.east*cs-basis.north*sn,basis.east*sn+basis.north*cs};
    Vec3 q=sphere(o);
    std::vector<SurfaceRiverStrip> next;
    const auto& cells=graph->cells();
    for(int i=0;i<int(cells.size());++i) {
        const auto& c=cells[i];
        if(c.receiver<0 || !(c.dischargeM3s>0)) continue;
        const double width=7.2*std::sqrt(c.dischargeM3s);
        if(width<8) continue; // same minimum section as the coastal inlet
        const double halo=1.42*extentM+1.15*width+8;
        const Vec3 a=sphere(c.center);
        // A bank distance is measured normal to the local bend, while
        // the culling test uses the unbent arc. Allow for the obliquity.
        if(length(a-q)*radius>c.lengthM+halo+1.2*maxBank) continue;
        const auto& target=cells[c.receiver];
        Vec3 left=normalized(cross(a,sphere(target.center)));
        Arc arc{a,cross(left,a),left};
        const double near=std::atan2(dot(q,arc.tangent),dot(q,a))*radius;
        auto distance=[&](double span){
            return length(q-arc.at(std::clamp(near,0.,span)))*radius;
        };
        if(distance(c.lengthM)>halo+1.2*maxBank) continue;
        auto profile=fit(planet,arc,c,target);
        if(profile.levels.empty()) continue;
        const double bank=std::min(maxBank,64+0.22*width+4*profile.cutM);
        const double reach=halo+1.2*bank;
        if(distance(profile.lengthM)>reach) continue;

        const double depth=0.405*std::pow(c.dischargeM3s,0.39);
        const double speed=c.dischargeM3s/(width*depth*(2./3.));
        const auto hash=splitmix64(planet.params().detailSeed^uint64_t(i));
        const double span=profile.lengthM;
        Bend bend{width,tau*double(hash>>11)*0x1p-53,span};
        const int count=int(std::ceil(span/std::clamp(0.08*width,1.,16.)));
        const double step=span/count;
        const int first=std::clamp(int(std::floor((near-reach)/step))-1,0,count-1);
        const int last=std::clamp(int(std::ceil((near+reach)/step))+1,1,count);
        SurfaceRiverStrip strip;
        strip.points.reserve(last-first+1+2*capSteps);
        strip.cell=i;
        strip.receiver=c.receiver;
        strip.order=c.order;
        strip.outlet=profile.outlet;
        strip.lengthM=span;
        strip.dischargeM3s=c.dischargeM3s;
        strip.gradeLimit=bank;
        strip.invPitch=1/step;
        auto lo=project(arc.at(near-128)),hi=project(arc.at(near+128));
        const double norm=std::hypot(hi.x-lo.x,hi.z-lo.z);
        const double dx=(hi.x-lo.x)/norm,dz=(hi.z-lo.z)/norm;
        strip.axisX=dx;
        strip.axisZ=dz;
        auto centre=[&](double s){ return project(arc.bend(s,bend.shape(s).right)); };
        auto append=[&](double s,double cap) {
            auto shape=bend.shape(s);
            auto p=centre(s);
            auto a=centre(s-step),b=centre(s+step);
            const double inv=1/std::hypot(b.x-a.x,b.z-a.z);
            double vx=(b.x-a.x)*inv,vz=(b.z-a.z)*inv;
            const double taper=std::sqrt(std::max(0.,1-cap*cap));
            double w=width*shape.scale*taper;
            // Straight, parallel sections never fold over one another on
            // tight bends. Correct the projected width for oblique flow.
            double half=0.5*w/(dx*vx+dz*vz);
            double shift=0.5*cap*width;
            strip.points.push_back({p.x+shift*dx,p.z+shift*dz,s+shift,profile.stage(s),w,
                depth*taper*taper/shape.scale,vx,vz,speed*taper,shape.skew,half*dz,-half*dx});
        };
        // Extend round caps beyond springs and confluences. Ocean outlets
        // stop exactly at the last resolved point of land.
        if(first==0) for(int j=capSteps;j>0;--j) append(0,-double(j)/capSteps);
        for(int k=first;k<=last;++k) append(k==count ? span : k*step,0);
        if(last==count && !strip.outlet)
            for(int j=1;j<=capSteps;++j) append(span,double(j)/capSteps);
        strip.sideMin=1e30;
        strip.sideMax=-1e30;
        for(const auto& p:strip.points) {
            double side=p.x*dz-p.z*dx;
            double range=std::hypot(p.halfX,p.halfZ);
            strip.maxWidth=std::max(strip.maxWidth,2*range);
            strip.sideMin=std::min(strip.sideMin,side-range);
            strip.sideMax=std::max(strip.sideMax,side+range);
        }
        next.push_back(std::move(strip));
    }
    strips_=std::move(next);
    extent_=extentM;
    return true;
}

double SurfaceRiverStrip::mouthWeight(double station) const {
    if(!outlet || points.empty()) return 0;
    const double reach=std::clamp(0.5*points.back().widthM,32.,160.);
    const double u=std::clamp(1-(lengthM-station)/reach,0.,1.);
    return u*u*(3-2*u);
}

SurfaceRiverSample SurfaceRiverStrip::section(double x,double z,double& bankGrade) const {
    const double side=axisZ*x-axisX*z;
    if(side<sideMin-1.2*gradeLimit || side>sideMax+1.2*gradeLimit) return {};
    auto station=[&](const SurfaceRiverPoint& p) {return (x-p.x)*axisX+(z-p.z)*axisZ;};
    double first=station(points.front()),last=station(points.back());
    if(first < -gradeLimit || last>gradeLimit || (outlet && last>1e-7)) return {};
    // The global pitch is uniform. A short correction accounts for the
    // projection and the nonuniform intervals in rounded endpoint caps.
    const int end=int(points.size())-2;
    int origin=points.front().stationM<0 ? capSteps : 0;
    int i=std::clamp(origin+int(station(points[origin])*invPitch),0,end);
    while(i>0 && station(points[i])<0) --i;
    while(i<end && station(points[i+1])>0) ++i;
    const auto& a=points[i];
    const auto& b=points[i+1];
    double fa=station(a),fb=station(b);
    double t=std::clamp(fa/(fa-fb),0.,1.);
    auto mix=[t](double a,double b){return a+(b-a)*t;};
    double vx=mix(a.dirX,b.dirX),vz=mix(a.dirZ,b.dirZ);
    double inv=1/std::sqrt(vx*vx+vz*vz);
    vx*=inv;
    vz*=inv;
    const double across=(x-mix(a.x,b.x))*vz-(z-mix(a.z,b.z))*vx;
    // Project the same interpolated edges used by the mesh onto the
    // local flow normal. Interpolate area, not width and depth separately,
    // to conserve discharge at every position between adjacent sections.
    const double width=2*(mix(a.halfX,b.halfX)*vz-mix(a.halfZ,b.halfZ)*vx);
    double d=std::abs(across)-0.5*width;
    if(first<0 || last>0) {
        double over=std::max(-first,last);
        d=std::sqrt(across*across+over*over);
    }
    if(d>gradeLimit) return {};
    const bool cap=a.stationM<0 || b.stationM>lengthM;
    const double depth=cap ? mix(a.depthM,b.depthM)
                           : mix(a.depthM*a.widthM,b.depthM*b.widthM)/width;
    const double r=width>0 ? std::clamp(2*across/width,-1.,1.) : 0;
    const double shape=depth*(1+mix(a.skew,b.skew)*r);
    bankGrade=width>0 ? 4*shape/width : 0;
    return {cell,mix(a.stageM,b.stageM),shape*(1-r*r),width,across,d,vx,vz,
            d<0 ? mix(a.velocityMps,b.velocityMps) : 0,mix(mouthWeight(a.stationM),mouthWeight(b.stationM))};
}

SurfaceRiverSample SurfaceRivers::sample(double x,double z) const {
    SurfaceRiverSample best;
    if(!(std::abs(x)<=extent_ && std::abs(z)<=extent_)) return best;
    for(const auto& strip:strips_) {
        double grade=0;
        auto s=strip.section(x,z,grade);
        if(s.bankM<=8+0.22*s.widthM && prefer(s,best)) best=s;
    }
    return best;
}

SurfaceRiverSample SurfaceRivers::water(double x,double z,double bed,double tide) const {
    auto s=sample(x,z);
    s.stageM+=tide*s.oceanBlend;
    if(s.cell<0 || !(s.bankM<0 && s.stageM>tide && s.stageM>bed)) return {};
    s.depthM=s.stageM-bed;
    return s;
}

double SurfaceRivers::mirrorStage(double x,double z,double tide) const {
    // The projected mirror is exact at the nearest section. The shader
    // fades back to the sky as the channel departs from the tangent plane.
    double best=1e30,level=tide;
    for(const auto& strip:strips_) for(size_t i=1;i<strip.points.size();++i){
        const auto& a=strip.points[i-1];
        const auto& b=strip.points[i];
        double dx=b.x-a.x,dz=b.z-a.z;
        double t=std::clamp(((x-a.x)*dx+(z-a.z)*dz)/std::max(dx*dx+dz*dz,1e-16),0.,1.);
        double px=a.x+t*dx-x,pz=a.z+t*dz-z;
        double d=px*px+pz*pz;
        if(d>=best) continue;
        best=d;
        level=std::lerp(a.stageM+strip.mouthWeight(a.stationM)*tide,
                        b.stageM+strip.mouthWeight(b.stationM)*tide,t);
    }
    return std::max(level,tide);
}

bool SurfaceRivers::carve(double x0,double z0,int nx,int nz,std::span<float> heights) const {
    if(extent_<=0 || nx<1 || nz<1 || nx>2048 || nz>2048 || size_t(nx*nz)!=heights.size() ||
       !(x0>=-extent_ && z0>=-extent_ && x0+(nx-1)<=extent_ && z0+(nz-1)<=extent_)) return false;
    if(strips_.empty()) return true;
    for(float h:heights) if(!std::isfinite(h)) return false;
    struct Span { const SurfaceRiverStrip* strip; int first,last; };
    std::vector<Span> spans;
    for(int j=0;j<nz;++j) {
        auto row=heights.data()+j*nx;
        auto [low,high]=std::minmax_element(row,row+nx);
        if(*high<=0) continue;
        double z=z0+j;
        int first=nx,last=0;
        spans.clear();
        // Intersect the row with each oriented strip before evaluating
        // any sections. Row extrema give a conservative upper bound on
        // every apron in this row without enlarging a narrow stream to
        // the largest cut anywhere along the entire drainage reach.
        for(const auto& strip:strips_) {
            const auto& a=strip.points.front();
            const auto& b=strip.points.back();
            const double relief=std::max(a.stageM-*low,*high-b.stageM);
            const double apron=std::min(strip.gradeLimit,8+0.22*strip.maxWidth+3.5*relief);
            double xMin=x0,xMax=x0+(nx-1);
            auto clip=[&](double slope,double intercept,double lo,double hi) {
                if(std::abs(slope)<1e-12) {
                    if(intercept<lo-1e-6 || intercept>hi+1e-6) xMax=xMin-1;
                    return;
                }
                double left=(lo-intercept)/slope,right=(hi-intercept)/slope;
                if(left>right) std::swap(left,right);
                xMin=std::max(xMin,left);
                xMax=std::min(xMax,right);
            };
            const double dx=strip.axisX,dz=strip.axisZ;
            clip(dz,-z*dx,strip.sideMin-1.2*apron,strip.sideMax+1.2*apron);
            clip(dx,z*dz,dx*a.x+dz*a.z-apron,dx*b.x+dz*b.z+apron);
            if(xMax<xMin) continue;
            int start=std::max(0,int(std::floor(xMin-x0)));
            int end=std::min(nx,int(std::ceil(xMax-x0))+1);
            spans.push_back({&strip,start,end});
            first=std::min(first,start);
            last=std::max(last,end);
        }
        for(int i=first;i<last;++i) {
            float& h=row[i];
            if(h<=0) continue;
            SurfaceRiverSample best;
            double result=h;
            for(const auto& span:spans) {
                if(i<span.first || i>=span.last) continue;
                const auto& strip=*span.strip;
                double grade=0;
                auto s=strip.section(x0+i,z,grade);
                if(!prefer(s,best)) continue;
                if(s.bankM<=0) result=s.stageM-s.depthM;
                else {
                    // Continue the submerged tangent through the bank, then
                    // blend back to the original valley over a wider apron on
                    // steep cuts. The shore is smooth at both boundaries.
                    const double d=s.bankM;
                    const double apron=std::min(strip.gradeLimit,
                        8+0.22*s.widthM+3.5*std::abs(h-s.stageM));
                    if(d>=apron) continue;
                    const double roll=std::max(2.,0.12*s.widthM);
                    double bank=s.stageM+grade*d/(1+d/roll);
                    result=std::lerp(bank,double(h),fade(d/apron));
                }
                best=s;
            }
            h=float(result);
        }
    }
    return true;
}

} // namespace tl
