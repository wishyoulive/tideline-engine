#include "world/surface_route.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace tl {
namespace {
using namespace phys;
using namespace wgs84;
constexpr double pi=180*deg;
constexpr int64_t tag=int64_t(1)<<40;
constexpr uint32_t side=1u<<surfaceRegionLevel;
constexpr int64_t faceSize=int64_t(side)*side;

bool valid(const GeoPoint& p) {
    return std::abs(p.latDeg)<=90 && std::abs(p.lonDeg)<=180 && std::isfinite(p.heightM);
}
double wrap(double d) {
    d=std::remainder(d,360.);
    return d==180 ? -180 : d;
}
// Avoid an artificial nonzero east component on a pole-crossing meridian.
double sine(double degrees) {
    double d=wrap(degrees);
    if(std::abs(d)>90) d=std::copysign(180-std::abs(d),d);
    return std::sin(d*deg);
}
double cosine(double degrees) {
    return std::sin((90-std::abs(wrap(degrees)))*deg);
}
double reduced(double lat) { return std::atan2((1-f)*sine(lat),cosine(lat)); }

// On the auxiliary sphere, t = sin(reduced latitude) = y cos(s) + x sin(s).
// The ellipsoid metric gives ds_earth/ds = a D, D = (1-f) sqrt(1+ep2 t²).
// The longitude correction per radian is Clairaut's constant times
// (1-D)/(1-t²). Its series is regular even when the path meets a pole.
struct Arc {
    double distance, correction, speed, sn, cs, t, tangent;
};
Arc integrate(double x,double y,double s) {
    double sn=std::sin(s), cs=std::cos(s);
    double t=y*cs+x*sn, tangent=x*cs-y*sn;
    double speed=(1-f)*std::sqrt(1+ep2*t*t);
    double dist=(1-f)*s, correction=f*s;
    // Recur the integrals of t^(2n) using d(t^(2n-1) t')/ds.
    // The next omitted term of D is below 1.1e-17 on WGS84.
    double power=s, start=x*y, end=t*tangent, amplitude=x*x+y*y;
    double coefficient=1-f, tail=f;
    for(int n=1;n<=6;++n) {
        power=((2*n-1)*amplitude*power-(end-start))/(2*n);
        start*=y*y;
        end*=t*t;
        coefficient*=ep2*(1.5-n)/n;
        tail-=coefficient;
        dist+=power*coefficient;
        correction+=power*tail;
    }
    return {dist*a,correction,speed*a,sn,cs,t,tangent};
}

// The output axis is the forward tangent, including when moving backwards.
SurfaceFrame direct(const GeoPoint& p,double bearing,double distance) {
    if(distance==0) return {p,bearing};
    double y=(1-f)*sine(p.latDeg), c=cosine(p.latDeg);
    double norm=std::hypot(y,c);
    y/=norm;
    c/=norm;
    double sa=sine(bearing), ca=cosine(bearing);
    double x=c*ca, clairaut=c*sa;
    double s=distance/a;
    auto arc=integrate(x,y,s);
    for(int k=0;k<4;++k) {
        double next=s+(distance-arc.distance)/arc.speed;
        if(next==s) break;
        s=next;
        arc=integrate(x,y,s);
    }
    double horizontal=std::hypot(clairaut,arc.tangent);
    double lat=std::atan2(arc.t,(1-f)*horizontal)/deg;
    double omega=std::atan2(sa*arc.sn,c*arc.cs-y*ca*arc.sn);
    double heading=std::atan2(clairaut,arc.tangent)/deg;
    if(horizontal<8e-15) {
        // Longitude at a pole is a coordinate choice. Use the starting
        // meridian and project the incoming tangent into that same frame.
        omega=0;
        lat=std::copysign(90.,arc.t);
        heading=std::atan2(sa*arc.cs,arc.t*(c*arc.sn+y*ca*arc.cs))/deg;
    }
    double lon=wrap(p.lonDeg+(omega-clairaut*arc.correction)/deg);
    return {{lat,lon,p.heightM},heading};
}

// Use symmetry to start from the endpoint farther from the equator,
// in the southern hemisphere. The shortest arc then ends northbound
// and subtends at most pi on the auxiliary sphere. In this branch the
// longitude difference increases with initial bearing, even when two
// distinct geodesics reach the same point near the antipode.
SurfaceLeg shortest(double lat1,double lat2,double lon) {
    bool reverse=std::abs(lat1)<std::abs(lat2);
    if(reverse) std::swap(lat1,lat2);
    double sign=std::signbit(lat1) ? 1 : -1;
    double s1=sine(lat1), s2=sine(lat2);
    double n1=std::sqrt(1-e2*s1*s1), n2=std::sqrt(1-e2*s2*s2);
    double y1=(1-f)*sign*s1/n1, y2=(1-f)*sign*s2/n2, c=cosine(lat1)/n1;
    // Subtract the original latitudes first so opposite inputs stay
    // exactly opposite. Roundoff in this difference can flip a branch.
    double h=std::abs(lat1), l=std::abs(lat2);
    double sum=h+l<=90 ? h+l : (90-h)+(90-l);
    double gap=(1-e2)*sine(h-l)*sine(sum)/(n1*n1*n2*n2);
    double lambda=std::abs(lon)*deg;
    if(lat1==0 && lambda<=pi*(1-f))
        return {std::copysign(90.,lon),a*lambda};
    // Bisect the angle relative to east for precision near the equator.
    double low=lat1==0 ? 0 : -pi/2, high=pi/2;
    SurfaceLeg result;
    for(int i=0;i<144;++i) {
        double mid=(low+high)/2;
        if(mid==low || mid==high) break;
        double x1=-c*std::sin(mid), x2=std::sqrt(x1*x1+gap);
        double clairaut=c*std::cos(mid);
        // Subtract sin/cos products without cancellation at equal or
        // opposite latitudes. Both products have the same positive scale.
        double cr=y2*x1-y1*x2;
        if(y2*x1<0) cr=-gap*(x1*x1+y1*y1)/(y2*x1+y1*x2);
        cr=std::abs(cr);
        double s=std::atan2(cr,x1*x2+y1*y2);
        double cosOmega=x1*x2+clairaut*clairaut*y1*y2;
        auto arc=integrate(x1,y1,s);
        double error=lambda<=pi/2
            ? std::atan2(clairaut*cr,cosOmega)-lambda
            : (180-std::abs(lon))*deg-std::atan2(clairaut*cr,-cosOmega);
        error-=clairaut*arc.correction;
        double bearing=std::atan2(std::copysign(clairaut,lon),sign*(reverse ? -x2 : x1))/deg;
        result={wrap(bearing),arc.distance};
        if(error==0) break;
        if(error<0) low=mid;
        else high=mid;
    }
    return result;
}

double headingAt(const SurfaceFrame& frame,const GeoPoint& point) {
    // Even a nanometre of endpoint roundoff near a pole can change the
    // longitude label. Compare physical axes in the same tangent plane.
    auto from=localFrameAt(frame.origin.latDeg,frame.origin.lonDeg);
    auto to=localFrameAt(point.latDeg,point.lonDeg);
    auto axis=from.north*cosine(frame.zBearingDeg)+from.east*sine(frame.zBearingDeg);
    return std::atan2(dot(axis,to.east),dot(axis,to.north))/deg;
}
} // namespace

bool surfaceTravel(const SurfaceFrame& start,double bearingDeg,double signedMetres,SurfaceFrame& out) {
    if(!valid(start.origin) || !std::isfinite(start.zBearingDeg) ||
       !std::isfinite(bearingDeg) || !(std::abs(signedMetres)<=1e10)) return false;
    double angle=wrap(bearingDeg);
    auto result=direct(start.origin,angle,signedMetres);
    // A geodesic parallel transports its tangent. Every vector making a
    // fixed angle with that tangent therefore travels without a yaw jump.
    result.zBearingDeg=wrap(result.zBearingDeg-angle+wrap(start.zBearingDeg));
    out=result;
    return true;
}

bool surfaceMove(const SurfaceFrame& start,SurfaceLocal offset,SurfaceFrame& out) {
    if(!std::isfinite(start.zBearingDeg)) return false;
    double az=wrap(start.zBearingDeg)+std::atan2(offset.x,offset.z)/deg;
    return surfaceTravel(start,az,std::hypot(offset.x,offset.z),out);
}

bool surfaceLeg(const GeoPoint& start,const GeoPoint& end,SurfaceLeg& out) {
    if(!valid(start) || !valid(end)) return false;
    double lon=wrap(end.lonDeg-start.lonDeg);
    if(lon==0 || lon==-180 || std::abs(start.latDeg)==90 || std::abs(end.latDeg)==90) {
        double b1=reduced(start.latDeg), b2=reduced(end.latDeg);
        double s=b2-b1;
        if(lon==-180 && std::abs(start.latDeg)<90 && std::abs(end.latDeg)<90) {
            double sum=start.latDeg+end.latDeg;
            s=std::copysign(pi,sum==0 ? start.latDeg : sum)-(b1+b2);
        }
        double heading=s>=0 ? 0. : 180.;
        if(start.latDeg==90) heading=180.-lon;
        if(start.latDeg==-90) heading=lon;
        out={wrap(heading),std::abs(integrate(std::cos(b1),std::sin(b1),s).distance)};
        return true;
    }
    // Below this latitude, neither endpoint differs from the equator by
    // as much as a femtometre. Avoid squaring subnormal numbers.
    if(std::max(std::abs(start.latDeg),std::abs(end.latDeg))<1e-21)
        out=shortest(0.,0.,lon);
    else out=shortest(start.latDeg,end.latDeg,lon);
    return true;
}

bool surfaceLocal(const SurfaceFrame& start,const GeoPoint& point,SurfaceLocal& out) {
    SurfaceLeg leg;
    if(!std::isfinite(start.zBearingDeg) || !surfaceLeg(start.origin,point,leg)) return false;
    double angle=leg.bearingDeg-wrap(start.zBearingDeg);
    out={leg.distanceM*sine(angle),leg.distanceM*cosine(angle)};
    return true;
}

bool surfaceInterpolate(const SurfaceFrame& start,const GeoPoint& end,double fraction,SurfaceFrame& out) {
    SurfaceLeg leg;
    if(!(fraction>=0 && fraction<=1) || !surfaceLeg(start.origin,end,leg)) return false;
    SurfaceFrame moved;
    if(!surfaceTravel(start,leg.bearingDeg,leg.distanceM*fraction,moved)) return false;
    moved.origin.heightM=std::lerp(start.origin.heightM,end.heightM,fraction);
    if(fraction==1) {
        moved.zBearingDeg=wrap(headingAt(moved,end));
        moved.origin=end;
    }
    out=moved;
    return true;
}

bool surfaceRebase(const SurfaceFrame& oldFrame,const SurfaceFrame& newFrame,
                   SurfaceLocal& position,double& yawDeg) {
    SurfaceFrame oldPoint,newPoint;
    SurfaceLocal transformed;
    if(!std::isfinite(yawDeg) || !surfaceMove(oldFrame,position,oldPoint) ||
       !surfaceLocal(newFrame,oldPoint.origin,transformed) ||
       !surfaceMove(newFrame,transformed,newPoint)) return false;
    yawDeg=wrap(wrap(yawDeg)+headingAt(newPoint,oldPoint.origin)-oldPoint.zBearingDeg);
    position=transformed;
    return true;
}

int64_t surfaceRegion(const GeoPoint& point) {
    if(!valid(point)) return 0;
    auto d=geodeticToUnit(point.latDeg,point.lonDeg);
    double x=std::abs(d.x), y=std::abs(d.y), z=std::abs(d.z);
    // Snap floating-point arithmetic noise at shared boundaries. Ties
    // prefer X, then Y, then Z and the upper cell within a face.
    constexpr double tol=128*std::numeric_limits<double>::epsilon();
    int face;
    double u,v;
    if(x+tol>=std::max(y,z)) {
        face=d.x>0 ? 0 : 1;
        u=-d.z/d.x; v=d.y/x;
    } else if(y+tol>=z) {
        face=d.y>0 ? 2 : 3;
        u=d.x/y; v=-d.z/d.y;
    } else {
        face=d.z>0 ? 4 : 5;
        u=d.x/d.z; v=d.y/z;
    }
    auto index=[](double h) {
        double cell=(h+1)*(side/2);
        if(std::abs(cell-std::round(cell))<side*tol) cell=std::round(cell);
        return uint32_t(std::clamp(cell,0.,double(side-1)));
    };
    return tag+face*faceSize+int64_t(index(v))*side+index(u);
}

bool surfaceRegionValid(int64_t id) { return id>=tag && id<tag+6*faceSize; }
bool surfaceTile(int64_t id,TileKey& tile) {
    if(!surfaceRegionValid(id)) return false;
    id-=tag;
    tile={uint8_t(id/faceSize),surfaceRegionLevel,uint32_t(id%side),uint32_t((id/side)%side)};
    return true;
}

bool surfaceFrame(int64_t id,SurfaceFrame& out) {
    TileKey tile;
    if(!surfaceTile(id,tile)) return false;
    Vec3 d=tileLocalToDirection(tile,0.5,0.5);
    double lat=std::atan2(d.z,(1-e2)*std::hypot(d.x,d.y))/deg;
    double lon=std::atan2(d.y,d.x)/deg;
    // Differentiate the ray/ellipsoid intersection along increasing cube
    // t. Projecting with the radial ray keeps the axis continuous at poles.
    Vec3 axis=tile.face==2 ? Vec3{0,0,-1} : tile.face==3 ? Vec3{0,0,1} : Vec3{0,1,0};
    auto f=localFrameAt(lat,lon);
    Vec3 tangent=axis-d*(dot(f.up,axis)/dot(f.up,d));
    out={{lat,lon,0},std::atan2(dot(tangent,f.east),dot(tangent,f.north))/deg};
    return true;
}
} // namespace tl
