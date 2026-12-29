// Independent WGS84 reference legs, coordinate round trips and persistent
// ownership across the boundaries of all six geocentric cube faces.
#include "world/surface_route.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl;
using namespace tl::phys;

#define CHECK(condition) do { if(!(condition)) { \
    std::fprintf(stderr,"surface_route line %d: %s\n",__LINE__,#condition); std::abort(); \
} } while(false)

namespace {
double difference(double a,double b) { return std::abs(std::remainder(a-b,360.)); }
double distance(GeoPoint a,GeoPoint b) {
    return length(geodeticToEcef(a.latDeg,a.lonDeg)-geodeticToEcef(b.latDeg,b.lonDeg));
}
Vec3 forward(SurfaceFrame f,double yaw) {
    auto basis=localFrameAt(f.origin.latDeg,f.origin.lonDeg);
    double az=(f.zBearingDeg+180-yaw)*wgs84::deg;
    return basis.east*std::sin(az)+basis.north*std::cos(az);
}
GeoPoint geodetic(Vec3 d) {
    return {std::atan2(d.z,(1-wgs84::e2)*std::hypot(d.x,d.y))/wgs84::deg,
            std::atan2(d.y,d.x)/wgs84::deg};
}

void reference() {
    // PROJ geod +ellps=WGS84 -I -f %.15f -F %.10f
    struct Leg {GeoPoint p,q; double bearing,metres;};
    const Leg legs[]={
        {{19.5,-154.9},{26,14},13.661063321549641,14830642.0262678526},
        {{-33.87,151.21},{-41.29,174.78},118.556914817905295,2230016.9335800428},
        {{89.95,178.9},{89.971,-171.5},12.731116519078332,2451.1967996912},
        {{-89.999,87},{-89.998,-134},152.395957947804163,316.2900233591},
        {{0,179.9998},{0,-179.9998},90,44.5277963188},
        {{0,0},{0,179.9},9.54567269473891,20003008.4215094112},
        {{7.3255627939627885,-51.63360552469243},{-7.326765646237208,128.90766464733758},
            -115.81550376908082,19976840.3815100044},
        {{-43.43546895735915,112.01802293961407},{43.43546895735915,-67.655467864152},
            -131.89958056788063,19994092.2158183008},
        {{1e-12,31},{5e-13,140},89.99999999999912,12133824.4964668211},
        {{-40,11},{29,-169},-180,18783671.7521578483},
        {{0,0},{0,-180},0,20003931.458625447},
    };
    for(auto r:legs) {
        SurfaceLeg leg;
        CHECK(surfaceLeg(r.p,r.q,leg));
        CHECK(std::abs(leg.distanceM-r.metres)<1e-6);
        CHECK(difference(leg.bearingDeg,r.bearing)<1e-8);
        SurfaceFrame start{r.p,37},reached;
        CHECK(surfaceTravel(start,leg.bearingDeg,leg.distanceM,reached));
        CHECK(distance(reached.origin,r.q)<2e-6);
        start.origin.heightM=-2;
        r.q.heightM=70;
        CHECK(surfaceInterpolate(start,r.q,0,reached));
        CHECK(distance(reached.origin,r.p)==0 && reached.origin.heightM==-2);
        CHECK(surfaceInterpolate(start,r.q,0.25,reached));
        CHECK(reached.origin.heightM==16);
        CHECK(surfaceLeg(reached.origin,r.q,leg));
        CHECK(std::abs(leg.distanceM-0.75*r.metres)<2e-6);
        CHECK(surfaceInterpolate(start,r.q,1,reached));
        CHECK(reached.origin.latDeg==r.q.latDeg && reached.origin.lonDeg==r.q.lonDeg);
        CHECK(reached.origin.heightM==r.q.heightM);
    }
    // Signed distance, multiple revolutions, a pole and a dateline crossing.
    struct Direct {SurfaceFrame start; double metres; SurfaceFrame end;};
    const Direct paths[]={
        {{{33.4,12.8},17.9},-3779278.6,{{0.55961795912161,2.91881419689966},14.88435136734631}},
        {{{86,170},29.4},43009812.05,{{66.51849872047022,-43.90802755564584},175.06726062206633}},
        {{{-89.999,-176.43},180},266.75,{{-89.99861177817235,3.57},0}},
        {{{12.5,170},65.3},2345678.9,{{20.45019977085326,-169.60651397240574},71.15481778924728}},
    };
    for(auto& r:paths) {
        SurfaceFrame end;
        CHECK(surfaceTravel(r.start,r.start.zBearingDeg,r.metres,end));
        CHECK(distance(end.origin,r.end.origin)<2e-6);
        CHECK(difference(end.zBearingDeg,r.end.zBearingDeg)<1e-8);
        CHECK(surfaceTravel(end,end.zBearingDeg,-r.metres,end));
        CHECK(distance(end.origin,r.start.origin)<2e-6);
        CHECK(difference(end.zBearingDeg,r.start.zBearingDeg)<1e-8);
    }
}

void poles() {
    for(double sign:{1.,-1.}) {
        for(int lon=-180;lon<=180;lon+=15) {
            CHECK(surfaceRegion({90*sign,double(lon)})==surfaceRegion({90*sign,0}));
            SurfaceFrame f{{90*sign,double(lon)},102};
            SurfaceFrame east;
            CHECK(surfaceMove(f,{20,0},east));
            SurfaceLocal offset;
            CHECK(surfaceLocal(f,east.origin,offset));
            CHECK(std::hypot(offset.x-20,offset.z)<1e-7);
            CHECK(surfaceMove(east,{-20,0},east));
            CHECK(distance(east.origin,f.origin)<1e-7);
            CHECK(length(forward(f,0)-forward(east,0))<1e-11);
        }
        // A geodesic triangle with two meridians and an equatorial edge
        // rotates a transported axis by the angle between the meridians.
        SurfaceFrame path{{0,0},0};
        CHECK(surfaceInterpolate(path,{0,90},1,path));
        CHECK(surfaceInterpolate(path,{90*sign,31},1,path));
        CHECK(surfaceInterpolate(path,{0,0},1,path));
        CHECK(difference(path.zBearingDeg,-90*sign)<1e-10);
        SurfaceFrame source{{89.999*sign,-121},7.1},end,middle;
        CHECK(surfaceInterpolate(source,{89.999*sign,59},0.5,middle));
        CHECK(std::abs(middle.origin.latDeg)==90);
        CHECK(surfaceInterpolate(source,{89.999*sign,59},1,end));
        CHECK(length(forward(source,23)-forward(end,23))<4e-5);
        CHECK(length(forward(middle,23)-forward(end,23))<2e-5);
    }
}

void tiles() {
    constexpr int64_t tag=int64_t(1)<<40, side=1<<surfaceRegionLevel;
    double maxRadius=0, maxWidth=0;
    const int64_t offsets[]={0,1,side/4,side/2-1,side/2,3*side/4,side-2,side-1};
    for(int face=0;face<6;++face) for(auto x:offsets) for(auto y:offsets) {
        int64_t id=tag+(face*side+y)*side+x;
        TileKey key;
        SurfaceFrame chart;
        CHECK(surfaceTile(id,key) && surfaceFrame(id,chart));
        CHECK(key.face==face && key.level==surfaceRegionLevel && key.ix==x && key.iy==y);
        CHECK(surfaceRegion(chart.origin)==id);
        auto point=[&](double u,double v){return geodetic(tileLocalToDirection(key,u,v));};
        CHECK(distance(point(0.5,0.5),chart.origin)<1e-7);
        SurfaceLeg leg;
        CHECK(surfaceLeg(chart.origin,point(0.5,1),leg));
        CHECK(difference(leg.bearingDeg,chart.zBearingDeg)<1e-5);
        for(double u:{0.,1.}) for(double v:{0.,1.}) {
            auto corner=point(u,v);
            CHECK(surfaceLeg(chart.origin,corner,leg));
            maxRadius=std::max(maxRadius,leg.distanceM);
            CHECK(surfaceLeg(corner,point(1-u,v),leg));
            maxWidth=std::max(maxWidth,leg.distanceM);
            CHECK(surfaceLeg(corner,point(u,1-v),leg));
            maxWidth=std::max(maxWidth,leg.distanceM);
            CHECK(surfaceRegion(point(std::lerp(u,0.5,1e-5),std::lerp(v,0.5,1e-5)))==id);
        }
    }
    CHECK(maxRadius<surfaceRegionRadiusM && maxWidth<surfaceRegionWidthM);
    for(int lat=-90;lat<=90;++lat) {
        CHECK(surfaceRegion({double(lat),-180})==surfaceRegion({double(lat),180}));
    }
    auto face=[](GeoPoint p) {
        TileKey t;
        CHECK(surfaceTile(surfaceRegion(p),t));
        return t.face;
    };
    CHECK(face({0,45})==0 && face({0,45.000001})==2);
    CHECK(face({0,-135})==1 && face({0,-134.999999})==3);
    CHECK(face(geodetic({1,1,1}))==0 && face(geodetic({0,-1,-1}))==3);
    std::printf("384 regions, greatest sampled radius %.4f m and edge %.4f m\n",maxRadius,maxWidth);
}

void rebase() {
    uint64_t seed=397612;
    auto random=[&](double scale){seed=splitmix64(seed); return scale*(2*hashToUnit(seed)-1);};
    double precision=0,rotation=0;
    for(int i=0;i<3000;++i) {
        double lat=random(90),lon=random(180);
        if(i%5==0) lat=std::copysign(90-std::abs(random(0.0006)),lat);
        if(i%5==1) lon=std::copysign(180-std::abs(random(0.0006)),lon);
        if(i%5==2) lon=std::copysign(45+random(0.0006),lon);
        SurfaceFrame start{{lat,lon},random(180)},target,canonical,rebased;
        SurfaceLocal before{random(140),random(140)},after=before;
        double yaw=random(180),original=yaw;
        CHECK(surfaceMove(start,before,target));
        auto id=surfaceRegion(target.origin);
        CHECK(surfaceFrame(id,canonical));
        CHECK(surfaceRebase(start,canonical,after,yaw));
        CHECK(std::hypot(after.x,after.z)<surfaceRegionRadiusM);
        CHECK(surfaceMove(canonical,after,rebased));
        CHECK(surfaceRegion(rebased.origin)==id);
        precision=std::max(precision,distance(target.origin,rebased.origin));
        rotation=std::max(rotation,length(forward(target,original)-forward(rebased,yaw)));
        CHECK(surfaceRebase(canonical,start,after,yaw));
        CHECK(std::hypot(before.x-after.x,before.z-after.z)<1e-6);
        CHECK(difference(original,yaw)<1e-8);
    }
    CHECK(precision<1e-6 && rotation<1e-10);
    std::printf("3000 rebases, greatest error %.3g m and %.3g in forward vector\n",precision,rotation);
}

void rejected() {
    double nan=std::numeric_limits<double>::quiet_NaN();
    SurfaceFrame sentinel{{24,90},1};
    for(int64_t id:{int64_t(0),int64_t(-1),std::numeric_limits<int64_t>::min(),
                    std::numeric_limits<int64_t>::max(),(int64_t(1)<<40)+(int64_t(6)<<34)}) {
        CHECK(!surfaceRegionValid(id));
        CHECK(!surfaceFrame(id,sentinel));
    }
    CHECK(surfaceRegion({91,0})==0 && surfaceRegion({nan,43})==0);
    CHECK(!surfaceTravel({},0,1e15,sentinel) && !surfaceTravel({},nan,1,sentinel));
    CHECK(!surfaceMove({},{0,nan},sentinel));
    CHECK(!surfaceInterpolate({},{0,181},1,sentinel));
    CHECK(!surfaceInterpolate({},{},1.01,sentinel));
    CHECK(sentinel.origin.latDeg==24 && sentinel.origin.lonDeg==90 && sentinel.zBearingDeg==1);
    SurfaceLocal offset{22,-7};
    double yaw=60;
    CHECK(!surfaceRebase({},{{0,-182}},offset,yaw));
    CHECK(offset.x==22 && offset.z==-7 && yaw==60);
}
} // namespace

int main() {
    reference();
    poles();
    tiles();
    rebase();
    rejected();
    std::puts("PASS signed WGS84 legs, shortest interpolation, poles, dateline, cube regions and camera rebasing");
}
