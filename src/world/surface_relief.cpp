#include "world/surface_relief.h"
#include <algorithm>
#include <array>
#include <cmath>

namespace tl {
namespace {
using namespace phys;
using Axes=std::array<double,3>;
constexpr double radius=wgs84::a;
constexpr double polar=1-wgs84::f;
constexpr double spacing=8.; // globally anchored reconstruction knots [m]

// Use the ellipsoid scaled to a sphere along its polar axis. Two Cartesian
// coordinates suffice wherever the third stays away from zero. Blend the
// overlapping projections so neither a cube edge nor a pole is special.
Axes scaled(const Vec3& v) { return {v.x,v.y,v.z/polar}; }
double unit(double x) { return std::clamp(x,0.,1.); }
struct Chart {
    int axis,u,v;
    double sign;
    Vec3 earth(double x,double z) const {
        Axes p;
        p[u]=x;
        p[v]=z;
        p[axis]=sign*std::sqrt(radius*radius-x*x-z*z);
        return {p[0],p[1],polar*p[2]};
    }
};

struct Bounds { double x0,z0,x1,z1; };
template<class T> struct Grid {
    int x0,z0,nx,nz;
    double step;
    std::vector<T> data;
    Grid(Bounds b,double pitch,int border)
        : x0(int(std::floor(b.x0/pitch))-border),z0(int(std::floor(b.z0/pitch))-border),
          nx(int(std::floor(b.x1/pitch))+border+2-x0),
          nz(int(std::floor(b.z1/pitch))+border+2-z0),step(pitch),data(nx*nz) {}
    T& at(int i,int j) { return data[j*nx+i]; }
    Bounds bounds() const { return {x0*step,z0*step,(x0+nx-1)*step,(z0+nz-1)*step}; }
    template<class F> void fill(F sample) {
        for(int j=0;j<nz;++j)
            for(int i=0;i<nx;++i) at(i,j)=sample((x0+i)*step,(z0+j)*step);
    }
    template<class F> T sample(double x,double z,F mix) const {
        double a=x/step-x0,b=z/step-z0;
        int i=int(a),j=int(b);
        auto p=data.data()+j*nx+i;
        return mix(mix(p[0],p[1],a-i),mix(p[nx],p[nx+1],a-i),b-j);
    }
};

struct Climate {
    double beachGrade,weathering,uplift;
    static Climate mix(Climate a,Climate b,double w) {
        return {std::lerp(a.beachGrade,b.beachGrade,w),std::lerp(a.weathering,b.weathering,w),
                std::lerp(a.uplift,b.uplift,w)};
    }
};

// Downscale the planet field without generating a different landscape for
// each window. Sand-rich shores grade more gently. Cold, thin regolith
// and tectonic uplift preserve a larger fraction of short-wave relief.
Grid<double> reconstruct(const PlanetTerrain& planet,uint64_t key,Chart c,Bounds area) {
    Grid<double> fine(area,spacing,1);
    Grid<Climate> climate(fine.bounds(),1536,0);
    climate.fill([&](double x,double z) {
        Vec3 p=normalized(c.earth(x,z));
        auto soil=planet.soilAt(p);
        double warm=unit((planet.annualMeanTemperatureK(p)-263.15)/30);
        double uplift=unit(planet.tectonicState(p).convergencePerMyr/0.045);
        return Climate{0.022+0.046*(1-soil.sandFrac)+0.034*uplift,
                       (soil.depthM/(soil.depthM+0.6))*(0.45+0.55*warm),uplift};
    });
    Grid<double> bed(fine.bounds(),192,1);
    bed.fill([&](double x,double z) { return planet.elevationM(c.earth(x,z)); });
    // Undo the polar stretch and project the finite differences into the
    // ellipsoid tangent plane. The chart axes can be foreshortened.
    Grid<double> grade(fine.bounds(),bed.step,0);
    for(int j=0;j<grade.nz;++j) for(int i=0;i<grade.nx;++i) {
        double dx=(bed.at(i+2,j+1)-bed.at(i,j+1))/(2*bed.step);
        double dz=(bed.at(i+1,j+2)-bed.at(i+1,j))/(2*bed.step);
        Axes grad{};
        grad[c.u]=dx;
        grad[c.v]=dz;
        auto p=c.earth((grade.x0+i)*grade.step,(grade.z0+j)*grade.step);
        auto normal=normalized({p.x,p.y,p.z/(polar*polar)});
        grade.at(i,j)=length(cross(normal,{grad[0],grad[1],grad[2]/polar}));
    }
    auto mix=[](double a,double b,double t){ return a+(b-a)*t; };
    fine.fill([&](double x,double z) {
        auto site=climate.sample(x,z,Climate::mix);
        double h=bed.sample(x,z,mix);
        double g=std::max(0.002,grade.sample(x,z,mix));
        Vec3 p=c.earth(x,z);
        double hill=gradientNoise3D(p*(1./174),key);
        double spur=gradientNoise3D(p*(1./61),key+1);
        double hummock=gradientNoise3D(p*(1./21),key+2);
        // h/|grad h| estimates signed distance to the zero contour.
        // A bounded foreshore correction blends into the shelf and land.
        double d=h/g;
        double shift=(9*spur+6*hill)/(1+d*d/(85*85));
        double shore=d+shift;
        h+=g*shift+(site.beachGrade-g)*shore/((1+std::abs(shore)/32)*(1+h*h/(10*10)));
        double highland=unit((h-40)/1700);
        double exposed=unit(0.75*site.uplift+0.7*highland+4*g);
        double amplitude=3.8+18*exposed*(1-0.45*site.weathering);
        double roughness=1-0.6*site.weathering;
        return h+amplitude*(hill*(d*d/(d*d+120*120))+
            (0.34*spur+0.13*roughness*hummock)*(d*d/(d*d+43*43)));
    });
    return fine;
}

// All metre samples within one 8 m chart square reuse the same tensor
// Catmull-Rom polynomial. The extra knot on either side supplies tangents
// shared by neighbouring squares, including the last one in a window.
using Line = std::array<double,4>;
using Patch = std::array<Line,4>;
Line polynomial(double a,double b,double c,double d) {
    return {b,0.5*(c-a),0.5*(2*a-5*b+4*c-d),0.5*(3*(b-c)+d-a)};
}
Grid<Patch> bake(Grid<double> fine) {
    auto b=fine.bounds();
    Grid<Patch> grid({b.x0+spacing,b.z0+spacing,b.x1-2*spacing,b.z1-2*spacing},spacing,0);
    for(int j=0;j<grid.nz-1;++j) for(int i=0;i<grid.nx-1;++i) {
        Line rows[4];
        for(int k=0;k<4;++k) {
            auto p=&fine.at(i,j+k);
            rows[k]=polynomial(p[0],p[1],p[2],p[3]);
        }
        auto& patch=grid.at(i,j);
        for(int k=0;k<4;++k) {
            auto f=polynomial(rows[0][k],rows[1][k],rows[2][k],rows[3][k]);
            for(int l=0;l<4;++l) patch[l][k]=f[l];
        }
    }
    return grid;
}
double interpolate(const Grid<Patch>& grid,double x,double z) {
    double u=x/spacing-grid.x0,v=z/spacing-grid.z0;
    int i=int(u),j=int(v);
    double a=u-i,b=v-j;
    const auto& p=grid.data[j*grid.nx+i];
    double rows[4];
    for(int k=0;k<4;++k)
        rows[k]=((p[3][k]*b+p[2][k])*b+p[1][k])*b+p[0][k];
    return ((rows[3]*a+rows[2])*a+rows[1])*a+rows[0];
}

} // namespace

bool surfaceRelief(const phys::PlanetTerrain& planet,uint32_t seed,const SurfaceFrame& frame,
                   double x0,double z0,int nx,int nz,std::vector<float>& heights) {
    const auto& origin=frame.origin;
    if(nx<1 || nz<1 || nx>2048 || nz>2048 ||
       !(x0>=-2048 && z0>=-2048 && x0+nx-1<=2048 && z0+nz-1<=2048) ||
       !(std::abs(origin.latDeg)<=90 && std::abs(origin.lonDeg)<=180) ||
       !std::isfinite(origin.heightM) || !std::isfinite(frame.zBearingDeg)) return false;

    auto basis=localFrameAt(origin.latDeg,origin.lonDeg);
    double angle=std::remainder(frame.zBearingDeg,360.)*wgs84::deg;
    double sn=std::sin(angle),cs=std::cos(angle);
    Axes o=scaled(basis.originEcef),up=scaled(basis.up);
    Axes ex=scaled(basis.east*cs-basis.north*sn),ez=scaled(basis.east*sn+basis.north*cs);
    // The second-order geodesic correction is the normal curvature.
    // The omitted tangential term is below 0.11 mm over this local grid.
    double east=0.5/normalRadiusM(origin.latDeg),north=0.5/meridionalRadiusM(origin.latDeg);
    double xx=east*cs*cs+north*sn*sn,xz=2*(east-north)*cs*sn,zz=east*sn*sn+north*cs*cs;
    double cx=x0+0.5*(nx-1),cz=z0+0.5*(nz-1);
    auto middle=[&](int k){ return o[k]+ex[k]*cx+ez[k]*cz; };
    auto extent=[&](int k) {
        // The curvature correction is under 0.7 m at (+/-2048,+/-2048).
        return 0.5*(std::abs(ex[k])*(nx-1)+std::abs(ez[k])*(nz-1))+0.75;
    };
    // Blend where two axis magnitudes differ by less than 2% of the
    // radius. Only construct charts that can contribute to this window.
    constexpr double overlap=0.02*radius;
    double lower=0;
    for(int a=0;a<3;++a) lower=std::max(lower,std::abs(middle(a))-extent(a));
    struct Layer { Chart c; Grid<Patch> field; };
    std::vector<Layer> layers;
    uint64_t key=splitmix64(planet.params().detailSeed^seed);
    for(int a=0;a<3;++a) if(std::abs(middle(a))+extent(a)>lower-overlap) {
        Chart c{a,(a+1)%3,(a+2)%3,std::copysign(1.,o[a])};
        double u=middle(c.u),v=middle(c.v),du=extent(c.u),dv=extent(c.v);
        layers.push_back({c,bake(reconstruct(planet,key,c,{u-du,v-dv,u+du,v+dv}))});
    }
    std::vector<float> result(nx*nz);
    for(int j=0;j<nz;++j) {
        double z=z0+j;
        for(int i=0;i<nx;++i) {
            double x=x0+i;
            double drop=(xx*x+xz*z)*x+zz*z*z;
            auto at=[&](int a) { return o[a]+ex[a]*x+ez[a]*z-up[a]*drop; };
            if(layers.size()==1) {
                const auto& a=layers.front();
                result[j*nx+i]=float(interpolate(a.field,at(a.c.u),at(a.c.v)));
                continue;
            }
            Axes p={at(0),at(1),at(2)};
            double major=std::max({std::abs(p[0]),std::abs(p[1]),std::abs(p[2])});
            double sum=0,weight=0;
            for(const auto& [c,grid]:layers) {
                double w=unit(1-(major-std::abs(p[c.axis]))/overlap);
                w=w*w*(3-2*w);
                sum+=w*interpolate(grid,p[c.u],p[c.v]);
                weight+=w;
            }
            result[j*nx+i]=float(sum/weight);
        }
    }
    for(float h:result) if(!std::isfinite(h)) return false;
    heights.swap(result);
    return true;
}

} // namespace tl
