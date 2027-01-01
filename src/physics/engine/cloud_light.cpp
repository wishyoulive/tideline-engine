#include "physics/engine/cloud_light.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace tl::phys {
namespace {
// Fourteen directions integrate polynomials through degree five over a
// sphere. The angular weights are fractions of 4 pi.
struct Direction { Vec3 n; double weight; int axis; };
constexpr double d=0.5773502691896257645;
constexpr double axial=1./15, oblique=3./40;
constexpr Direction rays[]={
    {{ 1,0,0},axial,0},{{-1,0,0},axial,0},
    {{0, 1,0},axial,1},{{0,-1,0},axial,1},
    {{0,0, 1},axial,2},{{0,0,-1},axial,2},
    {{ d, d, d},oblique,3},{{-d, d, d},oblique,3},
    {{ d,-d, d},oblique,3},{{-d,-d, d},oblique,3},
    {{ d, d,-d},oblique,3},{{-d, d,-d},oblique,3},
    {{ d,-d,-d},oblique,3},{{-d,-d,-d},oblique,3}
};

struct Coefficients {
    double trans,escape,mean;
    // Mean transmission of a uniform volume source and its contribution
    // to the mean internal intensity. Series retain accuracy in clear air.
    static Coefficients path(double tau){
        if(tau<1.e-4){
            const double mean=.5+tau*(-1./6+tau*(1./24-tau/120));
            const double escape=1-tau*mean;
            return {1-tau*escape,escape,mean};
        }
        const double t=std::exp(-tau),e=(1-t)/tau;
        return {t,e,(1-e)/tau};
    }
};

struct Medium {
    double beta,albedo,g;
    std::array<Coefficients,4> chord;
    Vec3 inverse{},isotropic{},dipole{};
    double traceGain=0,shearGain=0;

    // Invert the within-cell return operator for this quadrature.
    // Opposite directions see the same mean chord. Their odd moments
    // decouple. The three diagonal moments share only the trace.
    void prepare(){
        const double c=2.5*g*g;
        const double common=8.*oblique*albedo*(1.-chord[3].escape)/3.;
        auto axis=[&](int i,double& a,double& b,double& p){
            const double axialReturn=2.*axial*albedo*(1.-chord[i].escape);
            a=1./(1.-3*c*axialReturn);
            b=((1.-c)*axialReturn+common)*a;
            p=1./(1.-3*g*(axialReturn+common));
        };
        axis(0,inverse.x,isotropic.x,dipole.x);
        axis(1,inverse.y,isotropic.y,dipole.y);
        axis(2,inverse.z,isotropic.z,dipole.z);
        traceGain=1./(1.-(isotropic.x+isotropic.y+isotropic.z));
        shearGain=1./(1.-2*c*common);
    }
};

// Angular moments of scattered power. After delta scaling, |g| <= 0.5,
// so 1 + 3 g cos + 2.5 g² (3 cos²-1) stays positive for all angles.
// Summed over the quadrature this phase function returns exactly one.
struct Moments {
    double power=0;
    Vec3 first{},squares{},products{};
    void add(Vec3 n,double w){
        power+=w;
        const double x=n.x*w,y=n.y*w,z=n.z*w;
        first.x+=x; first.y+=y; first.z+=z;
        squares.x+=n.x*x; squares.y+=n.y*y; squares.z+=n.z*z;
        products.x+=n.y*x; products.y+=n.z*y; products.z+=n.x*z;
    }
    void sumLocal(const Medium& m){
        // Solve Q_i = a_i Q_in,i + b_i (Q_x + Q_y + Q_z), where
        // Q_i is the i-th diagonal of the angular second moment.
        squares.x*=m.inverse.x; squares.y*=m.inverse.y; squares.z*=m.inverse.z;
        power=(squares.x+squares.y+squares.z)*m.traceGain;
        squares.x+=power*m.isotropic.x;
        squares.y+=power*m.isotropic.y;
        squares.z+=power*m.isotropic.z;
        first.x*=m.dipole.x; first.y*=m.dipole.y; first.z*=m.dipole.z;
        products.x*=m.shearGain; products.y*=m.shearGain; products.z*=m.shearGain;
    }
    double project(Direction r,double g) const {
        auto n=r.n;
        double a=n.x*first.x+n.y*first.y+n.z*first.z;
        double b=n.x*n.x*squares.x+n.y*n.y*squares.y+n.z*n.z*squares.z
            +2*(n.x*n.y*products.x+n.y*n.z*products.y+n.z*n.x*products.z);
        return r.weight*(power+g*(3*a+2.5*g*(3*b-power)));
    }
};
struct Mean { double power=0; Vec3 flux{}; };

bool sane(double v){return std::isfinite(v) && v>=0;}
} // namespace

CloudLight::Budget CloudLight::solve(Grid grid,std::span<const F4> extinction,Vec3 toSun,
                                     std::span<F4> light,unsigned sweeps,double tolerance){
    const auto [nx,ny,nz,dx,dy,dz]=grid;
    const auto count=light.size();
    if(nx<=0 || ny<=0 || nz<=0 || !sane(dx) || !sane(dy) || !sane(dz) ||
       std::min({dx,dy,dz})<1.e-6 || std::max({dx,dy,dz})>1.e8 ||
       count!=extinction.size() || count>16777216 || count==0 ||
       count%nx || count/nx%nz || count/nx/nz!=size_t(ny) ||
       !sane(tolerance) || sweeps>maxSweeps) return {};
    const double length=std::hypot(toSun.x,toSun.y,toSun.z);
    if(!(std::isfinite(length) && length>0)) return {};
    for(const auto& e:extinction)
        if(!sane(e.x) || !sane(e.y) || !sane(e.z)) return {};
    Budget result;
    result.valid=true;
    if(toSun.y<=0){
        std::fill(light.begin(),light.end(),F4{});
        return result;
    }

    const Vec3 beam{-toSun.x/length,-toSun.y/length,-toSun.z/length};
    const double volume=dx*dy*dz;
    const double widths[]={dx,dy,dz,1./(d*(1./dx+1./dy+1./dz))};
    std::vector<Medium> medium(count);
    std::vector<Moments> source(count),next(count);
    std::vector<Mean> diffuse(count);
    std::vector<double> outward(count);
    for(size_t i=0;i<count;++i){
        // Forward delta removal leaves the transport cross section fixed.
        const auto e=extinction[i];
        const double liquid=double(e.x)+e.z,ice=e.y;
        const double scatter=.999*liquid+.995*ice;
        const double g=scatter>0 ? (.85*.999*liquid+.8*.995*ice)/scatter : 0;
        auto& m=medium[i];
        m.beta=(liquid+ice)-scatter*g*g;
        m.albedo=m.beta>0 ? scatter*(1-g*g)/m.beta : 0;
        m.g=g/(1+g);
        for(int j=0;j<4;++j) m.chord[j]=Coefficients::path(widths[j]*m.beta);
        m.prepare();
    }

    // A cell receives power through its upwind faces and distributes its
    // output over the downwind faces. V / projected area is the mean chord.
    // The one-dimensional axial case reproduces Beer-Lambert exactly.
    auto sweep=[&](Direction ray,bool solar){
        const Vec3 v=ray.n;
        const int sx=v.x<0?-1:1,sy=v.y<0?-1:1,sz=v.z<0?-1:1;
        const double ax=std::abs(v.x)*dy*dz,ay=std::abs(v.y)*dx*dz,az=std::abs(v.z)*dx*dy;
        const double invArea=1./(ax+ay+az),chord=volume*invArea;
        const int x0=sx>0?0:nx-1,y0=sy>0?0:ny-1,z0=sz>0?0:nz-1;
        double remaining=0,escaped=0,absorbed=0;
        for(int j=0;j<ny;++j) for(int k=0;k<nz;++k){
            int index=x0+nx*(z0+sz*k+nz*(y0+sy*j));
            for(int i=0;i<nx;++i,index+=sx){
                double in=ax*(i?outward[index-sx]:double(solar))+
                          ay*(j?outward[index-sy*nx*nz]:double(solar))+
                          az*(k?outward[index-sz*nx]:double(solar));
                const auto& m=medium[index];
                const auto path=solar?Coefficients::path(chord*m.beta):m.chord[ray.axis];
                const double local=solar?0.:source[index].project(ray,m.g);
                if(!solar){
                    auto& J=diffuse[index];
                    double energy=(in*path.escape+local*path.mean)*invArea;
                    J.power+=energy;
                    J.flux.x+=energy*v.x;
                    J.flux.y+=energy*v.y;
                    J.flux.z+=energy*v.z;
                }
                const double out=in*path.trans+local*path.escape;
                outward[index]=out*invArea;
                escaped+=outward[index]*((i+1==nx?ax:0)+(j+1==ny?ay:0)+(k+1==nz?az:0));
                const double hit=in*(1-path.trans);
                const double scattered=hit*m.albedo;
                next[index].add(v,scattered);
                absorbed+=(hit+local*(1-path.escape))*(1-m.albedo);
                remaining+=scattered;
            }
        }
        if(solar){
            result.incident=ax*ny*nz+ay*nx*nz+az*nx*ny;
            result.directEscape=escaped;
        }else result.diffuseEscape+=escaped;
        result.absorbed+=absorbed;
        result.remaining+=remaining;
    };
    sweep({beam,1,0},true);
    while(result.sweeps<sweeps && result.remaining>result.incident*tolerance){
        source.swap(next);
        for(size_t i=0;i<count;++i) source[i].sumLocal(medium[i]);
        std::fill(next.begin(),next.end(),Moments{});
        result.remaining=0;
        for(auto ray:rays) sweep(ray,false);
        ++result.sweeps;
    }
    for(size_t i=0;i<count;++i){
        const auto& m=diffuse[i];
        light[i]={float(m.flux.x),float(m.flux.y),float(m.flux.z),float(m.power)};
    }
    return result;
}
} // namespace tl::phys
