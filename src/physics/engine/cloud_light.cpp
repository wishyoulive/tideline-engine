#include "physics/engine/cloud_light.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <utility>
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
    double albedo,g;
    std::array<Coefficients,4> chord;
    Vec3 inverse{},isotropic{},dipole{};
    double traceGain=0,shearGain=0;

    // Invert the within-cell return operator for this quadrature.
    // Opposite directions see the same mean chord. Their odd moments
    // decouple. The three diagonal moments share only the trace.
    double prepare(F4 e,const std::array<double,4>& widths,double dropletG){
        // Forward delta removal leaves the transport cross section fixed.
        const double liquid=double(e.x)+e.z,ice=e.y;
        const double scatter=.999*liquid+.995*ice;
        // Keep precipitation at its bulk asymmetry. Only suspended
        // droplets share the gamma distribution from cloud microphysics.
        const double moment=.85*.999*liquid+.8*.995*ice + (dropletG-.85)*.999*e.x;
        const double asymmetry=scatter>0 ? moment/scatter : 0;
        const double beta=(liquid+ice)-scatter*asymmetry*asymmetry;
        albedo=beta>0 ? scatter*(1-asymmetry*asymmetry)/beta : 0;
        g=asymmetry/(1+asymmetry);
        chord[0]=Coefficients::path(widths[0]*beta);
        for(int j=1;j<4;++j)
            chord[j]=widths[j]==widths[0]?chord[0]:Coefficients::path(widths[j]*beta);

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
        return beta;
    }
};

template<int axis,class V> auto& component(V& v){
    static_assert(axis>=0 && axis<3);
    if constexpr(axis==0) return v.x;
    else if constexpr(axis==1) return v.y;
    else return v.z;
}

// Angular moments of scattered power. After delta scaling, |g| <= 0.5,
// so 1 + 3 g cos + 2.5 g² (3 cos²-1) stays positive for all angles.
// Summed over the quadrature this phase function returns exactly one.
struct Moments {
    double power=0;
    Vec3 first{},squares{},products{};
    void add(Vec3 n,double w){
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
    template<int axis> double project(Direction r,double g) const {
        const auto n=r.n;
        double a,b;
        if constexpr(axis<3){
            a=component<axis>(n)*component<axis>(first);
            b=component<axis>(squares);
        }else{
            a=n.x*first.x+n.y*first.y+n.z*first.z;
            b=n.x*n.x*squares.x+n.y*n.y*squares.y+n.z*n.z*squares.z
                +2*(n.x*n.y*products.x+n.y*n.z*products.y+n.z*n.x*products.z);
        }
        return r.weight*(power+g*(3*a+2.5*g*(3*b-power)));
    }
};

struct Cloud { Medium medium; Moments q[2]; };
struct Sample { double power=0; Vec3 flux{}; int cloud=-1; };

bool scatters(const F4& e){return e.x>0 || e.y>0 || e.z>0;}
bool sane(double v){return std::isfinite(v) && v>=0;}
} // namespace

CloudLight::Budget CloudLight::solve(Grid grid,std::span<const F4> extinction,Vec3 toSun,
                                     std::span<F4> light,unsigned sweeps,double tolerance,double dropletG,
                                     std::span<float> transmission){
    const auto [nx,ny,nz,dx,dy,dz]=grid;
    const auto count=light.size();
    if(nx<=0 || ny<=0 || nz<=0 || !sane(dx) || !sane(dy) || !sane(dz) ||
       std::min({dx,dy,dz})<1.e-6 || std::max({dx,dy,dz})>1.e8 ||
       count!=extinction.size() || count>16777216 || count==0 ||
       (!transmission.empty() && transmission.size()!=count) ||
       count%nx || count/nx%nz || count/nx/nz!=size_t(ny) ||
       !sane(tolerance) || sweeps>maxSweeps || !sane(dropletG) || dropletG>=1.) return {};
    const double length=std::hypot(toSun.x,toSun.y,toSun.z);
    if(!(std::isfinite(length) && length>0)) return {};
    size_t active=0;
    for(const auto& e:extinction){
        if(!sane(e.x) || !sane(e.y) || !sane(e.z)) return {};
        if(scatters(e)) ++active;
    }
    Budget result;
    result.valid=true;
    if(toSun.y<=0){
        std::fill(light.begin(),light.end(),F4{});
        std::fill(transmission.begin(),transmission.end(),0.f);
        return result;
    }

    const Vec3 beam{-toSun.x/length,-toSun.y/length,-toSun.z/length};
    const double volume=dx*dy*dz;
    const std::array<double,4> widths={dx,dy,dz,1./(d*(1./dx+1./dy+1./dz))};
    // Only cells with extinction need collision moments. Clear cells
    // still carry diffuse light through the sweep and to the output.
    std::vector<Sample> samples(count);
    std::vector<Cloud> clouds(active);
    int slot=0;
    for(size_t i=0;i<count;++i)
        if(scatters(extinction[i])) samples[i].cloud=slot++;

    // Reuse a horizontal plane. The upwind y value is read just before
    // this layer replaces it, while x and z already belong to this layer.
    std::vector<double> outward(nx*nz);
    unsigned target=0;

    // A cell receives power through its upwind faces and distributes its
    // output over the downwind faces. V / projected area is the mean chord.
    // The one-dimensional axial case reproduces Beer-Lambert exactly.
    // Specialize the fixed rays to skip zero components on axial paths.
    // The extra direction traces the sun and prepares each cloud once.
    constexpr size_t countRays=std::size(rays);
    auto sweep=[&]<size_t direction>(){
        constexpr bool solar=direction==countRays;
        constexpr int axis=solar?3:rays[direction].axis;
        const auto ray=solar?Direction{beam,1,0}:rays[direction];
        const Vec3 v=ray.n;
        const int sx=v.x<0?-1:1,sy=v.y<0?-1:1,sz=v.z<0?-1:1;
        const double ax=std::abs(v.x)*dy*dz,ay=std::abs(v.y)*dx*dz,az=std::abs(v.z)*dx*dy;
        const double invArea=1./(ax+ay+az),chord=volume*invArea;
        const int x0=sx>0?0:nx-1,y0=sy>0?0:ny-1,z0=sz>0?0:nz-1;
        double remaining=0,escaped=0,absorbed=0;
        for(int j=0;j<ny;++j) for(int k=0;k<nz;++k){
            int plane=x0+nx*(z0+sz*k);
            int index=plane+nx*nz*(y0+sy*j);
            for(int i=0;i<nx;++i,index+=sx,plane+=sx){
                double in;
                if constexpr(axis==0) in=i?ax*outward[plane-sx]:0.;
                else if constexpr(axis==1) in=j?ay*outward[plane]:0.;
                else if constexpr(axis==2) in=k?az*outward[plane-sz*nx]:0.;
                else in=ax*(i?outward[plane-sx]:double(solar))+
                        ay*(j?outward[plane]:double(solar))+
                        az*(k?outward[plane-sz*nx]:double(solar));
                auto& J=samples[index];
                double out=in,mean=in;
                if(J.cloud>=0){
                    auto& c=clouds[J.cloud];
                    auto& m=c.medium;
                    const auto path=solar?Coefficients::path(chord*m.prepare(extinction[index],widths,dropletG))
                                         :m.chord[axis];
                    const double local=solar?0.:c.q[1-target].project<axis>(ray,m.g);
                    mean=in*path.escape+local*path.mean;
                    out=in*path.trans+local*path.escape;
                    const double hit=in*(1-path.trans);
                    const double scattered=hit*m.albedo;
                    auto& q=c.q[target];
                    if constexpr(axis<3){
                        component<axis>(q.first)+=component<axis>(v)*scattered;
                        component<axis>(q.squares)+=scattered;
                    }else q.add(v,scattered);
                    absorbed+=(hit+local*(1-path.escape))*(1-m.albedo);
                    remaining+=scattered;
                }
                if constexpr(solar){
                    if(!transmission.empty()) transmission[index]=float(mean*invArea);
                }else{
                    const double energy=mean*invArea;
                    J.power+=energy;
                    if constexpr(axis<3) component<axis>(J.flux)+=energy*component<axis>(v);
                    else{
                        J.flux.x+=energy*v.x;
                        J.flux.y+=energy*v.y;
                        J.flux.z+=energy*v.z;
                    }
                }
                outward[plane]=out*invArea;
                if constexpr(axis==0){ if(i+1==nx) escaped+=outward[plane]*ax; }
                else if constexpr(axis==1){ if(j+1==ny) escaped+=outward[plane]*ay; }
                else if constexpr(axis==2){ if(k+1==nz) escaped+=outward[plane]*az; }
                else escaped+=outward[plane]*((i+1==nx?ax:0)+(j+1==ny?ay:0)+(k+1==nz?az:0));
            }
        }
        if constexpr(solar){
            result.incident=ax*ny*nz+ay*nx*nz+az*nx*ny;
            result.directEscape=escaped;
        }else result.diffuseEscape+=escaped;
        result.absorbed+=absorbed;
        result.remaining+=remaining;
    };
    // Keep the quadrature order fixed for reproducible reductions.
    const auto sweepAll=[&]<size_t... i>(std::index_sequence<i...>){
        (sweep.template operator()<i>(),...);
    };
    sweep.operator()<countRays>();
    while(result.sweeps<sweeps && result.remaining>result.incident*tolerance){
        for(auto& c:clouds){
            c.q[target].sumLocal(c.medium);
            c.q[1-target]={};
        }
        target=1-target;
        result.remaining=0;
        sweepAll(std::make_index_sequence<countRays>{});
        ++result.sweeps;
    }
    for(size_t i=0;i<count;++i){
        const auto& m=samples[i];
        light[i]={float(m.flux.x),float(m.flux.y),float(m.flux.z),float(m.power)};
    }
    return result;
}
} // namespace tl::phys
