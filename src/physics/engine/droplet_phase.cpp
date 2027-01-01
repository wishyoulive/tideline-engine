#include "physics/engine/droplet_phase.h"
#include "physics/engine/spectral_rt.h"
#include "physics/engine/weather3d.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {
namespace {
using D=DropletPhase;
using Row=std::array<double,D::angles>;
struct Population {
    Row angular{};
    double crossSection=0,forwardMoment=0;
};

// Integrate the linear interpolation that the texture sampler actually
// uses. A basis tent centred at theta has solid angle
// 4 pi sin(theta) (1-cos h) / h. At the endpoints use a half tent.
Row solidAngles(){
    Row weights{};
    constexpr double h=srt::kPi/(D::angles-1);
    for(int i=1;i<D::angles-1;++i)
        weights[i]=4*srt::kPi*std::sin(i*h)*(1-std::cos(h))/h;
    weights.front()=weights.back()=2*srt::kPi*(1-std::sin(h)/h);
    return weights;
}

void build(D::Table& table){
    const auto weights=solidAngles();
    // Share each single-sphere series among all 25 gamma distributions.
    // For a logarithmic radius step the quadrature weight is n(r)*r.
    constexpr int samples=128;
    for(int c=0;c<3;++c){
        const double lambda=D::wavelengths[c];
        const double air=srt::refractiveIndex(srt::Material::Air,lambda).n;
        const auto m=srt::complexRefractiveIndex(srt::Material::Water,lambda)/air;
        const double k=2*srt::kPi*air/lambda;
        std::array<Population,D::radii> mix{};
        for(int j=0;j<samples;++j){
            const double r=std::exp2(-3.+(j+.5)*11./samples); // µm
            const auto sphere=srt::mieAngular(r*1.e-6,lambda,m,D::angles,air);
            Row angular{};
            for(int i=0;i<D::angles;++i)
                angular[i]=(.5/(k*k))*(std::norm(sphere.S1[i])+std::norm(sphere.S2[i]));
            for(int a=0;a<D::radii;++a){
                const double x=r*(w3d::cloudShape+2.)*std::exp2(-a*.25);
                const double w=std::exp(w3d::cloudShape*std::log(x)-x);
                if(w<1.e-12) continue;
                auto& p=mix[a];
                p.crossSection+=w*sphere.sigmaScaM2;
                p.forwardMoment+=w*sphere.sigmaScaM2*sphere.g;
                for(int i=0;i<D::angles;++i) p.angular[i]+=w*angular[i];
            }
        }
        for(int a=0;a<D::radii;++a){
            auto& p=mix[a];
            const double g=p.forwardMoment/p.crossSection;
            const double target=1-g*g;
            for(auto& value:p.angular) value/=p.crossSection;
            // Use the integrated Mie efficiencies for the amount to retain.
            // The narrow diffraction peak can be much smaller than a pixel.
            // Truncate it in the forward hemisphere while retaining the
            // measured side and backscatter, including the rainbow and glory.
            double lo=0,hi=1;
            auto integral=[&](double ceiling){
                double sum=0;
                for(int i=0;i<D::angles;++i)
                    sum+=weights[i]*(i<D::angles/2 ? std::min(ceiling,p.angular[i]) : p.angular[i]);
                return sum;
            };
            while(hi<1.e6 && integral(hi)<target) hi*=2;
            for(int j=0;j<35;++j){
                const double mid=(lo+hi)*.5;
                if(integral(mid)<target) lo=mid; else hi=mid;
            }
            const double norm=integral(hi);
            for(int i=0;i<D::angles;++i){
                auto& sample=table[a*D::angles+i];
                sample[c]=float((i<D::angles/2 ? std::min(hi,p.angular[i]) : p.angular[i])/norm);
                sample[3]+=float(g/3);
            }
        }
    }
}
} // namespace

const DropletPhase::Table& DropletPhase::table(){
    static const Table lut=[]{
        Table t{};
        build(t);
        return t;
    }();
    return lut;
}

double DropletPhase::asymmetry(double effectiveRadiusM){
    if(!(effectiveRadiusM>0 && std::isfinite(effectiveRadiusM))) return .85;
    const double row=4*std::log2(std::clamp(effectiveRadiusM*1.e6,1.,64.));
    const int a=std::min(int(row),radii-2);
    const auto& phase=table();
    return std::lerp(double(phase[a*angles][3]),double(phase[(a+1)*angles][3]),row-a);
}
} // namespace tl::phys
