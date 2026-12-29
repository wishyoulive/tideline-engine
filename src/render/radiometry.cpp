#include "render/radiometry.h"
#include "physics/engine/spectral_rt.h"
#include "physics/engine/optics.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace tl::radiometry {
namespace srt=phys::srt;

Sunlight::Sunlight(double kelvin){
    // Integrate every 5 nm CIE sample once. The first and last bins also
    // include the small visible tails beyond the atmospheric band centres.
    constexpr std::array<double,count-1> edges{430,460,490,520,550,580,615,655,705};
    std::vector<double> wavelengths(81), radiance(81);
    for(size_t i=0;i<wavelengths.size();++i)
        wavelengths[i]=(380.+5.*i)*1e-9;
    double y=0;
    for(int b=0;b<count;++b){
        for(size_t i=0;i<wavelengths.size();++i){
            double nm=380.+5.*i;
            double weight=1;
            // A sample lying exactly on a boundary is shared equally.
            if(b>0 && nm<=edges[b-1]) weight=nm==edges[b-1]?0.5:0.;
            if(b<count-1 && nm>=edges[b]) weight=nm==edges[b]?0.5:0.;
            radiance[i]=weight>0 ? weight*srt::planckSpectralRadiance(
                wavelengths[i],std::clamp(kelvin,1800.,20000.)) : 0;
        }
        const auto [X,Y,Z]=srt::cieXYZFromSpectrum(wavelengths,radiance);
        bands[b]={3.2406*X-1.5372*Y-0.4986*Z,
                 -0.9689*X+1.8758*Y+0.0415*Z,
                  0.0557*X-0.2040*Y+1.0570*Z};
        y+=Y;
    }
    for(auto& band:bands) for(double& value:band) value/=y;
}

RGB Sunlight::transmit(const std::array<double,count>& fraction) const {
    RGB rgb{};
    for(int b=0;b<count;++b)
        for(int c=0;c<3;++c) rgb[c]+=bands[b][c]*fraction[b];
    for(double& x:rgb) x=std::max(0.,x);
    return rgb;
}

double seaIndex(double temperature,double salinity,double lambdaNm){
    // Quan & Fry, Appl. Opt. 34, 3477 (1995), Eq. 3. Hold the empirical
    // fit at its measurement limits for hypersaline or subzero presets.
    const double t=std::clamp(temperature,0.,30.);
    const double s=std::clamp(salinity,0.,35.);
    const double r=1./std::clamp(lambdaNm,400.,700.);
    return 1.31405 + s*(1.779e-4 - 1.05e-6*t + 1.6e-8*t*t) - 2.02e-6*t*t
         + r*(15.868 + 0.01155*s - 0.00423*t + r*(-4382 + 1.1455e6*r));
}

Water::Water(double temperature,double salinity,double absorption550,double backscatter550){
    constexpr RGB lambdaNm{650.,550.,450.};
    for(size_t c=0;c<3;++c){
        const double nm=lambdaNm[c],lambda=nm*1e-9;
        const auto nk=srt::refractiveIndex(srt::Material::Water,lambda);
        // Absorption from the imaginary refractive index. Keep molecular
        // and particle scattering separate from the simulated sediments.
        const double aw=4*srt::kPi*nk.k/lambda;
        const double a=aw+std::max(0.,absorption550)*(550./nm);
        const double bb=0.5*phys::waterScatteringCoeff(lambda)
                        +std::max(0.,backscatter550)*std::sqrt(550./nm);
        index[c]=seaIndex(temperature,salinity,nm);
        beam[c]=a+bb;
        diffuse[c]=a+3.5*bb;
        reflectance[c]=0.11*bb/beam[c];
    }
}

} // namespace tl::radiometry
