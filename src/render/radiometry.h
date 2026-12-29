#pragma once
#include <array>

namespace tl::radiometry {

using RGB=std::array<double,3>;

// Linear sRGB response to incident spectral radiance in each of the sky
// solver's bands. Individual primaries can be negative until integration.
struct Sunlight {
    static constexpr int count=10;
    std::array<RGB,count> bands{};
    // Normalize the integral of CIE Y. Incident intensity is a separate
    // control, independent of the emitter's colour temperature.
    explicit Sunlight(double kelvin);
    RGB transmit(const std::array<double,count>& fraction) const;
};

// Temperature in °C, salinity in g/kg and vacuum wavelength in nm.
double seaIndex(double temperature,double salinity,double lambdaNm);

struct Water {
    RGB index{}, beam{}, diffuse{}, reflectance{};
    // Particle absorption and backscattering coefficients in m^-1 at 550 nm.
    Water(double temperature,double salinity,double absorption550,double backscatter550);
};

} // namespace tl::radiometry
