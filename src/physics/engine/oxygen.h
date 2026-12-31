#pragma once
// Shallow-water dissolved oxygen and oxygen-limited sediment demand.
// Concentrations use solution mass, inventories use horizontal area.
#include <algorithm>
#include <cmath>

namespace tl::phys {
struct DissolvedOxygen {
    static constexpr double carbonG=12.011; // g/mol C
    static constexpr double organicJ=467000; // J/mol C, carbohydrate equivalent
    static constexpr double dissolvedJ=-1700*8.314462618; // J/mol O₂ relative to gas

    // Garcia and Gordon (1992, 1993), Benson/Krause fit. Air at 1 atm,
    // saturated water vapour. Clamp brines to the edge of the measured fit.
    static double saturation(double tempC,double salinity) noexcept {
        if(!std::isfinite(tempC+salinity) || salinity<0) return 0;
        const double t=std::clamp(tempC,0.,40.)*1.00024; // ITS-90 -> IPTS-68
        const double y=std::log((298.15-t)/(273.15+t));
        const double s=std::min(salinity,42.);
        const double a=5.80871+y*(3.20291+y*(4.17887+y*(5.10006+y*(-0.0986643+3.80369*y))));
        const double b=-0.00701577+y*(-0.00770028+y*(-0.0113864-0.00951519*y));
        return 1e-6*std::exp(a+s*(b-2.75915e-7*s)); // mol/kg solution
    }

    // Wind-driven transfer in m/s at 10 m wind speed. Wanninkhof (2014)
    // O₂ Schmidt numbers, interpolated between fresh and marine water.
    static double transfer(double windMs,double tempC,double salinity) noexcept {
        if(!(windMs>0 && windMs<=200) || !std::isfinite(tempC+salinity)) return 0;
        const double t=std::clamp(tempC,0.,35.);
        const double fresh=1745.1+t*(-124.34+t*(4.8055+t*(-0.10115+0.00086842*t)));
        const double sea=1920.4+t*(-135.6+t*(5.2122+t*(-0.10939+0.00093777*t)));
        const double sc=fresh+(sea-fresh)*std::clamp(salinity/35,0.,1.);
        return 0.251*windMs*windMs*std::sqrt(660/sc)/360000;
    }

    // Exact signed change at constant depth and forcing. The grid uses
    // 1000 kg/m³. Even a sub-micron film cannot overshoot saturation.
    static double exchange(double oxygen,double mass,double tempC,double salinity,
                           double windMs,double dt) noexcept {
        if(!(dt>0 && mass>0 && oxygen>=0 && salinity>=0 && windMs>0) ||
           !std::isfinite(mass+oxygen+dt)) return 0;
        const double speed=transfer(windMs,tempC,salinity);
        if(!speed) return 0;
        const double fraction=-std::expm1(-1000*speed*dt/mass);
        return (mass*saturation(tempC,salinity)-oxygen)*fraction;
    }

    // First-order loss of labile carbon with a one-day half-life at 20 °C
    // and Q10=2. Oxygen half-saturation is 1 mg/kg. Both substrates are
    // finite and one mole of O₂ oxidizes one mole of carbohydrate carbon.
    static double demand(double oxygen,double labile,double mass,double tempC,double dt) noexcept {
        if(!(oxygen>0 && labile>0 && mass>0 && dt>0) ||
           !std::isfinite(oxygen+labile+mass+dt+tempC)) return 0;
        const double available=oxygen/(oxygen+mass/31998.8);
        const double rate=(0.6931471805599453/86400)*std::exp2((std::clamp(tempC,0.,40.)-20)/10);
        return std::min(oxygen,labile*(-std::expm1(-dt*rate*available)));
    }
};
} // namespace tl::phys
