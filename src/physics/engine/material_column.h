#pragma once
// A local surface control volume. Hydrology owns all transported masses.
// See docs/MATERIAL_COLUMN.md for sign conventions and validation bounds.
#include "physics/engine/weather3d.h"
#include "physics/universal.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

enum class ColumnMaterial { Sand, Soil, Rock, Water };

struct MaterialColumn {
    double surfaceC=15, deepC=15, chargeCm2=0;
};

struct ColumnForcing {
    double airC=15, humidity=0.7, windMs=0, solarWm2=0, skyC=10;
    double seaC=15, seaSalinity=35, currentAm2=0, heatWm2=0;
    bool marine=false; // submerged, with mass exchange handled by the ocean
    double rainKgM2s=0, snowKgM2s=0; // already added to the surface by the caller
    bool atmosphere=true;
};

struct ColumnFlux {
    // Instantaneous post-step properties. Salinity is grams per kg solution.
    double salinity=0, freezingC=0, dissolvedGm2=0, crustGm2=0;
    double conductivitySm=0, potentialV=0;
    // Signed integrals over the step. Heat is positive into the column.
    double evaporationKgM2=0, frozenKgM2=0; // total vapour loss, net snow gain
    double radiationJm2=0, sensibleJm2=0, vaporJm2=0, precipitationJm2=0;
    double conductionJm2=0, netHeatJm2=0; // to deep layer, external non-electrical heat
    double groundChargeCm2=0, electricalWorkJm2=0, jouleJm2=0;
    double waterErrorKgM2=0, saltErrorGm2=0, energyErrorJm2=0, chargeErrorCm2=0;
};

inline constexpr double columnSoilCapacity=5.0; // kg/m²
inline constexpr double columnSolubility=360.0; // g NaCl per kg liquid water
inline double columnDissolvedGm2(double waterKgM2, double saltGm2) noexcept {
    return std::max(0.0,std::min(saltGm2,columnSolubility*waterKgM2));
}

namespace column_detail {

struct Medium {
    double volumetricCp, dryK, wetK, albedo, porosity, drySigma, dielectric;
};

// Representative bulk values for a 1 cm skin over a 12 cm thermal reservoir.
// The electrical path is 10 cm. Its capacitance belongs to the fixed matrix.
constexpr Medium medium(ColumnMaterial m) noexcept {
    switch(m) {
        case ColumnMaterial::Soil:  return {1.30e6,0.30,1.50,0.18,0.46,1e-8,5};
        case ColumnMaterial::Rock:  return {2.16e6,2.80,3.00,0.21,0.04,5e-12,6};
        case ColumnMaterial::Water: return {w3d::Cl*w3d::WaterDensity,0.60,0.60,0.06,1,5.5e-6,82};
        default:                    return {1.33e6,0.26,2.00,0.36,0.38,1e-11,4};
    }
}
constexpr double skinM=0.01, deepM=0.12, pathM=0.10;
constexpr double saltCp=0.86; // J/(g K)
constexpr double dissolution=3900.0/58.44277; // J/g, NaCl(aq) relative to solid
constexpr double deltaCp=w3d::Cl-w3d::Ci;
constexpr double ratio(double gPerKgSolution) {
    return gPerKgSolution/(1-0.001*gPerKgSolution); // g/kg solvent
}

// Three linear liquidus intervals in grams per kg *solvent*. Rejection of salt
// as ice grows makes the equilibrium liquid mass analytic on each interval.
struct Liquidus {
    double ratioMax, intercept, slope;
    constexpr double temp(double r) const { return intercept-slope*r; }
};
constexpr Liquidus line(double from, double to, double t0, double t1) {
    const double slope=(t0-t1)/(ratio(to)-ratio(from));
    return {ratio(to),t0+slope*ratio(from),slope};
}
constexpr Liquidus dilute=line(0,35,0,-1.9081);
constexpr Liquidus brine=line(35,100,-1.9081,-6.1158);
constexpr double eutecticC=-21.1;
constexpr Liquidus strong=line(100,233,-6.1158,eutecticC);
inline double freezingC(double r) noexcept {
    if(r<=dilute.ratioMax) return dilute.temp(r);
    if(r<=brine.ratioMax) return brine.temp(r);
    return r<strong.ratioMax ? strong.temp(r) : eutecticC;
}

template<class Cell>
inline double skinCapacity(const Medium& m, const Cell& c) noexcept {
    return m.volumetricCp*skinM+saltCp*c.salt;
}
template<class Cell>
inline double deepCapacity(const Medium& m, const Cell& c) noexcept {
    return m.volumetricCp*deepM+w3d::Cl*c.soil+saltCp*c.brine;
}
template<class Cell>
inline double skinEnergy(const Medium& m, const Cell& c, double t) noexcept {
    return (skinCapacity(m,c)+w3d::Cl*c.water+w3d::Ci*c.snow)*t
           -w3d::Lf0*c.snow+dissolution*columnDissolvedGm2(c.water,c.salt);
}

// Invert H=(C+deltaCp*x)*T-Lf*(mass-x)+dissolution*min(salt,360*x)
// for liquid mass x. The heat capacity includes the implicit boundary terms.
inline double equilibrate(double H, double C, double mass, double salt,
                          double& water) noexcept {
    const double dissolved=columnDissolvedGm2(mass,salt);
    const double liquidC=(H-dissolution*dissolved)/(C+deltaCp*mass);
    if(mass==0 || liquidC>=0 || liquidC>=freezingC(dissolved/mass)) {
        water=mass;
        return liquidC;
    }
    const double h=H+w3d::Lf0*mass;
    if(h<=C*(salt>0 ? eutecticC : 0.0)) {
        water=0;
        return h/C;
    }
    if(salt==0) {
        water=std::min(mass,h/w3d::Lf0);
        return 0;
    }
    // At the eutectic, all mobile salt has precipitated once x reaches zero.
    const double plateau=h-C*eutecticC;
    const double latent=w3d::Lf0+deltaCp*eutecticC;
    if(plateau<=latent*(salt/strong.ratioMax)+dissolution*salt) {
        const double saturated=plateau/(latent+dissolution*columnSolubility);
        water=std::min(mass,saturated*columnSolubility<=salt ? saturated :
                               (plateau-dissolution*salt)/latent);
        return eutecticC;
    }
    // In an unsaturated brine T=b-k*salt/x, so H*x gives a quadratic
    // with exactly one positive root. Avoid cancellation when bq>0.
    const double target=h-dissolution*salt;
    auto above=[&](Liquidus l) {
        double x=salt/l.ratioMax;
        return target>=(C+deltaCp*x)*l.temp(l.ratioMax)+w3d::Lf0*x;
    };
    const Liquidus l=above(dilute) ? dilute : (above(brine) ? brine : strong);
    const double a=w3d::Lf0+deltaCp*l.intercept;
    const double b=C*l.intercept-deltaCp*l.slope*salt-target;
    const double d=C*l.slope*salt;
    const double root=std::sqrt(b*b+4*a*d);
    water=std::min(mass,b>0 ? 2*d/(root+b) : (root-b)/(2*a));
    return l.temp(salt/water);
}

// Smoothed electrolyte fit, normalised to 4.2914 S/m at S=35 and 15 C.
// The concentrated branch rolls off rather than extrapolating dilute mobility.
inline double liquidSigma(double salinity, double t) noexcept {
    const double thermal=std::clamp(1+0.022*(t-15),0.12,2.5);
    return thermal*(5.5e-6+(4.2914-5.5e-6)*(salinity/35)*(1.105/(1+0.003*salinity)));
}

inline double salinity(double water, double dissolved) noexcept {
    return water>0 ? dissolved/(water+0.001*dissolved) : 0;
}
inline double saturation(double soil) noexcept {
    return std::clamp(soil/columnSoilCapacity,0.0,1.0);
}

// Exact Maxwell relaxation in a leaking dielectric. Integrate charge through
// the resistor separately so the ground budget remains accurate even for dt
// much shorter than the relaxation time. Opening the circuit costs no heat.
template<bool Audit>
inline void electricalStep(MaterialColumn& s, const Medium& m, double sigma,
                           double current, double dt, ColumnFlux& flux) noexcept {
    const double eps=m.dielectric*Constants::eps0;
    const double tau=eps/sigma;
    const double x=dt/tau;
    const double decayLoss=x>50 ? 1 : -std::expm1(-x);
    const double integral=x<1e-4 ? x*x*(0.5-x/6+x*x/24) : x-decayLoss;
    const double q0=s.chargeCm2, steady=current*tau;
    s.chargeCm2=q0*(1-decayLoss)+steady*decayLoss;
    flux.groundChargeCm2=q0*decayLoss+steady*integral;
    flux.electricalWorkJm2=current*flux.groundChargeCm2*pathM/sigma;
    const double fieldChange=0.5*(s.chargeCm2-q0)*(s.chargeCm2+q0)*pathM/eps;
    flux.jouleJm2=std::max(0.0,flux.electricalWorkJm2-fieldChange);
    if constexpr(Audit) flux.chargeErrorCm2=(s.chargeCm2-q0)+flux.groundChargeCm2-current*dt;
}

template<class Cell>
inline void properties(ColumnFlux& out, const Medium& m, const MaterialColumn& s,
                       ColumnMaterial material, const Cell& c, const ColumnForcing& f) noexcept {
    out.dissolvedGm2=columnDissolvedGm2(c.water,c.salt);
    out.crustGm2=c.salt-out.dissolvedGm2;
    out.salinity=f.marine ? std::clamp(f.seaSalinity,0.0,265.0) :
                            salinity(c.water,out.dissolvedGm2);
    out.freezingC=freezingC(ratio(out.salinity));
    out.potentialV=s.chargeCm2*pathM/(Constants::eps0*m.dielectric);
    if(f.marine || material==ColumnMaterial::Water) {
        out.conductivitySm=liquidSigma(out.salinity,s.surfaceC);
    } else {
        // Archie pore network with a parallel film, scaled by its cross-section.
        const double connected=m.porosity*saturation(c.soil);
        out.conductivitySm=m.drySigma;
        if(connected>0) {
            const double poreS=salinity(c.soil,columnDissolvedGm2(c.soil,c.brine));
            out.conductivitySm+=connected*connected*liquidSigma(poreS,s.deepC);
        }
        if(c.water>0)
            out.conductivitySm+=std::min(1.0,c.water/(w3d::WaterDensity*pathM))*
                                liquidSigma(out.salinity,s.surfaceC);
    }
}

} // namespace column_detail

// Cell has the fields of Hydrology::Cell. This template avoids a circular
// dependency, and allows callers to inspect reservoirs without copying them.
template<class Cell>
inline ColumnFlux inspectMaterialColumn(const MaterialColumn& s, ColumnMaterial material,
                                        const Cell& c, const ColumnForcing& f) noexcept {
    ColumnFlux out;
    column_detail::properties(out,column_detail::medium(material),s,material,c,f);
    return out;
}

template<class Cell>
inline double columnEnergyJm2(const MaterialColumn& s, ColumnMaterial material,
                              const Cell& c) noexcept {
    using namespace column_detail;
    const Medium m=medium(material);
    return skinEnergy(m,c,s.surfaceC)+deepCapacity(m,c)*s.deepC+dissolution*c.brine+
           0.5*s.chargeCm2*s.chargeCm2*pathM/(Constants::eps0*m.dielectric);
}

// Audit=false omits the independent residuals. State and physical transfers
// are identical in both instantiations.
template<bool Audit=true, class Cell>
inline ColumnFlux advanceMaterialColumn(MaterialColumn& s, ColumnMaterial material,
                                        Cell& c, const ColumnForcing& f, double dt) noexcept {
    using namespace column_detail;
    if(!(dt>0) || !std::isfinite(dt)) return inspectMaterialColumn(s,material,c,f);
    ColumnFlux out;
    const Medium m=medium(material);
    const double t=s.surfaceC, td=s.deepC, water=c.water, ice=c.snow;
    const double mass=water+ice;
    const double initialEnergy=Audit ? columnEnergyJm2(s,material,c) : 0;
    const double dissolved=columnDissolvedGm2(water,c.salt);
    const double deep=deepCapacity(m,c);
    MaterialColumn next=s;
    if(s.chargeCm2!=0 || f.currentAm2!=0) {
        properties(out,m,s,material,c,f);
        electricalStep<Audit>(next,m,out.conductivitySm,f.currentAm2,dt,out);
    }

    const double moist=f.marine ? 1.0 : std::max(saturation(c.soil),std::min(1.0,water/0.5));
    const double conductivity=m.dryK+(m.wetK-m.dryK)*moist;
    // Eliminate the deep node of the implicit two-cell heat equation.
    const double kdt=2*conductivity*dt/(skinM+deepM);
    const double coupling=deep*(kdt/(deep+kdt));
    double air=0, sky=0, solar=0;
    if(f.marine) {
        air=150*dt; // submerged bed boundary conductance [W/(m² K)]
    } else {
        const double snowCover=std::min(1.0,ice/3.0);
        const double albedo=m.albedo*(1-0.40*moist)*(1-snowCover)+0.80*snowCover;
        solar=std::max(0.0,f.solarWm2)*(1-albedo)*dt;
        const double rain=std::min(std::max(0.0,f.rainKgM2s*dt),water);
        const double snow=std::clamp(f.snowKgM2s*dt,0.0,ice);
        out.precipitationJm2=rain*w3d::Cl*(f.airC-t)+snow*w3d::Ci*(std::min(f.airC,0.0)-t)
            -dissolution*(dissolved-columnDissolvedGm2(water-rain,c.salt));
        if(f.atmosphere) {
            const double ts=t+w3d::T0C, ta=f.airC+w3d::T0C, tk=f.skyC+w3d::T0C;
            const double transfer=dt*0.0013*(1+std::max(0.0,f.windMs));
            air=1.225*w3d::Cpd*transfer;
            // Secant of T^4 about the current skin and effective sky.
            sky=dt*0.96*Constants::sigmaSB*(ts+tk)*(ts*ts+tk*tk);
            // Warm, bare ground cannot evaporate or collect dew. Retain
            // hygroscopic uptake on dry crust above its equilibrium humidity.
            if(mass>0 || t<f.airC || (c.salt>0 && f.humidity>0.753)) {
                const double ambient=std::clamp(f.humidity,0.0,1.0)*w3d::satVaporPressureWater(ta);
                const bool frozen=ice>0 && water==0;
                const double r=water>0 ? dissolved/water : (c.salt>0 ? columnSolubility : 0.0);
                const double activity=1-r*(0.00050+0.000000515*r);
                const double surface=frozen ? w3d::satVaporPressureIce(ts) :
                                              activity*w3d::satVaporPressureWater(ts);
                const double exchange=transfer/(w3d::Rv*ta);
                // Linearised latent cooling limits overshoot on long weather ticks.
                const double latent=frozen ? w3d::latentHeatSublimation(ts) :
                                             w3d::latentHeatVaporisation(ts);
                const double capacity=skinCapacity(m,c)+w3d::Cl*water+w3d::Ci*ice;
                const double feedback=exchange*surface*latent*latent/(w3d::Rv*ts*ts*capacity);
                out.evaporationKgM2=std::min(mass,exchange*(surface-ambient)/(1+feedback));
                const double vaporTemp=out.evaporationKgM2<0 ? f.airC : t;
                out.vaporJm2=-out.evaporationKgM2*(w3d::Lv0+w3d::Cpv*vaporTemp);
            }
        }
    }
    const double boundary=f.marine ? f.seaC : f.airC;
    const double imposed=f.heatWm2*dt+out.precipitationJm2+out.vaporJm2+solar;
    const double H=skinEnergy(m,c,t)+imposed+out.jouleJm2+coupling*td+air*boundary+sky*f.skyC;
    const double base=skinCapacity(m,c)+coupling+air+sky;
    double liquid=water;
    const double total=mass-out.evaporationKgM2;
    if(f.marine) {
        // Marine precipitation/export belongs to hydrology. No second phase
        // or atmospheric water budget is applied to the same cell.
        next.surfaceC=(H+w3d::Lf0*ice-dissolution*dissolved)/
                      (base+w3d::Cl*water+w3d::Ci*ice);
    } else {
        next.surfaceC=equilibrate(H,base+w3d::Ci*total,total,c.salt,liquid);
    }
    out.conductionJm2=coupling*(next.surfaceC-td);
    next.deepC=td+out.conductionJm2/deep;
    if(!std::isfinite(next.surfaceC+next.deepC+next.chargeCm2+total+liquid))
        return inspectMaterialColumn(s,material,c,f);

    s=next;
    if(!f.marine) { c.water=liquid; c.snow=total-liquid; }
    properties(out,m,s,material,c,f);
    out.frozenKgM2=c.snow-ice;
    out.radiationJm2=solar+sky*(f.skyC-s.surfaceC);
    out.sensibleJm2=air*(boundary-s.surfaceC);
    out.netHeatJm2=imposed+out.sensibleJm2+sky*(f.skyC-s.surfaceC);
    if constexpr(Audit) {
        out.waterErrorKgM2=(c.water-water)+(c.snow-ice)+out.evaporationKgM2;
        out.saltErrorGm2=out.crustGm2+out.dissolvedGm2-c.salt;
        out.energyErrorJm2=columnEnergyJm2(s,material,c)-initialEnergy-out.netHeatJm2-out.electricalWorkJm2;
    }
    return out;
}

} // namespace tl::phys
