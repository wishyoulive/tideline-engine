#pragma once
// Engine-owned moist atmospheric thermodynamics, cloud/precipitation microphysics and cloud
// optics coupling. SI units; independent of renderer/geo/audio.
#include "physics/engine/optics.h"
#include "physics/engine/fluid_grid.h"
#include <vector>

namespace tl::phys {

// ---------------- Moist-air thermodynamics ----------------
double saturationVaporPressurePa(double tempK); // Buck equation over water / ice
double saturationMixingRatio(double tempK, double pressurePa); // kg/kg
double vaporPressureFromMixingRatio(double qv, double pressurePa);
double relativeHumidity(double tempK, double pressurePa, double qv);
double dewPointK(double tempK, double relativeHumidity);
double dryAdiabaticLapseRateKPerM();
double moistAdiabaticLapseRateKPerM(double tempK, double pressurePa, double qv);
double hydrostaticScaleHeightM(double tempK);
double pressureAtAltitudeIsothermal(double surfacePressurePa, double tempK, double altitudeM);
double liftingCondensationLevelM(double surfaceTempK, double surfaceDewPointK);
struct MoistAirDerived {
    double virtualTempK, densityKgM3, buoyancyMps2, bruntVaisalaRadS;
};
MoistAirDerived moistAirProperties(double tempK, double pressurePa, double qv, double qc,
                                   double envTempK, double envQv, double envPressurePa, double dThetaVdz);

// ---------------- Column/2D cloud microphysics ----------------
struct ColumnState {
    double tempK = 288.15;
    double pressurePa = 101325.0;
    double qv = 0.008;   // water vapor mixing ratio [kg/kg]
    double qc = 0.0;     // cloud liquid water [kg/kg]
    double qr = 0.0;     // rain water [kg/kg]
    double qi = 0.0;     // cloud ice [kg/kg]
    double precipM = 0.0; // accumulated surface precipitation per area [kg/m^2] (bookkeeping)
};

// Saturation adjustment: condense/evaporate cloud water conserving total water qv+qc and
// updating temperature through latent heat. Returns condensed mass kg/kg (negative = evaporated).
double saturationAdjust(ColumnState& c, double dt, double pressurePa, double latentHeatJPerKg = 2.501e6,
                        double cpJPerKgK = 1005.0);
// Kessler autoconversion qc -> qr and rain fallout to surface; precipitation conserved.
double kesslerAutoconversion(ColumnState& c, double dt, double rhoAir, double autoThreshold = 0.001,
                             double autoRate = 0.001, double fallSpeedMps = 5.0, double layerDepthM = 1500.0);

struct CloudColumnOptics {
    double lwpKgM2 = 0.0;
    double effectiveRadiusM = 1.0e-5;
    double opticalDepth = 0.0;
    double albedo = 0.0;
    double transmittance = 0.0;
    MediumOptics medium;
};
CloudColumnOptics cloudColumnOptics(double qcKgPerKg, double rhoAir, double cloudThicknessM,
                                    double dropletNumberPerKg, double wavelengthM = 550e-9);

// 2D horizontal atmospheric layer with wind advection + moist microphysics + precipitation.
struct AtmosphereGrid2D {
    int nx = 0, nz = 0;
    double x0 = 0.0, z0 = 0.0, cell = 1.0;
    double layerThicknessM = 1500.0;
    double cpJPerKgK = 1005.0;
    double latentVaporJPerKg = 2.501e6;
    double autoThreshold = 0.001;
    double autoRate = 0.001;
    double rainFallSpeedMps = 5.0;
    double dropletNumberPerKg = 2.0e8; // ~100 droplets per mg
    std::vector<double> tempK, pressurePa, qv, qc, qr, qi, precipKgM2;
    double simTime = 0.0;

    void init(int nx_, int nz_, double x0_, double z0_, double cell_, double tempK_, double pressurePa_,
              double initialQv);
    void setCloudBox(double cx, double cz, double halfSizeM, double qvAdd, double qcAdd);
    double totalWaterKgPerM2() const; // includes precip store
    double columnWaterKgPerM2() const;
    // Advance: optional uniform wind advection (x,z), saturation adjustment, autoconversion/rainout.
    void step(double dt, const double windVel[3] = nullptr, bool enableAdvection = true);
};

} // namespace tl::phys
