#include "app/live_physics.h"
#include "core/params.h"
#include "world/world.h"

#include "physics/engine/weather3d.h"
#include "physics/engine/spectral_rt.h"
#include "physics/engine/acoustics.h"
#include "physics/engine/thermo_db.h"
#include "physics/engine/hydro3d.h"
#include "physics/engine/timestep.h"
#include "physics/engine/fem.h"
#include "physics/engine/maxwell3d.h"
#include "physics/engine/quantum_dynamics.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <memory>

namespace tl {
using namespace tl::phys;

namespace {
double clamp01(double v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }
double clampd(double v, double a, double b) { return v < a ? a : (v > b ? b : v); }

} // namespace

struct LivePhysicsRuntime::Impl {
    srt::OpticalConstants waterNk;
    thermo_db::ThermoDatabase thermo;
    AcousticSolver acoustics;
    Hydro3D hydro;
    uint64_t ticks = 0;
    double remainder = 0, impactJ = 0;
    fem::FEMBody femBody;
    MaxwellSolver maxwell;
    qd::TDSE1D tdse;

    double waterDensity = 997.0;
    double airCp = 1005.0;
    double airRho = 1.204;
    double sampledC=20,sampledRH=0.55,sampledPa=101325;

    Impl()
        : waterNk(srt::refractiveIndex(srt::Material::Water, 550.0e-9)),
          hydro([] { HydroConfig c; c.nx = 6; c.ny = 6; c.nz = 6; c.dx = c.dy = c.dz = 1.0; c.nu = 1.0e-3; c.gravity[0] = 0; c.gravity[1] = -9.81; c.gravity[2] = 0; return c; }()),
          maxwell([] { MaxwellConfig c; c.nx = 8; c.ny = 8; c.nz = 8; c.dx = c.dy = c.dz = 1.0e-3; return c; }()) {
        // Thermo database gives live transport/thermal properties for acoustic medium and water.
        const int iN2 = thermo.findSpecies("N2");
        const int iO2 = thermo.findSpecies("O2");
        const int iH2Ol = thermo.findSpecies("H2O(l)");
        const double T = 300.0;
        double cpMix = 1005.0, mMix = 0.02897;
        if (iN2 >= 0 && iO2 >= 0) {
            const double mN = thermo.molarMass(iN2), mO = thermo.molarMass(iO2);
            const double cpN = thermo.cpMolar(iN2, T), cpO = thermo.cpMolar(iO2, T);
            mMix = 0.79 * mN + 0.21 * mO;
            cpMix = (0.79 * cpN + 0.21 * cpO) / mMix;
        }
        airCp = cpMix;
        if (iH2Ol >= 0) {
            const double d = thermo.density(iH2Ol, 293.15);
            if (std::isfinite(d) && d > 100.0 && d < 3000.0) waterDensity = d;
        }
        airRho = 101325.0 / (287.05 * 293.15);

        // Acoustics: 12^3 small room/coastal box with the live thermo-derived air medium.
        AcousticGridConfig acfg;
        acfg.nx = 12; acfg.ny = 12; acfg.nz = 12;
        acfg.dx = 2.0; acfg.cfl = 0.45; acfg.cpmlCells = 2;
        acoustics.configure(acfg);
        AcousticMedium am = acousticMediumAir(20.0, 55.0, 101325.0);
        am.cpJkgK = airCp;
        am.densityKgM3 = airRho;
        acoustics.setUniformMedium(am);

        // FEM: cantilevered steel cube mesh, live explicit structural dynamics.
        femBody.setMesh(fem::makeBoxMesh(1.0, 0.5, 0.5, 2, 2, 2));
        fem::Material steelMat;
        steelMat.name = "steel"; steelMat.youngsModulusPa = 200.0e9; steelMat.poissonRatio = 0.30; steelMat.densityKgM3 = 7850.0;
        femBody.setMaterial(steelMat);
        femBody.gravity = fem::Vec3{0.0, -9.81, 0.0};
        femBody.fixPlane(0, 0.0, 1e-6);
        femBody.build();

        // Maxwell: small 3D cavity with a live oscillating dipole current source.
        maxwell.clearSources();

        // Quantum: live TDSE hydrogen-like 1D wave packet.
        tdse.init(64, -10.0, 10.0);
        tdse.setPotential(std::function<double(double)>([](double x) { return -1.0 / std::sqrt(x * x + 1.0); }));
        tdse.setGaussian(0.0, 1.2, 0.0);
        tdse.normalize();

    }
};

LivePhysicsRuntime::LivePhysicsRuntime() = default;
LivePhysicsRuntime::~LivePhysicsRuntime() = default;

bool LivePhysicsRuntime::init() {
    impl_ = std::make_unique<Impl>();
    if (!impl_) return false;
    waterAbsorptionM=4.0*3.141592653589793*std::max(0.,impl_->waterNk.k)/550.e-9;
    const srt::XYZ sunXyz = srt::cieXYZBlackbody(5778.0);
    const double X = std::max(sunXyz.X, 1e-9), Y = std::max(sunXyz.Y, 1e-9), Z = std::max(sunXyz.Z, 1e-9);
    double r = 3.2406 * X - 1.5372 * Y - 0.4986 * Z;
    double g = -0.9689 * X + 1.8758 * Y + 0.0415 * Z;
    double b = 0.0557 * X - 0.2040 * Y + 1.0570 * Z;
    r = std::max(0.0, r); g = std::max(0.0, g); b = std::max(0.0, b);
    const double mx = std::max({r, g, b, 1e-9});
    sunR = static_cast<float>(r / mx); sunG = static_cast<float>(g / mx); sunB = static_cast<float>(b / mx);
    status = "coast, spectral optics, thermodynamics and acoustic fields";
    return true;
}

void LivePhysicsRuntime::step(double dt, double impactJ, double surf) {
    if (!impl_ || !(dt>0) || !std::isfinite(dt)) return;
    auto& I = *impl_;
    I.impactJ += impactJ;
    constexpr double h = 1.0/60;
    const int n = consumeTicks(I.remainder,dt,h,15);
    for(int j=0;j<n;++j) tick(h,surf);
}

void LivePhysicsRuntime::tick(double dt, double surf) {
    auto& I = *impl_;
    ++I.ticks;
    // Atmosphere and gameplay share the same marine boundary in both
    // headless and interactive scenes. Rebuild medium coefficients only
    // when the weather station actually changes.
    if(std::abs(airTempC-I.sampledC)>0.25 || std::abs(humidity-I.sampledRH)>0.01 ||
       std::abs(pressurePa-I.sampledPa)>100){
        I.sampledC=airTempC;
        I.sampledRH=humidity;
        I.sampledPa=pressurePa;
        auto medium=acousticMediumAir(airTempC,100*humidity,pressurePa);
        const double temperature=273.15+airTempC;
        const double q=humidity*w3d::satMixingRatio(temperature,pressurePa);
        medium.cpJkgK=(I.airCp+q*w3d::Cpv)/(1+q);
        I.acoustics.setUniformMedium(medium);
    }
    const double windSpeed=Params::I().get("wind.speed",4.5);
    // ---- hydro3d: local incompressible flow driven by ambient wind ----
    {
        if (I.ticks % 4 == 0 && dt > 0.0) {
            I.hydro.U(1, 1, 1) = static_cast<double>(windSpeed);
            I.hydro.stepOnce(std::min(0.02, dt));
        }
    }

    // ---- acoustics: live FDTD field excited by surf/rigid impacts ----
    {
        const double q = 0.08 * clampd(surf,0,1.5) + 0.15 * clamp01(std::sqrt(I.impactJ/8.0));
        I.impactJ = 0;
        I.acoustics.addMonopoleSource(AcousticVec3(6.0, 6.0, 6.0), q);
        I.acoustics.step(2);
        const AcousticDiagnostics ad = I.acoustics.diagnostics();
        acousticFoamCoupling = static_cast<float>(clampd(ad.rmsPressurePa / 20.0, 0.0, 1.5));
        (void)ad.totalEnergyJ;
    }

    // ---- fem: live explicit elastic stress state ----
    {
        if (I.ticks % 8 == 0) {
            I.femBody.stepExplicit(2.0e-6);
        }
    }

    // ---- maxwell3d: live EM cavity with time-varying dipole source ----
    {
        if (I.ticks % 2 == 0) {
            I.maxwell.clearSources();
            const double pulse = std::sin(2.0 * 3.14159265358979323846 * 2.0e9 * (I.maxwell.stepCount()*I.maxwell.timeStep())) * 1.0e-3;
            I.maxwell.addJz(4, 4, 4, pulse);
            I.maxwell.step();
        }
    }

    // ---- quantum_dynamics: live unitary TDSE evolution ----
    {
        if (I.ticks % 4 == 0) I.tdse.stepCrankNicolson(0.005);
    }
}

} // namespace tl
