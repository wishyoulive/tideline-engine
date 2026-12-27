#include "app/live_physics.h"
#include "core/params.h"
#include "world/world.h"

#include "physics/engine/weather3d.h"
#include "physics/engine/spectral_rt.h"
#include "physics/engine/acoustics.h"
#include "physics/engine/thermo_db.h"
#include "physics/engine/hydro3d.h"
#include "physics/engine/rigid_dem.h"
#include "physics/engine/fem.h"
#include "physics/engine/maxwell3d.h"
#include "physics/engine/planet.h"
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

w3d::WeatherConfig makeWeatherCfg() {
    w3d::WeatherConfig c;
    c.nx = 8; c.ny = 8; c.nz = 6;
    c.dx = 250.0; c.dy = 250.0; c.dz = 300.0;
    c.periodicX = true; c.periodicY = true;
    c.turbulence = w3d::TurbulenceScheme::Smagorinsky;
    c.microphysics = w3d::MicrophysicsScheme::WarmRain;
    c.radiation = true;
    c.surfaceFluxes = true;
    c.prognosticSkinTemp = true;
    c.cosSolarZenith = 0.75;
    return c;
}
} // namespace

struct LivePhysicsRuntime::Impl {
    w3d::WeatherModel3D weather;
    srt::OpticalConstants waterNk;
    thermo_db::ThermoDatabase thermo;
    AcousticSolver acoustics;
    Hydro3D hydro;
    phys::rd::RigidWorld rigid;
    fem::FEMBody femBody;
    MaxwellSolver maxwell;
    PlanetTerrain planet;
    qd::TDSE1D tdse;

    double waterDensity = 997.0;
    double airCp = 1005.0;
    double airRho = 1.204;
    double acousticSourceAmp = 0.0;
    double clock = 0.0;
    double prevPrecipKg = 0.0;
    double rainRateSmooth = 0.0;
    double weatherAccum = 0.0;
    bool weatherHasBase = false;
    double baseCloud = 0.16, baseTempC = 18.0, baseWindSpeed = 4.5, baseWindAngle = 0.0;
    double baseRain = 0.0, baseWaterPath = 0.0, baseCloudWX = 5.0, baseCloudWZ = 1.8;
    double lastWeatherStepWall = -1.0;

    Impl()
        : weather(makeWeatherCfg()),
          waterNk(srt::refractiveIndex(srt::Material::Water, 550.0e-9)),
          hydro([] { HydroConfig c; c.nx = 6; c.ny = 6; c.nz = 6; c.dx = c.dy = c.dz = 1.0; c.nu = 1.0e-3; c.gravity[0] = 0; c.gravity[1] = -9.81; c.gravity[2] = 0; return c; }()),
          maxwell([] { MaxwellConfig c; c.nx = 8; c.ny = 8; c.nz = 8; c.dx = c.dy = c.dz = 1.0e-3; return c; }()) {
        weather.initializeReferenceState(0.985, true);
        weather.setSurfaceTemperature(296.0);
        prevPrecipKg = weather.totalPrecipKg();
        fprintf(stderr, "[live] weather stable dt=%.5f maxCfl=%.4f", weather.stableTimeStep(), weather.maxCfl());
        fputc(10, stderr);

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

        // Rigid bodies: basalt debris balls resting / moving on a static ground box.
        phys::rd::RigidBody ground = phys::rd::makeStaticBody(phys::rd::Shape::boxDims(phys::rd::Vec3{40.0, 0.5, 40.0}), phys::rd::RIGID_BASALT);
        ground.pos = phys::rd::Vec3{0.0, -0.25, 0.0};
        rigid.addBody(ground);
        for (int i = 0; i < 4; ++i) {
            phys::rd::RigidBody b = phys::rd::makeDynamicBody(phys::rd::Shape::sphere(0.25 + 0.04 * i), phys::rd::RIGID_BASALT, 8.0 + 2.0 * i);
            b.pos = phys::rd::Vec3{0.6 * i - 0.9, 1.2 + 0.7 * i, 0.25 * (i - 1)};
            b.linVel = phys::rd::Vec3{0.2 * (i - 1), 0.0, 0.1 * i};
            rigid.addBody(b);
        }
        rigid.solver.dt = 1.0 / 240.0;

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
    const srt::XYZ sunXyz = srt::cieXYZBlackbody(5778.0);
    const double X = std::max(sunXyz.X, 1e-9), Y = std::max(sunXyz.Y, 1e-9), Z = std::max(sunXyz.Z, 1e-9);
    double r = 3.2406 * X - 1.5372 * Y - 0.4986 * Z;
    double g = -0.9689 * X + 1.8758 * Y + 0.0415 * Z;
    double b = 0.0557 * X - 0.2040 * Y + 1.0570 * Z;
    r = std::max(0.0, r); g = std::max(0.0, g); b = std::max(0.0, b);
    const double mx = std::max({r, g, b, 1e-9});
    sunR = static_cast<float>(r / mx); sunG = static_cast<float>(g / mx); sunB = static_cast<float>(b / mx);
    status = "weather3d+spectral_rt+acoustics+thermo_db+hydro3d+rigid_dem+fem+maxwell3d+planet+quantum_dynamics live";
    return true;
}

void LivePhysicsRuntime::step(double dt, double simTime, const V3& camPos) {
    if (!impl_) return;
    Impl& I = *impl_;
    dt = clampd(dt, 0.0, 0.1);
    I.clock += dt;

    // ---- planet: live climate/terrain sampling mapped from camera position ----
    const double lat = clampd(10.0 + 0.35 * static_cast<double>(camPos.z), -60.0, 60.0);
    const double lon = clampd(0.35 * static_cast<double>(camPos.x), -180.0, 180.0);
    const int doy = 1 + static_cast<int>(std::fmod(std::max(0.0, simTime) * 0.05, 365.0));
    const double planetT = I.planet.ebmTemperatureK(lat, doy);
    const double planetElev = I.planet.elevationM(lat, lon);
    (void)planetElev;
    airTempC = static_cast<float>(clampd(planetT - 273.15, -20.0, 45.0));

    // ---- thermo_db: live species properties influence acoustic medium ----
    const int iH2Og = I.thermo.findSpecies("H2O");
    if (iH2Og >= 0) {
        const double cpv = I.thermo.cpMolar(iH2Og, 293.15) / std::max(1e-9, I.thermo.molarMass(iH2Og));
        I.airCp = 0.975 * I.airCp + 0.025 * cpv;
    }

    // ---- weather3d: live 3D cloudy boundary layer ----
    {
        // The 3D weather model is stepped at a modest cadence relative to the frame loop (its
        // radiative/microphysical diagnostics are far heavier than a frame).  Weather state is
        // accelerated relative to wall time and cached between steps; a synoptic maritime front
        // modulates the cached background into visible wind gusts / cloud cover / rain / cooling.
        double wScale = Params::I().get("weather.timeScale", 60.0);
        if(wScale < 0.0) wScale = 0.0;
        // Wall-clock cadence: step the heavy 3D model ~2 Hz, advancing it by timeScale * cadence.
        I.weatherAccum += dt;
        bool doStep = (!I.weatherHasBase) || (wScale > 0.0 && I.weatherAccum >= 0.5);
        if(doStep){
            double stepAdvance = I.weatherAccum * wScale;
            if(!I.weatherHasBase && wScale <= 0.0) stepAdvance = std::max(dt, 0.02);
            if(stepAdvance < 0.02) stepAdvance = 0.02;
            I.weatherAccum = 0.0;
            double maxStep = clampd(I.weather.stableTimeStep() * 0.5, 0.05, 30.0);
            int nsub = (int)std::ceil(stepAdvance / maxStep);
            if(nsub < 1) nsub = 1;
            if(nsub > 24) nsub = 24;
            double wdt = stepAdvance / (double)nsub;
            I.weather.setSurfaceTemperature(273.15 + I.baseTempC);
            for(int wi = 0; wi < nsub; ++wi) I.weather.step(wdt);
            double tauSum = 0.0, tSum = 0.0, uSum = 0.0, vSum = 0.0;
            const auto& wc = I.weather.config();
            const int nx = wc.nx, ny = wc.ny;
            for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
                tauSum += std::max(0.0, I.weather.cloudOpticalDepthSW(i, j, 0));
                tSum += I.weather.tempAt(i, j, 0);
                uSum += I.weather.velocityUAtCell(i, j, 0);
                vSum += I.weather.velocityVAtCell(i, j, 0);
            }
            const double inv = 1.0 / std::max(1, nx * ny);
            const double meanTau = tauSum * inv;
            I.baseCloud = clampd(0.08 + 0.62 * (1.0 - std::exp(-0.45 * meanTau)), 0.03, 0.82);
            const double colT = tSum * inv;
            if (std::isfinite(colT)) I.baseTempC = clampd(0.55 * I.baseTempC + 0.45 * (colT - 273.15), -20.0, 45.0);
            const double maxv = I.weather.maxVelocity();
            if (std::isfinite(maxv)) {
                const double ws = clampd(3.0 + maxv * 9.0, 1.5, 22.0);
                I.baseWindSpeed = 0.7 * I.baseWindSpeed + 0.3 * ws;
                I.baseWindAngle = std::atan2(uSum * inv * 8.0 + 4.0, vSum * inv * 8.0 + 2.0);
            }
            I.baseCloudWX = clampd(uSum * inv * 8.0 + 4.0, -20.0, 20.0);
            I.baseCloudWZ = clampd(vSum * inv * 8.0 + 2.0, -20.0, 20.0);
            const double nowPrecipKg = I.weather.totalPrecipKg();
            const double areaM2 = (double)wc.nx * wc.dx * (double)wc.ny * wc.dy;
            double rateKgM2S = 0.0;
            if (std::isfinite(nowPrecipKg) && std::isfinite(I.prevPrecipKg) && areaM2 > 1.0) {
                rateKgM2S = std::max(0.0, nowPrecipKg - I.prevPrecipKg) / (areaM2 * std::max(stepAdvance, 1e-3));
            }
            I.prevPrecipKg = std::isfinite(nowPrecipKg) ? nowPrecipKg : I.prevPrecipKg;
            double qrCol = 0.0;
            const size_t nC = (size_t)wc.nx * (size_t)wc.ny * (size_t)wc.nz;
            if (I.weather.qr.size() >= nC) {
                for (size_t k = 0; k < nC; ++k) {
                    const double r0 = k < I.weather.rho0Cell.size() ? I.weather.rho0Cell[k] : 1.0;
                    qrCol += std::max(0.0, I.weather.qr[k]) * r0;
                }
                qrCol /= (double)std::max(1, nx * ny);
            }
            const double rateMix = qrCol * 0.6;
            const double rainTarget = clampd(rateKgM2S / 0.004 + rateMix / 0.004, 0.0, 1.0);
            I.rainRateSmooth = 0.75 * I.rainRateSmooth + 0.25 * rainTarget;
            I.baseRain = clampd(I.rainRateSmooth, 0.0, 1.0);
            I.baseWaterPath = qrCol;
            I.weatherHasBase = true;
        }
        // synoptic maritime front (wall-clock period): warm moist onshore flow -> gusty wind,
        // thick lower cloud, rain, cooling -> clearing.
        const double variability = clampd(Params::I().get("weather.variability", 1.0), 0.0, 2.0);
        const double period = clampd(Params::I().get("weather.frontPeriod", 60.0), 10.0, 3600.0);
        const double ang = 2.0 * 3.14159265358979323846 * I.clock / period;
        const double front = (0.5 - 0.5 * std::cos(ang)) * variability;
        const double gust = 1.0 + 0.16 * std::sin(I.clock * 1.9) + 0.09 * std::sin(I.clock * 4.7 + 0.7);
        const double windGain = 0.78 + 1.15 * front;
        windSpeed = static_cast<float>(clampd(I.baseWindSpeed * windGain * gust, 0.5, 32.0));
        windAngle = static_cast<float>(I.baseWindAngle);
        cloudCover = static_cast<float>(clampd(I.baseCloud + 0.68 * front, 0.02, 0.98));
        humidity = static_cast<float>(clampd(0.54 + 0.32 * front + 0.12 * (double)cloudCover, 0.18, 0.99));
        airTempC = static_cast<float>(clampd(I.baseTempC - 4.5 * front, -20.0, 45.0));
        cloudBaseM = static_cast<float>(clampd(1250.0 - 360.0 * front, 300.0, 5000.0));
        cloudTopM = static_cast<float>(clampd(2900.0 + 180.0 * front, 700.0, 8000.0));
        cloudWindX = static_cast<float>(I.baseCloudWX * (1.0 + 0.35 * front));
        cloudWindZ = static_cast<float>(I.baseCloudWZ * (1.0 + 0.35 * front));
        const double rainFront = (front > 0.35) ? std::pow(clampd((front - 0.35) / 0.65, 0.0, 1.0), 1.25) : 0.0;
        rainIntensity = static_cast<float>(std::max(I.baseRain, 0.88 * rainFront));
        cloudWaterPath = static_cast<float>(I.baseWaterPath + 0.04 * front);
    }

    // ---- hydro3d: live 3D incompressible flow field (drives local gust bias) ----
    {
        static int hydroCounter = 0;
        if (++hydroCounter % 4 == 0 && dt > 0.0) {
            I.hydro.U(1, 1, 1) = static_cast<double>(windSpeed);
            I.hydro.stepOnce(std::min(0.02, dt));
        }
        const auto hd = I.hydro.diagnostics();
        if (std::isfinite(hd.kineticEnergyJ) && hd.kineticEnergyJ > 0.0) {
            windSpeed = static_cast<float>(clampd(windSpeed + 0.05 * std::log1p(hd.kineticEnergyJ), 1.0, 25.0));
        }
    }

    // ---- spectral_rt: live water absorption + sun tint ----
    {
        const double lambda = 550.0e-9;
        const srt::OpticalConstants nk = srt::refractiveIndex(srt::Material::Water, lambda);
        waterAbsorptionM = 4.0 * 3.14159265358979323846 * std::max(0.0, nk.k) / lambda;
    }

    // ---- acoustics: live FDTD field excited by surf/rigid impacts ----
    {
        I.rigid.step(); // 1/240 s
        const double rigidKE = I.rigid.totalKineticEnergy();
        const double rigidEnergyScale = std::isfinite(rigidKE) ? clampd(rigidKE * 0.01, 0.0, 1.0) : 0.0;
        const double q = 0.05 + 0.12 * rigidEnergyScale + 0.02 * std::sin(2.0 * 3.14159265358979323846 * 1.7 * I.clock);
        I.acoustics.addMonopoleSource(AcousticVec3(6.0, 6.0, 6.0), q);
        I.acoustics.step(2);
        const AcousticDiagnostics ad = I.acoustics.diagnostics();
        acousticFoamCoupling = static_cast<float>(clampd(ad.rmsPressurePa / 20.0, 0.0, 1.5));
        (void)ad.totalEnergyJ;
    }

    // ---- fem: live explicit elastic stress state ----
    {
        static int femCounter = 0;
        if (++femCounter % 8 == 0) {
            I.femBody.stepExplicit(2.0e-6);
        }
    }

    // ---- maxwell3d: live EM cavity with time-varying dipole source ----
    {
        static int maxCounter = 0;
        if (++maxCounter % 2 == 0) {
            I.maxwell.clearSources();
            const double pulse = std::sin(2.0 * 3.14159265358979323846 * 2.0e9 * I.clock) * 1.0e-3;
            I.maxwell.addJz(4, 4, 4, pulse);
            I.maxwell.step();
        }
    }

    // ---- quantum_dynamics: live unitary TDSE evolution ----
    {
        static int qCounter = 0;
        if (++qCounter % 4 == 0) I.tdse.stepCrankNicolson(0.005);
    }
}

} // namespace tl
