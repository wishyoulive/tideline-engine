// Verification suite for src/physics/engine/acoustics.{h,cpp}
// Quantitative checks against closed-form acoustics, ISO 9613-1, Mackenzie, EOS-80,
// Commander-Prosperetti / Wood bubbly medium, and analytic FDTD benchmarks.
#include "physics/engine/acoustics.h"
#include <cmath>
#include <cstdio>
#include <complex>
#include <vector>
#include <algorithm>
#include <chrono>

using namespace tl::phys;

static int fails = 0;
static int passes = 0;
static void ck(bool ok, const char* name, const char* detail = "") {
    if (ok) passes++; else fails++;
    std::printf("[%s] %-34s | %s\n", ok ? "PASS" : "FAIL", name, detail);
}
static bool rel(double a, double b, double tol, double absFloor = 1e-15) {
    return std::fabs(a - b) <= std::fabs(b) * tol + absFloor;
}
// Narrowband complex amplitude at freq f0 inside a window [tCenter-halfWidth, tCenter+halfWidth]
// with a Hann taper. Used to measure FDTD reflection/transmission coefficients at f0
// independently of numerical pulse dispersion (the staggered leapfrog is non-dissipative but
// dispersive, which distorts time-domain peak amplitudes over long propagation paths).
static double bandAmplitude(const std::vector<double>& ts, const std::vector<double>& sig,
                            double freqHz, double tCenter, double halfWidth) {
    double re = 0.0, im = 0.0, wsum = 0.0;
    for (size_t i = 0; i < ts.size(); ++i) {
        double d = ts[i] - tCenter;
        if (std::fabs(d) > halfWidth) continue;
        double w = 0.5 * (1.0 + std::cos(kAcousticPi * d / halfWidth));
        double ph = -2.0 * kAcousticPi * freqHz * ts[i];
        re += w * sig[i] * std::cos(ph);
        im += w * sig[i] * std::sin(ph);
        wsum += w;
    }
    if (wsum <= 0.0) return 0.0;
    return std::sqrt(re * re + im * im) / wsum;
}

// =============================================================================================
// 1. Media, impedance, reflection / transmission
// =============================================================================================
static void testMediaAndInterfaces() {
    std::printf("\n=== 1. Media, impedance, reflection/transmission ===\n");
    AcousticMedium airDry = acousticMediumAir(20.0, 0.0, 101325.0);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "rho=%.4f (ref 1.2041) c=%.3f (ref 343.237)", airDry.densityKgM3, airDry.soundSpeedMps);
    ck(rel(airDry.densityKgM3, 1.20408, 0.002) && rel(airDry.soundSpeedMps, 343.237, 0.002), "air_dry_20C_ideal_gas", buf);
    AcousticMedium airHumid = acousticMediumAir(20.0, 50.0, 101325.0);
    std::snprintf(buf, sizeof(buf), "rho=%.4f c=%.3f (ref c~344.0) mu=%.4e kappa=%.5f",
                  airHumid.densityKgM3, airHumid.soundSpeedMps, airHumid.shearViscosityPaS, airHumid.thermalConductivityWmK);
    ck(rel(airHumid.soundSpeedMps, 343.988, 0.003) && rel(airHumid.densityKgM3, 1.19883, 0.003), "air_humid_20C_50pct", buf);
    ck(airHumid.soundSpeedMps > airDry.soundSpeedMps, "humid_air_faster", "water vapour lowers molar mass");
    double cHot = acousticAirSoundSpeedMps(100.0 + 273.15, 0.0, 101325.0);
    std::snprintf(buf, sizeof(buf), "c(100C)=%.3f m/s (ref %.3f)", cHot, 343.237 * std::sqrt(373.15 / 293.15));
    ck(rel(cHot, 343.237 * std::sqrt(373.15 / 293.15), 0.002), "air_sound_speed_scales_sqrtT", buf);

    AcousticMedium water = acousticMediumWater(20.0, 0.0, 0.0);
    std::snprintf(buf, sizeof(buf), "rho=%.3f c=%.3f (Marczak 1482.36) mu=%.4e",
                  water.densityKgM3, water.soundSpeedMps, water.shearViscosityPaS);
    ck(rel(water.densityKgM3, 998.207, 0.001) && rel(water.soundSpeedMps, 1482.36, 0.001), "fresh_water_20C", buf);

    // Impedance table / exact normal-incidence formulas.
    double Zair = acousticImpedanceRayl(1.2041, 343.21);
    double Zwater = acousticImpedanceRayl(998.2, 1482.3);
    double Zsteel = acousticImpedanceRayl(7850.0, 5960.0);
    std::snprintf(buf, sizeof(buf), "Zair=%.2f Zwater=%.4e Zsteel=%.4e Rayl", Zair, Zwater, Zsteel);
    ck(rel(Zair, 413.259, 0.001) && rel(Zwater, 1.479632e6, 0.001) && rel(Zsteel, 4.6786e7, 0.001), "acoustic_impedances", buf);

    AcousticInterfaceResult aw = acousticFluidInterface(1.2041, 343.21, 998.2, 1482.3, 0.0);
    std::snprintf(buf, sizeof(buf), "R=%.7f T=%.7f TI=%.7e R2+TI=%.12f", aw.reflectionPressure,
                  aw.transmissionPressure, aw.transmissionIntensity,
                  aw.reflectionIntensity + aw.transmissionIntensity);
    ck(rel(aw.reflectionPressure, 0.99944156, 1e-5) && rel(aw.transmissionPressure, 1.99944156, 1e-5) &&
       rel(aw.transmissionIntensity, 0.0011165707, 1e-4) &&
       rel(aw.reflectionIntensity + aw.transmissionIntensity, 1.0, 1e-10), "air_water_normal_RT", buf);

    AcousticInterfaceResult wa = acousticFluidInterface(998.2, 1482.3, 1.2041, 343.21, 0.0);
    std::snprintf(buf, sizeof(buf), "R=%.7f (phase inverted) T=%.7f TI=%.7e", wa.reflectionPressure,
                  wa.transmissionPressure, wa.transmissionIntensity);
    ck(rel(wa.reflectionPressure, -0.99944156, 1e-5) && rel(wa.transmissionPressure, 0.00055844, 1e-3) &&
       rel(wa.reflectionIntensity + wa.transmissionIntensity, 1.0, 1e-10), "water_air_normal_RT", buf);

    AcousticInterfaceResult ws = acousticFluidInterface(998.2, 1482.3, 7850.0, 5960.0, 0.0);
    std::snprintf(buf, sizeof(buf), "R=%.7f T=%.7f TI=%.7f R2+TI=%.12f", ws.reflectionPressure,
                  ws.transmissionPressure, ws.transmissionIntensity,
                  ws.reflectionIntensity + ws.transmissionIntensity);
    ck(rel(ws.reflectionPressure, 0.93868797, 1e-5) && rel(ws.transmissionPressure, 1.93868797, 1e-5) &&
       rel(ws.transmissionIntensity, 0.11886489, 1e-3) &&
       rel(ws.reflectionIntensity + ws.transmissionIntensity, 1.0, 1e-10), "water_steel_normal_RT", buf);

    // Oblique incidence: Snell + energy conservation.
    AcousticInterfaceResult owl = acousticFluidInterface(1.2041, 343.21, 998.2, 1482.3, 10.0 * kAcousticPi / 180.0);
    std::snprintf(buf, sizeof(buf), "th2=%.4f deg R=%.6f TI=%.7f sum=%.12f", owl.transmittedAngleRad * 180.0 / kAcousticPi,
                  owl.reflectionPressure, owl.transmissionIntensity, owl.reflectionIntensity + owl.transmissionIntensity);
    ck(rel(owl.transmittedAngleRad * 180.0 / kAcousticPi, 48.588155, 1e-5) &&
       rel(owl.reflectionPressure, 0.99962488, 1e-5) && rel(owl.transmissionIntensity, 0.000750106, 1e-4) &&
       rel(owl.reflectionIntensity + owl.transmissionIntensity, 1.0, 1e-9), "air_water_oblique_10deg", buf);
    double th1crit = 30.0 * kAcousticPi / 180.0;
    AcousticInterfaceResult tir = acousticFluidInterface(1.2041, 343.21, 998.2, 1482.3, th1crit);
    AcousticInterfaceResult ws10 = acousticFluidInterface(998.2, 1482.3, 7850.0, 5960.0, 10.0 * kAcousticPi / 180.0);
    std::snprintf(buf, sizeof(buf), "air->water 30deg TIR=%d R2=%.6f; water->steel 10deg th2=%.3f R=%.5f TI=%.5f",
                  (int)tir.totalInternalReflection, tir.reflectionIntensity,
                  ws10.transmittedAngleRad * 180.0 / kAcousticPi, ws10.reflectionPressure, ws10.transmissionIntensity);
    ck(tir.totalInternalReflection && rel(tir.reflectionIntensity, 1.0, 1e-12) &&
       rel(tir.criticalAngleRad, 13.387686 * kAcousticPi / 180.0, 1e-4) &&
       rel(ws10.reflectionPressure, 0.95505324, 1e-5) && rel(ws10.transmissionIntensity, 0.08787331, 1e-4) &&
       rel(ws10.reflectionIntensity + ws10.transmissionIntensity, 1.0, 1e-9), "oblique_TIR_and_steel", buf);

    AcousticMaterial steel = acousticMaterial(AcousticMaterialId::SteelMild);
    AcousticMaterial alu = acousticMaterial(AcousticMaterialId::Aluminum6061);
    std::snprintf(buf, sizeof(buf), "steel Z=%.4e alu Z=%.4e materials=%d", steel.impedanceRayl(),
                  alu.impedanceRayl(), acousticMaterialCount());
    ck(rel(steel.impedanceRayl(), 4.6786e7, 0.001) && rel(alu.impedanceRayl(), 1.7064e7, 0.001) &&
       acousticMaterialCount() == 10, "material_table", buf);
}

// =============================================================================================
// 2. Thermoviscous attenuation, dispersion, ISO 9613-1
// =============================================================================================
static void testAttenuation() {
    std::printf("\n=== 2. Thermoviscous + ISO 9613-1 absorption ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    double Aair = acousticThermoviscousCoefficientPaS(air);
    double a1k = stokesKirchhoffAlphaNpPerM(air, 1000.0);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "A=%.5e Pa s alpha(1kHz)=%.5e Np/m (ref 1.4014e-5) %.5f dB/m",
                  Aair, a1k, stokesKirchhoffAlphaDbPerM(air, 1000.0));
    ck(rel(a1k, 1.40144e-5, 0.005), "stokes_kirchhoff_air_1kHz", buf);
    ck(rel(stokesKirchhoffAlphaNpPerM(air, 4000.0), 16.0 * a1k, 1e-9), "sk_alpha_scales_f2", "alpha(4k)=16 alpha(1k)");
    AcousticMedium water = acousticMediumWater(20.0, 0.0, 0.0);
    double aw1M = stokesKirchhoffAlphaNpPerM(water, 1.0e6);
    std::snprintf(buf, sizeof(buf), "alpha(1MHz)=%.6e Np/m (ref 8.1225e-3) A=%.5e Pa s", aw1M,
                  acousticThermoviscousCoefficientPaS(water));
    ck(rel(aw1M, 8.1225e-3, 0.01), "stokes_kirchhoff_water_1MHz", buf);
    ck(rel(stokesKirchhoffAlphaNpPerM(water, 20000.0), aw1M / 2500.0, 0.01), "sk_water_f2_scaling", "alpha(20k)=alpha(1M)/2500");

    AcousticDispersion dd = acousticDispersion(air, 1000.0);
    std::snprintf(buf, sizeof(buf), "alpha=%.5e Np/m cp-c=%.3e m/s cg=%.4f lambda=%.6f m", dd.attenuationNpPerM,
                  dd.phaseSpeedMps - air.soundSpeedMps, dd.groupSpeedMps, dd.wavelengthM);
    ck(rel(dd.attenuationNpPerM, 1.40144e-5, 0.005) && std::fabs(dd.phaseSpeedMps - air.soundSpeedMps) < 1e-3 &&
       rel(dd.groupSpeedMps, air.soundSpeedMps, 1e-4) && rel(dd.wavelengthM, air.soundSpeedMps / 1000.0, 1e-3),
       "acoustic_dispersion_air_1kHz", buf);

    // ISO 9613-1 values (formula evaluated against reference table: 20 C / 50% RH, 1 atm).
    Iso9613Absorption iso1k = iso9613Absorption(1000.0, 293.15, 50.0, 101325.0);
    std::snprintf(buf, sizeof(buf), "alpha(1k,20C,50%%)=%.6f dB/m (%.4f dB/100m) h=%.4f%% frO=%.1f frN=%.1f",
                  iso1k.alphaDbPerM, iso1k.alphaDbPerM * 100.0, iso1k.molarWaterPercent,
                  iso1k.relaxationOxyHz, iso1k.relaxationNitHz);
    ck(rel(iso1k.alphaDbPerM, 0.004665, 0.01) && iso1k.molarWaterPercent > 1.0 && iso1k.molarWaterPercent < 1.3,
       "iso9613_1kHz_20C_50pct", buf);
    double iso4k = iso9613AlphaDbPerM(4000.0, 293.15, 50.0, 101325.0);
    double isoDry = iso9613AlphaDbPerM(1000.0, 293.15, 0.0, 101325.0);
    double iso10C = iso9613AlphaDbPerM(1000.0, 283.15, 70.0, 101325.0);
    std::snprintf(buf, sizeof(buf), "4k=%.5f dB/m (ref 0.029666) dry1k=%.6f 10C70%%1k=%.6f",
                  iso4k, isoDry, iso10C);
    ck(rel(iso4k, 0.029666, 0.01) && rel(isoDry, 0.001530, 0.03) && rel(iso10C, 0.003658, 0.01),
       "iso9613_band_T_RH_dependence", buf);
    ck(iso1k.oxygenDbPerM > 0 && iso1k.nitrogenDbPerM > 0 &&
       rel(iso1k.classicalDbPerM + iso1k.oxygenDbPerM + iso1k.nitrogenDbPerM, iso1k.alphaDbPerM, 1e-12),
       "iso9613_components_sum", "classical + O2 + N2 relaxation");
    double isoPrev = -1.0; bool mono = true;
    for (double f = 100.0; f <= 10000.0; f *= 1.26) {
        double a = iso9613AlphaDbPerM(f, 293.15, 50.0, 101325.0);
        if (a < isoPrev) mono = false;
        isoPrev = a;
    }
    ck(mono, "iso9613_monotonic_band", "increasing 100 Hz..10 kHz");
}

// =============================================================================================
// 3. Underwater: Mackenzie, EOS-80, bubbles
// =============================================================================================
static void testUnderwaterAndBubbles() {
    std::printf("\n=== 3. Underwater sound speed, EOS-80, bubbles ===\n");
    char buf[256];
    double m1 = mackenzieSoundSpeedMps(10.0, 35.0, 0.0);
    double m2 = mackenzieSoundSpeedMps(20.0, 35.0, 1000.0);
    double m3 = mackenzieSoundSpeedMps(2.0, 34.0, 3000.0);
    std::snprintf(buf, sizeof(buf), "c(10C,35,0)=%.3f (1489.803) c(20C,35,1000)=%.3f (1537.916) c(2C,34,3000)=%.3f (1506.981)",
                  m1, m2, m3);
    ck(rel(m1, 1489.803, 1e-5) && rel(m2, 1537.916, 1e-5) && rel(m3, 1506.981, 1e-5), "mackenzie_reference_points", buf);
    ck(rel(mackenzieSoundSpeedMps(0.0, 35.0, 0.0), 1448.96, 1e-6), "mackenzie_surface_0C", "1448.96 m/s");

    double rhoSurf = unescoSeawaterDensityKgM3(20.0, 35.0, 101325.0);
    double rhoDeep = unescoSeawaterDensityKgM3(20.0, 35.0, seawaterDepthToPressurePa(1000.0));
    double rhoPure = unescoSeawaterDensityKgM3(20.0, 0.0, 101325.0);
    std::snprintf(buf, sizeof(buf), "rho(20C,35,0)=%.3f (ref 1024.76) rho(1000m)=%.3f rho(S=0)=%.3f",
                  rhoSurf, rhoDeep, rhoPure);
    ck(rel(rhoSurf, 1024.76, 0.001) && rel(rhoPure, 998.21, 0.001) && rhoDeep > rhoSurf + 4.0,
       "unesco_eos80_density", buf);

    AcousticMedium sea = acousticMediumWater(20.0, 35.0, 0.0);
    std::snprintf(buf, sizeof(buf), "c=%.3f rho=%.3f mu=%.4e B/A=%.1f", sea.soundSpeedMps, sea.densityKgM3,
                  sea.shearViscosityPaS, sea.nonlinearityBA);
    ck(rel(sea.soundSpeedMps, 1521.463, 1e-4) && rel(sea.shearViscosityPaS, 1.0652e-3, 0.01), "seawater_medium", buf);

    // Bubble population moments (lognormal) and reconstruction.
    BubblePopulation pop;
    pop.numberDensityPerM3 = 2387.324146; // void fraction ~1e-5 for 1 mm median, sigma 1.4
    pop.medianRadiusM = 1.0e-3;
    pop.geometricSigma = 1.4;
    BubbleMoments moms = bubblePopulationMoments(pop);
    double L2 = std::log(1.4) * std::log(1.4);
    double refM1 = pop.numberDensityPerM3 * 1e-3 * std::exp(0.5 * L2);
    double refM3 = pop.numberDensityPerM3 * 1e-9 * std::exp(4.5 * L2);
    std::snprintf(buf, sizeof(buf), "M0=%.3f M1=%.4f (ref %.4f) M3=%.4e voidFrac=%.4e sauter=%.4f mm",
                  moms.m0, moms.m1, refM1, moms.m3, moms.voidFraction, moms.sauterMeanRadiusM * 1e3);
    ck(rel(moms.m1, refM1, 1e-9) && rel(moms.m3, refM3, 1e-9) &&
       rel(moms.voidFraction, 4.0 * kAcousticPi / 3.0 * refM3, 1e-9) && moms.sauterMeanRadiusM > 1e-3,
       "bubble_moments_lognormal", buf);
    BubblePopulation rec = bubblePopulationFromMoments(moms.m0, moms.m1, moms.m2);
    BubbleMoments recM = bubblePopulationMoments(rec);
    std::snprintf(buf, sizeof(buf), "am_rec=%.6f mm sigma_rec=%.4f (orig 1.000,1.400)", rec.medianRadiusM * 1e3,
                  rec.geometricSigma);
    ck(rel(rec.medianRadiusM, 1e-3, 1e-9) && rel(rec.geometricSigma, 1.4, 1e-9) &&
       rel(recM.m3, moms.m3, 1e-9), "bubble_moment_reconstruction", buf);

    double f1mm = bubbleMinnaertResonanceHz(1e-3, 101325.0, 1000.0);
    double f100um = bubbleMinnaertResonanceHz(1e-4, 101325.0, 1000.0);
    std::snprintf(buf, sizeof(buf), "f(1mm)=%.2f Hz (ref 3285.04) f(100um)=%.1f Hz (ref 33011.7)", f1mm, f100um);
    ck(rel(f1mm, 3285.04, 1e-4) && rel(f100um, 33011.7, 1e-3), "minnaert_resonance", buf);

    AcousticMedium water = acousticMediumWater(20.0, 0.0, 0.0);
    BubblyMediumResult low = bubblyMediumProperties(pop, water, 100.0);
    std::snprintf(buf, sizeof(buf), "f=100Hz c_ph=%.3f m/s wood=%.3f (ratio %.5f) alpha=%.4e Np/m",
                  low.phaseSpeedMps, low.woodSoundSpeedMps, low.phaseSpeedMps / low.woodSoundSpeedMps,
                  low.attenuationBubbleNpPerM);
    ck(rel(low.phaseSpeedMps, low.woodSoundSpeedMps, 0.01) && low.woodSoundSpeedMps > 1250.0 &&
       low.woodSoundSpeedMps < 1400.0, "bubbly_low_freq_wood_limit", buf);

    BubblyMediumResult res = bubblyMediumProperties(pop, water, 3285.0);
    BubblyMediumResult hi = bubblyMediumProperties(pop, water, 1.0e6);
    std::snprintf(buf, sizeof(buf), "res: alpha=%.3f Np/m c_ph=%.1f; 1MHz: alpha=%.4e c_ph=%.2f (water %.2f); peak/100Hz=%.0f",
                  res.attenuationBubbleNpPerM, res.phaseSpeedMps, hi.attenuationBubbleNpPerM,
                  hi.phaseSpeedMps, water.soundSpeedMps, res.attenuationBubbleNpPerM / std::max(low.attenuationBubbleNpPerM, 1e-30));
    ck(res.attenuationBubbleNpPerM > 1.0 && res.attenuationBubbleNpPerM > 1000.0 * low.attenuationBubbleNpPerM,
       "bubble_resonance_attenuation_peak", buf);
    ck(rel(hi.phaseSpeedMps, water.soundSpeedMps, 0.02), "bubbly_high_freq_limit", "c_ph -> c_liquid at 1 MHz");

    // Attenuation linear in number density at low frequency (single scattering, dilute limit).
    BubblePopulation popS = pop;
    popS.numberDensityPerM3 *= 0.05; // dilute limit (void fraction ~8e-7): alpha_bubble linear in N
    BubblePopulation pop2 = popS;
    pop2.numberDensityPerM3 *= 2.0;
    BubblyMediumResult low2 = bubblyMediumProperties(pop2, water, 500.0);
    BubblyMediumResult low1 = bubblyMediumProperties(popS, water, 500.0);
    std::snprintf(buf, sizeof(buf), "alpha(N)=%.5e alpha(2N)=%.5e ratio=%.4f", low1.attenuationBubbleNpPerM,
                  low2.attenuationBubbleNpPerM, low2.attenuationBubbleNpPerM / std::max(low1.attenuationBubbleNpPerM, 1e-30));
    ck(rel(low2.attenuationBubbleNpPerM, 2.0 * low1.attenuationBubbleNpPerM, 0.01), "bubble_attenuation_linear_in_N", buf);
    bool pos = true;
    for (double f = 50.0; f <= 200000.0; f *= 2.0) {
        BubblyMediumResult r = bubblyMediumProperties(pop, water, f);
        if (!(r.attenuationNpPerM >= 0.0) || !std::isfinite(r.phaseSpeedMps)) pos = false;
    }
    ck(pos, "bubbly_positive_attenuation_sweep", "50 Hz .. 200 kHz finite, alpha >= 0");
}

// =============================================================================================
// 4. Doppler formulas
// =============================================================================================
static void testDoppler() {
    std::printf("\n=== 4. Doppler relations ===\n");
    double c = 343.99, f0 = 1000.0;
    double app = acousticDopplerFrequency(f0, c, 0.1 * c, 0.0);
    double rec = acousticDopplerFrequency(f0, c, -0.1 * c, 0.0);
    double obs = acousticDopplerFrequency(f0, c, 0.0, -0.1 * c); // observer velocity away = -0.1c -> approaching
    double both = acousticDopplerFrequency(f0, c, 0.2 * c, 0.1 * c);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "approach=%.3f (1111.111) recede=%.3f (909.091) observer_in=%.1f (1100) both=%.2f (1125)",
                  app, rec, obs, both);
    ck(rel(app, 1111.111, 1e-5) && rel(rec, 909.091, 1e-5) && rel(obs, 1100.0, 1e-6) && rel(both, 1125.0, 1e-5),
       "doppler_formula", buf);
    double vec = acousticDopplerFrequencyVec(f0, c, AcousticVec3(0, 0, 0), AcousticVec3(0.1 * c, 0, 0),
                                             AcousticVec3(10.0, 0, 0), AcousticVec3(0, 0, 0));
    ck(rel(vec, 1111.111, 1e-5), "doppler_vector_form", "source approaching along +x");
}

// =============================================================================================
// 5. FDTD: wave speed, energy conservation
// =============================================================================================
static void testWaveSpeedAndEnergy() {
    std::printf("\n=== 5. FDTD wave speed + energy conservation ===\n");
    for (int im = 0; im < 2; ++im) {
        AcousticMedium med = im == 0 ? acousticMediumAir(20.0, 0.0, 101325.0) : acousticMediumWater(20.0, 0.0, 0.0);
        AcousticGridConfig cfg;
        cfg.nx = 400; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.01;
        cfg.boundary = AcousticBoundary::Periodic;
        cfg.cfl = 0.5;
        AcousticSolver s;
        s.configure(cfg);
        s.setUniformMedium(med);
        double c = med.soundSpeedMps;
        double L = cfg.nx * cfg.dx;
        double x0 = 1.0, sigma = 0.15; // 15 cells Gaussian (smooth, low numerical dispersion)
        for (int i = 0; i < cfg.nx; ++i) {
            double x = (i + 0.5) * cfg.dx;
            double d = x - x0; d -= L * std::round(d / L);
            s.setPressureAt(i, 0, 0, std::exp(-0.5 * d * d / (sigma * sigma)));
        }
        double p1x = 1.4, p2x = 2.2;
        std::vector<double> tArr, p1Arr, p2Arr;
        int steps = 500;
        for (int it = 0; it < steps; ++it) {
            s.step();
            if (it >= 30 && it % 1 == 0) {
                tArr.push_back(s.time());
                p1Arr.push_back(s.probePressure(AcousticVec3(p1x, 0.005, 0.005)));
                p2Arr.push_back(s.probePressure(AcousticVec3(p2x, 0.005, 0.005)));
            }
        }
        auto peakTime = [&](const std::vector<double>& arr, double tMin, double tMax) -> double {
            double best = 0.0, bt = 0.0; int bi = -1;
            for (size_t i = 0; i < arr.size(); ++i) {
                if (tArr[i] < tMin || tArr[i] > tMax) continue;
                if (std::fabs(arr[i]) > best) { best = std::fabs(arr[i]); bt = tArr[i]; bi = (int)i; }
            }
            if (bi > 0 && bi + 1 < (int)arr.size()) {
                double y0 = std::fabs(arr[bi - 1]), y1 = std::fabs(arr[bi]), y2 = std::fabs(arr[bi + 1]);
                double denom = (y0 - 2.0 * y1 + y2);
                if (std::fabs(denom) > 1e-30) {
                    double delta = 0.5 * (y0 - y2) / denom;
                    bt += delta * (tArr[bi + 1] - tArr[bi]);
                }
            }
            return bt;
        };
        double tExp1 = (p1x - x0) / c;
        double tExp2 = (p2x - x0) / c;
        double tp1 = peakTime(p1Arr, tExp1 - 0.35 * (p2x - p1x) / c, tExp1 + 0.35 * (p2x - p1x) / c);
        double tp2 = peakTime(p2Arr, tExp2 - 0.35 * (p2x - p1x) / c, tExp2 + 0.35 * (p2x - p1x) / c);
        double cMeas = (p2x - p1x) / (tp2 - tp1);
        char buf[256];
        std::snprintf(buf, sizeof(buf), "c_ref=%.3f c_meas=%.3f m/s err=%.3f%% (Gaussian sigma=15 cells)", c, cMeas,
                      100.0 * (cMeas - c) / c);
        ck(rel(cMeas, c, 0.01) && s.isStable(), im == 0 ? "fdtd_wave_speed_air" : "fdtd_wave_speed_water", buf);

        if (im == 0) {
            // Energy conservation in the same lossless periodic run: re-run clean and sample energy.
            AcousticSolver s2;
            s2.configure(cfg);
            s2.setUniformMedium(med);
            for (int i = 0; i < cfg.nx; ++i) {
                double x = (i + 0.5) * cfg.dx;
                double d = x - x0; d -= L * std::round(d / L);
                s2.setPressureAt(i, 0, 0, std::exp(-0.5 * d * d / (sigma * sigma)));
            }
            double Einit = s2.totalEnergyJ();
            double maxDev = 0.0;
            for (int it = 0; it < 1500; ++it) {
                s2.step();
                if (it % 10 == 0) {
                    double E = s2.totalEnergyJ();
                    maxDev = std::max(maxDev, std::fabs(E - Einit) / Einit);
                }
            }
            std::snprintf(buf, sizeof(buf), "E0=%.6e J max relative drift over 1500 steps = %.4e", Einit, maxDev);
            ck(maxDev < 0.01, "energy_conservation_periodic_lossless", buf);
            AcousticDiagnostics d = s2.diagnostics();
            std::printf("  [acoustics] periodic T=%.4f s, CFL=%.4f (limit %.4f), step=%.3e s\n", s2.time(), d.courantNumber,
                        1.0 / std::sqrt(3.0), d.dtS);
        }
    }
}

// =============================================================================================
// 6. CPML reflection suppression vs rigid wall
// =============================================================================================
static void testCpmlReflection() {
    std::printf("\n=== 6. CPML reflection suppression ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    auto runPulse = [&](AcousticBoundary bc, double R0, double& incidentPeak, double& reflectedPeak) {
        AcousticGridConfig cfg;
        cfg.nx = 300; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.01;
        cfg.boundary = bc;
        cfg.cpmlCells = 30;
        cfg.cpmlR0 = R0;
        cfg.cpmlOrder = 3;
        cfg.cfl = 0.5;
        AcousticSolver s;
        s.configure(cfg);
        s.setUniformMedium(air);
        double f0 = 1000.0, t0 = 3.5 / f0, amp = 1.0e-3;
        double srcX = 1.0, recX = 0.7;
        int nSteps = (int)(0.021 / s.dt());
        std::vector<double> ts, ps;
        ts.reserve(nSteps); ps.reserve(nSteps);
        for (int it = 0; it < nSteps; ++it) {
            double t = s.time();
            double q = (t - t0) * 2.0 * kAcousticPi * f0;
            double Q = amp * (1.0 - 2.0 * q * q) * std::exp(-q * q); // Ricker volume velocity
            s.addMonopoleSource(AcousticVec3(srcX, 0.005, 0.005), Q);
            s.step();
            ts.push_back(s.time());
            ps.push_back(s.probePressure(AcousticVec3(recX, 0.005, 0.005)));
        }
        double c = s.cMax();
        double tDir = t0 + (srcX - recX) / c;
        incidentPeak = 0.0; reflectedPeak = 0.0;
        for (size_t i = 0; i < ts.size(); ++i) {
            if (std::fabs(ts[i] - tDir) < 0.8e-3) incidentPeak = std::max(incidentPeak, std::fabs(ps[i]));
            // Any wave returning to the receiver after the direct pulse (reflections from
            // CPML/rigid boundaries on either side, arriving later than t0 + 2 ms).
            if (ts[i] > tDir + 2.0e-3) reflectedPeak = std::max(reflectedPeak, std::fabs(ps[i]));
        }
    };
    double incC, refC, incR, refR;
    runPulse(AcousticBoundary::CPML, 1e-7, incC, refC);
    runPulse(AcousticBoundary::Rigid, 1e-7, incR, refR);
    double ratioC = refC / std::max(incC, 1e-30);
    double ratioR = refR / std::max(incR, 1e-30);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "CPML |R|=%.3e (%.1f dB)  Rigid |R|=%.3f (%.1f dB)", ratioC,
                  20.0 * std::log10(std::max(ratioC, 1e-30)), ratioR, 20.0 * std::log10(std::max(ratioR, 1e-30)));
    ck(ratioC < 5e-3 && ratioR > 0.60, "cpml_reflection_suppression", buf);
}

// =============================================================================================
// 7. Interface reflection/transmission in the FDTD solver (water->steel; air->water)
// =============================================================================================
static void testInterfaceFdtd() {
    std::printf("\n=== 7. FDTD interface reflection / transmission ===\n");
    // ---- water -> steel ----
    {
        AcousticMedium water = acousticMediumWater(20.0, 0.0, 0.0);
        AcousticMedium steel;
        steel.densityKgM3 = 7850.0; steel.soundSpeedMps = 5960.0; steel.shearViscosityPaS = 0.0;
        steel.thermalConductivityWmK = 0.0; steel.nonlinearityBA = 0.0; steel.cpJkgK = 500.0; steel.cvJkgK = 400.0;
        AcousticGridConfig cfg;
        cfg.nx = 1200; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.0005;
        cfg.boundary = AcousticBoundary::CPML; cfg.cpmlCells = 60; cfg.cpmlR0 = 1e-8; cfg.cfl = 0.5;
        AcousticSolver s;
        s.configure(cfg);
        for (int i = 0; i < 600; ++i) s.setCellMedium(i, 0, 0, water);
        for (int i = 600; i < 1200; ++i) s.setCellMedium(i, 0, 0, steel);
        s.finalizeMedium();
        double f0 = 80000.0, t0 = 3.5 / f0;
        double srcX = 0.14, recX = 0.20, steelX = 0.36;
        double dt = s.dt();
        int nSteps = (int)(420e-6 / dt);
        std::vector<double> ts, pRec, pSteel;
        for (int it = 0; it < nSteps; ++it) {
            double t = s.time();
            double q = (t - t0) * 2.0 * kAcousticPi * f0;
            double Q = 1.0e-8 * (1.0 - 2.0 * q * q) * std::exp(-q * q);
            s.addMonopoleSource(AcousticVec3(srcX, 0.0005, 0.0005), Q);
            s.step();
            ts.push_back(s.time());
            pRec.push_back(s.probePressure(AcousticVec3(recX, 0.0005, 0.0005)));
            pSteel.push_back(s.probePressure(AcousticVec3(steelX, 0.0005, 0.0005)));
        }
        double cW = water.soundSpeedMps, cS = steel.soundSpeedMps;
        double tInc = t0 + (recX - srcX) / cW;
        double tRef = t0 + (0.30 - srcX + 0.30 - recX) / cW;
        double tTrans = t0 + (0.30 - srcX) / cW + (steelX - 0.30) / cS;
        double inc = bandAmplitude(ts, pRec, f0, tInc, 60e-6);
        double ref = bandAmplitude(ts, pRec, f0, tRef, 60e-6);
        double trans = bandAmplitude(ts, pSteel, f0, tTrans, 60e-6);
        double Rmeas = ref / std::max(inc, 1e-30);
        double Tmeas = trans / std::max(inc, 1e-30);
        double Rexact = acousticReflectionPressureNormal(water.impedanceRayl(), steel.impedanceRayl());
        double Texact = acousticTransmissionPressureNormal(water.impedanceRayl(), steel.impedanceRayl());
        char buf[256];
        std::snprintf(buf, sizeof(buf), "R_fdtd=%.4f (exact %.4f) T_fdtd=%.4f (exact %.4f), dt=%.3e", Rmeas, Rexact,
                      Tmeas, Texact, dt);
        ck(rel(Rmeas, Rexact, 0.04), "fdtd_water_steel_reflection", buf);
        ck(rel(Tmeas, Texact, 0.08), "fdtd_water_steel_transmission", "pressure transmission at interface");
    }
    // ---- air -> water (reflection ~ +1, transmission ~ 2) ----
    {
        AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
        AcousticMedium water = acousticMediumWater(20.0, 0.0, 0.0);
        AcousticGridConfig cfg;
        cfg.nx = 1200; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.002;
        cfg.boundary = AcousticBoundary::CPML; cfg.cpmlCells = 60; cfg.cpmlR0 = 1e-8; cfg.cfl = 0.5;
        AcousticSolver s;
        s.configure(cfg);
        for (int i = 0; i < 600; ++i) s.setCellMedium(i, 0, 0, air);
        for (int i = 600; i < 1200; ++i) s.setCellMedium(i, 0, 0, water);
        s.finalizeMedium();
        double f0 = 5000.0, t0 = 3.5 / f0;
        double srcX = 0.90, recX = 0.95, waterX = 1.55;
        double dt = s.dt();
        int nSteps = (int)(2.6e-3 / dt);
        std::vector<double> ts, pAir, pWater;
        for (int it = 0; it < nSteps; ++it) {
            double t = s.time();
            double q = (t - t0) * 2.0 * kAcousticPi * f0;
            double Q = 1.0e-6 * (1.0 - 2.0 * q * q) * std::exp(-q * q);
            s.addMonopoleSource(AcousticVec3(srcX, 0.002, 0.002), Q);
            s.step();
            ts.push_back(s.time());
            pAir.push_back(s.probePressure(AcousticVec3(recX, 0.002, 0.002)));
            pWater.push_back(s.probePressure(AcousticVec3(waterX, 0.002, 0.002)));
        }
        double cA = air.soundSpeedMps, cW = water.soundSpeedMps;
        double tInc = t0 + (recX - srcX) / cA;
        double tRef = t0 + (1.20 - srcX + 1.20 - recX) / cA;
        double tTr = t0 + (1.20 - srcX) / cA + (waterX - 1.20) / cW;
        double inc = bandAmplitude(ts, pAir, f0, tInc, 350e-6);
        double ref = bandAmplitude(ts, pAir, f0, tRef, 350e-6);
        double tr = bandAmplitude(ts, pWater, f0, tTr, 350e-6);
        double Rmeas = ref / std::max(inc, 1e-30);
        double Tmeas = tr / std::max(inc, 1e-30);
        double Rexact = acousticReflectionPressureNormal(air.impedanceRayl(), water.impedanceRayl());
        double Texact = acousticTransmissionPressureNormal(air.impedanceRayl(), water.impedanceRayl());
        char buf[256];
        std::snprintf(buf, sizeof(buf), "R_fdtd=%.5f (exact %.5f) T_fdtd=%.4f (exact %.4f)", Rmeas, Rexact, Tmeas, Texact);
        // Note: pressure transmission coefficient uses pressure on the water side at the interface.
        ck(rel(Rmeas, Rexact, 0.01), "fdtd_air_water_reflection", buf);
        ck(rel(Tmeas, Texact, 0.12), "fdtd_air_water_transmission", "pressure doubling into water");
    }
}

// =============================================================================================
// 8. Thermoviscous attenuation in the FDTD solver + energy decay
// =============================================================================================
static void testThermoviscousSolver() {
    std::printf("\n=== 8. FDTD thermoviscous attenuation + energy decay ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    double f0 = 1.0e5;
    double lambda = air.soundSpeedMps / f0;
    int nx = 3072;
    double dx = lambda / 24.0;
    AcousticGridConfig cfg;
    cfg.nx = nx; cfg.ny = 1; cfg.nz = 1; cfg.dx = dx;
    cfg.boundary = AcousticBoundary::Periodic; cfg.cfl = 0.5;
    AcousticSolver s;
    s.configure(cfg);
    s.setUniformMedium(air);
    s.enableThermoViscousLoss(true); // tau = dt (discrete low-frequency matched Zener closure)
    // Narrowband Gaussian wave packet (sigma = 12 wavelengths) at f0 = 100 kHz.
    double L = nx * dx;
    double k0 = 2.0 * kAcousticPi * f0 / air.soundSpeedMps;
    double x0 = 0.5 * L, sigmaX = 12.0 * lambda;
    for (int i = 0; i < nx; ++i) {
        double x = (i + 0.5) * dx;
        double d = x - x0; d -= L * std::round(d / L);
        double env = std::exp(-0.5 * d * d / (sigmaX * sigmaX));
        s.setPressureAt(i, 0, 0, 100.0 * env * std::sin(k0 * x));
    }
    double alphaSK = stokesKirchhoffAlphaNpPerM(air, f0);
    double dtStep = s.dt();
    int n1 = 600, n2 = 9600;
    s.step(n1);
    double E1 = s.totalEnergyJ();
    bool monotone = true;
    double Eprev = E1;
    int checkCount = 0;
    for (int it = n1; it < n2; ++it) {
        s.step();
        if ((it - n1) % 300 == 0) {
            double E = s.totalEnergyJ();
            if (E > Eprev * 1.0005) monotone = false;
            Eprev = E; checkCount++;
        }
    }
    double E2 = s.totalEnergyJ();
    double tDelta = (n2 - n1) * dtStep;
    double ratioMeas = E2 / E1;
    double ratioExp = std::exp(-2.0 * alphaSK * air.soundSpeedMps * tDelta);
    double alphaMeas = -std::log(ratioMeas) / (2.0 * air.soundSpeedMps * tDelta);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "E2/E1=%.4f (exp %.4f) alpha_meas=%.4f Np/m (SK %.4f) decay steps=%d",
                  ratioMeas, ratioExp, alphaMeas, alphaSK, checkCount);
    ck(rel(alphaMeas, alphaSK, 0.08) && ratioMeas < 1.0, "fdtd_thermoviscous_alpha", buf);
    ck(monotone, "fdtd_attenuation_energy_monotone", "total energy decreases monotonically with loss");
    AcousticDiagnostics dg = s.diagnostics();
    std::printf("  [acoustics] loss run: E1=%.4e J E2=%.4e J cfl=%.3f\n", E1, E2, dg.courantNumber);
}

// =============================================================================================
// 9. Moving source Doppler in the FDTD solver
// =============================================================================================
static void testMovingSourceDoppler() {
    std::printf("\n=== 9. FDTD moving-source Doppler shift ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    AcousticGridConfig cfg;
    cfg.nx = 220; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.02;
    cfg.boundary = AcousticBoundary::CPML; cfg.cpmlCells = 20; cfg.cpmlR0 = 1e-8; cfg.cfl = 0.5;
    AcousticSolver s;
    s.configure(cfg);
    s.setUniformMedium(air);
    double c = air.soundSpeedMps;
    double f0 = 1000.0, v = 0.10 * c;
    double srcX0 = 0.9, recX = 2.0;
    double dt = s.dt();
    double tEnd = 0.031;
    int nSteps = (int)(tEnd / dt);
    std::vector<double> ts, pr;
    ts.reserve(nSteps); pr.reserve(nSteps);
    for (int it = 0; it < nSteps; ++it) {
        double t = s.time();
        double srcX = srcX0 + v * t;
        if (srcX > recX - 0.06) srcX = recX - 0.06; // hold short of receiver
        double Q = 1.0e-3 * std::sin(2.0 * kAcousticPi * f0 * t);
        s.addMonopoleSource(AcousticVec3(srcX, 0.01, 0.01), Q);
        s.step();
        ts.push_back(s.time());
        pr.push_back(s.probePressure(AcousticVec3(recX, 0.01, 0.01)));
    }
    // Rising zero-crossings in [12 ms, 27 ms].
    std::vector<double> crossT;
    for (size_t i = 1; i < ts.size(); ++i) {
        if (ts[i - 1] < 0.012 || ts[i] > 0.027) continue;
        if (pr[i - 1] <= 0.0 && pr[i] > 0.0) {
            double frac = -pr[i - 1] / (pr[i] - pr[i - 1]);
            crossT.push_back(ts[i - 1] + frac * (ts[i] - ts[i - 1]));
        }
    }
    double fMeas = 0.0;
    if (crossT.size() >= 3) {
        // Linear regression of crossing time vs cycle index (robust vs window edges).
        int n = (int)crossT.size();
        double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
        for (int i = 0; i < n; ++i) {
            double xi = (double)i, yi = crossT[i];
            sx += xi; sy += yi; sxx += xi * xi; sxy += xi * yi;
        }
        double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
        fMeas = 1.0 / slope;
    }
    double fExpected = acousticDopplerFrequency(f0, c, v, 0.0); // approaching observer
    char buf[256];
    std::snprintf(buf, sizeof(buf), "f_meas=%.2f Hz f_expected=%.2f Hz (f0=1000, Mach=0.10) crossings=%zu err=%.2f%%",
                  fMeas, fExpected, crossT.size(), 100.0 * (fMeas - fExpected) / fExpected);
    ck(rel(fMeas, fExpected, 0.03) && fMeas > f0 * 1.05, "fdtd_doppler_moving_source", buf);
}

// =============================================================================================
// 10. 3D point source 1/r geometric spreading + Poynting diagnostics
// =============================================================================================
static void testPointSourceSpreading() {
    std::printf("\n=== 10. 3D point source 1/r spreading + Poynting ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    AcousticGridConfig cfg;
    cfg.nx = 40; cfg.ny = 40; cfg.nz = 40; cfg.dx = 0.01;
    cfg.boundary = AcousticBoundary::CPML;
    cfg.cpmlCells = 8; cfg.cpmlR0 = 1e-7; cfg.cpmlOrder = 3; cfg.cfl = 0.5;
    AcousticSolver s;
    s.configure(cfg);
    s.setUniformMedium(air);
    double c = air.soundSpeedMps;
    double f0 = 4000.0;
    int ic = 19;
    double srcPos = (ic + 0.5) * cfg.dx; // 0.195 m (cell centre)
    int r1cells = 6, r2cells = 11;
    double r1 = r1cells * cfg.dx, r2 = r2cells * cfg.dx;
    // Six axis directions to average cubic grid anisotropy.
    const int dirs[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    int nSteps = 1100;
    std::vector<double> rms1(6, 0.0), rms2(6, 0.0);
    int count = 0;
    for (int it = 0; it < nSteps; ++it) {
        double t = s.time();
        double Q = 1.0e-3 * std::sin(2.0 * kAcousticPi * f0 * t);
        s.addMonopoleSource(AcousticVec3(srcPos, srcPos, srcPos), Q);
        s.step();
        if (it >= 900) {
            for (int d = 0; d < 6; ++d) {
                double x1 = srcPos + dirs[d][0] * r1, y1 = srcPos + dirs[d][1] * r1, z1 = srcPos + dirs[d][2] * r1;
                double x2 = srcPos + dirs[d][0] * r2, y2 = srcPos + dirs[d][1] * r2, z2 = srcPos + dirs[d][2] * r2;
                double p1 = s.probePressure(AcousticVec3(x1, y1, z1));
                double p2 = s.probePressure(AcousticVec3(x2, y2, z2));
                rms1[d] += p1 * p1; rms2[d] += p2 * p2;
                double E = acousticEnergyDensityJm3(p1, AcousticVec3(), air.densityKgM3, c);
                (void)E;
            }
            count++;
        }
    }
    double a1 = 0.0, a2 = 0.0;
    for (int d = 0; d < 6; ++d) {
        rms1[d] = std::sqrt(rms1[d] / std::max(count, 1));
        rms2[d] = std::sqrt(rms2[d] / std::max(count, 1));
        a1 += rms1[d]; a2 += rms2[d];
    }
    a1 /= 6.0; a2 /= 6.0;
    double spreadRatio = a1 / std::max(a2, 1e-30);
    double expected = r2 / r1;
    // Near-field correction kr/sqrt(1+(kr)^2) for a monopole at r1 and r2.
    double k = 2.0 * kAcousticPi * f0 / c;
    double nf1 = k * r1 / std::sqrt(1.0 + (k * r1) * (k * r1));
    double nf2 = k * r2 / std::sqrt(1.0 + (k * r2) * (k * r2));
    double expectedNear = expected * (nf1 / nf2);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "RMS(r1)/RMS(r2)=%.3f expected r2/r1=%.3f (with near-field %.3f); r1=%.2fm r2=%.2fm f=%.1f kHz",
                  spreadRatio, expected, expectedNear, r1, r2, f0 * 1e-3);
    ck(rel(spreadRatio, expectedNear, 0.08), "fdtd_point_source_1_over_r", buf);
    double amp1 = a1 * std::sqrt(2.0), amp2 = a2 * std::sqrt(2.0);
    std::snprintf(buf, sizeof(buf), "median direction rms1=%.4f Pa rms2=%.4f Pa (amp1=%.4f amp2=%.4f)", a1, a2, amp1, amp2);
    ck(a1 > 1e-3 && a2 > 1e-3, "fdtd_point_source_amplitude", buf);

    // Poynting: travelling plane wave intensity I = p v = E * c.
    AcousticVec3 v(0.0, 0.0, 0.0);
    double p0 = 2.0, v0 = p0 / (air.densityKgM3 * c);
    v.x = v0;
    double E = acousticEnergyDensityJm3(p0, v, air.densityKgM3, c);
    double I = acousticIntensityWm2(p0, v).x;
    std::snprintf(buf, sizeof(buf), "E=%.6f J/m3 I=%.4f W/m2 I/(E c)=%.6f (1.0 for plane wave)", E, I, I / (E * c));
    ck(rel(I / (E * c), 1.0, 1e-6), "poynting_intensity_energy_relation", buf);

    // Solver Poynting diagnostic on a 1D right-going plane wave (periodic).
    AcousticGridConfig c1;
    c1.nx = 200; c1.ny = 1; c1.nz = 1; c1.dx = 0.01; c1.boundary = AcousticBoundary::Periodic; c1.cfl = 0.5;
    AcousticSolver s1;
    s1.configure(c1);
    s1.setUniformMedium(air);
    double L = c1.nx * c1.dx, x0 = 0.8, sg = 0.20;
    for (int i = 0; i < c1.nx; ++i) {
        double x = (i + 0.5) * c1.dx;
        double d = x - x0; d -= L * std::round(d / L);
        double pv = std::exp(-0.5 * d * d / (sg * sg));
        s1.setPressureAt(i, 0, 0, pv);
        s1.setVxAt(i, 0, 0, 0.0);
    }
    for (int i = 0; i <= c1.nx; ++i) {
        double x = i * c1.dx;
        double d = x - x0; d -= L * std::round(d / L);
        s1.setVxAt(i, 0, 0, std::exp(-0.5 * d * d / (sg * sg)) / (air.densityKgM3 * c));
    }
    s1.step(10);
    double flux = s1.poyntingFluxXW(100);
    double Es = s1.totalEnergyJ();
    std::snprintf(buf, sizeof(buf), "plane-wave flux(mid)=%.4e W, total E=%.4e J, sign=%s", flux, Es, flux > 0 ? "+x" : "other");
    ck(flux > 0.0 && std::isfinite(Es), "fdtd_poynting_flux_direction", buf);
}

// =============================================================================================
// 11. Nonlinear acoustics: second-harmonic growth vs analytic Fubini/Burgers result
// =============================================================================================
static void testNonlinearSecondHarmonic() {
    std::printf("\n=== 11. Nonlinear steepening / second harmonic ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    double beta = 1.0 + 0.5 * air.nonlinearityBA; // 1.2
    int nx = 512;
    double L = 2.56, dx = L / nx;
    double c = air.soundSpeedMps;
    // Choose f0 so an integer number (15) of wavelengths spans the periodic ring.
    double f0 = 15.0 * c / L;
    double omega = 2.0 * kAcousticPi * f0;
    double k0 = omega / c;
    double pa = 500.0; // weak finite amplitude: shock distance x_s ~ 6.4 m > domain
    double xs = air.densityKgM3 * c * c * c / (beta * omega * pa);
    double xTarget = 0.40; // propagation distance << x_s
    AcousticGridConfig cfg;
    cfg.nx = nx; cfg.ny = 1; cfg.nz = 1; cfg.dx = dx;
    cfg.boundary = AcousticBoundary::Periodic; cfg.cfl = 0.5; cfg.nonlinear = true;
    AcousticSolver s;
    s.configure(cfg);
    s.setUniformMedium(air);
    s.setNonlinear(true);
    double dt = s.dt();
    // Right-going travelling wave: p = pa sin(k x), v = pa/(rho c) sin(k(x - c dt/2)) at half step.
    for (int i = 0; i < nx; ++i) {
        double x = (i + 0.5) * dx;
        s.setPressureAt(i, 0, 0, pa * std::sin(k0 * x));
    }
    for (int i = 0; i <= nx; ++i) {
        double x = i * dx;
        s.setVxAt(i, 0, 0, pa / (air.densityKgM3 * c) * std::sin(k0 * (x - c * dt * 0.5)));
    }
    int nSteps = (int)std::llround(xTarget / (c * dt));
    s.step(nSteps);
    double xProp = nSteps * c * dt;
    // Spatial DFT at f0 (bin 15) and 2 f0 (bin 30).
    auto dftAmp = [&](int bin) {
        std::complex<double> acc(0.0, 0.0);
        for (int i = 0; i < nx; ++i) {
            double ang = -2.0 * kAcousticPi * bin * (double)i / (double)nx;
            acc += s.pressureField()[i] * std::complex<double>(std::cos(ang), std::sin(ang));
        }
        return 2.0 * std::abs(acc) / (double)nx;
    };
    double p1 = dftAmp(15);
    double p2 = dftAmp(30);
    // Analytic lossless Burgers/Fubini leading order: p2/p1 = beta*omega*x*pa/(2 rho c^3) = x/(2 x_s).
    double p2Expected = pa * xProp / (2.0 * xs);
    double p1Theoretical = pa;
    char buf[256];
    std::snprintf(buf, sizeof(buf), "x=%.3f m x_s=%.2f m p1=%.2f Pa (init %.1f) p2=%.3f Pa (analytic %.3f) p2/p1=%.4f (%d steps)",
                  xProp, xs, p1, p1Theoretical, p2, p2Expected, p2 / std::max(p1, 1e-30), nSteps);
    ck(rel(p1, p1Theoretical, 0.05) && rel(p2, p2Expected, 0.20), "nonlinear_second_harmonic", buf);

    // Linear control: with nonlinearity off, second harmonic must vanish.
    AcousticSolver sLin;
    sLin.configure(cfg);
    sLin.setUniformMedium(air);
    sLin.setNonlinear(false);
    for (int i = 0; i < nx; ++i) sLin.setPressureAt(i, 0, 0, pa * std::sin(k0 * (i + 0.5) * dx));
    for (int i = 0; i <= nx; ++i)
        sLin.setVxAt(i, 0, 0, pa / (air.densityKgM3 * c) * std::sin(k0 * (i * dx - c * dt * 0.5)));
    sLin.step(nSteps);
    std::complex<double> acc(0.0, 0.0);
    for (int i = 0; i < nx; ++i) {
        double ang = -2.0 * kAcousticPi * 30.0 * (double)i / (double)nx;
        acc += sLin.pressureField()[i] * std::complex<double>(std::cos(ang), std::sin(ang));
    }
    double p2Lin = 2.0 * std::abs(acc) / (double)nx;
    std::snprintf(buf, sizeof(buf), "linear control p2=%.4e Pa (nonlinear p2=%.3f Pa) ratio=%.2e", p2Lin, p2,
                  p2Lin / std::max(p2, 1e-30));
    ck(p2Lin < 0.02 * std::max(p2, 1e-12), "linear_control_no_harmonic", buf);
}

// =============================================================================================
// 12. Dipole (body-force) radiation, snapshot export and probes
// =============================================================================================
static void testDipoleSnapshotAndProbes() {
    std::printf("\n=== 12. Dipole body-force source, snapshot, probes ===\n");
    AcousticMedium air = acousticMediumAir(20.0, 0.0, 101325.0);
    AcousticGridConfig cfg;
    cfg.nx = 200; cfg.ny = 1; cfg.nz = 1; cfg.dx = 0.01;
    cfg.boundary = AcousticBoundary::Periodic; cfg.cfl = 0.5;
    AcousticSolver s;
    s.configure(cfg);
    s.setUniformMedium(air);
    double f0 = 1500.0, t0 = 3.5 / f0;
    double srcX = 1.0;
    double pLmax = 0.0, pRmax = 0.0, sumMax = 0.0;
    double vRmax = 0.0;
    for (int it = 0; it < 700; ++it) {
        double t = s.time();
        double q = (t - t0) * 2.0 * kAcousticPi * f0;
        double F = 1.0e-2 * (1.0 - 2.0 * q * q) * std::exp(-q * q); // x-directed point force [N]
        s.addBodyForce(AcousticVec3(srcX, 0.005, 0.005), AcousticVec3(F, 0.0, 0.0));
        s.step();
        double pL = s.probePressure(AcousticVec3(0.7, 0.005, 0.005));
        double pR = s.probePressure(AcousticVec3(1.3, 0.005, 0.005));
        pLmax = std::max(pLmax, std::fabs(pL));
        pRmax = std::max(pRmax, std::fabs(pR));
        sumMax = std::max(sumMax, std::fabs(pL + pR));
        AcousticVec3 v = s.probeVelocity(AcousticVec3(1.3, 0.005, 0.005));
        vRmax = std::max(vRmax, std::fabs(v.x));
    }
    double asym = sumMax / std::max(pLmax, 1e-30);
    char buf[256];
    std::snprintf(buf, sizeof(buf), "dipole |pL|max=%.4f Pa |pR|max=%.4f Pa antisym residual=%.2e", pLmax, pRmax, asym);
    ck(pLmax > 1e-4 && pRmax > 1e-4 && asym < 1e-6 && vRmax > 1e-6, "dipole_antisymmetry_and_radiation", buf);

    AcousticSnapshot snap = s.captureSnapshot();
    bool snapOk = snap.nx == cfg.nx && snap.ny == cfg.ny && snap.nz == cfg.nz &&
                  snap.pressurePa.size() == (size_t)cfg.nx &&
                  snap.velocityX.size() == (size_t)cfg.nx &&
                  snap.velocityY.size() == (size_t)cfg.nx &&
                  snap.velocityZ.size() == (size_t)cfg.nx &&
                  std::fabs((double)snap.pressurePa[17] - s.pressureAt(17, 0, 0)) <=
                      1e-6 * std::max(1.0, std::fabs(s.pressureAt(17, 0, 0))) &&
                  std::fabs(snap.timeS - s.time()) < 1e-12;
    std::snprintf(buf, sizeof(buf), "snapshot %dx%dx%d float fields, p[17]=%.5f Pa, t=%.4f ms", snap.nx, snap.ny,
                  snap.nz, (double)snap.pressurePa[17], snap.timeS * 1e3);
    ck(snapOk, "snapshot_export", buf);
    AcousticDiagnostics dg = s.diagnostics();
    std::snprintf(buf, sizeof(buf), "E=%.3e J max|p|=%.4f Pa rms=%.4f Pa Ekin/E=%.3f", dg.totalEnergyJ,
                  dg.maxAbsPressurePa, dg.rmsPressurePa, dg.kineticEnergyJ / std::max(dg.totalEnergyJ, 1e-30));
    ck(std::isfinite(dg.totalEnergyJ) && dg.totalEnergyJ > 0.0 && dg.rmsPressurePa > 0.0, "diagnostics_finite", buf);
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    testMediaAndInterfaces();
    testAttenuation();
    testUnderwaterAndBubbles();
    testDoppler();
    testWaveSpeedAndEnergy();
    testCpmlReflection();
    testInterfaceFdtd();
    testThermoviscousSolver();
    testMovingSourceDoppler();
    testPointSourceSpreading();
    testNonlinearSecondHarmonic();
    testDipoleSnapshotAndProbes();
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\n============================================\n");
    std::printf("acoustics_test: %d passed, %d failed  (%.2f s)\n", passes, fails, sec);
    return fails == 0 ? 0 : 1;
}
