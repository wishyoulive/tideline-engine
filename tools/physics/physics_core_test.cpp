#include "physics/universal.h"
#include <cstdio>
#include <cmath>
#include <string>
using namespace tl::phys;

int main() {
    int fails = 0;
    auto check = [&](bool ok, const char* name, const char* detail) {
        printf("[%s] %s | %s\n", ok ? "PASS" : "FAIL", name, detail);
        if (!ok) fails++;
    };
    int ec;
    const ElementRec* els = elementTable(ec);
    check(ec == 118, "element_table_118", "all 118 elements loaded");
    bool symsOK = true;
    for (int z = 1; z <= 118; z++) {
        int idx = elementIndexByZ(z);
        if (idx < 0 || !els[idx].symbol || !els[idx].name) symsOK = false;
    }
    check(symsOK, "all_Z_1_to_118_present", "symbols/names/Z contiguous");
    check(elementIndexBySymbol("Og") == 117 && std::string(els[117].name) == "Oganesson", "oganesson_present", "Z=118 Og");
    check(elementIndexBySymbol("Fe") == 25, "iron_index", "Z=26 Fe");

    int iSi = elementIndexBySymbol("Si"), iO = elementIndexBySymbol("O"), iH = elementIndexBySymbol("H");
    double mSi = els[iSi].molarMassKg, mO = els[iO].molarMassKg, mH = els[iH].molarMassKg;
    double wO2 = 2 * mO / (mSi + 2 * mO), wSi = 1 - wO2;
    SubstanceSpec sand = makeSubstance("sand", {{iSi, wSi}, {iO, wO2}}, 2650, 0.35);
    SubstanceSpec water = makeSubstance("water", {{iH, 2 * mH / (2 * mH + mO)}, {iO, mO / (2 * mH + mO)}}, 1000, 0.0, 0.072);
    SubstanceSpec rock = makeSubstance("granite", {{iSi, 0.7}, {iO, 0.3}}, 2700, 0.02);
    printf("[phys] sand: M=%.4f kg/mol-atoms ion=%.2f eV alpha=%.2f A3 sigma=%.3f nm eps=%.3e J Hamaker=%.3e J gamma=%.4f J/m2 strength=%.2e Pa\n",
           sand.molarMassKg, sand.ionizationEv, sand.polarizabilityA3, sand.ljSigma * 1e9, sand.ljEpsilon,
           sand.hamakerJ, sand.surfaceEnergyJm2, sand.cohesiveStrengthPa);
    printf("[phys] water: M=%.4f ion=%.2f alpha=%.2f Hamaker=%.3e gamma=%.4f\n",
           water.molarMassKg, water.ionizationEv, water.polarizabilityA3, water.hamakerJ, water.surfaceEnergyJm2);
    check(sand.molarMassKg > 0.018 && sand.molarMassKg < 0.022, "sand_mean_atom_molar_mass", "~0.020 kg/mol-atoms");
    check(sand.hamakerJ > 1e-22 && sand.hamakerJ < 1e-17, "derived_hamaker", "order J");
    check(sand.surfaceEnergyJm2 > 1e-4 && sand.surfaceEnergyJm2 < 10, "derived_surface_energy", "order J/m2");

    double r = 0.5 * 0.25e-3;
    double m = 4.0 / 3.0 * Constants::pi * r * r * r * 2650.0;
    check(std::fabs(m - 2.17e-8) / 2.17e-8 < 0.05, "grain_mass", "~2.17e-8 kg");
    double g = Constants::G * m * m / (0.001 * 0.001);
    printf("[phys] grain mutual gravity @1mm = %.3e N\n", g);
    double gSun = sunGravityAcceleration(Constants::au);
    double gEarth = earthGravityAcceleration(6.371e6);
    printf("[phys] sun g @1AU=%.3e m/s2  earth g @surface=%.3f m/s2\n", gSun, gEarth);
    check(std::fabs(gSun - 0.00593) / 0.00593 < 0.01, "sun_gravity_1au", "~0.00593 m/s2");
    check(std::fabs(gEarth - 9.82) / 9.82 < 0.02, "earth_gravity_surface", "~9.82 m/s2");

    double gapT = 1.0e-9;
    double A = sand.hamakerJ;
    double Fvdw = A * (r * r / (2 * r)) / (6 * gapT * gapT);
    double FgravGap = Constants::G * m * m / std::pow(2.0 * r + gapT, 2.0);
    printf("[phys] grain vdW @1nm gap = %.3e N (gravity @1nm = %.3e N, ratio=%.2e)\n", Fvdw, FgravGap, Fvdw / FgravGap);
    check(std::fabs(Fvdw) / std::max(FgravGap, 1e-99) > 1e10, "cohesion_dominates_gravity", "vdW/gravity > 1e10");

    MaterialRegistry reg;
    reg.add(sand);
    reg.add(water);
    reg.add(rock);
    int idSand = reg.find("sand");
    std::vector<Entity> ents;
    Entity a; a.id = 1; a.materialId = idSand; a.kind = EntityKind::SandGrain; a.radiusM = r; a.massKg = m; a.pos[0] = 0; a.liquidBridgeFraction = 0.5;
    Entity b = a; b.id = 2; b.pos[0] = 1e-3;
    Entity sun; sun.id = 3; sun.materialId = idSand; sun.kind = EntityKind::Star; sun.massKg = Constants::sunMass; sun.radiusM = 6.96e8; sun.pos[0] = Constants::au;
    Entity earth; earth.id = 4; earth.materialId = idSand; earth.kind = EntityKind::Planet; earth.massKg = Constants::earthMass; earth.radiusM = 6.371e6; earth.pos[1] = -6.371e6 - r;
    ents = {a, b, sun, earth};
    ForceConfig cfg;
    std::vector<ForceAccum> acc;
    accumulateSystem(ents, reg, cfg, acc);
    double mag;
    ForceType dom = acc[0].dominant(&mag);
    printf("[phys] grain0 accumulated: gravity=(%.2e,%.2e,%.2e) disp=%.2e cap=%.2e contact=%.2e dom=%d (%.2e N)\n",
           acc[0].gravity[0], acc[0].gravity[1], acc[0].gravity[2], acc[0].magnitudeOf(acc[0].dispersion),
           acc[0].magnitudeOf(acc[0].capillary), acc[0].magnitudeOf(acc[0].contact), (int)dom, mag);
    check(std::fabs(acc[0].gravity[1]) > 0, "sun_earth_gravity_accumulated", "vertical gravity force present");
    check(acc[0].magnitudeOf(acc[0].gravity) > 1e-7, "weight_dominated_by_earth", "grain weight ~m*g");

    Entity p = a, q = b;
    p.massKg = q.massKg = 0;
    p.chargeC = 1e-15;
    q.chargeC = -1e-15;
    ForceConfig cfg2;
    cfg2.gravity = false; cfg2.dispersion = false; cfg2.capillary = false; cfg2.contact = false;
    std::vector<Entity> e2 = {p, q};
    std::vector<ForceAccum> a2;
    accumulateSystem(e2, reg, cfg2, a2);
    double FE = Constants::kCoulomb * 1e-15 * 1e-15 / (1e-3 * 1e-3);
    check(std::fabs(std::fabs(a2[0].electrostatic[0]) - FE) / FE < 1e-9, "coulomb_pair", "F=kq1q2/r2 magnitude");

    const ElementRec& H = els[elementIndexBySymbol("H")];
    printf("[phys] H mass-defect proxy=%.3e J  BE/A H=%.3f Fe=%.3f U=%.3f MeV\n",
           nuclearMassDefectJ(H), semiEmpiricalBindingMeVPerNucleon(1, 1),
           semiEmpiricalBindingMeVPerNucleon(26, 56), semiEmpiricalBindingMeVPerNucleon(92, 238));
    check(semiEmpiricalBindingMeVPerNucleon(26, 56) > 8.5 && semiEmpiricalBindingMeVPerNucleon(26, 56) < 9.0, "iron_binding", "~8.8 MeV/nucleon");
    check(semiEmpiricalBindingMeVPerNucleon(92, 238) > 7.4 && semiEmpiricalBindingMeVPerNucleon(92, 238) < 7.8, "uranium_binding", "~7.6 MeV/nucleon");
    check(nuclearMassDefectJ(els[elementIndexBySymbol("Fe")]) > 0, "nuclear_binding", "Fe binding positive");
    check(radioactiveDecayRatePerSec(els[elementIndexBySymbol("U")]) > 0, "weak_decay_hook", "U-238 unstable decay hook");
    printf("[phys] kBT@300K=%.3e J  stefan flux 300K=%.1f W/m2\n", Constants::kB * 300, Constants::sigmaSB * std::pow(300.0, 4));
    printf("[phys] SUMMARY %d FAIL\n", fails);
    return fails ? 1 : 0;
}
