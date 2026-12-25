// =====================================================================================
// thermo_db_test.cpp — quantitative verification of the ThermoDatabase module
// =====================================================================================
// Build (zig 0.17 bundled clang, from c++_build; 0 warnings with -Wall -Wextra -Wpedantic):
//   zig c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -I src \
//       tools/physics/thermo_db_test.cpp src/physics/engine/thermo_db.cpp \
//       -o build/thermo_db_test.exe
// All reference values are NIST-JANAF / NIST Chemistry WebBook / NIST REFPROP /
// IAPWS / CRC values or analytic identities; each check prints an explicit number.
// =====================================================================================
#include "physics/engine/thermo_db.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

using namespace tl::phys::thermo_db;

static int gPass = 0;
static int gFail = 0;

static void report(bool ok, const char* name, const char* detail) {
    std::printf("[%s] %-44s %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (ok) ++gPass; else ++gFail;
}

static bool closeRel(double got, double ref, double tol) {
    if (!std::isfinite(got) || !std::isfinite(ref)) return false;
    return std::fabs(got - ref) <= tol * std::fabs(ref) + 1e-15;
}
static bool closeAbs(double got, double ref, double tol) {
    if (!std::isfinite(got)) return false;
    return std::fabs(got - ref) <= tol;
}
static void checkRel(const char* name, double got, double ref, double tol, const char* unit = "") {
    char buf[320];
    double err = (ref != 0.0) ? std::fabs(got - ref) / std::fabs(ref) : std::fabs(got);
    std::snprintf(buf, sizeof(buf), "got %.7g %s, ref %.7g %s, rel err %.3g (tol %.2g)",
                  got, unit, ref, unit, err, tol);
    report(closeRel(got, ref, tol), name, buf);
}
static void checkAbs(const char* name, double got, double ref, double tol, const char* unit = "") {
    char buf[320];
    std::snprintf(buf, sizeof(buf), "got %.7g %s, ref %.7g %s, abs err %.3g (tol %.2g)",
                  got, unit, ref, unit, std::fabs(got - ref), tol);
    report(closeAbs(got, ref, tol), name, buf);
}
static void checkTrue(bool ok, const char* name, const char* detail) {
    report(ok, name, detail);
}

struct Known298 {
    const char* name;
    double T;
    double hfkJ;     // standard enthalpy of formation [kJ/mol]
    double S;        // standard entropy [J/mol/K]
    double cp;       // heat capacity [J/mol/K]
    double tolHf;    // absolute tolerance [kJ/mol]
    double tolS;     // absolute tolerance [J/mol/K]
    double tolCp;    // absolute tolerance [J/mol/K]
    const char* source;
};

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    ThermoDatabase db;
    std::printf("=== ThermoDatabase verification (thermo_db_test) ===\n");
    auto S = [&](const char* n) { return db.findSpecies(n); };
    int iH2O = S("H2O"), iH2Ol = S("H2O(l)"), iH2Os = S("H2O(s)");
    int iCO = S("CO"), iCO2 = S("CO2"), iH2 = S("H2"), iO2 = S("O2"), iN2 = S("N2");
    int iCH4 = S("CH4"), iOH = S("OH"), iO = S("O"), iH = S("H");
    int iNO = S("NO"), iHO2 = S("HO2"), iH2O2 = S("H2O2");
    int iCaCO3 = S("CaCO3(calcite)"), iCaO = S("CaO(s)");

    // =================================================================================
    // 1. Database integrity
    // =================================================================================
    std::printf("\n--- 1. Database integrity ---\n");
    {
        char buf[200];
        std::snprintf(buf, sizeof(buf), "species=%d fluids=%d shomate=%d",
                      db.speciesCount(), db.fluidCount(), db.shomateCount());
        checkTrue(db.speciesCount() == 123 && db.fluidCount() == 23 && db.shomateCount() == 12,
                  "database_counts", buf);
    }
    int unbalanced = 0, badRanges = 0, nonPosCp = 0;
    int inRange298 = 0;
    double minCp = 1e300;
    const char* minCpName = "";
    for (int i = 0; i < db.speciesCount(); ++i) {
        const Species& s = db.species(i);
        if (!db.isElementBalanced(i, 1e-9)) ++unbalanced;
        if (s.nSegments < 1 || s.nSegments > kMaxNasaSegments) ++badRanges;
        for (int g = 0; g < s.nSegments; ++g) {
            if (!(s.seg[g].tMin < s.seg[g].tMax)) ++badRanges;
            if (g > 0 && std::fabs(s.seg[g].tMin - s.seg[g - 1].tMax) > 1e-6) ++badRanges;
            // Sample every polynomial segment inside its own fitted range: no temperature
            // is clamped into a foreign range.  Cp must be positive/finite, H/S finite.
            double a = s.seg[g].tMin, b = s.seg[g].tMax;
            for (double frac : {0.02, 0.25, 0.5, 0.75, 0.98}) {
                double T = a + frac * (b - a);
                double cp = db.cpMolar(i, T);
                if (!(cp > 0.0) || !std::isfinite(cp) ||
                    !std::isfinite(db.enthalpyMolar(i, T)) || !std::isfinite(db.entropyMolar(i, T))) {
                    ++nonPosCp;
                } else if (cp < minCp) {
                    minCp = cp;
                    minCpName = s.name.c_str();
                }
            }
        }
        if (db.temperatureInRange(i, 298.15, 2.5)) ++inRange298;
    }
    {
        char buf[260];
        std::snprintf(buf, sizeof(buf), "unbalanced=%d badRanges=%d nonPosCp=%d over %d species x5 samples/segment; min Cp=%.3f J/mol/K (%s)",
                      unbalanced, badRanges, nonPosCp, db.speciesCount(), minCp, minCpName);
        checkTrue(unbalanced == 0 && badRanges == 0 && nonPosCp == 0, "species_tables_valid_no_clamp", buf);
    }
    // 298.15 K coverage: every ambient phase must have a fitted low-T segment there, while
    // high-T polymorphs/liquids must be out of range (never used at 298 K).
    {
        const char* ambient[] = {"Fe(a)", "Al(cr)", "Na2CO3(I)", "CaCO3(calcite)", "CaO(s)", "C(gr)",
                                 "SiO2(lqz)", "H2O(l)", "NaCl(s)", "Fe2O3(s)", "Fe3O4(s)", "FeO(s)",
                                 "MgO(s)", "MgCO3(s)", "KCl(s)", "CaCl2(s)", "Ca(OH)2(s)", "NH4Cl(a)",
                                 "MgSO4(s)", "Cu(cr)", "Si(cr)"};
        int missing = 0;
        for (const char* nm : ambient) {
            int i = S(nm);
            if (i < 0 || !db.temperatureInRange(i, 298.15, 2.5)) ++missing;
        }
        const char* highT[] = {"Fe(c)", "Fe(d)", "Fe(l)", "Al(l)", "Na2CO3(II)", "Na2CO3(l)", "H2O(s)"};
        int wronglyInRange = 0;
        for (const char* nm : highT) {
            int i = S(nm);
            if (i >= 0 && db.temperatureInRange(i, 298.15, 2.5)) ++wronglyInRange;
        }
        char buf[260];
        std::snprintf(buf, sizeof(buf), "%d/%d species cover 298.15 K (2.5 K fit tolerance); ambient missing=%d, high-T wrongly in range=%d",
                      inRange298, db.speciesCount(), missing, wronglyInRange);
        checkTrue(missing == 0 && wronglyInRange == 0 && inRange298 >= 80, "species_298K_coverage", buf);
    }
    // Segment-to-segment continuity inside one species (fit boundaries, same phase).
    {
        double worstCp = 0.0, worstS = 0.0, worstH = 0.0;
        const char* wCpName = "";
        const char* wSName = "";
        const char* wHName = "";
        for (int i = 0; i < db.speciesCount(); ++i) {
            const Species& s = db.species(i);
            for (int g = 1; g < s.nSegments; ++g) {
                double T = s.seg[g].tMin;
                double cpl = db.cpMolar(i, T - 1e-6), cpr = db.cpMolar(i, T + 1e-6);
                double sl = db.entropyMolar(i, T - 1e-6), sr = db.entropyMolar(i, T + 1e-6);
                double hl = db.enthalpyMolar(i, T - 1e-6), hr = db.enthalpyMolar(i, T + 1e-6);
                double dc = std::fabs(cpr - cpl) / std::max(1.0, std::fabs(cpl));
                double ds = std::fabs(sr - sl) / std::max(1.0, std::fabs(sl));
                double dh = std::fabs(hr - hl);
                if (dc > worstCp) { worstCp = dc; wCpName = s.name.c_str(); }
                if (ds > worstS) { worstS = ds; wSName = s.name.c_str(); }
                if (dh > worstH) { worstH = dh; wHName = s.name.c_str(); }
            }
        }
        char buf[320];
        std::snprintf(buf, sizeof(buf), "max Cp rel jump=%.2e (%s), S rel=%.2e (%s), H jump=%.2f J/mol (%s)",
                      worstCp, wCpName, worstS, wSName, worstH, wHName);
        checkTrue(worstCp < 1e-2 && worstS < 1e-3 && worstH < 50.0, "species_segment_continuity", buf);
    }
    // Metadata and deterministic phase-qualified lookup policy.
    {
        int iCaOH = S("Ca(OH)2(s)");
        bool ok = iCaOH >= 0 && db.species(iCaOH).formula == "Ca(OH)2" &&
                  S("Ca(OH)2") == iCaOH && S("ca(oh)2") == iCaOH;
        char buf[220];
        std::snprintf(buf, sizeof(buf), "Ca(OH)2(s) formula='%s' (idx %d); alias Ca(OH)2 -> %d",
                      iCaOH >= 0 ? db.species(iCaOH).formula.c_str() : "?", iCaOH, S("Ca(OH)2"));
        checkTrue(ok, "metadata_caoh2_formula", buf);
    }
    {
        int iGluc = S("C6H12O6(s)");
        bool ok = S("sucrose") == -1 && S("glucose") == iGluc && iGluc >= 0;
        char buf[220];
        std::snprintf(buf, sizeof(buf), "findSpecies('sucrose')=%d (must be -1), 'glucose'=%d (C6H12O6(s)=%d)",
                      S("sucrose"), S("glucose"), iGluc);
        checkTrue(ok, "metadata_sucrose_alias_removed", buf);
    }
    {
        int g = S("NaCl"), s = S("NaCl(s)"), l = S("NaCl(l)");
        int gg = S("NaCl(g)"), salt = S("salt");
        bool ok = g >= 0 && s >= 0 && l >= 0 && g != s && s != l && g != l &&
                  db.species(g).phase == Phase::Gas && db.species(s).phase == Phase::Solid &&
                  db.species(l).phase == Phase::Liquid && gg == g && salt == s;
        char buf[260];
        std::snprintf(buf, sizeof(buf), "NaCl=%d(gas) NaCl(g)=%d NaCl(s)=%d(solid) NaCl(l)=%d(liquid); alias salt=%d",
                      g, gg, s, l, salt);
        checkTrue(ok, "lookup_nacl_phase_qualified", buf);
    }
    {
        int g = S("SiO2"), lq = S("SiO2(lqz)"), hq = S("SiO2(hqz)"), liq = S("SiO2(l)");
        int gg = S("SiO2(g)"), qz = S("quartz"), sil = S("silica"), aq = S("alpha-quartz"), bq = S("beta-quartz");
        bool ok = g >= 0 && lq >= 0 && hq >= 0 && liq >= 0 &&
                  g != lq && g != hq && g != liq && lq != hq && hq != liq &&
                  db.species(g).phase == Phase::Gas && db.species(lq).phase == Phase::Solid &&
                  db.species(hq).phase == Phase::Solid && db.species(liq).phase == Phase::Liquid &&
                  gg == g && qz == lq && sil == lq && aq == lq && bq == hq;
        char buf[280];
        std::snprintf(buf, sizeof(buf), "SiO2=%d(gas) SiO2(g)=%d quartz=%d SiO2(lqz)=%d SiO2(hqz)=%d SiO2(l)=%d",
                      g, gg, qz, lq, hq, liq);
        checkTrue(ok, "lookup_sio2_phase_qualified", buf);
    }
    // Thermodynamic derivative identities dH/dT = Cp, dG/dT = -S (NASA-7 polynomials).
    {
        const char* names[] = {"H2O", "CO2", "CH4", "CaCO3(calcite)", "H2O(l)", "C6H12O6(s)", "Fe(a)", "Al(cr)", "Na2CO3(II)"};
        const double Ts[] = {700.0, 800.0, 700.0, 800.0, 320.0, 330.0, 600.0, 600.0, 900.0};
        double worstH = 0.0, worstG = 0.0;
        for (int k = 0; k < 9; ++k) {
            int i = S(names[k]);
            double T = Ts[k], h = 1e-3;
            double dH = (db.enthalpyMolar(i, T + h) - db.enthalpyMolar(i, T - h)) / (2 * h);
            double dG = (db.gibbsMolar(i, T + h) - db.gibbsMolar(i, T - h)) / (2 * h);
            double cp = db.cpMolar(i, T);
            worstH = std::max(worstH, std::fabs(dH - cp) / cp);
            worstG = std::max(worstG, std::fabs(dG + db.entropyMolar(i, T)) / std::fabs(db.entropyMolar(i, T)));
        }
        char buf[200];
        std::snprintf(buf, sizeof(buf), "max |dH/dT-Cp|/Cp=%.2e, max |dG/dT+S|/S=%.2e", worstH, worstG);
        checkTrue(worstH < 1e-4 && worstG < 1e-4, "thermodynamic_identities", buf);
    }

    // =================================================================================
    // 2. NIST-JANAF Shomate vs NASA Glenn tables (298.15 K and 1000 K)
    // =================================================================================
    std::printf("\n--- 2. NIST Shomate (Chase 1998) vs NASA-7 cross-check ---\n");
    {
        struct Pair { const char* shomate; const char* nasa; };
        const Pair pairs[] = {
            {"H2", "H2"}, {"O2", "O2"}, {"N2", "N2"}, {"H2O(g)", "H2O"},
            {"CO", "CO"}, {"CO2", "CO2"}, {"CH4", "CH4"}, {"NH3", "NH3"}
        };
        double worstCp = 0.0, worstS = 0.0, worstH298 = 0.0, worstH1000 = 0.0;
        for (const Pair& p : pairs) {
            int si = S(p.nasa);
            std::printf("  %-6s  T       cp_NIST   cp_NASA    S_NIST    S_NASA    H_NIST[kJ] H_NASA[kJ]\n", p.shomate);
            for (double T : {298.15, 1000.0}) {
                double cpS = db.shomateCp(p.shomate, T), cpN = db.cpMolar(si, T);
                double sS = db.shomateEntropy(p.shomate, T), sN = db.entropyMolar(si, T);
                double hS = db.shomateEnthalpy(p.shomate, T) / 1000.0;
                double hN = db.enthalpyMolar(si, T) / 1000.0;
                std::printf("  %-6s  %6.2f  %8.3f  %8.3f  %8.3f  %8.3f  %9.3f  %9.3f\n",
                            p.shomate, T, cpS, cpN, sS, sN, hS, hN);
                double tolCp = (std::strcmp(p.shomate, "CH4") == 0 && T > 999.0) ? 0.030 : 0.010;
                if (!closeRel(cpN, cpS, tolCp)) { worstCp = std::max(worstCp, 1.0); }
                else worstCp = std::max(worstCp, std::fabs(cpN - cpS) / cpS);
                worstS = std::max(worstS, std::fabs(sN - sS) / sS);
                if (T < 300.0) worstH298 = std::max(worstH298, std::fabs(hN - hS));
                else worstH1000 = std::max(worstH1000, std::fabs(hN - hS));
            }
        }
        char buf[256];
        std::snprintf(buf, sizeof(buf), "max cp diff=%.3f%% (CH4@1000K 2.5%% documented), S diff=%.3f%%, H diff=%.3f/%.3f kJ/mol",
                      100 * worstCp, 100 * worstS, worstH298, worstH1000);
        checkTrue(worstCp < 0.030 && worstS < 0.005 && worstH298 < 0.35 && worstH1000 < 0.80,
                  "shomate_vs_nasa_agreement", buf);
        // Shomate internal consistency: dH/dT = Cp, dG/dT = -S.
        double worstH = 0.0, worstG = 0.0;
        for (const char* nm : {"CO2", "CH4", "H2O(g)", "N2"}) {
            double T = 800.0, h = 1e-3;
            double dH = (db.shomateEnthalpy(nm, T + h) - db.shomateEnthalpy(nm, T - h)) / (2 * h);
            double dG = (db.shomateGibbs(nm, T + h) - db.shomateGibbs(nm, T - h)) / (2 * h);
            double cp = db.shomateCp(nm, T);
            worstH = std::max(worstH, std::fabs(dH - cp) / cp);
            worstG = std::max(worstG, std::fabs(dG + db.shomateEntropy(nm, T)) / db.shomateEntropy(nm, T));
        }
        std::snprintf(buf, sizeof(buf), "max dH/dT err=%.2e, max dG/dT err=%.2e", worstH, worstG);
        checkTrue(worstH < 2e-3 && worstG < 2e-3, "shomate_derivative_identities", buf);
        // NIST Shomate absolute enthalpy at 298.15 matches the tabulated H (enthalpy of formation).
        struct HCheck { const char* name; double hf; };
        const HCheck hc[] = {{"H2", 0.0}, {"O2", 0.0}, {"N2", 0.0}, {"H2O(g)", -241.8264},
                             {"H2O(l)", -285.8304}, {"CO", -110.5271}, {"CO2", -393.5224},
                             {"CH4", -74.8731}, {"NH3", -45.8981}, {"NaCl(s)", -411.1203}};
        double maxdH = 0.0;
        for (const HCheck& h : hc)
            maxdH = std::max(maxdH, std::fabs(db.shomateEnthalpy(h.name, 298.15) / 1000.0 - h.hf));
        std::snprintf(buf, sizeof(buf), "max |H(298)-Hf(298)|=%.4f kJ/mol", maxdH);
        checkTrue(maxdH < 0.05, "shomate_298_enthalpy_reference", buf);
    }

    // =================================================================================
    // 3. Standard thermochemistry vs NIST-JANAF / CRC (298.15 K; ice at 273.15 K)
    // =================================================================================
    std::printf("\n--- 3. Formation enthalpy / entropy / cp vs NIST-JANAF values ---\n");
    {
        const Known298 known[] = {
            {"H2O", 298.15, -241.826, 188.84, 33.58, 0.10, 0.20, 0.10, "NIST-JANAF H2O(g)"},
            {"H2O(l)", 298.15, -285.830, 69.95, 75.38, 0.10, 0.20, 0.20, "NIST-JANAF H2O(l)"},
            {"H2O(s)", 273.15, -293.74, 41.09, 37.80, 0.30, 0.30, 0.50, "NIST-JANAF ice Ih"},
            {"CO2", 298.15, -393.51, 213.79, 37.13, 0.10, 0.20, 0.10, "NIST-JANAF CO2"},
            {"CO", 298.15, -110.53, 197.66, 29.14, 0.10, 0.20, 0.10, "NIST-JANAF CO"},
            {"CH4", 298.15, -74.873, 186.25, 35.69, 0.40, 0.20, 0.10, "NIST-JANAF CH4 (NASA-7 Hf=-74.60)"},
            {"NH3", 298.15, -45.90, 192.77, 35.65, 0.10, 0.20, 0.10, "NIST-JANAF NH3"},
            {"CH3OH", 298.15, -201.0, 239.9, 43.9, 0.20, 0.30, 0.30, "NIST CH3OH(g)"},
            {"C2H5OH", 298.15, -234.0, 282.7, 65.2, 1.20, 2.20, 0.50, "NIST C2H5OH(g) (NASA-7 S=280.6)"},
            {"C2H5OH(l)", 298.15, -276.0, 160.7, 112.4, 0.20, 0.50, 1.00, "NIST C2H5OH(l)"},
            {"C6H6", 298.15, 82.9, 269.2, 82.4, 0.20, 0.30, 0.60, "NIST C6H6(g)"},
            {"C6H6(l)", 298.15, 49.0, 173.3, 136.1, 0.20, 0.30, 0.30, "NIST C6H6(l)"},
            {"CaCO3(calcite)", 298.15, -1207.0, 92.9, 81.88, 1.00, 0.30, 2.00, "NIST-JANAF calcite (Cp=81.88; NASA fit 1.94% high)"},
            {"CaO(s)", 298.15, -635.09, 38.1, 42.0, 0.20, 0.30, 0.50, "NIST-JANAF CaO(s)"},
            {"SiO2(lqz)", 298.15, -910.9, 41.46, 44.59, 0.20, 0.30, 0.30, "NIST-JANAF alpha-quartz"},
            {"NaCl(s)", 298.15, -411.12, 72.11, 50.5, 0.15, 0.20, 0.30, "NIST-JANAF NaCl(s)"},
            {"C6H12O6(s)", 298.15, -1273.3, 212.1, 219.2, 0.20, 0.20, 0.20, "CRC/NIST glucose(s)"},
            {"Fe(a)", 298.15, 0.0, 27.32, 25.10, 0.05, 0.10, 0.10, "NIST-JANAF alpha-Fe (Chase 1998)"},
            {"Al(cr)", 298.15, 0.0, 28.30, 24.20, 0.05, 0.10, 0.10, "NIST-JANAF alpha-Al (Chase 1998)"},
            {"Al2O3(a)", 298.15, -1675.69, 50.92, 78.80, 0.50, 0.20, 0.50, "NIST-JANAF Al2O3 corundum"},
            {"MgCO3(s)", 298.15, -1111.69, 65.84, 76.22, 0.50, 0.20, 0.50, "NIST-JANAF MgCO3(s)"},
            {"MgO(s)", 298.15, -601.24, 26.95, 37.02, 0.50, 0.15, 0.30, "NIST-JANAF MgO(s) (Chase 1998)"},
            {"Na2CO3(I)", 298.15, -1130.77, 138.79, 111.00, 0.50, 0.20, 0.50, "NIST-JANAF Na2CO3(I)"},
            {"Fe2O3(s)", 298.15, -825.50, 87.33, 103.78, 0.50, 0.20, 1.00, "NIST-JANAF hematite Fe2O3"},
            {"Fe3O4(s)", 298.15, -1120.89, 145.25, 147.22, 1.50, 1.00, 2.00, "NIST-JANAF magnetite Fe3O4 (Shomate 298 K)"},
            {"FeO(s)", 298.15, -272.04, 60.75, 49.93, 0.30, 0.15, 0.30, "NIST-JANAF FeO(s)"},
            {"KCl(s)", 298.15, -436.68, 82.56, 51.29, 0.20, 0.15, 0.30, "NIST-JANAF KCl(s)"},
            {"CaCl2(s)", 298.15, -795.80, 104.62, 72.91, 0.20, 0.20, 0.30, "NIST-JANAF CaCl2(s)"},
            {"Ca(OH)2(s)", 298.15, -986.09, 83.36, 87.48, 0.20, 0.15, 0.30, "NIST-JANAF Ca(OH)2(s)"},
            {"NH4Cl(a)", 298.15, -314.55, 94.85, 86.48, 0.20, 0.20, 0.40, "NIST-JANAF NH4Cl(a)"},
            {"MgSO4(s)", 298.15, -1261.79, 91.46, 96.38, 0.20, 0.20, 0.40, "NIST-JANAF MgSO4(s) (Chase 1998)"}
        };
        int badHf = 0, badS = 0, badCp = 0;
        for (const Known298& k : known) {
            int i = S(k.name);
            double hf = db.enthalpyMolar(i, k.T) / 1000.0;
            double s = db.entropyMolar(i, k.T);
            double cp = db.cpMolar(i, k.T);
            bool ok = closeAbs(hf, k.hfkJ, k.tolHf) && closeAbs(s, k.S, k.tolS) && closeAbs(cp, k.cp, k.tolCp);
            if (!closeAbs(hf, k.hfkJ, k.tolHf)) ++badHf;
            if (!closeAbs(s, k.S, k.tolS)) ++badS;
            if (!closeAbs(cp, k.cp, k.tolCp)) ++badCp;
            char buf[320];
            std::snprintf(buf, sizeof(buf), "Hf=%9.3f kJ/mol S=%7.2f Cp=%6.2f  [ref %9.3f, %6.2f, %6.2f]  %s",
                          hf, s, cp, k.hfkJ, k.S, k.cp, k.source);
            report(ok, k.name, buf);
        }
        char buf[200];
        std::snprintf(buf, sizeof(buf), "mismatches Hf=%d S=%d Cp=%d over %d species",
                      badHf, badS, badCp, (int)(sizeof(known) / sizeof(known[0])));
        checkTrue(badHf == 0 && badS == 0 && badCp == 0, "nist_janaf_298_table", buf);
    }
    // Low-temperature metal cp / enthalpy-increment / entropy checks at 500 K against
    // NIST-JANAF Shomate (Chase 1998) -- confirms alpha phases, not extrapolated high-T fits.
    {
        int iFea = S("Fe(a)"), iAlc = S("Al(cr)");
        double feCp = db.cpMolar(iFea, 500.0), feH = (db.enthalpyMolar(iFea, 500.0) - db.enthalpyMolar(iFea, 298.15)) / 1000.0;
        double feS = db.entropyMolar(iFea, 500.0);
        bool ok = closeRel(feCp, 29.6793, 0.025) && closeAbs(feH, 5.5266, 0.12) && closeRel(feS, 41.3764, 0.01);
        char buf[300];
        std::snprintf(buf, sizeof(buf), "Fe(a) 500K: Cp=%.4f (NIST 29.679), dH=%.4f kJ (NIST 5.527), S=%.4f (NIST 41.376)",
                      feCp, feH, feS);
        report(ok, "fe_alpha_lowT_500K", buf);
        double alCp = db.cpMolar(iAlc, 500.0), alH = (db.enthalpyMolar(iAlc, 500.0) - db.enthalpyMolar(iAlc, 298.15)) / 1000.0;
        double alS = db.entropyMolar(iAlc, 500.0);
        ok = closeRel(alCp, 26.8408, 0.015) && closeAbs(alH, 5.1855, 0.06) && closeRel(alS, 41.5000, 0.005);
        std::snprintf(buf, sizeof(buf), "Al(cr) 500K: Cp=%.4f (NIST 26.841), dH=%.4f kJ (NIST 5.186), S=%.4f (NIST 41.500)",
                      alCp, alH, alS);
        report(ok, "al_cr_lowT_500K", buf);
    }
    // Heats of combustion derived from formation enthalpies.
    {
        int iC2H5OH = S("C2H5OH(l)"), iC6H6l = S("C6H6(l)"), iGluc = S("C6H12O6(s)");
        double dHch4 = db.reactionDeltaH({{iCH4, 1}, {iO2, 2}}, {{iCO2, 1}, {iH2Ol, 2}}, 298.15);
        double dHeth = db.reactionDeltaH({{iC2H5OH, 1}, {iO2, 3}}, {{iCO2, 2}, {iH2Ol, 3}}, 298.15);
        double dHbenz = db.reactionDeltaH({{iC6H6l, 1}, {iO2, 7.5}}, {{iCO2, 6}, {iH2Ol, 3}}, 298.15);
        double dHglu = db.reactionDeltaH({{iGluc, 1}, {iO2, 6}}, {{iCO2, 6}, {iH2Ol, 6}}, 298.15);
        char buf[256];
        std::snprintf(buf, sizeof(buf), "CH4 %.1f (lit -890.3), EtOH %.1f (-1367.6), benzene %.1f (-3267.6), glucose %.1f (-2803..-2805) kJ/mol",
                      dHch4 / 1000, dHeth / 1000, dHbenz / 1000, dHglu / 1000);
        bool ok = closeRel(dHch4 / 1000, -890.3, 0.002) && closeRel(dHeth / 1000, -1367.6, 0.01) &&
                  closeRel(dHbenz / 1000, -3267.6, 0.01) && closeRel(dHglu / 1000, -2803.0, 0.01);
        report(ok, "heats_of_combustion_298K", buf);
    }

    // =================================================================================
    // 4. Phase equilibrium: water IAPWS, CO2, Antoine, Clapeyron, ice melting
    // =================================================================================
    std::printf("\n--- 4. Phase-equilibrium curves and Clapeyron relations ---\n");
    {
        checkRel("water_psat_triple", ThermoDatabase::waterSaturationPressure(273.16), 611.657, 0.001, "Pa");
        checkRel("water_psat_25C", ThermoDatabase::waterSaturationPressure(298.15), 3169.82, 0.001, "Pa");
        checkRel("water_psat_100C", ThermoDatabase::waterSaturationPressure(373.15), 101417.99, 0.001, "Pa");
        checkAbs("water_Tb_1atm", ThermoDatabase::waterSaturationTemperature(kAtmP), 373.124, 0.01, "K");
        checkAbs("water_Tb_1bar", ThermoDatabase::waterSaturationTemperature(kStdP), 372.756, 0.05, "K");
        checkRel("water_psat_473K", ThermoDatabase::waterSaturationPressure(473.15), 1.55494e6, 0.002, "Pa");

        // Gibbs-based vapor pressure from NASA-7 data (independent of IAPWS).
        checkRel("water_gibbs_psat_298", db.vaporPressureFromGibbs(iH2O, iH2Ol, 298.15), 3169.82, 0.005, "Pa");
        checkRel("water_gibbs_psat_373", db.vaporPressureFromGibbs(iH2O, iH2Ol, 373.15), 101418.0, 0.03, "Pa");
        checkAbs("water_gibbs_Tb_1atm", db.boilingPointFromGibbs(iH2O, iH2Ol, kAtmP), 373.124, 0.6, "K");

        // Clapeyron dP/dT = dH/(T dV) using NASA enthalpy and PR vapor volume,
        // compared with the numerical derivative of the IAPWS saturation equation.
        double T = 373.15, h = 0.001;
        double dPdT_num = (ThermoDatabase::waterSaturationPressure(T + h) - ThermoDatabase::waterSaturationPressure(T - h)) / (2 * h);
        double dPdT_clap = db.clapeyronSlopeVaporization(iH2O, iH2Ol, T, kAtmP);
        checkRel("water_clapeyron_slope_100C", dPdT_clap, dPdT_num, 0.01, "Pa/K");
        double dHvap = db.phaseTransitionEnthalpy(iH2Ol, iH2O, T);
        {
            char buf[220];
            std::snprintf(buf, sizeof(buf), "dHvap=%.1f J/mol (steam table 40657), dP/dT=%.1f Pa/K (IAPWS %.1f)", dHvap, dPdT_clap, dPdT_num);
            checkTrue(closeRel(dHvap, 40657.0, 0.006), "water_dHvap_at_Tb", buf);
        }
        // Clapeyron slope vs numerical derivative of the NASA Gibbs vapor pressure at 350 K.
        double p350 = db.vaporPressureFromGibbs(iH2O, iH2Ol, 350.0);
        double p350b = db.vaporPressureFromGibbs(iH2O, iH2Ol, 350.02);
        double num350 = (p350b - p350) / 0.02;
        checkRel("water_clapeyron_vs_gibbs_350K", db.clapeyronSlopeVaporization(iH2O, iH2Ol, 350.0, p350), num350, 0.02, "Pa/K");

        // Ice fusion: dHfus, dSfus, Clapeyron slope, melting curve at pressure.
        double dHfus = db.phaseTransitionEnthalpy(iH2Os, iH2Ol, 273.15);
        double dSfus = db.entropyMolar(iH2Ol, 273.15) - db.entropyMolar(iH2Os, 273.15);
        checkRel("ice_dHfus_273K", dHfus, 6007.0, 0.005, "J/mol");
        checkAbs("ice_dSfus_273K", dSfus, 22.00, 0.25, "J/mol/K");
        int fw = db.findFluid("H2O");
        double slopeFusion = db.clapeyronSlopeFusion(fw); // dP/dT [Pa/K]
        checkRel("ice_fusion_clapeyron_dPdT", slopeFusion / 1e6, -13.5, 0.01, "MPa/K");
        checkAbs("ice_melting_T_1MPa", db.meltingTemperatureAtPressure(fw, 1.0e6), 273.086, 0.02, "K");
        checkAbs("ice_melting_T_10MPa", db.meltingTemperatureAtPressure(fw, 10.0e6), 272.402, 0.06, "K");
        // Linear thermal-expansion model: 0.2% of 100 MPa depression (IAPWS ice-Ih melting curve 264.209 K).
        checkAbs("ice_melting_T_100MPa", db.meltingTemperatureAtPressure(fw, 100.0e6), 264.209, 0.8, "K");

        // CO2: Span-Wagner ancillary and sublimation branch.
        checkRel("co2_psat_triple", ThermoDatabase::co2SaturationPressure(216.592), 517950.0, 0.002, "Pa");
        checkRel("co2_psat_273K", ThermoDatabase::co2SaturationPressure(273.15), 3.48503e6, 0.001, "Pa");
        checkRel("co2_psat_250K", ThermoDatabase::co2SaturationPressure(250.0), 1.78503e6, 0.001, "Pa");
        int fco2 = db.findFluid("CO2");
        checkAbs("co2_sublimation_Tb_1atm", db.saturationTemperature(fco2, kAtmP), 194.685, 0.15, "K");
        checkAbs("co2_psat_T_at_3.485MPa", db.saturationTemperature(fco2, 3.485e6), 273.15, 0.05, "K");

        // Antoine boiling points of molecular fluids vs NIST normal boiling points.
        struct TbCheck { const char* fluid; double Tb; };
        const TbCheck tb[] = {{"C2H5OH", 351.44}, {"C6H6", 353.25}, {"CH3OH", 337.85},
                              {"NH3", 239.82}, {"C3H8", 231.04}, {"C4H10", 272.66},
                              {"C8H18", 398.77}};
        double worstTb = 0.0;
        for (const TbCheck& c : tb) {
            int fi = db.findFluid(c.fluid);
            double got = db.saturationTemperature(fi, kAtmP);
            worstTb = std::max(worstTb, std::fabs(got - c.Tb));
        }
        {
            char buf[200];
            std::snprintf(buf, sizeof(buf), "max |Tb_Antoine - Tb_NIST| = %.3f K over 7 fluids", worstTb);
            checkTrue(worstTb < 0.5, "antoine_normal_boiling_points", buf);
        }
        int feth = db.findFluid("C2H5OH"), fbenz = db.findFluid("C6H6"), fmeth = db.findFluid("CH3OH");
        checkRel("ethanol_psat_298K", db.saturationPressure(feth, 298.15), 7869.0, 0.01, "Pa");
        checkRel("benzene_psat_298K", db.saturationPressure(fbenz, 298.15), 12676.0, 0.01, "Pa");
        checkRel("methanol_psat_298K", db.saturationPressure(fmeth, 298.15), 16938.0, 0.01, "Pa");

        // Vaporization enthalpies from liquid/gas formation data at the normal boiling point.
        int fC2H5OHl = S("C2H5OH(l)"), fC2H5OHg = S("C2H5OH"), fC6H6l = S("C6H6(l)"), fC6H6g = S("C6H6");
        checkRel("ethanol_dHvap_at_Tb", db.phaseTransitionEnthalpy(fC2H5OHl, fC2H5OHg, 351.44), 38560.0, 0.02, "J/mol");
        checkRel("benzene_dHvap_at_Tb", db.phaseTransitionEnthalpy(fC6H6l, fC6H6g, 353.25), 30720.0, 0.015, "J/mol");
        // Solid-state reference transitions from NASA/JANAF phase fits.
        checkRel("sio2_alpha_beta_dH_847K", db.phaseTransitionEnthalpy(S("SiO2(lqz)"), S("SiO2(hqz)"), 847.0), 728.0, 0.02, "J/mol");
        checkRel("sio2_fusion_dH_1696K", db.phaseTransitionEnthalpy(S("SiO2(hqz)"), S("SiO2(l)"), 1696.0), 7699.0, 0.02, "J/mol");
        checkRel("nacl_fusion_dH_1073K", db.phaseTransitionEnthalpy(S("NaCl(s)"), S("NaCl(l)"), 1073.8), 28159.0, 0.02, "J/mol");
        checkAbs("nacl_fusion_dG_zero", db.reactionDeltaG({{S("NaCl(s)"), 1}}, {{S("NaCl(l)"), 1}}, 1073.8), 0.0, 50.0, "J/mol");
        int fna = db.findFluid("NaCl"), fsi = db.findFluid("SiO2");
        checkAbs("nacl_melting_T_1atm", db.meltingTemperatureAtPressure(fna, kAtmP), 1073.8, 0.5, "K");
        checkAbs("sio2_melting_T_1atm", db.meltingTemperatureAtPressure(fsi, kAtmP), 1696.0, 1.0, "K");
    }

    // =================================================================================
    // 4b. Low-temperature condensed metal phases, alpha-gamma transitions, Na2CO3(II)
    // =================================================================================
    std::printf("\n--- 4b. Low-T metal phases, Fe/Al transitions, Na2CO3(II) ---\n");
    {
        int iFea = S("Fe(a)"), iFec = S("Fe(c)"), iFed = S("Fe(d)"), iFel = S("Fe(l)");
        int iAlc = S("Al(cr)"), iAll = S("Al(l)");
        int iNa1 = S("Na2CO3(I)"), iNa2 = S("Na2CO3(II)"), iNal = S("Na2CO3(l)");
        bool rangesOk = iFea >= 0 && iFec >= 0 && iFed >= 0 && iFel >= 0 && iAlc >= 0 && iAll >= 0 &&
                        iNa1 >= 0 && iNa2 >= 0 && iNal >= 0 &&
                        db.species(iFea).nSegments == 3 && db.species(iNa2).nSegments == 2 &&
                        db.temperatureInRange(iFea, 298.15) && !db.temperatureInRange(iFec, 298.15) &&
                        db.temperatureInRange(iFea, 1184.0) && db.temperatureInRange(iFec, 1184.0) &&
                        db.temperatureInRange(iAlc, 298.15) && !db.temperatureInRange(iAll, 298.15) &&
                        db.temperatureInRange(iAlc, 933.61) && db.temperatureInRange(iAll, 933.61) &&
                        !db.temperatureInRange(iNa1, 900.0) && db.temperatureInRange(iNa2, 900.0) &&
                        !db.temperatureInRange(iNal, 900.0);
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "Fe(a) segs=%d [%.0f,%.0f], Fe(c) [%.0f,%.0f], Al(cr) [%.0f,%.0f], Na2CO3(II) segs=%d; range guards=%d",
                          db.species(iFea).nSegments, db.species(iFea).seg[0].tMin, db.species(iFea).seg[2].tMax,
                          db.species(iFec).seg[0].tMin, db.species(iFec).seg[0].tMax,
                          db.species(iAlc).seg[0].tMin, db.species(iAlc).seg[0].tMax,
                          db.species(iNa2).nSegments, (int)rangesOk);
            checkTrue(rangesOk, "metal_phase_ranges_and_guards", buf);
        }
        // Fe alpha(bcc) -> gamma(fcc) at 1184 K: latent heat ~0.9 kJ/mol, dG = 0.
        {
            double T = 1184.0;
            double dH = db.phaseTransitionEnthalpy(iFea, iFec, T);
            double dS = db.entropyMolar(iFec, T) - db.entropyMolar(iFea, T);
            double dG = db.gibbsMolar(iFec, T, kStdP) - db.gibbsMolar(iFea, T, kStdP);
            bool ok = closeAbs(dH, 900.0, 20.0) && closeAbs(dS, 0.760, 0.02) && closeAbs(dG, 0.0, 2.0) &&
                      closeRel(dH, T * dS, 1e-3);
            char buf[280];
            std::snprintf(buf, sizeof(buf), "Fe(a)->Fe(c) 1184K: dH=%.2f J/mol (ref ~900), dS=%.5f J/mol/K, T*dS=%.2f, dG=%.3f J/mol",
                          dH, dS, T * dS, dG);
            checkTrue(ok, "fe_alpha_gamma_transition_1184K", buf);
        }
        {
            double T = 1665.0;
            double dH = db.phaseTransitionEnthalpy(iFec, iFed, T);
            double dG = db.gibbsMolar(iFed, T, kStdP) - db.gibbsMolar(iFec, T, kStdP);
            bool ok = closeAbs(dH, 837.0, 25.0) && closeAbs(dG, 0.0, 2.0);
            char buf[240];
            std::snprintf(buf, sizeof(buf), "Fe(c)->Fe(d) 1665K: dH=%.2f J/mol (ref ~837), dG=%.3f J/mol", dH, dG);
            checkTrue(ok, "fe_gamma_delta_transition_1665K", buf);
        }
        {
            double T = 1809.0;
            double dH = db.phaseTransitionEnthalpy(iFed, iFel, T);
            double dG = db.gibbsMolar(iFel, T, kStdP) - db.gibbsMolar(iFed, T, kStdP);
            bool ok = closeRel(dH, 13810.0, 0.01) && closeAbs(dG, 0.0, 2.0);
            char buf[240];
            std::snprintf(buf, sizeof(buf), "Fe(d)->Fe(l) 1809K: dHfus=%.2f J/mol (ref 13.81 kJ/mol), dG=%.3f J/mol", dH, dG);
            checkTrue(ok, "fe_delta_fusion_1809K", buf);
        }
        {
            double T = 933.61;
            double dH = db.phaseTransitionEnthalpy(iAlc, iAll, T);
            double dG = db.gibbsMolar(iAll, T, kStdP) - db.gibbsMolar(iAlc, T, kStdP);
            bool ok = closeRel(dH, 10710.0, 0.01) && closeAbs(dG, 0.0, 2.0);
            char buf[240];
            std::snprintf(buf, sizeof(buf), "Al(cr)->Al(l) 933.61K: dHfus=%.2f J/mol (ref 10.71 kJ/mol), dG=%.3f J/mol", dH, dG);
            checkTrue(ok, "al_cr_fusion_933K", buf);
        }
        // Na2CO3: I(300-723.15) -> II(723.15-1123.15) -> liquid(1123.15-5000); no 723-1123 gap.
        {
            double T1 = 723.15, T2 = 1123.15;
            double dH1 = db.phaseTransitionEnthalpy(iNa1, iNa2, T1);
            double dG1 = db.gibbsMolar(iNa2, T1, kStdP) - db.gibbsMolar(iNa1, T1, kStdP);
            double dH2 = db.phaseTransitionEnthalpy(iNa2, iNal, T2);
            double dG2 = db.gibbsMolar(iNal, T2, kStdP) - db.gibbsMolar(iNa2, T2, kStdP);
            bool ok = closeAbs(dH1, 690.0, 30.0) && closeAbs(dH2, 29665.0, 200.0) &&
                      closeAbs(dG1, 0.0, 2.0) && closeAbs(dG2, 0.0, 2.0);
            char buf[300];
            std::snprintf(buf, sizeof(buf), "I->II 723.15K dH=%.2f J (dG=%.3f); II->liquid 1123.15K dHfus=%.2f J (dG=%.3f)",
                          dH1, dG1, dH2, dG2);
            checkTrue(ok, "na2co3_polymorph_transitions", buf);
        }
        {
            double cp900 = db.cpMolar(iNa2, 900.0);
            double cp1000 = db.cpMolar(iNa2, 1000.0);
            checkRel("na2co3_ii_900K_cp", cp900, 166.239, 0.005, "J/mol/K");
            char buf[220];
            std::snprintf(buf, sizeof(buf), "Na2CO3(II): Cp(900K)=%.3f (NIST-JANAF Shomate 166.239), Cp(1000K)=%.2f; old extrapolated 233.5 eliminated",
                          cp900, cp1000);
            report(closeAbs(cp1000, 179.21, 1.0), "na2co3_ii_1000K_cp", buf);
        }
        // Textbook iron-oxide reduction with the alpha phase at 298.15 K.
        {
            double dH = db.reactionDeltaH({{S("Fe2O3(s)"), 1.0}, {S("CO"), 3.0}},
                                          {{S("Fe(a)"), 2.0}, {S("CO2"), 3.0}}, 298.15);
            bool ok = closeAbs(dH / 1000.0, -24.8, 1.5);
            char buf[260];
            std::snprintf(buf, sizeof(buf), "Fe2O3+3CO->2Fe(a)+3CO2 dH(298)=%.3f kJ/mol (accepted ~-24.8; NIST-JANAF 4th ed. species -23.5)",
                          dH / 1000.0);
            checkTrue(ok, "fe2o3_co_reduction_298K", buf);
        }
    }

    // =================================================================================
    // 5. Peng-Robinson real-gas EOS
    // =================================================================================
    std::printf("\n--- 5. Peng-Robinson EOS ---\n");
    {
        int fw = db.findFluid("H2O"), fco2 = db.findFluid("CO2"), fch4 = db.findFluid("CH4"), fn2 = db.findFluid("N2");
        // Critical compressibility factor of the PR EOS (analytic 0.307401).
        for (int fi : {fw, fco2, fch4, fn2}) {
            const Fluid& f = db.fluid(fi);
            double zc = db.prCompressibility(fi, f.Tc, f.Pc);
            char buf[220], nm[80];
            std::snprintf(nm, sizeof(nm), "pr_critical_Z_%s", f.name.c_str());
            std::snprintf(buf, sizeof(buf), "Z(Tc,Pc)=%.6f (analytic PR Zc=0.307401), actual fluid Zc=%.4f",
                          zc, f.Pc * f.Vc / (kR * f.Tc));
            checkAbs(nm, zc, 0.307401, 5e-4);
        }
        // Ideal-gas limit at 1 Pa.
        double zlow = db.prCompressibility(fco2, 300.0, 1.0);
        double vlow = db.prMolarVolume(fco2, 300.0, 1.0);
        checkAbs("pr_ideal_limit_Z_1Pa", zlow, 1.0, 1e-6);
        checkRel("pr_ideal_limit_volume", vlow, kR * 300.0 / 1.0, 1e-6);

        // NIST REFPROP reference densities:
        //   CO2 300 K 2.5005 MPa: 50.9476 kg/m3 ; CO2 300 K 5 MPa: 128.398 kg/m3
        //   CH4 300 K 10.5 MPa: 79.3882 kg/m3 ; N2 300 K 10 MPa: 111.725 kg/m3
        double rhoCO2 = db.prDensity(fco2, 300.0, 2.5005e6);
        double rhoCO2b = db.prDensity(fco2, 300.0, 5.0e6);
        double rhoCH4 = db.prDensity(fch4, 300.0, 10.5e6);
        double rhoN2 = db.prDensity(fn2, 300.0, 10.0e6);
        {
            char buf[320];
            std::snprintf(buf, sizeof(buf), "CO2 2.5MPa: %.2f vs NIST 50.948 kg/m3 (%.2f%%); 5MPa: %.2f vs 128.398 (%.2f%%)",
                          rhoCO2, 100 * (rhoCO2 - 50.9476) / 50.9476, rhoCO2b, 100 * (rhoCO2b - 128.398) / 128.398);
            checkTrue(closeRel(rhoCO2, 50.9476, 0.02) && closeRel(rhoCO2b, 128.398, 0.03), "pr_CO2_density_REFPROP", buf);
        }
        checkRel("pr_CH4_density_REFPROP", rhoCH4, 79.3882, 0.03, "kg/m3");
        checkRel("pr_N2_density_REFPROP", rhoN2, 111.725, 0.025, "kg/m3");

        // Residual enthalpy: NIST isothermal enthalpy difference between 0.001 MPa and 2.5005 MPa
        // at 300 K is 21.2414 - 22.3717 = -1.1303 kJ/mol.
        double z = db.prCompressibility(fco2, 300.0, 2.5005e6);
        double hres = db.prResidualEnthalpy(fco2, 300.0, 2.5005e6, z);
        double sres = db.prResidualEntropy(fco2, 300.0, 2.5005e6, z);
        double phi = db.prFugacityCoefficient(fco2, 300.0, 2.5005e6, z);
        {
            char buf[260];
            std::snprintf(buf, sizeof(buf), "PR H^R=%.1f J/mol vs NIST -1130.3 J/mol (%.2f%%); Z=%.5f, phi=%.5f",
                          hres, 100 * (hres + 1130.3) / 1130.3, z, phi);
            checkTrue(closeAbs(hres, -1130.3, 0.03 * 1130.3), "pr_CO2_residual_enthalpy", buf);
        }
        // Departure-function thermodynamic consistency: G^R = H^R - T S^R = RT ln(phi);
        // H^R = -R T^2 d ln(phi)/dT |_P ; dG^R/dT |_P = -S^R.
        double GR = hres - 300.0 * sres;
        checkAbs("pr_GR_equals_RTlnphi", GR, kR * 300.0 * std::log(phi), 1e-3, "J/mol");
        {
            double dT = 1e-3;
            double zp = db.prCompressibility(fco2, 300.0 + dT, 2.5005e6);
            double zm = db.prCompressibility(fco2, 300.0 - dT, 2.5005e6);
            double lpp = std::log(db.prFugacityCoefficient(fco2, 300.0 + dT, 2.5005e6, zp));
            double lpm = std::log(db.prFugacityCoefficient(fco2, 300.0 - dT, 2.5005e6, zm));
            double hFD = -kR * 300.0 * 300.0 * (lpp - lpm) / (2 * dT);
            double GRp = db.prResidualEnthalpy(fco2, 300.0 + dT, 2.5005e6, zp) - (300.0 + dT) * db.prResidualEntropy(fco2, 300.0 + dT, 2.5005e6, zp);
            double GRm = db.prResidualEnthalpy(fco2, 300.0 - dT, 2.5005e6, zm) - (300.0 - dT) * db.prResidualEntropy(fco2, 300.0 - dT, 2.5005e6, zm);
            double sFD = -(GRp - GRm) / (2 * dT);
            char buf[260];
            std::snprintf(buf, sizeof(buf), "H^R finite-diff %.2f vs %.2f J/mol; S^R finite-diff %.4f vs %.4f J/mol/K",
                          hFD, hres, sFD, sres);
            checkTrue(closeRel(hFD, hres, 1e-3) && closeRel(sFD, sres, 1e-3), "pr_departure_consistency", buf);
        }
        // PR vapor-liquid saturation by fugacity equality vs real vapor-pressure curves.
        double psatCO2 = db.prSaturationPressure(fco2, 273.15);
        double psatCO2b = db.prSaturationPressure(fco2, 250.0);
        checkRel("pr_CO2_psat_273K", psatCO2, ThermoDatabase::co2SaturationPressure(273.15), 0.01, "Pa");
        checkRel("pr_CO2_psat_250K", psatCO2b, ThermoDatabase::co2SaturationPressure(250.0), 0.015, "Pa");
        double psatCH4 = db.prSaturationPressure(fch4, 150.0);
        checkRel("pr_CH4_psat_150K", psatCH4, 1.040e6, 0.015, "Pa");
        double psatCH4b = db.prSaturationPressure(fch4, 111.667);
        checkRel("pr_CH4_psat_at_Tb", psatCH4b, kAtmP, 0.015, "Pa");
        checkAbs("pr_CH4_Tsat_1atm", db.prSaturationTemperature(fch4, kAtmP), 111.667, 0.5, "K");
        // Three roots at subcritical conditions (liquid root, unstable root, vapor root).
        double roots[3];
        int nr = db.prCompressibilityRoots(fco2, 273.15, 3.48e6, roots);
        {
            char buf[220];
            std::snprintf(buf, sizeof(buf), "roots Z = %.5f, %.5f, %.5f (n=%d); liquid rho=%.1f kg/m3",
                          roots[0], roots[1], roots[2], nr, db.prDensity(fco2, 273.15, 3.48e6, Phase::Liquid));
            checkTrue(nr == 3 && roots[0] < roots[1] && roots[1] < roots[2], "pr_three_roots_subcritical", buf);
        }
        // Water: PR is a non-associating EOS; document the known limitation quantitatively.
        double psatW = db.prSaturationPressure(fw, 373.15);
        double rhoSteam = db.prDensity(fw, 373.15, kAtmP);
        {
            char buf[260];
            double err = (psatW - ThermoDatabase::waterSaturationPressure(373.15)) / ThermoDatabase::waterSaturationPressure(373.15);
            std::snprintf(buf, sizeof(buf), "PR water Psat(373.15)=%.2f kPa vs IAPWS 101.42 kPa (%.2f%%, known PR limitation); steam rho=%.4f vs 0.5977 kg/m3",
                          psatW / 1000.0, 100 * err, rhoSteam);
            checkTrue(err < -0.02 && err > -0.08 && closeRel(rhoSteam, 0.5977, 0.015), "pr_water_saturation_limitation", buf);
        }
        // One-fluid mixture compressibility: dry air at 300 K.
        int far = db.findFluid("Ar");
        std::vector<int> mixIdx = {fn2, db.findFluid("O2"), far, fco2};
        std::vector<double> mixX = {0.7808, 0.2095, 0.0093, 0.0004};
        double zmix = db.prMixtureZ(mixIdx, mixX, 300.0, 10.0e6);
        double zmixLow = db.prMixtureZ(mixIdx, mixX, 300.0, 1.0e3);
        {
            char buf[200];
            std::snprintf(buf, sizeof(buf), "Z_air(300K,10MPa)=%.5f, Z(1kPa)=%.7f", zmix, zmixLow);
            checkTrue(zmix > 0.95 && zmix < 1.01 && std::fabs(zmixLow - 1.0) < 1e-4, "pr_mixture_air_Z", buf);
        }
    }

    // =================================================================================
    // 6. Reaction Gibbs energies, equilibrium constants, van't Hoff
    // =================================================================================
    std::printf("\n--- 6. Equilibrium constants and reaction thermodynamics ---\n");
    {
        double K1000 = db.equilibriumConstant(1000.0, {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}});
        double K800 = db.equilibriumConstant(800.0, {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}});
        double K1200 = db.equilibriumConstant(1200.0, {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}});
        // Independent K from NIST-JANAF Shomate tables.
        double Gs = db.shomateGibbs("CO2", 1000.0) + db.shomateGibbs("H2", 1000.0)
                  - db.shomateGibbs("CO", 1000.0) - db.shomateGibbs("H2O(g)", 1000.0);
        double Ksh = std::exp(-Gs / (kR * 1000.0));
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "WGS K(1000K): NASA %.4f, Shomate %.4f (diff %.2f%%); literature ~1.44; K(800)=%.3f, K(1200)=%.3f",
                          K1000, Ksh, 100 * std::fabs(K1000 - Ksh) / Ksh, K800, K1200);
            checkTrue(closeRel(K1000, Ksh, 0.005) && K1000 > 1.42 && K1000 < 1.45, "wgs_equilibrium_constant", buf);
        }
        // van't Hoff: d ln K / dT = dH / (R T^2).
        double dT = 0.01, Tv = 1100.0;
        double lnKp = db.reactionLogEquilibriumConstant(
            {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}}, Tv + dT);
        double lnKm = db.reactionLogEquilibriumConstant(
            {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}}, Tv - dT);
        double dlnKdT = (lnKp - lnKm) / (2 * dT);
        double dHrxn = db.reactionDeltaH({{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}}, Tv);
        double vantHoff = dHrxn / (kR * Tv * Tv);
        {
            char buf[260];
            std::snprintf(buf, sizeof(buf), "T=1100K dlnK/dT=%.7f vs dH/(RT^2)=%.7f (dH=%.1f J/mol, diff %.2e)",
                          dlnKdT, vantHoff, dHrxn, std::fabs(dlnKdT - vantHoff) / std::fabs(vantHoff));
            checkTrue(closeRel(dlnKdT, vantHoff, 1e-4), "vant_hoff_derivative", buf);
        }
        // CaCO3 -> CaO + CO2: decomposition temperature and equilibrium CO2 pressures.
        double Tdec = db.reactionEquilibriumTemperature({{iCaCO3, 1}}, {{iCaO, 1}, {iCO2, 1}}, 900.0, 1400.0);
        checkRel("caco3_decomposition_T_1bar", Tdec, 1171.0, 0.01, "K");
        checkRel("caco3_P_CO2_1000K", db.equilibriumConstant(1000.0, {{iCaCO3, 1}}, {{iCaO, 1}, {iCO2, 1}}), 0.05491, 0.01, "bar");
        checkRel("caco3_P_CO2_1200K", db.equilibriumConstant(1200.0, {{iCaCO3, 1}}, {{iCaO, 1}, {iCO2, 1}}), 1.6234, 0.01, "bar");
        // H2 + 1/2 O2 -> H2O at 298 K: dG = -228.57 kJ/mol -> log10 K = 40.0.
        double logK298 = db.reactionLogEquilibriumConstant({{iH2, 1}, {iO2, 0.5}}, {{iH2O, 1}}, 298.15);
        double dG298 = db.reactionDeltaG({{iH2, 1}, {iO2, 0.5}}, {{iH2O, 1}}, 298.15);
        {
            char buf[240];
            std::snprintf(buf, sizeof(buf), "dG(298)=%.1f J/mol (lit -228570), lnK=%.2f, log10K=%.2f", dG298, logK298, logK298 / std::log(10.0));
            checkRel("h2_combustion_dG_298K", dG298, -228570.0, 0.002, "J/mol");
            checkAbs("h2_combustion_log10K", logK298 / std::log(10.0), 228570.0 / (std::log(10.0) * kR * 298.15), 0.1);
        }
    }

    // =================================================================================
    // 7. Chemical equilibrium solver (element potentials, RAND/Newton, condensed phases)
    // =================================================================================
    std::printf("\n--- 7. Multi-species Gibbs equilibrium solver ---\n");
    {
        // --- Water-gas shift: CO + H2O <-> CO2 + H2 at 1000 K, 1 bar ---
        EquilibriumResult eq = db.equilibrium(1000.0, kStdP, {{iCO, 1.0}, {iH2O, 1.0}},
                                              {iCO, iH2O, iCO2, iH2});
        double xCO = eq.molesOf(iCO), xH2O = eq.molesOf(iH2O), xCO2 = eq.molesOf(iCO2), xH2 = eq.molesOf(iH2);
        double ng = eq.totalGasMoles;
        double Q = (xCO2 * xH2) / (xCO * xH2O);
        double K = db.equilibriumConstant(1000.0, {{iCO, 1}, {iH2O, 1}}, {{iCO2, 1}, {iH2, 1}});
        double xi = xCO2; // extent = moles CO2 formed (initial CO and H2O = 1 mol each)
        double xiAnalytic = std::sqrt(K) / (1.0 + std::sqrt(K));
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "conv=%d it=%d x(CO,H2O,CO2,H2)=%.5f,%.5f,%.5f,%.5f; Q=%.5f K=%.5f; elemRes=%.2e eqRes=%.2e",
                          eq.converged, eq.iterations, xCO / ng, xH2O / ng, xCO2 / ng, xH2 / ng, Q, K,
                          eq.elementResidualMax, eq.equilibriumResidual);
            checkTrue(eq.converged && closeRel(Q, K, 1e-6) && closeAbs(xi, xiAnalytic, 1e-5) &&
                      eq.elementResidualMax < 1e-8 && eq.equilibriumResidual < 1e-8,
                      "wgs_equilibrium_solver", buf);
        }
        checkRel("wgs_CO2_mole_fraction", xCO2 / ng, 0.27253, 0.002, "mol/mol");

        // --- Complete combustion at 298 K ---
        EquilibriumResult eq298 = db.equilibrium(298.15, kStdP, {{iH2, 1.0}, {iO2, 0.5}},
                                                 {iH2O, iH2, iO2});
        {
            char buf[240];
            double xH2O = eq298.molesOf(iH2O) / eq298.totalGasMoles;
            std::snprintf(buf, sizeof(buf), "conv=%d x(H2O)=%.12f x(O2)=%.2e x(H2)=%.2e", eq298.converged, xH2O,
                          eq298.molesOf(iO2) / eq298.totalGasMoles, eq298.molesOf(iH2) / eq298.totalGasMoles);
            checkTrue(eq298.converged && xH2O > 1.0 - 1e-9 && eq298.molesOf(iO2) < 1e-10, "h2_combustion_298K_complete", buf);
        }

        // --- Methane/air equilibrium at 2000 K: check independent mass-action laws ---
        std::vector<int> comb = {iCO2, iH2O, iCO, iH2, iO2, iN2, iOH, iO, iH, iNO};
        EquilibriumResult eq2000 = db.equilibrium(2000.0, kStdP, {{iCH4, 1.0}, {iO2, 2.0}, {iN2, 7.52}}, comb);
        double yCO2 = eq2000.molesOf(iCO2) / eq2000.totalGasMoles;
        double yCO = eq2000.molesOf(iCO) / eq2000.totalGasMoles;
        double yO2 = eq2000.molesOf(iO2) / eq2000.totalGasMoles;
        double yH2O = eq2000.molesOf(iH2O) / eq2000.totalGasMoles;
        double yH2 = eq2000.molesOf(iH2) / eq2000.totalGasMoles;
        double KdCO2 = db.equilibriumConstant(2000.0, {{iCO2, 1}}, {{iCO, 1}, {iO2, 0.5}});
        double KdH2O = db.equilibriumConstant(2000.0, {{iH2O, 1}}, {{iH2, 1}, {iO2, 0.5}});
        double QdCO2 = yCO * std::sqrt(yO2) / yCO2; // P = 1 bar -> P/P° = 1
        double QdH2O = yH2 * std::sqrt(yO2) / yH2O;
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "conv=%d x(CO2)=%.5f x(H2O)=%.5f x(CO)=%.5f x(H2)=%.5f x(O2)=%.5f; Qco2/K=%.7f Qh2o/K=%.7f elemRes=%.2e",
                          eq2000.converged, yCO2, yH2O, yCO, yH2, yO2, QdCO2 / KdCO2, QdH2O / KdH2O, eq2000.elementResidualMax);
            checkTrue(eq2000.converged && closeRel(QdCO2, KdCO2, 0.002) && closeRel(QdH2O, KdH2O, 0.002) &&
                      eq2000.elementResidualMax < 1e-8, "ch4_equilibrium_2000K_mass_action", buf);
        }
        // Gibbs minimum: perturbing the equilibrium composition must raise G.
        {
            double T = 2000.0, RT = kR * T;
            // perturb: CO2 -> CO + 0.5 O2 by delta, keeping elements fixed
            double delta = 1e-4;
            double nCO2p = eq2000.molesOf(iCO2) - delta, nCOp = eq2000.molesOf(iCO) + delta, nO2p = eq2000.molesOf(iO2) + 0.5 * delta;
            double ngp = eq2000.totalGasMoles + 0.5 * delta;
            double Gpert = 0.0, Geq = 0.0;
            for (size_t i = 0; i < eq2000.species.size(); ++i) {
                int sp = eq2000.species[i];
                double n = eq2000.moles[i];
                if (sp == iCO2) n = nCO2p; else if (sp == iCO) n = nCOp; else if (sp == iO2) n = nO2p;
                if (n > 0.0) Gpert += n * (db.gibbsMolar(sp, T, kStdP) + RT * std::log(n / ngp));
                double n0 = eq2000.moles[i];
                if (n0 > 0.0) Geq += n0 * (db.gibbsMolar(sp, T, kStdP) + RT * std::log(n0 / eq2000.totalGasMoles));
            }
            double dG = Gpert - Geq;
            char buf[220];
            std::snprintf(buf, sizeof(buf), "G(perturbed) - G(equilibrium) = %.6e J > 0 for delta=1e-4 mol", dG);
            checkTrue(dG > 0.0, "gibbs_minimum_perturbation", buf);
        }

        // --- Condensed phases: CaCO3(s) + 10 N2 at 1 bar, 1000 K and 1250 K ---
        std::vector<int> allowed = {iN2, iCO2, iO2, iCO, iCaCO3, iCaO};
        std::vector<std::pair<int, double>> init = {{iCaCO3, 1.0}, {iN2, 10.0}};
        EquilibriumResult c1000 = db.equilibrium(1000.0, kStdP, init, allowed);
        EquilibriumResult c1250 = db.equilibrium(1250.0, kStdP, init, allowed);
        {
            double nCaCO3 = c1000.molesOf(iCaCO3), nCaO = c1000.molesOf(iCaO), nCO2 = c1000.molesOf(iCO2);
            double xCO2_1000 = nCO2 / c1000.totalGasMoles;
            char buf[300];
            std::snprintf(buf, sizeof(buf), "1000K: conv=%d it=%d n(CaCO3)=%.5f n(CaO)=%.5f n(CO2)=%.5f x(CO2)=%.5f (K=0.05491) elemRes=%.2e",
                          c1000.converged, c1000.iterations, nCaCO3, nCaO, nCO2, xCO2_1000, c1000.elementResidualMax);
            checkTrue(c1000.converged && closeAbs(nCaCO3, 0.41895, 0.002) && closeAbs(nCaO, 0.58105, 0.002) &&
                      closeRel(xCO2_1000, 0.05491, 0.01) && c1000.elementResidualMax < 1e-7,
                      "caco3_equilibrium_1000K", buf);
        }
        {
            double nCaCO3 = c1250.molesOf(iCaCO3), nCaO = c1250.molesOf(iCaO), nCO2 = c1250.molesOf(iCO2);
            double xCO2_1250 = nCO2 / c1250.totalGasMoles;
            char buf[300];
            std::snprintf(buf, sizeof(buf), "1250K: conv=%d n(CaCO3)=%.2e n(CaO)=%.5f n(CO2)=%.5f x(CO2)=%.5f (ideal 1/11=0.090909) elemRes=%.2e",
                          c1250.converged, nCaCO3, nCaO, nCO2, xCO2_1250, c1250.elementResidualMax);
            checkTrue(c1250.converged && nCaCO3 < 1e-6 && closeAbs(nCaO, 1.0, 1e-4) && closeAbs(nCO2, 1.0, 1e-4) &&
                      closeAbs(xCO2_1250, 1.0 / 11.0, 1e-4) && c1250.elementResidualMax < 1e-7,
                      "caco3_equilibrium_1250K_full", buf);
        }
        // Condensed-phase polymorphism: at 298 K only alpha-Fe is usable; gamma/delta/
        // liquid phases (out of their fitted ranges) are excluded instead of extrapolated.
        {
            int iFe2O3 = S("Fe2O3(s)"), iFea = S("Fe(a)"), iFec = S("Fe(c)");
            int iFed = S("Fe(d)"), iFel = S("Fe(l)");
            EquilibriumResult r = db.equilibrium(298.15, kStdP, {{iFe2O3, 1.0}, {iCO, 3.0}},
                                                 {iFe2O3, iCO, iCO2, iFea, iFec, iFed, iFel});
            bool ok = r.converged && r.molesOf(iFec) == 0.0 && r.molesOf(iFed) == 0.0 && r.molesOf(iFel) == 0.0 &&
                      r.molesOf(iFea) > 1.9 && r.elementResidualMax < 1e-8;
            char buf[300];
            std::snprintf(buf, sizeof(buf), "conv=%d n(Fe(a))=%.5f n(Fe(c))=%.1e n(Fe(d))=%.1e n(Fe(l))=%.1e wFe=%.4f elemRes=%.2e",
                          r.converged, r.molesOf(iFea), r.molesOf(iFec), r.molesOf(iFed), r.molesOf(iFel),
                          r.molesOf(iFea) / 2.0, r.elementResidualMax);
            checkTrue(ok, "fe_equilibrium_298K_selects_alpha", buf);
        }
        // Element conservation summary over all solver runs.
        {
            char buf[240];
            double worst = std::max(std::max(eq.elementResidualMax, eq2000.elementResidualMax),
                                    std::max(c1000.elementResidualMax, c1250.elementResidualMax));
            std::snprintf(buf, sizeof(buf), "max element balance residual over solver tests = %.3e mol", worst);
            checkTrue(worst < 1e-7, "element_conservation_equilibrium", buf);
        }
    }

    // =================================================================================
    // 8. Adiabatic flame temperatures (constant pressure & constant volume)
    // =================================================================================
    std::printf("\n--- 8. Adiabatic flame temperatures ---\n");
    {
        std::vector<int> prod = {iCO2, iH2O, iCO, iH2, iO2, iN2, iOH, iO, iH, iNO, iHO2, iH2O2};
        // Stoichiometric methane/air: CH4 + 2 O2 + 7.52 N2.
        FlameResult cp = db.adiabaticFlameTemperatureCP({{iCH4, 1.0}, {iO2, 2.0}, {iN2, 7.52}},
                                                        298.15, kStdP, prod);
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "Tad=%.2f K (JANAF/reference 2225 K), it=%d, H residual=%.3e J (rel %.2e), conv=%d",
                          cp.TadK, cp.equilibrium.iterations, cp.energyResidualJ, cp.relativeResidual, cp.converged);
            checkTrue(cp.converged && closeRel(cp.TadK, 2225.0, 0.006) && cp.relativeResidual < 1e-6,
                      "ch4_air_adiabatic_flame_CP", buf);
        }
        {
            const EquilibriumResult& e = cp.equilibrium;
            double xCO2 = e.molesOf(iCO2) / e.totalGasMoles;
            double xH2O = e.molesOf(iH2O) / e.totalGasMoles;
            double xCO = e.molesOf(iCO) / e.totalGasMoles;
            double xOH = e.molesOf(iOH) / e.totalGasMoles;
            double xNO = e.molesOf(iNO) / e.totalGasMoles;
            double sum = 0.0;
            for (double x : e.moleFraction) sum += x;
            char buf[320];
            std::snprintf(buf, sizeof(buf), "x(CO2)=%.4f x(H2O)=%.4f x(CO)=%.4f x(OH)=%.4f x(NO)=%.4f sum(x)=%.12f",
                          xCO2, xH2O, xCO, xOH, xNO, sum);
            checkTrue(closeAbs(xCO2, 0.0854, 0.003) && closeAbs(xH2O, 0.1835, 0.004) && xOH > 1e-3 && xNO > 1e-3 &&
                      closeAbs(sum, 1.0, 1e-9), "ch4_flame_equilibrium_composition", buf);
        }
        // Hydrogen/air: H2 + 0.5 O2 + 1.88 N2 -> reference ~2380 K.
        FlameResult cpH2 = db.adiabaticFlameTemperatureCP({{iH2, 1.0}, {iO2, 0.5}, {iN2, 1.88}},
                                                          298.15, kStdP, {iH2O, iH2, iO2, iOH, iH, iO, iHO2, iH2O2, iN2, iNO});
        {
            char buf[240];
            std::snprintf(buf, sizeof(buf), "Tad=%.2f K (reference ~2380 K), H residual rel=%.2e", cpH2.TadK, cpH2.relativeResidual);
            checkTrue(cpH2.converged && closeRel(cpH2.TadK, 2380.0, 0.008), "h2_air_adiabatic_flame_CP", buf);
        }
        // Lean methane/air (phi = 0.8): CH4 + 2.5 O2 + 9.4 N2.
        FlameResult lean = db.adiabaticFlameTemperatureCP({{iCH4, 1.0}, {iO2, 2.5}, {iN2, 9.4}},
                                                          298.15, kStdP, prod);
        {
            char buf[260];
            double xO2 = lean.equilibrium.molesOf(iO2) / lean.equilibrium.totalGasMoles;
            std::snprintf(buf, sizeof(buf), "Tad(phi=0.8)=%.2f K (reference ~1996 K), x(O2)=%.4f", lean.TadK, xO2);
            checkTrue(lean.converged && closeRel(lean.TadK, 1996.0, 0.02) && xO2 > 0.02 && lean.TadK < cp.TadK,
                      "ch4_lean_flame_CP", buf);
        }
        // Constant-volume methane/air flame: U balance, pressure rises; reference ~2580 K.
        FlameResult cv = db.adiabaticFlameTemperatureCV({{iCH4, 1.0}, {iO2, 2.0}, {iN2, 7.52}},
                                                        298.15, kAtmP, prod);
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "Tad(CV)=%.2f K (reference ~2580 K), P=%.4f MPa, U residual=%.3e J (rel %.2e), V=%.4f m3",
                          cv.TadK, cv.pressurePa / 1e6, cv.energyResidualJ, cv.relativeResidual, cv.volumeM3);
            checkTrue(cv.converged && closeRel(cv.TadK, 2580.0, 0.015) && cv.TadK > cp.TadK &&
                      cv.pressurePa > 8.0e5 && cv.relativeResidual < 1e-5, "ch4_air_adiabatic_flame_CV", buf);
        }
        // Independent enthalpy balance check at the CP flame temperature.
        {
            double Hreact = 0.0;
            for (const auto& r : std::vector<std::pair<int, double>>{{iCH4, 1.0}, {iO2, 2.0}, {iN2, 7.52}})
                Hreact += r.second * db.enthalpyMolar(r.first, 298.15);
            double Hprod = cp.equilibrium.enthalpyJ;
            double dH = Hprod - Hreact;
            char buf[220];
            std::snprintf(buf, sizeof(buf), "H_react=%.3f kJ, H_eq(Tad)=%.3f kJ, |diff|=%.2e J, |diff|/|H_react|=%.2e",
                          Hreact / 1000.0, Hprod / 1000.0, std::fabs(dH), std::fabs(dH) / std::fabs(Hreact));
            checkTrue(std::fabs(dH) < 1e-3, "flame_enthalpy_balance_independent", buf);
        }
    }

    // =================================================================================
    // 9. Condensed incompressible phases, activity and solubility models
    // =================================================================================
    std::printf("\n--- 9. Condensed phases, activity, solubility ---\n");
    {
        // Molar volumes / densities of condensed reference phases at 298.15 K.
        double vWater = db.molarVolume(iH2Ol, 298.15) * 1e6; // cm^3/mol
        double vIce = db.molarVolume(iH2Os, 273.15) * 1e6;
        checkRel("molar_volume_water_298", vWater, 18.069, 0.001, "cm3/mol");
        checkRel("molar_volume_ice_273", vIce, 19.65, 0.006, "cm3/mol");
        checkRel("density_water_298", db.density(iH2Ol, 298.15), 997.05, 0.001, "kg/m3");
        checkRel("molar_volume_calcite", db.molarVolume(iCaCO3, 298.15) * 1e6, 36.93, 0.01, "cm3/mol");
        checkRel("molar_volume_quartz", db.molarVolume(S("SiO2(lqz)"), 298.15) * 1e6, 22.69, 0.01, "cm3/mol");
        checkRel("molar_volume_nacl", db.molarVolume(S("NaCl(s)"), 298.15) * 1e6, 27.01, 0.01, "cm3/mol");
        // Poynting correction: g(100 MPa) - g(1 bar) = V dP - 0.5 V dP^2/B.
        double dGp = db.gibbsMolar(iH2Ol, 298.15, 100e6) - db.gibbsMolar(iH2Ol, 298.15, kStdP);
        double VdP = db.molarVolume(iH2Ol, 298.15, kStdP) * (100e6 - kStdP);
        double compressTerm = 0.5 * db.molarVolume(iH2Ol, 298.15, kStdP) * (100e6 - kStdP) * (100e6 - kStdP) / 2.2e9;
        {
            char buf[260];
            std::snprintf(buf, sizeof(buf), "dG_Poynting(100MPa)=%.2f J/mol; V*dP=%.2f, compression=%.2f J/mol", dGp, VdP, compressTerm);
            checkTrue(closeAbs(dGp, VdP - compressTerm, 2.0), "poynting_condensed_phase", buf);
        }

        // Debye-Huckel / Davies activity coefficients.
        double A298 = db.debyeHuckelA(298.15);
        checkRel("debye_huckel_A_298K", A298, 0.509, 0.006, "kg^0.5/mol^0.5");
        double gDH01 = db.debyeHuckelActivity(1.0, -1.0, 0.1, 298.15);
        double gDav01 = db.daviesActivity(1.0, 0.1, 298.15);
        checkAbs("debye_huckel_gamma_0.1m", gDH01, std::pow(10.0, -A298 * std::sqrt(0.1)), 1e-6);
        checkRel("davies_nacl_gamma_0.1m", gDav01, 0.778, 0.01);
        double gDH001 = db.debyeHuckelActivity(2.0, -2.0, 0.01, 298.15);
        checkAbs("debye_huckel_2_2_gamma_0.01m", gDH001, std::pow(10.0, -A298 * 4.0 * 0.1), 1e-6);
        checkTrue(gDav01 > gDH01, "davies_less_severe_than_limiting_law", "Davies 0.781 > limiting 0.689 at 0.1 m");

        // Henry's law solubilities at 298.15 K, 1 atm.
        double cO2 = db.henryMolarConcentration("O2", kAtmP, 298.15);
        double xO2 = db.henryMoleFraction("O2", kAtmP, 298.15);
        double cCO2 = db.henryMolarConcentration("CO2", kAtmP, 298.15);
        {
            char buf[300];
            std::snprintf(buf, sizeof(buf), "O2: %.4f mol/m3 = %.3f mM, x=%.3e (lit ~1.27-1.32 mM); CO2: %.2f mol/m3 = %.1f mM (lit ~34 mM)",
                          cO2, cO2, xO2, cCO2, cCO2);
            checkTrue(closeRel(cO2, 1.30e-5 * kAtmP, 0.03) && closeRel(cCO2, 3.35e-4 * kAtmP, 0.05) &&
                      closeRel(xO2, cO2 / (997.05 / 0.01801528), 1e-3), "henry_law_solubility_298K", buf);
        }
        double cO2hot = db.henryMolarConcentration("O2", kAtmP, 323.15);
        double expectedRatio = std::exp(1700.0 * (1.0 / 323.15 - 1.0 / 298.15));
        checkRel("henry_O2_vanthoff_323K", cO2hot / cO2, expectedRatio, 1e-6);
        checkTrue(cO2hot < cO2, "henry_gas_solubility_decreases_with_T", "endothermic dissolution d ln Hcp/d(1/T)=1700 K");

        // Solubility products and Davies-corrected molar solubilities.
        double kspAgCl = db.solubilityProduct("AgCl", 298.15);
        double solAgCl = db.saltSolubility("AgCl", 298.15);
        checkRel("agcl_ksp_298", kspAgCl, 1.77e-10, 0.01);
        checkRel("agcl_solubility_298", solAgCl, 1.34e-5, 0.02, "mol/kg");
        double solAgCl50 = db.saltSolubility("AgCl", 323.15);
        double kspRatio = db.solubilityProduct("AgCl", 323.15) / kspAgCl;
        checkRel("agcl_ksp_vanthoff_50C", kspRatio, std::exp(-65500.0 / kR * (1.0 / 323.15 - 1.0 / 298.15)), 1e-6);
        {
            char buf[220];
            std::snprintf(buf, sizeof(buf), "AgCl solubility 298=%.3e, 323K=%.3e mol/kg; ratio %.2f (sqrt(Ksp ratio)=%.2f)",
                          solAgCl, solAgCl50, solAgCl50 / solAgCl, std::sqrt(kspRatio));
            checkTrue(closeRel(solAgCl50 / solAgCl, std::sqrt(kspRatio), 0.01), "agcl_solubility_increases_with_T", buf);
        }
        double kspCaCO3 = db.solubilityProduct("CaCO3", 298.15);
        double solCaCO3 = db.saltSolubility("CaCO3", 298.15);
        checkRel("caco3_ksp_298", kspCaCO3, 3.3e-9, 0.01);
        {
            char buf[240];
            std::snprintf(buf, sizeof(buf), "calcite solubility=%.3e mol/kg (ideal sqrt(Ksp)=%.3e); Davies z=2 gives gamma<1",
                          solCaCO3, std::sqrt(kspCaCO3));
            checkTrue(solCaCO3 > std::sqrt(kspCaCO3) && closeRel(solCaCO3 / std::sqrt(kspCaCO3), 1.0 / db.daviesActivity(2.0, 4.0 * solCaCO3, 298.15), 0.02),
                      "caco3_solubility_davies", buf);
        }
        // Raoult's law for an ideal binary liquid using saturation pressures.
        int feth = db.findFluid("C2H5OH"), fw = db.findFluid("H2O");
        double pEth = db.raoultPartialPressure(feth, 0.5, 351.44);
        double pWat = db.raoultPartialPressure(fw, 0.5, 351.44);
        checkRel("raoult_ethanol_x0.5_351K", pEth, 0.5 * 101325.0, 0.02, "Pa");
        checkRel("raoult_water_x0.5_351K", pWat, 0.5 * ThermoDatabase::waterSaturationPressure(351.44), 1e-6, "Pa");
    }

    std::printf("\n=== SUMMARY: %d passed, %d failed ===\n", gPass, gFail);
    return gFail == 0 ? 0 : 1;
}
