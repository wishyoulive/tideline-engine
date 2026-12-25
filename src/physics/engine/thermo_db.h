#pragma once
// =====================================================================================
// thermo_db.h — Engine-owned thermodynamic & chemical-equilibrium database / solver
// =====================================================================================
// Self-contained physics module (standard library only; no renderer / platform / UI).
// SI units throughout unless a field name says otherwise (J, mol, K, Pa, m^3, kg).
//
// WHAT IS IMPLEMENTED
// -------------------
// 1. Species thermodynamic tables (NASA-7 polynomial form, 200-6000 K):
//      Cp/R = a1 + a2 T + a3 T^2 + a4 T^3 + a5 T^4
//      H/(RT) = a1 + a2 T/2 + a3 T^2/3 + a4 T^3/4 + a5 T^4/5 + a6/T
//      S/R    = a1 ln T + a2 T + a3 T^2/2 + a4 T^3/3 + a5 T^4/4 + a7
//    Data source: NASA Glenn CEA thermodynamic database (B.J. McBride, S. Gordon and
//    M.A. Reno, NASA TM-4513, 1993; gas + condensed data files, 123 species in this
//    table, including H2, O2, N2, H2O(g/l/s), CO, CO2, CH4, NH3, NaCl(s/l/g), SiO2
//    polymorphs (alpha/beta quartz + liquid), CaCO3, CaO, CH3OH, C2H5OH, C6H6,
//    combustion radicals and condensed oxides/salts/metals).
//    Condensed metal phases are present as separate species with their true stability
//    ranges and latent heats: Fe(a) (alpha/bcc, 200-1184 K, 3 polynomial segments
//    resolving the Curie anomaly at 1042 K), Fe(c) (gamma/fcc, 1184-1665 K), Fe(d)
//    (delta/bcc, 1665-1809 K), Fe(l) (1809-6000 K); Al(cr) (alpha/fcc, 200-933.61 K)
//    and Al(l) (933.61-6000 K).  Na2CO3 has Na2CO3(I) (300-723.15 K), Na2CO3(II)
//    (723.15-1123.15 K, two segments) and Na2CO3(l) (1123.15-5000 K).
//    NASA fits are regressions of the NIST-JANAF tables (Chase 1998) and JANAF/CODATA
//    assessments; provenance note codes from TM-4513 are preserved per species.
//    Two extra condensed species not present in NASA CEA are constructed from measured
//    NIST data:
//      C2H5OH(l): Hf(298) = -276.0 kJ/mol, S(298) = 160.7 J/mol/K (NIST WebBook,
//                 Chao & Rossini 1965 / Kelley 1929) and Cp(T) = 98.39 + 0.5368 (T-273.25)
//                 J/mol/K (Pedersen et al. 1975, 298-348 K), represented exactly by NASA-7.
//      C6H12O6(s): Hf(298) = -1273.3 kJ/mol, S(298) = 212.1 J/mol/K, Cp = 219.2 J/mol/K
//                 (CRC / NIST-JANAF standard values; constant-Cp fit valid 298-500 K).
// 2. NIST-JANAF Shomate tables (Chase 1998, Fourth Edition; NIST Chemistry WebBook):
//      Cp = A + B t + C t^2 + D t^3 + E/t^2              (J/mol/K)
//      H°(T) = A t + B t^2/2 + C t^3/3 + D t^4/4 - E/t + F (kJ/mol)
//      S° = A ln t + B t + C t^2/2 + D t^3/3 - E/(2 t^2) + G (J/mol/K), t = T/1000
//    for H2, O2, N2, H2O(g), H2O(l), CO, CO2, CH4, NH3, NaCl(s), NaCl(l), NaCl(g).
//    Used both directly and as an independent cross-check of the NASA-7 tables.
// 3. Peng-Robinson (1976/1978) real-gas EOS:
//      P = RT/(v-b) - a alpha(T) / (v^2 + 2 b v - b^2)
//    with critical constants (Tc, Pc, omega) for 23 fluids (NIST/REFprop critical
//    point data), cubic Z roots, residual H/S/G, fugacity coefficient, pure-fluid
//    vapor-liquid saturation by fugacity equality, and one-fluid mixture Z.
// 4. Incompressible / weakly-compressible condensed phases: reference densities
//    (CRC Handbook / NIST standard densities: H2O(l) 997.05, ice 916.7 at 273.15 K,
//    alpha-quartz 2648, calcite 2710, NaCl(s) 2165, CaO 3340, Al2O3 3950 kg/m^3, ...),
//    volumetric thermal expansion and bulk modulus, molar volume and Poynting
//    pressure correction to Gibbs energy.
// 5. Phase-transition curves:
//      - IAPWS-IF97 Wagner saturation equation for water (IAPWS 1992 release).
//      - Span-Wagner (1996) CO2 vapor-pressure ancillary + NIST Antoine sublimation.
//      - NIST Antoine parameters (cited references) for CH4, NH3, CH3OH, C2H5OH,
//        C6H6, C3H8, C4H10, C8H18, SO2, N2O, H2S, HCl, N2, O2, H2, C2H6, CO2(sub).
//      - Purely thermodynamic vapor pressure from standard Gibbs energies (NASA-7),
//        boiling point from Gibbs equality, and Clapeyron slope dP/dT = dH/(T dV)
//        using Peng-Robinson vapor volume. Fusion slope dP/dT = dHfus/(Tm dVfus).
// 6. Chemical equilibrium by element-potential (Lagrange multiplier) Gibbs free-energy
//    minimisation with element conservation constraints, Newton solve with damping and
//    an active-set loop for pure condensed phases (unit activity). Ideal-gas mixture
//    at fixed T, P (total gas pressure); trace species appear naturally via exp().
// 7. Equilibrium constants from standard Gibbs energy, reaction dH/dS/dG, van't Hoff.
// 8. Adiabatic flame temperature at constant pressure (H balance) and constant volume
//    (U balance with P determined by ideal-gas volume), using equilibrium composition.
// 9. Standard activity/solubility models where they are standard:
//      - Debye-Huckel limiting law and Davies equation (with water dielectric constant
//        correlation of Fernandez et al. 1997);
//      - Henry's law with van't Hoff temperature dependence (Sander 2015 compilation);
//      - solubility products Ksp with van't Hoff extrapolation and Davies correction
//        (AgCl, CaCO3 calcite); Raoult's law for ideal liquid mixtures.
// =====================================================================================

#include <array>
#include <string>
#include <utility>
#include <vector>

namespace tl::phys::thermo_db {

// Physical constants (CODATA 2018).
constexpr double kR = 8.31446261815324;         // J/(mol K)
constexpr double kStdP = 100000.0;              // 1 bar thermochemical standard state [Pa]
constexpr double kAtmP = 101325.0;              // 1 atm [Pa]

enum class Phase : int { Gas = 0, Liquid = 1, Solid = 2 };

// Element ordering used by the composition arrays in Species.
enum ElementId : int {
    EL_H = 0, EL_C, EL_N, EL_O, EL_Na, EL_Cl, EL_Si, EL_Ca, EL_Mg, EL_Al,
    EL_Fe, EL_S, EL_K, EL_Ar, EL_He, EL_F, EL_Cu, EL_Pb, EL_Zn, EL_Ti,
    kElementCount
};

extern const char* const kElementSymbols[kElementCount];
// Standard atomic weights (IUPAC conventional values, kg/mol).
extern const double kElementAtomicWeights[kElementCount];

constexpr int kMaxFormulaTerms = 6;
constexpr int kMaxNasaSegments = 3;

struct Nasa7Segment {
    double tMin = 0.0;
    double tMax = 0.0;
    double a[7] = {0, 0, 0, 0, 0, 0, 0};
};

struct Species {
    std::string name;        // database key, e.g. "H2O", "H2O(l)", "CaCO3(calcite)"
    std::string formula;     // chemical formula, e.g. "H2O", "CaCO3"
    Phase phase = Phase::Gas;
    int nTerms = 0;
    int elem[kMaxFormulaTerms] = {0, 0, 0, 0, 0, 0};   // ElementId index per term
    double atoms[kMaxFormulaTerms] = {0, 0, 0, 0, 0, 0};
    double molarMass = 0.0;  // kg/mol (computed from composition)
    int nSegments = 0;
    Nasa7Segment seg[kMaxNasaSegments];
    double densityRef = 0.0;        // kg/m^3 at 298.15 K, 1 bar (condensed only)
    double thermalExpansion = 0.0;  // volumetric alpha [1/K] (condensed only)
    double bulkModulusPa = 0.0;     // isothermal bulk modulus [Pa] (condensed only)
    std::string source;             // data provenance
};

// ---------------- NIST-JANAF Shomate tables (Chase 1998) ----------------
struct ShomateSegment {
    double tMin = 0.0;
    double tMax = 0.0;
    double A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, G = 0, H = 0;
};

struct ShomateSpecies {
    std::string name;
    std::string phase;   // "gas", "liquid", "solid"
    int nSegments = 0;
    ShomateSegment seg[3];
    std::string source;
};

// ---------------- Real-fluid / phase data ----------------
enum class SaturationModel : int {
    None = 0,
    WaterIAPWS = 1,       // Wagner saturation equation (IAPWS 1992)
    CO2SpanWagner = 2,    // Span-Wagner (1996) ancillary + Antoine sublimation
    Antoine = 3,          // NIST Antoine correlation(s)
    ClausiusClapeyron = 4 // constant dHvap about normal boiling point
};

// Antoine correlation: log10(P / bar) = A - B / (T / K + C)
struct AntoineSet {
    double tMin = 0.0, tMax = 0.0;
    double A = 0.0, B = 0.0, C = 0.0;
    std::string source;
};

struct Fluid {
    std::string name;
    // Critical-point data (NIST / Poling-Prausnitz-O'Connell) for Peng-Robinson.
    double Tc = 0.0;         // K
    double Pc = 0.0;         // Pa
    double omega = 0.0;      // acentric factor
    double Vc = 0.0;         // critical molar volume [m^3/mol]
    double molarMass = 0.0;  // kg/mol
    // Phase-transition reference data at 1 atm.
    double Tm = 0.0;         // normal melting point [K]
    double Tb = 0.0;         // normal boiling (or sublimation) point [K]
    double Ttriple = 0.0;
    double Ptriple = 0.0;
    double dHfus = 0.0;      // J/mol at Tm
    double dHvapTb = 0.0;    // J/mol at Tb
    double rhoLiquidRef = 0.0; // kg/m^3 near Tm (or 298 K)
    double rhoSolidRef = 0.0;  // kg/m^3 near Tm (or 298 K)
    int speciesGas = -1;     // ThermoDatabase species index (-1 if absent)
    int speciesLiq = -1;
    int speciesSol = -1;
    SaturationModel satModel = SaturationModel::None;
    std::vector<AntoineSet> antoine;
    std::string source;
};

// ---------------- Chemical equilibrium results ----------------
struct EquilibriumResult {
    bool converged = false;
    int iterations = 0;
    int activeSetChanges = 0;
    double T = 0.0;
    double P = 0.0;
    std::vector<int> species;         // database species indices considered
    std::vector<double> moles;        // equilibrium moles for each entry of 'species'
    std::vector<double> moleFraction; // gas mole fractions (0 for condensed phases)
    double totalGasMoles = 0.0;
    double gibbsJ = 0.0;              // total Gibbs energy of the system [J]
    double enthalpyJ = 0.0;           // total enthalpy (formation + sensible) [J]
    double elementResidualMax = 0.0;  // max |sum_i a_ei n_i - b_e| [mol]
    double equilibriumResidual = 0.0; // max |ln x_i - (a_i.lambda - g_i/RT - ln(P/P°))|
    std::vector<int> activeCondensed; // database indices of condensed phases with n > 0

    // Partial pressure of a gas species at equilibrium (returns 0 if absent/condensed).
    double partialPressure(int speciesIndex) const;
    // Mole amount of a species (returns 0 if not in the considered set).
    double molesOf(int speciesIndex) const;
};

struct FlameResult {
    bool converged = false;
    double TadK = 0.0;
    double pressurePa = 0.0;
    double volumeM3 = 0.0;
    double energyResidualJ = 0.0;     // H(prod)-H(react) [CP] or U(prod)-U(react) [CV]
    double relativeResidual = 0.0;
    EquilibriumResult equilibrium;
};

// -------------------------------------------------------------------------------------
// Database + solver class
// -------------------------------------------------------------------------------------
class ThermoDatabase {
public:
    ThermoDatabase();

    // ---- species & fluids ----
    int speciesCount() const { return (int)species_.size(); }
    const Species& species(int idx) const { return species_[(size_t)idx]; }
    // Lookup precedence (deterministic, case-insensitive):
    //   1) exact database name; 2) alias table; 3) unique/formula-first match.
    // Unqualified "NaCl" and "SiO2" are the NASA CEA gas species because exact names
    // win; use phase-qualified names for condensed phases ("NaCl(s)", "NaCl(l)",
    // "SiO2(lqz)" alpha-quartz, "SiO2(hqz)" beta-quartz, "SiO2(l)"; aliases "salt",
    // "quartz", "silica" resolve to the ambient condensed phases).  Returns -1 if
    // no species matches.
    int findSpecies(const std::string& nameOrAlias) const;
    int fluidCount() const { return (int)fluids_.size(); }
    const Fluid& fluid(int idx) const { return fluids_[(size_t)idx]; }
    int findFluid(const std::string& name) const;          // -1 if not found

    // ---- standard-state thermodynamic properties (NASA-7) ----
    double cpMolar(int idx, double T) const;                 // J/(mol K)
    double enthalpyMolar(int idx, double T) const;           // J/mol (absolute, incl. Hf)
    double entropyMolar(int idx, double T) const;            // J/(mol K)
    double gibbsMolar(int idx, double T, double P = kStdP) const; // J/mol; Poynting for condensed
    double molarMass(int idx) const;
    double molarVolume(int idx, double T, double P = kStdP) const; // m^3/mol
    double density(int idx, double T, double P = kStdP) const;     // kg/m^3
    // Polynomial segment selection: the segment whose tMin <= T is the last one; below the
    // first or above the last tabulated range the nearest segment is extrapolated.  Use
    // temperatureInRange() to test whether a property evaluation is inside the fitted data.
    int nasaSegmentIndex(int idx, double T) const;
    bool temperatureInRange(int idx, double T, double tol = 0.0) const;
    bool isElementBalanced(int idx, double tol = 1e-6) const;

    // ---- NIST-JANAF Shomate tables ----
    int shomateCount() const { return (int)shomate_.size(); }
    const ShomateSpecies* findShomate(const std::string& name) const;
    double shomateCp(const std::string& name, double T) const;
    double shomateEnthalpy(const std::string& name, double T) const; // J/mol absolute
    double shomateEntropy(const std::string& name, double T) const;  // J/(mol K)
    double shomateGibbs(const std::string& name, double T) const;    // J/mol

    // ---- reaction thermochemistry ----
    // Stoichiometric lists: (species index, coefficient > 0) for reactants/products.
    double reactionDeltaH(const std::vector<std::pair<int, double>>& reactants,
                          const std::vector<std::pair<int, double>>& products, double T) const;
    double reactionDeltaS(const std::vector<std::pair<int, double>>& reactants,
                          const std::vector<std::pair<int, double>>& products, double T) const;
    double reactionDeltaG(const std::vector<std::pair<int, double>>& reactants,
                          const std::vector<std::pair<int, double>>& products, double T) const;
    double reactionLogEquilibriumConstant(const std::vector<std::pair<int, double>>& reactants,
                                          const std::vector<std::pair<int, double>>& products,
                                          double T) const;
    double equilibriumConstant(double T,
                               const std::vector<std::pair<int, double>>& reactants,
                               const std::vector<std::pair<int, double>>& products) const;
    // Temperature at which dG°(T) = 0 (e.g. oxide/carbonate decomposition), bracketed search.
    double reactionEquilibriumTemperature(const std::vector<std::pair<int, double>>& reactants,
                                          const std::vector<std::pair<int, double>>& products,
                                          double Tlow, double Thigh) const;

    // ---- phase equilibrium ----
    static double waterSaturationPressure(double T);     // Pa, 273.16..647.096 K
    static double waterSaturationTemperature(double P);  // K
    static double co2SaturationPressure(double T);       // Pa, 216.592..304.128 K
    double saturationPressure(int fluidIdx, double T) const;   // Pa (NaN if not applicable)
    double saturationTemperature(int fluidIdx, double P) const; // K
    double vaporPressureFromGibbs(int gasIdx, int condensedIdx, double T) const; // Pa
    double boilingPointFromGibbs(int gasIdx, int condensedIdx, double P) const;  // K
    // dP/dT at saturation [Pa/K] = dH_vap / (T dV); gas volume from PR EOS if available.
    double clapeyronSlopeVaporization(int gasIdx, int condensedIdx, double T, double P) const;
    // dP/dT for melting [Pa/K] = dHfus / (Tm (V_l - V_s)) at 1 atm; negative for water.
    double clapeyronSlopeFusion(int fluidIdx) const;
    // Melting temperature at pressure P [K] from Gibbs equality (Poynting) or linearised Clapeyron.
    double meltingTemperatureAtPressure(int fluidIdx, double P) const;
    // Enthalpy of transition from phase 'fromIdx' to 'toIdx' at T [J/mol].
    double phaseTransitionEnthalpy(int fromIdx, int toIdx, double T) const;
    double antoinePressurePa(const AntoineSet& set, double T) const;
    double antoineTemperatureK(const AntoineSet& set, double PPa) const;

    // ---- Peng-Robinson EOS ----
    static double prKappa(double omega);
    double prAlpha(int fluidIdx, double T) const;
    double prAalpha(int fluidIdx, double T) const; // a*alpha(T) [Pa m^6/mol^2]
    double prB(int fluidIdx) const;                // b [m^3/mol]
    double prPressure(int fluidIdx, double T, double vMolar) const; // Pa
    int prCompressibilityRoots(int fluidIdx, double T, double P, double roots[3]) const;
    double prCompressibility(int fluidIdx, double T, double P, Phase prefer = Phase::Gas) const;
    double prMolarVolume(int fluidIdx, double T, double P, Phase prefer = Phase::Gas) const;
    double prDensity(int fluidIdx, double T, double P, Phase prefer = Phase::Gas) const;
    double prFugacityCoefficient(int fluidIdx, double T, double P, double Z) const;
    double prResidualEnthalpy(int fluidIdx, double T, double P, double Z) const; // J/mol
    double prResidualEntropy(int fluidIdx, double T, double P, double Z) const;  // J/(mol K)
    double prSaturationPressure(int fluidIdx, double T) const; // Pa (NaN if no VLE)
    double prSaturationTemperature(int fluidIdx, double P) const;
    // One-fluid van der Waals mixture compressibility (kij = 0).
    double prMixtureZ(const std::vector<int>& fluidIdx, const std::vector<double>& x,
                      double T, double P) const;

    // ---- chemical equilibrium ----
    // Fixed T [K], total gas pressure P [Pa], initial species amounts [mol], and the
    // allowed species set (database indices, gas and/or pure condensed).  Pure condensed
    // phases more than 2.5 K outside their tabulated range are excluded from the active
    // set (a high-T polymorph is not silently extrapolated into a low-T phase); gases
    // retain the standard trace extrapolation of the NASA-7 fits.
    EquilibriumResult equilibrium(double T, double P,
                                  const std::vector<std::pair<int, double>>& initialMoles,
                                  const std::vector<int>& allowedSpecies) const;

    // ---- adiabatic flame temperature ----
    FlameResult adiabaticFlameTemperatureCP(
        const std::vector<std::pair<int, double>>& reactants, double T0, double P,
        const std::vector<int>& allowedProducts) const;
    FlameResult adiabaticFlameTemperatureCV(
        const std::vector<std::pair<int, double>>& reactants, double T0, double P0,
        const std::vector<int>& allowedProducts) const;

    // ---- activity / solubility standard models ----
    static double waterDielectricConstant(double T);       // dimensionless (0-100 C fit)
    double debyeHuckelA(double T) const;                   // kg^0.5 / mol^0.5
    double debyeHuckelActivity(double zPlus, double zMinus, double ionicStrengthMolal, double T) const;
    double daviesActivity(double z, double ionicStrengthMolal, double T) const;
    // Henry solubility: c [mol/m^3] or mole fraction x for gas partial pressure p [Pa].
    double henryMolarConcentration(const std::string& gas, double partialPressurePa, double T) const;
    double henryMoleFraction(const std::string& gas, double partialPressurePa, double T) const;
    double solubilityProduct(const std::string& salt, double T) const; // Ksp (activity basis)
    double saltSolubility(const std::string& salt, double T) const;    // mol salt / kg water
    double raoultPartialPressure(int fluidIdx, double xLiquid, double T) const;

private:
    struct HenryEntry {
        std::string gas;
        double hcp298 = 0.0;  // mol / (m^3 Pa) at 298.15 K
        double dlnHdInvT = 0.0; // K (van't Hoff parameter: d ln Hcp / d(1/T))
        std::string source;
    };
    struct KspEntry {
        std::string salt;
        double ksp298 = 0.0;
        double dHsolJPerMol = 0.0;
        int chargeCation = 1;
        int chargeAnion = 1;
        std::string source;
    };
    std::vector<Species> species_;
    std::vector<Fluid> fluids_;
    std::vector<ShomateSpecies> shomate_;
    std::vector<HenryEntry> henry_;
    std::vector<KspEntry> ksp_;

    void buildSpecies();
    void buildShomate();
    void buildFluids();
    void buildAuxTables();
    int addFluidInternal(const Fluid& f);
};

// -------------------------------------------------------------------------------------
// Low-level polynomial / EOS helpers (stateless, exposed for tests and reuse)
// -------------------------------------------------------------------------------------
double nasa7CpOverR(const Nasa7Segment& seg, double T);
double nasa7HOverRT(const Nasa7Segment& seg, double T);
double nasa7SOverR(const Nasa7Segment& seg, double T);
void prCubicCoefficients(double A, double B, double& c2, double& c1, double& c0);
int solveCubicReal(double c2, double c1, double c0, double roots[3]);

} // namespace tl::phys::thermo_db
