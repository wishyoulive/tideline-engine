#include "physics/universal.h"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace tl::phys {

#include "physics/elements_118.inc"
static const int NUM_ELEMENTS = (int)(sizeof(ELEMENTS) / sizeof(ELEMENTS[0]));

const ElementRec* elementTable(int& count) { count = NUM_ELEMENTS; return ELEMENTS; }
int elementIndexByZ(int Z) { for(int i=0;i<NUM_ELEMENTS;i++) if(ELEMENTS[i].Z == Z) return i; return -1; }
int elementIndexBySymbol(const char* sym) {
    if(!sym) return -1;
    for(int i=0;i<NUM_ELEMENTS;i++) if(std::strcmp(ELEMENTS[i].symbol, sym) == 0) return i;
    return -1;
}

SubstanceSpec makeSubstance(const std::string& name, const std::vector<Component>& comp,
                            double solidDensity, double porosity, double surfaceTension) {
    SubstanceSpec s;
    s.name = name;
    s.composition = comp;
    double sum = 0.0;
    for(auto& c : s.composition) sum += std::max(0.0, c.massFraction);
    if(sum > 0.0) for(auto& c : s.composition) c.massFraction = std::max(0.0, c.massFraction) / sum;
    s.solidDensity = solidDensity;
    s.porosity = std::clamp(porosity, 0.0, 0.999);
    s.surfaceTensionNpm = surfaceTension;
    deriveSubstance(s);
    return s;
}

void deriveSubstance(SubstanceSpec& s) {
    double mm = 0, ion = 0, alpha = 0, vdw = 0, eneg = 0, bind = 0, valve = 0;
    double wsum = 0;
    for(auto& c : s.composition) {
        if(c.element < 0 || c.element >= NUM_ELEMENTS) continue;
        const ElementRec& e = ELEMENTS[c.element];
        double w = std::max(0.0, c.massFraction);
        wsum += w;
        // mass-weighted; molar/polarizability should be mole-weighted for precision, so convert
        double nmol = w / std::max(e.molarMassKg, 1e-30);
        mm += w;
        ion += nmol * e.ionizationEv;
        alpha += nmol * e.polarizabilityA3;
        vdw += nmol * e.vdwRadiusPm;
        eneg += nmol * e.electronegativity;
        bind += nmol * semiEmpiricalBindingMeVPerNucleon(e.Z, e.dominantMassNumber);
        valve += nmol * (double)e.Z;
        (void)mm;
    }
    double nmolSum = 0;
    for(auto& c : s.composition) {
        if(c.element < 0 || c.element >= NUM_ELEMENTS) continue;
        nmolSum += std::max(0.0, c.massFraction) / ELEMENTS[c.element].molarMassKg;
    }
    nmolSum = std::max(nmolSum, 1e-30);
    // mass of one mole of formula units / mixture average molar mass
    double avgMolarMass = 0;
    for(auto& c : s.composition) avgMolarMass += std::max(0.0, c.massFraction);
    avgMolarMass /= nmolSum;
    s.molarMassKg = avgMolarMass;
    s.ionizationEv = ion / nmolSum;
    s.polarizabilityA3 = alpha / nmolSum;
    s.ljSigma = 2.0 * (vdw / nmolSum) * 1e-12 * 0.90; // ~LJ sigma from mean vdW diameter
    s.valenceElectrons = (int)std::lround(valve / nmolSum);
    double enegAvg = eneg / nmolSum;
    s.debyeLengthM = 1.0e9; // no free ions assumed by default; electrolytes override via substance/config (e.g. seawater ~0.3 nm)
    // London dispersion C6 = 3/4 * I * alpha_au^2  (in atomic units, converted to SI)
    double Iau = (s.ionizationEv * Constants::eV) / Constants::hartree;
    double alphaAu = (s.polarizabilityA3 * 1e-30) / (Constants::bohr * Constants::bohr * Constants::bohr);
    double ehBohr6 = Constants::hartree * std::pow(Constants::bohr, 6.0);
    s.C6 = 0.75 * Iau * alphaAu * alphaAu * ehBohr6; // J m^6
    // LJ pair well depth from C6 = 4 eps sigma^6
    double sig = std::max(s.ljSigma, 1e-12);
    s.ljEpsilon = std::max(s.C6 / (4.0 * std::pow(sig, 6.0)), 1e-30); // J
    // condensed-phase Hamaker from pairwise dispersion + number density (effective calibr.)
    double atomNumberDensity = (s.solidDensity / std::max(s.molarMassKg, 1e-30)) * Constants::NA;
    s.numberDensity = atomNumberDensity * (1.0 - s.porosity);
    s.hamakerJ = Constants::pi * Constants::pi * atomNumberDensity * atomNumberDensity * s.C6 * 0.125;
    s.hamakerJ = std::max(s.hamakerJ, 1e-25);
    // cohesive surface energy / strength derived from Hamaker + molecular contact separation
    double d0 = 1.5e-10;
    s.surfaceEnergyJm2 = s.hamakerJ / (24.0 * Constants::pi * d0 * d0);
    s.cohesiveStrengthPa = 2.0 * s.surfaceEnergyJm2 / d0;
    // nuclear binding mass-defect proxy (strong interaction bookkeeping; not a QCD simulation)
    double MevPerNuc = bind / nmolSum;
    s.nuclearBindingJPerKg = (MevPerNuc * 1e6 * Constants::eV) / std::max(avgMolarMass /Constants::NA, 1e-30);
    // trace mass/ionization fractions (sanity: fractions normalized by caller)
    (void)wsum; (void)enegAvg;
}

int MaterialRegistry::add(const SubstanceSpec& s) { materials.push_back(s); return (int)materials.size() - 1; }
const SubstanceSpec& MaterialRegistry::get(int id) const { return materials[(size_t)std::clamp(id, 0, (int)materials.size()-1)]; }
int MaterialRegistry::find(const std::string& name) const {
    for(size_t i=0;i<materials.size();i++) if(materials[i].name == name) return (int)i;
    return -1;
}
int spawnMaterial(MaterialRegistry& reg, const std::string& name, const std::vector<Component>& comp,
                  double density, double porosity, double surfaceTension) {
    return reg.add(makeSubstance(name, comp, density, porosity, surfaceTension));
}

static inline double len3(const double v[3]) { return std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]); }
double ForceAccum::magnitudeOf(const double f[3]) const { return len3(f); }

ForceType ForceAccum::dominant(double* outMag) const {
    const double* terms[8] = {gravity, electrostatic, dispersion, capillary, contact, fluidDrag, buoyancy, thermal};
    const ForceType ids[8] = {ForceType::Gravity, ForceType::Electrostatic, ForceType::Dispersion,
                              ForceType::Capillary, ForceType::Contact, ForceType::Drag,
                              ForceType::Buoyancy, ForceType::ThermalRadiation};
    ForceType best = ForceType::Gravity;
    double bestMag = -1.0;
    // Report each physical contribution separately for mandatory force comparison.
    for(int i=0;i<8;i++){
        double m = len3(terms[i]);
        if(m > bestMag){ bestMag = m; best = ids[i]; }
    }
    if(outMag) *outMag = bestMag;
    return best;
}

void ForceAccum::integrateAccum() {
    const double* terms[8] = {gravity, electrostatic, dispersion, capillary, contact, fluidDrag, buoyancy, thermal};
    for(int c=0;c<3;c++){ double sum = 0; for(int i=0;i<8;i++) sum += terms[i][c]; linear[c] = sum; }
}

static inline void addVec(double dst[3], const double f[3], double s = 1.0) { dst[0]+=f[0]*s; dst[1]+=f[1]*s; dst[2]+=f[2]*s; }

double pairForce(Entity& a, Entity& b, const std::vector<SubstanceSpec>& mats,
                 const ForceConfig& cfg, ForceType* dominantType) {
    double d[3] = {b.pos[0]-a.pos[0], b.pos[1]-a.pos[1], b.pos[2]-a.pos[2]};
    double r = len3(d);
    if(r < 1e-18) r = 1e-18;
    double invr = 1.0 / r;
    double dir[3] = {d[0]*invr, d[1]*invr, d[2]*invr}; // from a to b (unit)
    double fa[3] = {0,0,0}; // force on a from b
    auto push = [&](ForceType type, double magAlongBA){
        double f[3] = {-dir[0]*magAlongBA, -dir[1]*magAlongBA, -dir[2]*magAlongBA}; // toward b if positive
        addVec(fa, f);
        if(dominantType && std::fabs(magAlongBA) > 0) *dominantType = type;
    };
    const auto& ma = mats[(size_t)std::clamp(a.materialId, 0, (int)mats.size()-1)];
    const auto& mb = mats[(size_t)std::clamp(b.materialId, 0, (int)mats.size()-1)];

    double strongest = -1.0;
    ForceType dom = ForceType::Gravity;
    auto record = [&](ForceType t, const double f[3]) {
        double m = len3(f);
        if(m > strongest){ strongest = m; dom = t; }
        addVec(fa, f);
    };
    if(cfg.gravity) {
        double mag = Constants::G * a.massKg * b.massKg / (r*r);
        double f[3] = {-dir[0]*mag, -dir[1]*mag, -dir[2]*mag};
        record(ForceType::Gravity, f);
    }
    if(cfg.electrostatics && std::fabs(a.chargeC * b.chargeC) > 0.0) {
        double lambda = std::min(cfg.debyeLengthM, std::min(ma.debyeLengthM, mb.debyeLengthM));
        double screen = (lambda > 1e6 || r < 1e-6) ? 1.0 : std::exp(-std::max(0.0, r - (a.radiusM + b.radiusM)) / std::max(lambda, 1e-12));
        double mag = Constants::kCoulomb * a.chargeC * b.chargeC / (r*r) * screen;
        double f[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag}; // like charges repel
        record(ForceType::Electrostatic, f);
    }
    double gap = r - (a.radiusM + b.radiusM);
    if(cfg.dispersion && a.kind != EntityKind::PointMass && b.kind != EntityKind::PointMass) {
        double Aeff = std::sqrt(std::max(ma.hamakerJ, 0.0) * std::max(mb.hamakerJ, 0.0));
        double Reff = (a.radiusM * b.radiusM) / std::max(a.radiusM + b.radiusM, 1e-12);
        double g = std::max(gap, cfg.contactGapM);
        double mag = -Aeff * Reff / (6.0 * g * g); // attractive
        double f[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag};
        record(ForceType::Dispersion, f);
    }
    if(cfg.capillary && a.liquidBridgeFraction > 0.0 && b.liquidBridgeFraction > 0.0) {
        double gamma = 0.5 * (ma.surfaceTensionNpm + mb.surfaceTensionNpm);
        double Reff = (a.radiusM * b.radiusM) / std::max(a.radiusM + b.radiusM, 1e-12);
        double w = std::min(a.liquidBridgeFraction, b.liquidBridgeFraction);
        double g = std::max(gap, 0.0);
        double mag = -2.0 * Constants::pi * Reff * gamma * w / (1.0 + g / 1e-9);
        double f[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag};
        record(ForceType::Capillary, f);
    }
    if(cfg.contact && gap <= 0.0) {
        double pen = -gap;
        double Ea = std::max(ma.cohesiveStrengthPa, 1e3), Eb = std::max(mb.cohesiveStrengthPa, 1e3);
        double Eeff = 1.0 / ((1.0 / Ea + 1.0 / Eb));
        double Reff = (a.radiusM * b.radiusM) / std::max(a.radiusM + b.radiusM, 1e-12);
        double mag = (4.0 / 3.0) * Eeff * std::sqrt(Reff) * std::pow(pen, 1.5); // repulsive
        double f[3] = {-dir[0]*mag, -dir[1]*mag, -dir[2]*mag}; // push a away from b
        record(ForceType::Contact, f);
    }
    if(dominantType) *dominantType = dom;
    return len3(fa);
}

void accumulateSystem(std::vector<Entity>& ents, const MaterialRegistry& reg, const ForceConfig& cfg,
                      std::vector<ForceAccum>& out) {
    out.assign(ents.size(), ForceAccum{});
    for(size_t i=0;i<ents.size();i++) {
        for(size_t j=i+1;j<ents.size();j++) {
            Entity& a = ents[i]; Entity& b = ents[j];
            double d[3] = {b.pos[0]-a.pos[0], b.pos[1]-a.pos[1], b.pos[2]-a.pos[2]};
            double r = len3(d); if(r < 1e-18) r = 1e-18;
            double dir[3] = {d[0]/r, d[1]/r, d[2]/r};
            const auto& ma = reg.get(a.materialId); const auto& mb = reg.get(b.materialId);
            // gravity mutual
            if(cfg.gravity) {
                double mag = Constants::G * a.massKg * b.massKg / (r*r);
                double fa[3] = {-dir[0]*mag, -dir[1]*mag, -dir[2]*mag};
                for(int c=0;c<3;c++){ out[i].gravity[c]+=fa[c]; out[j].gravity[c]-=fa[c]; }
            }
            if(cfg.electrostatics && std::fabs(a.chargeC*b.chargeC) > 0) {
                double lambda = std::min(cfg.debyeLengthM, std::min(ma.debyeLengthM, mb.debyeLengthM));
                double screen = (lambda > 1e6 || r < 1e-6) ? 1.0 : std::exp(-std::max(0.0, r-(a.radiusM+b.radiusM))/std::max(lambda,1e-12));
                double mag = Constants::kCoulomb*a.chargeC*b.chargeC/(r*r)*screen;
                double fa[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag};
                for(int c=0;c<3;c++){ out[i].electrostatic[c]+=fa[c]; out[j].electrostatic[c]-=fa[c]; }
            }
            double gap = r - (a.radiusM + b.radiusM);
            if(cfg.dispersion && a.kind != EntityKind::PointMass && b.kind != EntityKind::PointMass) {
                double Aeff = std::sqrt(std::max(ma.hamakerJ,0.0)*std::max(mb.hamakerJ,0.0));
                double Reff = (a.radiusM*b.radiusM)/std::max(a.radiusM+b.radiusM,1e-12);
                double g = std::max(gap, cfg.contactGapM);
                double mag = -Aeff*Reff/(6.0*g*g);
                double fa[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag};
                for(int c=0;c<3;c++){ out[i].dispersion[c]+=fa[c]; out[j].dispersion[c]-=fa[c]; }
            }
            if(cfg.capillary && a.liquidBridgeFraction>0 && b.liquidBridgeFraction>0) {
                double gamma = 0.5*(ma.surfaceTensionNpm+mb.surfaceTensionNpm);
                double Reff = (a.radiusM*b.radiusM)/std::max(a.radiusM+b.radiusM,1e-12);
                double w = std::min(a.liquidBridgeFraction,b.liquidBridgeFraction);
                double g = std::max(gap,0.0);
                double mag = -2.0*Constants::pi*Reff*gamma*w/(1.0+g/1e-9);
                double fa[3] = {dir[0]*mag, dir[1]*mag, dir[2]*mag};
                for(int c=0;c<3;c++){ out[i].capillary[c]+=fa[c]; out[j].capillary[c]-=fa[c]; }
            }
            if(cfg.contact && gap <= 0.0) {
                double pen = -gap;
                double Ea = std::max(ma.cohesiveStrengthPa,1e3), Eb = std::max(mb.cohesiveStrengthPa,1e3);
                double Eeff = 1.0/(1.0/Ea + 1.0/Eb);
                double Reff = (a.radiusM*b.radiusM)/std::max(a.radiusM+b.radiusM,1e-12);
                double Fn = (4.0/3.0)*Eeff*std::sqrt(Reff)*std::pow(pen,1.5);
                // normal repulsion on a is toward -dir (away from b)
                double fna[3] = {-dir[0]*Fn, -dir[1]*Fn, -dir[2]*Fn};
                for(int c=0;c<3;c++){ out[i].contact[c]+=fna[c]; out[j].contact[c]-=fna[c]; }
                // Coulomb friction at the contact point with rotational torque coupling
                double ra[3] = {dir[0]*a.radiusM, dir[1]*a.radiusM, dir[2]*a.radiusM};
                double rb[3] = {-dir[0]*b.radiusM, -dir[1]*b.radiusM, -dir[2]*b.radiusM};
                double vA[3], vB[3];
                // v_contact_A = vA + omegaA x rA
                vA[0] = a.vel[0] + a.angularVel[1]*ra[2] - a.angularVel[2]*ra[1];
                vA[1] = a.vel[1] + a.angularVel[2]*ra[0] - a.angularVel[0]*ra[2];
                vA[2] = a.vel[2] + a.angularVel[0]*ra[1] - a.angularVel[1]*ra[0];
                vB[0] = b.vel[0] + b.angularVel[1]*rb[2] - b.angularVel[2]*rb[1];
                vB[1] = b.vel[1] + b.angularVel[2]*rb[0] - b.angularVel[0]*rb[2];
                vB[2] = b.vel[2] + b.angularVel[0]*rb[1] - b.angularVel[1]*rb[0];
                double vr[3] = {vB[0]-vA[0], vB[1]-vA[1], vB[2]-vA[2]};
                double vn = vr[0]*dir[0] + vr[1]*dir[1] + vr[2]*dir[2];
                double vt[3] = {vr[0]-dir[0]*vn, vr[1]-dir[1]*vn, vr[2]-dir[2]*vn};
                double vtl = std::sqrt(vt[0]*vt[0] + vt[1]*vt[1] + vt[2]*vt[2]);
                double mu = 0.5 * (std::clamp(a.friction, 0.0, 2.0) + std::clamp(b.friction, 0.0, 2.0));
                if(vtl > 1e-12 && mu > 0.0) {
                    double Ft = mu * Fn * std::tanh(vtl / 0.02);
                    double fta[3] = { (vt[0]/vtl)*Ft, (vt[1]/vtl)*Ft, (vt[2]/vtl)*Ft }; // drags a along relative slip (opposes b slip)
                    for(int c=0;c<3;c++){ out[i].contact[c]+=fta[c]; out[j].contact[c]-=fta[c]; }
                    // torque = r x F
                    out[i].torque[0] += ra[1]*fta[2] - ra[2]*fta[1];
                    out[i].torque[1] += ra[2]*fta[0] - ra[0]*fta[2];
                    out[i].torque[2] += ra[0]*fta[1] - ra[1]*fta[0];
                    out[j].torque[0] += rb[1]*(-fta[2]) - rb[2]*(-fta[1]);
                    out[j].torque[1] += rb[2]*(-fta[0]) - rb[0]*(-fta[2]);
                    out[j].torque[2] += rb[0]*(-fta[1]) - rb[1]*(-fta[0]);
                }
                // rolling resistance torque damping (material-derived coefficient)
                double rrA = std::clamp(a.rollingFriction, 0.0, 0.5) * Fn * a.radiusM;
                double rrB = std::clamp(b.rollingFriction, 0.0, 0.5) * Fn * b.radiusM;
                for(int c=0;c<3;c++) {
                    out[i].torque[c] -= rrA * a.angularVel[c];
                    out[j].torque[c] -= rrB * b.angularVel[c];
                }
            }
        }
        out[i].integrateAccum();
    }
}

double semiEmpiricalBindingMeVPerNucleon(int Z, int A) {
    // Liquid-drop (semi-empirical mass formula) — effective strong-force nuclear binding.
    if(A <= 1) return 0.0;
    double z = (double)Z, a = (double)A;
    const double av = 15.75, as = 17.8, ac = 0.711, aa = 23.7, ap = 11.18; // MeV
    double pair = (Z % 2 == 0 && A % 2 == 0) ? 1.0 : ((Z % 2 == 1 && A % 2 == 1) ? -1.0 : 0.0);
    double B = av*a - as*std::pow(a, 2.0/3.0) - ac*z*(z-1.0)/std::pow(a, 1.0/3.0)
             - aa*(a - 2.0*z)*(a - 2.0*z)/a + ap*pair/std::sqrt(a);
    return std::max(0.0, B / a);
}

double nuclearMassDefectJ(const ElementRec& el) {
    double nucleons = (double)el.dominantMassNumber;
    double constituent = (double)el.Z * Constants::mp + (nucleons - el.Z) * 1.67492749804e-27;
    double nuclearMass = el.molarMassKg / Constants::NA;
    return std::max(0.0, (constituent - nuclearMass) * Constants::c * Constants::c);
}
double radioactiveDecayRatePerSec(const ElementRec& el) {
    // effective weak-interaction hook; unstable reference isotopes get a representative rate.
    if(!el.radioactive) return 0.0;
    // K-40-like long-lived natural decay proxy (~1.2e-17 s^-1 per atom)
    return 1.2e-17;
}
double gravitationalAcceleration(double massKg, double distanceM) {
    return Constants::G * massKg / std::max(distanceM * distanceM, 1e-30);
}
double sunGravityAcceleration(double distanceM) { return gravitationalAcceleration(Constants::sunMass, distanceM); }
double earthGravityAcceleration(double distanceM) { return gravitationalAcceleration(Constants::earthMass, distanceM); }

} // namespace tl::phys
