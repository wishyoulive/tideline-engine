#include "physics/engine/thermo_chem.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tl::phys {

int ChemistryRegistry::addSpecies(const std::string& name, const std::vector<Component>& elems,
                                  double molarMassKgPerMol, double hfJPerMol, double cpJPerKgK, double molarVolume) {
    SpeciesRec s;
    s.name = name;
    s.elements = elems;
    double sum = 0.0; for(auto& c : s.elements) sum += std::max(0.0, c.massFraction);
    if(sum > 0.0) for(auto& c : s.elements) c.massFraction = std::max(0.0, c.massFraction) / sum;
    s.molarMassKgPerMol = std::max(molarMassKgPerMol, 1e-6);
    s.enthalpyFormationJPerMol = hfJPerMol;
    s.cpJPerKgK = cpJPerKgK;
    s.molarVolumeM3PerMol = molarVolume;
    species.push_back(s);
    return (int)species.size() - 1;
}
int ChemistryRegistry::findSpecies(const std::string& name) const {
    for(size_t i = 0; i < species.size(); i++) if(species[i].name == name) return (int)i;
    return -1;
}
int ChemistryRegistry::addReaction(const std::string& name,
                                   const std::vector<std::pair<std::string, double>>& reactants,
                                   const std::vector<std::pair<std::string, double>>& products,
                                   double activationJPerMol, double preExponential, double enthalpyJPerMol,
                                   bool deriveEnthalpy) {
    Reaction r;
    r.name = name;
    auto resolve = [&](const std::string& n) {
        int idx = findSpecies(n);
        if(idx < 0) throw std::runtime_error("reaction references unknown species: " + n);
        return idx;
    };
    for(auto& p : reactants) r.reactants.push_back({resolve(p.first), p.second});
    for(auto& p : products) r.products.push_back({resolve(p.first), p.second});
    r.activationJPerMol = activationJPerMol;
    r.preExponential = preExponential;
    r.enthalpyJPerMol = enthalpyJPerMol;
    if(deriveEnthalpy) {
        double h = 0.0;
        for(auto& p : r.products) h += p.second * species[(size_t)p.first].enthalpyFormationJPerMol;
        for(auto& p : r.reactants) h -= p.second * species[(size_t)p.first].enthalpyFormationJPerMol;
        r.enthalpyJPerMol = h;
    }
    reactions.push_back(r);
    return (int)reactions.size() - 1;
}
void ChemistryRegistry::validate() const {
    for(const auto& r : reactions) {
        // molar mass conservation
        double mr = 0.0, mp = 0.0;
        for(auto& p : r.reactants) mr += p.second * species[(size_t)p.first].molarMassKgPerMol;
        for(auto& p : r.products) mp += p.second * species[(size_t)p.first].molarMassKgPerMol;
        if(std::fabs(mr - mp) > 1e-3 * std::max(1e-12, std::max(mr, mp)))
            throw std::runtime_error("reaction mass imbalance: " + r.name);
        // elemental mass balance on each element
        for(int e = 0; e < 118; e++) {
            double er = 0.0, ep = 0.0;
            for(auto& p : r.reactants) {
                const auto& sp = species[(size_t)p.first];
                for(auto& c : sp.elements) if(c.element == e) er += p.second * sp.molarMassKgPerMol * c.massFraction;
            }
            for(auto& p : r.products) {
                const auto& sp = species[(size_t)p.first];
                for(auto& c : sp.elements) if(c.element == e) ep += p.second * sp.molarMassKgPerMol * c.massFraction;
            }
            if(std::fabs(er - ep) > 1e-6 * std::max(1e-12, std::max(er, ep)))
                throw std::runtime_error("reaction element imbalance: " + r.name);
        }
    }
}

ThermoMaterial deriveThermoMaterial(const SubstanceSpec& s, double columnThicknessM) {
    ThermoMaterial m;
    double bulk = std::max(1.0, s.solidDensity * (1.0 - std::clamp(s.porosity, 0.0, 0.999)));
    m.densityKgM3 = bulk;
    m.columnThicknessM = std::max(columnThicknessM, 1e-4);
    // Dulong-Petit solid molar heat capacity ~3R per atom; per mass from mean atom molar mass
    double nAtomsPerKg = 1.0 / std::max(s.molarMassKg, 1e-6) * 1.0; // mol atoms / kg
    double cpSolid = 3.0 * 8.314462618 * nAtomsPerKg; // J/kg/K
    m.cpJPerKgK = std::clamp(cpSolid, 400.0, 4200.0);
    m.thermalConductivityWmK = std::clamp(0.2 + 2.5 * (1.0 - s.porosity), 0.15, 5.0);
    m.emissivity = 0.95;
    if(s.name.find("water") != std::string::npos) {
        m.meltingK = 273.15; m.boilingK = 373.15; m.latentFusionJPerKg = 333500.0; m.latentVaporJPerKg = 2257000.0;
        m.cpJPerKgK = 4184.0; m.thermalConductivityWmK = 0.6;
    } else if(s.name.find("ice") != std::string::npos) {
        m.meltingK = 273.15; m.boilingK = 373.15; m.latentFusionJPerKg = 333500.0; m.latentVaporJPerKg = 2257000.0;
        m.cpJPerKgK = 2093.0; m.thermalConductivityWmK = 2.2;
    } else if(s.name.find("quartz") != std::string::npos || s.name.find("sand") != std::string::npos) {
        m.meltingK = 1986.0; m.boilingK = 3220.0; m.latentFusionJPerKg = 5.0e5; m.latentVaporJPerKg = 4.0e6;
        m.cpJPerKgK = 830.0; m.thermalConductivityWmK = 3.0;
    } else if(s.name.find("air") != std::string::npos) {
        m.cpJPerKgK = 1005.0; m.thermalConductivityWmK = 0.025; m.meltingK = 60.0; m.boilingK = 90.0;
    }
    return m;
}

double ThermoChemGrid2D::energyForTemp(double mass, double T) const {
    if(mass <= 0.0) return 0.0;
    double cp = std::max(mat.cpJPerKgK, 1.0);
    double Tc = std::max(T, 0.0);
    double Esm = mass * cp * mat.meltingK;
    double El = mass * mat.latentFusionJPerKg;
    if(Tc <= mat.meltingK) return mass * cp * Tc;
    double Evs = Esm + El + mass * cp * (mat.boilingK - mat.meltingK);
    double Lv = mass * mat.latentVaporJPerKg;
    if(Tc <= mat.meltingK) return mass * cp * Tc;
    if(Tc <= mat.boilingK) return Esm + El + mass * cp * (Tc - mat.meltingK);
    return Evs + Lv + 0.5 * mass * cp * (Tc - mat.boilingK);
}
void ThermoChemGrid2D::enthalpyToState(double E, double mass, double& T, double& liq, double& vap) const {
    if(mass <= 0.0) { T = 0.0; liq = 0.0; vap = 0.0; return; }
    double cp = std::max(mat.cpJPerKgK, 1.0);
    double Esm = mass * cp * mat.meltingK;
    double El = mass * mat.latentFusionJPerKg;
    double EsmEl = Esm + El;
    double E_vap_start = EsmEl + mass * cp * (mat.boilingK - mat.meltingK);
    double Lv = mass * mat.latentVaporJPerKg;
    E = std::max(0.0, E);
    if(E <= Esm) { T = E / (mass * cp); liq = 0.0; vap = 0.0; return; }
    if(E <= EsmEl) {
        T = mat.meltingK; liq = El > 0.0 ? (E - Esm) / El : 1.0; vap = 0.0; return;
    }
    if(E <= E_vap_start) { T = mat.meltingK + (E - EsmEl) / (mass * cp); liq = 1.0; vap = 0.0; return; }
    if(E <= E_vap_start + Lv) {
        T = mat.boilingK; liq = 1.0; vap = Lv > 0.0 ? (E - E_vap_start) / Lv : 1.0; return;
    }
    T = mat.boilingK + (E - E_vap_start - Lv) / (0.5 * mass * cp); liq = 1.0; vap = 1.0;
}

void ThermoChemGrid2D::init(int nx_, int ny_, double x0_, double z0_, double cell_, const ThermoMaterial& m,
                            const ChemistryRegistry* chem, int nSpecies, double initialTempK) {
    nx = std::max(1, nx_); ny = std::max(1, ny_);
    x0 = x0_; z0 = z0_; cell = std::max(1e-6, cell_); mat = m;
    size_t n = (size_t)nx * (size_t)ny;
    massKgPerM2.assign(n, std::max(1e-9, mat.densityKgM3 * mat.columnThicknessM));
    energyJPerM2.resize(n);
    tempK.assign(n, initialTempK);
    liquidFrac.assign(n, initialTempK >= mat.meltingK ? 1.0 : 0.0);
    vaporFrac.assign(n, initialTempK >= mat.boilingK ? 1.0 : 0.0);
    for(size_t k = 0; k < n; k++) energyJPerM2[k] = energyForTemp(massKgPerM2[k], initialTempK);
    int ns = chem ? (int)chem->species.size() : nSpecies;
    speciesMolPerM2.assign((size_t)std::max(1, ns), std::vector<double>(n, 0.0));
    simTime = 0.0;
}
double ThermoChemGrid2D::totalEnergyJ() const { double e = 0; for(double v : energyJPerM2) e += v; return e; }
double ThermoChemGrid2D::totalSpeciesMol(int s) const {
    if(s < 0 || s >= (int)speciesMolPerM2.size()) return 0.0;
    double m = 0; for(double v : speciesMolPerM2[(size_t)s]) m += v; return m;
}
void ThermoChemGrid2D::setTemp(int i, int j, double T) {
    size_t k = (size_t)j * nx + i;
    energyJPerM2[k] = energyForTemp(massKgPerM2[k], T);
    tempK[k] = T; liquidFrac[k] = T >= mat.meltingK ? 1.0 : 0.0; vaporFrac[k] = T >= mat.boilingK ? 1.0 : 0.0;
}
void ThermoChemGrid2D::setSpecies(int s, int i, int j, double molPerM2) {
    if(s >= 0 && s < (int)speciesMolPerM2.size()) speciesMolPerM2[(size_t)s][(size_t)j * nx + i] = std::max(0.0, molPerM2);
}

static void advectColumn(std::vector<double>& f, const std::vector<double>& h, const std::vector<double>& qx,
                         const std::vector<double>& qy, int nx, int ny, double cell, double dt) {
    std::vector<double> out = f;
    std::vector<double> fx((size_t)std::max(0, nx - 1) * ny, 0.0), fz((size_t)std::max(0, ny - 1) * nx, 0.0);
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx - 1; i++) {
        size_t a = (size_t)j * nx + i, b = a + 1;
        double uL = h[a] > 1e-7 ? qx[a] / h[a] : 0.0, uR = h[b] > 1e-7 ? qx[b] / h[b] : 0.0;
        double uf = 0.5 * (uL + uR);
        fx[(size_t)j * (nx - 1) + i] = uf * (uf >= 0.0 ? f[a] : f[b]);
    }
    for(int j = 0; j < ny - 1; j++) for(int i = 0; i < nx; i++) {
        size_t a = (size_t)j * nx + i, b = a + (size_t)nx;
        double vL = h[a] > 1e-7 ? qy[a] / h[a] : 0.0, vU = h[b] > 1e-7 ? qy[b] / h[b] : 0.0;
        double vf = 0.5 * (vL + vU);
        fz[(size_t)j * nx + i] = vf * (vf >= 0.0 ? f[a] : f[b]);
    }
    double inv = 1.0 / cell;
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double div = 0.0;
        if(i > 0) div -= fx[(size_t)j * (nx - 1) + (i - 1)];
        if(i < nx - 1) div += fx[(size_t)j * (nx - 1) + i];
        if(j > 0) div -= fz[(size_t)(j - 1) * nx + i];
        if(j < ny - 1) div += fz[(size_t)j * nx + i];
        out[k] = std::max(0.0, f[k] - dt * inv * div);
    }
    f.swap(out);
}

void ThermoChemGrid2D::step(double dt, const ChemistryRegistry* chem, double sunIrradianceWm2,
                            double ambientTempK, const FluidGrid2D* fluid,
                            bool enableConduction, bool enableRadiation) {
    if(dt <= 0.0 || nx <= 0 || ny <= 0) return;
    const size_t n = (size_t)nx * (size_t)ny;
    // 1) advection with fluid velocity if supplied (conserved upwind column transport)
    if(fluid && fluid->nx == nx && fluid->ny == ny) {
        advectColumn(energyJPerM2, fluid->h, fluid->qx, fluid->qy, nx, ny, cell, dt);
        for(auto& sp : speciesMolPerM2) advectColumn(sp, fluid->h, fluid->qx, fluid->qy, nx, ny, cell, dt);
        for(size_t k = 0; k < n; k++) {
            double T, l, v; enthalpyToState(energyJPerM2[k], massKgPerM2[k], T, l, v);
            tempK[k] = T; liquidFrac[k] = l; vaporFrac[k] = v;
        }
    }
    // 2) conduction + radiation (substepped for explicit conduction stability)
    double alpha = std::max(mat.thermalConductivityWmK, 0.0) / std::max(mat.densityKgM3 * mat.cpJPerKgK, 1.0);
    int nsub = 1;
    if(enableConduction && alpha > 0.0) {
        double dtMax = 0.20 * cell * cell / alpha;
        nsub = std::max(1, (int)std::ceil(dt / std::max(dtMax, 1e-9)));
        nsub = std::min(nsub, 128);
    }
    double dts = dt / (double)nsub;
    std::vector<double> en = energyJPerM2;
    for(int s = 0; s < nsub; s++) {
        if(enableConduction) {
            double mass = massKgPerM2[0];
            double cap = std::max(mass * mat.cpJPerKgK, 1.0);
            double condFactor = mat.thermalConductivityWmK * mat.columnThicknessM * dts / (cap * cell * cell);
            std::vector<double> e2 = en;
            for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
                size_t k = (size_t)j * nx + i;
                double lap = 0.0;
                if(i > 0) lap += tempK[(size_t)j * nx + (i - 1)] - tempK[k];
                if(i < nx - 1) lap += tempK[(size_t)j * nx + (i + 1)] - tempK[k];
                if(j > 0) lap += tempK[(size_t)(j - 1) * nx + i] - tempK[k];
                if(j < ny - 1) lap += tempK[(size_t)(j + 1) * nx + i] - tempK[k];
                e2[k] = en[k] + cap * condFactor * lap;
            }
            en.swap(e2);
        }
        if(enableRadiation) {
            const double em = std::clamp(mat.emissivity, 0.0, 1.0);
            for(size_t k = 0; k < n; k++) {
                double T; double l, v; enthalpyToState(en[k], massKgPerM2[k], T, l, v);
                double net = em * sunIrradianceWm2 - em * Constants::sigmaSB * (std::pow(std::max(T, 0.0), 4.0) - std::pow(std::max(ambientTempK, 0.0), 4.0));
                en[k] = std::max(0.0, en[k] + net * dts);
            }
        }
        for(size_t k = 0; k < n; k++) {
            double T, l, v; enthalpyToState(en[k], massKgPerM2[k], T, l, v);
            tempK[k] = T; liquidFrac[k] = l; vaporFrac[k] = v;
        }
    }
    energyJPerM2.swap(en);
    // 3) chemical reactions (per cell, cell well-mixed; mass and enthalpy conservative)
    if(chem && !chem->reactions.empty() && !speciesMolPerM2.empty()) {
        const double R = 8.314462618;
        for(size_t k = 0; k < n; k++) {
            double T = std::max(tempK[k], 1.0);
            for(const auto& r : chem->reactions) {
                double rate = r.preExponential * std::exp(-r.activationJPerMol / (R * T));
                for(auto& p : r.reactants) rate *= std::pow(std::max(0.0, speciesMolPerM2[(size_t)p.first][k]), p.second);
                double extent = rate * dt;
                for(auto& p : r.reactants) {
                    double avail = speciesMolPerM2[(size_t)p.first][k] / std::max(p.second, 1e-12);
                    extent = std::min(extent, avail);
                }
                if(extent <= 0.0) continue;
                for(auto& p : r.reactants) speciesMolPerM2[(size_t)p.first][k] = std::max(0.0, speciesMolPerM2[(size_t)p.first][k] - extent * p.second);
                for(auto& p : r.products) speciesMolPerM2[(size_t)p.first][k] += extent * p.second;
                // reaction enthalpy is chemical (products - reactants); released heat = -dH -> thermal
                energyJPerM2[k] = std::max(0.0, energyJPerM2[k] - extent * r.enthalpyJPerMol);
            }
            double Tn, l, v; enthalpyToState(energyJPerM2[k], massKgPerM2[k], Tn, l, v);
            tempK[k] = Tn; liquidFrac[k] = l; vaporFrac[k] = v;
        }
    }
    simTime += dt;
}

} // namespace tl::phys
