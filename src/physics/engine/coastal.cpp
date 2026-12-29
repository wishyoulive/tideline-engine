// Engine-owned coastal shallow-water, morphodynamic and foam physics (new physics engine).
// Real equations: well-balanced HLLC shallow-water with Audusse hydrostatic reconstruction,
// MUSCL MC slopes, Manning friction, Smagorinsky SGS, TKE production/dissipation, Shields
// sediment transport + conservative Exner bed exchange, canonical wetness/compaction/armouring,
// bubble-population foam (FluidGrid2D) and stranding/re-entrainment.
#include "physics/engine/coastal.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <functional>
#include <limits>
#include <mutex>
#include <thread>
#include <cstdlib>
#include <cstdio>

namespace tl::phys {

ShoreFilmStep shoreFilmStep(double dt, double dryTau, double rainFlux) {
    // Effective surface storage of one grain layer (0.25 mm water equivalent).
    // This is a coverage fraction, separate from the flowing shallow-water depth.
    // Exact solution for dw/dt = rain / capacity * (1 - w) - w / dryTau.
    constexpr double filmCapacity = 0.25; // kg/m^2
    dryTau = std::max(dryTau, 1e-3);
    if (!(rainFlux > 0.0)) return {std::exp(-dt / dryTau), 0.0};
    const double source = rainFlux / filmCapacity;
    const double rate = source + 1.0 / dryTau;
    const double change = -std::expm1(-rate * dt);
    return {1.0 - change, change * source / rate};
}

namespace {
constexpr double PI = 3.14159265358979323846;
constexpr double SED_CAP = 0.20;
constexpr double WET_CAP = 0.02;
constexpr double INF_HREF = 0.05;
constexpr double RHO_AIR_OVER_WATER = 0.001195;
constexpr double SPEC_GRAV_MINUS1 = 1.65;
constexpr double FOUR_PI_3 = 4.1887902047863905;

inline double clampd(double v, double a, double b) { return v < a ? a : (v > b ? b : v); }
inline double saturate(double v) { return v < 0.0 ? 0.0 : (v > 1.0 ? 1.0 : v); }
inline double safeVal(double v) { return (std::isfinite(v) && std::fabs(v) < 1e20) ? v : 0.0; }
inline double sstep(double a, double b, double x) {
    double t = saturate((x - a) / std::max(b - a, 1e-12));
    return t * t * (3.0 - 2.0 * t);
}

// Mirror rockWakeGas in coast_gpu_sim.slang. Only a raised, ventilated
// obstacle can supply air. The lee gets a full wake, each flank half and
// the stagnation face none. A corner can spend the drag loss only once.
inline double rockWakeGas(const CoastalSim& sim, int i, int j, size_t k, double h,
                          double u, double v, double speed, double dtDrag, double fric) {
    const double gh = sim.gravity * h, speed2 = speed * speed;
    if (speed2 <= 0.18 * 0.18 * gh) return 0.0;
    const double head = std::min(0.8 * h, 0.5 * speed2 / sim.gravity);
    const auto& bed = sim.grid->bed;
    auto face = [&](size_t n, double away) {
        if (!sim.material[n].obstacle) return 0.0;
        const double rise = bed[n] - bed[k];
        const double vent = 1.0 - sstep(0.0, head, h - rise);
        return saturate(rise / h) * vent * saturate(0.5 + 0.5 * away / speed);
    };
    double wake = 0.0;
    if (i > 0)          wake = std::max(wake, face(k - 1, u));
    if (i + 1 < sim.nx) wake = std::max(wake, face(k + 1, -u));
    if (j > 0)          wake = std::max(wake, face(k - sim.nx, v));
    if (j + 1 < sim.ny) wake = std::max(wake, face(k + sim.nx, -v));
    if (wake <= 0.0) return 0.0;

    const auto& p = sim.params;
    constexpr double sigmaRho = 0.072 / 1000.0;
    const double weber = speed2 * std::min(h, sim.cell) / sigmaRho;
    wake *= sstep(0.18*0.18, 0.55*0.55, speed2 / gh) * sstep(100.0, 400.0, weber);
    const double sub = saturate(p.foamSubFrac);
    const double aSurf = clampd(p.foamAInjSurf, 2e-5, 4e-3);
    const double aSub = clampd(p.foamAInjSub, 1e-5, 2e-3);
    // Surface energy per gas volume plus lifting displaced water from h/2,
    // divided by water density. Use 1-f^2 = dt*drag*f*(1+f) at small dt.
    const double cost = 3.0 * sigmaRho * ((1.0-sub)/aSurf + sub/aSub) + 0.5 * gh * sub;
    const double loss = 0.5 * h * speed2 * dtDrag * fric * (1.0 + fric);
    const double efficiency = std::min(0.25, 0.04 * p.foamCRock * (p.foamGen / 0.25));
    return efficiency * wake * loss / cost;
}

inline double mcLimiter(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    double s = a > 0.0 ? 1.0 : -1.0;
    return s * std::min(std::min(2.0 * std::fabs(a), 2.0 * std::fabs(b)), 0.5 * std::fabs(a + b));
}
inline double waveDispersionShoal(double k0, double depth, double& ks) {
    double h = std::max(depth, 0.02);
    double y = k0 * h;
    if (y >= 4.5) { ks = 1.0; return k0; }
    double t0 = std::tanh(std::max(y, 1e-4));
    double corr = 1.0 + t0 * (1.0 - t0) * (0.14227804 + 0.13773981 * t0);
    double kl = k0 * corr / std::sqrt(std::max(t0, 1e-5));
    double kh = kl * h;
    if (kh >= 4.5) { ks = 1.0; return kl; }
    double tk = std::max(std::tanh(kh), 1e-4);
    double base = std::max(1.0 + kh * (1.0 / tk - tk), 0.01);
    ks = clampd((1.0 / std::sqrt(base)) * (1.0 / std::sqrt(std::sqrt(tk))), 0.45, 4.0);
    return kl;
}
inline double foamRadiusFrom(double gas, double number) {
    if (gas <= 1e-14 || number <= 1e-9) return 0.0;
    return std::cbrt(3.0 * std::max(gas, 0.0) / (4.0 * PI * number));
}
inline void hllcFlux(double hL, double unL, double utL, double hR, double unR, double utR,
                     double g, double& Fh, double& Fqn, double& Fqt) {
    Fh = Fqn = Fqt = 0.0;
    if (hL <= 0.0 && hR <= 0.0) return;
    double pL = 0.5 * g * hL * hL, pR = 0.5 * g * hR * hR;
    double cL = std::sqrt(std::max(g * hL, 0.0)), cR = std::sqrt(std::max(g * hR, 0.0));
    double qnL = hL * unL, qnR = hR * unR;
    double FhL = qnL, FqnL = qnL * unL + pL, FqtL = qnL * utL;
    double FhR = qnR, FqnR = qnR * unR + pR, FqtR = qnR * utR;
    double sL = std::min(unL - cL, unR - cR);
    double sR = std::max(unL + cL, unR + cR);
    if (sL >= 0.0) { Fh = FhL; Fqn = FqnL; Fqt = FqtL; return; }
    if (sR <= 0.0) { Fh = FhR; Fqn = FqnR; Fqt = FqtR; return; }
    double den = sL * hR - sR * hL;
    double sM = (std::fabs(den) < 1e-8) ? 0.5 * (unL + unR)
                                         : (sL * qnR - sR * qnL + (pR - pL)) / den;
    sM = clampd(sM, sL, sR);
    if (sM >= 0.0) {
        double dm = sL - sM;
        double hLs = (std::fabs(dm) > 1e-6) ? hL * (sL - unL) / dm : 0.0;
        hLs = std::max(hLs, 0.0);
        Fh = FhL + sL * (hLs - hL);
        Fqn = FqnL + sL * (hLs * sM - qnL);
        Fqt = FqtL + sL * (hLs * utL - hL * utL);
    } else {
        double dm = sR - sM;
        double hRs = (std::fabs(dm) > 1e-6) ? hR * (sR - unR) / dm : 0.0;
        hRs = std::max(hRs, 0.0);
        Fh = FhR + sR * (hRs - hR);
        Fqn = FqnR + sR * (hRs * sM - qnR);
        Fqt = FqtR + sR * (hRs * utR - hR * utR);
    }
}
} // namespace

// ---------------------------------------------------------------- persistent row-parallel pool
struct CoastalThreadPool {
    int numThreads = 1;
    std::vector<std::thread> workers;
    std::mutex m;
    std::condition_variable cvStart, cvDone;
    const std::function<void(int, int)>* task = nullptr;
    int total = 0;
    int generation = 0;
    int pending = 0;
    bool stop = false;

    explicit CoastalThreadPool(int n) : numThreads(std::max(1, n)) {
        for (int id = 1; id < numThreads; ++id) workers.emplace_back([this, id] { workerLoop(id); });
    }
    ~CoastalThreadPool() {
        {
            std::lock_guard<std::mutex> lk(m);
            stop = true;
            ++generation;
        }
        cvStart.notify_all();
        for (auto& t : workers) if (t.joinable()) t.join();
    }
    void workerLoop(int id) {
        int seen = 0;
        for (;;) {
            const std::function<void(int, int)>* t = nullptr;
            int a = 0, b = 0;
            {
                std::unique_lock<std::mutex> lk(m);
                cvStart.wait(lk, [&] { return stop || generation != seen; });
                if (stop) return;
                seen = generation;
                t = task;
                a = total * id / numThreads;
                b = total * (id + 1) / numThreads;
            }
            if (t && a < b) (*t)(a, b);
            {
                std::lock_guard<std::mutex> lk(m);
                if (--pending == 0) cvDone.notify_one();
            }
        }
    }
    void parallelFor(int nItems, const std::function<void(int, int)>& fn) {
        if (numThreads <= 1 || nItems < 2) { fn(0, nItems); return; }
        {
            std::lock_guard<std::mutex> lk(m);
            task = &fn;
            total = nItems;
            pending = numThreads - 1;
            ++generation;
        }
        cvStart.notify_all();
        const int b = total / numThreads;
        if (b > 0) fn(0, b);
        {
            std::unique_lock<std::mutex> lk(m);
            cvDone.wait(lk, [&] { return pending == 0; });
            task = nullptr;
        }
    }
};

// ---------------------------------------------------------------- construction / init
CoastalSim::CoastalSim() {
    unsigned hw = std::thread::hardware_concurrency();
    int nt = std::min(12, std::max(1, static_cast<int>(hw > 2 ? hw - 2 : 1)));
    if (const char* e = std::getenv("COAST_THREADS")) nt = std::clamp(std::atoi(e), 1, 32);
    pool_ = std::make_unique<CoastalThreadPool>(nt);
}
CoastalSim::~CoastalSim() = default;

bool CoastalSim::init(int nxIn, int nyIn, double x0In, double z0In, double cellIn, double gravityIn,
                      const std::vector<double>& elev, const std::vector<CoastalMaterial>& mats,
                      double seaLevelIn) {
    if (nxIn <= 0 || nyIn <= 0 || cellIn <= 0.0 || gravityIn <= 0.0) return false;
    const size_t n = static_cast<size_t>(nxIn) * static_cast<size_t>(nyIn);
    if (elev.size() != n || mats.size() != n) return false;
    nx = nxIn; ny = nyIn; x0 = x0In; z0 = z0In; cell = cellIn; gravity = gravityIn; seaLevel = seaLevelIn;
    engine = PhysicsEngine();
    const int gi = engine.addFluidGrid(nx, ny, x0, z0, cell, gravity);
    grid = engine.fluidGrid(gi);
    if (!grid) return false;
    baseElev = elev;
    material = mats;
    grid->bed = baseElev;
    wetness.assign(n, 0.0); sediment.assign(n, 0.0); stranded.assign(n, 0.0);
    tke.assign(n, 0.0); compaction.assign(n, 0.0); armour.assign(n, 0.0);
    foamDx.assign(n, 0.0); foamDz.assign(n, 0.0);
    grid->rhoAir = 1.225; grid->rhoWater = 1000.0; grid->manning = params.friction;
    grid->windDrag = params.windDrag;
    initWork();
    simTime_ = 0.0;
    initialVolume = 0.0;
    return true;
}

void CoastalSim::initWork() {
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    h2.assign(n, 0.0); qx2.assign(n, 0.0); qy2.assign(n, 0.0); sed2.assign(n, 0.0);
    slopeEta.assign(n, 0.0); slopeU.assign(n, 0.0); slopeV.assign(n, 0.0);
    const size_t nxF = static_cast<size_t>(nx + 1) * static_cast<size_t>(ny);
    const size_t nzF = static_cast<size_t>(ny + 1) * static_cast<size_t>(nx);
    fhx.assign(nxF, 0.0); fxmxx.assign(nxF, 0.0); fymxx.assign(nxF, 0.0); fxmxxR.assign(nxF, 0.0);
    fhxR.assign(nxF, 0.0); fymxxR.assign(nxF, 0.0);
    fhz.assign(nzF, 0.0); fmxzz.assign(nzF, 0.0); fmyzz.assign(nzF, 0.0); fmyzzR.assign(nzF, 0.0);
    fhzR.assign(nzF, 0.0); fmxzzR.assign(nzF, 0.0);
    strain_.assign(n, 0.0); nuT_.assign(n, 1e-5); breakInt_.assign(n, 0.0); theta_.assign(n, 0.0);
    ux_.assign(n, 0.0); vz_.assign(n, 0.0);
}

void CoastalSim::superposeIncidentWaves(const CoastalWaveForcing& wf, double time) {
    if (!grid || !wf.enabled) return;
    const double chopA = 0.55 * clampd(wf.chop, 0.0, 2.0);
    for (int j = 0; j < ny; ++j) {
        const double z = z0 + (static_cast<double>(j) + 0.5) * cell;
        for (int i = 0; i < nx; ++i) {
            const size_t k = static_cast<size_t>(j) * nx + i;
            const double x = x0 + (static_cast<double>(i) + 0.5) * cell;
            const double zb = grid->bed[k];
            const double depthW = seaLevel + wf.inflowMean - zb;
            if (depthW <= 0.0) continue;
            const double fade = sstep(0.0, 0.55, std::max(depthW, 0.0)) * sstep(-0.02, 0.22, depthW);
            if (fade <= 1e-6) continue;
            const double depthEff = std::max(depthW, 0.02);
            double etaW = 0.0, sumA = 0.0, uW = 0.0, vW = 0.0;
            for (int ci = 0; ci < wf.count && ci < 10; ++ci) {
                const auto& A = wf.comp[ci];
                if (A.amp <= 1e-4 || A.flags >= 3.5) continue;
                double ks = 1.0;
                const double kl = waveDispersionShoal(A.k0, depthEff, ks);
                const double aEff = A.amp * ks * fade;
                sumA += aEff;
                const double ph = A.omega * time - kl * (A.kx * x + A.kz * (z - z0)) + A.phase;
                const double s = std::sin(ph), c = std::cos(ph);
                etaW += aEff * s * (1.0 + chopA * c);
                const double kh = kl * depthEff;
                if (kh > 1e-4) {
                    const double uAmp = aEff * A.omega / (kl * std::max(depthW, 0.2));
                    uW += uAmp * s * A.kx;
                    vW += uAmp * s * A.kz;
                }
            }
            const double lim = 0.78 * std::max(depthW, 0.05);
            const double cap = (sumA > lim) ? lim / std::max(sumA, 1e-4) : 1.0;
            etaW *= cap; uW *= cap; vW *= cap;
            const double eta = seaLevel + wf.inflowMean + etaW;
            const double hn = std::max(0.0, eta - zb);
            if (hn > params.minDepth) {
                const double sp = std::sqrt(uW * uW + vW * vW);
                if (sp > params.maxSpeed) { const double sc = params.maxSpeed / sp; uW *= sc; vW *= sc; }
                grid->h[k] = hn;
                grid->qx[k] = hn * uW;
                grid->qy[k] = hn * vW;
                wetness[k] = std::max(wetness[k], saturate(1.0 - (eta - zb) / std::max(params.capillary, 1e-4)));
                if (hn > 0.0005) wetness[k] = 1.0;
            } else {
                grid->h[k] = 0.0; grid->qx[k] = 0.0; grid->qy[k] = 0.0;
            }
        }
    }
}

void CoastalSim::setInitialState(int mode, double seaLevelIn, double capillary) {
    if (!grid) return;
    seaLevel = seaLevelIn;
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    for (size_t k = 0; k < n; ++k) {
        grid->bed[k] = baseElev[k];
        grid->h[k] = 0.0; grid->qx[k] = 0.0; grid->qy[k] = 0.0; grid->foam[k] = 0.0;
        grid->Ft[k] = grid->Fr[k] = grid->Gb[k] = grid->Nb[k] = grid->Ns[k] = grid->foamAge[k] = 0.0;
        wetness[k] = sediment[k] = stranded[k] = tke[k] = compaction[k] = armour[k] = 0.0;
        foamDx[k] = foamDz[k] = 0.0;
    }
    const double cap = std::max(capillary, 1e-4);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const size_t k = static_cast<size_t>(j) * nx + i;
            const double bz = baseElev[k];
            double h = 0.0, qx = 0.0, qy = 0.0, wet = 0.0;
            if (mode == 0) { // beach
                h = std::max(0.0, seaLevel - bz);
                wet = (h > 0.0) ? 1.0 : clampd(1.0 - (bz - seaLevel) / cap, 0.0, 1.0);
            } else if (mode == 1) { // dry
                h = 0.0; wet = 0.0;
            } else if (mode == 2) { // bowl
                h = std::max(0.0, seaLevel - bz);
                wet = h > 0.0 ? 1.0 : 0.0;
            } else { // channel
                h = std::max(0.0, (seaLevel + 0.55) - bz);
                qy = h * 0.9;
                wet = h > 0.0 ? 1.0 : 0.0;
            }
            if (!(h > 0.0)) { h = 0.0; qx = qy = 0.0; }
            grid->h[k] = h; grid->qx[k] = qx; grid->qy[k] = qy;
            wetness[k] = wet;
        }
    }
    // optional initial foam population state
    const double iFt = std::max(0.0, params.foamInitFt), iFr = std::max(0.0, params.foamInitFr), iGb = std::max(0.0, params.foamInitGb);
    if (iFt > 0.0 || iFr > 0.0 || iGb > 0.0) {
        const double aSub = std::max(1e-5, params.foamInitAb), aSurf = std::max(2e-5, params.foamInitAs);
        const double nb = iGb > 0.0 ? iGb / (FOUR_PI_3 * aSub * aSub * aSub) : 0.0;
        const double ns = (iFt + iFr) > 0.0 ? (iFt + iFr) / (FOUR_PI_3 * aSurf * aSurf * aSurf) : 0.0;
        const double wetThresh = std::max(params.minDepth, 1e-3);
        for (size_t k = 0; k < n; ++k) if (grid->h[k] > wetThresh) {
            grid->Ft[k] = iFt; grid->Fr[k] = iFr; grid->Gb[k] = iGb; grid->Nb[k] = nb;
            grid->Ns[k] = ns; grid->foamAge[k] = std::max(0.0, params.foamInitAge);
        }
    }
    for (size_t k = 0; k < n; ++k) grid->foam[k] = clampd((grid->Ft[k] + grid->Fr[k]) / 0.0035, 0.0, 1.0);
    initialVolume = volume();
    simTime_ = 0.0;
    grid->simTime = 0.0;
}

// ---------------------------------------------------------------- cell/face kernels
CoastalSim::Cell CoastalSim::cellAt(int i, int j, double) const {
    Cell c;
    const size_t k = static_cast<size_t>(j) * nx + i;
    c.h = std::max(0.0, grid->h[k]);
    c.qx = grid->qx[k]; c.qy = grid->qy[k];
    c.z = grid->bed[k];
    c.eta = c.z + c.h;
    if (c.h > params.minDepth * 0.1) {
        c.u = c.qx / std::max(c.h, 1e-9); c.v = c.qy / std::max(c.h, 1e-9);
    } else { c.u = 0.0; c.v = 0.0; }
    return c;
}

CoastalSim::Cell CoastalSim::mirrorGhost(int i, int j, int di, int dj) const {
    Cell c = cellAt(i, j, 0.0);
    if (di != 0) { c.qx = -c.qx; c.u = -c.u; }
    if (dj != 0) { c.qy = -c.qy; c.v = -c.v; }
    return c;
}

CoastalSim::Cell CoastalSim::boundaryGhost(int i, int j, int inwardX, int inwardZ, double waveTime) const {
    if (!waves.enabled || (!params.oceanEdges && inwardZ != 1))
        return mirrorGhost(i,j,inwardX,inwardZ);
    const size_t k = static_cast<size_t>(j) * nx + i;
    Cell c;
    c.h = std::max(0.0, grid->h[k]);
    c.qx = grid->qx[k]; c.qy = grid->qy[k];
    c.z = grid->bed[k];
    const double invh = c.h > params.minDepth * 0.1 ? 1.0 / std::max(c.h, 1e-6) : 0.0;
    c.u = c.qx * invh; c.v = c.qy * invh;
    const double hInt = c.h, uInt = c.u, vInt = c.v;
    const double cInt = std::sqrt(std::max(gravity * hInt, 0.0));
    const double zb = c.z;
    const double depthW = seaLevel + waves.inflowMean - zb;
    if (params.oceanEdges && (depthW <= params.minDepth || gravity <= 0))
        return mirrorGhost(i,j,inwardX,inwardZ);
    const double depthEff = std::max(depthW, 0.02);
    const double fade = sstep(0.0, 0.55, std::max(depthW, 0.0)) * sstep(-0.02, 0.22, depthW);
    const double chopA = 0.55 * clampd(waves.chop, 0.0, 2.0);
    // Match the spectral field's phase origin (0, z0) at the actual face.
    const double x = x0 + (i + 0.5 - 0.5*inwardX) * cell;
    const double z = (j + 0.5 - 0.5*inwardZ) * cell;
    double etaW = 0.0, sumA = 0.0;
    double domX = 0.0, domZ = 1.0;
    double incidentX = 0, incidentZ = 0;
    for (int ci = 0; ci < waves.count && ci < 10; ++ci) {
        const auto& A = waves.comp[ci];
        if (A.amp <= 1e-4 || A.flags >= 3.5) continue;
        if (params.oceanEdges && A.kx*inwardX + A.kz*inwardZ <= 0) continue;
        double ks = 1.0;
        const double kl = waveDispersionShoal(A.k0, depthEff, ks);
        const double aEff = A.amp * ks * fade;
        sumA += aEff;
        const double ph = A.omega * waveTime - kl * (A.kx * x + A.kz * z) + A.phase;
        const double harmonic = aEff * std::sin(ph);
        etaW += harmonic * (1.0 + chopA * std::cos(ph));
        if (params.oceanEdges) {
            const double speed = harmonic * A.omega / (std::max(kl,1e-5) * std::max(depthW,0.2));
            incidentX += speed * A.kx;
            incidentZ += speed * A.kz;
        } else {
            domX += A.kx * A.amp;
            domZ += A.kz * A.amp;
        }
    }
    const double lim = 0.78 * std::max(depthW, 0.05);
    const double cap = (sumA > lim) ? lim / std::max(sumA, 1e-4) : 1.0;
    etaW *= cap;
    const double eta = seaLevel + waves.inflowMean + etaW;
    const double hg = std::max(0.0, eta - zb);
    const double cg = std::sqrt(std::max(gravity * hg, 0.0));
    if (params.oceanEdges) {
        // Leave the outgoing Riemann invariant unforced. Use the exterior
        // state for incoming information and upwind the tangential velocity.
        const double un = inwardX*uInt + inwardZ*vInt;
        const double incoming = cap*(inwardX*incidentX + inwardZ*incidentZ);
        double h = hInt, speed = un;
        if (un >= cInt) { h = hg; speed = incoming; }
        else if (un > -cInt) {
            const double dc = 0.25 * (incoming-un + 2*(cg-cInt));
            speed += 2*dc;
            // Difference of squares avoids rounding a lake at rest.
            h = dc < -cInt ? 0 : std::max(0.,hInt + dc*(2*cInt+dc)/gravity);
        }
        const double tangent = speed > 0 ? cap*(inwardX*incidentZ - inwardZ*incidentX)
                                         : inwardX*vInt - inwardZ*uInt;
        c.u = h > params.minDepth ? speed*inwardX - tangent*inwardZ : 0;
        c.v = h > params.minDepth ? speed*inwardZ + tangent*inwardX : 0;
        c.h = h;
        c.qx = h*c.u;
        c.qy = h*c.v;
        c.eta = zb+h;
        return c;
    }
    double dl = std::hypot(domX, domZ);
    if (dl > 1e-4) { domX /= dl; domZ /= dl; } else { domX = 0.0; domZ = 1.0; }
    const double unInt = uInt * domX + vInt * domZ;
    const double utInt = uInt * domZ - vInt * domX;
    const double unB = unInt + 2.0 * (cg - cInt);
    double ubx = unB * domX + utInt * domZ;
    double ubz = unB * domZ - utInt * domX;
    if (hg <= params.minDepth) { ubx = 0.0; ubz = 0.0; }
    c.h = hg; c.u = ubx; c.v = ubz;
    c.qx = hg * ubx; c.qy = hg * ubz;
    c.z = zb; c.eta = std::max(eta, zb);
    return c;
}

CoastalSim::Slope CoastalSim::slopeAt(int i, int j, int stride) const {
    Slope s;
    if (i <= 0 || i >= nx - 1 || j <= 0 || j >= ny - 1) return s;
    const double hmin = params.minDepth;
    const size_t k = static_cast<size_t>(j) * nx + i;
    if (!(grid->h[k] > hmin)) return s;
    if (!(grid->h[k-1] > hmin && grid->h[k+1] > hmin && grid->h[k-nx] > hmin && grid->h[k+nx] > hmin)) return s;
    const size_t kL = k - stride, kR = k + stride;
    const double hC = grid->h[k], hL = grid->h[kL], hR = grid->h[kR];
    const double eC = grid->bed[k] + hC, eL = grid->bed[kL] + hL, eR = grid->bed[kR] + hR;
    const double uC = grid->qx[k] / hC, uL = grid->qx[kL] / hL, uR = grid->qx[kR] / hR;
    const double vC = grid->qy[k] / hC, vL = grid->qy[kL] / hL, vR = grid->qy[kR] / hR;
    s.de = mcLimiter(eR - eC, eC - eL);
    s.du = mcLimiter(uR - uC, uC - uL);
    s.dv = mcLimiter(vR - vC, vC - vL);
    return s;
}

CoastalSim::Face CoastalSim::hllcFace(const Cell& L, const Slope& sL, const Cell& R, const Slope& sR) const {
    Face o;
    const double g = gravity;
    const double zf = std::max(L.z, R.z);
    const double etaL = L.eta + 0.5 * sL.de;
    const double etaR = R.eta - 0.5 * sR.de;
    const double hLf = std::max(0.0, etaL - L.z), hRf = std::max(0.0, etaR - R.z);
    const double hLs = std::max(0.0, etaL - zf), hRs = std::max(0.0, etaR - zf);
    double uL = clampd(L.u + 0.5 * sL.du, -params.maxSpeed, params.maxSpeed);
    double vL = clampd(L.v + 0.5 * sL.dv, -params.maxSpeed, params.maxSpeed);
    double uR = clampd(R.u - 0.5 * sR.du, -params.maxSpeed, params.maxSpeed);
    double vR = clampd(R.v - 0.5 * sR.dv, -params.maxSpeed, params.maxSpeed);
    if (hLs <= 0.0) { uL = 0.0; vL = 0.0; }
    if (hRs <= 0.0) { uR = 0.0; vR = 0.0; }
    double Fh, Fqn, Fqt;
    hllcFlux(hLs, uL, vL, hRs, uR, vR, g, Fh, Fqn, Fqt);
    o.fh = Fh; o.fn = Fqn; o.ft = Fqt;
    o.hLf = hLf; o.hRf = hRf; o.hLs = hLs; o.hRs = hRs; o.zf = zf;
    return o;
}

// ---------------------------------------------------------------- substep
void CoastalSim::substep(double dt, double time, int substepIndex, double) {
    FluidGrid2D& g = *grid;
    const int NX = nx, NY = ny;
    const double dx = cell, invDx = 1.0 / dx;
    const double dtInvDx = dt * invDx;
    auto& h = g.h; auto& qx = g.qx; auto& qy = g.qy;
    auto& bed = g.bed;
    auto& sed = sediment;
    const auto& mat = material;

    // 0) slopes (MC limiter, first-order at dry/thin/boundary cells)
    auto reconstruct = [&](int stride) {
        pool_->parallelFor(NY, [&](int j0, int j1) {
            for (int j = j0; j < j1; ++j) for (int i = 0; i < NX; ++i) {
                const size_t k = static_cast<size_t>(j) * NX + i;
                Slope s = slopeAt(i, j, stride);
                slopeEta[k] = s.de; slopeU[k] = s.du; slopeV[k] = s.dv;
            }
        });
    };
    reconstruct(1);

    // 1) x-faces (face f between cells f-1 and f)
    pool_->parallelFor(NY, [&](int j0, int j1) {
        for (int j = j0; j < j1; ++j) {
            for (int f = 0; f <= NX; ++f) {
                if (f > 0 && f < NX) {
                    const double hLraw = h[static_cast<size_t>(j) * NX + (f - 1)];
                    const double hRraw = h[static_cast<size_t>(j) * NX + f];
                    if (!(hLraw > params.minDepth || hRraw > params.minDepth)) {
                        const size_t fi = static_cast<size_t>(j) * (NX + 1) + f;
                        fhx[fi] = 0.0; fxmxx[fi] = 0.0; fymxx[fi] = 0.0; fxmxxR[fi] = 0.0;
                        continue;
                    }
                }
                Cell L, R; Slope sL{}, sR{};
                if (f == 0) {
                    L = boundaryGhost(0, j, 1, 0, time); R = cellAt(0, j, time);
                } else if (f == NX) {
                    L = cellAt(NX - 1, j, time); R = boundaryGhost(NX - 1, j, -1, 0, time);
                } else {
                    L = cellAt(f - 1, j, time); R = cellAt(f, j, time);
                    const size_t kl = static_cast<size_t>(j) * NX + (f - 1);
                    const size_t kr = static_cast<size_t>(j) * NX + f;
                    sL.de = slopeEta[kl]; sL.du = slopeU[kl]; sL.dv = slopeV[kl];
                    sR.de = slopeEta[kr]; sR.du = slopeU[kr]; sR.dv = slopeV[kr];
                }
                const Face F = hllcFace(L, sL, R, sR);
                const double corrL = 0.5 * gravity * (F.hLf * F.hLf - F.hLs * F.hLs);
                const double corrR = 0.5 * gravity * (F.hRf * F.hRf - F.hRs * F.hRs);
                const size_t fi = static_cast<size_t>(j) * (NX + 1) + f;
                fhx[fi] = F.fh;
                fxmxx[fi] = F.fn + corrL;
                fymxx[fi] = F.ft;
                fxmxxR[fi] = F.fn + corrR;
            }
        }
    });

    // 2) z-faces. Reuse the scratch buffers for the other direction
    // on free charts. The coastal strip retains its original reconstruction.
    if (params.oceanEdges) reconstruct(NX);
    auto swapCell = [](Cell c, Slope s) -> std::pair<Cell, Slope> {
        std::swap(c.u, c.v); std::swap(c.qx, c.qy);
        std::swap(s.du, s.dv);
        return {c, s};
    };
    pool_->parallelFor(NY + 1, [&](int f0, int f1) {
        for (int f = f0; f < f1; ++f) {
            for (int i = 0; i < NX; ++i) {
                if (f > 0 && f < NY) {
                    const double hLraw = h[static_cast<size_t>(f - 1) * NX + i];
                    const double hRraw = h[static_cast<size_t>(f) * NX + i];
                    if (!(hLraw > params.minDepth || hRraw > params.minDepth)) {
                        const size_t fi = static_cast<size_t>(f) * NX + i;
                        fhz[fi] = 0.0; fmxzz[fi] = 0.0; fmyzz[fi] = 0.0; fmyzzR[fi] = 0.0;
                        continue;
                    }
                }
                Cell L, R; Slope sL{}, sR{};
                if (f == 0) {
                    L = boundaryGhost(i, 0, 0, 1, time);
                    R = cellAt(i, 0, time);
                } else if (f == NY) {
                    L = cellAt(i, NY - 1, time); R = boundaryGhost(i, NY - 1, 0, -1, time);
                    const auto& river=params.river;
                    const double q=river.meanFlux(x0+i*cell,cell);
                    if(q>0){
                        const size_t fi=static_cast<size_t>(f)*NX+i;
                        fhz[fi]=-q;
                        fmxzz[fi]=-q*river.vx;
                        fmyzz[fi]=fmyzzR[fi]=0.5*gravity*L.h*L.h-q*river.vz;
                        continue;
                    }
                } else {
                    L = cellAt(i, f - 1, time); R = cellAt(i, f, time);
                    const size_t kl = static_cast<size_t>(f - 1) * NX + i;
                    const size_t kr = static_cast<size_t>(f) * NX + i;
                    sL.de = slopeEta[kl]; sL.du = slopeU[kl]; sL.dv = slopeV[kl];
                    sR.de = slopeEta[kr]; sR.du = slopeU[kr]; sR.dv = slopeV[kr];
                }
                auto [L2, sL2] = swapCell(L, sL);
                auto [R2, sR2] = swapCell(R, sR);
                const Face F = hllcFace(L2, sL2, R2, sR2);
                const double corrL = 0.5 * gravity * (F.hLf * F.hLf - F.hLs * F.hLs);
                const double corrR = 0.5 * gravity * (F.hRf * F.hRf - F.hRs * F.hRs);
                const size_t fi = static_cast<size_t>(f) * NX + i;
                fhz[fi] = F.fh;
                fmxzz[fi] = F.ft;       // tangential (x) momentum flux
                fmyzz[fi] = F.fn + corrL;
                fmyzzR[fi] = F.fn + corrR;
            }
        }
    });

    // 3) conservative update + upwind suspended sediment advection
    pool_->parallelFor(NY, [&](int j0, int j1) {
        for (int j = j0; j < j1; ++j) {
            for (int i = 0; i < NX; ++i) {
                const size_t k = static_cast<size_t>(j) * NX + i;
                const size_t fxL = static_cast<size_t>(j) * (NX + 1) + i;
                const size_t fxR = fxL + 1;
                const size_t fzL = static_cast<size_t>(j) * NX + i;
                const size_t fzR = fzL + NX;
                const double divh = (fhx[fxR] - fhx[fxL]) + (fhz[fzR] - fhz[fzL]);
                const double divqx = (fxmxx[fxR] - fxmxxR[fxL]) + (fmxzz[fzR] - fmxzz[fzL]);
                const double divqy = (fymxx[fxR] - fymxx[fxL]) + (fmyzz[fzR] - fmyzzR[fzL]);
                double hn = h[k] - dtInvDx * divh;
                double qxn = qx[k] - dtInvDx * divqx;
                double qyn = qy[k] - dtInvDx * divqy;
                if (!std::isfinite(hn)) hn = 0.0;
                if (!std::isfinite(qxn)) qxn = 0.0;
                if (!std::isfinite(qyn)) qyn = 0.0;
                if (!(hn > 0.0)) { hn = 0.0; qxn = 0.0; qyn = 0.0; }
                else if (hn <= params.minDepth) { qxn = 0.0; qyn = 0.0; }
                h2[k] = hn; qx2[k] = qxn; qy2[k] = qyn;

                // suspended sediment: upwind concentration from old state
                auto conc = [&](int ii, int jj) {
                    if (params.oceanEdges && (ii < 0 || ii >= NX || jj < 0 || jj >= NY)) return 0.0;
                    ii = std::clamp(ii, 0, NX - 1); jj = std::clamp(jj, 0, NY - 1);
                    const size_t kk = static_cast<size_t>(jj) * NX + ii;
                    return h[kk] > params.minDepth ? sed[kk] / std::max(h[kk], 1e-6) : 0.0;
                };
                const double fhR = fhx[fxR], fhL = fhx[fxL];
                const double fzRt = fhz[fzR], fzLt = fhz[fzL];
                const double cR = fhR >= 0.0 ? conc(i, j) : conc(i + 1, j);
                const double cL = fhL >= 0.0 ? conc(i - 1, j) : conc(i, j);
                const double cU = fzRt >= 0.0 ? conc(i, j) : (j + 1 < NY ? conc(i, j + 1) : 0.0);
                const double cD = fzLt >= 0.0 ? conc(i, j - 1) : conc(i, j);
                const double sedFlux = (fhR * cR - fhL * cL) + (fzRt * cU - fzLt * cD);
                double sn = sed[k] - dtInvDx * sedFlux;
                if (!std::isfinite(sn)) sn = 0.0;
                sed2[k] = std::max(0.0, sn);
            }
        }
    });
    h.swap(h2); qx.swap(qx2); qy.swap(qy2); sed.swap(sed2);

    // 4) friction, wind stress, Smagorinsky SGS momentum diffusion, breaking diagnostics/TKE
    pool_->parallelFor(NY, [&](int j0, int j1) {
        for (int j = j0; j < j1; ++j) {
            for (int i = 0; i < NX; ++i) {
                const size_t k = static_cast<size_t>(j) * NX + i;
                const double hc = h[k];
                if (!(hc > params.minDepth)) {
                    qx2[k] = 0.0; qy2[k] = 0.0; ux_[k] = 0.0; vz_[k] = 0.0;
                    strain_[k] = 0.0; nuT_[k] = 1e-5; breakInt_[k] = 0.0; theta_[k] = 0.0;
                    continue;
                }
                const double h13 = std::cbrt(hc);
                double u = qx[k] / hc, v = qy[k] / hc;
                const double uBase = u, vBase = v;
                const double manning = std::max(params.friction * mat[k].manningMul, 1e-5);
                double speed = std::sqrt(u * u + v * v);
                // semi-implicit Manning bottom friction
                const double drag = gravity * manning * manning * speed / std::max(h13 * hc, 1e-8);
                const double fric = 1.0 / (1.0 + dt * drag);
                double qxn = qx[k] * fric, qyn = qy[k] * fric;
                if (!wakeGas_.empty() && hc > std::max(params.foamMinDepth, 0.02))
                    wakeGas_[k] += rockWakeGas(*this, i, j, k, hc, u, v, speed, dt * drag, fric);
                // wind stress
                const double wdx = std::sin(params.windAngle), wdz = std::cos(params.windAngle);
                const double tau = params.windDrag * RHO_AIR_OVER_WATER * params.windSpeed * params.windSpeed;
                qxn += dt * tau * wdx;
                qyn += dt * tau * wdz;

                // neighbour velocities (raw flux state)
                auto nU = [&](int ii, int jj, bool wantV) {
                    ii = std::clamp(ii, 0, NX - 1); jj = std::clamp(jj, 0, NY - 1);
                    const size_t kk = static_cast<size_t>(jj) * NX + ii;
                    if (!(h[kk] > params.minDepth)) return 0.0;
                    return wantV ? qy[kk] / h[kk] : qx[kk] / h[kk];
                };
                auto nH = [&](int ii, int jj) {
                    ii = std::clamp(ii, 0, NX - 1); jj = std::clamp(jj, 0, NY - 1);
                    return std::max(0.0, h[static_cast<size_t>(jj) * NX + ii]);
                };
                const double uL = nU(i - 1, j, false), uR = nU(i + 1, j, false);
                const double vL = nU(i - 1, j, true), vR = nU(i + 1, j, true);
                const double uD = nU(i, j - 1, false), uU = nU(i, j + 1, false);
                const double vD = nU(i, j - 1, true), vU = nU(i, j + 1, true);
                const double dudx = (uR - uL) / (2.0 * dx), dvdx = (vR - vL) / (2.0 * dx);
                const double dudz = (uU - uD) / (2.0 * dx), dvdz = (vU - vD) / (2.0 * dx);
                const double strain = std::sqrt(2.0 * (dudx * dudx + dvdz * dvdz) + (dudz + dvdx) * (dudz + dvdx));
                const double mixLen = params.turbCs * dx;
                const double nuT = mixLen * mixLen * strain * 4.0 + 1e-5;
                const double invDx2 = 1.0 / (dx * dx);
                const double hR = nH(i + 1, j), hL = nH(i - 1, j), hU = nH(i, j + 1), hD = nH(i, j - 1);
                const double uR2 = hR > params.minDepth ? uR : uBase;
                const double uL2 = hL > params.minDepth ? uL : uBase;
                const double uU2 = hU > params.minDepth ? uU : uBase;
                const double uD2 = hD > params.minDepth ? uD : uBase;
                const double vR2 = hR > params.minDepth ? vR : vBase;
                const double vL2 = hL > params.minDepth ? vL : vBase;
                const double vU2 = hU > params.minDepth ? vU : vBase;
                const double vD2 = hD > params.minDepth ? vD : vBase;
                // Same bounded face depth as the GPU near the wet/dry front.
                auto faceDepth = [hc](double hn) {
                    return std::min(0.5 * (hc + hn), 2.0 * std::min(hc, hn));
                };
                const double lapU = (faceDepth(hR) * (uR2 - uBase) - faceDepth(hL) * (uBase - uL2)
                                   + faceDepth(hU) * (uU2 - uBase) - faceDepth(hD) * (uBase - uD2)) * invDx2;
                const double lapV = (faceDepth(hR) * (vR2 - vBase) - faceDepth(hL) * (vBase - vL2)
                                   + faceDepth(hU) * (vU2 - vBase) - faceDepth(hD) * (vBase - vD2)) * invDx2;
                qxn += dt * nuT * lapU;
                qyn += dt * nuT * lapV;
                u = qxn / hc; v = qyn / hc;
                speed = std::sqrt(u * u + v * v);
                if (speed > params.maxSpeed) {
                    const double sc = params.maxSpeed / speed;
                    qxn *= sc; qyn *= sc; u *= sc; v *= sc; speed = params.maxSpeed;
                }
                qx2[k] = qxn; qy2[k] = qyn; ux_[k] = u; vz_[k] = v;
                strain_[k] = strain; nuT_[k] = nuT;
                // breaking and Shields diagnostics from new velocity / old neighbour fields
                const double Fr = speed / std::sqrt(gravity * std::max(hc, 1e-4));
                const double divU = (uR - uL) / (2.0 * dx) + (vU - vD) / (2.0 * dx);
                const double conv = std::max(0.0, -divU);
                const double zL = bed[static_cast<size_t>(j) * NX + std::clamp(i - 1, 0, NX - 1)];
                const double zR = bed[static_cast<size_t>(j) * NX + std::clamp(i + 1, 0, NX - 1)];
                const double zD = bed[static_cast<size_t>(std::clamp(j - 1, 0, NY - 1)) * NX + i];
                const double zU = bed[static_cast<size_t>(std::clamp(j + 1, 0, NY - 1)) * NX + i];
                const double slX = ((zR + hR) - (zL + hL)) / (2.0 * dx);
                const double slZ = ((zU + hU) - (zD + hD)) / (2.0 * dx);
                const double slopeEta = std::sqrt(slX * slX + slZ * slZ);
                const double steepBreak = sstep(0.08, 0.30, slopeEta) * (1.0 - sstep(1.8, 3.8, hc)) * sstep(0.05, 0.24, hc);
                breakInt_[k] = saturate(sstep(0.38, 1.00, Fr) * saturate(speed / 0.65) + conv * 0.45 + steepBreak * 0.85);
                theta_[k] = (manning * manning * speed * speed) /
                            std::max(SPEC_GRAV_MINUS1 * mat[k].d50 * std::max(h13, 1e-5), 1e-9);
            }
        }
    });
    qx.swap(qx2); qy.swap(qy2);

    // 5) closures: wetting/infiltration, TKE, sediment/Exner/shore state, foam (legacy branch), wading
    auto& wet = wetness; auto& comp = compaction; auto& arm = armour; auto& tk = tke; auto& str = stranded;
    const int canonical = params.canonical;
    const auto film = shoreFilmStep(dt, params.dryTau, canonical ? params.rainFlux : 0.0);
    // A closed-basin run with all water sinks disabled must retain thin sheets too.
    const bool sinksEnabled = params.infiltration > 0.0 || params.drainage > 0.0 || params.evaporation > 0.0;
    const int foamPop = params.foamPopulation ? 1 : 0;
    pool_->parallelFor(NY, [&](int j0, int j1) {
        for (int j = j0; j < j1; ++j) {
            for (int i = 0; i < NX; ++i) {
                const size_t k = static_cast<size_t>(j) * NX + i;
                double hc = std::max(0.0, h[k]);
                double qxc = qx[k], qyc = qy[k];
                double wetPrev = wet[k];
                double wetNew = wetPrev;
                double sedNew = sed[k];
                double dz = bed[k] - baseElev[k];
                double dzNew = dz;
                double compNew = comp[k], armNew = arm[k];
                if (sedNew > SED_CAP) {
                    const double excess = sedNew - SED_CAP;
                    sedNew = SED_CAP;
                    const double dzRaw0 = dz + excess / std::max(params.rhoBulk, 1.0);
                    const double dzC0 = clampd(dzRaw0, -std::max(params.maxDz, 0.01), std::max(params.maxDz, 0.01));
                    const double spill = (dzRaw0 - dzC0) * std::max(params.rhoBulk, 1.0);
                    dz = dzC0; dzNew = dz;
                    sedNew += spill;
                }
                const double matInf = std::max(params.infiltration * mat[k].infiltrationMul, 0.0);
                const double manning = std::max(params.friction * mat[k].manningMul, 1e-5);
                const double d50 = mat[k].d50;
                const bool rock = mat[k].rock;
                const bool erodible = mat[k].erodible && !rock;
                const bool gravel = mat[k].gravel;

                if (hc <= params.minDepth && qxc == 0.0 && qyc == 0.0 && sedNew <= 1e-15 &&
                    film.gain == 0.0 && wetPrev <= 1e-9 && str[k] <= 1e-15 && tk[k] <= 1e-15 && compNew <= 1e-9 &&
                    baseElev[k] > seaLevel + params.capillary + 0.01 && !params.wadeActive &&
                    (foamPop ? (g.Ft[k] + g.Fr[k] + g.Gb[k] <= 1e-16) : (g.foam[k] <= 1e-12))) {
                    h[k] = 0.0; qx[k] = 0.0; qy[k] = 0.0; wet[k] = 0.0; comp[k] = 0.0;
                    continue;
                }

                // ---- wetting / drying : infiltration into bed wetness + drainage/evaporation
                if (hc > params.minDepth) {
                    const double infRate = matInf * saturate(hc / INF_HREF);
                    const double storageRoom = std::max(0.0, 1.0 - wetNew) * WET_CAP;
                    const double infDepth = std::min(std::min(hc, infRate * dt), storageRoom);
                    if (infDepth > 0.0) {
                        hc -= infDepth;
                        wetNew = std::min(1.0, wetNew + infDepth / WET_CAP);
                    }
                    // Capillary film drainage for thin backwash sheets (seconds, not minutes)
                    if (sinksEnabled && hc > 0.0 && hc < 0.05) {
                        const double filmK = 0.70 * saturate(1.0 - hc / 0.05);
                        const double drain = hc * (1.0 - std::exp(-filmK * dt));
                        const double room = std::max(0.0, 1.0 - wetNew) * WET_CAP;
                        const double sink = std::min(drain, room);
                        hc -= drain; // excess beyond bed storage percolates deeper/returns to groundwater
                        wetNew = std::min(1.0, wetNew + sink / WET_CAP);
                        if (hc < 2e-4) hc = 0.0;
                    }
                }
                // Remove the infiltrated fraction of momentum with the water.
                if (hc < h[k]) {
                    const double retained = hc / h[k];
                    qxc *= retained;
                    qyc *= retained;
                }
                if (!std::isfinite(wetNew)) wetNew = 0.0;
                wetNew = clampd(wetNew * std::exp(-(params.drainage + params.evaporation) * dt), 0.0, 1.0);
                if (!(hc > params.minDepth)) { if (!(hc > 0.0)) hc = 0.0; qxc = 0.0; qyc = 0.0; }

                // ---- TKE
                double speed = 0.0;
                if (hc > params.minDepth) speed = std::sqrt(qxc * qxc + qyc * qyc) / hc;
                double kNew = tk[k];
                if (hc > params.minDepth) {
                    const double h13 = std::cbrt(std::max(hc, 1e-8));
                    const double pShear = 3.0 * nuT_[k] * strain_[k] * strain_[k];
                    const double pBreak = 0.05 * breakInt_[k] * gravity * speed;
                    const double pFric = 0.02 * gravity * manning * manning * speed * speed * speed / std::max(h13, 1e-4);
                    kNew += dt * (pShear + pBreak + pFric - params.turbDamp * kNew);
                } else {
                    kNew *= std::exp(-std::max(params.turbDamp, 0.05) * dt);
                }
                kNew = clampd(safeVal(kNew) * 0.5, 0.0, 4.0);

                // ---- sediment + canonical Exner shore state
                double eroDepth = 0.0, depMass = 0.0;
                if (canonical) {
                    const double sea = seaLevel;
                    const double maxDz = std::max(params.maxDz, 0.0);
                    const double rhoBulk = std::max(params.rhoBulk, 1.0);
                    if (hc > params.minDepth) {
                        const double hEff = std::max(hc, 0.02);
                        const double speedS = std::min(std::sqrt(qxc * qxc + qyc * qyc) / std::max(hc, 1e-4), 4.0);
                        const double uEff2 = std::min(speedS * speedS + 1.2 * kNew, 16.0);
                        const double h13 = std::cbrt(hEff);
                        double thetaS = (manning * manning * uEff2) /
                                        std::max(SPEC_GRAV_MINUS1 * d50 * std::max(h13, 1e-5), 1e-9);
                        thetaS = std::min(thetaS, 8.0);
                        const double initMob = erodible ? (gravel ? params.mobileDepth * 0.22 : params.mobileDepth) : 0.0;
                        const double invDepth = std::max(0.0, initMob + dz);
                        double eroMass = 0.0;
                        if (erodible && invDepth > 0.0) {
                            const double excess = saturate((thetaS - params.shoreShieldsCrit) / params.shoreShieldsCrit);
                            const double mobil = excess * (1.0 + 0.25 * excess);
                            const double er = params.exnerErode * mobil * (1.0 - 0.75 * armNew) * (gravel ? 0.55 : 1.0);
                            eroDepth = std::min(er * dt, invDepth);
                            eroMass = eroDepth * rhoBulk;
                            const double room = std::max(0.0, SED_CAP - sedNew);
                            if (eroMass > room) { eroMass = room; eroDepth = eroMass / rhoBulk; }
                        }
                        const double depRateMass = params.settling * (sedNew / std::max(hc, 0.02)) * params.exnerDeposit * saturate(hc / (hc + 0.01));
                        depMass = std::min(sedNew + eroMass, depRateMass * dt);
                        double s = sedNew + eroMass - depMass;
                        if (s > SED_CAP) {
                            double excessSed = s - SED_CAP;
                            const double cut = std::min(excessSed, eroMass);
                            eroMass -= cut;
                            eroDepth = eroMass / rhoBulk;
                            excessSed -= cut;
                            s = SED_CAP;
                            depMass += excessSed;
                        }
                        sedNew = clampd(s, 0.0, SED_CAP);
                        const double dzRaw = dz - eroDepth + depMass / rhoBulk;
                        const double dzClamped = clampd(dzRaw, -maxDz, maxDz);
                        const double massDelta = (dzRaw - dzClamped) * rhoBulk;
                        sedNew = clampd(sedNew - massDelta, 0.0, SED_CAP);
                        dzNew = dzClamped;
                    } else if (sedNew > 0.0) {
                        const double frac = 1.0 - std::exp(-std::max(2.0 * params.exnerDeposit, 0.1) * dt);
                        depMass = std::min(sedNew, sedNew * frac);
                        sedNew = clampd(sedNew - depMass, 0.0, SED_CAP);
                        const double dzRaw = dz + depMass / rhoBulk;
                        const double dzClamped = clampd(dzRaw, -maxDz, maxDz);
                        const double massDelta = (dzRaw - dzClamped) * rhoBulk;
                        sedNew = clampd(sedNew - massDelta, 0.0, SED_CAP);
                        dzNew = dzClamped;
                    }
                    // armouring
                    if (gravel) armNew = std::max(armNew, 0.35);
                    if (erodible) {
                        if (eroDepth > 0.0 && dt > 0.0) {
                            const double rateNorm = saturate((eroDepth / dt) / std::max(params.exnerErode, 1e-6));
                            armNew = std::min(1.0, armNew + dt * params.armourRate * 1.5 * rateNorm * (1.0 - armNew));
                        }
                        const double wetNow = std::max(wetPrev, hc > params.minDepth ? 1.0 : 0.0);
                        if (hc <= params.minDepth && wetNow < 0.18 && params.windSpeed > 0.05) {
                            const double uStar = std::sqrt(std::max(params.windDrag, 1e-6)) * params.windSpeed;
                            const double uStarThr = 0.18 * std::sqrt(std::max(d50, 5e-5) / 2.5e-4) * std::sqrt(1.0 + 1.5 * wetNow);
                            if (uStar > uStarThr) {
                                const double windDrive = (uStar / std::max(uStarThr, 1e-3) - 1.0) * saturate(1.0 - wetNow / 0.18);
                                armNew = std::min(1.0, armNew + dt * params.armourRate * 0.6 * windDrive * (1.0 - armNew));
                            }
                        }
                        if (depMass > 0.0 && dt > 0.0) {
                            const double depRate = saturate((depMass / rhoBulk / dt) / std::max(params.exnerErode, 1e-6));
                            armNew = std::max(0.0, armNew - dt * params.armourRate * 0.5 * depRate * (0.25 + armNew));
                        }
                    }
                    armNew = clampd(armNew, 0.0, 1.0);
                    // compaction
                    compNew *= std::exp(-dt * 1e-4);
                    if (hc > params.minDepth) compNew = saturate(compNew + dt * params.compactRate * 0.15 * saturate(hc / 0.4) * (1.0 - compNew));
                    compNew = clampd(compNew, 0.0, 1.0);
                    // canonical wetness memory + capillary fringe
                    double wetFinal = wetNew;
                    if (hc > 0.0005) wetFinal = std::max(wetFinal, 0.98);
                    wetFinal = std::max(wetFinal, wetPrev * film.retention + film.gain);
                    const double zbNew = baseElev[k] + dzNew;
                    const double capWet = saturate(1.0 - (zbNew - sea) / std::max(params.capillary, 1e-4));
                    wetFinal = std::max(wetFinal, capWet);
                    wetNew = clampd(wetFinal, 0.0, 1.0);
                } else {
                    // legacy non-canonical local sediment exchange
                    if (hc > params.minDepth) {
                        const double theta = theta_[k];
                        const double erodeRate = params.sedimentErode * saturate((theta - params.shieldsCrit) / params.shieldsCrit) * 0.05 * saturate(hc / 0.05);
                        const double depRate = params.sedimentDeposit * params.settling * (sedNew / std::max(hc, 0.02));
                        sedNew = clampd(safeVal(sedNew + dt * (erodeRate - depRate)), 0.0, SED_CAP);
                    } else {
                        sedNew = clampd(safeVal(sedNew * std::exp(-dt * 2.0)), 0.0, SED_CAP);
                    }
                    armNew = clampd(armNew, 0.0, 1.0);
                    compNew = clampd(compNew, 0.0, 1.0);
                }

                // ---- legacy scalar foam closure (population branch is stepped by FluidGrid2D::stepFoam)
                if (!foamPop) {
                    double F = clampd(safeVal(g.foam[k]), 0.0, params.foamMax);
                    double strandNew = str[k];
                    const double smax = 0.08 * params.foamMax;
                    if (hc < params.foamMinDepth) {
                        const double frac = 1.0 - std::exp(-params.foamStrand * 1.1 * dt);
                        const double df = std::min(clampd(F, 0.0, params.foamMax), std::max(0.0, smax - strandNew)) * frac;
                        F -= df;
                        strandNew = std::min(smax, strandNew + df);
                    } else {
                        const double frac = 1.0 - std::exp(-params.foamStrand * 1.6 * dt);
                        const double de = strandNew * frac;
                        strandNew -= de;
                        F += de;
                        const double gen = params.foamGen * (1.20 * breakInt_[k] * saturate(speed / 1.2)
                                         + 0.010 * std::sqrt(std::max(kNew - 0.02, 0.0)));
                        F += dt * gen;
                    }
                    F = clampd(safeVal(F), 0.0, params.foamMax);
                    F *= std::exp(-params.foamDecay * dt);
                    strandNew = clampd(safeVal(strandNew) * std::exp(-params.foamDecay * 0.75 * dt), 0.0, smax);
                    g.foam[k] = F; str[k] = strandNew;
                }

                // ---- live player wading / footstep pressure pulse (zero unless walking)
                if (params.wadeActive && hc > params.minDepth) {
                    const double cxp = x0 + (static_cast<double>(i) + 0.5) * dx;
                    const double czp = z0 + (static_cast<double>(j) + 0.5) * dx;
                    const double rpx = cxp - params.playerX, rpz = czp - params.playerZ;
                    const double d2p = rpx * rpx + rpz * rpz;
                    const double R = std::max(params.playerRadius, 0.05);
                    const double R2 = R * R;
                    if (d2p < R2 * 10.0) {
                        const double rr = std::sqrt(std::max(d2p, 1e-8));
                        const double rdx = d2p > 1e-10 ? rpx / rr : 0.0;
                        const double rdz = d2p > 1e-10 ? rpz / rr : 0.0;
                        const double inside = saturate(1.0 - rr / R);
                        const double falloff = std::exp(-d2p / std::max(R2, 1e-4));
                        const double pspeed = std::sqrt(params.playerVX * params.playerVX + params.playerVZ * params.playerVZ);
                        const double ucX = qxc / std::max(hc, 1e-4), ucZ = qyc / std::max(hc, 1e-4);
                        double ax = (params.playerVX - ucX) * (inside * 2.6 + falloff * 0.7);
                        double az = (params.playerVZ - ucZ) * (inside * 2.6 + falloff * 0.7);
                        const double ahead = saturate((rdx * params.playerVX + rdz * params.playerVZ) / std::max(pspeed, 0.05));
                        ax += rdx * ahead * pspeed * falloff * 1.1;
                        az += rdz * ahead * pspeed * falloff * 1.1;
                        qxc += hc * ax * dt;
                        qyc += hc * az * dt;
                        const double dragB = 1.0 / (1.0 + dt * (inside * 6.0 + falloff * 1.2));
                        qxc *= dragB; qyc *= dragB;
                        if (params.footImpulse > 0.0 && substepIndex == 0) {
                            const double rs = rr / 0.55;
                            const double rsr = (rs - 1.15) / 0.32;
                            const double bump = std::exp(-rs * rs * 2.2) - 0.32 * std::exp(-rsr * rsr);
                            // Pressure is a momentum source. Continuity alone changes h.
                            const double cwave = std::sqrt(gravity * std::max(hc, 1e-3));
                            qxc += rdx * params.footImpulse * 0.020 * bump * cwave;
                            qyc += rdz * params.footImpulse * 0.020 * bump * cwave;
                        }
                    }
                }

                // final sanitise and write
                hc = (std::isfinite(hc) && std::fabs(hc) < 1e6) ? std::max(hc, 0.0) : 0.0;
                qxc = (std::isfinite(qxc) && std::fabs(qxc) < 1e9) ? qxc : 0.0;
                qyc = (std::isfinite(qyc) && std::fabs(qyc) < 1e9) ? qyc : 0.0;
                if (hc <= 0.0) { hc = 0.0; qxc = 0.0; qyc = 0.0; }
                h[k] = hc; qx[k] = qxc; qy[k] = qyc;
                wet[k] = wetNew; sed[k] = sedNew; tk[k] = kNew;
                comp[k] = compNew; arm[k] = armNew;
                bed[k] = baseElev[k] + dzNew;
                // keep g.foam legacy scalar coherent for population branch after foam step below
            }
        }
    });
    grid->simTime += dt;
}

void CoastalSim::updateFoamAndStranding(double dt) {
    FluidGrid2D& g = *grid;
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    if (params.foamPopulation) {
        // sync new-engine foam population parameters
        // CPU stepFoam source has no foamGen prefactor; apply the same effective scaling as GPU FoamUB.
        g.foamCBrk = 0.2 * std::max(0.0, params.foamCBrk);
        g.foamKThick = std::max(0.0, params.foamKThick0);
        g.foamKRaft = std::max(0.0, params.foamKRaft);
        g.foamRaftYield = clampd(params.foamRaftYield, 0.0, 1.0);
        g.foamSubFrac = clampd(params.foamSubFrac, 0.0, 1.0);
        g.foamAInjSub = clampd(params.foamAInjSub, 1e-5, 2e-3);
        g.foamAInjSurf = clampd(params.foamAInjSurf, 2e-5, 4e-3);
        g.foamKEp = std::max(0.0, params.foamKEp);
        g.foamAMin = std::max(1e-6, params.foamAMin);
        g.foamFTMax = std::max(0.0, params.foamFTMax);
        g.foamFRMax = std::max(0.0, params.foamFRMax);
        g.foamGBMax = std::max(0.0, params.foamGBMax);
        g.foamNSMax = std::max(1e6, params.foamNsMax);
        g.foamSources = params.foamGen > 0.0;
        g.stepFoam(dt,foamDx,foamDz,std::max(1.0,params.foamAgeMax));

        const double strandCap = 0.08 * params.foamMax;
        const double S_STRAND = std::max(params.foamStrandScale, 1e-4);
        const double k_strand = params.foamKStrandMul * params.foamKRaft;
        const double advMax = std::max(1.0,params.foamAdvMax);
        // Wind supplies a potential area, not gas at every wet point. A
        // resolved moving breaker overturns a 3 mm gas layer in 0.5 s.
        double windRate = 0.0;
        if (params.foamGen > 0.0 && params.windSpeed > 8.0 && params.foamCWind > 0.0) {
            const double W = saturate(3.84e-6 * std::pow(params.windSpeed,3.41));
            const double area = std::max(W-0.01,0.0) * saturate((params.windSpeed-8.0)/12.0);
            // The excess area is conditional on the cell being a breaker.
            // A 3% lower bound avoids magnifying the onset in light winds.
            const double fraction = area / std::max(W,0.03);
            windRate = (params.foamGen/0.25) * params.foamCWind * fraction * (0.003/0.5);
        }
        for (size_t k = 0; k < n; ++k) {
            double Ft = std::max(0.0, g.Ft[k]), Fr = std::max(0.0, g.Fr[k]);
            double Gb = std::max(0.0, g.Gb[k]), Nb = std::max(0.0, g.Nb[k]), Ns = std::max(0.0, g.Ns[k]);
            const double hc = std::max(0.0, g.h[k]);
            double strandNew = safeVal(stranded[k]);
            const double u = hc > 1e-6 ? g.qx[k] / hc : 0.0;
            const double v = hc > 1e-6 ? g.qy[k] / hc : 0.0;
            if (hc < params.foamMinDepth) {
                if (params.foamStrand > 0.0) {
                    const double frac = 1.0 - std::exp(-std::max(params.foamStrand, 0.0) * 1.1 * dt);
                    const double surf = Ft + Fr + Gb;
                    const double want = frac * surf;
                    const double roomU = std::max(0.0, strandCap - strandNew);
                    const double addU = std::min(want / S_STRAND, roomU);
                    const double dF = addU * S_STRAND;
                    if (surf > 1e-15 && dF > 0.0) {
                        const double sc = std::max(0.0, 1.0 - dF / surf);
                        Ft *= sc; Fr *= sc; Gb *= sc; Nb *= sc; Ns *= sc;
                    }
                    strandNew += addU;
                }
            } else {
                const double frac = 1.0 - std::exp(-std::max(params.foamStrand, 0.0) * 1.6 * dt);
                const double de = frac * std::max(strandNew, 0.0);
                strandNew -= de;
                const double dF_in = de * S_STRAND;
                Ft += 0.30 * dF_in;
                Fr += 0.70 * dF_in;
                const double aS = clampd(foamRadiusFrom(Ft + Fr, Ns), 1e-4, 4e-3);
                const double aR = std::max(0.5 * aS, 1e-5);
                Ns += dF_in / (FOUR_PI_3 * aR * aR * aR);
            }
            strandNew *= std::exp(-std::max(k_strand, 0.0) * dt);
            strandNew = clampd(strandNew, 0.0, strandCap);

            if (windRate > 0.0 && breakInt_[k] > 0.07 && hc > 0.02) {
                const double active = sstep(0.07,0.24,breakInt_[k]) * sstep(0.02,0.06,hc)
                                    * saturate(std::sqrt(u*u+v*v)/0.65);
                const double S_wind = windRate*active;
                const double dFt = (1.0 - g.foamSubFrac) * S_wind * dt;
                const double dGb = g.foamSubFrac * S_wind * dt;
                if (dFt > 0.0) {
                    const double keep = (Ft+Fr)/(Ft+Fr+dFt);
                    foamDx[k] *= keep; foamDz[k] *= keep;
                    g.foamAge[k] = keep*g.foamAge[k] + (1.0-keep)*dt;
                }
                Ft += dFt; Gb += dGb;
                Ns += dFt / (FOUR_PI_3 * std::pow(g.foamAInjSurf, 3.0));
                Nb += dGb / (FOUR_PI_3 * std::pow(g.foamAInjSub, 3.0));
            }
            if (!wakeGas_.empty() && wakeGas_[k] > 0.0 && hc > std::max(params.foamMinDepth, 0.02)) {
                // Clip the incoming number and gas together, without displacing
                // any previous bubbles or resetting their material coordinates.
                const double vs = FOUR_PI_3 * std::pow(g.foamAInjSurf, 3.0);
                const double vb = FOUR_PI_3 * std::pow(g.foamAInjSub, 3.0);
                const double dFt = std::max(0.0, std::min({(1.0-g.foamSubFrac)*wakeGas_[k],
                    g.foamFTMax-Ft, (g.foamNSMax-Ns)*vs}));
                const double dGb = std::max(0.0, std::min({g.foamSubFrac*wakeGas_[k],
                    g.foamGBMax-Gb, (g.foamNSMax-Nb)*vb}));
                if (dFt > 0.0) {
                    const double keep = (Ft+Fr)/(Ft+Fr+dFt);
                    foamDx[k] *= keep; foamDz[k] *= keep;
                    g.foamAge[k] = keep*g.foamAge[k] + (1.0-keep)*dt;
                }
                Ft += dFt; Gb += dGb; Ns += dFt/vs; Nb += dGb/vb;
            }
            Ft = clampd(safeVal(Ft), 0.0, g.foamFTMax);
            Fr = clampd(safeVal(Fr), 0.0, g.foamFRMax);
            Gb = clampd(safeVal(Gb), 0.0, g.foamGBMax);
            if (Gb <= 1e-14) { Gb = 0.0; Nb = 0.0; }
            Nb = clampd(safeVal(Nb), 0.0, g.foamNSMax);
            Ns = clampd(safeVal(Ns), 0.0, g.foamNSMax);
            g.Ft[k] = Ft; g.Fr[k] = Fr; g.Gb[k] = Gb; g.Nb[k] = Nb; g.Ns[k] = Ns;
            g.foam[k] = clampd((Ft + Fr) / 0.0035, 0.0, 1.0);
            stranded[k] = strandNew;
            foamDx[k] = clampd(safeVal(foamDx[k]),-advMax,advMax);
            foamDz[k] = clampd(safeVal(foamDz[k]),-advMax,advMax);
        }
    } else {
        // legacy scalar branch already updated per substep; keep stranding decayed
        for (size_t k = 0; k < n; ++k) {
            g.Ft[k] = g.Fr[k] = g.Gb[k] = g.Nb[k] = g.Ns[k] = g.foamAge[k] = 0.0;
            stranded[k] = clampd(safeVal(stranded[k]), 0.0, 0.08 * params.foamMax);
        }
    }
}

// ---------------------------------------------------------------- public step / diagnostics
void CoastalSim::step(double frameDt, double time) {
    if (!grid || !(frameDt > 0.0)) return;
    // Scatter drag to the four neighbouring cell centres. Truncate at
    // dry cells and domain boundaries, preserving the existing speed limit.
    for (const auto& r : params.reactions) {
        scatterImpulse(r,x0,z0,cell,nx,ny,[&](int i,int j,double dx,double dz,double gas,double bubbles){
            const int k = j*nx+i;
            if(grid->h[k]<=params.minDepth) return;
            if(gas>0 && params.foamPopulation){
                const double retained=std::clamp((params.foamGBMax-grid->Gb[k])/gas,0.,1.);
                grid->Gb[k]+=gas*retained;
                grid->Nb[k]+=bubbles*retained;
            }
            auto& qx = grid->qx[k];
            auto& qz = grid->qy[k];
            qx += dx;
            qz += dz;
            double limit = grid->h[k]*params.maxSpeed;
            double flux = std::hypot(qx,qz);
            if (flux>limit && flux>0) { qx*=limit/flux; qz*=limit/flux; }
        });
    }
    params.reactions.clear();
    grid->manning = params.friction;
    grid->windDrag = params.windDrag;
    const int requested = std::max(1, static_cast<int>(std::llround(params.substeps)));
    double cflT = 0.42 * cell / std::max(grid->maxWaveSpeed(), 1e-6);
    int nsub = std::max(requested, static_cast<int>(std::ceil(frameDt / std::max(cflT, 1e-6) - 1e-6)));
    nsub = std::clamp(nsub, 1, 64);
    const double dtSub = frameDt / nsub;
    // Foam population transport runs once per CPU frame. Integrate the
    // energy removed at each hydraulic substep, even for adaptive CFL.
    if (params.canonical && params.foamPopulation && params.foamGen > 0.0 &&
        params.foamCRock > 0.0 && params.friction > 0.0)
        wakeGas_.assign(grid->h.size(), 0.0);
    else
        wakeGas_.clear();
    for (int s = 0; s < nsub; ++s) {
        const double tw = time - frameDt + (s + 1) * dtSub;
        substep(dtSub, tw, s, dtSub);
    }
    updateFoamAndStranding(frameDt);
    // Strict finite / bound checks: any poisoned cell is quarantined to a safe state and counted.
    {
        const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
        for (size_t k = 0; k < n; ++k) {
            bool bad = false;
            if (!std::isfinite(grid->h[k]) || grid->h[k] < -1e-9 || grid->h[k] > 1e4) bad = true;
            if (!std::isfinite(grid->qx[k]) || !std::isfinite(grid->qy[k]) || std::fabs(grid->qx[k]) > 1e9 || std::fabs(grid->qy[k]) > 1e9) bad = true;
            if (!std::isfinite(grid->Ft[k]) || !std::isfinite(grid->Fr[k]) || !std::isfinite(grid->Gb[k]) || !std::isfinite(grid->Nb[k]) || !std::isfinite(grid->Ns[k])) bad = true;
            if (!std::isfinite(wetness[k]) || !std::isfinite(sediment[k]) || !std::isfinite(tke[k]) || !std::isfinite(compaction[k]) || !std::isfinite(armour[k]) || !std::isfinite(grid->bed[k])) bad = true;
            if (bad) {
                ++stabilityClamps;
                if (!std::isfinite(grid->h[k]) || grid->h[k] < 0.0 || grid->h[k] > 1e4) grid->h[k] = 0.0;
                if (!std::isfinite(grid->qx[k]) || std::fabs(grid->qx[k]) > 1e9) grid->qx[k] = 0.0;
                if (!std::isfinite(grid->qy[k]) || std::fabs(grid->qy[k]) > 1e9) grid->qy[k] = 0.0;
                if (!std::isfinite(grid->Ft[k])) grid->Ft[k] = 0.0;
                if (!std::isfinite(grid->Fr[k])) grid->Fr[k] = 0.0;
                if (!std::isfinite(grid->Gb[k])) grid->Gb[k] = 0.0;
                if (!std::isfinite(grid->Nb[k])) grid->Nb[k] = 0.0;
                if (!std::isfinite(grid->Ns[k])) grid->Ns[k] = 0.0;
                if (!std::isfinite(wetness[k])) wetness[k] = 0.0;
                if (!std::isfinite(sediment[k])) sediment[k] = 0.0;
                if (!std::isfinite(tke[k])) tke[k] = 0.0;
                if (!std::isfinite(compaction[k])) compaction[k] = 0.0;
                if (!std::isfinite(armour[k])) armour[k] = 0.0;
                if (!std::isfinite(grid->bed[k])) grid->bed[k] = baseElev[k];
                grid->foam[k] = clampd(safeVal(grid->foam[k]), 0.0, 1.0);
            }
        }
        if (stabilityClamps > 0 && (stabilityClamps % 1000) == 1)
            std::fprintf(stderr, "[coast] stability clamp events=%llu\n", (unsigned long long)stabilityClamps);
    }
    simTime_ += frameDt;
    grid->simTime = simTime_;
}

double CoastalSim::volume() const {
    if (!grid) return 0.0;
    double v = 0.0;
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    for (size_t k = 0; k < n; ++k) v += std::max(0.0, grid->h[k]) * cell * cell;
    return v;
}
double CoastalSim::maxDepth() const {
    double m = 0.0;
    if (grid) for (double d : grid->h) m = std::max(m, d);
    return m;
}
double CoastalSim::maxSpeed() const {
    double m = 0.0;
    if (!grid) return 0.0;
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    for (size_t k = 0; k < n; ++k) {
        const double hh = grid->h[k];
        if (hh > params.minDepth) {
            m = std::max(m, std::sqrt(grid->qx[k] * grid->qx[k] + grid->qy[k] * grid->qy[k]) / hh);
        }
    }
    return m;
}
int CoastalSim::wetCells() const {
    int c = 0;
    if (!grid) return 0;
    for (size_t k = 0; k < grid->h.size(); ++k) if (grid->h[k] > 1e-3) ++c;
    return c;
}
double CoastalSim::foamAirVolume() const {
    return grid ? grid->foamAirVolumeM3() : 0.0;
}

} // namespace tl::phys
