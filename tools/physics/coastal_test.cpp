// Quantitative verification suite for the engine-owned coastal physics (CoastalSim).
// Build: zig c++ -std=c++20 -O2 -Wall -Wextra -I src tools/physics/coastal_test.cpp \
//        src/physics/engine/*.cpp src/physics/*.cpp -o build/coastal_test.exe
#include "physics/engine/coastal.h"
#include "core/precipitation.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

using namespace tl::phys;

namespace {
int gPass = 0, gFail = 0;
constexpr double PI = 3.14159265358979323846;
void check(bool ok, const char* name, double value = 0.0, const char* unit = "") {
    if (ok) { ++gPass; std::printf("[PASS] %-48s % .6e %s\n", name, value, unit); }
    else { ++gFail; std::printf("[FAIL] %-48s % .6e %s\n", name, value, unit); }
}
uint64_t hashSim(const CoastalSim& s) {
    uint64_t hsh = 1469598103934665603ull;
    auto mix = [&](const std::vector<double>& v) {
        for (double d : v) {
            uint64_t b = 0;
            std::memcpy(&b, &d, sizeof(double));
            hsh ^= b; hsh *= 1099511628211ull;
        }
    };
    if (s.grid) { mix(s.grid->h); mix(s.grid->qx); mix(s.grid->qy); mix(s.grid->Ft); mix(s.grid->Fr); }
    return hsh;
}
bool allFinite(const CoastalSim& s) {
    if (!s.grid) return false;
    for (size_t k = 0; k < s.grid->h.size(); ++k) {
        if (!std::isfinite(s.grid->h[k]) || !std::isfinite(s.grid->qx[k]) || !std::isfinite(s.grid->qy[k])) return false;
    }
    return true;
}

void testLakeAtRest() {
    const int nx = 48, ny = 24;
    const double x0 = 0.0, z0 = 0.0, cell = 1.0;
    std::vector<double> elev(nx * ny);
    std::vector<CoastalMaterial> mats(nx * ny);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) elev[j * nx + i] = 0.15 * j;
    CoastalSim sim;
    sim.params.substeps = 1; sim.params.windSpeed = 0.0; sim.params.foamGen = 0.0;
    sim.params.infiltration = 0.0; sim.params.evaporation = 0.0; sim.params.drainage = 0.0;
    sim.init(nx, ny, x0, z0, cell, 9.81, elev, mats, 0.0);
    const double eta = 2.0;
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const size_t k = (size_t)j * nx + i;
        sim.grid->h[k] = std::max(0.0, eta - elev[k]);
        sim.grid->qx[k] = sim.grid->qy[k] = 0.0;
        sim.wetness[k] = sim.grid->h[k] > 0.0 ? 1.0 : 0.0;
    }
    const double v0 = sim.volume();
    for (int n = 0; n < 10; ++n) sim.step(1.0 / 30.0, n / 30.0);
    double maxq = 0.0, maxdh = 0.0;
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const size_t k = (size_t)j * nx + i;
        maxq = std::max(maxq, std::max(std::fabs(sim.grid->qx[k]), std::fabs(sim.grid->qy[k])));
        maxdh = std::max(maxdh, std::fabs(sim.grid->h[k] - std::max(0.0, eta - elev[k])));
    }
    const double drift = std::fabs(sim.volume() - v0) / v0;
    check(maxq < 1e-3, "well-balanced lake at rest: no spurious momentum", maxq, "m^2/s");
    check(maxdh < 1e-3, "well-balanced lake at rest: depth preserved", maxdh, "m");
    check(drift < 1e-5, "lake at rest: volume conserved", drift, "rel");
}

void testContactForcing() {
    constexpr int n=24;
    CoastalSim sim;
    sim.init(n,n,0,0,0.25,9.81,std::vector<double>(n*n,-1.0),std::vector<CoastalMaterial>(n*n),0);
    auto& p=sim.params;
    p.evaporation=p.infiltration=p.windSpeed=p.drainage=p.friction=0;
    for(double& h : sim.grid->h) h=1;
    const double volume=sim.volume();
    p.reactions.push_back({3.02,3.06,1,-0.4,2.5});
    sim.step(0.0001,0.0001);
    double x=0,z=0;
    for(double q : sim.grid->qx) x += 1025*sim.cell*sim.cell*q;
    for(double q : sim.grid->qy) z += 1025*sim.cell*sim.cell*q;
    check(p.reactions.empty() && std::abs(x-1)<1e-5 && std::abs(z+0.4)<1e-5,
          "wet interior receives one reaction impulse",x,"N s");
    p.playerX=p.playerZ=3;
    p.wadeActive=true;
    p.footImpulse=1;
    sim.step(0.001,0.0011);
    check(std::abs(sim.volume()-volume)<1e-8,"foot pressure adds no water",sim.volume()-volume,"m3");
}

void testRainFilm() {
    // High, initially dry ground isolates the surface film from capillary rise and swash.
    constexpr int nx = 16, ny = 8;
    const std::vector<double> elev(nx * ny, 2.0);
    const std::vector<CoastalMaterial> mats(nx * ny);
    CoastalSim sim;
    sim.init(nx, ny, 0, 0, 1.0, 9.81, elev, mats, 0.0);
    sim.params.canonical = 1;
    sim.params.drainage = 0.02;
    sim.params.evaporation = 0.004;
    sim.params.dryTau = 45.0;
    const tl::Precipitation snow{1.0f, -5.0f, 1.0f};
    const tl::Precipitation rain{1.0f, 15.0f, 0.0f};
    sim.params.rainFlux = snow.liquid() * tl::Precipitation::maxFlux;
    sim.step(0.02, 0.0);
    check(*std::max_element(sim.wetness.begin(), sim.wetness.end()) == 0.0,
          "frozen precipitation leaves the liquid film dry");
    sim.params.rainFlux = rain.liquid() * tl::Precipitation::maxFlux;
    for (int n = 0; n < 25; ++n) sim.step(0.02, (n + 1) * 0.02);
    const double source = sim.params.rainFlux / 0.25;
    const double rate = source + 1.0 / sim.params.dryTau;
    const double expected = source / rate * (1.0 - std::exp(-0.5 * rate));
    const auto [lo, hi] = std::minmax_element(sim.wetness.begin(), sim.wetness.end());
    check(*lo > 0.0 && *hi < 1.0 && std::fabs(*lo - expected) < 1e-10 && std::fabs(*hi - expected) < 1e-10,
          "rain wets every exposed cell at the expected rate", *lo);
    check(sim.volume() == 0.0 && sim.maxSpeed() == 0.0, "rain film does not create spurious wave motion");
    sim.params.rainFlux = 0.0;
    sim.step(0.02, 0.52);
    const double after = sim.wetness.front();
    check(after > 0.0 && after < expected && std::fabs(after - expected * std::exp(-0.02 / sim.params.dryTau)) < 1e-10,
          "film persists and dries after the rain stops", after);
}

void testFilmMomentum() {
    constexpr int nx = 16, ny = 8;
    const std::vector<double> elev(nx * ny, 2.0);
    const std::vector<CoastalMaterial> mats(nx * ny);
    CoastalSim sim;
    sim.params.substeps = 1;
    sim.params.windSpeed = 0.0;
    sim.params.friction = 0.0;
    sim.params.infiltration = 0.01;
    sim.init(nx, ny, 0, 0, 1.0, 9.81, elev, mats, 0.0);
    // A uniform thin sheet isolates water removal from horizontal flux gradients.
    constexpr double depth = 0.025, speed = 0.9;
    std::fill(sim.grid->h.begin(), sim.grid->h.end(), depth);
    std::fill(sim.grid->qy.begin(), sim.grid->qy.end(), depth * speed);
    sim.step(0.01, 0.0);
    constexpr int center = (ny / 2) * nx + nx / 2;
    const double h = sim.grid->h[center];
    const double v = h > 0.0 ? sim.grid->qy[center] / h : 0.0;
    check(h < depth && sim.wetness[center] > 0.0 && std::fabs(v - speed) < 1e-8,
          "infiltration removes water without accelerating flow", v, "m/s");
}

void testDamBreak() {
    const int nx = 64, ny = 16;
    std::vector<double> elev(nx * ny, 0.0);
    std::vector<CoastalMaterial> mats(nx * ny);
    CoastalSim sim;
    sim.params.substeps = 1; sim.params.windSpeed = 0.0; sim.params.foamGen = 0.0;
    sim.params.infiltration = 0.0; sim.params.evaporation = 0.0; sim.params.drainage = 0.0;
    sim.init(nx, ny, 0.0, 0.0, 1.0, 9.81, elev, mats, 0.0);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const size_t k = (size_t)j * nx + i;
        sim.grid->h[k] = (i < 32) ? 1.0 : 0.0;
    }
    const double v0 = sim.volume();
    for (int n = 0; n < 30; ++n) sim.step(1.0 / 30.0, n / 30.0);
    double v1 = sim.volume(), rightMax = 0.0, hmax = 0.0, hmin = 1e9;
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const double h = sim.grid->h[(size_t)j * nx + i];
        hmax = std::max(hmax, h); hmin = std::min(hmin, h);
        if (i >= 32) rightMax = std::max(rightMax, h);
    }
    const double drift = std::fabs(v1 - v0) / v0;
    check(drift < 1e-8, "dam break: global volume conservation", drift, "rel");
    check(rightMax > 0.05, "dam break: wave front reaches dry section", rightMax, "m");
    check(hmax <= 1.2 && hmin >= 0.0 && allFinite(sim), "dam break: bounded finite solution", hmax, "m");
}

// A monochromatic travelling mode on a uniform shelf crosses exactly two
// wavelengths in this strip. Its phase, energy partition and net volume
// are independent checks on the incident-wave initial condition.
void testIncidentStart() {
    const int nx=8, ny=128;
    const double dx=0.25, gravity=9.81, depth=4.0, c=std::sqrt(gravity*depth);
    const double omega=4*PI*c/(ny*dx);
    CoastalWaveForcing wf;
    wf.enabled=true; wf.count=1;
    wf.comp[0]={0.08,omega*omega/gravity,0,1,omega,0,1};
    auto start=[&](CoastalSim& s,double t){
        s.init(nx,ny,0,-11,dx,gravity,std::vector<double>(nx*ny,-depth),std::vector<CoastalMaterial>(nx*ny),0);
        s.setInitialState(0,0,0.2);
        s.superposeIncidentWaves(wf,t);
    };
    CoastalSim a,b;
    start(a,0);
    start(b,PI/(2*omega));
    const auto& g=*a.grid;
    double pe=0, ke=0, phaseError=0;
    for (int j=0;j<ny;++j) {
        int k=j*nx;
        double eta=g.h[k]-depth;
        pe+=gravity*eta*eta;
        ke+=g.qy[k]*g.qy[k]/g.h[k];
        double later=b.grid->h[((j+ny/8)%ny)*nx];
        phaseError=std::max(phaseError,std::abs(later-g.h[k]));
    }
    check(phaseError<1e-6 && g.qy[0]<0,"start time advances a shoreward wave",phaseError,"m");
    check(pe>0.2 && std::abs(ke-pe)<0.01*pe,"travelling wave kinetic and potential energy",ke/pe);
    check(std::abs(a.volume()-nx*ny*dx*dx*depth)<1e-6,"wave start preserves still volume",a.volume(),"m3");
    check(a.foamAirVolume()==0,"no initial air added to wave field",a.foamAirVolume(),"m3");

    std::vector<double> bed(nx*ny);
    for(int j=0;j<ny;++j) for(int i=0;i<nx;++i)
        bed[j*nx+i]=(i==0 && j==30) ? 2.0 : -depth+0.04*j;
    for(double tide:{-0.45,0.65}){
        CoastalSim s;
        s.init(nx,ny,0,-11,dx,gravity,bed,std::vector<CoastalMaterial>(nx*ny),tide);
        s.setInitialState(0,tide,0.2);
        const auto still=hashSim(s);
        const double volume=s.volume();
        wf.comp[0].flags=4;
        s.superposeIncidentWaves(wf,7.0);
        check(still==hashSim(s),"normal-only wave leaves water at rest",tide,"m tide");
        wf.comp[0].flags=1; wf.comp[0].amp=0.65;
        s.superposeIncidentWaves(wf,7.0);
        bool bounded=true;
        for(int k=0;k<nx*ny;++k){
            double h0=std::max(0.0,tide-bed[k]);
            bounded &= std::abs(s.grid->h[k]-h0)<=0.441*h0;
            if(k%nx==0 && k/nx>30)
                bounded &= s.grid->h[k]==h0 && s.grid->qy[k]==0;
        }
        check(allFinite(s) && bounded && s.maxSpeed()>0,"depth cap and sheltered water",tide,"m tide");
        check(std::abs(s.volume()-volume)<1e-6,"shoaling preserves tide volume",s.volume()-volume,"m3");
    }
}

// Re-initialising a calm shelf at a different sea level must move
// the wet/dry boundary without leaving the previous tide's current.
void testCalmTides() {
    constexpr int nx=16, ny=64;
    std::vector<double> bed(nx*ny);
    for(int j=0; j<ny; ++j) for(int i=0; i<nx; ++i)
        bed[j*nx+i]=(j-32)*0.0625;
    CoastalSim s;
    s.init(nx,ny,0,0,0.25,9.81,bed,std::vector<CoastalMaterial>(nx*ny),0);
    s.params.windSpeed=s.params.infiltration=s.params.evaporation=s.params.drainage=0;
    s.waves.enabled=true;
    s.waves.count=1;
    s.waves.comp[0]={0,0.05,0,1,0.7,0,1};
    for(double tide : {0.625,-0.375}) {
        s.waves.seaLevel=tide;
        s.setInitialState(0,tide,0.2);
        s.superposeIncidentWaves(s.waves,1.0);
        const double initial=s.volume();
        for (int i=0; i<20; ++i) s.step(1.0/30,1.0+(i+1)/30.0);
        check(std::abs(s.volume()-initial)<1e-8 && s.foamAirVolume()==0 && s.maxSpeed()<1e-8,
              "calm tide keeps water at rest",tide,"m tide");
    }
}

// Closed basin. A diagonal standing mode challenges both face directions
// at once. There is no source of momentum or energy in this experiment.
void testStandingWaveEnergy() {
    constexpr int n=32;
    constexpr double depth=4, dx=0.25, gravity=9.81;
    const double dt=0.33*dx/std::sqrt(gravity*depth);
    CoastalSim sim;
    auto& p=sim.params;
    p.substeps=1;
    p.windSpeed=p.foamGen=p.friction=p.turbCs=0;
    p.infiltration=p.evaporation=p.drainage=0;
    sim.init(n,n,0,0,dx,gravity,std::vector<double>(n*n,-depth),std::vector<CoastalMaterial>(n*n),0);
    auto& g=*sim.grid;
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i)
        g.h[j*n+i]=depth+0.02*std::cos(4*PI*(i+0.5)/n)*std::cos(4*PI*(j+0.5)/n);
    auto energy=[&](){
        double sum=0;
        for (int k=0; k<n*n; ++k) {
            double eta=g.h[k]-depth;
            sum+=gravity*eta*eta+(g.qx[k]*g.qx[k]+g.qy[k]*g.qy[k])/g.h[k];
        }
        return sum;
    };
    const double initial=energy();
    double peak=0;
    for(int i=0; i<60; ++i) {
        sim.step(dt,(i+1)*dt);
        peak=std::max(peak,energy()/initial);
    }
    check(allFinite(sim) && peak<1.05,"standing wave energy never amplifies",peak,"peak/initial");
    check(energy()>0.2*initial,"resolved standing wave survives",energy()/initial,"final/initial");
}

void testIncidentWavesAndDeterminism() {
    const int nx = 80, ny = 64;
    const double cell = 1.0;
    std::vector<double> elev(nx * ny);
    std::vector<CoastalMaterial> mats(nx * ny);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) elev[j * nx + i] = -6.0 + 0.10 * j;
    CoastalWaveForcing wf;
    wf.enabled = true; wf.count = 2; wf.chop = 0.6; wf.seaLevel = 0.0; wf.inflowMean = 0.0;
    wf.comp[0] = {0.16, 2.0 * PI / 30.0, 0.25, 0.97, std::sqrt(9.81 * 2.0 * PI / 30.0), 0.0, 1};
    wf.comp[1] = {0.07, 2.0 * PI / 16.0, -0.3, 0.95, std::sqrt(9.81 * 2.0 * PI / 16.0), 1.1, 1};
    auto run = [&](CoastalSim& sim, uint64_t& hsh) {
        sim.params.substeps = 1; sim.params.foamGen = 0.25; sim.params.foamCBrk = 0.002;
        sim.init(nx, ny, 0.0, 0.0, cell, 9.81, elev, mats, 0.0);
        sim.setInitialState(0, 0.0, 0.2);
        sim.superposeIncidentWaves(wf, 0.0);
        sim.waves = wf;
        for (int n = 0; n < 60; ++n) sim.step(1.0 / 30.0, n / 30.0);
        hsh = hashSim(sim);
    };
    CoastalSim a, b;
    uint64_t ha = 0, hb = 0;
    run(a, ha); run(b, hb);
    check(allFinite(a) && a.maxSpeed() > 0.05, "incident wave field drives finite coastal flow", a.maxSpeed(), "m/s");
    check(ha == hb, "coastal stepping is bitwise deterministic", 1.0, "hash equal");
    // breaking/foam population should be generated in shallow surf by a steep wave
}

void testExnerConservation() {
    const int nx = 32, ny = 16;
    std::vector<double> elev(nx * ny, 0.0);
    std::vector<CoastalMaterial> mats(nx * ny);
    for (auto& m : mats) { m.erodible = true; m.d50 = 2.5e-4; m.manningMul = 1.0; }
    CoastalSim sim;
    sim.params.substeps = 1; sim.params.windSpeed = 0.0; sim.params.foamGen = 0.0;
    sim.params.canonical = 1; sim.params.shoreShieldsCrit = 0.01; sim.params.exnerErode = 0.002;
    sim.params.settling = 0.01; sim.params.exnerDeposit = 10.0; sim.params.rhoBulk = 1643.0;
    sim.init(nx, ny, 0.0, 0.0, 1.0, 9.81, elev, mats, 0.0);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const size_t k = (size_t)j * nx + i;
        sim.grid->h[k] = 1.0; sim.grid->qx[k] = 4.0; sim.grid->qy[k] = 0.0; sim.wetness[k] = 1.0;
    }
    auto morphMass = [&]() {
        double s = 0.0;
        for (size_t k = 0; k < elev.size(); ++k) s += (sim.grid->bed[k] - sim.baseElev[k]) * sim.params.rhoBulk + sim.sediment[k];
        return s;
    };
    const double m0 = morphMass();
    for (int n = 0; n < 8; ++n) sim.step(0.02, n * 0.02);
    const double m1 = morphMass();
    double maxDz = 0.0;
    for (size_t k = 0; k < elev.size(); ++k) maxDz = std::max(maxDz, std::fabs(sim.grid->bed[k] - sim.baseElev[k]));
    check(allFinite(sim) && maxDz > 1e-7, "Exner mobilization changes bed elevation", maxDz, "m");
    check(std::fabs(m1 - m0) < 1e-6 * (std::fabs(m0) + 1.0), "Exner + suspended sediment mass conserved", std::fabs(m1 - m0), "kg/m^2 sum");
}

void testFoamStranding() {
    const int nx = 16, ny = 8;
    std::vector<double> elev(nx * ny, 0.0);
    std::vector<CoastalMaterial> mats(nx * ny);
    CoastalSim sim;
    sim.params.substeps = 1; sim.params.windSpeed = 0.0;
    sim.params.foamGen = 1.0; sim.params.foamCBrk = 0.02; sim.params.foamSubFrac = 0.35;
    sim.params.foamMinDepth = 0.02; sim.params.foamStrand = 2.0;
    sim.init(nx, ny, 0.0, 0.0, 1.0, 9.81, elev, mats, 0.0);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
        const size_t k = (size_t)j * nx + i;
        sim.grid->h[k] = 0.5;
        sim.grid->qx[k] = 0.5 * 2.2; // Froude > 1 breaking source
    }
    for (int n = 0; n < 20; ++n) sim.step(0.01, n * 0.01);
    const double air1 = sim.foamAirVolume();
    check(air1 > 0.0, "breaking flow entrains foam population air", air1, "m^3");
    // drain the water sheet to strand foam onto the bed
    std::fill(sim.grid->h.begin(), sim.grid->h.end(), 0.0);
    std::fill(sim.grid->qx.begin(), sim.grid->qx.end(), 0.0);
    std::fill(sim.grid->qy.begin(), sim.grid->qy.end(), 0.0);
    double strand0 = 0.0; for (double v : sim.stranded) strand0 += v;
    for (int n = 0; n < 60; ++n) sim.step(0.01, 1.0 + n * 0.01);
    double strand1 = 0.0; for (double v : sim.stranded) strand1 += v;
    check(strand1 > strand0, "dry sheet strands foam gas into bed inventory", strand1 - strand0, "units");
    check(sim.foamAirVolume() < air1, "stranding reduces suspended/raft foam air", sim.foamAirVolume(), "m^3");
}

void testStabilitySteepWave() {
    const int nx = 64, ny = 48;
    std::vector<double> elev(nx * ny);
    std::vector<CoastalMaterial> mats(nx * ny);
    for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) elev[j * nx + i] = -3.0 + 0.12 * j;
    CoastalWaveForcing wf;
    wf.enabled = true; wf.count = 2; wf.chop = 1.2; wf.seaLevel = 0.0; wf.inflowMean = 0.0;
    wf.comp[0] = {0.35, 2.0 * PI / 20.0, 0.3, 0.954, std::sqrt(9.81 * 2.0 * PI / 20.0), 0.0, 1};
    wf.comp[1] = {0.18, 2.0 * PI / 10.0, -0.2, 0.98, std::sqrt(9.81 * 2.0 * PI / 10.0), 0.4, 1};
    CoastalSim sim;
    sim.params.substeps = 1; sim.params.maxSpeed = 20.0; sim.params.foamGen = 0.5;
    sim.init(nx, ny, 0.0, 0.0, 1.0, 9.81, elev, mats, 0.0);
    sim.setInitialState(0, 0.0, 0.2);
    sim.superposeIncidentWaves(wf, 0.0);
    sim.waves = wf;
    for (int n = 0; n < 80; ++n) sim.step(1.0 / 60.0, n / 60.0);
    check(allFinite(sim), "steep breaking wave remains finite", sim.maxSpeed(), "m/s");
    check(sim.maxSpeed() < sim.params.maxSpeed + 1e-6, "velocity clamp respected", sim.maxSpeed(), "m/s");
}

} // namespace

int main() {
    std::printf("=== CoastalSim (new physics engine) verification ===\n");
    testLakeAtRest();
    testContactForcing();
    testRainFilm();
    testFilmMomentum();
    testDamBreak();
    testIncidentStart();
    testCalmTides();
    testStandingWaveEnergy();
    testIncidentWavesAndDeterminism();
    testExnerConservation();
    testFoamStranding();
    testStabilitySteepWave();
    std::printf("=== SUMMARY: %d passed, %d failed ===\n", gPass, gFail);
    return gFail ? 1 : 0;
}
