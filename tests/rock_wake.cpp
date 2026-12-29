// Isolate obstacle aeration in the production CPU hydraulic/foam solver.
#include "physics/engine/coastal.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>

using tl::phys::CoastalMaterial;
using tl::phys::CoastalSim;
namespace {
constexpr int n = 31, mid = (n*n)/2;
constexpr double dt = 0.015, h = 0.5, g = 9.81, u = 1.4, cell = 0.25;
constexpr double fourPi3 = 4.18879020478639;

void prepare(CoastalSim& s, double vx = u, double vz = 0, double rise = 1,
             double depth = h, bool masked = true) {
    std::vector<double> bed(n*n, 0);
    std::vector<CoastalMaterial> mat(n*n);
    bed[mid] = rise;
    mat[mid].rock = true;
    mat[mid].obstacle = masked;
    mat[mid].erodible = false;
    assert(s.init(n, n, 0, 0, cell, g, bed, mat, depth));
    auto& p = s.params;
    p = {};
    p.substeps = 1;
    p.windSpeed = p.infiltration = p.drainage = p.evaporation = 0;
    p.sedimentDeposit = p.sedimentErode = p.exnerDeposit = p.exnerErode = 0;
    p.foamCBrk = p.foamCTke = p.foamCWind = 0;
    p.foamKThick0 = p.foamKRaft = p.foamKEp = p.foamStrand = 0;
    s.setInitialState(0, depth, 0.2);
    for (int k = 0; k < n*n; ++k) {
        s.grid->qx[k] = vx * s.grid->h[k];
        s.grid->qy[k] = vz * s.grid->h[k];
    }
}

double gas(const CoastalSim& s, int k) {
    return s.grid->Ft[k] + s.grid->Fr[k] + s.grid->Gb[k];
}
void close(double a, double b) {
    assert(std::isfinite(a) && std::isfinite(b));
    assert(std::abs(a-b) < 1e-13 + 1e-9 * std::abs(b));
}
void noSource(CoastalSim& s) {
    s.step(dt, dt);
    assert(s.stabilityClamps == 0);
    for (int k = 0; k < n*n; ++k)
        assert(gas(s,k) == 0 && s.grid->Ns[k] == 0 && s.grid->Nb[k] == 0);
}
}

int main() {
    CoastalSim s, off;
    prepare(s, 0); for (int i = 0; i < 8; ++i) noSource(s); // still water
    prepare(s, u, 0, 1, 0); noSource(s);       // dry
    prepare(s, 0.05); noSource(s);              // weak current
    prepare(s, u, 0, 1, 0.01); noSource(s);    // thin film
    prepare(s, u, 0, 0.15); noSource(s);       // drowned below dynamic head
    prepare(s, u, 0, 0); noSource(s);          // mask without relief
    prepare(s, u, 0, 1, h, false); noSource(s); // ordinary rock without obstacle bit
    prepare(s); s.params.friction = 0; noSource(s);
    prepare(s); s.params.foamGen = 0; noSource(s);
    prepare(s); s.params.canonical = 0; noSource(s);
    prepare(s); s.params.foamPopulation = false; noSource(s);
    prepare(off); off.params.foamCRock = 0; noSource(off);

    prepare(s);
    s.step(dt, dt);
    const auto& p = s.params;
    const auto& q = *s.grid;
    assert(s.stabilityClamps == 0);
    assert(q.h == off.grid->h && q.qx == off.grid->qx && q.qy == off.grid->qy);
    assert(s.tke == off.tke && q.bed == off.grid->bed && s.sediment == off.sediment);
    const double vs = fourPi3 * std::pow(p.foamAInjSurf, 3);
    const double vb = fourPi3 * std::pow(p.foamAInjSub, 3);
    for (int k = 0; k < n*n; ++k) {
        if (k != mid+1 && k != mid+n && k != mid-n) assert(gas(s,k) == 0);
        close(q.Ft[k], q.Ns[k]*vs);
        close(q.Gb[k], q.Nb[k]*vb);
        close(q.Gb[k], gas(s,k)*p.foamSubFrac);
        close(q.foam[k], q.Ft[k]/0.0035);
    }
    // At a parallel flank the pre-drag velocity is unchanged by the flux
    // solve. This fully ventilated face gets half of the 4% energy share.
    const double speedAfter = q.qx[mid+n] / h;
    const double loss = 0.5 * h * (u*u - speedAfter*speedAfter);
    const double cost = 3*0.072/1000 * ((1-p.foamSubFrac)/p.foamAInjSurf +
                        p.foamSubFrac/p.foamAInjSub) + 0.5*g*h*p.foamSubFrac;
    const double flank = gas(s,mid+n), lee = gas(s,mid+1);
    assert(lee > flank && flank > 0);
    close(flank * cost, 0.02*loss);
    close(gas(s,mid-n), flank);
    const double initial = s.foamAirVolume();
    s.params.foamCRock = 0;
    for (int i=1; i<=8; ++i) s.step(dt, (i+1)*dt);
    close(s.foamAirVolume(), initial);
    assert(gas(s,mid+2) > 0 && gas(s,mid-2) == 0);
    const double advected = gas(s,mid+2);
    prepare(s, -u); s.step(dt,dt);
    close(gas(s,mid-1), lee);
    assert(gas(s,mid+1) == 0);
    prepare(s, 0, u); s.step(dt,dt);
    close(gas(s,mid+n), lee);
    assert(gas(s,mid-n) == 0);
    prepare(s); s.params.foamCRock = 0.5; s.step(dt,dt);
    close(gas(s,mid+1), 0.5*lee);

    // Existing surface gas retains its age and displacement moments.
    const int k = mid + 1;
    for (auto* sim : {&s,&off}) {
        prepare(*sim);
        sim->params.foamCRock = sim == &s ? 1 : 0;
        sim->grid->Ft[k] = 1e-4;
        sim->grid->Ns[k] = sim->grid->Ft[k]/vs;
        sim->grid->foamAge[k] = 7;
        sim->foamDx[k] = 1;
        sim->foamDz[k] = -2;
        sim->step(dt,dt);
    }
    const double keep = off.grid->Ft[k]/s.grid->Ft[k];
    assert(keep > 0 && keep < 1);
    close(s.foamDx[k],keep*off.foamDx[k]);
    close(s.foamDz[k],keep*off.foamDz[k]);
    close(s.grid->foamAge[k], keep*off.grid->foamAge[k] + (1-keep)*dt);

    // Exercise both capacity limits and the efficiency ceiling.
    prepare(s); s.params.foamCRock = 5; s.params.foamGen = 10; s.step(dt,dt);
    close(gas(s,mid+n)*cost, 0.5*0.25*loss);
    prepare(s); s.params.foamFTMax = 1e-9; s.params.foamGBMax = 2e-9; s.step(dt,dt);
    close(s.grid->Ns[mid+1]*vs, 1e-9);
    close(s.grid->Nb[mid+1]*vb, 2e-9);
    prepare(s); s.params.foamAInjSub = 1e-5; s.params.foamAInjSurf = 2e-5;
    s.params.foamNsMax = 1e6; s.params.foamCRock = 5; s.step(dt,dt);
    close(s.grid->Gb[mid+1], 1e6 * fourPi3 * 1e-15);
    close(s.grid->Ft[mid+1], 1e6 * fourPi3 * 8e-15);
    // Splitting one frame must not multiply the gas yield by the substep count.
    prepare(s); s.params.substeps = 4; s.step(dt,dt);
    assert(s.foamAirVolume() > 0.8*initial && s.foamAirVolume() < 1.2*initial);
    std::printf("PASS rock wake gas column [m] flank %.8g lee %.8g downstream %.8g\n",
                flank, lee, advected);
}
