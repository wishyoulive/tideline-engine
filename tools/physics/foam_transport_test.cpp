// Closed-grid transport of surface gas, age and material coordinates.
// Run with python3 tests/run_physics.py foam_transport.
#include "physics/engine/coastal.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <vector>

namespace {
using namespace tl::phys;
int failures;

void check(bool ok, const char* name, double measured) {
    std::printf("[%s] %s (%.10g)\n",ok ? "PASS" : "FAIL",name,measured);
    failures += !ok;
}

double sum(const std::vector<double>& values) {
    return std::accumulate(values.begin(),values.end(),0.0);
}

void passive(FluidGrid2D& g) {
    g.foamSources = false;
    g.foamKThick = g.foamKRaft = g.foamKEp = 0.0;
    std::fill(g.h.begin(),g.h.end(),1.0);
}

void translation(int steps) {
    constexpr int n = 40;
    constexpr double cell = 0.25, u = 0.62, v = -0.37, elapsed = 1.2;
    PhysicsEngine engine;
    auto& g = *engine.fluidGrid(engine.addFluidGrid(n,n,0,0,cell,9.81));
    passive(g);
    std::vector<double> dx(n*n), dz(n*n);
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) {
        const int k = g.idx(i,j);
        g.qx[k] = u; g.qy[k] = v;
        g.Ft[k] = 1e-6; g.Fr[k] = 1e-7; g.Ns[k] = 4500;
        g.foamAge[k] = 7.0 + cell*(0.15*i + 0.21*j);
    }
    const double volume = g.foamAirVolumeM3(), count = sum(g.Ns);
    for (int s=0; s<steps; ++s) g.stepFoam(elapsed/steps,dx,dz);
    const int k = g.idx(20,20);
    const double err = std::hypot(dx[k]+u*elapsed,dz[k]+v*elapsed);
    const double age = 7.0 + elapsed + 0.15*(20*cell-u*elapsed) + 0.21*(20*cell-v*elapsed);
    check(err < 1e-11,"material follows the travelling gas",err);
    check(std::abs(g.foamAge[k]-age) < 1e-10,"age advects and accrues elapsed time",g.foamAge[k]);
    const double drift = std::abs(1.0-g.foamAirVolumeM3()/volume) + std::abs(1.0-sum(g.Ns)/count);
    check(drift < 1e-11,"closed advection preserves air and bubble count",drift);
}

void isolatedPatch() {
    constexpr int nx = 40, ny = 8;
    PhysicsEngine engine;
    auto& g = *engine.fluidGrid(engine.addFluidGrid(nx,ny,0,0,0.2,9.81));
    passive(g);
    std::fill(g.qx.begin(),g.qx.end(),0.6);
    std::vector<double> dx(nx*ny), dz(nx*ny);
    const int from = g.idx(10,4);
    g.Ft[from] = 0.0005;
    g.Ns[from] = 60000;
    dx[from] = 0.061;
    g.foamAge[from] = 9.0;
    // An advective Courant number of 4.2 exercises internal subdivision.
    g.stepFoam(1.4,dx,dz);
    double error=0.0, centre=0.0;
    for (int i=0; i<nx; ++i) {
        const int k = g.idx(i,4);
        if (g.Ft[k] <= 1e-13) continue;
        error = std::max(error,std::abs((i-10)*g.cell+dx[k]-0.061));
        error = std::max(error,std::abs(g.foamAge[k]-10.4));
        centre += g.Ft[k]*(i-10)*g.cell;
    }
    check(error < 1e-10,"empty neighbours do not dilute the label or age",error);
    check(std::abs(centre/0.0005-0.84) < 1e-10,"subcycling preserves centroid speed",centre/0.0005);
    check(std::abs(sum(g.Ft)-0.0005) < 1e-12 && *std::min_element(g.Ft.begin(),g.Ft.end()) >= 0,
          "large transport step stays conservative and positive",sum(g.Ft));
}

// The hydro state and wind stress stay fixed between controls. Isolate the
// wind contribution by disabling other air sources and all volume sinks.
double aeration(double speed, double wind, double generation, int steps) {
    constexpr int n=24;
    CoastalSim coast;
    auto& p=coast.params;
    p.substeps=1;
    p.windSpeed=wind;
    p.friction=p.infiltration=p.evaporation=p.drainage=p.windDrag=0;
    p.foamCBrk=p.foamCTke=p.foamStrand=p.foamKThick0=p.foamKRaft=p.foamKEp=0;
    p.foamGen=generation;
    p.foamCWind=0.25;
    p.foamSubFrac=0;
    coast.init(n,n,0,0,0.5,9.81,std::vector<double>(n*n,-0.3),std::vector<CoastalMaterial>(n*n),0);
    coast.setInitialState(0,0,0.2);
    auto& g=*coast.grid;
    for (int j=8; j<16; ++j) for (int i=8; i<16; ++i)
        g.qx[g.idx(i,j)] = 0.3*speed;
    const double dt=0.04/steps;
    for (int s=1; s<=steps; ++s) coast.step(dt,s*dt);
    check(g.Ft[g.idx(3,3)] == 0.0,"quiet water outside the bore stays clear",g.Ft[g.idx(3,3)]);
    return g.Ft[g.idx(12,12)];
}

void windControls() {
    const double flat = aeration(0.0,20,0.25,2);
    const double calm = aeration(2.4,5,0.25,2);
    const double off = aeration(2.4,20,0.0,2);
    const double source = aeration(2.4,20,0.25,2);
    const double refined = aeration(2.4,20,0.25,4);
    check(flat==0 && calm==0 && off==0,"no source on flat water, in calm air or when disabled",flat+calm+off);
    check(source>0 && source<1e-4,"wind entrains a bounded air column on a bore",source);
    check(std::abs(refined-source)<source*0.005,"wind entrainment converges on time refinement",refined);
}
} // namespace

int main() {
    translation(6);
    translation(12);
    isolatedPatch();
    windControls();
    return failures ? 1 : 0;
}
