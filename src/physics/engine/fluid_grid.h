#pragma once
// Conservative shallow-water field owned by the physics engine (CPU reference implementation;
// GPU backend must implement the same equations/layout). SI units, depth-integrated (h [m],
// qx,qy [m^2/s]), bed elevation z_b [m], surface eta = z_b + h.
#include <algorithm>
#include <array>
#include <span>
#include <cmath>
#include <cstdint>
#include <vector>

namespace tl::phys {

struct FluidGrid2D {
    int nx = 0, ny = 0;
    double x0 = 0.0, z0 = 0.0, cell = 1.0;
    double gravity = 9.81;
    double manning = 0.025;          // s / m^(1/3)
    double windDrag = 0.0012;        // surface drag coefficient
    double rhoAir = 1.225;
    double rhoWater = 1000.0;
    double maxDepthForCfl = 2.0;
    std::vector<double> bed;         // elevation [m]
    std::vector<double> h;           // water depth [m]
    std::vector<double> qx;          // x-momentum per width [m^2/s]
    std::vector<double> qy;          // z(y-axis in grid)-momentum per width [m^2/s]
    std::vector<double> foam;        // legacy scalar foam/air fraction field (0..1) for coupling tests
    // Physical foam / bubble population state (per cell, SI):
    //   Ft thick whitecap air thickness [m], Fr floating raft air thickness [m],
    //   Gb submerged bubble-column air thickness [m], Nb submerged bubble number [1/m^2],
    //   Ns surface bubble number [1/m^2], age [s].
    std::vector<double> Ft, Fr, Gb, Nb, Ns, foamAge;
    double foamCBrk = 0.00035;    // full-breaker gas column rate [m/s]
    double foamCTke = 0.0;        // contribution of resolved turbulent speed
    double foamKThick = 0.65;     // 1/s fresh thick-whitecap burst decay
    double foamKRaft = 0.08;      // 1/s raft decay
    double foamRaftYield = 0.02;  // fraction of burst thick foam -> persistent raft
    double foamSubFrac = 0.35;    // fraction of entrained air injected as submerged bubbles
    double foamAInjSub = 1.5e-4;  // m
    double foamAInjSurf = 5.0e-4; // m
    double foamKEp = 2.0e-12;     // m^2/s Epstein-Plesset dissolution coefficient
    double foamAMin = 5.0e-6;     // m
    double foamAMax = 4.0e-3;     // m
    double foamFTMax = 0.004;     // m
    double foamFRMax = 0.0002;    // m
    double foamGBMax = 0.0002;    // m
    double foamNSMax = 1.0e12;    // 1/m^2
    bool foamSources = true;      // entrainment/breaking source toggle
    void injectFoam(int i, int j, double airThicknessM, double subFraction = -1.0);
    double foamAirVolumeM3() const;
    double foamSurfaceVolumeM3() const;
    double foamSubmergedVolumeM3() const;
    double foamMeanRadiusSurface() const;
    double foamMeanRadiusSubmerged() const;
    // Pass both displacement spans to carry the surface material labels.
    void stepFoam(double dt, std::span<double> dx = {}, std::span<double> dz = {},
                  double maxAge = 600.0, std::span<const double> tke = {});
    double simTime = 0.0;

    double area() const { return cell * cell; }
    double volume() const;
    int idx(int i, int j) const { return j * nx + i; }
    double sampleH(double x, double z) const;
    double sampleBed(double x, double z) const;
    double sampleVelX(double x, double z) const;
    double sampleVelZ(double x, double z) const;
    bool inDomain(double x, double z) const {
        return x >= x0 && x <= x0 + nx * cell && z >= z0 && z <= z0 + ny * cell;
    }
    // Explicit conservative update for one internal CFL-safe dt; returns actual dt used.
    double step(double dt, const double windVel[3], double frameTime);
    void addBox(double cx, double cz, double halfX, double halfZ, double depth);
    double maxWaveSpeed() const;

private:
    // One row of shared face transfers suffices for an in-place FV sweep.
    using FoamFlux = std::array<double, 8>;
    std::vector<FoamFlux> foamFluxRow_;
    void advectFoam(double dt, std::span<double> dx, std::span<double> dz);
};

} // namespace tl::phys
