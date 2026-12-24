#pragma once
// Conservative shallow-water field owned by the physics engine (CPU reference implementation;
// GPU backend must implement the same equations/layout). SI units, depth-integrated (h [m],
// qx,qy [m^2/s]), bed elevation z_b [m], surface eta = z_b + h.
#include <algorithm>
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
    std::vector<double> foam;        // scalar foam/air fraction field (0..1) for coupling tests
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
};

} // namespace tl::phys
