#pragma once
#include "physics/engine/scene_motion.h"
#include <array>
#include <span>
#include <vector>

namespace tl::phys {

// Rectangular woven sheet, world coordinates, SI units. A broken seam releases
// shared vertices on the two panels. Neither panel nor its mass disappears.
class Fabric {
public:
    struct Material {
        double arealMass = 0.36;     // dry kg / m² of rest area
        double capacity = 0.24;      // retained rain, kg / m²
        double dryingTime = 300;     // e-folding time in still air, s
        double warp = 4200;          // stiffness along U, N/m of fabric width
        double weft = 3400;          // stiffness along V, N/m
        double shear = 630;          // in-plane shear modulus, N/m
        double bending = 0.008;      // bending rigidity, N m
        double normalDrag = 1.15;
        double skinDrag = 0.035;
        double tearStrain = 0.08;    // zero disables progressive rupture
        double tearTime = 0.15;      // lifetime at twice the strain threshold, s
        double contactRadius = 0.008;
        double friction = 0.48;
    };
    struct Node {
        rd::Vec3 pos{}, vel{}, normal{};
        double u=0, v=0;
        double area=0;              // tributary rest area in m²
        double water=0;             // kg / m² of rest area
        bool pinned=false, attached=false; // attached by intact panel edges to any pin
    };
    struct Mount {
        rd::Vec3 corner,u,v; // world origin and edge vectors of the pinned rectangle
        rd::Vec3 point(double s,double t) const { return corner+u*s+v*t; }
    };
    struct Supported { double massKg=0, fraction=0; };
    enum Support : unsigned { U0=1, U1=2, V0=4, V1=8, Border=15 };
    static constexpr double interval=1.0/120;

    Fabric() = default;
    explicit Fabric(const Material& cloth) : material(cloth) {}
    // U and V must be orthogonal. The front normal points along V cross U.
    bool grid(rd::Vec3 origin, rd::Vec3 u, rd::Vec3 v, int nx, int ny, unsigned pins);
    bool shelter(rd::Vec3 base);
    void advance(double elapsed, const SceneQuery& scene, rd::Vec3 wind, double rainKgM2s=0,
                 int substeps=8);
    void translate(rd::Vec3 offset);
    void follow(const Mount& before,const Mount& after);
    Supported supported() const;

    // Read after advance. A tear can duplicate a vertex, so read both arrays.
    std::vector<Node> nodes;
    std::vector<uint32_t> indices;
    size_t maxNodes() const { return 4 * cells.size(); }
    bool covered(double x,double y,double z) const;
    size_t ruptures() const;
    double wetness() const;
    double massKg() const;
    double maxStrain() const;
    double energyJ(double gravity) const;
    uint64_t ticks=0, dropped=0;

    // Restore into the same initialized sheet. Invalid input leaves it untouched.
    std::vector<double> snapshot() const;
    bool restore(std::span<const double> state,const Mount* mount=nullptr);

private:
    struct Link { int a,b; double rest,k,scale=0; };
    struct Bend { int a,b,c; double k,scale=0; };
    struct Seam { int left,right; bool acrossU; double damage=0; };
    struct Work { rd::Vec3 before,start; double inverseMass=0, area=0; };
    Material material;
    rd::Vec3 origin{}, axisU{}, axisV{};
    int nx=0, ny=0;
    unsigned pins=0;
    double phase=0;
    std::vector<std::array<int,4>> cells;
    std::vector<Link> links;
    std::vector<Bend> bends;
    std::vector<Seam> seams;
    std::vector<Work> work;
    void rebuild(bool split);
    void normals();
    void tick(const SceneQuery&,rd::Vec3,double,int);
    void solve();
    bool damage();
    std::vector<double> header() const;
};
} // namespace tl::phys
