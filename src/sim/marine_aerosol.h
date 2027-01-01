#pragma once

#include "physics/engine/weather3d.h"
#include <array>
#include <span>
#include <vector>

namespace tl {

// Dry sea-salt mass carried in the local periodic weather grid. Cloud
// liquid, ice, rain and snow remain owned entirely by WeatherModel3D.
class MarineAerosol {
public:
    using Model = phys::w3d::WeatherModel3D;
    static constexpr int side = 8, columns = side * side, cells = columns * side;
    static constexpr double maxLoading = 0.035; // kg salt / kg carrier water
    struct Source {
        double seaSalinity = 35;    // g/kg seawater
        double marineFraction = 1;  // available fraction of nominal marine area
        double resolved = 0;        // portion of central column occupied by local land
        double windFactor = 1;      // ratio of lower-cell wind to 10 m wind
    };
    struct Budget {
        double initialKg = 0, emittedKg = 0;
        double airborneKg = 0, cloudKg = 0, fallingKg = 0;
        double dryKg = 0, wetKg = 0; // domain deposition, including any wet salt in transit
        double dryKgM2 = 0, wetKgM2 = 0; // central column deposition
        double suppliedWetKgM2 = 0, heldWetKgM2 = 0;
        double residualKg() const {
            return initialKg + emittedKg - airborneKg - cloudKg - fallingKg - dryKg - wetKg;
        }
    };
    struct Optics {
        double extinction = 0, opticalDepth = 0, saltUgM3 = 0;
    };
    struct Cell {
        double air = 0, cloud = 0, falling = 0; // kg dry salt/m² in this layer
    };
    void initialize(const Model&, Source);
    // Called after the weather substep. Surface totals from just before
    // that substep bound wet deposition. Returns dry fallout in kg/m².
    double step(const Model&, Source, double dt, std::span<const double, columns> priorPrecip);
    double deliverWet(double portion); // same fraction as the water delivery queue
    Budget budget() const;
    Optics optics(const Model&) const;
    const Cell& cell(int i) const { return load[i]; }

    static constexpr std::size_t stateSize = 8 + 3 * cells;
    void save(std::vector<double>&) const;
    bool restore(std::span<const double>);

private:
    std::array<Cell,cells> load{};
    Budget totals;
    void transport(const Model&, double dt);
    template<class Self, class Visitor> static void fields(Self&, Visitor);
};

} // namespace tl
