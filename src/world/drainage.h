#pragma once
// Surface drainage on the WGS84 authalic sphere. A graph is immutable after
// construction. Per-event storage (when used) belongs to the caller.
#include "physics/engine/planet.h"
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace tl {
class PlanetDrainage;
// side cells per cube face edge, in [4,128]. Returns null on invalid input.
std::shared_ptr<const PlanetDrainage> planetDrainage(const phys::PlanetTerrain&,int side=32);

class PlanetDrainage {
public:
    static constexpr double yearSeconds=365.25*86400;
    struct Cell {
        phys::GeoPoint center; // true sampled elevation in heightM
        int receiver=-1;       // next cell, including the first ocean cell
        int outlet=-1;         // final land cell, absent for ocean and closed basins
        int order=0;           // Strahler order of the potential channel
        bool ocean=false;
        double areaM2=0, catchmentM2=0;
        double filledM=0, lengthM=0, slope=0;
        double precipitationMyr=0, evaporationMyr=0, iceMyr=0, runoffMyr=0;
        double dischargeM3s=0; // routed mean, summed freshwater input in ocean cells
        double lakeCapacityM3() const noexcept {
            return ocean ? 0 : areaM2*(filledM-center.heightM);
        }
    };
    struct Mouth {
        int cell=-1, order=0;
        phys::GeoPoint position;
        double distanceM=0, catchmentM2=0, dischargeM3s=0, runoffMyr=0; // basin-mean yield
    };
    struct River : Mouth {
        int receiver=-1;
        double bearingDeg=0, slope=0;
    };
    struct Budget {
        double landM2=0, oceanM2=0, lakeCapacityM3=0;
        double precipitationM3s=0, evaporationM3s=0, iceM3s=0;
        double retainedM3s=0, coastalM3s=0, residualM3s=0;
    };

    int side() const noexcept { return side_; }
    const std::vector<Cell>& cells() const noexcept { return cells_; }
    const std::vector<Mouth>& mouths() const noexcept { return mouths_; }
    const Budget& budget() const noexcept { return budget_; }
    int cellAt(double latDeg,double lonDeg) const noexcept; // -1 for invalid coordinates
    std::vector<int> trace(int cell) const;
    Mouth coast(double latDeg,double lonDeg,double minFlowM3s=0) const;
    River river(double latDeg,double lonDeg,double minFlowM3s=0) const;
    // Use the original terrain to locate a shore crossing for travel.
    // Accepts any upstream land cell. Failure returns a mouth with cell=-1.
    Mouth refineMouth(const phys::PlanetTerrain&,int cell) const;

    // Instantaneous runoff event, m³ per cell. Fill depressions before
    // exporting overflow. Storage starts empty or has one entry per cell.
    // coastM3 is indexed like mouths(). Invalid inputs leave outputs intact.
    bool route(std::span<const double> runoffM3,std::vector<double>& storageM3,
               std::vector<double>& coastM3) const;

private:
    friend std::shared_ptr<const PlanetDrainage> planetDrainage(const phys::PlanetTerrain&,int);
    PlanetDrainage()=default;
    bool build(const phys::PlanetTerrain&,int);
    int side_=0;
    std::vector<std::uint8_t> source_;
    std::vector<Cell> cells_;
    std::vector<phys::Vec3> directions_;
    std::vector<int> upstream_,mouthIndex_;
    std::vector<Mouth> mouths_;
    std::vector<phys::Vec3> ends_;
    Budget budget_;
};
} // namespace tl
