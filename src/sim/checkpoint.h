#pragma once
#include "physics/engine/fieldwork.h"
#include "sim/pore_state.h"
#include "sim/coast_checkpoint.h"
#include "physics/engine/hydrology.h"
#include "core/math.h"
#include "physics/engine/ecology.h"
#include "world/rock_dynamics.h"
#include <string>

namespace tl {

struct RockStrike { uint32_t rock=0; V3 point{}; float energy=0; double depth=0; };

struct Region {
    struct Removed { uint32_t plant, leaf; uint8_t shape; };
    std::vector<Removed> removed;
    std::vector<RockStrike> strikes;
    RockMotionState rockMotion;
    std::vector<PoreCheckpoint> pores;
    double poreTime=0;
    std::vector<phys::RoundBody> fragments;
    phys::Fieldwork work;
    std::vector<phys::fol::DetachedPart> items;
    std::map<uint32_t,uint32_t> footprints;
    std::map<uint32_t,phys::Hydrology::Cell> reservoirs;
    double hydroTime=0;
    std::vector<phys::MaterialColumn> columns;
    phys::Hydrology::Budget hydroBudget;
    phys::Groundwater::State groundwater;
    phys::CarbonateField::State carbonate;

    std::vector<phys::fol::Crab> crabs;
    CoastCheckpoint coast;
    std::vector<double> atmosphere;
    double airClock=0,airWater=0,airHeat=0;
    std::vector<uint8_t> canopy;
    double plantTime=0,contactTime=0;
    uint64_t contactTicks=0,contactDropped=0;
};

struct Checkpoint : Region {
    uint32_t seed=1337;
    bool planet=false, river=false, survival=false;
    int64_t sector=0;
    double latitude=0, longitude=0, time=0, density=1;
    V3 eye{};
    float yaw=0, pitch=0;
    float fov=56;
    struct Setting { std::string path; double value=0; };
    std::vector<Setting> settings;
    void captureSettings();
    bool applySettings() const;
    bool walking=false, wildlife=true;
    phys::Player player;
    std::map<int64_t,Region> sectors;
    // Inventory and tool condition travel with the player.
    void swapRegion(Region& other){
        const double wood=work.timber, sand=work.sand, edge=work.edge, exposure=work.exposure;
        std::swap(static_cast<Region&>(*this),other);
        work.timber=wood; work.sand=sand; work.edge=edge; work.exposure=exposure;
    }

    bool load(const std::string& path);
    bool save(const std::string& path) const;
};

} // namespace tl
