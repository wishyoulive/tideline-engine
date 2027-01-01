#pragma once

#include "physics/engine/foliage.h"
#include <optional>

namespace tl::phys { struct Hydrology; }

namespace tl::phys::fol {

// Insert before transient construction/transport rigs. Preserve all
// external actor references and return the new plant's slot.
size_t insertPlant(FoliageSystem&,Plant&&);

// The grid is read-only. Embryos start with the donor's water. Once the
// caller inserts the shoot, RootWater accounts for all further uptake.
struct SeedHabitat {
    const Hydrology* catchment=nullptr;
    double x0=0, z0=0;
};
struct SuccessionLimits {
    uint32_t intervalTicks=300; // opportunities on the existing 20 Hz plant clock
    uint32_t maxPlants=384;     // total biological slots, including dead stumps
    uint32_t maxJuveniles=32;   // live plants younger than 30 days
    uint32_t maxNeighbors=14;   // live neighbours within 4 m
    double spacingScale=1;
};

struct SeedSite {
    double bed=0, moisture=0, salinity=0, temperatureC=0, depth=0;
    double sunlight=0, shelter=0, competition=0, fitness=0, transmission=0;
    uint32_t neighbors=0;
};
struct Seedling {
    Plant plant;
    uint32_t source=0, node=0;
    uint32_t item=UINT32_MAX; // detached body index, or standing organ
    SeedSite site;
};

// Inspect the same microclimate and spatial competition used for a recruit.
// Salinity is g/kg, depth and bed height are metres. Zero fitness vetoes it.
SeedSite sampleSeedSite(const FoliageSystem&,const FoliageWeather&,const SeedHabitat&,
                        Species,double x,double z,const SuccessionLimits& limits={});

// Call once after each stepPlants and any RootWater::settle. A returned
// shoot is fully paid for. Insert it exactly once without reinitializing.
// All clocks, source stores and actor poses live in existing saved state.
[[nodiscard]] std::optional<Seedling> requestSeedling(FoliageSystem&,const FoliageWeather&,
                                                      const SeedHabitat&,
                                                      const SuccessionLimits& limits={});

// Advance the stand under constant forcing for the indicated developmental
// seconds. A terminal suppression dose retires a stem during its next
// normal plant step, after any deferred physiology has been integrated.
void advanceCanopy(FoliageSystem&,const FoliageWeather&,double seconds);

// Disabling natural regeneration removes the last daylight field while
// retaining the biological history, including any completed dieback.
void clearCanopyLight(FoliageSystem&);

struct Establishment {
    size_t slot=0;
    bool replaced=false;
    SeedSite site;
};

// Renderer entry point. Own both the transfer and the insertion so capped
// recruitment can reuse a vacant slot without shifting external actors.
std::optional<Establishment> stepSuccession(FoliageSystem&,const FoliageWeather&,
                                            const SeedHabitat&,double growthScale,
                                            const SuccessionLimits& limits={});

} // namespace tl::phys::fol
