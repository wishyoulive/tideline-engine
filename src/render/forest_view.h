#pragma once
#include "core/detail.h"
#include "render/frustum.h"
#include "world/forest_stand.h"
#include <array>

namespace tl {

// Indexed instancing shares the crown vertices, including bark and branch
// junctions. A site's identifier never depends on camera order or LOD.
struct ForestInstance {
    V3 root;
    float heightScale;
    float cosine,sine,radiusScale,moisture;
    float phase;
};
static_assert(sizeof(ForestInstance)==36);

class ForestView {
    using PlantSystem=phys::fol::FoliageSystem;
    struct Site {
        ForestInstance instance;
        V3 center,extent;
        uint32_t source;
        uint8_t variant;
        uint8_t level[2]={255,255};
        bool living=false;
    };
    struct Tile {
        V3 center,extent;
        uint32_t first,end;
    };
    std::vector<Tile> tiles;
    std::vector<Site> sites;
    std::vector<ForestTree> trees;
    phys::fol::FoliageWeather establishment;
    V3 lastEye{};
    float lastRadius=-1;
    size_t lastCapacity=0;
    unsigned promoted=0;
public:
    static constexpr int variants=8, levels=4, batches=variants*levels;
    struct Selection {
        std::array<std::vector<ForestInstance>,batches> groups;
        std::array<unsigned,levels> counts{};
        size_t total=0;
    };
    size_t size() const { return sites.size(); }
    std::span<const ForestTree> stand() const { return trees; }
    unsigned active() const { return promoted; }
    void reset(std::vector<ForestTree>&&,const phys::fol::FoliageWeather&);
    // The complete checkpoint is authoritative, including dead stems. A
    // previously felled tree must never sprout an untouched distant copy.
    void reconcile(const PlantSystem&);
    unsigned promote(PlantSystem&,V3 eye,float radius,uint32_t maxPlants);
    struct Pass {
        bool cull=true, mirror=false;
        float range=500, mirrorHeight=0, pixelRatio=1, shadowTexel=0;
    };
    void select(Selection&,const detail::View&,const Frustum&,const Pass&);
};
} // namespace tl
