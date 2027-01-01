#pragma once
#include "core/math.h"
#include "physics/engine/foliage.h"
#include <cstdint>
#include <span>
#include <vector>

namespace tl {

// The propagation solver borrows geometry on the game thread. Only gains,
// delays and directions cross to the realtime mixer.
class AcousticGeometry {
public:
    struct Hit {
        float t = 0;
        V3 normal{};
        float kgM2 = 0; // nonzero for a thin transmitting sheet
    };
    virtual bool intersect(V3 origin,V3 direction,float limit,Hit& hit,bool solidsOnly=false) const = 0;
protected:
    ~AcousticGeometry() = default;
};

// Static local triangles, with the same node indices as the canopy SSBO.
// Each acoustic sample refits cheap conservative bounds. The first ray that
// reaches an organ poses its vertices into preallocated scratch for reuse.
class MovingMesh final : public AcousticGeometry {
public:
    using Node = phys::fol::FoliageGpuNode;
    struct Wind {
        float time, speed, response;
        V2 direction;
    };
    // At radius zero sample the ground. Otherwise return a conservative
    // upper bound over the square centred at (x,z) with that half-width.
    using Ground = float (*)(const void*,float,float,float);

    void clearCanopy();
    // Retain a prefix of local organs across a topology change. Rebuild
    // the spatial traversal and any tubes / inspection at the tail.
    uint32_t partCount() const { return uint32_t(parts.size()); }
    void trimCanopy(uint32_t retained);
    void orderOrgan(uint32_t first,uint32_t end,float kgM2);
    void addOrgan(std::span<const float> vertices,std::span<const uint32_t> indices,float kgM2=0);
    void addTubes(std::span<const float> vertices,std::span<const uint32_t> indices,
                  std::span<const float> instances);
    void inspection(std::span<const float> vertices,std::span<const uint32_t> indices);

    // Begin a new synchronous batch. The node records and height sampler
    // must remain valid through the last ray of the batch.
    void begin(std::span<const Node> nodes,Wind wind,const void* user=nullptr,
               Ground ground=nullptr,uint32_t held=UINT32_MAX);
    void addClasts(std::span<const phys::RoundBody> bodies,std::span<const float> rest,
                   std::span<const uint32_t> first);
    void addTriangle(V3 a,V3 b,V3 c,float kgM2=0);
    bool intersect(V3 origin,V3 direction,float limit,Hit& hit,bool solidsOnly=false) const override;

private:
    struct Box {
        V3 lo{1e30f,1e30f,1e30f}, hi{-1e30f,-1e30f,-1e30f};
        void include(const Box& b){ lo=vmin(lo,b.lo); hi=vmax(hi,b.hi); }
        void point(V3 p){ lo=vmin(lo,p); hi=vmax(hi,p); }
    };
    struct Vertex { V3 p; float tissue,u,v; };
    struct Part {
        uint32_t node, page, first, end, start, count;
        float radius, kgM2, collar;
        uint32_t link;
        bool clampHeight,allBlades=true;
        bool sheetOnly() const { return allBlades && kgM2>0; }
        V3 centre{}, extent{};
        float sweep=0,twist=0;
        mutable bool ready=false, refined=false;
        mutable Box box;
    };
    struct Triangle { V3 a,b,c; float kgM2; };
    static constexpr size_t groupSize=16;
    // An entire organ fits in one page. Adding one tree should not copy
    // megabytes of unrelated triangles or invalidate refit scratch.
    struct Page {
        static constexpr size_t vertices=16384;
        std::vector<Vertex> local;
        std::vector<uint32_t> faces;
        mutable std::vector<V3> posed;
        Page(){
            local.reserve(vertices);
            faces.reserve(3*vertices);
            posed.reserve(vertices);
        }
    };
    std::vector<Page> pages;
    std::vector<Part> parts;
    std::vector<uint32_t> organOrder;
    size_t partAt(size_t i) const { return i<organOrder.size()?organOrder[i]:i; }
    std::vector<Box> groups, cells, actorGroups, actorCells;
    // One bit per canopy group. Actors are appended separately after begin().
    static_assert(groupSize<=16);
    std::vector<uint16_t> solidGroups;
    std::vector<Triangle> actors;
    bool inspected=false;
    std::span<const Node> pose;
    Wind wind{};
    const void* groundUser=nullptr;
    Ground height=nullptr;

    void append(std::span<const float>,std::span<const uint32_t>,float,const float*);
    void narrow(const Part&) const;
    void transform(const Part& part) const;
};

} // namespace tl
