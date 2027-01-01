#pragma once
#include "core/detail.h"
#include "gpu/vk.h"
#include "render/frustum.h"
#include "world/ground_cover.h"
#include <array>
#include <map>

namespace tl {

// Keep unmodified source tiles in local metres. The instance stream is
// shared by the main view, mirror and sun, including filtered projections.
class GroundDraw {
    static constexpr int levels=3, kinds=3, groups=levels*kinds;
    struct Mesh { uint32_t first,count; };
    struct Span {
        V3 center,extent;
        uint32_t first,count;
    };
    using Coord=std::pair<int,int>;
    std::map<Coord,std::vector<GroundTuft>> tiles;
    std::array<Mesh,groups> geometry{};
    std::array<std::vector<Span>,groups> spans;
    std::array<std::vector<GroundTuft>,groups> ordered;
    Buf vertices,indices,roots;
    Img litter;
    VkPipeline color=VK_NULL_HANDLE,depth=VK_NULL_HANDLE;
    GroundCoverField field;
    V3 lastEye{};
    float lastFocal=-1,lastRange=-1,lastDensity=-1;
    size_t resident=0;
    bool build(Gpu&,VkRenderPass main,VkRenderPass shadow,VkPipelineLayout layout);
    void releaseGeometry(Gpu&);
    void select(const World&,const detail::View&,float range,float density);
public:
    size_t count() const { return resident; }
    uint32_t visible=0, triangles=0;
    VkImageView litterView() const { return litter.view; }
    void reset(Gpu&,const World&,std::span<const GroundCrown>);
    bool settingsChanged(float range,float density) const {
        return range!=lastRange || density!=lastDensity;
    }
    void invalidate();
    void shutdown(Gpu&);
    void update(Gpu&,const World&,const detail::View&,float range,float density,
                VkRenderPass main,VkRenderPass shadow,VkPipelineLayout layout);
    void draw(VkCommandBuffer,const Frustum&,bool cull,bool mirror,float texel);
};
} // namespace tl
