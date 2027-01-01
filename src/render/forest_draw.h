#pragma once
#include "render/forest_view.h"
#include "gpu/vk.h"

namespace tl {

// One indexed mesh per species/variant/level. A new frame can reuse the
// mapped stream once the previous submission has completed, like the node
// buffers. Each pass gets its own non-overlapping slice until then.
class ForestDraw {
    struct Range { uint32_t first,count; };
    std::array<Range,ForestView::batches> meshes{};
    ForestView::Selection selected;
    Buf vertices,indices,instances;
    VkPipeline color=VK_NULL_HANDLE,depth=VK_NULL_HANDLE;
    uint32_t written=0;
    bool geometry(Gpu&);
    bool pipelines(Gpu&,VkRenderPass main,VkRenderPass sun,VkPipelineLayout);
public:
    ForestView sites;
    unsigned triangles=0;
    std::array<unsigned,ForestView::levels> counts{};
    bool prepare(Gpu&,VkRenderPass main,VkRenderPass sun,VkPipelineLayout);
    void shutdown(Gpu&);
    void begin(){ written=0; triangles=0; counts={}; }
    void draw(Gpu&,VkCommandBuffer,const detail::View&,const Frustum&,const ForestView::Pass&);
};
} // namespace tl
