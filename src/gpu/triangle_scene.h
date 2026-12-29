#pragma once
#include "core/math.h"
#include "gpu/vk.h"
#include <span>

namespace tl {

// One world-space triangle mesh, one identity instance. The rasterizer and
// inline queries can share indices, including the original primitive IDs.
// Keep the Gpu alive until clear(). Use on the graphics/compute queue thread.
class TriangleScene {
public:
    TriangleScene() = default;
    ~TriangleScene(){ clear(); }
    TriangleScene(const TriangleScene&) = delete;
    TriangleScene& operator=(const TriangleScene&) = delete;

    // Synchronous. The cap covers the new buffers including temporary input
    // and scratch. Failure leaves any previous scene intact. Rewrite live
    // descriptors after each successful replacement before using them again.
    bool build(Gpu& gpu, std::span<const V3> vertices, std::span<const uint32_t> indices,
               VkDeviceSize maxBuildBytes=VK_WHOLE_SIZE);
    bool ready() const { return top.handle!=VK_NULL_HANDLE; }
    VkAccelerationStructureKHR handle() const { return top.handle; }
    VkDeviceSize residentBytes() const { return bottom.buffer.size+top.buffer.size; }
    bool writeDescriptor(VkDescriptorSet set,uint32_t binding) const;
    void clear();

private:
    struct Level {
        Buf buffer;
        VkAccelerationStructureKHR handle=VK_NULL_HANDLE;
    };
    Level bottom,top;
    Gpu* owner=nullptr;
    void release();
};

} // namespace tl
