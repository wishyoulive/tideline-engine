#pragma once
#include <cstdint>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>
#include "volk.h"
#include "vk_mem_alloc.h"

namespace tl {

struct Buf {
    VkBuffer handle = VK_NULL_HANDLE;
    VmaAllocation alloc = VK_NULL_HANDLE;
    VkDeviceSize size = 0;
    void* mapped = nullptr;
};

struct Img {
    VkImage image = VK_NULL_HANDLE;
    VmaAllocation alloc = VK_NULL_HANDLE;
    VkImageView view = VK_NULL_HANDLE;
    VkFormat format = VK_FORMAT_UNDEFINED;
    uint32_t w = 1, h = 1, d = 1;
    VkImageLayout layout = VK_IMAGE_LAYOUT_UNDEFINED;
};

struct Gpu {
    VkInstance instance = VK_NULL_HANDLE;
    VkPhysicalDevice phys = VK_NULL_HANDLE;
    VkDevice device = VK_NULL_HANDLE;
    VkQueue queue = VK_NULL_HANDLE;
    uint32_t queueFamily = 0;
    VmaAllocator allocator = VK_NULL_HANDLE;
    VkCommandPool cmdPool = VK_NULL_HANDLE;
    VkPhysicalDeviceProperties props{};
    VkPhysicalDeviceMemoryProperties memProps{};
    bool hasMemoryBudget = false;
    VkDeviceSize localTextureBudget(VkDeviceSize resident = 0) const;
    bool hasSwapchainExt = false;
    bool hasRayQuery = false; // KHR_ray_query and its acceleration structure dependencies enabled
    bool initialized = false;
    // Windowed presentation (created when nativeWindow != nullptr)
    VkSurfaceKHR surface = VK_NULL_HANDLE;
    VkQueue presentQueue = VK_NULL_HANDLE;   // == queue when presentFamily == queueFamily
    uint32_t presentFamily = 0;
    bool hasSurface = false;

    // Headless callers keep using gpu.init(false). Windowed: gpu.init(true, hwnd, gpuNameFilterOrNull).
    bool init(bool enableSurfaceExt, void* nativeWindow = nullptr, const char* gpuFilter = nullptr,
              bool validate = false, bool requestRayQuery = false);
    void shutdown();   // also destroys surface (after device) when one was created

    // Memory
    Buf createBuffer(VkDeviceSize size, VkBufferUsageFlags usage, VmaMemoryUsage memUsage, bool map = false);
    void destroyBuffer(Buf& b);
    void uploadToBuffer(Buf& b, const void* data, size_t bytes, size_t offset = 0);
    void writeBuffer(const Buf& b, const void* data, size_t bytes, size_t offset = 0);

    Img createImage(uint32_t w, uint32_t h, VkFormat fmt, VkImageUsageFlags usage,
                    VkImageAspectFlags aspect = VK_IMAGE_ASPECT_COLOR_BIT, VkSampleCountFlagBits samples = VK_SAMPLE_COUNT_1_BIT,
                    uint32_t mipLevels = 1, VkImageCreateFlags flags = 0);
    Img createImage3D(uint32_t w, uint32_t h, uint32_t d, VkFormat fmt, VkImageUsageFlags usage, uint32_t mipLevels = 1);
    void destroyImage(Img& im);

    VkSampler createSampler(VkFilter filter, VkSamplerAddressMode addr, VkSamplerMipmapMode mip = VK_SAMPLER_MIPMAP_MODE_NEAREST,
                            VkSamplerAddressMode addrV = VK_SAMPLER_ADDRESS_MODE_REPEAT, float maxLod = 0.0f,
                            VkSamplerAddressMode addrW = VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, bool shadowCompare = false);

    // Shaders & pipelines
    VkShaderModule createShader(const uint32_t* words, uint32_t count);
    VkDescriptorSetLayout createSetLayout(const std::vector<VkDescriptorSetLayoutBinding>& bindings);
    VkDescriptorPool createPool(uint32_t maxSets, const std::vector<VkDescriptorPoolSize>& sizes);
    VkDescriptorSet allocSet(VkDescriptorPool pool, VkDescriptorSetLayout layout);
    VkPipelineLayout createPipeLayout(const std::vector<VkDescriptorSetLayout>& sets, uint32_t fragmentBytes = 0);
    VkPipeline makeGraphics(VkRenderPass rp, VkPipelineLayout layout,
                            VkShaderModule vs, const char* vsEntry,
                            VkShaderModule fs, const char* fsEntry,
                            const std::vector<VkVertexInputBindingDescription>& bindings,
                            const std::vector<VkVertexInputAttributeDescription>& attrs,
                            VkPrimitiveTopology topo = VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,
                            int blendMode = 0, bool depthTest = true, bool depthWrite = true,
                            VkCompareOp depthOp = VK_COMPARE_OP_LESS, VkCullModeFlags cull = VK_CULL_MODE_NONE,
                            int colorCount = 1, bool hasDepth = true, bool writeColor = true,
                            const VkSpecializationInfo* fragmentSpec = nullptr);
    VkPipeline makeCompute(VkPipelineLayout layout, VkShaderModule cs, const char* entry);

    // Commands
    VkCommandBuffer beginCmd();
    void submitCmd(VkCommandBuffer cmd, bool wait = true);
    void immediateSubmit(const std::function<void(VkCommandBuffer)>& fn);
    void waitIdle();

    void transition(VkCommandBuffer cmd, Img& im, VkImageLayout newLayout,
                    VkPipelineStageFlags srcStage, VkPipelineStageFlags dstStage,
                    VkAccessFlags srcAccess, VkAccessFlags dstAccess,
                    VkImageAspectFlags aspect = VK_IMAGE_ASPECT_COLOR_BIT);
    void transitionSimple(VkCommandBuffer cmd, Img& im, VkImageLayout newLayout);
    void copyImageToBuffer(VkCommandBuffer cmd, Img& im, VkBuffer dst, uint32_t w, uint32_t h);
    void copyImage(VkCommandBuffer cmd, Img& src, Img& dst, uint32_t w, uint32_t h);
    void blitImage(VkCommandBuffer cmd, Img& src, Img& dst);

    std::string deviceInfo() const;
};

const char* vkResultStr(VkResult r);
void vkCheck(VkResult r, const char* what);

#define VKCALL(x) do { VkResult _r = (x); if(_r != VK_SUCCESS) { fprintf(stderr, "[vk] %s failed: %s (%d)\n", #x, tl::vkResultStr(_r), (int)_r); } } while(0)
#define VKREQ(x) do { VkResult _r = (x); if(_r != VK_SUCCESS) { fprintf(stderr, "[vk] FATAL %s failed: %s (%d)\n", #x, tl::vkResultStr(_r), (int)_r); } } while(0)

} // namespace tl
