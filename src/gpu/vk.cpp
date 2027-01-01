#include "gpu/vk.h"
#include "platform/window.h"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <stdexcept>

namespace tl {

const char* vkResultStr(VkResult r){
    switch(r){
        case VK_SUCCESS: return "VK_SUCCESS";
        case VK_NOT_READY: return "VK_NOT_READY";
        case VK_TIMEOUT: return "VK_TIMEOUT";
        case VK_INCOMPLETE: return "VK_INCOMPLETE";
        case VK_ERROR_OUT_OF_HOST_MEMORY: return "OUT_OF_HOST_MEMORY";
        case VK_ERROR_OUT_OF_DEVICE_MEMORY: return "OUT_OF_DEVICE_MEMORY";
        case VK_ERROR_INITIALIZATION_FAILED: return "INITIALIZATION_FAILED";
        case VK_ERROR_DEVICE_LOST: return "DEVICE_LOST";
        case VK_ERROR_LAYER_NOT_PRESENT: return "LAYER_NOT_PRESENT";
        case VK_ERROR_EXTENSION_NOT_PRESENT: return "EXTENSION_NOT_PRESENT";
        case VK_ERROR_FEATURE_NOT_PRESENT: return "FEATURE_NOT_PRESENT";
        case VK_ERROR_INCOMPATIBLE_DRIVER: return "INCOMPATIBLE_DRIVER";
        case VK_ERROR_FORMAT_NOT_SUPPORTED: return "FORMAT_NOT_SUPPORTED";
        case VK_ERROR_SURFACE_LOST_KHR: return "SURFACE_LOST_KHR";
        default: return "VK_ERROR";
    }
}
void vkCheck(VkResult r, const char* what){ if(r!=VK_SUCCESS) fprintf(stderr,"[vk] %s -> %s\n", what, vkResultStr(r)); }

static std::string vkLowerCopy(const char* s){
    std::string r = s ? s : "";
    for(char& c : r) c = (char)tolower((unsigned char)c);
    return r;
}

bool Gpu::init(bool enableSurfaceExt, void* nativeWindow, const char* gpuFilter, bool validate,
               bool requestRayQuery){
    hasRayQuery = false;
#ifdef TL_HEADLESS
    if(enableSurfaceExt || nativeWindow){
        fprintf(stderr, "[vk] Window surfaces unavailable in headless builds\n");
        return false;
    }
#endif
    VkResult vr = volkInitialize();
    if(vr != VK_SUCCESS){ fprintf(stderr, "[vk] No Vulkan runtime (volkInitialize failed: %s)\n", vkResultStr(vr)); return false; }

    VkApplicationInfo app{ VK_STRUCTURE_TYPE_APPLICATION_INFO };
    app.pApplicationName = "Tideline";
    app.applicationVersion = VK_MAKE_VERSION(0, 1, 0);
    app.pEngineName = "Tideline Engine";
    app.engineVersion = VK_MAKE_VERSION(0, 1, 0);
    app.apiVersion = VK_API_VERSION_1_3;

    // ---- instance extensions / validation layer ----
    uint32_t availExtCount = 0;
    vkEnumerateInstanceExtensionProperties(nullptr, &availExtCount, nullptr);
    std::vector<VkExtensionProperties> availExts(availExtCount);
    if(availExtCount) vkEnumerateInstanceExtensionProperties(nullptr, &availExtCount, availExts.data());
    auto hasInstExt = [&](const char* n){
        for(auto& e : availExts) if(strcmp(e.extensionName, n) == 0) return true;
        return false;
    };

    std::vector<const char*> exts;
    const char* surfExt = nullptr;
#ifndef TL_HEADLESS
    if(enableSurfaceExt){
        surfExt = windowSurfaceExtensionName();
        if(!hasInstExt(VK_KHR_SURFACE_EXTENSION_NAME)){
            fprintf(stderr, "[vk] instance extension %s not available\n", VK_KHR_SURFACE_EXTENSION_NAME);
            return false;
        }
        if(!hasInstExt(surfExt)){
            fprintf(stderr, "[vk] instance extension %s not available\n", surfExt);
            return false;
        }
        exts.push_back(VK_KHR_SURFACE_EXTENSION_NAME);
        exts.push_back(surfExt);
    }
#endif

    std::vector<const char*> layers;
    {
        const char* ve = getenv("TIDELINE_VALIDATION");
        bool wantValidation = validate || (ve && ve[0] && ve[0] != '0');
        if(wantValidation){
            uint32_t lc = 0; vkEnumerateInstanceLayerProperties(&lc, nullptr);
            std::vector<VkLayerProperties> ls(lc);
            if(lc) vkEnumerateInstanceLayerProperties(&lc, ls.data());
            bool have = false;
            for(auto& l : ls) if(strcmp(l.layerName, "VK_LAYER_KHRONOS_validation") == 0) have = true;
            if(have){
                layers.push_back("VK_LAYER_KHRONOS_validation");
                if(hasInstExt(VK_EXT_DEBUG_UTILS_EXTENSION_NAME)) exts.push_back(VK_EXT_DEBUG_UTILS_EXTENSION_NAME);
                fprintf(stderr, "[vk] validation layer VK_LAYER_KHRONOS_validation enabled\n");
            } else {
                fprintf(stderr, "[vk] validation layer not installed; running without\n");
            }
        }
    }

    VkInstanceCreateInfo ici{ VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO };
    ici.pApplicationInfo = &app;
    ici.enabledLayerCount = (uint32_t)layers.size();
    ici.ppEnabledLayerNames = layers.empty() ? nullptr : layers.data();
    ici.enabledExtensionCount = (uint32_t)exts.size();
    ici.ppEnabledExtensionNames = exts.empty() ? nullptr : exts.data();
    vr = vkCreateInstance(&ici, nullptr, &instance);
    if(vr != VK_SUCCESS){
        fprintf(stderr, "[vk] vkCreateInstance failed: %s\n", vkResultStr(vr));
        instance = VK_NULL_HANDLE;
        return false;
    }
    volkLoadInstance(instance);

    auto failCleanup = [&](){
        if(allocator){ vmaDestroyAllocator(allocator); allocator = VK_NULL_HANDLE; }
        if(device){
            if(cmdPool){ vkDestroyCommandPool(device, cmdPool, nullptr); cmdPool = VK_NULL_HANDLE; }
            vkDestroyDevice(device, nullptr);
            device = VK_NULL_HANDLE;
        }
        if(surface && instance){ vkDestroySurfaceKHR(instance, surface, nullptr); surface = VK_NULL_HANDLE; }
        if(instance){
            if(vkDestroyInstance) vkDestroyInstance(instance, nullptr);
            instance = VK_NULL_HANDLE;
        }
        queue = VK_NULL_HANDLE;
        presentQueue = VK_NULL_HANDLE;
        presentFamily = 0;
        hasSurface = false;
        hasRayQuery = false;
        initialized = false;
    };

    // ---- window surface (only when a native window was supplied) ----
    hasSurface = false;
#ifndef TL_HEADLESS
    if(nativeWindow){
        void* s = nullptr;
        if(!windowCreateVkSurface(nativeWindow, (void*)instance, &s)){
            fprintf(stderr, "[vk] windowCreateVkSurface failed\n");
            failCleanup();
            return false;
        }
        surface = (VkSurfaceKHR)s;
        hasSurface = true;
    }
#endif
    if(hasSurface && (!vkGetPhysicalDeviceSurfaceSupportKHR || !vkGetPhysicalDeviceSurfaceCapabilitiesKHR ||
                      !vkGetPhysicalDeviceSurfaceFormatsKHR || !vkGetPhysicalDeviceSurfacePresentModesKHR)){
        fprintf(stderr, "[vk] surface instance procedures missing\n");
        failCleanup();
        return false;
    }

    // ---- physical device selection ----
    uint32_t pcount = 0;
    vkEnumeratePhysicalDevices(instance, &pcount, nullptr);
    if(pcount == 0){ fprintf(stderr, "[vk] no physical devices\n"); failCleanup(); return false; }
    std::vector<VkPhysicalDevice> pdevs(pcount);
    vkEnumeratePhysicalDevices(instance, &pcount, pdevs.data());

    std::string filter = vkLowerCopy(gpuFilter);
    int best = -1; int bestScore = -1;
    uint32_t bestQueueFamily = 0, bestPresentFamily = 0;
    for(uint32_t i = 0; i < pcount; i++){
        VkPhysicalDeviceProperties p; vkGetPhysicalDeviceProperties(pdevs[i], &p);
        if(!filter.empty()){
            std::string nm = vkLowerCopy(p.deviceName);
            if(nm.find(filter) == std::string::npos) continue;
        }
        // Slang uses DrawParameters for SV_VertexID. Check before ranking GPUs.
        if(p.apiVersion < VK_API_VERSION_1_3) continue;
        VkPhysicalDeviceShaderDrawParametersFeatures draw{ VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_SHADER_DRAW_PARAMETERS_FEATURES };
        VkPhysicalDeviceFeatures2 features{ VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FEATURES_2 };
        features.pNext = &draw;
        vkGetPhysicalDeviceFeatures2(pdevs[i], &features);
        if(!draw.shaderDrawParameters) continue;

        uint32_t ec = 0;
        vkEnumerateDeviceExtensionProperties(pdevs[i], nullptr, &ec, nullptr);
        std::vector<VkExtensionProperties> dex(ec);
        if(ec) vkEnumerateDeviceExtensionProperties(pdevs[i], nullptr, &ec, dex.data());
        bool hasSwap = false;
        for(auto& e : dex) if(strcmp(e.extensionName, VK_KHR_SWAPCHAIN_EXTENSION_NAME) == 0) hasSwap = true;
        if(hasSurface && !hasSwap) continue;

        uint32_t qn = 0; vkGetPhysicalDeviceQueueFamilyProperties(pdevs[i], &qn, nullptr);
        std::vector<VkQueueFamilyProperties> qfs(qn);
        if(qn) vkGetPhysicalDeviceQueueFamilyProperties(pdevs[i], &qn, qfs.data());
        int gc = -1;
        for(uint32_t q = 0; q < qn; q++){
            if((qfs[q].queueFlags & VK_QUEUE_GRAPHICS_BIT) && (qfs[q].queueFlags & VK_QUEUE_COMPUTE_BIT)){ gc = (int)q; break; }
        }
        if(gc < 0) continue;
        uint32_t qfam = (uint32_t)gc, pfam = (uint32_t)gc;
        if(hasSurface){
            std::vector<VkBool32> sup(qn, VK_FALSE);
            for(uint32_t q = 0; q < qn; q++)
                vkGetPhysicalDeviceSurfaceSupportKHR(pdevs[i], q, surface, &sup[q]);
            if(!sup[qfam]){
                int alt = -1;
                for(uint32_t q = 0; q < qn; q++) if(sup[q]){ alt = (int)q; break; }
                if(alt < 0) continue;
                pfam = (uint32_t)alt;
            }
        }
        int score = 0;
        if(p.deviceType == VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU) score += 1000;
        else if(p.deviceType == VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU) score += 100;
        if(score > bestScore){ bestScore = score; best = (int)i; bestQueueFamily = qfam; bestPresentFamily = pfam; }
    }
    if(best < 0){
        fprintf(stderr, "[vk] no suitable Vulkan 1.3 GPU with shaderDrawParameters%s%s\n",
                hasSurface ? " with window surface support" : "",
                filter.empty() ? "" : " matching --gpu filter");
        failCleanup();
        return false;
    }
    phys = pdevs[best];
    queueFamily = bestQueueFamily;
    presentFamily = hasSurface ? bestPresentFamily : bestQueueFamily;
    vkGetPhysicalDeviceProperties(phys, &props);
    vkGetPhysicalDeviceMemoryProperties(phys, &memProps);

    uint32_t extCount = 0;
    vkEnumerateDeviceExtensionProperties(phys, nullptr, &extCount, nullptr);
    std::vector<VkExtensionProperties> avail(extCount);
    if(extCount) vkEnumerateDeviceExtensionProperties(phys, nullptr, &extCount, avail.data());
    auto hasExt = [&](const char* n){ for(auto& e : avail) if(strcmp(e.extensionName, n) == 0) return true; return false; };
    hasSwapchainExt = hasExt(VK_KHR_SWAPCHAIN_EXTENSION_NAME);
    if(hasSurface && !hasSwapchainExt){
        fprintf(stderr, "[vk] GPU %s lacks VK_KHR_swapchain\n", props.deviceName);
        failCleanup();
        return false;
    }

    // ---- device queues (graphics/compute + optional separate present family) ----
    float prio = 1.0f;
    VkDeviceQueueCreateInfo qci[2]{};
    qci[0].sType = VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO;
    qci[0].queueFamilyIndex = queueFamily;
    qci[0].queueCount = 1;
    qci[0].pQueuePriorities = &prio;
    uint32_t qciCount = 1;
    if(presentFamily != queueFamily){
        qci[1].sType = VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO;
        qci[1].queueFamilyIndex = presentFamily;
        qci[1].queueCount = 1;
        qci[1].pQueuePriorities = &prio;
        qciCount = 2;
    }

    std::vector<const char*> dexts;
    hasMemoryBudget = hasExt(VK_EXT_MEMORY_BUDGET_EXTENSION_NAME);
    if(hasMemoryBudget) dexts.push_back(VK_EXT_MEMORY_BUDGET_EXTENSION_NAME);
    if(hasSurface) dexts.push_back(VK_KHR_SWAPCHAIN_EXTENSION_NAME);

    // Enable the optional features we use only when the selected device actually supports them
    // (requesting an unsupported feature fails vkCreateDevice, e.g. shaderInt64 on Intel iGPU).
    VkPhysicalDeviceFeatures supported{};
    vkGetPhysicalDeviceFeatures(phys, &supported);
    VkPhysicalDeviceFeatures feats{};
    feats.samplerAnisotropy = supported.samplerAnisotropy;
    feats.shaderInt64 = supported.shaderInt64;
    feats.fragmentStoresAndAtomics = supported.fragmentStoresAndAtomics;
    feats.vertexPipelineStoresAndAtomics = supported.vertexPipelineStoresAndAtomics;

    VkPhysicalDeviceShaderDrawParametersFeatures draw{ VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_SHADER_DRAW_PARAMETERS_FEATURES };
    draw.shaderDrawParameters = VK_TRUE;
    // Vulkan 1.3 covers SPIR-V 1.4, descriptor indexing and the core
    // device-address calls. Keep the existing adapter and queue selection
    // even when inline ray queries are unavailable on the selected device.
    const uint32_t baseExtensions = uint32_t(dexts.size());
    VkPhysicalDeviceRayQueryFeaturesKHR ray{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_RAY_QUERY_FEATURES_KHR};
    VkPhysicalDeviceAccelerationStructureFeaturesKHR accel{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_FEATURES_KHR};
    VkPhysicalDeviceBufferDeviceAddressFeatures address{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_BUFFER_DEVICE_ADDRESS_FEATURES};
    if(requestRayQuery && hasExt(VK_KHR_DEFERRED_HOST_OPERATIONS_EXTENSION_NAME) &&
       hasExt(VK_KHR_ACCELERATION_STRUCTURE_EXTENSION_NAME) && hasExt(VK_KHR_RAY_QUERY_EXTENSION_NAME)){
        VkPhysicalDeviceFeatures2 features{VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_FEATURES_2};
        features.pNext=&address;
        address.pNext=&accel;
        accel.pNext=&ray;
        vkGetPhysicalDeviceFeatures2(phys,&features);
        VkFormatProperties format{};
        vkGetPhysicalDeviceFormatProperties(phys,VK_FORMAT_R32G32B32_SFLOAT,&format);
        if(address.bufferDeviceAddress && accel.accelerationStructure && ray.rayQuery &&
           (format.bufferFeatures & VK_FORMAT_FEATURE_ACCELERATION_STRUCTURE_VERTEX_BUFFER_BIT_KHR)){
            // Request exactly the three bits used by TriangleScene, regardless
            // of support for capture/replay, host builds or indirect commands.
            address={VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_BUFFER_DEVICE_ADDRESS_FEATURES,&accel,VK_TRUE};
            accel={VK_STRUCTURE_TYPE_PHYSICAL_DEVICE_ACCELERATION_STRUCTURE_FEATURES_KHR,&ray,VK_TRUE};
            draw.pNext=&address;
            dexts.push_back(VK_KHR_DEFERRED_HOST_OPERATIONS_EXTENSION_NAME);
            dexts.push_back(VK_KHR_ACCELERATION_STRUCTURE_EXTENSION_NAME);
            dexts.push_back(VK_KHR_RAY_QUERY_EXTENSION_NAME);
        }
    }
    VkDeviceCreateInfo dci{ VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO };
    dci.pNext = &draw;
    dci.queueCreateInfoCount = qciCount;
    dci.pQueueCreateInfos = qci;
    dci.enabledExtensionCount = (uint32_t)dexts.size();
    dci.ppEnabledExtensionNames = dexts.empty() ? nullptr : dexts.data();
    dci.pEnabledFeatures = &feats;
    vr = vkCreateDevice(phys, &dci, nullptr, &device);
    if(vr!=VK_SUCCESS && draw.pNext && vr!=VK_ERROR_DEVICE_LOST){
        fprintf(stderr,"[vk] Optional ray features rejected (%s), retrying raster device\n",vkResultStr(vr));
        draw.pNext=nullptr;
        dci.enabledExtensionCount=baseExtensions;
        dci.ppEnabledExtensionNames=baseExtensions ? dexts.data() : nullptr;
        device=VK_NULL_HANDLE;
        vr=vkCreateDevice(phys,&dci,nullptr,&device);
    }
    if(vr != VK_SUCCESS){
        fprintf(stderr, "[vk] vkCreateDevice failed: %s\n", vkResultStr(vr));
        device = VK_NULL_HANDLE;
        failCleanup();
        return false;
    }
    volkLoadDevice(device);
    hasRayQuery = draw.pNext && vkGetBufferDeviceAddress && vkGetAccelerationStructureBuildSizesKHR &&
                  vkCreateAccelerationStructureKHR && vkDestroyAccelerationStructureKHR &&
                  vkGetAccelerationStructureDeviceAddressKHR && vkCmdBuildAccelerationStructuresKHR;
    if(requestRayQuery)
        fprintf(stderr,"[vk] Ray queries %s\n",hasRayQuery ? "enabled" : "unavailable, using raster lighting");
    if(hasSurface && (!vkCreateSwapchainKHR || !vkGetSwapchainImagesKHR || !vkAcquireNextImageKHR ||
                      !vkQueuePresentKHR || !vkDestroySwapchainKHR)){
        fprintf(stderr, "[vk] swapchain device procedures missing\n");
        failCleanup();
        return false;
    }
    vkGetDeviceQueue(device, queueFamily, 0, &queue);
    if(presentFamily == queueFamily){
        presentQueue = queue;
    } else {
        presentQueue = VK_NULL_HANDLE;
        vkGetDeviceQueue(device, presentFamily, 0, &presentQueue);
    }
    if(hasSurface && !presentQueue){
        fprintf(stderr, "[vk] failed to get present queue (family %u)\n", presentFamily);
        failCleanup();
        return false;
    }

    VkCommandPoolCreateInfo cpci{ VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO };
    cpci.flags = VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT;
    cpci.queueFamilyIndex = queueFamily;
    if(vkCreateCommandPool(device, &cpci, nullptr, &cmdPool) != VK_SUCCESS){
        fprintf(stderr, "[vk] vkCreateCommandPool failed\n");
        cmdPool = VK_NULL_HANDLE;
        failCleanup();
        return false;
    }

    VmaVulkanFunctions vmaFns{};
    vmaFns.vkGetInstanceProcAddr = vkGetInstanceProcAddr;
    vmaFns.vkGetDeviceProcAddr = vkGetDeviceProcAddr;
    VmaAllocatorCreateInfo aci{};
    if(hasMemoryBudget) aci.flags |= VMA_ALLOCATOR_CREATE_EXT_MEMORY_BUDGET_BIT;
    if(hasRayQuery) aci.flags |= VMA_ALLOCATOR_CREATE_BUFFER_DEVICE_ADDRESS_BIT;
    aci.instance = instance;
    aci.physicalDevice = phys;
    aci.device = device;
    aci.vulkanApiVersion = VK_API_VERSION_1_3;
    aci.pVulkanFunctions = &vmaFns;
    vr = vmaCreateAllocator(&aci, &allocator);
    if(vr != VK_SUCCESS){
        fprintf(stderr, "[vk] vmaCreateAllocator failed: %s\n", vkResultStr(vr));
        failCleanup();
        return false;
    }

    initialized = true;
    fprintf(stderr, "[tideline] GPU: %s (%s)\n", props.deviceName,
            props.deviceType==VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU ? "discrete" :
            props.deviceType==VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU ? "integrated" : "other");
    if(hasSurface){
        fprintf(stderr, "[vk] surface: %s | queues: graphics/compute=%u present=%u%s\n",
                surfExt, queueFamily, presentFamily,
                presentFamily == queueFamily ? " (shared)" : " (separate)");
    }
    return true;
}

// Estimate space for textures, crediting existing images. Keep headroom for
// geometry, swapchain images, transient uploads and driver overhead.
VkDeviceSize Gpu::localTextureBudget(VkDeviceSize resident) const {
    VmaBudget budgets[VK_MAX_MEMORY_HEAPS]{};
    vmaGetHeapBudgets(allocator, budgets);
    VkDeviceSize available = 0;
    for(uint32_t i=0; i<memProps.memoryHeapCount; ++i){
        if(!(memProps.memoryHeaps[i].flags & VK_MEMORY_HEAP_DEVICE_LOCAL_BIT)) continue;
        const auto& b = budgets[i];
        // VMA can reuse unused space in committed blocks. Do not charge old
        // targets twice when re-evaluating the ceiling on a running device.
        const auto& stats = b.statistics;
        VkDeviceSize reusable = stats.blockBytes - stats.allocationBytes +
                                std::min(stats.allocationBytes, resident);
        VkDeviceSize other = b.usage - std::min(reusable, b.usage);
        if(b.budget > other) available = std::max(available, b.budget - other);
    }
    return available / 4 * 3;
}

void Gpu::shutdown(){
    if(device) vkDeviceWaitIdle(device);
    if(allocator){ vmaDestroyAllocator(allocator); allocator = VK_NULL_HANDLE; }
    if(cmdPool && device){ vkDestroyCommandPool(device, cmdPool, nullptr); cmdPool = VK_NULL_HANDLE; }
    if(device){ vkDestroyDevice(device, nullptr); device = VK_NULL_HANDLE; }
    if(surface && instance){ vkDestroySurfaceKHR(instance, surface, nullptr); surface = VK_NULL_HANDLE; }
    if(instance){ vkDestroyInstance(instance, nullptr); instance = VK_NULL_HANDLE; }
    queue = VK_NULL_HANDLE;
    presentQueue = VK_NULL_HANDLE;
    presentFamily = 0;
    hasSurface = false;
    hasRayQuery = false;
    initialized = false;
}

std::string Gpu::deviceInfo() const {
    char buf[256];
    snprintf(buf,sizeof buf,"%s | API %u.%u.%u | VRAM %.0f MB", props.deviceName,
             VK_API_VERSION_MAJOR(props.apiVersion), VK_API_VERSION_MINOR(props.apiVersion), VK_API_VERSION_PATCH(props.apiVersion),
             props.limits.sparseAddressSpaceSize ? 0.0 : 0.0);
    return buf;
}

Buf Gpu::createBuffer(VkDeviceSize size, VkBufferUsageFlags usage, VmaMemoryUsage memUsage, bool map){
    Buf b; b.size = size;
    VkBufferCreateInfo bci{ VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO };
    bci.size = size; bci.usage = usage; bci.sharingMode = VK_SHARING_MODE_EXCLUSIVE;
    VmaAllocationCreateInfo aci{};
    aci.usage = memUsage;
    if(map) aci.flags |= VMA_ALLOCATION_CREATE_MAPPED_BIT;
    VmaAllocationInfo info{};
    VkResult r = vmaCreateBuffer(allocator, &bci, &aci, &b.handle, &b.alloc, &info);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createBuffer(%llu) failed: %s\n", (unsigned long long)size, vkResultStr(r)); }
    if(map) b.mapped = info.pMappedData;
    return b;
}
void Gpu::destroyBuffer(Buf& b){ if(b.handle){ vmaDestroyBuffer(allocator, b.handle, b.alloc); b = Buf(); } }
void Gpu::writeBuffer(const Buf& b, const void* data, size_t bytes, size_t offset){
    if(!bytes) return;
    if(!b.mapped){ fprintf(stderr,"[vk] writeBuffer: not mapped\n"); return; }
    memcpy((uint8_t*)b.mapped + offset, data, bytes);
    vmaFlushAllocation(allocator, b.alloc, offset, bytes);
}
void Gpu::uploadToBuffer(Buf& b, const void* data, size_t bytes, size_t offset){
    if(!bytes) return;
    if(b.mapped){ writeBuffer(b, data, bytes, offset); return; }
    Buf staging = createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    writeBuffer(staging, data, bytes, 0);
    immediateSubmit([&](VkCommandBuffer cmd){
        VkBufferCopy c{}; c.srcOffset=0; c.dstOffset=offset; c.size=bytes;
        vkCmdCopyBuffer(cmd, staging.handle, b.handle, 1, &c);
    });
    destroyBuffer(staging);
}

Img Gpu::createImage(uint32_t w, uint32_t h, VkFormat fmt, VkImageUsageFlags usage,
                     VkImageAspectFlags aspect, VkSampleCountFlagBits samples, uint32_t mipLevels, VkImageCreateFlags flags){
    Img im; im.w=w; im.h=h; im.d=1; im.format=fmt; im.layout = VK_IMAGE_LAYOUT_UNDEFINED;
    VkImageCreateInfo ici{ VK_STRUCTURE_TYPE_IMAGE_CREATE_INFO };
    ici.flags = flags;
    ici.imageType = VK_IMAGE_TYPE_2D;
    ici.format = fmt;
    ici.extent = {w,h,1};
    ici.mipLevels = mipLevels;
    ici.arrayLayers = 1;
    ici.samples = samples;
    ici.tiling = VK_IMAGE_TILING_OPTIMAL;
    ici.usage = usage;
    ici.sharingMode = VK_SHARING_MODE_EXCLUSIVE;
    ici.initialLayout = VK_IMAGE_LAYOUT_UNDEFINED;
    VmaAllocationCreateInfo aci{};
    aci.usage = VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE;
    VkResult r = vmaCreateImage(allocator, &ici, &aci, &im.image, &im.alloc, nullptr);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createImage %ux%u fmt %d failed: %s\n", w,h,(int)fmt, vkResultStr(r)); return im; }
    VkImageViewCreateInfo vci{ VK_STRUCTURE_TYPE_IMAGE_VIEW_CREATE_INFO };
    vci.image = im.image;
    vci.viewType = VK_IMAGE_VIEW_TYPE_2D;
    vci.format = fmt;
    vci.subresourceRange.aspectMask = aspect;
    vci.subresourceRange.baseMipLevel = 0;
    vci.subresourceRange.levelCount = mipLevels;
    vci.subresourceRange.baseArrayLayer = 0;
    vci.subresourceRange.layerCount = 1;
    VKREQ(vkCreateImageView(device, &vci, nullptr, &im.view));
    return im;
}
Img Gpu::createImage3D(uint32_t w, uint32_t h, uint32_t d, VkFormat fmt, VkImageUsageFlags usage, uint32_t mipLevels){
    Img im; im.w=w; im.h=h; im.d=d; im.format=fmt; im.layout = VK_IMAGE_LAYOUT_UNDEFINED;
    VkImageCreateInfo ici{ VK_STRUCTURE_TYPE_IMAGE_CREATE_INFO };
    ici.imageType = VK_IMAGE_TYPE_3D;
    ici.format = fmt;
    ici.extent = {w,h,d};
    ici.mipLevels = mipLevels;
    ici.arrayLayers = 1;
    ici.samples = VK_SAMPLE_COUNT_1_BIT;
    ici.tiling = VK_IMAGE_TILING_OPTIMAL;
    ici.usage = usage;
    ici.sharingMode = VK_SHARING_MODE_EXCLUSIVE;
    ici.initialLayout = VK_IMAGE_LAYOUT_UNDEFINED;
    VmaAllocationCreateInfo aci{};
    aci.usage = VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE;
    VkResult r = vmaCreateImage(allocator, &ici, &aci, &im.image, &im.alloc, nullptr);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createImage3D %ux%ux%u fmt %d failed: %s\n", w,h,d,(int)fmt, vkResultStr(r)); return im; }
    VkImageViewCreateInfo vci{ VK_STRUCTURE_TYPE_IMAGE_VIEW_CREATE_INFO };
    vci.image = im.image;
    vci.viewType = VK_IMAGE_VIEW_TYPE_3D;
    vci.format = fmt;
    vci.subresourceRange.aspectMask = VK_IMAGE_ASPECT_COLOR_BIT;
    vci.subresourceRange.baseMipLevel = 0;
    vci.subresourceRange.levelCount = mipLevels;
    vci.subresourceRange.baseArrayLayer = 0;
    vci.subresourceRange.layerCount = 1;
    VKREQ(vkCreateImageView(device, &vci, nullptr, &im.view));
    return im;
}
void Gpu::destroyImage(Img& im){
    if(im.view){ vkDestroyImageView(device, im.view, nullptr); im.view=VK_NULL_HANDLE; }
    if(im.image){ vmaDestroyImage(allocator, im.image, im.alloc); im.image=VK_NULL_HANDLE; im.alloc=VK_NULL_HANDLE; }
    im = Img();
}

VkSampler Gpu::createSampler(VkFilter filter, VkSamplerAddressMode addr, VkSamplerMipmapMode mip, VkSamplerAddressMode addrV, float maxLod, VkSamplerAddressMode addrW, bool shadowCompare){
    VkSamplerCreateInfo sci{ VK_STRUCTURE_TYPE_SAMPLER_CREATE_INFO };
    sci.magFilter = filter; sci.minFilter = filter;
    sci.mipmapMode = mip;
    sci.addressModeU = addr; sci.addressModeV = addrV; sci.addressModeW = addrW;
    sci.maxLod = maxLod;
    sci.minLod = 0.0f;
    sci.compareEnable = shadowCompare;
    sci.compareOp = VK_COMPARE_OP_LESS_OR_EQUAL;
    sci.anisotropyEnable = VK_FALSE;
    VkSampler s = VK_NULL_HANDLE;
    VKREQ(vkCreateSampler(device, &sci, nullptr, &s));
    return s;
}

VkShaderModule Gpu::createShader(const uint32_t* words, uint32_t count){
    VkShaderModuleCreateInfo ci{ VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO };
    ci.codeSize = (size_t)count * 4;
    ci.pCode = words;
    VkShaderModule m = VK_NULL_HANDLE;
    VkResult r = vkCreateShaderModule(device, &ci, nullptr, &m);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createShader failed: %s\n", vkResultStr(r)); }
    return m;
}

VkDescriptorSetLayout Gpu::createSetLayout(const std::vector<VkDescriptorSetLayoutBinding>& bindings){
    VkDescriptorSetLayoutCreateInfo ci{ VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO };
    ci.bindingCount = (uint32_t)bindings.size();
    ci.pBindings = bindings.data();
    VkDescriptorSetLayout l = VK_NULL_HANDLE;
    VkResult r = vkCreateDescriptorSetLayout(device, &ci, nullptr, &l);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createSetLayout failed: %s\n", vkResultStr(r)); }
    return l;
}
VkDescriptorPool Gpu::createPool(uint32_t maxSets, const std::vector<VkDescriptorPoolSize>& sizes){
    VkDescriptorPoolCreateInfo ci{ VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO };
    ci.flags = VK_DESCRIPTOR_POOL_CREATE_FREE_DESCRIPTOR_SET_BIT;
    ci.maxSets = maxSets;
    ci.poolSizeCount = (uint32_t)sizes.size();
    ci.pPoolSizes = sizes.data();
    VkDescriptorPool p = VK_NULL_HANDLE;
    VKREQ(vkCreateDescriptorPool(device, &ci, nullptr, &p));
    return p;
}
VkDescriptorSet Gpu::allocSet(VkDescriptorPool pool, VkDescriptorSetLayout layout){
    VkDescriptorSetAllocateInfo ai{ VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO };
    ai.descriptorPool = pool; ai.descriptorSetCount = 1; ai.pSetLayouts = &layout;
    VkDescriptorSet s = VK_NULL_HANDLE;
    VkResult r = vkAllocateDescriptorSets(device, &ai, &s);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] allocSet failed: %s\n", vkResultStr(r)); }
    return s;
}
VkPipelineLayout Gpu::createPipeLayout(const std::vector<VkDescriptorSetLayout>& sets, uint32_t fragmentBytes){
    VkPipelineLayoutCreateInfo ci{ VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO };
    VkPushConstantRange fragment{VK_SHADER_STAGE_FRAGMENT_BIT, 0, fragmentBytes};
    if(fragmentBytes){ ci.pushConstantRangeCount=1; ci.pPushConstantRanges=&fragment; }
    ci.setLayoutCount = (uint32_t)sets.size();
    ci.pSetLayouts = sets.empty() ? nullptr : sets.data();
    VkPipelineLayout l = VK_NULL_HANDLE;
    VkResult r = vkCreatePipelineLayout(device, &ci, nullptr, &l);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createPipeLayout failed: %s\n", vkResultStr(r)); }
    return l;
}

VkPipeline Gpu::makeGraphics(VkRenderPass rp, VkPipelineLayout layout,
                             VkShaderModule vs, const char* vsEntry,
                             VkShaderModule fs, const char* fsEntry,
                             const std::vector<VkVertexInputBindingDescription>& bindings,
                             const std::vector<VkVertexInputAttributeDescription>& attrs,
                             VkPrimitiveTopology topo, int blendMode, bool depthTest, bool depthWrite,
                             VkCompareOp depthOp, VkCullModeFlags cull, int colorCount, bool hasDepth, bool writeColor,
                             const VkSpecializationInfo* fragmentSpec){
    VkPipelineShaderStageCreateInfo stages[2]{};
    stages[0].sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
    stages[0].stage = VK_SHADER_STAGE_VERTEX_BIT; stages[0].module = vs; stages[0].pName = vsEntry;
    stages[1].sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
    stages[1].stage = VK_SHADER_STAGE_FRAGMENT_BIT; stages[1].module = fs; stages[1].pName = fsEntry;
    stages[1].pSpecializationInfo = fragmentSpec;
    VkPipelineVertexInputStateCreateInfo vi{ VK_STRUCTURE_TYPE_PIPELINE_VERTEX_INPUT_STATE_CREATE_INFO };
    vi.vertexBindingDescriptionCount = (uint32_t)bindings.size();
    vi.pVertexBindingDescriptions = bindings.empty() ? nullptr : bindings.data();
    vi.vertexAttributeDescriptionCount = (uint32_t)attrs.size();
    vi.pVertexAttributeDescriptions = attrs.empty() ? nullptr : attrs.data();
    VkPipelineInputAssemblyStateCreateInfo ia{ VK_STRUCTURE_TYPE_PIPELINE_INPUT_ASSEMBLY_STATE_CREATE_INFO };
    ia.topology = topo; ia.primitiveRestartEnable = VK_FALSE;
    VkPipelineViewportStateCreateInfo vp{ VK_STRUCTURE_TYPE_PIPELINE_VIEWPORT_STATE_CREATE_INFO };
    vp.viewportCount = 1; vp.scissorCount = 1;
    VkPipelineRasterizationStateCreateInfo rs{ VK_STRUCTURE_TYPE_PIPELINE_RASTERIZATION_STATE_CREATE_INFO };
    rs.depthClampEnable = VK_FALSE; rs.rasterizerDiscardEnable = VK_FALSE;
    rs.polygonMode = VK_POLYGON_MODE_FILL;
    rs.cullMode = cull; rs.frontFace = VK_FRONT_FACE_COUNTER_CLOCKWISE;
    rs.depthBiasEnable = VK_FALSE; rs.lineWidth = 1.0f;
    VkPipelineMultisampleStateCreateInfo ms{ VK_STRUCTURE_TYPE_PIPELINE_MULTISAMPLE_STATE_CREATE_INFO };
    ms.rasterizationSamples = VK_SAMPLE_COUNT_1_BIT;
    ms.sampleShadingEnable = VK_FALSE;
    VkPipelineDepthStencilStateCreateInfo ds{ VK_STRUCTURE_TYPE_PIPELINE_DEPTH_STENCIL_STATE_CREATE_INFO };
    ds.depthTestEnable = depthTest ? VK_TRUE : VK_FALSE;
    ds.depthWriteEnable = depthWrite ? VK_TRUE : VK_FALSE;
    ds.depthCompareOp = depthOp;
    ds.depthBoundsTestEnable = VK_FALSE; ds.stencilTestEnable = VK_FALSE;
    VkPipelineColorBlendAttachmentState cba{};
    if(writeColor) cba.colorWriteMask = VK_COLOR_COMPONENT_R_BIT|VK_COLOR_COMPONENT_G_BIT|VK_COLOR_COMPONENT_B_BIT|VK_COLOR_COMPONENT_A_BIT;
    cba.blendEnable = (blendMode != 0) ? VK_TRUE : VK_FALSE;
    if (blendMode == 2) { // additive
        cba.srcColorBlendFactor = VK_BLEND_FACTOR_SRC_ALPHA;
        cba.dstColorBlendFactor = VK_BLEND_FACTOR_ONE;
        cba.srcAlphaBlendFactor = VK_BLEND_FACTOR_ONE;
        cba.dstAlphaBlendFactor = VK_BLEND_FACTOR_ONE;
    } else {
        cba.srcColorBlendFactor = VK_BLEND_FACTOR_SRC_ALPHA;
        cba.dstColorBlendFactor = VK_BLEND_FACTOR_ONE_MINUS_SRC_ALPHA;
        cba.srcAlphaBlendFactor = VK_BLEND_FACTOR_ONE;
        cba.dstAlphaBlendFactor = VK_BLEND_FACTOR_ONE_MINUS_SRC_ALPHA;
    }
    cba.colorBlendOp = VK_BLEND_OP_ADD;
    cba.alphaBlendOp = VK_BLEND_OP_ADD;
    VkPipelineColorBlendStateCreateInfo cb{ VK_STRUCTURE_TYPE_PIPELINE_COLOR_BLEND_STATE_CREATE_INFO };
    cb.logicOpEnable = VK_FALSE;
    std::vector<VkPipelineColorBlendAttachmentState> atts(std::max(colorCount,1), cba);
    cb.attachmentCount = colorCount;
    cb.pAttachments = atts.data();
    VkDynamicState dyn[2] = { VK_DYNAMIC_STATE_VIEWPORT, VK_DYNAMIC_STATE_SCISSOR };
    VkPipelineDynamicStateCreateInfo dynci{ VK_STRUCTURE_TYPE_PIPELINE_DYNAMIC_STATE_CREATE_INFO };
    dynci.dynamicStateCount = 2; dynci.pDynamicStates = dyn;
    VkGraphicsPipelineCreateInfo pci{ VK_STRUCTURE_TYPE_GRAPHICS_PIPELINE_CREATE_INFO };
    pci.stageCount = 2; pci.pStages = stages;
    pci.pVertexInputState = &vi;
    pci.pInputAssemblyState = &ia;
    pci.pViewportState = &vp;
    pci.pRasterizationState = &rs;
    pci.pMultisampleState = &ms;
    pci.pDepthStencilState = hasDepth ? &ds : nullptr;
    pci.pColorBlendState = &cb;
    pci.pDynamicState = &dynci;
    pci.layout = layout;
    pci.renderPass = rp;
    pci.subpass = 0;
    VkPipeline pipe = VK_NULL_HANDLE;
    VkResult r = vkCreateGraphicsPipelines(device, VK_NULL_HANDLE, 1, &pci, nullptr, &pipe);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createGraphicsPipelines failed: %s (vs %s, fs %s)\n", vkResultStr(r), vsEntry?vsEntry:"", fsEntry?fsEntry:""); }
    return pipe;
}
VkPipeline Gpu::makeCompute(VkPipelineLayout layout, VkShaderModule cs, const char* entry){
    VkComputePipelineCreateInfo ci{ VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO };
    ci.stage.sType = VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO;
    ci.stage.stage = VK_SHADER_STAGE_COMPUTE_BIT;
    ci.stage.module = cs; ci.stage.pName = entry;
    ci.layout = layout;
    VkPipeline p = VK_NULL_HANDLE;
    VkResult r = vkCreateComputePipelines(device, VK_NULL_HANDLE, 1, &ci, nullptr, &p);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] createComputePipelines(%s) failed: %s\n", entry?entry:"", vkResultStr(r)); }
    return p;
}

VkCommandBuffer Gpu::beginCmd(){
    VkCommandBufferAllocateInfo ai{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO };
    ai.commandPool = cmdPool; ai.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY; ai.commandBufferCount = 1;
    VkCommandBuffer cmd = VK_NULL_HANDLE;
    VKREQ(vkAllocateCommandBuffers(device, &ai, &cmd));
    VkCommandBufferBeginInfo bi{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO };
    bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
    VKREQ(vkBeginCommandBuffer(cmd, &bi));
    return cmd;
}
void Gpu::submitCmd(VkCommandBuffer cmd, bool wait){
    VKREQ(vkEndCommandBuffer(cmd));
    VkSubmitInfo si{ VK_STRUCTURE_TYPE_SUBMIT_INFO };
    si.commandBufferCount = 1; si.pCommandBuffers = &cmd;
    VkResult r = vkQueueSubmit(queue, 1, &si, VK_NULL_HANDLE);
    if(r != VK_SUCCESS) fprintf(stderr, "[vk] vkQueueSubmit failed: %s\n", vkResultStr(r));
    if(wait) vkQueueWaitIdle(queue);
    vkFreeCommandBuffers(device, cmdPool, 1, &cmd);
}
void Gpu::immediateSubmit(const std::function<void(VkCommandBuffer)>& fn){
    VkCommandBuffer cmd = beginCmd();
    fn(cmd);
    submitCmd(cmd, true);
}
void Gpu::waitIdle(){ vkQueueWaitIdle(queue); }

void Gpu::transition(VkCommandBuffer cmd, Img& im, VkImageLayout newLayout,
                     VkPipelineStageFlags srcStage, VkPipelineStageFlags dstStage,
                     VkAccessFlags srcAccess, VkAccessFlags dstAccess, VkImageAspectFlags aspect){
    if(im.layout == newLayout) return;
    VkImageMemoryBarrier b{ VK_STRUCTURE_TYPE_IMAGE_MEMORY_BARRIER };
    b.srcAccessMask = srcAccess; b.dstAccessMask = dstAccess;
    b.oldLayout = im.layout; b.newLayout = newLayout;
    b.srcQueueFamilyIndex = VK_QUEUE_FAMILY_IGNORED; b.dstQueueFamilyIndex = VK_QUEUE_FAMILY_IGNORED;
    b.image = im.image;
    // Img tracks one layout shared by all mip levels in the view.
    b.subresourceRange = { aspect, 0, VK_REMAINING_MIP_LEVELS, 0, 1 };
    vkCmdPipelineBarrier(cmd, srcStage, dstStage, 0, 0, nullptr, 0, nullptr, 1, &b);
    im.layout = newLayout;
}
void Gpu::transitionSimple(VkCommandBuffer cmd, Img& im, VkImageLayout newLayout){
    transition(cmd, im, newLayout, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
               VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_MEMORY_READ_BIT|VK_ACCESS_MEMORY_WRITE_BIT);
}
void Gpu::copyImageToBuffer(VkCommandBuffer cmd, Img& im, VkBuffer dst, uint32_t w, uint32_t h){
    // The LDR target stays in TRANSFER_SRC. Sampled textures need their layout restored.
    const VkImageLayout original = im.layout;
    transition(cmd, im, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    VkBufferImageCopy c{}; c.bufferOffset=0; c.bufferRowLength=0; c.bufferImageHeight=0;
    c.imageSubresource = { VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1 };
    c.imageOffset = {0,0,0}; c.imageExtent = {w,h,1};
    vkCmdCopyImageToBuffer(cmd, im.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, dst, 1, &c);
    transition(cmd, im, original, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_READ_BIT, VK_ACCESS_MEMORY_READ_BIT);
}
void Gpu::copyImage(VkCommandBuffer cmd, Img& src, Img& dst, uint32_t w, uint32_t h){
    transition(cmd, src, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    transition(cmd, dst, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
    VkImageCopy c{}; c.srcSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.dstSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
    c.extent = {w,h,1};
    vkCmdCopyImage(cmd, src.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, dst.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
    transition(cmd, dst, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_MEMORY_READ_BIT);
    // leave src in TRANSFER_SRC (caller transitions)
}
void Gpu::blitImage(VkCommandBuffer cmd, Img& src, Img& dst){
    transition(cmd, src, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    transition(cmd, dst, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_ACCESS_MEMORY_WRITE_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
    VkImageBlit b{};
    b.srcSubresource = {VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
    b.srcOffsets[1] = {(int32_t)src.w,(int32_t)src.h,1};
    b.dstSubresource = {VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
    b.dstOffsets[1] = {(int32_t)dst.w,(int32_t)dst.h,1};
    vkCmdBlitImage(cmd, src.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, dst.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &b, VK_FILTER_LINEAR);
    transition(cmd, dst, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_MEMORY_READ_BIT);
}

} // namespace tl
