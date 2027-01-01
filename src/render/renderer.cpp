#include "sim/checkpoint.h"
#include "sim/river.h"
#include "physics/engine/incident_waves.h"
#include "physics/engine/droplet_phase.h"
#include "world/surface_river.h"
#include "world/river_bank.h"
#include "physics/engine/timestep.h"
#include "physics/engine/succession.h"
#include "render/renderer.h"
#include "render/grid_lod.h"
#include "render/frustum.h"
#include <cstdlib>
#include "core/params.h"
#include "core/precipitation.h"
#include "shaders_embedded.h"
#include "stb_image_write.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <chrono>
#include <future>
#include <algorithm>
#include <fstream>

namespace tl {

enum {
    U_CLIP0=0, U_CLIP1, U_CLIP2, U_CLIP3, U_CAMPOS, U_CAMRIGHT, U_CAMUP, U_CAMFWD,
    U_SUNDIR, U_SUNCOLOR, U_SUNVP0, U_SUNVP1, U_SUNVP2, U_SUNVP3,
    U_P0, U_P1, U_P2, U_P3, U_P4, U_P5, U_P6, U_P7, U_P8, U_P9, U_P10, U_P11, U_P12,
    U_P13, U_P14, U_P15, U_P16, U_P17, U_REFLVP0, U_REFLVP1, U_REFLVP2, U_REFLVP3, U_WAVE, U_P18 = U_WAVE + 23, U_P19, U_SHADOW_TILES, U_WEATHER=U_SHADOW_TILES+3,
    U_SPECTRUM, U_WATER_BEAM=U_SPECTRUM+radiometry::Sunlight::count, U_WATER_DIFFUSE, U_WATER_RETURN
};
static_assert(sizeof(UboData)==(U_WATER_RETURN+1)*4*sizeof(float));
static inline void set4(UboData& d, int idx, float x, float y, float z, float w){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=w; }
static inline void setRows(UboData& d, int base, const float rows[4][4]){
    for(int r=0;r<4;r++) for(int c=0;c<4;c++) d.f[base+r][c]=rows[r][c];
}
static inline void setVec4(UboData& d, int idx, float x, float y, float z){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=0; }

// Optional post variants omit the foreground volume march below cloud base.
// Keep the general pipelines for elevated cameras and as driver fallbacks.
static constexpr uint32_t belowBase = 1;
static constexpr VkSpecializationMapEntry postKey{0,0,sizeof(belowBase)};
static constexpr VkSpecializationInfo belowBaseSpec{1,&postKey,sizeof(belowBase),&belowBase};

static const int SKY_W = 1024, SKY_H = 512;
static constexpr float cameraNear=0.15f, cameraFar=30000.f;
// No floating ambient dust: type 0 = fine wind-lifted sand grains, type 1 = saltating sand,
// type 2 = breaking-wave spray droplets (emitted from the swash state), type 3 = footstep splash.

// ---------------------------------------------------------------- descriptor write helpers
namespace {
struct DescLayoutBuilder {
    std::vector<VkDescriptorSetLayoutBinding> b;
    DescLayoutBuilder& add(uint32_t binding, VkDescriptorType type, VkShaderStageFlags stages){
        VkDescriptorSetLayoutBinding x{}; x.binding=binding; x.descriptorType=type; x.descriptorCount=1; x.stageFlags=stages; b.push_back(x); return *this;
    }
};
void writeImg(Gpu& g, VkDescriptorSet ds, uint32_t binding, VkImageView view, VkImageLayout layout, VkDescriptorType type = VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE){
    VkDescriptorImageInfo ii{}; ii.imageView=view; ii.imageLayout=layout; ii.sampler=VK_NULL_HANDLE;
    VkWriteDescriptorSet w{ VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET };
    w.dstSet=ds; w.dstBinding=binding; w.descriptorCount=1; w.descriptorType=type; w.pImageInfo=&ii;
    vkUpdateDescriptorSets(g.device,1,&w,0,nullptr);
}
void writeSampler(Gpu& g, VkDescriptorSet ds, uint32_t binding, VkSampler s){
    VkDescriptorImageInfo ii{}; ii.sampler=s;
    VkWriteDescriptorSet w{ VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET };
    w.dstSet=ds; w.dstBinding=binding; w.descriptorCount=1; w.descriptorType=VK_DESCRIPTOR_TYPE_SAMPLER; w.pImageInfo=&ii;
    vkUpdateDescriptorSets(g.device,1,&w,0,nullptr);
}
void writeUbo(Gpu& g, VkDescriptorSet ds, uint32_t binding, const Buf& b, VkDeviceSize range = sizeof(UboData), VkDescriptorType type = VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER){
    VkDescriptorBufferInfo bi{}; bi.buffer=b.handle; bi.offset=0; bi.range=range;
    VkWriteDescriptorSet w{ VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET };
    w.dstSet=ds; w.dstBinding=binding; w.descriptorCount=1; w.descriptorType=type; w.pBufferInfo=&bi;
    vkUpdateDescriptorSets(g.device,1,&w,0,nullptr);
}
void writeSsbo(Gpu& g, VkDescriptorSet ds, uint32_t binding, const Buf& b, VkDeviceSize range){
    VkDescriptorBufferInfo bi{}; bi.buffer=b.handle; bi.offset=0; bi.range=range;
    VkWriteDescriptorSet w{ VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET };
    w.dstSet=ds; w.dstBinding=binding; w.descriptorCount=1; w.descriptorType=VK_DESCRIPTOR_TYPE_STORAGE_BUFFER; w.pBufferInfo=&bi;
    vkUpdateDescriptorSets(g.device,1,&w,0,nullptr);
}
VkRenderPass makeColorDepthRP(Gpu& g, VkFormat colorFmt, VkFormat depthFmt, VkImageLayout colorFinal, bool storeDepth, VkImageLayout depthFinal){
    VkAttachmentDescription atts[2]{};
    atts[0].format=colorFmt; atts[0].samples=VK_SAMPLE_COUNT_1_BIT;
    atts[0].loadOp=VK_ATTACHMENT_LOAD_OP_CLEAR; atts[0].storeOp=VK_ATTACHMENT_STORE_OP_STORE;
    atts[0].stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; atts[0].stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    atts[0].initialLayout=VK_IMAGE_LAYOUT_UNDEFINED; atts[0].finalLayout=colorFinal;
    atts[1].format=depthFmt; atts[1].samples=VK_SAMPLE_COUNT_1_BIT;
    atts[1].loadOp=VK_ATTACHMENT_LOAD_OP_CLEAR; atts[1].storeOp=storeDepth?VK_ATTACHMENT_STORE_OP_STORE:VK_ATTACHMENT_STORE_OP_DONT_CARE;
    atts[1].stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; atts[1].stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    atts[1].initialLayout=VK_IMAGE_LAYOUT_UNDEFINED; atts[1].finalLayout=depthFinal;
    VkAttachmentReference colorRef{0, VK_IMAGE_LAYOUT_COLOR_ATTACHMENT_OPTIMAL};
    VkAttachmentReference depthRef{1, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL};
    VkSubpassDescription sub{}; sub.pipelineBindPoint=VK_PIPELINE_BIND_POINT_GRAPHICS;
    sub.colorAttachmentCount=1; sub.pColorAttachments=&colorRef; sub.pDepthStencilAttachment=&depthRef;
    VkSubpassDependency deps[2]{};
    deps[0].srcSubpass=VK_SUBPASS_EXTERNAL; deps[0].dstSubpass=0;
    deps[0].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT|
                         VK_PIPELINE_STAGE_LATE_FRAGMENT_TESTS_BIT|VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT;
    deps[0].srcAccessMask=VK_ACCESS_SHADER_READ_BIT;
    deps[0].dstStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT;
    deps[0].dstAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT|
                         VK_PIPELINE_STAGE_LATE_FRAGMENT_TESTS_BIT;
    deps[1].dstStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_VERTEX_SHADER_BIT|VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT|VK_PIPELINE_STAGE_TRANSFER_BIT;
    deps[1].srcAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].dstAccessMask=VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_TRANSFER_READ_BIT;
    VkRenderPassCreateInfo ci{ VK_STRUCTURE_TYPE_RENDER_PASS_CREATE_INFO };
    ci.attachmentCount=2; ci.pAttachments=atts; ci.subpassCount=1; ci.pSubpasses=&sub; ci.dependencyCount=2; ci.pDependencies=deps;
    VkRenderPass rp=VK_NULL_HANDLE; VKREQ(vkCreateRenderPass(g.device,&ci,nullptr,&rp)); return rp;
}
VkRenderPass makeDepthOnlyRP(Gpu& g, VkFormat depthFmt, VkImageLayout finalLayout){
    VkAttachmentDescription att{}; att.format=depthFmt; att.samples=VK_SAMPLE_COUNT_1_BIT;
    att.loadOp=VK_ATTACHMENT_LOAD_OP_LOAD; att.storeOp=VK_ATTACHMENT_STORE_OP_STORE;
    att.stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; att.stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    att.initialLayout=finalLayout; att.finalLayout=finalLayout;
    VkAttachmentReference depthRef{0, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL};
    VkSubpassDescription sub{}; sub.pipelineBindPoint=VK_PIPELINE_BIND_POINT_GRAPHICS; sub.pDepthStencilAttachment=&depthRef;
    VkSubpassDependency deps[2]{};
    deps[0].srcSubpass=VK_SUBPASS_EXTERNAL; deps[0].dstSubpass=0;
    auto tests=VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT|VK_PIPELINE_STAGE_LATE_FRAGMENT_TESTS_BIT;
    deps[0].srcStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|tests;
    deps[0].srcAccessMask=VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[0].dstStageMask=tests;
    deps[0].dstAccessMask=VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_READ_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=tests;
    deps[1].dstStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_VERTEX_SHADER_BIT;
    deps[1].srcAccessMask=VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].dstAccessMask=VK_ACCESS_SHADER_READ_BIT;
    VkRenderPassCreateInfo ci{ VK_STRUCTURE_TYPE_RENDER_PASS_CREATE_INFO };
    ci.attachmentCount=1; ci.pAttachments=&att; ci.subpassCount=1; ci.pSubpasses=&sub; ci.dependencyCount=2; ci.pDependencies=deps;
    VkRenderPass rp=VK_NULL_HANDLE; VKREQ(vkCreateRenderPass(g.device,&ci,nullptr,&rp)); return rp;
}
VkRenderPass makeLdrRP(Gpu& g, VkFormat colorFmt, VkImageLayout finalLayout){
    VkAttachmentDescription att{}; att.format=colorFmt; att.samples=VK_SAMPLE_COUNT_1_BIT;
    att.loadOp=VK_ATTACHMENT_LOAD_OP_CLEAR; att.storeOp=VK_ATTACHMENT_STORE_OP_STORE;
    att.stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; att.stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    att.initialLayout=VK_IMAGE_LAYOUT_UNDEFINED; att.finalLayout=finalLayout;
    VkAttachmentReference colorRef{0, VK_IMAGE_LAYOUT_COLOR_ATTACHMENT_OPTIMAL};
    VkSubpassDescription sub{}; sub.pipelineBindPoint=VK_PIPELINE_BIND_POINT_GRAPHICS;
    sub.colorAttachmentCount=1; sub.pColorAttachments=&colorRef;
    VkSubpassDependency deps[2]{};
    deps[0].srcSubpass=VK_SUBPASS_EXTERNAL; deps[0].dstSubpass=0;
    deps[0].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT; deps[0].dstStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT;
    deps[0].dstAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT; deps[1].dstStageMask=VK_PIPELINE_STAGE_TRANSFER_BIT;
    deps[1].srcAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT; deps[1].dstAccessMask=VK_ACCESS_TRANSFER_READ_BIT;
    if(finalLayout==VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL){
        deps[0].srcStageMask=deps[1].dstStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT;
        // The short diffuse pass reuses the horizontal blur image once
        // the vertical compute dispatch has finished reading it.
        deps[0].srcStageMask|=VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT;
        deps[0].srcAccessMask=deps[1].dstAccessMask=VK_ACCESS_SHADER_READ_BIT;
    }
    VkRenderPassCreateInfo ci{ VK_STRUCTURE_TYPE_RENDER_PASS_CREATE_INFO };
    ci.attachmentCount=1; ci.pAttachments=&att; ci.subpassCount=1; ci.pSubpasses=&sub; ci.dependencyCount=2; ci.pDependencies=deps;
    VkRenderPass rp=VK_NULL_HANDLE; VKREQ(vkCreateRenderPass(g.device,&ci,nullptr,&rp)); return rp;
}
VkFramebuffer makeFB(Gpu& g, VkRenderPass rp, const std::vector<VkImageView>& views, uint32_t w, uint32_t h){
    VkFramebufferCreateInfo ci{ VK_STRUCTURE_TYPE_FRAMEBUFFER_CREATE_INFO };
    ci.renderPass=rp; ci.attachmentCount=(uint32_t)views.size(); ci.pAttachments=views.data(); ci.width=w; ci.height=h; ci.layers=1;
    VkFramebuffer fb=VK_NULL_HANDLE; VKREQ(vkCreateFramebuffer(g.device,&ci,nullptr,&fb)); return fb;
}
VkRenderPass makeLdrSwapRP(Gpu& g, VkFormat colorFmt){
    VkAttachmentDescription att{}; att.format=colorFmt; att.samples=VK_SAMPLE_COUNT_1_BIT;
    att.loadOp=VK_ATTACHMENT_LOAD_OP_CLEAR; att.storeOp=VK_ATTACHMENT_STORE_OP_STORE;
    att.stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; att.stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    att.initialLayout=VK_IMAGE_LAYOUT_UNDEFINED; att.finalLayout=VK_IMAGE_LAYOUT_PRESENT_SRC_KHR;
    VkAttachmentReference colorRef{0, VK_IMAGE_LAYOUT_COLOR_ATTACHMENT_OPTIMAL};
    VkSubpassDescription sub{}; sub.pipelineBindPoint=VK_PIPELINE_BIND_POINT_GRAPHICS;
    sub.colorAttachmentCount=1; sub.pColorAttachments=&colorRef;
    VkSubpassDependency deps[2]{};
    deps[0].srcSubpass=VK_SUBPASS_EXTERNAL; deps[0].dstSubpass=0;
    deps[0].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT; deps[0].dstStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT;
    deps[0].srcAccessMask=0; deps[0].dstAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT; deps[1].dstStageMask=VK_PIPELINE_STAGE_BOTTOM_OF_PIPE_BIT;
    deps[1].srcAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT; deps[1].dstAccessMask=0;
    VkRenderPassCreateInfo ci{ VK_STRUCTURE_TYPE_RENDER_PASS_CREATE_INFO };
    ci.attachmentCount=1; ci.pAttachments=&att; ci.subpassCount=1; ci.pSubpasses=&sub; ci.dependencyCount=2; ci.pDependencies=deps;
    VkRenderPass rp=VK_NULL_HANDLE; VKREQ(vkCreateRenderPass(g.device,&ci,nullptr,&rp)); return rp;
}
} // namespace

bool Renderer::configureScale(int width,int height){
    auto& p=Params::I();
    return adaptive.configure(width,height,allowFeedback?p.get("render.targetFps",0):0,p.get("render.scale",1));
}

TargetPlan Renderer::targetPlan(int width, int height, int shadow) const {
    auto& p = Params::I();
    uint64_t user = uint64_t(std::clamp(p.get("render.textureMiB", 0), 0., 8192.) * textureMiB);
    uint64_t budget = user ? std::min(user, autoBudget) : autoBudget;
    if(!shadow) shadow = int(std::clamp(p.get("shadow.size", 2048), 512., 32768.));
    shadow=std::min(shadow,int(p.get("shadow.atlasMax",4096)));
    // Even disabled passes have valid descriptors and a minimal clear target.
    double reflection = p.get("refl.enabled", 1) > 0 ? std::clamp(p.get("refl.scale", 0.5), 0.25, 0.5) : 0;
    double bloom = p.get("post.bloom", 0.65) > 0 ? std::clamp(p.get("post.bloomScale", 0.5), 0.25, 0.5) : 0;
    double cloudScale=p.get("render.cloudScale",0);
    if(cloudScale<=0) cloudScale=adaptive.fps>0 ? 0.5 : 1.0;
    auto plan = planTargets(width, height, std::min(adaptive.limit, p.get("render.scale", 1)),
                            reflection, bloom, shadow, budget, int(std::lround(p.get("render.upscale",3))),
                            !headless,adaptive.floor,std::clamp(cloudScale,.25,1.));
    if(!hdr.image || W != width || H != height || VW != plan.vw || VH != plan.vh ||
       RW != plan.rw || RH != plan.rh || BW != plan.bw || BH != plan.bh || requestedShadow != plan.shadow ||
       stagedPost != plan.staged || layers!=plan.clouds){
        fprintf(stderr, "[vk] Texture estimate %llu MiB, budget %llu MiB (%s), scene %dx%d reflection %dx%d bloom %dx%d shadow %d%s\n",
            (unsigned long long)(plan.total(width, height) >> 20), (unsigned long long)(budget >> 20),
            gpu->hasMemoryBudget ? "VK_EXT_memory_budget" : "VMA estimate",
            plan.vw, plan.vh, plan.rw, plan.rh, plan.bw, plan.bh, plan.shadow,
            plan.total(width, height) > budget ? " (minimum targets exceed budget)" : "");
    }
    return plan;
}

bool Renderer::targetsReady() const {
    return (!layers.w || skyMain.view) && (!layers.rw || skyMirror.view) &&
           (!stagedPost || postScene.view) && shadowImg.view && hdr.view && ldrImg.view && depthImg.view && reflImg.view &&
           reflDepth.view && bloomA.view && bloomB.view && uiTex.view && uiStaging.mapped;
}

// ---------------------------------------------------------------- init / shutdown
bool Renderer::init(Gpu& g, World& w, int width, int height, const std::string& shot, bool headlessMode, bool benchmark){
    pristineHeights.clear();
    fprintf(stderr,"[dbg] renderer.init start\n"); fflush(stderr);
    gpu=&g; world=&w; W=width; H=height; shotPath=shot; headless=headlessMode;
    settlement.reset(w);
    gravel={};
    const auto& limits = g.props.limits;
    if(width <= 0 || height <= 0 || width > (int)std::min(limits.maxFramebufferWidth, limits.maxImageDimension2D) ||
       height > (int)std::min(limits.maxFramebufferHeight, limits.maxImageDimension2D)){
        fprintf(stderr, "[vk] Unsupported output size %dx%d\n", width, height);
        return false;
    }
    autoBudget = g.localTextureBudget();
    adaptive = {};
    allowFeedback=!headless || benchmark;
    configureScale(W,H);
    submittedMs=0;
    const auto plan = targetPlan(W, H);
    VW = plan.vw; VH = plan.vh; RW = plan.rw; RH = plan.rh; BW = plan.bw; BH = plan.bh;
    stagedPost = plan.staged;
    layers=plan.clouds;
    requestedShadow = plan.shadow;

    fprintf(stderr,"[dbg] createImages...\n"); fflush(stderr);
    createImages(W, H);
    if(!targetsReady()){
        fprintf(stderr, "[vk] Render target allocation failed. Try a smaller resolution.\n");
        return false;
    }
    if(!dropletPhaseTex.image || !climateTex.image || !climateStaging.mapped || !swashTex[0].image || !bedTex[0].image || !foamTex[0].image || !foamAuxTex[0].image || !shoreTex[0].image || !catchmentTex.image || !surfaceTex.image || !mineralTex.image || !catchmentStaging.mapped || !matTex.image){
        fprintf(stderr,"[vk] FATAL: coast texture allocation failed\n"); return false;
    }
    fprintf(stderr,"[dbg] createRenderPasses...\n"); fflush(stderr);
    createRenderPasses();

    // descriptor layouts
    sceneLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(8, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(9, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(10, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_VERTEX_BIT)
        .add(11, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(12, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(13, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(14, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(15, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(16, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(17, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(18, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(19, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(20, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        // w3 foam population bindings
        .add(25, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(26, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(27, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(28, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(29, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(30, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(31, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(32, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(33, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(34, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(35, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(36, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT).b);

    simLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    skyGenLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    bloomLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    postLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(8, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_VERTEX_BIT|VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(9, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(10, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(32, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(36, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT).b);

    swashLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(8, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(9, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(10, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(11, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(12, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(13, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(14, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(15, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(16, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT).b);
    shoreLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(8, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(9, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT).b);
    if(g.props.limits.maxPerStageDescriptorStorageImages>=5 &&
       g.props.limits.maxDescriptorSetStorageImages>=5){
        DescLayoutBuilder display;
        display.add(0,VK_DESCRIPTOR_TYPE_STORAGE_BUFFER,VK_SHADER_STAGE_COMPUTE_BIT);
        for(unsigned i=1;i<=5;++i)
            display.add(i,VK_DESCRIPTOR_TYPE_STORAGE_IMAGE,VK_SHADER_STAGE_COMPUTE_BIT);
        displayLayout=g.createSetLayout(display.b);
        if(displayLayout) displayPipeLayout=g.createPipeLayout({displayLayout});
    }
    tileLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);

    scenePipeLayout = g.createPipeLayout({sceneLayout});
    simPipeLayout = g.createPipeLayout({simLayout});
    skyGenPipeLayout = g.createPipeLayout({skyGenLayout});
    bloomPipeLayout = g.createPipeLayout({bloomLayout});
    postPipeLayout = g.createPipeLayout({postLayout}, 2*sizeof(uint32_t));
    swashPipeLayout = g.createPipeLayout({swashLayout});
    shorePipeLayout = g.createPipeLayout({shoreLayout});
    // Reuse both descriptor sets in the fused dispatch. Four storage images
    // in the swash layout plus three in the shore layout count toward limits,
    // even though the shader only needs five distinct outputs.
    if(g.props.limits.maxPerStageDescriptorStorageImages>=7 &&
       g.props.limits.maxDescriptorSetStorageImages>=7)
        fusedCoastLayout=g.createPipeLayout({swashLayout,shoreLayout});
    tilePipeLayout = g.createPipeLayout({tileLayout});

    // UBO buffers (host visible, mapped)
    sunPageTable=g.createBuffer(sizeof(SunPages::Table),VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    if(!sunPageTable.mapped) return false;
    g.writeBuffer(sunPageTable,&sunPages.table,sizeof(sunPages.table));
    poreUbo=g.createBuffer(sizeof(F4)*64,VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    uboMain = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboReflect = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    for(auto& u:uboShadow) u = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboPost = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboSky = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboBloomPre = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboBloomH = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboBloomV = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboSim = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);

    {
        uint32_t align = (uint32_t)std::max<VkDeviceSize>((VkDeviceSize)16, (VkDeviceSize)g.props.limits.minUniformBufferOffsetAlignment);
        swashUboStride = (uint32_t)(((sizeof(SwashUB) + align - 1) / align) * align);
        if(swashUboStride < sizeof(SwashUB)) swashUboStride = (uint32_t)sizeof(SwashUB);
        impulseBuf = g.createBuffer(sizeof(float)*ImpulseTiles::capacity, VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
                                    VMA_MEMORY_USAGE_CPU_TO_GPU, true);
        uboSwash = g.createBuffer((VkDeviceSize)swashUboStride * (VkDeviceSize)SWASH_SUB_MAX, VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
        uboShore = g.createBuffer((VkDeviceSize)swashUboStride * (VkDeviceSize)SWASH_SUB_MAX, VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    }
    waveUbo = g.createBuffer(sizeof(WaveUboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboFoam = g.createBuffer(sizeof(FoamUB), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uploadHeightmap();
    uploadCloudVolumes();
    generateMeshes();
    initFoliage();
    initParticles();

    // GPU timestamp query pool for per-pass perf diagnostics (best effort).
    {
        uint32_t qfCount = 0;
        vkGetPhysicalDeviceQueueFamilyProperties(g.phys, &qfCount, nullptr);
        std::vector<VkQueueFamilyProperties> qf(qfCount);
        if(qfCount) vkGetPhysicalDeviceQueueFamilyProperties(g.phys, &qfCount, qf.data());
        if(g.queueFamily < qfCount && qf[g.queueFamily].timestampValidBits > 0){
            tsBits = qf[g.queueFamily].timestampValidBits;
            tsPeriodNs = g.props.limits.timestampPeriod;
            VkQueryPoolCreateInfo qci{ VK_STRUCTURE_TYPE_QUERY_POOL_CREATE_INFO };
            qci.queryType = VK_QUERY_TYPE_TIMESTAMP;
            qci.queryCount = StampCount;
            if(vkCreateQueryPool(g.device, &qci, nullptr, &tsPool) == VK_SUCCESS){
                tsValid = true;
                fprintf(stderr, "[perf] GPU timestamp queries enabled (%u bits, %.3f ns/tick)\n", tsBits, tsPeriodNs);
            }
        }
    }

    descPool = g.createPool(64, {
        {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, 96},
        {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC, 8},
        {VK_DESCRIPTOR_TYPE_SAMPLER, 128},
        {VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, 448},
        {VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, 48},
        {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 128},
    });
    fprintf(stderr,"[dbg] createDescriptorSets...\n"); fflush(stderr);
    createDescriptorSets();
    fprintf(stderr,"[dbg] createPipelines...\n"); fflush(stderr);
    createPipelines();
    if(!rebuildRiver()) return false;
    if(!pipePost || !pipePostScene || !pipeBounce || !pipeResolve || !pipeGrip){
        fprintf(stderr,"[vk] Failed to create display pipelines\n");
        return false;
    }
    fprintf(stderr,"[dbg] writeDescriptors...\n"); fflush(stderr);
    writeDescriptors();
    gpuCoastReady = impulseBuf.mapped && pipeSwash && pipeShore && pipeCoastTiles && dsetSwash[0] && dsetShore[0] && dsetTiles && uboSwash.handle && uboShore.handle && uboFoam.handle && waveUbo.handle;
    if(!gpuCoastReady) fprintf(stderr,"[coast] GPU compute backend unavailable; CPU fallback will be used\n");
    skyDirty = true;
    return true;
}

void Renderer::destroyWindowImages(){
    if(!gpu) return;
    auto& g = *gpu;
    g.destroyImage(uiTex);
    g.destroyBuffer(uiStaging);
}

void Renderer::destroySizeDependentImages(bool keepWindow){
    if(!gpu) return;
    auto& g = *gpu;
    if(!keepWindow){ destroyWindowImages(); g.destroyImage(ldrImg); }
    auto di=[&](Img& i){ g.destroyImage(i); };
    di(skyMain); di(skyMirror);
    di(postScene); di(hdr); di(depthImg); di(reflImg); di(reflDepth); di(bloomA); di(bloomB);
}

void Renderer::destroyImages(){
    if(!gpu) return;
    auto& g = *gpu;
    destroySizeDependentImages();
    auto di=[&](Img& i){ g.destroyImage(i); };
    di(climateTex); di(dropletPhaseTex); g.destroyBuffer(climateStaging);
    di(heightTex); di(skyLut); di(shadowImg); di(dummy16); di(dummyR32); di(dummy8); di(swashElevTex); di(cloudNoiseTex); di(cloudShapeTex);
    if(fbSunPages) vkDestroyFramebuffer(gpu->device,fbSunPages,nullptr);
    fbSunPages=VK_NULL_HANDLE;
    di(sunPageAtlas);
    sunPages.clear();
    pagesRequested=false;
    gpu->destroyBuffer(sunPageTable);
    di(matTex);
    for(int k=0;k<2;k++){ di(swashTex[k]); di(bedTex[k]); di(shoreTex[k]); di(foamTex[k]); di(foamAuxTex[k]); }
    di(catchmentTex); di(surfaceTex); di(mineralTex);
    g.destroyBuffer(catchmentStaging);
    releaseCoastStage();
    g.destroyBuffer(footprintStaging);
    g.destroyBuffer(displayCells);
    g.destroyBuffer(probeBuffer);
    g.destroyBuffer(clastVB);
    g.destroyBuffer(waveSignals);
    for(int k=0;k<3;k++){ g.destroyBuffer(swTileReadBuf[k]); g.destroyBuffer(swTileShoreBuf[k]); }
    di(swashTilesImg);
    di(swashTilesShoreImg);
    di(footprintImg);
}

void Renderer::shutdown(){
    if(!gpu) return;
    gpu->waitIdle();
    shutdownSwapchain();
    destroyRayLighting();
    forest.shutdown(*gpu);
    undergrowth.shutdown(*gpu);
    if(pipeRiver) vkDestroyPipeline(gpu->device,pipeRiver,nullptr);
    pipeRiver=VK_NULL_HANDLE;
    gpu->destroyBuffer(riverVB);
    gpu->destroyBuffer(riverIB);
    for(auto p:{pipeGrip,pipeWeave,pipeSky,pipeSkyLayer,pipeSkyResolve,pipeSkyProcedural,pipeLayerProcedural,
                pipeSkyLocal,pipeLayerLocal,pipeTerrain,pipeTerrainAir,pipeTerrainMirror,pipeRock,pipeDepth,
                pipeTerrainDepth,pipeOcean,pipeOceanCover,pipeParticles,pipePost,pipePostScene,pipeBelowPost,pipeBelowScene,pipeBounce,
                pipeResolve,pipeBloomPre,pipeBloomH,pipeBloomV,pipeSkyGen,pipeSim,pipeSwash,pipeShore,
                pipeFusedCoast,pipeCoastTiles,pipeDisplay,pipeFoliage,pipeFoliageDepth})
        if(p) vkDestroyPipeline(gpu->device,p,nullptr);
    for(auto rp:{shadowRP,reflRP,mainRP,ldrRP,postSceneRP}) if(rp) vkDestroyRenderPass(gpu->device,rp,nullptr);
    for(auto fb:{fbShadow,fbRefl,fbMain,fbLdr,fbPostScene,fbBounce,fbSkyMain,fbSkyMirror}) if(fb) vkDestroyFramebuffer(gpu->device,fb,nullptr);
    for(auto l:{scenePipeLayout,simPipeLayout,skyGenPipeLayout,bloomPipeLayout,postPipeLayout,swashPipeLayout,shorePipeLayout,fusedCoastLayout,tilePipeLayout,displayPipeLayout}) if(l) vkDestroyPipelineLayout(gpu->device,l,nullptr);
    for(auto l:{sceneLayout,simLayout,skyGenLayout,bloomLayout,postLayout,swashLayout,shoreLayout,tileLayout,displayLayout}) if(l) vkDestroyDescriptorSetLayout(gpu->device,l,nullptr);
    if(descPool) vkDestroyDescriptorPool(gpu->device,descPool,nullptr);
    if(tsPool) vkDestroyQueryPool(gpu->device, tsPool, nullptr);
    for(auto s:{sampClamp,sampSky,sampNoise,sampShadow}) if(s) vkDestroySampler(gpu->device,s,nullptr);
    for(auto& u:uboShadow) gpu->destroyBuffer(u);
    for(auto* b:{&poreUbo,&handVB,&handIB,&pickedVB,&pickedIB,&shelterVB,&shelterIB,&terrainVB,&terrainIB,&oceanVB,&oceanIB,&rockVB,&rockIB,&foliageVB,&foliageIB,&foliageNodeBuf,&foliagePlantBuf,&particlesBuf,&uboMain,&uboReflect,&uboPost,&uboSky,&uboBloomPre,&uboBloomH,&uboBloomV,&uboSim,&uboSwash,&impulseBuf,&uboShore,&uboFoam,&waveUbo,&worldDataBuf})
        gpu->destroyBuffer(*b);
    destroyImages();
    gpu = nullptr;
}

void Renderer::createWindowImages(){
    auto& g = *gpu;
    uint32_t w = headless ? 1u : W, h = headless ? 1u : H;
    uiTex = g.createImage(w, h, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    uiStaging = g.createBuffer(VkDeviceSize(w)*h*4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(!uiTex.view || !uiStaging.mapped) return;
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkClearColorValue clear{};
        VkImageSubresourceRange range{VK_IMAGE_ASPECT_COLOR_BIT, 0, 1, 0, 1};
        vkCmdClearColorImage(cmd, uiTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, &clear, 1, &range);
        g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
}

void Renderer::createSizeDependentImages(){
    auto& g = *gpu;
    constexpr auto usage=VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT;
    if(layers.w) skyMain=g.createImage(layers.w,layers.h,VK_FORMAT_R16G16B16A16_SFLOAT,usage);
    if(layers.rw) skyMirror=g.createImage(layers.rw,layers.rh,VK_FORMAT_R16G16B16A16_SFLOAT,usage);
    if(stagedPost) postScene = g.createImage(VW, VH, VK_FORMAT_R16G16B16A16_SFLOAT,
                                              VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    hdr = g.createImage(VW, VH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    depthImg = g.createImage(VW, VH, VK_FORMAT_D32_SFLOAT,
                             VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    reflImg = g.createImage(RW, RH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    reflDepth = g.createImage(RW, RH, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    bloomA = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    bloomB = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|usage);
    if(ldrImg.view) return; // only scene resolution changed
    ldrImg = g.createImage(W, H, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    createWindowImages();
}

void Renderer::createSizeFramebuffers(){
    auto& g = *gpu;
    fbRefl = makeFB(g, reflRP, {reflImg.view, reflDepth.view}, RW, RH);
    fbMain = makeFB(g, mainRP, {hdr.view, depthImg.view}, VW, VH);
    if(stagedPost) fbPostScene = makeFB(g, postSceneRP, {postScene.view}, VW, VH);
    fbBounce = makeFB(g, postSceneRP, {bloomB.view}, BW, BH);
    if(layers.w) fbSkyMain=makeFB(g,postSceneRP,{skyMain.view},layers.w,layers.h);
    if(layers.rw) fbSkyMirror=makeFB(g,postSceneRP,{skyMirror.view},layers.rw,layers.rh);
    if(!fbLdr) fbLdr = makeFB(g, ldrRP, {ldrImg.view}, W, H);
}

// A D32 image uses at least four bytes per texel. Reserve space for the
// simulation and render targets even if a large image is technically legal.
static Img allocateShadow(Gpu& g, int requested, int& size, int current = 0){
    const auto& limits = g.props.limits;
    uint32_t limit = std::min({limits.maxImageDimension2D, limits.maxFramebufferWidth, limits.maxFramebufferHeight});
    VkDeviceSize heap = 0;
    for(uint32_t i = 0; i < g.memProps.memoryHeapCount; ++i){
        const auto& h = g.memProps.memoryHeaps[i];
        if(h.flags & VK_MEMORY_HEAP_DEVICE_LOCAL_BIT) heap = std::max(heap, h.size);
    }
    size = 1 << (int)std::round(std::log2((double)requested));
    for(; size >= 512; size /= 2){
        VkDeviceSize bytes = VkDeviceSize(size) * size * 4;
        if(size == current) break;
        if((uint32_t)size > limit || (heap && bytes > heap / 3)) continue;
        auto img = g.createImage(size, size, VK_FORMAT_D32_SFLOAT,
            VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT | VK_IMAGE_USAGE_SAMPLED_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
        if(img.view){
            if(size != requested || size >= 8192)
                fprintf(stderr, "[vk] Shadow request %d px, using %d px (%llu MiB)\n", requested, size,
                        (unsigned long long)(bytes >> 20));
            return img;
        }
        g.destroyImage(img);
    }
    fprintf(stderr, "[vk] Shadow request %d px unavailable, retaining %d px\n", requested, current);
    return {};
}

void Renderer::createImages(int width, int height){
    auto& g = *gpu;
    // Generate the immutable Mie table in parallel with the noise volume.
    // The worker needs no device state and can defer to a single CPU.
    using D=phys::DropletPhase;
    const auto policy=Params::I().get("sim.workers",0)==1 ?
        std::launch::deferred : std::launch::async|std::launch::deferred;
    auto droplets=std::async(policy,[]{return &D::table();});
    // heightmap
    heightTex = g.createImage(World::HM, World::HM, VK_FORMAT_R32_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    // sky LUT
    skyLut = g.createImage(SKY_W, SKY_H, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    shadowImg = allocateShadow(g, requestedShadow, SH);
    // size-dependent targets (hdr, depth, refl, bloom, ldr, ui texture/staging)
    createSizeDependentImages();
    dummy16 = g.createImage(1, 1, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    dummyR32 = g.createImage(1, 1, VK_FORMAT_R32_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    dummy8 = g.createImage(1, 1, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    // swash sim ping-pong state/bed images (fixed size, RGBA32F, never reallocated per frame)
    const VkImageUsageFlags swashUsage = VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT;
    for(int k=0;k<2;k++){
        swashTex[k] = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32G32B32A32_SFLOAT, swashUsage);
        bedTex[k]   = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32G32B32A32_SFLOAT, swashUsage);
        shoreTex[k] = g.createImage(SHORE_NX, SHORE_NZ, VK_FORMAT_R32G32B32A32_SFLOAT, swashUsage);
        foamTex[k]    = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32G32B32A32_SFLOAT, swashUsage);
        foamAuxTex[k] = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32G32B32A32_SFLOAT, swashUsage);
    }
    using Grid = phys::Hydrology;
    static_assert(SHORE_NX==Grid::nx*8 && SHORE_NZ==Grid::nz*8);
    catchmentTex = g.createImage(Grid::nx,Grid::nz,VK_FORMAT_R32G32B32A32_SFLOAT,
                                VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    surfaceTex = g.createImage(Grid::nx,Grid::nz,VK_FORMAT_R32G32B32A32_SFLOAT,
                              VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    mineralTex = g.createImage(Grid::nx,Grid::nz,VK_FORMAT_R32G32B32A32_SFLOAT,
                              VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    catchmentStaging = g.createBuffer(Grid::count*(sizeof(Grid::Snapshot)+sizeof(Grid::SurfaceState)+sizeof(F4)),VK_BUFFER_USAGE_TRANSFER_SRC_BIT,
                                      VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    matTex = g.createImage(SHORE_NX, SHORE_NZ, VK_FORMAT_R8G8B8A8_UNORM,
                           VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    uploadWorldData();
    swashElevTex = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    // Tileable procedural cloud noise volume (512^2 RGBA8): R=low fbm, G=mid fbm, B=inverted
    // Worley billows, A=fine detail. Generated once on CPU; sampled per-pixel (texture taps, not
    // noise octaves) by the sky shader so clouds stay crisp at native resolution.
    cloudNoiseTex = g.createImage(512, 512, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    dropletPhaseTex=g.createImage(D::angles,D::radii,VK_FORMAT_R32G32B32A32_SFLOAT,
                                  VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    if(!dropletPhaseTex.image) return;
    std::vector<uint8_t> nz(512u * 512u * 4u);
    {
        auto hashTile = [](int x, int y, uint32_t seed)->float {
            uint32_t h = (uint32_t)x * 0x8DA6B343u ^ (uint32_t)y * 0xD8163841u ^ (seed * 0xCB1AB31Fu);
            h ^= h >> 15; h *= 0x2C1B3C6Du; h ^= h >> 12; h *= 0x297A2D39u; h ^= h >> 15;
            return (float)(h & 0xFFFFFFu) / 16777216.0f;
        };
        auto vnoiseTile = [&](float u, float v, int cells, uint32_t seed)->float {
            float fx = u * (float)cells, fy = v * (float)cells;
            int x0 = (int)std::floor(fx), y0 = (int)std::floor(fy);
            float tx = fx - (float)x0, ty = fy - (float)y0;
            tx = tx * tx * (3.0f - 2.0f * tx); ty = ty * ty * (3.0f - 2.0f * ty);
            auto wrap = [&](int a){ a %= cells; if(a < 0) a += cells; return a; };
            int xa = wrap(x0), xb = wrap(x0 + 1), ya = wrap(y0), yb = wrap(y0 + 1);
            float a = hashTile(xa, ya, seed), b = hashTile(xb, ya, seed);
            float c = hashTile(xa, yb, seed), d = hashTile(xb, yb, seed);
            return (a + (b - a) * tx) + ((c + (d - c) * tx) - (a + (b - a) * tx)) * ty;
        };
        auto fbmTile = [&](float u, float v, int cells, int oct, uint32_t seed)->float {
            float sum = 0.0f, amp = 1.0f, norm = 0.0f; int c = cells;
            for(int o = 0; o < oct; o++){
                sum += amp * vnoiseTile(u, v, c, seed + (uint32_t)o * 131u);
                norm += amp; amp *= 0.5f; c *= 2;
            }
            return sum / norm;
        };
        auto worleyTile = [&](float u, float v, int cells, uint32_t seed)->float {
            float fx = u * (float)cells, fy = v * (float)cells;
            int ix = (int)std::floor(fx), iy = (int)std::floor(fy);
            float best = 1e9f;
            for(int dy = -1; dy <= 1; dy++) for(int dx = -1; dx <= 1; dx++){
                int cx = ix + dx, cy = iy + dy;
                auto wrap = [&](int a){ a %= cells; if(a < 0) a += cells; return a; };
                int wx = wrap(cx), wy = wrap(cy);
                float px = (float)cx + hashTile(wx, wy, seed);
                float py = (float)cy + hashTile(wx, wy, seed + 977u);
                float ddx = px - fx, ddy = py - fy;
                float d2 = ddx * ddx + ddy * ddy;
                if(d2 < best) best = d2;
            }
            return std::min(1.0f, std::sqrt(best));
        };
        for(int y = 0; y < 512; y++){
            float v = ((float)y + 0.5f) / 512.0f;
            for(int x = 0; x < 512; x++){
                float u = ((float)x + 0.5f) / 512.0f;
                float r = fbmTile(u, v, 4, 4, 11u);
                float gr = fbmTile(u, v, 9, 4, 23u);
                float wb = 1.0f - worleyTile(u, v, 8, 37u);
                float a = fbmTile(u, v, 24, 3, 51u);
                uint8_t* p = &nz[((size_t)y * 512u + (size_t)x) * 4u];
                auto to8 = [](float t)->uint8_t { t = std::min(1.0f, std::max(0.0f, t)); return (uint8_t)(t * 255.0f + 0.5f); };
                p[0] = to8((r - 0.5f) * 1.35f + 0.5f);
                p[1] = to8((gr - 0.5f) * 1.35f + 0.5f);
                p[2] = to8(std::min(1.0f, std::max(0.0f, (wb - 0.25f) * 1.35f)));
                p[3] = to8((a - 0.5f) * 1.45f + 0.5f);
            }
        }
    }
    // Persistent sand deformation / footprint map: 2048^2 RGBA8 covering 160 m x 160 m
    // (world x -80..80, z -24..136 -> 7.8 cm/texel), state updated by player footsteps.
    footprintImg = g.createImage(FOOTPRINT_RES, FOOTPRINT_RES, VK_FORMAT_R8G8B8A8_UNORM,
                                 VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    probeBuffer = g.createBuffer(sizeof(F4)*2*patchCells*maxPatches,VK_BUFFER_USAGE_TRANSFER_DST_BIT,
                                 VMA_MEMORY_USAGE_GPU_TO_CPU,true);
    waveSignals = g.createBuffer(sizeof(float)*COAST_SIGNAL_TILES,VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,
                                 VMA_MEMORY_USAGE_GPU_TO_CPU,true);
    swashTilesImg = g.createImage(64, 20, VK_FORMAT_R32G32B32A32_SFLOAT,
                                  VK_IMAGE_USAGE_STORAGE_BIT | VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    swashTilesShoreImg = g.createImage(32, 20, VK_FORMAT_R32G32B32A32_SFLOAT,
                                  VK_IMAGE_USAGE_STORAGE_BIT | VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    for(int k=0;k<3;k++){
        swTileReadBuf[k] = g.createBuffer((VkDeviceSize)64 * 20 * 16,
                                  VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
        swTileShoreBuf[k] = g.createBuffer((VkDeviceSize)32 * 20 * 16,
                                  VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    }
    footprintCpu.assign((size_t)FOOTPRINT_RES * FOOTPRINT_RES * 4, 0);
    footprintDirty = {};
    footprintStamps = 0;
    // 3D tileable cloud shape/detail volume (64^3 RGBA8): R=base fbm, G=mid fbm/billow,
    // B=inverted 3D Worley puffs, A=high-frequency erosion detail. Generated once on CPU.
    climateTex=g.createImage3D(8,8,32,VK_FORMAT_R32G32B32A32_SFLOAT,
        VK_IMAGE_USAGE_TRANSFER_DST_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    climateStaging=g.createBuffer(4*sizeof(air.volume),VK_BUFFER_USAGE_TRANSFER_SRC_BIT,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    if(!climateTex.image || !climateStaging.mapped) return;
    climateDirty=true;
    g.immediateSubmit([&](VkCommandBuffer cmd){uploadAtmosphere(cmd);});
    cloudShapeTex = g.createImage3D(64, 64, 64, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    sampClamp = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);
    sampShadow = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE,
                                 VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE,
                                 0, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, true);
    sampSky = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);
    sampNoise = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_SAMPLER_MIPMAP_MODE_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_LOD_CLAMP_NONE, VK_SAMPLER_ADDRESS_MODE_REPEAT);

    // upload zeros into dummy8 (transparent UI) and transition all dummies to sampled
    uint8_t zero8[4] = {0,0,0,0};
    Buf stg = g.createBuffer(4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    memcpy(stg.mapped, zero8, 4);
    Buf cloudStg = g.createBuffer(nz.size()+sizeof(D::Table), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(!cloudStg.mapped){
        g.destroyBuffer(stg);
        g.destroyBuffer(cloudStg);
        g.destroyImage(dropletPhaseTex);
        return;
    }
    g.writeBuffer(cloudStg,nz.data(),nz.size());
    g.writeBuffer(cloudStg,droplets.get()->data(),sizeof(D::Table),nz.size());
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, dummy8, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={1,1,1};
        vkCmdCopyBufferToImage(cmd, stg.handle, dummy8.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, dummy8, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, dummy16, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, dummyR32, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkClearColorValue clear{};
        VkImageSubresourceRange range{VK_IMAGE_ASPECT_COLOR_BIT, 0, 1, 0, 1};
        vkCmdClearColorImage(cmd, footprintImg.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, &clear, 1, &range);
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, cloudNoiseTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy cc{}; cc.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1}; cc.imageExtent = {512, 512, 1};
        vkCmdCopyBufferToImage(cmd, cloudStg.handle, cloudNoiseTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &cc);
        g.transition(cmd, cloudNoiseTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        cc.bufferOffset=nz.size();
        cc.imageExtent={D::angles,D::radii,1};
        g.transition(cmd,dropletPhaseTex,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,0,VK_ACCESS_TRANSFER_WRITE_BIT);
        vkCmdCopyBufferToImage(cmd,cloudStg.handle,dropletPhaseTex.image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&cc);
        g.transition(cmd,dropletPhaseTex,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT,VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stg);
    g.destroyBuffer(cloudStg);
    skyLut.layout = VK_IMAGE_LAYOUT_UNDEFINED;
}

void Renderer::createRenderPasses(){
    auto& g = *gpu;
    shadowRP = makeDepthOnlyRP(g, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    reflRP = makeColorDepthRP(g, VK_FORMAT_R16G16B16A16_SFLOAT, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, false, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL);
    mainRP = makeColorDepthRP(g, VK_FORMAT_R16G16B16A16_SFLOAT, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                              true, VK_IMAGE_LAYOUT_DEPTH_STENCIL_READ_ONLY_OPTIMAL);
    postSceneRP = makeLdrRP(g, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    ldrRP = makeLdrRP(g, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL);
    fbShadow = makeFB(g, shadowRP, {shadowImg.view}, SH, SH);
    createSizeFramebuffers();
}

void Renderer::uploadWorldData(){
    auto& g = *gpu;
    WorldData wd{};
    wd.region[0]=world->variation();
    wd.region[1]=uint32_t(world->planetSector);
    wd.region[2]=uint32_t(uint64_t(world->planetSector)>>32);
    wd.region[3]=world->isPlanet ? World::sectorWidth : 0;
    if(world->surfaceMode()){
        const auto& site=world->site;
        wd.region[1]=uint32_t(site.tileX);
        wd.region[2]=uint32_t(site.tileZ);
        wd.materialBasis=site.basis;
        wd.materialOrigin=site.offset;
        wd.habitat={float(site.annualTempC),float(site.annualRainM),
                    float(std::clamp(site.aridity,0.,10.)),float(site.sandFraction)};
    }
    for(int i=0;i<32 && i<(int)world->materials.size();i++) wd.mat[i] = world->materials[(size_t)i];
    for(int i=0;i<64 && i<(int)world->rocks.size();i++) {
        wd.rock[i]=world->rocks[i];
        wd.rock[i].centerRad.w=wd.rock[i].centerRad.y-settlement.referenceY(i);
    }
    if(!worldDataBuf.handle) worldDataBuf = g.createBuffer(sizeof(WorldData), VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    g.uploadToBuffer(worldDataBuf, &wd, sizeof(WorldData));
    size_t matBytes = (size_t)SHORE_NX * SHORE_NZ * 4;
    Buf matStg = g.createBuffer(matBytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(matStg.mapped){
        if(world->matTex.size() >= matBytes) memcpy(matStg.mapped, world->matTex.data(), matBytes);
        else memset(matStg.mapped, 0, matBytes);
    }
    vmaFlushAllocation(g.allocator,matStg.alloc,0,matBytes);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, matTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
        c.imageExtent = {(uint32_t)SHORE_NX, (uint32_t)SHORE_NZ, 1};
        vkCmdCopyBufferToImage(cmd, matStg.handle, matTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, matTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        for(int k=0;k<2;k++) if(shoreTex[k].layout==VK_IMAGE_LAYOUT_UNDEFINED)
            g.transition(cmd, shoreTex[k], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(matStg);
}

bool Renderer::restoreTerrain(const Checkpoint& session,bool newChart){
    // Generate base plants before applying slope edits. Otherwise rejection
    // sampling can shift plant indices and attach harvest records to new trees.
    static_assert(World::HM==Earthworks::side && World::HM_SPAN==World::HM &&
                  World::HM_MIN==-World::HM/2);
    Earthworks::Window projected;
    if(!session.earthworks.volume.empty() &&
       (!world->surfaceMode() || !session.earthworks.project(world->planetSector,0,projected))) return false;
    auto target=session.work.elevation; // original absolute edits, including pre-v21 saves
    for(auto [index,dz]:projected.depth){
        auto base=pristineHeights.find(index);
        auto [it,inserted]=target.try_emplace(index,
            base==pristineHeights.end() ? world->heights.at(index) : base->second);
        it->second=float(it->second+dz);
        if(!(std::abs(it->second)<=16000)) return false;
    }
    if(pristineHeights.empty() && target.empty()){
        if(newChart) uploadHeightmap();
        return true;
    }
    // Always begin with the original samples. Restoring twice must never
    // apply the same signed volume a second time, even after a live cut.
    for(auto [index,h]:pristineHeights) world->heights.at(index)=h;
    for(auto& [index,h]:target) std::swap(world->heights.at(index),h);
    pristineHeights=std::move(target);
    uploadHeightmap();
    // Rebuild the material map before seeding the current solver. The
    // base plant placement and gravel seeds were frozen before this edit.
    buildMaterialTexture(*world,world->matTex);
    uploadWorldData();
    refreshGround(0,0,true);
    return true;
}

void Renderer::uploadHeightmap(int changed){
    rays.dirty=true;
    updateTerrainErrors(changed);
    shadowDirty=true;
    auto& g = *gpu;
    const int side=changed<0 ? World::HM : 1;
    const size_t bytes=size_t(side)*side*sizeof(float);
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.writeBuffer(stg,world->heights.data()+std::max(changed,0),bytes);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, heightTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={uint32_t(side),uint32_t(side),1};
        if(changed>=0) c.imageOffset={changed%World::HM,changed/World::HM,0};
        vkCmdCopyBufferToImage(cmd, stg.handle, heightTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, heightTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stg);
}

// Precompute the tileable 3D cloud shape/detail volume once. 64^3 RGBA8 = 1 MB:
//   R low-frequency fbm (large weather/shape columns)
//   G mid-frequency fbm billows
//   B inverted 3D Worley cellular puffs (rounded cumulus cores)
//   A high-frequency fbm detail (edge erosion)
static inline float cloudHash3f(int x, int y, int z, uint32_t seed){
    uint32_t h = (uint32_t)x * 0x9E3779B1u ^ (uint32_t)y * 0x85EBCA77u ^ (uint32_t)z * 0xC2B2AE3Du ^ seed * 0x27D4EB2Fu;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    return (float)(h & 0xFFFFFFu) * (1.0f / 16777216.0f);
}
void Renderer::uploadCloudVolumes(){
    auto& g = *gpu;
    auto t0 = std::chrono::high_resolution_clock::now();
    const int N = 64;
    auto wrap = [](int a, int n){ a %= n; if(a < 0) a += n; return a; };
    auto vnoiseT = [&](float u, float v, float w, int cells, uint32_t seed)->float {
        float fx = u * (float)cells, fy = v * (float)cells, fz = w * (float)cells;
        int x0 = (int)std::floor(fx), y0 = (int)std::floor(fy), z0 = (int)std::floor(fz);
        float tx = fx - (float)x0, ty = fy - (float)y0, tz = fz - (float)z0;
        tx = tx*tx*(3.0f-2.0f*tx); ty = ty*ty*(3.0f-2.0f*ty); tz = tz*tz*(3.0f-2.0f*tz);
        int xa = wrap(x0, cells), xb = wrap(x0 + 1, cells);
        int ya = wrap(y0, cells), yb = wrap(y0 + 1, cells);
        int za = wrap(z0, cells), zb = wrap(z0 + 1, cells);
        float n000 = cloudHash3f(xa, ya, za, seed), n100 = cloudHash3f(xb, ya, za, seed);
        float n010 = cloudHash3f(xa, yb, za, seed), n110 = cloudHash3f(xb, yb, za, seed);
        float n001 = cloudHash3f(xa, ya, zb, seed), n101 = cloudHash3f(xb, ya, zb, seed);
        float n011 = cloudHash3f(xa, yb, zb, seed), n111 = cloudHash3f(xb, yb, zb, seed);
        float x00 = n000 + (n100 - n000) * tx, x10 = n010 + (n110 - n010) * tx;
        float x01 = n001 + (n101 - n001) * tx, x11 = n011 + (n111 - n011) * tx;
        float y0v = x00 + (x10 - x00) * ty, y1v = x01 + (x11 - x01) * ty;
        return y0v + (y1v - y0v) * tz;
    };
    auto fbmT = [&](float u, float v, float w, int cells, int oct, uint32_t seed)->float {
        float sum = 0.0f, amp = 1.0f, norm = 0.0f; int c = cells;
        for(int o = 0; o < oct; o++){
            sum += amp * vnoiseT(u, v, w, c, seed + (uint32_t)o * 131u);
            norm += amp; amp *= 0.5f; c *= 2;
        }
        return sum / norm;
    };
    auto worleyT = [&](float u, float v, float w, int cells, uint32_t seed)->float {
        float fx = u * (float)cells, fy = v * (float)cells, fz = w * (float)cells;
        int ix = (int)std::floor(fx), iy = (int)std::floor(fy), iz = (int)std::floor(fz);
        float best = 1e9f;
        for(int dz = -1; dz <= 1; dz++) for(int dy = -1; dy <= 1; dy++) for(int dx = -1; dx <= 1; dx++){
            int cx = ix + dx, cy = iy + dy, cz = iz + dz;
            int wx = wrap(cx, cells), wy = wrap(cy, cells), wz = wrap(cz, cells);
            float px = (float)cx + cloudHash3f(wx, wy, wz, seed);
            float py = (float)cy + cloudHash3f(wx, wy, wz, seed + 977u);
            float pz = (float)cz + cloudHash3f(wx, wy, wz, seed + 1861u);
            float ddx = px - fx, ddy = py - fy, ddz = pz - fz;
            float d2 = ddx*ddx + ddy*ddy + ddz*ddz;
            if(d2 < best) best = d2;
        }
        return std::min(1.0f, std::sqrt(best));
    };
    std::vector<uint8_t> data((size_t)N * N * N * 4u);
    auto to8 = [](float t)->uint8_t { t = std::min(1.0f, std::max(0.0f, t)); return (uint8_t)(t * 255.0f + 0.5f); };
    const float invN = 1.0f / (float)N;
    for(int z = 0; z < N; z++){
        float w = ((float)z + 0.5f) * invN;
        for(int y = 0; y < N; y++){
            float v = ((float)y + 0.5f) * invN;
            for(int x = 0; x < N; x++){
                float u = ((float)x + 0.5f) * invN;
                float r = fbmT(u, v, w, 4, 3, 101u);
                float gr = fbmT(u, v, w, 7, 2, 211u);
                float puff = 1.0f - worleyT(u, v, w, 5, 307u);
                float det = vnoiseT(u, v, w, 18, 401u);
                uint8_t* p = &data[((size_t)z * N * N + (size_t)y * N + (size_t)x) * 4u];
                p[0] = to8((r - 0.5f) * 1.55f + 0.5f);
                p[1] = to8((gr - 0.5f) * 1.55f + 0.5f);
                p[2] = to8(std::min(1.0f, std::max(0.0f, (puff - 0.10f) * 1.35f)));
                p[3] = to8((det - 0.5f) * 1.60f + 0.5f);
            }
        }
    }
    Buf stg = g.createBuffer((VkDeviceSize)data.size(), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(stg.mapped) memcpy(stg.mapped, data.data(), data.size());
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, cloudShapeTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkMemoryBarrier mb{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
        mb.srcAccessMask = VK_ACCESS_TRANSFER_WRITE_BIT; mb.dstAccessMask = VK_ACCESS_TRANSFER_WRITE_BIT;
        vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, 1, &mb, 0, nullptr, 0, nullptr);
        VkBufferImageCopy c{};
        c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
        c.imageExtent = {(uint32_t)N, (uint32_t)N, (uint32_t)N};
        vkCmdCopyBufferToImage(cmd, stg.handle, cloudShapeTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, cloudShapeTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stg);
    auto t1 = std::chrono::high_resolution_clock::now();
    fprintf(stderr, "[tideline] cloudShapeTex 64^3 RGBA8 generated in %.1f ms\n",
            std::chrono::duration<double, std::milli>(t1 - t0).count());
}

// ---------------------------------------------------------------- procedural geometry
void Renderer::generateMeshes(bool rocksOnly){
    rays.dirty=true;
    auto& g = *gpu;
    auto uploadMesh = [&](Buf& vb, Buf& ib, const std::vector<float>& vdata, const std::vector<uint32_t>& idata){
        size_t vbBytes = vdata.size()*sizeof(float), ibBytes = idata.size()*sizeof(uint32_t);
        vb = g.createBuffer(vbBytes, VK_BUFFER_USAGE_VERTEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
        ib = g.createBuffer(ibBytes, VK_BUFFER_USAGE_INDEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
        g.uploadToBuffer(vb, vdata.data(), vbBytes);
        g.uploadToBuffer(ib, idata.data(), ibBytes);
    };
    // Non-uniform axis: fine dense spacing across the active shore/swash band, then geometrically
    // growing cells toward the horizon. Keeps triangle count in budget while giving the waterline
    // sub-metre polygons over the whole simulation domain.
    auto buildAxis = [](float lo, float hi, float dLo, float dHi, float dStep, float growth, float maxStep){
        std::vector<float> a;
        int nd = std::max(1, (int)std::ceil((dHi - dLo) / dStep));
        std::vector<float> dense; dense.reserve(nd + 1);
        for(int i = 0; i <= nd; i++) dense.push_back(dLo + (dHi - dLo) * (float)i / (float)nd);
        auto grow = [&](float start, float end, float dir){
            std::vector<float> seg; float cur = start, step = dStep;
            while(true){
                step = std::min(step * growth, maxStep);
                float nxt = cur + dir * step;
                if(dir < 0.0f ? nxt <= end : nxt >= end) break;
                seg.push_back(nxt); cur = nxt;
            }
            return seg;
        };
        std::vector<float> left = (dLo > lo + 1e-4f) ? grow(dLo, lo, -1.0f) : std::vector<float>{};
        std::reverse(left.begin(), left.end());
        if(left.empty() && dLo > lo + 1e-4f) left.push_back(lo);
        else if(dLo > lo + 1e-4f && left.front() > lo + 1e-4f) left.insert(left.begin(), lo);
        a.insert(a.end(), left.begin(), left.end());
        a.insert(a.end(), dense.begin(), dense.end());
        if(dHi < hi - 1e-4f){
            std::vector<float> right = grow(dHi, hi, 1.0f);
            a.insert(a.end(), right.begin(), right.end());
            if(a.back() < hi - 1e-4f) a.push_back(hi);
        }
        return a;
    };
    auto gridIndices = [&](int nx, int nz, const std::vector<float>& v, std::vector<Batch>& batches, bool ocean){
        constexpr int tile=gridTile;
        batches.clear();
        std::vector<uint32_t> idx;
        idx.reserve((nx-1)*(nz-1)*10);
        // Store each tier contiguously so adjacent visible tiles share draws.
        for(int level=0;level<=2;++level){
            size_t k=0;
            for(int z=0;z<nz-1;z+=tile) for(int x=0;x<nx-1;x+=tile,++k){
                int x1=std::min(x+tile,nx-1), z1=std::min(z+tile,nz-1);
                int lo=2*(z*nx+x), hi=2*(z1*nx+x1);
                if(!level){
                    uint32_t first=uint32_t(idx.size());
                    gridLevel(idx,nx,x,z,x1,z1,1);
                    Batch batch{first,uint32_t(idx.size())-first,
                        (v[lo]+v[hi])*0.5f, (v[lo+1]+v[hi+1])*0.5f,
                        (v[hi]-v[lo])*0.5f, (v[hi+1]-v[lo+1])*0.5f};
                    if(ocean) batch.halfY=6;
                    batches.push_back(batch);
                    continue;
                }
                auto& batch=batches[k];
                const int stride=1<<level, l=level-1;
                // Partial tiles use the finest topology at the domain boundary.
                if((x1-x)%stride || (z1-z)%stride){
                    batch.error[l]=1.0e8f;
                    continue;
                }
                uint32_t first=uint32_t(idx.size());
                gridLevel(idx,nx,x,z,x1,z1,stride);
                batch.reduced[l]=first;
                batch.reducedSize[l]=uint32_t(idx.size())-first;
                const bool active=v[lo]<=128 && v[hi]>=-128 && v[lo+1]<=88 && v[hi+1]>=-72;
                // In the coupled coastal grid, preserve geometry across the
                // moving wet/dry front. Offshore, scale the error with swell.
                if(ocean) batch.error[l]=active ? 1.0e8f : (level==1 ? 0.20f : 0.75f);
            }
        }
        return idx;
    };
    // ---- terrain grid (x in [-300,300], z in [-140,300]), refined to 0.5x0.55 m across the
    // whole swash/shoreline band so the piecewise-linear shoreline is no longer 1.36 m faceted.
    if(!rocksOnly){
        std::vector<float> xs = buildAxis(-300.0f, 300.0f, -136.0f, 136.0f, 0.50f, 1.16f, 8.0f);
        std::vector<float> zs = buildAxis(-140.0f, 300.0f, -28.0f, 48.0f, 0.55f, 1.17f, 8.0f);
        if(world->surfaceMode()){
            // A chart may face inland in any direction. Cover all of its
            // heightfield and retain sub-metre spacing around the player.
            xs=buildAxis(-511.5f,511.5f,-83.0f,83.0f,0.72f,1.15f,9.f);
            zs=xs;
        }
        int NX = (int)xs.size(), NZ = (int)zs.size();
        std::vector<float> v; v.reserve((size_t)NX*NZ*2);
        for(int j=0;j<NZ;j++) for(int i=0;i<NX;i++){ v.push_back(xs[i]); v.push_back(zs[j]); }
        auto idx = gridIndices(NX, NZ, v, terrainBatches, false);
        terrainX=std::move(xs); terrainZ=std::move(zs);
        updateTerrainErrors();
        terrainIndexCount=uint32_t((NX-1)*(NZ-1)*6);
        uploadMesh(terrainVB, terrainIB, v, idx);
    }
    // ---- ocean nonuniform grid: 1x0.70 m cells across the swash shoreline
    // (x +-140, z -72..20), coarsening to 20 km offshore and 300 m inland for storm tides.
    if(!rocksOnly){
        std::vector<float> xs = buildAxis(-20000.0f, 20000.0f, -140.0f, 140.0f, 1.00f, 1.07f, 1500.0f);
        std::vector<float> zs = buildAxis(-20000.0f, 300.0f, -72.0f, 20.0f, 0.70f, 1.075f, 1500.0f);
        if(world->surfaceMode())
            zs=buildAxis(-20000.f,20000.f,-78.f,92.f,0.85f,1.075f,1500.f);
        int NX=(int)xs.size(), NZ=(int)zs.size();
        std::vector<float> v; v.reserve(NX*NZ*2);
        for(int j=0;j<NZ;j++) for(int i=0;i<NX;i++){ v.push_back(xs[i]); v.push_back(zs[j]); }
        auto idx = gridIndices(NX, NZ, v, oceanBatches, true);
        oceanIndexCount=uint32_t((NX-1)*(NZ-1)*6);
        uploadMesh(oceanVB, oceanIB, v, idx);
    }
    // ---- sculpted multi-phase boulders merged into one mesh (src/world/rock_gen.cpp).
    // Vertex layout 48 B: pos, nrm, localQ (normalized boulder frame), ao, rockId, fresh flags.
    {
        std::vector<float> v; std::vector<uint32_t> idx;
        // Accumulate normals and bake triangle coordinates in a fixed
        // reference pose. A reload in mid-air must use the same arithmetic
        // as translating the original mesh, even after a fracture.
        auto baked=world->rocks;
        uint64_t moved=0;
        rockMargin=0;
        for(size_t i=0;i<baked.size() && i<64;++i){
            float y=settlement.referenceY(i);
            if(y!=baked[i].centerRad.y) moved|=uint64_t(1)<<i;
            rockMargin=std::max(rockMargin,std::abs(y-baked[i].centerRad.y));
            baked[i].centerRad.y=y;
        }
        generateRockMeshData(*world, v, idx, false,&gravel,baked);
        rockAudioMesh.build(v,idx,baked,world->materials,&gravel);
        if(moved) rockAudioMesh.refitVertical(world->rocks,moved);
        // Consecutive rock triangles share a local bounding box. Small groups
        // also cover partial visibility of large outcrops.
        rockBatches.clear();
        for(uint32_t first = 0; first < idx.size(); ){
            uint32_t count = std::min<uint32_t>(3072, (uint32_t)idx.size() - first);
            float x0 = v[12*idx[first]], z0 = v[12*idx[first]+2], x1 = x0, z1 = z0;
            float y0=v[12*idx[first]+1], y1=y0;
            for(uint32_t j = first; j < first + count; ++j){
                float y=v[12*idx[j]+1];
                y0=std::min(y0,y); y1=std::max(y1,y);
                float x = v[12*idx[j]], z = v[12*idx[j]+2];
                x0 = std::min(x0,x); x1 = std::max(x1,x);
                z0 = std::min(z0,z); z1 = std::max(z1,z);
            }
            rockBatches.push_back({first, count, (x0+x1)*0.5f, (z0+z1)*0.5f,
                                   (x1-x0)*0.5f, (z1-z0)*0.5f, (y0+y1)*0.5f, (y1-y0)*0.5f});
            first += count;
        }
        rockIndexCount=(uint32_t)idx.size();
        // Rock-free charts have no vertex input, including on the first
        // load in open ocean. Never allocate, copy or bind a zero-byte mesh.
        if(!idx.empty()) uploadMesh(rockVB, rockIB, v, idx);
        fprintf(stderr, "[tideline] meshes: terrain %u tris, ocean %u tris, rocks %u tris\n",
                terrainIndexCount/3, oceanIndexCount/3, rockIndexCount/3);
    }
}


// ---------------------------------------------------------------- procedural cellular foliage
void Renderer::initFoliage(){
    if(!gpu || !world) return;
    auto& P = Params::I();
    forest.sites.reset({},{});
    // During chart changes the old descriptors have retired with the frame.
    wood.clear();
    campWood.clear();
    if(P.get("foliage.enabled", 1.0) <= 0.5){
        undergrowth.shutdown(*gpu);
        foliage.clear(); foliageReady = false; return;
    }
    auto& g = *gpu;
    // placement weather baseline from current parameters/exec settings
    foliageWeather = phys::fol::FoliageWeather{};
    foliageWeather.windSpeed = P.getf("wind.speed", 4.5f);
    foliageWeather.windDirRad = P.getf("wind.angle", 0.0f);
    foliageWeather.airTempC = 22.0;
    foliageWeather.humidity = 0.62;
    foliageWeather.rainRate = 0.0;
    foliageWeather.cloudCover = weatherCoupled() ? air.now.optics.cloudFraction : P.getf("sky.clouds", 0.16f);
    foliageWeather.sunElevationRad = (double)P.getf("sun.elevation", 12.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunAzimuthRad = (double)P.getf("sun.azimuth", 0.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunIntensity = P.getf("sun.intensity", 1.0f);
    foliageWeather.seaLevel = P.getf("ocean.tide", 0.0f);
    foliageWeather.soilMoisture = 0.58;
    foliageWeather.saltSpray = 0.08;
    seedCanopy();
    wood.rebuild(foliage);
    std::vector<GroundCrown> crowns;
    crowns.reserve(forest.sites.size()+foliage.plants.size());
    for(const auto& t:forest.sites.stand()) crowns.push_back({float(t.x),float(t.z),t.radius});
    for(const auto& t:foliage.plants){
        using S=phys::fol::Species;
        if(t.species==S::CoastalPine || t.species==S::CoconutPalm)
            crowns.push_back({float(t.x),float(t.z),t.species==S::CoastalPine?2.16f:4.5f});
    }
    undergrowth.reset(g,*world,crowns);
    if(P.get("ecology.enabled",1.0)>0.5){
        auto habitat=sceneQuery();
        foliage.seedWildlife(world->seed,habitat);
        foliage.seedShorebirds(world->seed,habitat);
    }
    foliageReady = true;
    foliageMeshVersion = 0;
    // allocate dynamic node/plant SSBOs (CPU_TO_GPU mapped)
    auto ensureCap = [&](uint32_t nodesNeeded, uint32_t plantsNeeded){
        uint32_t ncap = 2048; while(ncap < nodesNeeded) ncap *= 2;
        uint32_t pcap = 64; while(pcap < plantsNeeded) pcap *= 2;
        if(ncap != foliageNodeCap){
            if(foliageNodeBuf.handle) g.destroyBuffer(foliageNodeBuf);
            foliageNodeBuf = g.createBuffer((VkDeviceSize)ncap * sizeof(phys::fol::FoliageGpuNode),
                VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
            foliageNodeCap = ncap;
        }
        if(pcap != foliagePlantCap){
            if(foliagePlantBuf.handle) g.destroyBuffer(foliagePlantBuf);
            foliagePlantBuf = g.createBuffer((VkDeviceSize)pcap * sizeof(phys::fol::FoliageGpuPlant),
                VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
            foliagePlantCap = pcap;
        }
    };
    ensureCap((uint32_t)foliage.snapshot.nodes.size(), (uint32_t)foliage.snapshot.plants.size());
    rebuildFoliageMesh();
    uploadFoliageBuffers();
    fprintf(stderr, "[foliage] plants=%zu cells=%u leaves=%u nodes=%u verts=%u tris=%u", foliage.plants.size(),
            foliage.totalCells(), foliage.totalLeaves(), foliage.totalNodes(), foliageVertexCount, foliageIndexCount / 3);
    fputc(10, stderr);
}

void Renderer::uploadFoliageBuffers(){
    pickedActive=false;
    if(!gpu || !foliageReady) return;
    auto& g = *gpu;
    size_t nn = foliage.snapshot.nodes.size(), np = foliage.snapshot.plants.size();
    if(nn == 0 || np == 0) return;
    const auto source=prepareHeldOrgan(uint32_t(nn));
    pickedActive=source!=UINT32_MAX;
    size_t count=nn+pickedActive;
    if(count > foliageNodeCap || np > foliagePlantCap){
        canopyUpload.invalidate();
        uint32_t ncap = std::max(2048u, foliageNodeCap); while(ncap < count) ncap *= 2;
        uint32_t pcap = std::max(64u, foliagePlantCap); while(pcap < np) pcap *= 2;
        if(foliageNodeBuf.handle) g.destroyBuffer(foliageNodeBuf);
        foliageNodeBuf = g.createBuffer((VkDeviceSize)ncap * sizeof(phys::fol::FoliageGpuNode),
            VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
        if(foliagePlantBuf.handle) g.destroyBuffer(foliagePlantBuf);
        foliagePlantBuf = g.createBuffer((VkDeviceSize)pcap * sizeof(phys::fol::FoliageGpuPlant),
            VK_BUFFER_USAGE_STORAGE_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
        foliageNodeCap = ncap; foliagePlantCap = pcap;
        writeDescriptors();
    }
    canopyUpload.publish(foliage.snapshot,source,
        [&](const auto* data,size_t n,size_t first){
            if(foliageNodeBuf.mapped)
                g.writeBuffer(foliageNodeBuf,data,n*sizeof(*data),first*sizeof(*data));
        },
        [&](const auto* data,size_t n){
            if(foliagePlantBuf.mapped) g.writeBuffer(foliagePlantBuf,data,n*sizeof(*data));
        });
}

int Renderer::harvestNear(float x, float z, float vx, float vz){
    if(!gpu || !world || !foliageReady) return -1;
    int shape = foliage.harvestNearest((double)x, (double)z, (double)vx, (double)vz);
    // Only the CPU snapshot is safe to update from input handling. The
    // previous draw can still be reading the mapped foliage buffers.
    if(shape >= 0) shadowDirty = true;
    return shape;
}

void Renderer::prepareDetail(const CameraState& cam) {
    const auto& p=Params::I();
    V3 forward,right,up;
    World::cameraBasis(cam.yawDeg,cam.pitchDeg,forward,right,up);
    detailView.project(cam.pos,forward,VW,VH,cam.fovDeg);
    detailView.enabled=p.get("lod.enabled",1)>0.5;
    detailView.tolerance=clampf(p.getf("lod.errorPixels",1),0.1f,4);
    detailView.radius=clampf(p.getf("lod.near",8),2,100);
    detailView.maxStride=1 << std::clamp(int(std::round(p.get("lod.maxLevel",2))),0,3);
    detailStats={};
}

void Renderer::stepFoliage(double time, float dt){
    waterClock=float(time);
    reactions.clear();
    foliage.motion.strongest = {};
    if(!gpu || !world) return;
    auto& P = Params::I();
    static_cast<phys::SceneQuery&>(foliageWeather) = sceneQuery();
    if(!foliageReady || P.get("foliage.enabled", 1.0) <= 0.5){
        if(undergrowth.count()) undergrowth.invalidate();
        if(wood.size()) wood.clear();
        if(campWood.size()) campWood.clear();
        advanceLooseBodies(dt);
        return;
    }
    // Live parameters always reflected; external weather supplies temperature/humidity/rain/soil.
    const float range=P.getf("foliage.groundRange",26);
    const float density=std::min(P.getf("foliage.density",1),1.f)*P.getf("foliage.groundCover",1);
    if(undergrowth.settingsChanged(range,density)) shadowDirty=true;
    undergrowth.update(*gpu,*world,detailView,range,density,mainRP,shadowRP,scenePipeLayout);
    foliageWeather.windSpeed = P.getf("wind.speed", 4.5f) * P.getf("foliage.windResponse", 1.0f);
    foliageWeather.windDirRad = P.getf("wind.angle", 0.0f);
    foliageWeather.cloudCover = weatherCoupled() ? air.now.optics.cloudFraction : P.getf("sky.clouds", 0.16f);
    foliageWeather.sunElevationRad = (double)P.getf("sun.elevation", 12.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunAzimuthRad = (double)P.getf("sun.azimuth", 0.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunIntensity = P.getf("sun.intensity", 6.0f)/6.0;
    foliageWeather.seaLevel = P.getf("ocean.tide", 0.0f);
    // Each sample adds a local perturbation to the weather boundary.
    // Retaining it on the boundary would integrate the same spray every frame.
    auto localWeather=foliageWeather;
    if(swAudio.valid){
        // new-engine coastal solver readback (foam/shore flow/wave energy) drives airborne salt
        // deposition and root-zone wetting seen by the botany engine.
        localWeather.saltSpray = std::min(0.9, std::max(0.0, (double)localWeather.saltSpray + 0.16 * swAudio.foam + 0.035 * swAudio.waveEnergy));
        localWeather.soilMoisture = std::min(1.0, std::max(0.06, (double)localWeather.soilMoisture + 0.10 * swAudio.foam + 0.02 * (double)std::min(swAudio.shoreFlow, 2.0f)));
    }
    foliageWeather.time = time;
    double growth = std::max(0.0, (double)P.getf("foliage.growth", 1.0f));
    // Cellular growth and rigid contacts run on independent fixed clocks.
    const int plantsDue = phys::consumeTicks(foliageAccum,dt,0.05,5);
    if(dt>0 && forest.sites.size()){
        const auto limit=uint32_t(std::clamp(P.get("ecology.plantLimit",384),0.,4096.));
        const auto n=forest.sites.promote(foliage,detailView.eye,P.getf("ecology.treeRadius",14),limit);
        if(n && !plantsDue) foliage.updateSnapshot();
    }
    if(plantsDue){
        const int requested=int(std::clamp(P.get("sim.workers",0),0.,8.));
        if(requested!=requestedWorkers){
            const int threads=requested ? requested : int(std::clamp(std::thread::hardware_concurrency()/2,1u,4u));
            simWorkers.reset();
            if(threads>1) simWorkers=std::make_unique<phys::RangeWorkers>(threads);
            requestedWorkers=requested;
        }
        const std::vector<phys::fol::FoliageLocalEnv>* localsPtr = nullptr;
        if(swTileShoreValid && swTileShoreData.size() == 32u * 20u * 4u && !foliage.plants.empty()){
            foliageLocals.assign(foliage.plants.size(), phys::fol::FoliageLocalEnv{});
            for(size_t i = 0; i < foliage.plants.size(); ++i){
                const auto& pl = foliage.plants[i];
                float tx = (float)(((double)pl.x - SHORE_X0) / (SHORE_CELL * 32.0));
                float tz = (float)(((double)pl.z - SHORE_Z0) / (SHORE_CELL * 32.0));
                int ix = (int)std::floor(tx), iz = (int)std::floor(tz);
                if(ix >= 0 && ix < 32 && iz >= 0 && iz < 20){
                    size_t ti = ((size_t)iz * 32 + (size_t)ix) * 4;
                    double wet = swTileShoreData[ti + 0];
                    double dz = swTileShoreData[ti + 1];
                    double wetFoam = swTileShoreData[ti + 2];
                    foliageLocals[i].soilMoisture = std::min(1.0, std::max(0.03, 0.24 + 0.78 * wet));
                    foliageLocals[i].burialDelta = std::min(0.5, std::max(-0.5, dz));
                    foliageLocals[i].saltMul = std::min(2.2, std::max(0.35, 0.75 + 0.9 * wet + 0.6 * wetFoam));
                    foliageLocals[i].wetness = wet;
                }
            }
            localsPtr = &foliageLocals;
        }
        // The plant model sees the same retained water and dissolved pore
        // salts after a storm, including when no GPU tile readback is available.
        if(!catchment.aquifer.enabled() && catchment.activeWeather() && !foliage.plants.empty()){
            using Grid = phys::Hydrology;
            if(!localsPtr) foliageLocals.assign(foliage.plants.size(),phys::fol::FoliageLocalEnv{});
            for(size_t i=0;i<foliage.plants.size();++i){
                const auto& pl=foliage.plants[i];
                int x=int(std::floor((pl.x-SHORE_X0)/Grid::dx));
                int z=int(std::floor((pl.z-SHORE_Z0)/Grid::dx));
                if(x<0 || z<0 || x>=Grid::nx || z>=Grid::nz) continue;
                const auto& c=catchment.cells[z*Grid::nx+x];
                if(c.soil<=0) continue;
                auto& local=foliageLocals[i];
                double base=local.soilMoisture<0 ? localWeather.soilMoisture : local.soilMoisture;
                local.soilMoisture=std::min(1.0,base+(1-base)*c.soil/Grid::soilCapacity);
                local.saltMul=std::min(2.2,local.saltMul+c.brine/(35*Grid::soilCapacity));
                if(pl.species==phys::fol::Species::RiverSedge)
                    local.salinityGkg=c.brine/(c.soil+.001*c.brine);
            }
            localsPtr=&foliageLocals;
        }
        // Sample flooding before dispatching the plant workers. Carry
        // this forcing through deferred ticks and save it with the plant.
        for(size_t i=0;i<foliage.plants.size();++i){
            const auto& plant=foliage.plants[i];
            if(plant.species!=phys::fol::Species::RiverSedge || plant.dead) continue;
            if(!localsPtr){
                foliageLocals.assign(foliage.plants.size(),{});
                localsPtr=&foliageLocals;
            }
            auto& local=foliageLocals[i];
            auto s=surfaceAt(plant.x,plant.z);
            local.floodM=s.depth;
            if(s.depth>0) local.salinityGkg=std::max(local.salinityGkg,s.salinity);
        }
        const auto precip = precipitationNow();
        localWeather.rainRate = precip.liquid() * Precipitation::maxFlux;
        localWeather.airTempC = precip.airTempC;
        phys::fol::SuccessionLimits limits;
        limits.intervalTicks=uint32_t(std::round(P.get("ecology.seedInterval",15)*20));
        limits.maxPlants=uint32_t(P.get("ecology.plantLimit",384));
        limits.maxJuveniles=uint32_t(P.get("ecology.youngLimit",32));
        const bool regenerate=growth>0 && P.get("ecology.succession",1)>0.5;
        if(!regenerate) phys::fol::clearCanopyLight(foliage);
        for(int tick=0;tick<plantsDue;++tick){
            localWeather.time = time - foliageAccum - (plantsDue-tick-1)*0.05;
            if(catchment.aquifer.enabled()){
                rootWater.prepare(catchment,foliage,localsPtr,SHORE_X0,SHORE_Z0);
                foliage.stepPlants(0.05,localWeather,growth,&rootWater.locals,&detailView,simWorkers.get());
                rootWater.settle(catchment,foliage);
            } else foliage.stepPlants(0.05,localWeather,growth,localsPtr,&detailView,simWorkers.get());
            if(regenerate){
                const phys::fol::SeedHabitat habitat{&catchment,SHORE_X0,SHORE_Z0};
                if(auto seed=phys::fol::stepSuccession(foliage,localWeather,habitat,growth,limits)){
                    if(localsPtr){
                        phys::fol::FoliageLocalEnv local;
                        local.soilMoisture=seed->site.moisture;
                        local.saltMul=std::clamp(0.75+seed->site.salinity/35,0.35,2.2);
                        if(foliage.plants[seed->slot].species==phys::fol::Species::RiverSedge){
                            local.floodM=seed->site.depth;
                            local.salinityGkg=seed->site.salinity;
                        }
                        if(seed->replaced) foliageLocals[seed->slot]=local;
                        else foliageLocals.insert(foliageLocals.begin()+seed->slot,local);
                    }
                }
            }
        }
        foliage.updateSnapshot();
    }
    const bool structureChanged = foliage.structureVersion != foliageMeshVersion;
    if(plantsDue || structureChanged) wood.rebuild(foliage);
    // Construction and planting can change node indices between growth ticks.
    if(foliage.structureVersion != foliageMeshVersion){
        rebuildFoliageMesh();
        shadowDirty = true;
    }
    advanceLooseBodies(dt);
    const bool movingOrgans=!foliage.detached.empty() || !foliage.branches.empty();
    if(movingOrgans) canopyUpload.updateMotion(foliage);
    // Keep the static bound and include the actual tracked motion of organs
    // and wildlife, in three dimensions including the reflected camera.
    for(auto& dr:foliageRanges) dr.radius=dr.plantRadius;
    auto extend=[&](uint32_t plant,double x,double y,double z,float padding){
        if(plant>=foliagePlantRange.size() || foliagePlantRange[plant]>=foliageRanges.size()) return;
        auto& dr=foliageRanges[foliagePlantRange[plant]];
        V3 d{float(x)-dr.cx,float(y)-dr.cy,float(z)-dr.cz};
        dr.radius=std::max(dr.radius,std::sqrt(dot(d,d))+padding);
    };
    for(const auto& part:foliage.detached) if(!part.stowed)
        extend(part.plant,part.pos[0],part.pos[1],part.pos[2],float(part.length+part.width));
    for(const auto& b:foliage.branches)
        extend(b.plant,b.pos[0],b.pos[1],b.pos[2],float(b.extent));
    for(const auto& c:foliage.crabs) if(c.alive && c.rig<foliage.plants.size())
        extend(c.rig,c.x,foliage.plants[c.rig].y,c.z,0.45f);
    for(const auto& b:foliage.shorebirds) if(b.alive() && b.rig<foliage.plants.size())
        extend(b.rig,b.x,foliage.plants[b.rig].y,b.z,0.61f);
    if(plantsDue || structureChanged || movingOrgans) uploadFoliageBuffers();
}

void Renderer::initParticles(){
    auto& g = *gpu;
    struct PData { float a[4]; float b[4]; };
    std::vector<PData> ps(particleCount);
    RNG rng(0xC0FFEEu ^ world->variation());
    for(int i=0;i<particleCount;i++){
        if(i < DUST_COUNT + SAND_COUNT){
            // Only a running coastal grid can identify dry, mobile sand.
            // The first particle step samples the actual camera window.
            ps[i].a[1]=-100.0f;
            ps[i].a[3]=0.00025f;
            ps[i].b[3]=i < DUST_COUNT ? 0.f : 1.f;
        } else {
            // Wave spray droplets: dead below the bed on start-up, respawned from the simulated
            // breaking/foam state by the compute kernel (no analytic shoreline placement).
            float x = rng.range(-40,40), z = rng.range(-6,30);
            ps[i].a[0]=x; ps[i].a[1]=-100.0f; ps[i].a[2]=z; ps[i].a[3]=rng.range(0.004f, 0.016f);
            ps[i].b[0]=0.0f; ps[i].b[1]=0.0f; ps[i].b[2]=0.0f; ps[i].b[3]=2.0f;
        }
    }
    particlesBuf = g.createBuffer(ps.size()*sizeof(PData), VK_BUFFER_USAGE_STORAGE_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_SRC_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    g.uploadToBuffer(particlesBuf, ps.data(), ps.size()*sizeof(PData));
}

void Renderer::createDescriptorSets(){
    auto& g = *gpu;
    auto alloc=[&](VkDescriptorSetLayout l){ return g.allocSet(descPool, l); };
    for(auto& ds:dsetShadow) ds=alloc(sceneLayout);
    dsetReflect = alloc(sceneLayout);
    dsetMain = alloc(sceneLayout);
    dsetSim = alloc(simLayout);
    dsetSky = alloc(skyGenLayout);
    dsetBloomPre = alloc(bloomLayout);
    dsetBloomH = alloc(bloomLayout);
    dsetBloomV = alloc(bloomLayout);
    dsetPost = alloc(postLayout);
    dsetResolve = alloc(postLayout);
    dsetSwash[0] = alloc(swashLayout);
    dsetSwash[1] = alloc(swashLayout);
    dsetShore[0] = alloc(shoreLayout);
    dsetShore[1] = alloc(shoreLayout);
    dsetTiles = alloc(tileLayout);
    if(displayPipeLayout) dsetDisplay=alloc(displayLayout);
}

void Renderer::writeDescriptors(){
    auto& g = *gpu;
    VkImageView reflForMain = reflImg.view;
    auto writeScene=[&](VkDescriptorSet ds, const Buf& ubo, VkImageView reflView){
        writeUbo(g, ds, 0, ubo);
        writeSampler(g, ds, 1, sampClamp);
        writeImg(g, ds, 2, skyLut.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 3, shadowImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 4, reflView, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 5, heightTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 12, swashElevTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        auto litter=undergrowth.litterView();
        writeImg(g, ds, 6, litter?litter:dummy16.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 7, sampSky);
        writeImg(g, ds, 8, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 9, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 10, particlesBuf, VK_WHOLE_SIZE);
        writeImg(g, ds, 11, footprintImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 13, cloudNoiseTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 14, matTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 15, shoreTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 16, worldDataBuf, sizeof(WorldData));
        writeImg(g,ds,32,climateTex.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g,ds,33,fbSunPages?sunPageAtlas.view:shadowImg.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g,ds,34,sunPageTable,sizeof(SunPages::Table));
        auto layer=ds==dsetReflect ? skyMirror.view : skyMain.view;
        writeImg(g,ds,35,layer?layer:dummy16.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g,ds,36,dropletPhaseTex.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 17, cloudShapeTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 18, sampNoise);
        writeImg(g, ds, 19, catchmentTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 20, surfaceTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 30, sampShadow);
        writeUbo(g,ds,31,poreUbo,sizeof(F4)*64);
        writeImg(g, ds, 25, foamTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 26, foamAuxTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 27, mineralTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        if(foliageNodeBuf.handle) writeSsbo(g, ds, 28, foliageNodeBuf, VK_WHOLE_SIZE);
        if(foliagePlantBuf.handle) writeSsbo(g, ds, 29, foliagePlantBuf, VK_WHOLE_SIZE);
    };
    for(int k=0;k<sunViews;++k) writeScene(dsetShadow[k],uboShadow[k],dummy16.view);
    writeScene(dsetReflect, uboReflect, dummy16.view);
    writeScene(dsetMain, uboMain, reflForMain);

    writeUbo(g, dsetSim, 0, uboSim);
    writeSsbo(g, dsetSim, 1, particlesBuf, VK_WHOLE_SIZE);
    writeImg(g, dsetSim, 2, heightTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeSampler(g, dsetSim, 3, sampClamp);
    writeImg(g, dsetSim, 4, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 5, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 6, matTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 7, shoreTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);

    writeUbo(g, dsetSky, 0, uboSky);
    writeImg(g, dsetSky, 1, skyLut.view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);

    auto writeBloom=[&](VkDescriptorSet ds, const Buf& ubo, VkImageView inView, VkImageView outView){
        writeUbo(g, ds, 0, ubo);
        writeSampler(g, ds, 1, sampClamp);
        writeImg(g, ds, 2, inView, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 3, outView, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
    };
    writeBloom(dsetBloomPre, uboBloomPre, hdr.view, bloomA.view);
    writeBloom(dsetBloomH, uboBloomH, bloomA.view, bloomB.view);
    writeBloom(dsetBloomV, uboBloomV, bloomB.view, bloomA.view);

    auto writePost=[&](VkDescriptorSet set, VkImageView source){
        writeUbo(g, set, 0, uboPost);
        writeSampler(g, set, 1, sampClamp);
        writeImg(g, set, 2, source, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, set, 3, bloomA.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, set, 4, uiTex.view ? uiTex.view : dummy8.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, set, 5, cloudNoiseTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g,set,32,climateTex.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g,set,36,dropletPhaseTex.view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, set, 6, cloudShapeTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, set, 7, sampNoise);
        writeImg(g, set, 8, skyLut.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, set, 9, depthImg.view, VK_IMAGE_LAYOUT_DEPTH_STENCIL_READ_ONLY_OPTIMAL);
        writeImg(g, set, 10, bloomB.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    };
    writePost(dsetPost, hdr.view);
    writePost(dsetResolve, stagedPost ? postScene.view : hdr.view);
    writeSwashDescriptors();
}

// Active coast state is uploaded from engine-owned CPU snapshots into parity 0 textures.
void Renderer::writeSwashDescriptors(){
    if(!gpu) return;
    auto& g = *gpu;
    for(int p=0;p<2;p++){
        VkDescriptorSet ds = dsetSwash[p];
        writeUbo(g, ds, 0, uboSwash, sizeof(SwashUB), VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC);
        writeImg(g, ds, 1, heightTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 2, swashTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 3, bedTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 4, swashTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 5, bedTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 6, swashElevTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 7, matTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeUbo(g, ds, 8, waveUbo, sizeof(WaveUboData));
        writeImg(g, ds, 9, foamTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 10, foamAuxTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 11, foamTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 12, foamAuxTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeUbo(g, ds, 13, uboFoam, sizeof(FoamUB), VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER);
        writeImg(g, ds, 14, shoreTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 15, footprintImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        if(impulseBuf.handle) writeSsbo(g, ds, 16, impulseBuf, VK_WHOLE_SIZE);
    }
    writeShoreDescriptors();
}

void Renderer::writeShoreDescriptors(){
    if(!gpu) return;
    auto& g = *gpu;
    for(int p=0;p<2;p++){
        VkDescriptorSet ds = dsetShore[p];
        writeUbo(g, ds, 0, uboShore, sizeof(ShoreUB), VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC);
        writeImg(g, ds, 1, swashTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 2, bedTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 3, swashElevTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 4, matTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 5, footprintImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 6, shoreTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 7, shoreTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 8, catchmentTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 9, waveSignals, VK_WHOLE_SIZE);
    }
}

void Renderer::writeFoamSceneDescriptors(){
    if(!gpu) return;
    auto& g = *gpu;
    const int cur = (coastBackend == 1) ? swashCur : 0;
    auto upd=[&](VkDescriptorSet ds){
        writeImg(g, ds, 25, foamTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 26, foamAuxTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    };
    upd(dsetReflect); upd(dsetMain);
}

void Renderer::writeSceneSwashDescriptors(){
    if(!gpu) return;
    auto& g = *gpu;
    const int cur = (coastBackend == 1) ? swashCur : 0;
    auto upd=[&](VkDescriptorSet ds){
        writeImg(g, ds, 8, swashTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 9, bedTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 15, shoreTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    };
    // Depth shaders only need the moving bed, never the foam populations.
    for(int k=0;k<(fbSunPages?sunViews:SunClipmaps::count);++k)
        writeImg(g,dsetShadow[k],15,shoreTex[cur].view,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    upd(dsetReflect); upd(dsetMain);
    writeFoamSceneDescriptors();
    writeImg(g, dsetSim, 4, swashTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 5, bedTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 7, shoreTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
}

void Renderer::createPipelines(){
    auto& g = *gpu;
    auto mod=[&](const uint32_t* words, uint32_t count){ return g.createShader(words, count); };
    VkShaderModule sSkyGen = mod(SPV_sky_gen, SPV_sky_gen_size);
    VkShaderModule sSkyVS = mod(SPV_sky_vs, SPV_sky_vs_size), sSkyFS = mod(SPV_sky_fs, SPV_sky_fs_size);
    auto sLayer=mod(SPV_sky_layer,SPV_sky_layer_size), sSkyResolve=mod(SPV_sky_resolve,SPV_sky_resolve_size);
    VkShaderModule sTerrVS = mod(SPV_terrain_vs, SPV_terrain_vs_size), sTerrFS = mod(SPV_terrain_fs, SPV_terrain_fs_size);
    VkShaderModule sOceanVS = mod(SPV_ocean_vs, SPV_ocean_vs_size), sOceanFS = mod(SPV_ocean_fs, SPV_ocean_fs_size);
    VkShaderModule sCoverFS = mod(SPV_ocean_cover_fs, SPV_ocean_cover_fs_size);
    VkShaderModule sRockVS = mod(SPV_rock_vs, SPV_rock_vs_size), sRockFS = mod(SPV_rock_fs, SPV_rock_fs_size);
    VkShaderModule sGripFS=mod(SPV_grip_fs,SPV_grip_fs_size);
    VkShaderModule sWeaveFS=mod(SPV_weave_fs,SPV_weave_fs_size);
    VkShaderModule sDepthVS = mod(SPV_depth_vs, SPV_depth_vs_size), sDepthFS = mod(SPV_depth_fs, SPV_depth_fs_size);
    VkShaderModule sPartSim = mod(SPV_particles_sim, SPV_particles_sim_size);
    VkShaderModule sPartVS = mod(SPV_particles_vs, SPV_particles_vs_size), sPartFS = mod(SPV_particles_fs, SPV_particles_fs_size);
    VkShaderModule sBloomPre = mod(SPV_bloom_pre, SPV_bloom_pre_size), sBloomH = mod(SPV_bloom_h, SPV_bloom_h_size), sBloomV = mod(SPV_bloom_v, SPV_bloom_v_size);
    VkShaderModule sPostScene = mod(SPV_post_scene, SPV_post_scene_size);
    VkShaderModule sBounce = mod(SPV_post_bounce, SPV_post_bounce_size);
    VkShaderModule sResolve = mod(SPV_post_resolve, SPV_post_resolve_size);
    VkShaderModule sPostVS = mod(SPV_post_vs, SPV_post_vs_size), sPostFS = mod(SPV_post_fs, SPV_post_fs_size);
    VkShaderModule sSwash = mod(SPV_coast_gpu_sim, SPV_coast_gpu_sim_size);
    VkShaderModule sShore = mod(SPV_coast_gpu_shore, SPV_coast_gpu_shore_size);
    VkShaderModule sTiles = mod(SPV_coast_tiles, SPV_coast_tiles_size);
    VkShaderModule sFolVS = mod(SPV_foliage_vs, SPV_foliage_vs_size);
    VkShaderModule sFolFS = mod(SPV_foliage_fs, SPV_foliage_fs_size);
    VkShaderModule sFolDepthFS = mod(SPV_foliage_depth_fs, SPV_foliage_depth_fs_size);

    pipeSkyGen = g.makeCompute(skyGenPipeLayout, sSkyGen, "sky_gen_main");
    pipeSim = g.makeCompute(simPipeLayout, sPartSim, "particles_sim_main");
    pipeSwash = g.makeCompute(swashPipeLayout, sSwash, "swash_step_main");
    pipeShore = g.makeCompute(shorePipeLayout, sShore, "shore_step_main");
    if(fusedCoastLayout){
        auto module=mod(SPV_coast_gpu_fused,SPV_coast_gpu_fused_size);
        if(module){
            pipeFusedCoast=g.makeCompute(fusedCoastLayout,module,"swash_shore_main");
            vkDestroyShaderModule(g.device,module,nullptr);
        }
    }
    pipeCoastTiles = g.makeCompute(tilePipeLayout, sTiles, "coast_tiles_main");
    pipeBloomPre = g.makeCompute(bloomPipeLayout, sBloomPre, "bloom_pre_main");
    pipeBloomH = g.makeCompute(bloomPipeLayout, sBloomH, "bloom_h_main");
    pipeBloomV = g.makeCompute(bloomPipeLayout, sBloomV, "bloom_v_main");

    std::vector<VkVertexInputBindingDescription> b2 = {{0, 8, VK_VERTEX_INPUT_RATE_VERTEX}};
    std::vector<VkVertexInputAttributeDescription> a2 = {{0, 0, VK_FORMAT_R32G32_SFLOAT, 0}};
    std::vector<VkVertexInputBindingDescription> b3 = {{0, 48, VK_VERTEX_INPUT_RATE_VERTEX}};
    std::vector<VkVertexInputAttributeDescription> a3 = {
        {0, 0, VK_FORMAT_R32G32B32_SFLOAT, 0}, {1, 0, VK_FORMAT_R32G32B32_SFLOAT, 12},
        {2, 0, VK_FORMAT_R32G32B32_SFLOAT, 24}, {3, 0, VK_FORMAT_R32G32B32_SFLOAT, 36}};
    std::vector<VkVertexInputBindingDescription> b0; std::vector<VkVertexInputAttributeDescription> a0;

    auto makeSky=[&](bool layer,const VkSpecializationInfo* spec){
        return g.makeGraphics(layer ? postSceneRP : mainRP,scenePipeLayout,sSkyVS,"sky_vs_main",
                              layer ? sLayer : sSkyFS,layer ? "sky_layer_main" : "sky_fs_main",b0,a0,
                              VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,0,!layer,false,
                              layer ? VK_COMPARE_OP_ALWAYS : VK_COMPARE_OP_LESS_OR_EQUAL,
                              VK_CULL_MODE_NONE,1,!layer,true,spec);
    };
    pipeSky=makeSky(false,nullptr);
    pipeSkyLayer=makeSky(true,nullptr);
    // Keep the full shader for regional weather and as a fallback.
    uint32_t mode=1;
    VkSpecializationMapEntry skyKey{0,0,sizeof(mode)};
    VkSpecializationInfo skySpec{1,&skyKey,sizeof(mode),&mode};
    pipeSkyProcedural=makeSky(false,&skySpec);
    pipeLayerProcedural=makeSky(true,&skySpec);
    mode=2;
    pipeSkyLocal=makeSky(false,&skySpec);
    pipeLayerLocal=makeSky(true,&skySpec);
    pipeSkyResolve=g.makeGraphics(mainRP,scenePipeLayout,sSkyVS,"sky_vs_main",sSkyResolve,"sky_resolve_main",b0,a0,
                              VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,0,true,false,VK_COMPARE_OP_LESS_OR_EQUAL,VK_CULL_MODE_NONE,1,true);
    // Same SPIR-V and attributes for all passes. Bake the camera class into the
    // fragment stage so the common over-water case can discard the clip branch,
    // diagnostics and submerged column integrations before register allocation.
    auto makeTerrain=[&](uint32_t pass){
        if(world->surfaceMode()) pass|=4;
        VkSpecializationMapEntry entry{0,0,sizeof(pass)};
        VkSpecializationInfo spec{1,&entry,sizeof(pass),&pass};
        return g.makeGraphics(mainRP, scenePipeLayout, sTerrVS, "terrain_vs_main", sTerrFS, "terrain_fs_main", b2, a2,
                              VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS,
                              VK_CULL_MODE_NONE, 1, true, true, &spec);
    };
    pipeTerrain = makeTerrain(0);
    pipeTerrainAir = makeTerrain(1);
    pipeTerrainMirror = makeTerrain(2);
    pipeGrip = g.makeGraphics(mainRP, scenePipeLayout, sRockVS, "rock_vs_main", sGripFS, "grip_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeWeave = g.makeGraphics(mainRP, scenePipeLayout, sRockVS, "rock_vs_main", sWeaveFS, "weave_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeRock = g.makeGraphics(mainRP, scenePipeLayout, sRockVS, "rock_vs_main", sRockFS, "rock_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeTerrainDepth = g.makeGraphics(shadowRP, scenePipeLayout, sTerrVS, "terrain_vs_main", sDepthFS, "depth_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 0, true);
    pipeDepth = g.makeGraphics(shadowRP, scenePipeLayout, sDepthVS, "depth_vs_main", sDepthFS, "depth_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 0, true);
    pipeOceanCover = g.makeGraphics(mainRP, scenePipeLayout, sOceanVS, "ocean_vs_main", sCoverFS, "ocean_cover_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true, false);
    pipeOcean = g.makeGraphics(mainRP, scenePipeLayout, sOceanVS, "ocean_vs_main", sOceanFS, "ocean_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 1, true, true, VK_COMPARE_OP_LESS_OR_EQUAL, VK_CULL_MODE_NONE, 1, true);
    pipeParticles = g.makeGraphics(mainRP, scenePipeLayout, sPartVS, "particles_vs_main", sPartFS, "particles_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_STRIP, 1, true, false, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    auto fullScreen=[&](VkRenderPass pass, VkShaderModule fs, const char* name,
                        const VkSpecializationInfo* spec=nullptr){
        return g.makeGraphics(pass, postPipeLayout, sPostVS, "post_vs_main", fs, name, b0, a0,
                              VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false, true, spec);
    };
    pipePost = fullScreen(ldrRP, sPostFS, "post_fs_main");
    pipePostScene = fullScreen(postSceneRP, sPostScene, "post_scene_main");
    pipeBounce = fullScreen(postSceneRP, sBounce, "post_bounce_main");
    pipeResolve = fullScreen(ldrRP, sResolve, "post_resolve_main");
    pipeBelowPost = fullScreen(ldrRP, sPostFS, "post_fs_main", &belowBaseSpec);
    pipeBelowScene = fullScreen(postSceneRP, sPostScene, "post_scene_main", &belowBaseSpec);
    {
        std::vector<VkVertexInputBindingDescription> bFol = {
            {0, 48, VK_VERTEX_INPUT_RATE_VERTEX}, {1, 20, VK_VERTEX_INPUT_RATE_INSTANCE}};
        std::vector<VkVertexInputAttributeDescription> aFol = {
            {0, 0, VK_FORMAT_R32G32B32_SFLOAT, 0},
            {1, 0, VK_FORMAT_R32G32B32_SFLOAT, 12},
            {2, 0, VK_FORMAT_R32G32_SFLOAT, 24},
            {3, 0, VK_FORMAT_R32G32B32A32_SFLOAT, 32},
            {4, 1, VK_FORMAT_R32G32B32_SFLOAT, 0},
            {5, 1, VK_FORMAT_R32G32_SFLOAT, 12}};
        pipeFoliage = g.makeGraphics(mainRP, scenePipeLayout, sFolVS, "foliage_vs_main", sFolFS, "foliage_fs_main", bFol, aFol,
                                     VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
        pipeFoliageDepth = g.makeGraphics(shadowRP, scenePipeLayout, sFolVS, "foliage_vs_main", sFolDepthFS, "foliage_depth_fs_main", bFol, aFol,
                                          VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 0, true);
    }

    for(auto m:{sGripFS,sWeaveFS,sSkyGen,sSkyVS,sSkyFS,sLayer,sSkyResolve,sTerrVS,sTerrFS,sOceanVS,sOceanFS,sCoverFS,sRockVS,sRockFS,sDepthVS,sDepthFS,sPartSim,sPartVS,sPartFS,sBloomPre,sBloomH,sBloomV,sPostVS,sPostFS,sPostScene,sBounce,sResolve,sSwash,sShore,sTiles,sFolVS,sFolFS,sFolDepthFS})
        if(m) vkDestroyShaderModule(g.device, m, nullptr);
}

// ---------------------------------------------------------------- UBO building
void Renderer::configureSunPages(int requested){
    const auto& p=Params::I();
    bool enable=SunClipmaps::resolution(requested)>=16384 && p.get("shadow.pages",4)>=0.5 &&
                SH>=SunPages::atlas && p.get("shadow.atlasMax",4096)>=SunPages::atlas;
    constexpr int dim=SunPages::atlas;
    if(enable){
        const uint64_t user=uint64_t(std::clamp(p.get("render.textureMiB",0),0.,8192.)*textureMiB);
        const TargetPlan current{VW,VH,RW,RH,BW,BH,SH,stagedPost,!headless,layers};
        const uint64_t extended=current.total(W,H)+4ull*dim*dim;
        enable=extended<=(user?std::min(user,autoBudget):autoBudget);
    }
    if(enable==pagesRequested) return;
    pagesRequested=enable;
    sunPages.clear();
    auto& g=*gpu;
    if(enable){
        sunPageAtlas=g.createImage(dim,dim,VK_FORMAT_D32_SFLOAT,
            VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT,VK_IMAGE_ASPECT_DEPTH_BIT);
        if(sunPageAtlas.view) fbSunPages=makeFB(g,shadowRP,{sunPageAtlas.view},dim,dim);
        if(!fbSunPages){
            g.destroyImage(sunPageAtlas);
            fprintf(stderr,"[vk] Shadow page allocation failed, retaining four clipmaps\n");
            return;
        }
        fprintf(stderr,"[vk] 16 MiB shadow detail atlas, 64 resident slots and %d updates per frame\n",
                int(std::lround(p.get("shadow.pages",4))));
    }else if(fbSunPages){
        vkDeviceWaitIdle(g.device);
        vkDestroyFramebuffer(g.device,fbSunPages,nullptr);
        fbSunPages=VK_NULL_HANDLE;
        g.destroyImage(sunPageAtlas);
    }
    // No scene set may sample the old atlas after a live settings change.
    writeDescriptors();
    shadowDirty=true;
}

void Renderer::buildClipMatrices(const CameraState& cam){
    auto& P = Params::I();
    seaLevel = (float)P.get("ocean.tide", 0.0);
    V3 fwd, right, up; World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
    float fov = radians(cam.fovDeg);
    float aspect = (float)W/(float)H;
    M4 proj = perspective(fov, aspect, cameraNear, cameraFar);
    M4 view = lookAt(cam.pos, cam.pos + fwd, up);
    M4 clip = proj * view;
    matRows(clip, clipMain);
    mirrorHeight=seaLevel;
    if(riverIndexCount && swashInitMode==SwashInitMode::Beach && minimumTerrain>seaLevel+10.f)
        mirrorHeight=float(world->rivers()->mirrorStage(cam.pos.x,cam.pos.z,seaLevel));
    M4 clipR=mirrorProjection(clip,mirrorHeight,cam.pos.y,std::tan(0.5f*fov),fwd,up);
    matRows(clipR,clipRefl);

    // sun / shadow camera
    double el = P.get("sun.elevation", 2.35), az = P.get("sun.azimuth", -9.0);
    lightDir = World::sunDirection(el, az);
    float inten = (float)P.get("sun.intensity", 14.0);
    sunDirIntensity = { lightDir.x, lightDir.y, lightDir.z, inten };
    sunColor = { (float)P.get("sun.color.r", 1.0), (float)P.get("sun.color.g", 1.0), (float)P.get("sun.color.b", 1.0), 1.0f };
    int requested=int(P.get("shadow.size",2048));
    configureSunPages(requested);
    if(fbSunPages) requested=std::min(requested,8192);
    const float span=SunClipmaps::firstSpan(SH,requested);
    V3 focus=cam.pos+fwd*(0.22f*span);
    // Put a narrow inspection footprint under the eye when looking at ground.
    const float ground=world->heightAt(focus.x,focus.z);
    focus.y=clampf(focus.y,ground-0.08f*span,ground+0.12f*span);
    shadows.project(focus,lightDir,SH,requested);
}

// RGB atmospheric transmittance of direct sunlight: 10-band CIE-1931 CMF-integrated spectral
// integration through the layered atmosphere (Rayleigh N2/O2, humid marine + free-troposphere +
// Junge aerosol, ozone Chappuis), with the SAME band tables/weights as shaders/sky_gen.slang.
// Surfaced to shaders via U_P8.yzw.
static radiometry::RGB sunTransmittanceCpu(const V3& dir,double haze,const radiometry::Sunlight& light){
    if(dir.y<=0) return {};
    const double R = 6371000.0, TOP = 100000.0;
    const double sr[10] = { 4.180206e-05, 3.161914e-05, 2.435654e-05, 1.906446e-05, 1.513474e-05,
                            1.216736e-05, 9.728333e-06, 7.625971e-06, 5.799017e-06, 4.306848e-06 };
    const double sm[10] = { 3.057348e-05, 2.792154e-05, 2.565108e-05, 2.368801e-05, 2.197594e-05,
                            2.047125e-05, 1.903567e-05, 1.758739e-05, 1.608962e-05, 1.460688e-05 };
    const double so[10] = { 1.0e-8, 2.5e-8, 9.0e-8, 3.5e-7, 9.5e-7, 1.6e-6, 1.8e-6, 5.5e-7, 9.0e-8, 1.5e-8 };
    const double roH = 4.0;
    double roy = R + roH;
    double b = roy * (double)dir.y;
    double c = (R + roH)*(R + roH) - (R + TOP)*(R + TOP);
    double disc = b*b - c;
    double tmax = -b + std::sqrt(disc > 0.0 ? disc : 0.0);
    double tauR = 0.0, tauM = 0.0, tauO = 0.0;
    const int N = 64;
    for(int i=0;i<N;i++){
        double u0 = (double)i / (double)N, u1 = (double)(i + 1) / (double)N;
        double s0 = tmax * std::pow(u0, 3.5), s1 = tmax * std::pow(u1, 3.5);
        double ds = s1 - s0;
        double t = 0.5 * (s0 + s1);
        double px = (double)dir.x * t, py = roy + (double)dir.y * t, pz = (double)dir.z * t;
        double alt = std::sqrt(px*px + py*py + pz*pz) - R;
        if(alt < 0.0) alt = 0.0;
        tauR += std::exp(-alt / 8000.0) * ds;
        double bl = std::exp(-alt / 1200.0) * (1.0 + 0.65 * std::exp(-alt / 2500.0));
        double ft = 0.22 * std::exp(-alt / 5000.0);
        double dz = (alt - 20000.0) / 6500.0;
        double stl = 0.035 * std::exp(-dz * dz);
        tauM += (bl + ft + stl) * ds;
        double dzo = std::abs(alt - 23000.0);
        if(dzo < 13000.0) tauO += (1.0 - dzo / 13000.0) * ds;
    }
    double fade = (double)dir.y <= -0.012 ? 0.0 : (double)dir.y >= 0.01 ? 1.0 : ((double)dir.y + 0.012) / 0.022;
    fade = fade*fade*(3.0-2.0*fade);
    std::array<double,10> tr{};
    for(int k=0;k<10;k++) tr[k]=std::exp(-(sr[k]*tauR + sm[k]*haze*1.06*tauM + so[k]*tauO))*fade;
    return light.transmit(tr);
}

void Renderer::refreshOptics(){
    auto& p=Params::I();
    const double kelvin=p.get("sun.temperatureK",5772);
    const bool newEmitter=kelvin!=spectrumK;
    if(newEmitter){
        spectrum=radiometry::Sunlight(kelvin);
        spectrumK=kelvin;
    }
    const std::array<double,4> sun{p.get("sun.elevation",4),p.get("sun.azimuth",-9),
                                   p.get("sun.intensity",6),p.get("sky.haze",1)};
    if(newEmitter || sun!=lastSun){
        lastSun=sun;
        incident=sunTransmittanceCpu(World::sunDirection(sun[0],sun[1]),sun[3],spectrum);
        skyDirty=true;
    }
    const std::array<double,4> optical{p.get("ocean.temperatureC",18),p.get("ocean.salinity",35),
                                      p.get("ocean.absorption550",0.018),p.get("ocean.backscatter550",0.0044)};
    if(optical!=lastOptics){
        lastOptics=optical;
        waterLight=radiometry::Water(optical[0],optical[1],optical[2],optical[3]);
    }
}

// ---- shared wave field CPU mirror (must match shaders/common.slang waveDispersionShoal / eval
// and shaders/swash_sim.slang swWaveDispersionShoal). Deep-water fast path (k0*h>=4.5),
// single-tanh dispersion approximation, algebraic shoal Ks via sinh(2kh)=2t/(1-t^2).
static inline float waveDispersionShoalCpu(float k0, float depth, float& ks){
    float h = std::max(depth, 0.02f);
    float y = k0 * h;
    if(y >= 4.5f){ ks = 1.0f; return k0; }
    float t0 = std::tanh(std::max(y, 1e-4f));
    float corr = 1.0f + t0 * (1.0f - t0) * (0.14227804f + 0.13773981f * t0);
    float kl = k0 * corr / std::sqrt(std::max(t0, 1e-5f));
    float kh = kl * h;
    if(kh >= 4.5f){ ks = 1.0f; return kl; }
    float tk = std::max(std::tanh(kh), 1e-4f);
    float base = std::max(1.0f + kh * (1.0f / tk - tk), 0.01f);
    ks = std::min(std::max((1.0f / std::sqrt(base)) * (1.0f / std::sqrt(std::sqrt(tk))), 0.45f), 4.0f);
    return kl;
}
static inline float ss01(float a, float b, float v){
    float u = std::min(std::max((v - a) / (b - a), 0.0f), 1.0f);
    return u * u * (3.0f - 2.0f * u);
}

void Renderer::refreshWaveField(){
    auto& P = Params::I();
    float U = (float)P.get("wind.speed", 4.5);
    float windAngle = (float)P.get("wind.angle", 0.0);
    float fetch = (float)P.get("wind.fetch", 15000.0);
    float swell = (float)P.get("ocean.swell", 1.0);
    float chop = (float)P.get("ocean.choppiness", 0.6);
    float foamParam = (float)P.get("ocean.foam", 0.85);
    float grav = (float)P.get("core.gravity", 9.81);
    if(!(grav > 0.1f) || grav > 1e5f) grav = 9.81f;
    float key[8] = {U, windAngle, fetch, swell, chop, foamParam, grav, 0.0f};
    bool same = true;
    for(int i=0;i<8;i++) if(key[i] != waveKey[i]){ same = false; break; }
    if(same) return;
    for(int i=0;i<8;i++) waveKey[i] = key[i];
    memset(&waveData, 0, sizeof(waveData));

    const float PI2 = 6.28318530717959f;
    float Uc = std::max(U, 0.0f);
    float cosShore = std::cos(windAngle);
    float shoreAlign = std::min(std::max(cosShore, 0.0f), 1.0f);
    float F_eff = 50.0f + std::max(fetch, 0.0f) * shoreAlign * shoreAlign;

    // ---- JONSWAP wind-sea spectrum (Hasselmann 1973 / ITTC)
    const int NBINS = 7;
    static const float RR[NBINS] = {0.55f, 0.75f, 1.00f, 1.32f, 1.72f, 2.22f, 2.90f};
    static const float REDGE[NBINS+1] = {0.42f, 0.642f, 0.866f, 1.149f, 1.506f, 1.954f, 2.537f, 3.60f};
    static const float SPREAD[NBINS] = {-0.55f, 0.42f, -0.28f, 0.50f, -0.40f, 0.30f, -0.16f};
    static const float WPHASE[NBINS] = {0.35f, 1.75f, 3.05f, 4.65f, 2.25f, 5.15f, 0.95f};
    float m0wind = 0.0f;
    float amps[NBINS] = {0,0,0,0,0,0,0};
    float freqs[NBINS] = {0,0,0,0,0,0,0};
    if(Uc > 0.5f){
        double x = (double)grav * (double)F_eff / ((double)Uc * (double)Uc);
        if(x < 1.0) x = 1.0;
        double alpha = 0.076 * std::pow(x, -0.22);
        double fp = 3.5 * ((double)grav / (double)Uc) * std::pow(x, -0.33);
        if(fp < 0.03) fp = 0.03;
        if(fp > 2.0) fp = 2.0;
        auto jS = [&](double f)->double{
            if(f <= 1e-4) return 0.0;
            double sig = (f <= fp) ? 0.07 : 0.09;
            double q = (f / fp - 1.0) / sig;
            double r = std::exp(-0.5 * q * q);
            double g2 = (double)grav * (double)grav;
            double denom = std::pow(2.0 * 3.141592653589793, 4.0);
            return alpha * g2 / denom * std::pow(f, -5.0)
                 * std::exp(-1.25 * std::pow(fp / f, 4.0)) * std::pow(3.3, r);
        };
        {
            double fmin = std::max(0.01, 0.30 * fp), fmax = std::min(5.0, 6.0 * fp);
            const int NS = 512;
            double sum = 0.0;
            for(int k=0;k<NS;k++){
                double u0 = (double)k / NS, u1 = (double)(k + 1) / NS;
                double f0 = fmin * std::pow(fmax / fmin, u0);
                double f1 = fmin * std::pow(fmax / fmin, u1);
                double fm = std::sqrt(f0 * f1);
                sum += jS(fm) * (f1 - f0);
            }
            m0wind = (float)sum;
        }
        float binVar[NBINS] = {0,0,0,0,0,0,0};
        float binSum = 0.0f;
        for(int b=0;b<NBINS;b++){
            double f0 = REDGE[b] * fp, f1 = REDGE[b+1] * fp;
            const int NS = 12;
            double sum = 0.0;
            for(int k=0;k<NS;k++){
                double fm = f0 + (f1 - f0) * ((double)k + 0.5) / NS;
                sum += jS(fm) * (f1 - f0) / NS;
            }
            binVar[b] = (float)sum;
            binSum += binVar[b];
            freqs[b] = (float)(RR[b] * fp);
        }
        float scale = (binSum > 1e-9f) ? std::sqrt(m0wind / binSum) : 0.0f;
        for(int b=0;b<NBINS;b++) amps[b] = std::sqrt(std::max(2.0f * binVar[b], 0.0f)) * scale;
    }

    int idx = 0;
    auto putComp = [&](float dx, float dz, float k0, float amp, float omega, float phase, float L, float flags){
        if(idx >= 10) return;
        float dl = std::sqrt(dx*dx + dz*dz);
        if(dl > 1e-5f){ dx /= dl; dz /= dl; }
        waveData.f[3 + idx][0] = dx;
        waveData.f[3 + idx][1] = dz;
        waveData.f[3 + idx][2] = k0;
        waveData.f[3 + idx][3] = amp;
        waveData.f[13 + idx][0] = omega;
        waveData.f[13 + idx][1] = phase;
        waveData.f[13 + idx][2] = L;
        waveData.f[13 + idx][3] = flags;
        idx++;
    };
    {
        float k0 = PI2 / 132.0f, om = std::sqrt(grav * k0);
        putComp(0.1800f, 0.9837f, k0, 0.13f * swell, om, 0.0f, 132.0f, 1.0f);
    }
    {
        float k0 = PI2 / 84.0f, om = std::sqrt(grav * k0);
        putComp(-0.3600f, 0.9330f, k0, 0.08f * swell, om, 1.4f, 84.0f, 1.0f);
    }
    for(int b=0;b<NBINS;b++){
        if(amps[b] <= 1e-4f || freqs[b] <= 1e-4f) continue;
        float f = freqs[b];
        float k0 = (PI2 * f) * (PI2 * f) / grav;
        float L = PI2 / std::max(k0, 1e-6f);
        // L >= 6 m: geometric displacement + fragment normal (flag 2).
        // L < 6 m: fragment-normal-only slope (flag 4), AA-filtered; no vertex/height/cpu/swash
        // contribution so the boundary seam and camera test stay exact.
        float flag = (L >= 6.0f) ? 2.0f : 4.0f;
        float ang = windAngle + SPREAD[b];
        float dx = std::sin(ang), dz = std::cos(ang);
        putComp(dx, dz, k0, amps[b], PI2 * f, WPHASE[b], L, flag);
    }
    int nComps = idx;
    float sumA = 0.0f;
    float mssResolved = 0.0f, mssShort = 0.0f;
    for(int i=0;i<nComps;i++){
        float A = waveData.f[3+i][3];
        float k0 = waveData.f[3+i][2];
        sumA += A;
        mssResolved += 0.5f * A * A * k0 * k0;
        if(waveData.f[13+i][3] >= 3.5f){
            float slope = A * k0;
            mssShort += 0.5f * slope * slope;
        }
    }
    float mssTotal = 0.003f + 0.00512f * Uc;
    mssTotal = std::min(std::max(mssTotal, 0.003f), 0.35f);
    float sigmaTotal = std::sqrt(mssTotal);
    float sigmaUnres = std::sqrt(std::max(mssTotal - mssResolved, 0.0004f));
    // The solver carries no normal-only bands. Supply their variance
    // once per spectrum change, capped by the wind budget at short fetch.
    shortWaveVariance = std::min(mssShort, std::max(0.0f, mssTotal - sigmaUnres*sigmaUnres));
    float whitecap = 3.84e-6f * std::pow(std::max(Uc, 0.0f), 3.41f) * std::max(foamParam, 0.0f);
    float cd = (0.8f + 0.065f * Uc) * 1e-3f;
    float uStar = std::sqrt(0.0012f * std::max(cd, 0.0f)) * Uc;
    float swellVar = 0.5f * (0.13f * swell * 0.13f * swell + 0.08f * swell * 0.08f * swell);
    float Hs = 4.0f * std::sqrt(std::max(m0wind + swellVar, 0.0f));
    waveData.f[0][0] = (float)idx;
    waveData.f[0][1] = Uc;
    waveData.f[0][2] = sigmaTotal;
    waveData.f[0][3] = std::min(whitecap, 1.0f);
    waveData.f[1][0] = uStar;
    waveData.f[1][1] = F_eff;
    waveData.f[1][2] = Hs;
    waveData.f[1][3] = sigmaUnres;
    waveData.f[2][0] = std::sin(windAngle);
    waveData.f[2][1] = std::cos(windAngle);
    waveData.f[2][2] = sumA;
    waveData.f[2][3] = std::min(std::max(chop, 0.0f), 2.0f);
}

void Renderer::writeWaveUbo(){
    refreshWaveField();
    if(gpu && waveUbo.handle && waveUbo.mapped) gpu->writeBuffer(waveUbo, &waveData, sizeof(waveData));
}

float Renderer::evalWaveHeightCpu(float x, float z, float t, float depth) const {
    int n = (int)(waveData.f[0][0] + 0.5f);
    if(n <= 0) return 0.0f;
    float chopA = 0.55f * std::min(std::max(waveData.f[2][3], 0.0f), 2.0f);
    float fade = ss01(0.0f, 0.55f, std::max(depth, 0.0f)) * ss01(-0.02f, 0.22f, depth);
    float h = 0.0f, sumA = 0.0f;
    for(int i=0;i<n;i++){
        float amp = waveData.f[3+i][3];
        if(amp <= 1e-4f) continue;
        if(waveData.f[13+i][3] >= 3.5f) continue; // normal-only short wave (not displaced)
        float dx = waveData.f[3+i][0], dz = waveData.f[3+i][1];
        float k0 = waveData.f[3+i][2];
        float omega = waveData.f[13+i][0], phase = waveData.f[13+i][1];
        float ks;
        float kl = waveDispersionShoalCpu(k0, depth, ks);
        float aEff = amp * ks * fade;
        sumA += aEff;
        float ph = omega * t - kl * (dx * x + dz * (z + 72.0f)) + phase;
        h += aEff * std::sin(ph) * (1.0f + chopA * std::cos(ph));
    }
    float lim = 0.78f * std::max(depth, 0.05f);
    float cap = (sumA > lim) ? lim / std::max(sumA, 1e-4f) : 1.0f;
    return h * cap;
}

void Renderer::setCommon(UboData& d, const CameraState& cam, double time, float dt, int passMode, int pw, int ph, V3 camPosOverride){
    memset(&d, 0, sizeof(d));
    auto& P = Params::I();
    V3 fwd, right, up; World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
    float tanH = std::tan(radians(cam.fovDeg) * 0.5f);
    float aspect = (float)pw/(float)ph;
    V3 cp = cam.pos;
    if(passMode == 1) cp.y = 2.0f*mirrorHeight - cp.y;
    if(camPosOverride.x != 0.0f || camPosOverride.y != 0.0f || camPosOverride.z != 0.0f) cp = camPosOverride;
    setRows(d, U_SUNVP0, shadows.tiles[0].clip);
    set4(d, U_CAMPOS, cp.x, cp.y, cp.z, (float)time);
    set4(d, U_CAMRIGHT, right.x, right.y, right.z, tanH);
    set4(d, U_CAMUP, up.x, up.y, up.z, aspect);
    set4(d, U_CAMFWD, fwd.x, fwd.y, fwd.z, (float)passMode);
    set4(d, U_SUNDIR, sunDirIntensity.x, sunDirIntensity.y, sunDirIntensity.z, sunDirIntensity.w);
    const auto precip = precipitationNow();
    const auto strike = lightningAt(P, precip, time);
    set4(d, U_SUNCOLOR, sunColor.x, sunColor.y, sunColor.z, strike.flash);
    set4(d, U_P0, (float)pw, (float)ph, 1.0f/(float)pw, 1.0f/(float)ph);
    set4(d, U_P1, (float)time, dt, seaLevel, (float)P.get("wind.speed", 4.5));
    set4(d, U_P2, (float)P.get("ocean.swell", 1.0), (float)P.get("ocean.choppiness", 0.6), (float)P.get("ocean.foam", 0.85), (float)P.get("ocean.roughness", 0.09));
    set4(d, U_P3, (float)P.get("sand.wetness", 1.0), (float)P.get("sand.ripples", 1.0), (float)P.get("sky.haze", 1.0), (float)P.get("sky.clouds", 0.16));
    set4(d, U_P4, (float)P.get("post.exposure", 1.0), (float)P.get("post.bloom", 0.65), (float)P.get("post.grain", 0.0), (float)P.get("post.vignette", 1.0));
    set4(d, U_P5, (float)passMode, openOcean ? 1.f : 0.f, (float)P.get("shore.capillary", 0.20), (float)P.get("shadow.strength", 1.0));
    float camUnderFlag = 0.0f;
    float tideNow = (float)P.get("ocean.tide", 0.0);
    float camBed = world ? world->heightAt(cam.pos.x, cam.pos.z) : -5.0f;
    float camWaveH = evalWaveHeightCpu(cam.pos.x, cam.pos.z, (float)time, tideNow - camBed);
    float camSurf = tideNow + camWaveH;
    float channel=tideNow;
    if(riverIndexCount && swashInitMode==SwashInitMode::Beach){
        const auto r=world->rivers()->water(cam.pos.x,cam.pos.z,camBed,tideNow);
        if(r.depthM>0){
            channel=float(r.stageM);
            camSurf=std::max(camSurf,channel);
        }
    }
    if(passMode == 0){
        if(cam.pos.y < camSurf - 0.003f) camUnderFlag = 1.0f;
        lastCamUnder = camUnderFlag > 0.5f;
        lastCamDepth = std::max(0.0f, camSurf - cam.pos.y);
    }
    set4(d, U_P6, cameraNear, channel, (float)P.get("debug.view", 0.0), camUnderFlag);
    set4(d, U_P7, P.getf("shadow.bias", 0.000004f), 1.0f/SH,
         fbSunPages ? 56.f/SunClipmaps::resolution(int(P.get("shadow.size",2048))) : 0.f,
         (float)P.get("swash.foam.population", 1.0));
    refreshOptics();
    set4(d,U_P8,float(particleCount),incident[0],incident[1],incident[2]);
    for(int i=0;i<radiometry::Sunlight::count;++i){
        const auto& w=spectrum.bands[i];
        set4(d,U_SPECTRUM+i,w[0],w[1],w[2],0);
    }
    if(undergrowth.litterView() && P.get("foliage.enabled",1)>.5)
        d.f[U_SPECTRUM+1][3]=P.getf("foliage.groundCover",1)*std::min(P.getf("foliage.density",1),1.f);
    // Two unused W components of the spectral weights. Saltation uses
    // air-side friction velocity, independent of the water-side wave UBO.
    d.f[U_SPECTRUM+4][3]=std::sqrt(std::max(1.e-6f,P.getf("swash.wind.drag",0.0012f)))*d.f[U_P1][3];
    d.f[U_SPECTRUM+5][3]=P.getf("particles.dustDensity",1.f);
    auto waterBand=[&](int slot,const radiometry::RGB& rgb,double index){
        set4(d,slot,rgb[0],rgb[1],rgb[2],index);
    };
    waterBand(U_WATER_BEAM,waterLight.beam,waterLight.index[0]);
    waterBand(U_WATER_DIFFUSE,waterLight.diffuse,waterLight.index[1]);
    waterBand(U_WATER_RETURN,waterLight.reflectance,waterLight.index[2]);
    // Scene p9.w carries spray salinity. Post and compute overwrite p9 in their own copies.
    set4(d, U_P9, strike.x, strike.z, mirrorHeight, P.getf("ocean.salinity", 35.0f));
    float wa = (float)P.get("wind.angle", 0.0);
    set4(d, U_P10, playerFeet.x, playerFeet.y, playerFeet.z, playerSpeed);
    set4(d, U_P11, playerVel.x, playerVel.y, playerVel.z, playerFootImpulse);
    set4(d, U_P12, std::sin(wa), std::cos(wa), (float)P.get("shore.canonical", 1.0), (float)P.get("core.gravity", 9.81));
    // Render quality / volumetric cloud slab / post-processing controls (w5).
    int quality = resolvedQuality();
    double cloudSteps = P.get("sky.cloud.steps", 0.0);
    if(cloudSteps < 1.0) cloudSteps = (quality <= 0) ? 14.0 : (quality == 1 ? 24.0 : 34.0);
    double shadowSteps = P.get("sky.cloud.shadowSteps", 0.0);
    if(shadowSteps < 1.0) shadowSteps = (quality <= 0) ? 2.0 : (quality == 1 ? 3.0 : 4.0);
    set4(d, U_P13, (float)quality, (float)cloudSteps, (float)P.get("sky.cloud.scale", 1.0), (float)shadowSteps);
    set4(d, U_P14, (float)P.get("post.flare", 0.40), (float)P.get("post.godrays", 0.35),
            (float)P.get("post.bloomThreshold", 0.95), (float)P.get("post.bloomKnee", 0.45));
    set4(d, U_P15, (float)P.get("sky.cloud.base", 1250.0), (float)P.get("sky.cloud.top", 2900.0),
            (float)P.get("sky.cloud.windX", 5.0), (float)P.get("sky.cloud.windZ", 1.8));
    set4(d, U_P16, (float)P.get("sky.cloud.density", 0.010), (float)P.get("sky.cloud.phase", 0.68),
            (float)P.get("post.saturation", 1.04), (float)P.get("sky.cloud.ambient", 0.85));
    set4(d, U_P17, (float)VW / W, (float)P.get("surface.energy", 1), (float)P.get("debug.surface", 0),
            (float)P.get("render.sharpness", 0.35));
    if(weatherCoupled()){
        const auto& out=air.now;
        const auto& c=P.get("weather.volume",1)>0 ? out.sky : out.optics;
        // Marine extinction is almost grey across the visible bands.
        // Limit slant length near the horizon for a spherical planet.
        const double cosine=std::max(0.f,d.f[U_SUNDIR][1]);
        const double mass=1./std::sqrt(cosine*cosine+2.*Atmosphere::dz/6371000.);
        const float throughSalt=float(std::exp(-out.aerosolOpticalDepth*mass));
        for(int channel=1;channel<4;++channel) d.f[U_P8][channel]*=throughSalt;
        d.f[U_SPECTRUM][3]=float(out.aerosolExtinction);
        d.f[U_SPECTRUM+2][3]=float(requestedLightSweeps());
        d.f[U_SPECTRUM+3][3]=float(dropletRadiusM()*1.e6);
        d.f[U_SPECTRUM+9][3]=air.region() ? 1.f : 0.f;
        d.f[U_P3][3]=float(c.cloudFraction);
        if(c.cloudTopM>c.cloudBaseM){
            set4(d,U_P15,c.cloudBaseM,c.cloudTopM,out.cloudX,out.cloudZ);
            d.f[U_P16][0]=float(std::clamp(out.extinction,0.001,0.2));
        }
        const double scale=P.get("weather.timeScale",1);
        set4(d,U_WEATHER,P.getf("weather.volume",1),float(air.elapsed()),float(out.extinction),
             float(airClock*(scale>0 ? scale : 1)));
    }
    // Slot 59 carries the omitted short-wave variance, reflection weight and precipitation.
    precipitationCount = !lastCamUnder && d.f[U_P6][2] == 0.0f ? uint32_t(24000 * precip.intensity) : 0;
    set4(d, U_P18, shortWaveVariance, (float)P.get("refl.enabled", 1.0), precip.intensity, precip.snowFraction);
    set4(d,U_P19,P.getf("foliage.windResponse",1.0f),shadows.pitch,SunClipmaps::depth,
         std::tan(radians(P.getf("shadow.sunRadius",0.2665f))));
    for(int k=1;k<SunClipmaps::count;++k){
        const auto& t=shadows.tiles[k];
        set4(d,U_SHADOW_TILES+k-1,t.offsetX,t.offsetY,t.scale,t.texel);
    }
    // reflection camera VP rows (mirrored view-projection) for wave-plane projective lookup
    setRows(d, U_REFLVP0, clipRefl);
    // shared WaveUB (23 float4 = 368 B) embedded in FrameUB tail slots 36..58
    for(int i=0;i<23;i++) for(int c=0;c<4;c++) d.f[U_WAVE+i][c] = waveData.f[i][c];
}

int Renderer::resolvedQuality() const {
    int q = (int)std::lround(Params::I().get("render.quality", 1.0));
    return std::max(0, std::min(2, q));
}

static double profileMs(){
    using namespace std::chrono;
    return duration<double,std::milli>(steady_clock::now().time_since_epoch()).count();
}

void Renderer::beginProfile(){
    breakdown=tsValid && Params::I().get("perf.breakdown",0)>0.5;
    if(breakdown){
        cpu={};
        cpu.start=profileMs();
    }
}

void Renderer::tsWrite(VkCommandBuffer cmd, uint32_t idx){
    if(!tsValid || !tsPool) return;
    vkCmdWriteTimestamp(cmd, VK_PIPELINE_STAGE_BOTTOM_OF_PIPE_BIT, tsPool, idx);
}

void Renderer::tsReadback(){
    if(!tsValid || !tsPool) return;
    uint64_t q[StampCount]{};
    VkResult r = vkGetQueryPoolResults(gpu->device, tsPool, 0, breakdown?uint32_t(StampCount):7u, sizeof(q), q, sizeof(uint64_t), VK_QUERY_RESULT_64_BIT);
    if(r != VK_SUCCESS) return;
    auto dt = [&](int a, int b)->double {
        uint64_t mask=UINT64_MAX>>(64-tsBits);
        return double((q[b]-q[a])&mask)*double(tsPeriodNs)*1e-6;
    };
    lastPassMs[0] = dt(0, 1);
    lastPassMs[1] = dt(1, 2);
    lastPassMs[2] = dt(2, 3);
    lastPassMs[3] = dt(3, 4);
    lastPassMs[4] = dt(4, 5);
    lastPassMs[5] = dt(5, 6);
    lastPassMs[6] = dt(0, 6);
    lastGpuMs = lastPassMs[6];
    bool logIt = Params::I().get("perf.log", 1.0) > 0.5 && (headless || (++perfFrameCounter % 120 == 0));
    if(logIt){
        if(breakdown){
            fprintf(stderr,"[viewport] width=%d height=%d target=%.1f\n",VW,VH,adaptive.fps);
            if(undergrowth.count())
                fprintf(stderr,"[cover] resident=%zu visible=%u triangles=%u\n",
                        undergrowth.count(),undergrowth.visible,undergrowth.triangles);
            if(forest.sites.size())
                fprintf(stderr,"[forest] total=%zu living=%u visible=%u,%u,%u,%u triangles=%u\n",
                        forest.sites.size(),forest.sites.active(),forest.counts[0],forest.counts[1],
                        forest.counts[2],forest.counts[3],forest.triangles);
            fprintf(stderr,"[profile] clipmaps=%.3f pages=%.3f mirror_geo=%.3f mirror_sky=%.3f prepass=%.3f ground=%.3f rocks_actors=%.3f foliage=%.3f water=%.3f sky_clouds=%.3f particles=%.3f scene_post=%.3f output=%.3f\n",
                dt(2,Clipmaps),dt(Clipmaps,Pages),dt(MirrorLayer,ReflectedGeometry),
                dt(Pages,MirrorLayer)+dt(ReflectedGeometry,3),
                dt(MainLayer,WaterDepth),dt(WaterDepth,Ground),dt(Ground,Rocks),dt(Rocks,Canopy),dt(Canopy,Water),
                dt(3,MainLayer)+dt(Water,Sky),dt(Sky,4),dt(5,ScenePost),dt(ScenePost,6));
            fprintf(stderr,"[cpu] preparation=%.3f foliage=%.3f acquire=%.3f record=%.3f wait=%.3f\n",
                cpu.prepare,cpu.vegetation,cpu.acquire,cpu.record,cpu.wait);
        }
        fprintf(stderr, "[perf] gpu_total=%.2f ms swash=%.2f sky=%.2f refl=%.2f main=%.2f bloom=%.2f post=%.2f quality=%d wave_steps=%d signal_mps=%.3f\n",
                lastPassMs[6], lastPassMs[0], lastPassMs[1], lastPassMs[2], lastPassMs[3],
                lastPassMs[4], lastPassMs[5], resolvedQuality(), waveStep.substeps, waveStep.measured);
        fprintf(stderr,"[detail] grid_triangles=%u/%u tiles=%u,%u,%u canopy_groups=%u,%u plants_updated=%u deferred=%u shadow_tiles=%u shadow_pitch_mm=%.3f shadow_pages=%d page_updates=%d fallback_pitch_mm=%.3f\n",
                detailStats.gridTriangles,detailStats.fullTriangles,detailStats.lod[0],detailStats.lod[1],
                detailStats.lod[2],detailStats.leafGroups[0],detailStats.leafGroups[1],
                foliage.advancedPlants,foliage.deferredPlants,shadowMask,
                1000*(sunPages.resident?sunPages.table.params[3]:shadows.pitch),
                sunPages.resident,sunPages.count,1000*shadows.pitch);
    }
}

void Renderer::updateUboBuffers(const CameraState& cam, double time, float dt){
    auto& g = *gpu;
    refreshWaveField();
    writeWaveUbo();
    // Reuse the ten-band solar integration and live wave parameters across passes.
    UboData frame;
    setCommon(frame, cam, time, dt, 0, VW, VH, V3{});
    const auto& p=Params::I();
    int bounce=int(std::lround(p.get("render.indirect",3)));
    if (bounce==3) bounce=int(frame.f[U_P13][0]);
    if (frame.f[U_P6][2]>.5f || frame.f[U_P6][3]>.5f || frame.f[U_P17][2]>.5f) bounce=0;
    frame.f[U_SPECTRUM+6][3]=float(bounce);
    hasClouds=frame.f[U_P3][3]>=0.002f;
    // Use the same published altitude and live cloud base as develop().
    belowCloudBase=frame.f[U_CAMPOS][1]<=frame.f[U_P15][0];
    proceduralSky=frame.f[U_WEATHER][0]==0.f;
    localSky=!proceduralSky && frame.f[U_SPECTRUM+9][3]==0.f;
    setRows(frame, U_CLIP0, clipMain);
    g.writeBuffer(uboMain, &frame, sizeof(frame));
    g.writeBuffer(uboSim, &frame, sizeof(frame));
    UboData d = frame;
    set4(d, U_P0, (float)RW, (float)RH, 1.0f/RW, 1.0f/RH);
    d.f[U_CAMPOS][1] = 2*mirrorHeight - cam.pos.y;
    d.f[U_P1][2] = mirrorHeight;
    d.f[U_CAMFWD][3] = d.f[U_P5][0] = 1.0f;
    d.f[U_P6][3] = 0;
    d.f[U_SPECTRUM+6][3] = 0;
    setRows(d, U_CLIP0, clipRefl);
    g.writeBuffer(uboReflect, &d, sizeof(d));
    int casters=(p.get("foliage.enabled",1)>0.5 ? 1:0) | (p.get("shadow.terrain",1)>0.5 ? 2:0)
                | (p.get("shadow.strength",1)>0 && lightDir.y>0 ? 4:0);
    bool refresh=shadowDirty || casters!=shadowCasters;
    shadowCasters=casters;
    float hz=((casters&3)!=0 || !shelterIndices.empty() || !handMesh.indices.empty()) ? p.getf("shadow.rate",12):0;
    shadowDirty=shadows.update(time,hz,refresh) && (refresh || (casters&4));
    if(fbSunPages){
        if(casters&4){
            const auto* vf=frame.f[U_CAMFWD];
            const V3 focus{cam.pos.x,world->heightAt(cam.pos.x,cam.pos.z),cam.pos.z};
            sunPages.update(shadows,cam.pos,{vf[0],vf[1],vf[2]},focus,
                frame.f[U_CAMRIGHT][3],frame.f[U_CAMUP][3],int(p.get("shadow.size",2048)),
                int(std::lround(p.get("shadow.pages",4))),time,hz,refresh);
        }else sunPages.clear();
        g.writeBuffer(sunPageTable,&sunPages.table,sizeof(SunPages::Table));
    }
    if(shadowDirty || sunPages.count){
        d = frame;
        d.f[U_CAMFWD][3] = d.f[U_P5][0] = 2.0f;
        d.f[U_P6][3] = 0;
        set4(d,U_P0,SH/2,SH/2,2.f/SH,2.f/SH);
        for(int k=0;k<SunClipmaps::count;++k) if(shadows.tiles[k].dirty){
            setRows(d,U_CLIP0,shadows.tiles[k].clip);
            g.writeBuffer(uboShadow[k],&d,sizeof(d));
        }
        if(sunPages.count){
            constexpr float side=SunPages::page;
            set4(d,U_P0,side,side,1.f/side,1.f/side);
            for(int i=0;i<sunPages.count;++i){
                setRows(d,U_CLIP0,sunPages.draws[i].clip);
                g.writeBuffer(uboShadow[SunClipmaps::count+i],&d,sizeof(d));
            }
        }
    }
    d = frame;
    set4(d, U_P0, (float)W, (float)H, 1.0f/W, 1.0f/H);
    if(skyDirty){
        set4(d, U_P9, (float)SKY_W, (float)SKY_H, 0, 0);
        g.writeBuffer(uboSky, &d, sizeof(d));
    }
    int filter = int(std::lround(Params::I().get("render.upscale",3)));
    if(filter==3) filter = d.f[U_P13][0] < 0.5f ? 1 : 2;
    // Select the cubic phases from the actual extents once per frame.
    // The post uniform uses 2 for general cubic, 3 for 2x and 4 for 4x.
    if(filter>1){
        if(VW*2==W && VH*2==H) filter=3;
        else if(VW*4==W && VH*4==H) filter=4;
        else filter=2;
    }
    set4(d, U_P9, float(VW), float(VH), float(filter), cameraFar);
    stagedBounce=bounce==1 && BW>=8 && BH>=8;
    d.f[U_SPECTRUM+7][3]=stagedBounce ? float(BW) : 0.0f;
    d.f[U_SPECTRUM+8][3]=stagedBounce ? float(BH) : 0.0f;
    g.writeBuffer(uboPost, &d, sizeof(d));
    set4(d, U_P9, (float)BW, (float)BH, 0, 0);
    g.writeBuffer(uboBloomPre, &d, sizeof(d));
    g.writeBuffer(uboBloomH, &d, sizeof(d));
    g.writeBuffer(uboBloomV, &d, sizeof(d));
}

// ---------------------------------------------------------------- compute commands
void Renderer::cmdGenerateSky(VkCommandBuffer cmd){
    auto& g = *gpu;
    g.transition(cmd, skyLut, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT | VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_SHADER_WRITE_BIT|VK_ACCESS_TRANSFER_WRITE_BIT);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSkyGen);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, skyGenPipeLayout, 0, 1, &dsetSky, 0, nullptr);
    vkCmdDispatch(cmd, SKY_W/8, SKY_H/8, 1);
    VkMemoryBarrier mb{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
    mb.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb.dstAccessMask = VK_ACCESS_SHADER_READ_BIT;
    vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_VERTEX_SHADER_BIT, 0, 1, &mb, 0, nullptr, 0, nullptr);
    g.transition(cmd, skyLut, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
}
void Renderer::cmdParticles(VkCommandBuffer cmd, bool compute, double time, float dt){
    if(compute){
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSim);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, simPipeLayout, 0, 1, &dsetSim, 0, nullptr);
        vkCmdDispatch(cmd, (particleCount + 255)/256, 1, 1);
        VkBufferMemoryBarrier bb{ VK_STRUCTURE_TYPE_BUFFER_MEMORY_BARRIER };
        bb.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; bb.dstAccessMask = VK_ACCESS_SHADER_READ_BIT;
        bb.srcQueueFamilyIndex = VK_QUEUE_FAMILY_IGNORED; bb.dstQueueFamilyIndex = VK_QUEUE_FAMILY_IGNORED;
        bb.buffer = particlesBuf.handle; bb.offset = 0; bb.size = VK_WHOLE_SIZE;
        vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_VERTEX_SHADER_BIT, 0, 0, nullptr, 1, &bb, 0, nullptr);
    }
}

void Renderer::setPlayerInteraction(V3 feetPos, V3 velocity, float footImpulse){
    playerFeet = feetPos;
    playerVel = velocity;
    playerSpeed = std::sqrt(velocity.x*velocity.x + velocity.z*velocity.z);
    playerFootImpulse = footImpulse;
}

bool Renderer::stampFootprint(float worldX, float worldZ, float yawRad, float strength, float wetness){
    if(!gpu || footprintCpu.empty()) return false;
    const float X0 = -80.0f, Z0 = -24.0f, SIZE = 160.0f, RES = FOOTPRINT_RES;
    float fx = (worldX - X0) / SIZE * RES;
    float fz = (worldZ - Z0) / SIZE * RES;
    // boot sole ellipse: half-length 0.16 m along walking direction, half-width 0.075 m
    float texPerM = RES / SIZE;
    float hl = 0.16f * texPerM, hw = 0.075f * texPerM;
    int cx = (int)std::floor(fx), cz = (int)std::floor(fz);
    int rad = (int)std::ceil(std::max(hl, hw) * 1.4f) + 2;
    int x0 = std::max(0, cx - rad), x1 = std::min((int)RES - 1, cx + rad);
    int z0 = std::max(0, cz - rad), z1 = std::min((int)RES - 1, cz + rad);
    if(x0 > x1 || z0 > z1) return false;
    // walking direction: forward = (sin yaw, -cos yaw) in world xz
    float cs = std::sin(yawRad), sn = -std::cos(yawRad);
    uint8_t* dst = footprintCpu.data();
    bool any = false;
    for(int z = z0; z <= z1; ++z){
        for(int x = x0; x <= x1; ++x){
            float dx = (float)x + 0.5f - fx, dz = (float)z + 0.5f - fz;
            float along = dx * cs + dz * sn;
            float across = -dx * sn + dz * cs;
            float r = std::sqrt((along / hl) * (along / hl) + (across / hw) * (across / hw));
            if(r >= 1.75f) continue;
            float dep = 1.0f - smoothstep(0.45f, 1.15f, r);
            float rim = std::exp(-((r - 1.20f) / 0.26f) * ((r - 1.20f) / 0.26f));
            float comp = (1.0f - smoothstep(0.65f, 1.35f, r)) * strength;
            uint8_t* px = dst + ((size_t)z * FOOTPRINT_RES + (size_t)x) * 4u;
            px[0] = (uint8_t)std::max<int>(px[0], (int)std::lround(clampf(dep * strength, 0.0f, 1.0f) * 255.0f));
            px[1] = (uint8_t)std::max<int>(px[1], (int)std::lround(clampf(comp, 0.0f, 1.0f) * 255.0f));
            px[2] = (uint8_t)std::max<int>(px[2], (int)std::lround(clampf(wetness * strength, 0.0f, 1.0f) * 255.0f));
            px[3] = (uint8_t)std::max<int>(px[3], (int)std::lround(clampf(rim * strength, 0.0f, 1.0f) * 255.0f));
            any = true;
        }
    }
    if(!any) return false;
    ++footprintStamps;
    // Stamps may arrive while the previous frame is still reading the staging buffer.
    footprintDirty.x0 = std::min(footprintDirty.x0, x0);
    footprintDirty.z0 = std::min(footprintDirty.z0, z0);
    footprintDirty.x1 = std::max(footprintDirty.x1, x1);
    footprintDirty.z1 = std::max(footprintDirty.z1, z1);
    return true;
}

void Renderer::cmdUploadFootprints(VkCommandBuffer cmd){
    const auto& r = footprintDirty;
    if(r.x1 < r.x0) return;
    auto& g = *gpu;
    int w = r.x1 - r.x0 + 1, h = r.z1 - r.z0 + 1;
    size_t rowBytes = (size_t)w * 4;
    size_t bytes = rowBytes * h;

    // presentFrame has waited for the previous frame fence; headless submits are synchronous.
    // A single step fits in 484 bytes. Grow only for a wider batch of stamps.
    if(!footprintStaging.mapped || bytes > footprintStaging.size){
        g.destroyBuffer(footprintStaging);
        footprintStaging = g.createBuffer(std::max<size_t>(4096, bytes), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        if(!footprintStaging.mapped) return;
    }
    auto* dst = static_cast<uint8_t*>(footprintStaging.mapped);
    for(int row = 0; row < h; ++row){
        size_t offset = ((size_t)(r.z0 + row) * FOOTPRINT_RES + r.x0) * 4;
        memcpy(dst + row * rowBytes, footprintCpu.data() + offset, rowBytes);
    }
    vmaFlushAllocation(g.allocator, footprintStaging.alloc, 0, bytes);

    constexpr VkPipelineStageFlags readers = VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT |
        VK_PIPELINE_STAGE_VERTEX_SHADER_BIT | VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT;
    g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                 readers, VK_PIPELINE_STAGE_TRANSFER_BIT,
                 VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
    VkBufferImageCopy c{};
    c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
    c.imageOffset = {r.x0, r.z0, 0};
    c.imageExtent = {(uint32_t)w, (uint32_t)h, 1};
    vkCmdCopyBufferToImage(cmd, footprintStaging.handle, footprintImg.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
    g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                 VK_PIPELINE_STAGE_TRANSFER_BIT, readers,
                 VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    footprintDirty = {};
}

void Renderer::simParticles(const CameraState& cam, double time, float dt){
    auto& g = *gpu;
    // Warmup emission uses the same camera-centred simulation window
    // as live frames, including presets and custom shoreline views.
    buildClipMatrices(cam);
    UboData d;
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    set4(d, U_P8, (float)particleCount, 0, 0, 0);
    g.writeBuffer(uboSim, &d, sizeof(d));
    VkCommandBuffer cmd = g.beginCmd();
    // descriptor binding points to uboSim; pipeline layout sim
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSim);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, simPipeLayout, 0, 1, &dsetSim, 0, nullptr);
    vkCmdDispatch(cmd, (particleCount + 255)/256, 1, 1);
    g.submitCmd(cmd, true);
}

void Renderer::regenerateSky(){
    skyDirty = true;
}

// ---------------------------------------------------------------- frame rendering
void Renderer::cmdBloom(VkCommandBuffer cmd){
    auto& g = *gpu;
    auto memBar=[&](VkPipelineStageFlags src, VkPipelineStageFlags dst, VkAccessFlags sa, VkAccessFlags da){
        VkMemoryBarrier mb{ VK_STRUCTURE_TYPE_MEMORY_BARRIER }; mb.srcAccessMask=sa; mb.dstAccessMask=da;
        vkCmdPipelineBarrier(cmd, src, dst, 0, 1, &mb, 0, nullptr, 0, nullptr);
    };
    // bloom pre: hdr -> bloomA
    g.transition(cmd, bloomA, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_WRITE_BIT);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeBloomPre);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, bloomPipeLayout, 0, 1, &dsetBloomPre, 0, nullptr);
    vkCmdDispatch(cmd, (BW+7)/8, (BH+7)/8, 1);
    memBar(VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT|VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT);
    // H blur: bloomA -> bloomB
    g.transition(cmd, bloomA, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, bloomB, VK_IMAGE_LAYOUT_GENERAL,
        VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT|VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT,
        VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
        VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT|VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT,VK_ACCESS_SHADER_WRITE_BIT);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeBloomH);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, bloomPipeLayout, 0, 1, &dsetBloomH, 0, nullptr);
    vkCmdDispatch(cmd, (BW+7)/8, (BH+7)/8, 1);
    memBar(VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT);
    // V blur: bloomB -> bloomA
    g.transition(cmd, bloomB, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, bloomA, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_WRITE_BIT);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeBloomV);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, bloomPipeLayout, 0, 1, &dsetBloomV, 0, nullptr);
    vkCmdDispatch(cmd, (BW+7)/8, (BH+7)/8, 1);
    memBar(VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, bloomA, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
}

void Renderer::drawPost(VkCommandBuffer cmd, VkRenderPass pass, VkFramebuffer fb, VkExtent2D extent,
                        VkPipeline pipe, VkDescriptorSet set, bool srgb){
    VkClearValue cv{}; cv.color = {{0,0,0,1}};
    VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
    bi.renderPass=pass; bi.framebuffer=fb; bi.renderArea={{0,0},extent};
    bi.clearValueCount=1; bi.pClearValues=&cv;
    vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
    VkViewport vp{0,0,float(extent.width),float(extent.height),0,1};
    VkRect2D sc{{0,0},extent};
    vkCmdSetViewport(cmd,0,1,&vp);
    vkCmdSetScissor(cmd,0,1,&sc);
    const uint32_t display[2] = {uint32_t(srgb), uint32_t(!headless)};
    vkCmdPushConstants(cmd,postPipeLayout,VK_SHADER_STAGE_FRAGMENT_BIT,0,sizeof(display),display);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipe);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, postPipeLayout, 0, 1, &set, 0, nullptr);
    vkCmdDraw(cmd, 3, 1, 0, 0);
    vkCmdEndRenderPass(cmd);
}

void Renderer::cmdPostScene(VkCommandBuffer cmd){
    if(!stagedPost) return;
    auto pipe = belowCloudBase && pipeBelowScene ? pipeBelowScene : pipePostScene;
    drawPost(cmd,postSceneRP,fbPostScene,{uint32_t(VW),uint32_t(VH)},pipe,dsetPost);
    postScene.layout=VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
}

void Renderer::cmdPostLdr(VkCommandBuffer cmd){
    auto pipe = belowCloudBase && pipeBelowPost ? pipeBelowPost : pipePost;
    drawPost(cmd,ldrRP,fbLdr,{uint32_t(W),uint32_t(H)},stagedPost ? pipeResolve : pipe,
             stagedPost ? dsetResolve : dsetPost);
    ldrImg.layout = VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL;
}

void Renderer::cmdPostSwap(VkCommandBuffer cmd, uint32_t imageIndex){
    auto pipe = belowCloudBase && pipeBelowSwap ? pipeBelowSwap : pipeSwapPost;
    drawPost(cmd,swapRP,swapFbs[imageIndex],swapExtent,stagedPost ? pipeSwapResolve : pipe,
             stagedPost ? dsetResolve : dsetPost,swapFormatSrgb);
}

SurfWater Renderer::surfWaterAt(float x, float z) const {
    constexpr int nx = SHORE_NX/32, nz = SHORE_NZ/32;
    constexpr float tileSide = 32*SHORE_CELL;
    float u = (x-SHORE_X0)/tileSide, v = (z-SHORE_Z0)/tileSide;
    if (!(u>=0 && v>=0 && u<nx && v<nz)) return {};
    float confidence=surfWaterEdgeWeight(std::min({u, v, nx-u, nz-v}));
    bool cpu=coastBackend==0 && coast && coast->sim.grid;
    if(!cpu && !(coastBackend==1 && swTileWater.size()==nx*nz)) return {};
    SurfWaterSum sum;
    u = std::max(0.0f,u-0.5f); v = std::max(0.0f,v-0.5f);
    int i = int(u), j = int(v);
    for (int a=0;a<=1;++a) for (int b=0;b<=1;++b) {
        int x0=std::min(i+a,nx-1), z0=std::min(j+b,nz-1);
        float weight=(a ? u-i : 1-(u-i))*(b ? v-j : 1-(v-j));
        if(!weight) continue;
        if(!cpu){
            sum.add(swTileWater[z0*nx+x0],weight);
            continue;
        }
        // Use the same 8 m tile origins and interpolation as the Vulkan
        // reduction. Moving the CPU footprint with the listener overweights
        // a small, concentrated source at a four-tile junction by up to 4x.
        const auto& sim = coast->sim;
        const auto& grid = *sim.grid;
        SurfWaterSum tile;
        for(int iz=z0*sim.ny/nz;iz<(z0+1)*sim.ny/nz;++iz)
        for(int ix=x0*sim.nx/nx;ix<(x0+1)*sim.nx/nx;++ix){
            size_t k=size_t(iz)*sim.nx+ix;
            ++tile.cells;
            if (grid.h[k]<=0.01) continue;
            ++tile.wet;
            tile.surface += grid.Ns[k]; tile.submerged += grid.Nb[k];
            tile.gas += grid.Gb[k]; tile.tke += sim.tke[k]; tile.depth += grid.h[k];
        }
        sum.add(tile,weight);
    }
    return sum.mean(confidence);
}

// Three 10 KiB planes at 20 Hz, consumed after the existing frame fence.
void Renderer::recordCoastTiles(VkCommandBuffer cmd, double time, float dt) {
    (void)time;
    if(!gpu || coastBackend != 1 || !pipeCoastTiles || !dsetTiles || !swashTilesImg.image) return;
    if(!swTileReadBuf[0].mapped) return;
    swTileAccum += (double)dt;
    if(swTileAccum < 0.05) return;
    swTileAccum = std::fmod(swTileAccum,0.05);
    auto& g = *gpu;
    g.transition(cmd, swashTex[swashCur], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                 VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                 VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, shoreTex[swashCur], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                 VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                 VK_ACCESS_SHADER_WRITE_BIT | VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_READ_BIT);
    for(auto* image : {&foamTex[swashCur],&foamAuxTex[swashCur],&bedTex[swashCur]})
        g.transition(cmd,*image,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_WRITE_BIT|VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, swashTilesImg, VK_IMAGE_LAYOUT_GENERAL,
                 VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                 0, VK_ACCESS_SHADER_WRITE_BIT);
    g.transition(cmd, swashTilesShoreImg, VK_IMAGE_LAYOUT_GENERAL,
                 VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                 0, VK_ACCESS_SHADER_WRITE_BIT);
    writeImg(g, dsetTiles, 0, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetTiles, 1, swashTilesImg.view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
    writeImg(g, dsetTiles, 2, shoreTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetTiles, 3, swashTilesShoreImg.view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
    writeImg(g, dsetTiles, 4, foamTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetTiles, 5, foamAuxTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetTiles, 6, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeCoastTiles);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, tilePipeLayout, 0, 1, &dsetTiles, 0, nullptr);
    vkCmdDispatch(cmd, 32, 20, 1);
    g.transition(cmd, swashTilesImg, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
                 VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                 VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    g.transition(cmd, swashTilesShoreImg, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
                 VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                 VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    int slot = swTileWrite;
    swTileWrite = (swTileWrite + 1) % 3;
    VkBufferImageCopy c{};
    c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
    c.imageExtent = {64, 20, 1};
    vkCmdCopyImageToBuffer(cmd, swashTilesImg.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, swTileReadBuf[slot].handle, 1, &c);
    c.imageExtent = {32, 20, 1};
    vkCmdCopyImageToBuffer(cmd, swashTilesShoreImg.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, swTileShoreBuf[slot].handle, 1, &c);
    swTilePending = slot;
}

void Renderer::consumeCoastTiles() {
    if(swTilePending < 0) return;
    int slot = swTilePending;
    swTilePending = -1;
    if(!swTileReadBuf[slot].mapped) return;
    vmaInvalidateAllocation(gpu->allocator,swTileReadBuf[slot].alloc,0,VK_WHOLE_SIZE);
    const float* T = (const float*)swTileReadBuf[slot].mapped;
    auto flow = [T](int t) { return T + ((t/32)*64 + (t%32))*4; };
    double sumSpd = 0.0, sumF = 0.0, wet = 0.0;
    float maxSpd = 0.0f;
    bool bad = false;
    for(int t = 0; t < 32 * 20; t++){
        auto tile = flow(t);
        float sx = tile[0], sf = tile[1], ms = tile[2], wc = tile[3];
        if(!(sx == sx) || !(sf == sf) || !(ms == ms) || !(wc == wc)) { bad = true; continue; }
        if(wc < 0.0f) { bad = true; continue; }
        if(wc <= 0.0f) continue;
        sumSpd += sx; sumF += sf; wet += wc;
        if(ms > maxSpd) maxSpd = ms;
    }
    if(bad && coastBackend == 1){
        ++coastValidationFails;
        fprintf(stderr, "[coast] GPU snapshot validation failed (%llu); switching to CPU fallback\n", (unsigned long long)coastValidationFails);
        startCpuFallback("tile validation failed");
        return;
    }
    if(swTileShoreBuf[slot].mapped){
        vmaInvalidateAllocation(gpu->allocator,swTileShoreBuf[slot].alloc,0,VK_WHOLE_SIZE);
        const float* H = (const float*)swTileShoreBuf[slot].mapped;
        swTileWater.resize(32*20);
        swTileShoreData.assign(32 * 20 * 4, 0.0f);
        bool shBad = false;
        for(int t = 0; t < 32 * 20; t++){
            float sw = H[t*4+0], sd = H[t*4+1], sf = H[t*4+2], wc = flow(t)[3];
            auto b = flow(t)+32*4;
            swTileWater[t] = {1024,wc,b[0],b[1],b[2],b[3],H[t*4+3]};
            if(!(sw == sw) || !(sd == sd) || !(sf == sf) || !(wc == wc) || wc < 0.0f){ shBad = true; continue; }
            swTileShoreData[t*4+0] = sw / 1024.0f;   // mean shore wetness 0..1
            swTileShoreData[t*4+1] = sd / 1024.0f;   // mean bed dz [m]
            swTileShoreData[t*4+2] = sf / 1024.0f;   // wet+foam proxy
            swTileShoreData[t*4+3] = wc;
        }
        swTileShoreValid = !shBad;
    }
    if(wet > 0.0){
        swAudio.shoreFlow = (float)(sumSpd / wet);
        float foamMean = (float)(sumF / wet);
        swAudio.foam = clampf(foamMean * 28.0f + swAudio.shoreFlow * 0.10f, 0.0f, 1.0f);
        float spdBound = std::min(maxSpd, 3.0f);
        swAudio.waveEnergy = clampf(0.18f + 0.22f * std::min(swAudio.shoreFlow, 4.0f)
                                    + 0.20f * spdBound + 0.65f * swAudio.foam, 0.05f, 1.6f);
        swAudio.valid = true;
    }
}

void Renderer::cmdUploadUi(VkCommandBuffer cmd, int rows){
    if(rows <= 0 || !gpu) return;
    auto& g = *gpu;
    g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
    VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={(uint32_t)W,(uint32_t)rows,1};
    vkCmdCopyBufferToImage(cmd, uiStaging.handle, uiTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
    g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
}

void Renderer::computeBloomAndPost(VkCommandBuffer cmd, bool swapchainTarget){
    cmdBloom(cmd);
    tsWrite(cmd, 5);
    if(stagedBounce){
        drawPost(cmd,postSceneRP,fbBounce,{uint32_t(BW),uint32_t(BH)},pipeBounce,dsetPost);
        bloomB.layout=VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
    }
    cmdPostScene(cmd);
    mark(cmd,ScenePost);
    if(!swapchainTarget) cmdPostLdr(cmd);
    tsWrite(cmd, 6);
}

VkPipeline Renderer::skyPipeline(bool layer) const {
    VkPipeline choice=VK_NULL_HANDLE;
    if(proceduralSky) choice=layer ? pipeLayerProcedural : pipeSkyProcedural;
    else if(localSky) choice=layer ? pipeLayerLocal : pipeSkyLocal;
    return choice ? choice : (layer ? pipeSkyLayer : pipeSky);
}

bool Renderer::renderSkyLayer(VkCommandBuffer cmd,bool mirror){
    auto& image=mirror ? skyMirror : skyMain;
    if(!image.view || !hasClouds || (!mirror && lastCamUnder)) return false;
    VkDescriptorSet ds=mirror ? dsetReflect : dsetMain;
    VkRenderPassBeginInfo begin{VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO};
    begin.renderPass=postSceneRP;
    begin.framebuffer=mirror ? fbSkyMirror : fbSkyMain;
    begin.renderArea={{0,0},{image.w,image.h}};
    VkClearValue cv{};
    begin.clearValueCount=1;
    begin.pClearValues=&cv;
    vkCmdBeginRenderPass(cmd,&begin,VK_SUBPASS_CONTENTS_INLINE);
    VkViewport vp{0,0,float(image.w),float(image.h),0,1};
    vkCmdSetViewport(cmd,0,1,&vp);
    vkCmdSetScissor(cmd,0,1,&begin.renderArea);
    const auto sky=skyPipeline(true);
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,sky);
    vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,scenePipeLayout,0,1,&ds,0,nullptr);
    vkCmdDraw(cmd,3,1,0,0);
    vkCmdEndRenderPass(cmd);
    image.layout=VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
    return true;
}

void Renderer::cmdScene(VkCommandBuffer cmd, const CameraState& cam, double time, float dt, bool advanceParticles){
    uploadAtmosphere(cmd);
    cmdUploadFootprints(cmd); // Also cover paused frames and the CPU coast backend.
    if(skyDirty){ cmdGenerateSky(cmd); skyDirty = false; }
    if(advanceParticles) cmdParticles(cmd, true, time, dt);
    tsWrite(cmd, 2);

    const auto* tiles=shadows.tiles;
    constexpr int pageView=2+SunClipmaps::count;
    Frustum volumes[]={Frustum(clipMain),Frustum(clipRefl),Frustum(tiles[0].clip),
                             Frustum(tiles[1].clip),Frustum(tiles[2].clip),Frustum(tiles[3].clip),Frustum(tiles[0].clip)};
    const auto& params=Params::I();
    const bool cull=params.get("render.culling",1)>0.5;
    const float bedMargin=std::max(0.0f,params.getf("shore.maxDz",0.06f)-0.06f);
    const float waveScale=std::max(1.0f,params.getf("ocean.swell",1))*
                          std::max(1.0f,params.getf("wind.speed",4.5f)/10);
    auto drawVisible = [&](std::vector<Batch>& batches, int pass=0, bool prepass=false){
        bool grid=&batches!=&rockBatches, ocean=&batches==&oceanBatches;
        float sensitivity=grid ? params.getf(ocean?"ocean.lod":"terrain.detail",1) : 1;
        if(ocean) sensitivity*=waveScale;
        if(pass==1) sensitivity*=float(RH)/std::max(1,VH);
        uint32_t first=0, count=0;
        for(auto& b : batches){
            const float y=ocean ? seaLevel : b.y;
            // Include moving fronts and terrain deformation, even when the
            // centres lie outside the view. The ocean keeps a wider vertical
            // range to accommodate a storm or a transient column of water.
            const float dy=ocean ? std::max(32.0f,8*waveScale) : b.halfY+(grid?bedMargin:rockMargin);
            if(cull && !volumes[pass].box({b.x,y,b.z},{b.halfX,dy,b.halfZ})) continue;
            uint32_t next=b.first, n=b.count;
            // A page resolves millimetres, so never consult coarser
            // clipmap LOD histories or abridge the receiver geometry.
            if(grid && pass!=pageView){
                const float radius=std::sqrt(b.halfX*b.halfX+b.halfY*b.halfY+b.halfZ*b.halfZ);
                auto feature=pass>=2
                    ? detail::Sample{1/tiles[pass-2].texel,0.5f,!detailView.enabled}
                    : detailView.sample({b.x,pass ? 2*mirrorHeight-y : y,b.z},radius);
                int& level=b.level[pass];
                level=feature.meshLevel(b.error[0]*sensitivity,b.error[1]*sensitivity,level);
                // Match the base triangles used by the visibility rays.
                if(!pass && !ocean && rays.active && std::abs(b.x-cam.pos.x)<=14+b.halfX &&
                   std::abs(b.z-cam.pos.z)<=14+b.halfZ) level=0;
                if(level && !b.reducedSize[level-1]) level=0;
                if(level){
                    next=b.reduced[level-1];
                    n=b.reducedSize[level-1];
                }
                if(!pass && !prepass){
                    detailStats.gridTriangles+=n/3;
                    detailStats.fullTriangles+=b.count/3;
                    ++detailStats.lod[level];
                }
            }
            if(count && first+count!=next){
                vkCmdDrawIndexed(cmd,count,1,first,0,grid?0:1);
                count=0;
            }
            if(!count) first=next;
            count+=n;
        }
        // Instance one selects aggregate translation in the shared vertex
        // shader. Shelters, hands, gravel and clasts stay in world space.
        if(count) vkCmdDrawIndexed(cmd, count, 1, first, 0, grid?0:1);
    };
    forest.begin();
    const float forestRange=params.getf("foliage.forestRange",500);
    // Foliage draw ranges visible in the active camera and shadow regions.
    auto drawFoliagePass = [&](VkCommandBuffer c, int pass, VkPipeline pipe, VkDescriptorSet ds){
        const bool shadowPass=pass>=2;
        if(!foliageReady) return;
        vkCmdBindDescriptorSets(c, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &ds, 0, nullptr);
        ForestView::Pass view{cull,pass==1,forestRange,mirrorHeight};
        if(pass==1) view.pixelRatio=float(RH)/VH;
        if(shadowPass) view.shadowTexel=pass==pageView ? sunPages.table.params[3] : tiles[pass-2].texel;
        undergrowth.draw(c,volumes[pass],cull,pass==1,view.shadowTexel);
        if(forest.sites.size()) forest.draw(*gpu,c,detailView,volumes[pass],view);
        if(foliageIndexCount==0 || !pipe) return;
        vkCmdBindPipeline(c, VK_PIPELINE_BIND_POINT_GRAPHICS, pipe);
        VkDeviceSize offsets[2] = {0, foliageInstanceOffset};
        VkBuffer buffers[2] = {foliageVB.handle, foliageVB.handle};
        vkCmdBindVertexBuffers(c, 0, 2, buffers, offsets);
        vkCmdBindIndexBuffer(c, foliageIB.handle, 0, VK_INDEX_TYPE_UINT32);


        uint32_t first = 0, count = 0, instanceFirst[2]{}, instanceCount[2]{};
        auto drawTubes = [&](int k){
            if(instanceCount[k])
                vkCmdDrawIndexed(c, tubeIndexCount[k], instanceCount[k], tubeIndexFirst[k], 0, instanceFirst[k]);
            instanceCount[k] = 0;
        };
        for(auto& dr : foliageRanges){
            V3 center{dr.cx,dr.cy,dr.cz};
            dr.visible=!cull || volumes[pass].sphere(center,dr.radius);
            if(!dr.visible) continue;
            bool coarse=shadowPass && pass!=pageView && detailView.enabled && tiles[pass-2].texel>0.075f;
            if(!shadowPass){
                if(pass) center.y=2*mirrorHeight-center.y;
                auto feature=detailView.sample(center,dr.radius);
                if(pass) feature.pixelsPerMetre*=float(RH)/std::max(1,VH);
                dr.level[pass]=feature.meshLevel(0.05f,1e8f,dr.level[pass]);
                coarse=dr.level[pass]!=0;
                if(!pass) ++detailStats.leafGroups[coarse];
            }
            uint32_t next = coarse ? dr.coarseFirst : dr.first;
            if(count && first + count != next){
                vkCmdDrawIndexed(c, count, 1, first, 0, 0);
                count = 0;
            }
            if(!count) first = next;
            count += coarse ? dr.coarseCount : dr.count;
        }
        if(count) vkCmdDrawIndexed(c, count, 1, first, 0, 0);
        // Preserve a stable primitive order at stem/leaf junctions. If a
        // culled cell flushes the pending tubes before the leaf draw, ties
        // on the same depth sample can change the visible surface.
        for(int k=0;k<2;++k){
            for(const auto& dr:foliageRanges){
                if(!dr.visible || !dr.tubeCount[k]) continue;
                if(instanceFirst[k]+instanceCount[k]!=dr.tubeFirst[k]) drawTubes(k);
                if(!instanceCount[k]) instanceFirst[k]=dr.tubeFirst[k];
                instanceCount[k]+=dr.tubeCount[k];
            }
            drawTubes(k);
        }
        if(pickedActive){
            // Binding 1 already points at the ordinary-leaf instance.
            vkCmdBindVertexBuffers(c,0,1,&pickedVB.handle,offsets);
            vkCmdBindIndexBuffer(c,pickedIB.handle,0,VK_INDEX_TYPE_UINT32);
            vkCmdDrawIndexed(c,pickedIndexCount,1,0,0,0);
        }
    };
    // Cached tiles retain depth outside the dirty rectangles. Explicitly clear
    // each refreshed tile, including when casters are removed or the sun sets.
    auto prepareAtlas=[&](Img& image){
        if(image.layout==VK_IMAGE_LAYOUT_UNDEFINED)
            gpu->transition(cmd,image,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                            VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT,VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT,
                            0,VK_ACCESS_SHADER_READ_BIT,VK_IMAGE_ASPECT_DEPTH_BIT);
    };
    auto beginAtlas=[&](VkFramebuffer fb,uint32_t side){
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=shadowRP;
        bi.framebuffer=fb;
        bi.renderArea={{0,0},{side,side}};
        vkCmdBeginRenderPass(cmd,&bi,VK_SUBPASS_CONTENTS_INLINE);
    };
    auto drawShadowTile=[&](int k,int pass,int x,int y,uint32_t side){
        VkViewport vp{float(x),float(y),float(side),float(side),0,1};
        VkClearRect clear{{{x,y},{side,side}},0,1};
        VkClearAttachment depth{};
        depth.aspectMask=VK_IMAGE_ASPECT_DEPTH_BIT;
        depth.clearValue.depthStencil={1.0f,0};
        vkCmdClearAttachments(cmd,1,&depth,1,&clear);
        if(!(shadowCasters&4)) return;
        vkCmdSetViewport(cmd,0,1,&vp);
        vkCmdSetScissor(cmd,0,1,&clear.rect);
        vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,scenePipeLayout,0,1,&dsetShadow[k],0,nullptr);
        VkDeviceSize off=0;
        if(shadowCasters&2){
            vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,pipeTerrainDepth);
            vkCmdBindVertexBuffers(cmd,0,1,&terrainVB.handle,&off);
            vkCmdBindIndexBuffer(cmd,terrainIB.handle,0,VK_INDEX_TYPE_UINT32);
            drawVisible(terrainBatches,pass);
        }
        vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,pipeDepth);
        if(rockIndexCount){
            vkCmdBindVertexBuffers(cmd,0,1,&rockVB.handle,&off);
            vkCmdBindIndexBuffer(cmd,rockIB.handle,0,VK_INDEX_TYPE_UINT32);
            drawVisible(rockBatches,pass);
        }
        drawClasts(cmd);
        drawActors(cmd,true);
        if(shadowCasters&1) drawFoliagePass(cmd,pass,pipeFoliageDepth,dsetShadow[k]);
    };
    shadowMask=0;
    if(shadowDirty){
        prepareAtlas(shadowImg);
        beginAtlas(fbShadow,SH);
        for(int k=0;k<SunClipmaps::count;++k){
            if(!tiles[k].dirty) continue;
            shadowMask|=1u<<k;
            shadows.rendered(k,time);
            drawShadowTile(k,2+k,(k&1)*(SH/2),(k>>1)*(SH/2),SH/2);
        }
        vkCmdEndRenderPass(cmd);
        shadowImg.layout=VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        shadowDirty=false;
    }
    mark(cmd,Clipmaps);
    if(fbSunPages){
        // Setting the sun below the horizon can skip every scheduled page.
        // Even then the fragment descriptors must reference a readable image.
        prepareAtlas(sunPageAtlas);
        if(sunPages.count){
            beginAtlas(fbSunPages,SunPages::atlas);
            for(int i=0;i<sunPages.count;++i){
                const auto& page=sunPages.draws[i];
                volumes[pageView]=Frustum(page.clip);
                drawShadowTile(SunClipmaps::count+i,pageView,page.x,page.y,SunPages::page);
                sunPages.rendered(i);
            }
            vkCmdEndRenderPass(cmd);
            sunPageAtlas.layout=VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        }
    }
    mark(cmd,Pages);
    bool skyOnly = (int)Params::I().get("debug.view", 0.0) == 7;
    const bool inland = world->surfaceMode() && swashInitMode==SwashInitMode::Beach &&
                        minimumTerrain>seaLevel+10.f && params.get("debug.view",0)==0;
    const bool fixedTerrain = params.get("render.terrainVariants",1)>0.5 &&
                              params.get("debug.view",0)==0 && params.get("debug.surface",0)==0;
    const bool reflect=!skyOnly && (!inland || riverIndexCount) && params.get("refl.enabled",1)>0;
    const auto sky=skyPipeline(false);
    const bool layeredMirror=reflect && renderSkyLayer(cmd,true);
    mark(cmd,MirrorLayer);
    // ---- reflection pass (planar mirror): sky + terrain + rocks with mirrored clip matrix
    {
        VkClearValue cv[2]{};
        cv[0].color = {{0.05f,0.04f,0.05f,1.0f}}; cv[1].depthStencil = {1.0f, 0};
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=reflRP; bi.framebuffer=fbRefl; bi.renderArea={{0,0},{(uint32_t)RW,(uint32_t)RH}}; bi.clearValueCount=2; bi.pClearValues=cv;
        vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
        VkViewport vp{0,0,(float)RW,(float)RH,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
        VkRect2D sc{{0,0},{(uint32_t)RW,(uint32_t)RH}}; vkCmdSetScissor(cmd,0,1,&sc);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &dsetReflect, 0, nullptr);
        if(reflect){
            VkDeviceSize off=0;
            // terrain (sheet/water overlay is guarded off for passMode>0.5 in terrain.slang)
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, fixedTerrain ? pipeTerrainMirror : pipeTerrain);
            vkCmdBindVertexBuffers(cmd, 0, 1, &terrainVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, terrainIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(terrainBatches,1);
            // rocks
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
            if(rockIndexCount){
                vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
                vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
                drawVisible(rockBatches,1);
            }
            drawClasts(cmd);
            drawActors(cmd,false);
            if(params.get("foliage.enabled",1)>0.5) drawFoliagePass(cmd,1,pipeFoliage,dsetReflect);
            // Particles (spray/sand) are omitted from the half-res planar reflection pass: they
            // are sub-pixel at reflection resolution and cost 960k vertex invocations per frame;
            // sky, clouds, terrain and rocks still reflect.
            mark(cmd,ReflectedGeometry);
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, layeredMirror ? pipeSkyResolve : sky);
            vkCmdDraw(cmd, 3, 1, 0, 0);
        }else mark(cmd,ReflectedGeometry);
        vkCmdEndRenderPass(cmd);
        reflImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        reflDepth.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL;
    }
    tsWrite(cmd, 3);
    const bool layeredMain=renderSkyLayer(cmd,false);
    mark(cmd,MainLayer);
    // ---- main HDR pass
    {
        VkClearValue cv[2]{};
        cv[0].color = {{0.0f,0.0f,0.0f,1.0f}}; cv[1].depthStencil = {1.0f, 0};
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=mainRP; bi.framebuffer=fbMain; bi.renderArea={{0,0},{(uint32_t)VW,(uint32_t)VH}}; bi.clearValueCount=2; bi.pClearValues=cv;
        vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
        VkViewport vp{0,0,(float)VW,(float)VH,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
        VkRect2D sc{{0,0},{(uint32_t)VW,(uint32_t)VH}}; vkCmdSetScissor(cmd,0,1,&sc);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &dsetMain, 0, nullptr);
        if(!skyOnly){
            VkDeviceSize off=0;
            const auto drawWater=[&](bool cover){
                if(inland) return;
                vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,cover?pipeOceanCover:pipeOcean);
                vkCmdBindVertexBuffers(cmd,0,1,&oceanVB.handle,&off);
                vkCmdBindIndexBuffer(cmd,oceanIB.handle,0,VK_INDEX_TYPE_UINT32);
                drawVisible(oceanBatches,0,cover);
            };
            // Early depth rejection below opaque water. Use identical
            // projection, indexing and displacement in the colour pass.
            const bool mineralView=params.get("debug.surface",0)>=4.5 || params.get("debug.view",0)==29;
            if(pipeOceanCover && !mineralView && params.get("render.waterPrepass",1)>0.5 && params.get("debug.view",0)==0)
                drawWater(true);
            mark(cmd,WaterDepth);
            // terrain
            if(rays.active){
                vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,rays.pipeline);
                vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,rays.layout,1,1,&rays.set,0,nullptr);
            }else vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, fixedTerrain && !lastCamUnder ? pipeTerrainAir : pipeTerrain);
            vkCmdBindVertexBuffers(cmd, 0, 1, &terrainVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, terrainIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(terrainBatches);
            mark(cmd,Ground);
            // rocks
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
            if(rockIndexCount){
                vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
                vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
                drawVisible(rockBatches);
            }
            drawClasts(cmd);
            drawActors(cmd,false);
            // procedural cellular foliage (trunks, fronds, leaves, blades, needles)
            mark(cmd,Rocks);
            if(Params::I().get("foliage.enabled", 1.0) > 0.5) drawFoliagePass(cmd, 0, pipeFoliage, dsetMain);
            mark(cmd,Canopy);
            if(!mineralView){
                drawWater(false);
                drawRiver(cmd);
            }
        }else if(breakdown){
            for(auto s:{WaterDepth,Ground,Rocks,Canopy}) mark(cmd,s);
        }
        mark(cmd,Water);
        // Transparent particles need the background in the colour buffer.
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, layeredMain ? pipeSkyResolve : sky);
        vkCmdDraw(cmd, 3, 1, 0, 0);
        mark(cmd,Sky);
        if(!skyOnly){
            // particles
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeParticles);
            // Additional vertices are analytic precipitation, with no simulation
            // buffer traffic. Leave submerged and diagnostic views unobstructed.
            vkCmdDraw(cmd, 4, particleCount + precipitationCount, 0, 0);
        }
        vkCmdEndRenderPass(cmd);
        hdr.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        depthImg.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_READ_ONLY_OPTIMAL;
    }
    tsWrite(cmd, 4);
}

bool Renderer::renderFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    (void)uiPixels;
    if(!gpu) return false;
    auto& g = *gpu;
    if(allowFeedback && adaptive.fps>0 && !updateTargets(submittedMs)) return false;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0), time);
    beginProfile();
    consumeProbes();
    prepareDetail(cam);
    uploadActors();
    publishPores();
    advanceAtmosphere(advanceParticles ? dt : 0);
    double foliageStart=breakdown?profileMs():0;
    stepFoliage(time, dt);
    if(breakdown) cpu.vegetation=profileMs()-foliageStart;
    buildClipMatrices(cam);
    updateUboBuffers(cam, time, dt);
    prepareRayLighting(cam);
    if(breakdown) cpu.prepare=profileMs()-cpu.start;
    VkCommandBuffer cmd = g.beginCmd();
    if(tsValid){
        vkCmdResetQueryPool(cmd, tsPool, 0, StampCount);
        tsWrite(cmd, 0);
    }
    if(!advanceParticles) uploadCatchment(cmd);
    else {
        int nsub = swashSubstepsFor(dt);
        if(nsub<=0){ advanceFrameCatchment(dt); uploadCatchment(cmd); }
        if(nsub > 0){
            recordSwashCompute(cmd, time, dt, nsub);
            writeSceneSwashDescriptors();
            if(headlessAudio) recordCoastTiles(cmd,time,dt);
        }
    }
    tsWrite(cmd, 1);
    cmdScene(cmd, cam, time, dt, advanceParticles);
    computeBloomAndPost(cmd, false);
    double beforeSubmit=breakdown || !tsValid ? profileMs() : 0;
    g.submitCmd(cmd, true);
    if(!tsValid) submittedMs=profileMs()-beforeSubmit;
    if(breakdown){
        cpu.record=beforeSubmit-cpu.start-cpu.prepare;
        cpu.wait=profileMs()-beforeSubmit;
    }
    if(headlessAudio) consumeCoastTiles();
    if(tsValid) tsReadback();
    return true;
}

// stb's filename API ignores failed writes and close errors (e.g. a full disk).
static bool writeRgbaPng(const std::string& path, int width, int height, const void* pixels){
    std::ofstream file(path, std::ios::binary);
    if(!file) return false;
    auto write = [](void* context, void* data, int size){
        static_cast<std::ofstream*>(context)->write(static_cast<const char*>(data), size);
    };
    int encoded = stbi_write_png_to_func(write, &file, width, height, 4, pixels, width * 4);
    file.close();
    return encoded && file.good();
}

bool Renderer::saveLdrPng(const std::string& path){
    if(!gpu) return false;
    auto& g = *gpu;
    size_t bytes = (size_t)W * H * 4;
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    if(!stg.mapped){ g.destroyBuffer(stg); return false; }
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, ldrImg, stg.handle, W, H);
    });
    // PNG filtering rereads each row and its predecessor several times.
    // Use the host cache even if the driver only provided uncached memory.
    if(vmaInvalidateAllocation(g.allocator,stg.alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS){
        g.destroyBuffer(stg);
        return false;
    }
    VkMemoryPropertyFlags flags=0;
    vmaGetAllocationMemoryProperties(g.allocator,stg.alloc,&flags);
    std::vector<uint8_t> copy;
    if(!(flags&VK_MEMORY_PROPERTY_HOST_CACHED_BIT)){
        copy.resize(bytes);
        std::memcpy(copy.data(),stg.mapped,bytes);
    }
    int ok = writeRgbaPng(path, W, H, copy.empty()?stg.mapped:copy.data());
    g.destroyBuffer(stg);
    if(ok) fprintf(stderr, "[tideline] wrote %s (%dx%d)\n", path.c_str(), W, H);
    else fprintf(stderr, "[tideline] PNG write failed: %s\n", path.c_str());
    return ok!=0;
}

static float halfToFloat(uint16_t h){
    uint32_t s = (uint32_t)(h & 0x8000u) << 16;
    uint32_t e = (h >> 10) & 0x1Fu;
    uint32_t m = h & 0x3FFu;
    uint32_t f;
    if(e == 0){ if(m == 0) f = s; else { e = 127 - 14; while((m & 0x400u) == 0){ m <<= 1; e--; } m &= 0x3FFu; f = s | (e << 23) | (m << 13); } }
    else if(e == 31){ f = s | 0x7F800000u | (m << 13); }
    else f = s | ((e + 112) << 23) | (m << 13);
    float out; memcpy(&out, &f, 4); return out;
}
bool Renderer::saveReflDebugPng(const std::string& path){
    if(!gpu) return false;
    auto& g = *gpu;
    size_t bytes = (size_t)RW * RH * 8;
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    if(!stg.mapped){ g.destroyBuffer(stg); return false; }
    g.immediateSubmit([&](VkCommandBuffer cmd){ g.copyImageToBuffer(cmd, reflImg, stg.handle, RW, RH); });
    if(vmaInvalidateAllocation(g.allocator,stg.alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS){
        g.destroyBuffer(stg);
        return false;
    }
    std::vector<uint8_t> out((size_t)RW*RH*4);
    const uint16_t* src = (const uint16_t*)stg.mapped;
    for(size_t i=0;i<(size_t)RW*RH;i++){
        float r = halfToFloat(src[i*4+0]), gg = halfToFloat(src[i*4+1]), b = halfToFloat(src[i*4+2]);
        auto enc=[&](float x){ x = x/(1.0f+fabsf(x)); x = powf(fmaxf(x,0.0f), 1.0f/2.2f); return (uint8_t)clampf(x*255.0f+0.5f,0,255); };
        out[i*4+0]=enc(r); out[i*4+1]=enc(gg); out[i*4+2]=enc(b); out[i*4+3]=255;
    }
    g.destroyBuffer(stg);
    int ok = writeRgbaPng(path, RW, RH, out.data());
    fprintf(stderr, "[tideline] wrote refl debug %s (%dx%d) ok=%d\n", path.c_str(), RW, RH, ok);
    return ok!=0;
}


// ---------------------------------------------------------------- coast physics (GPU backend + CPU fallback)
bool Renderer::initCoastDisplay(){
    auto& g=*gpu;
    if(dsetDisplay && !pipeDisplay){
        auto module=g.createShader(SPV_coast_display,SPV_coast_display_size);
        if(module){
            pipeDisplay=g.makeCompute(displayPipeLayout,module,"coast_display_main");
            vkDestroyShaderModule(g.device,module,nullptr);
        }
    }
    if(!pipeDisplay) return ensureCoastStage();
    if(!displayCells.mapped){
        displayCells=g.createBuffer(size_t(COAST_CPU_NX)*COAST_CPU_NZ*5*sizeof(F4),
            VK_BUFFER_USAGE_STORAGE_BUFFER_BIT,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
        if(!displayCells.mapped){
            g.destroyBuffer(displayCells);
            return ensureCoastStage();
        }
    }
    writeSsbo(g,dsetDisplay,0,displayCells,displayCells.size);
    uint32_t binding=1;
    for(auto* im:{&swashTex[0],&bedTex[0],&foamTex[0],&foamAuxTex[0],&shoreTex[0]})
        writeImg(g,dsetDisplay,binding++,im->view,VK_IMAGE_LAYOUT_GENERAL,VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
    releaseCoastStage();
    return true;
}

void Renderer::recordCoastUpload(VkCommandBuffer cmd){
    if(!gpu) return;
    if(coastBackend==0 && displayCells.mapped){
        recordCoastDisplay(cmd);
        return;
    }
    auto& g = *gpu;
    Img* imgs[5] = { &swashTex[0], &bedTex[0], &foamTex[0], &foamAuxTex[0], &shoreTex[0] };
    for(int i=0;i<5;i++){
        Img& im = *imgs[i];
        g.transition(cmd, im, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                     VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{};
        c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
        c.imageExtent={(uint32_t)SWASH_NX,(uint32_t)SWASH_NZ,1};
        vkCmdCopyBufferToImage(cmd, coastStage[i].handle, im.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, im, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                     VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    }
}

void Renderer::uploadCoastSnapshotImmediate(){
    if(!gpu) return;
    if(!fillCoastStaging()) return;
    auto& g = *gpu;
    g.immediateSubmit([&](VkCommandBuffer cmd){
        recordCoastUpload(cmd);
        g.transition(cmd, swashTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, bedTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, foamTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, foamAuxTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, shoreTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
    });
}

void Renderer::uploadSwashTextures(const std::vector<float>& state, const std::vector<float>& bed,
                                   const std::vector<float>& foam, const std::vector<float>& foamAux){
    auto& g = *gpu;
    const size_t bytes = (size_t)SWASH_NX * (size_t)SWASH_NZ * 4 * sizeof(float);
    Buf stState = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stBed   = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stFoam  = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stAux   = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stZero  = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(!stState.mapped || !stBed.mapped || !stFoam.mapped || !stAux.mapped || !stZero.mapped){
        fprintf(stderr,"[coast] GPU upload staging allocation failed\\n");
        if(stState.handle) g.destroyBuffer(stState); if(stBed.handle) g.destroyBuffer(stBed);
        if(stFoam.handle) g.destroyBuffer(stFoam); if(stAux.handle) g.destroyBuffer(stAux);
        if(stZero.handle) g.destroyBuffer(stZero);
        return;
    }
    memcpy(stState.mapped, state.data(), bytes);
    memcpy(stBed.mapped, bed.data(), bytes);
    memcpy(stFoam.mapped, foam.data(), bytes);
    memcpy(stAux.mapped, foamAux.data(), bytes);
    memset(stZero.mapped, 0, bytes);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        auto upload = [&](Img& im, const Buf& b){
            g.transition(cmd, im, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
            VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
            c.imageExtent={(uint32_t)SWASH_NX,(uint32_t)SWASH_NZ,1};
            vkCmdCopyBufferToImage(cmd, b.handle, im.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
            g.transition(cmd, im, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        };
        upload(swashTex[0], stState);
        upload(bedTex[0], stBed);
        upload(foamTex[0], stFoam);
        upload(foamAuxTex[0], stAux);
        upload(swashTex[1], stZero);
        upload(bedTex[1], stZero);
        upload(foamTex[1], stZero);
        upload(foamAuxTex[1], stZero);
    });
    g.destroyBuffer(stState); g.destroyBuffer(stBed); g.destroyBuffer(stFoam); g.destroyBuffer(stAux); g.destroyBuffer(stZero);
}

void Renderer::startCpuFallback(const char* reason){
    if(!gpu || !world) return;
    if(!initCoastDisplay()){ swashInited=false; return; }
    coastBackend = 0;
    swashCur = 0;
    fprintf(stderr,"[coast] CPU fallback active (%s): grid=%dx%d cell=%.3f\n", reason ? reason : "", COAST_CPU_NX, COAST_CPU_NZ, COAST_CPU_CELL);
    coast = std::make_unique<CoastWorldSim>();
    if(!coast->init(*world, swashInitModeName(swashInitMode), (float)Params::I().get("ocean.tide", 0.0), (double)Params::I().get("shore.capillary", 0.2))) return;
    if(swashInitMode==SwashInitMode::Beach && Params::I().get("swash.initialWaves",1)>0.5 &&
       Params::I().get("swash.enabled",1)>0.5)
        coast->applyInitialWaveField(waveData.f,waterClock);
    // Upsample CPU base elevation into full-res swashElevTex.
    {
        const size_t nGpu = (size_t)SWASH_NX * (size_t)SWASH_NZ;
        std::vector<float> elev(nGpu);
        for(int j=0;j<SWASH_NZ;j++) for(int i=0;i<SWASH_NX;i++)
            elev[size_t(j)*SWASH_NX+i]=displayElevation(i,j);
        cacheAcousticBed(elev);
        auto& g = *gpu;
        Buf stg = g.createBuffer((VkDeviceSize)nGpu * sizeof(float), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        if(stg.mapped) g.writeBuffer(stg,elev.data(),nGpu*sizeof(float));
        g.immediateSubmit([&](VkCommandBuffer cmd){
            g.transition(cmd, swashElevTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
            VkBufferImageCopy c{}; c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
            c.imageExtent = {(uint32_t)SWASH_NX, (uint32_t)SWASH_NZ, 1};
            vkCmdCopyBufferToImage(cmd, stg.handle, swashElevTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
            g.transition(cmd, swashElevTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        });
        g.destroyBuffer(stg);
    }
    uploadCoastSnapshotImmediate();
    simInitVolume = coast->initialVolume;
    simMinBed = coast->initialMinBed;
    openOcean=world->surfaceMode() && swashInitMode==SwashInitMode::Beach && coast->initialMaxBed<-40;
    simFrame = 0;
    swashInited = true;
    swashSubstepWarned = 0;
    writeSceneSwashDescriptors();
}

void Renderer::initSwash(const std::string& mode, float seaLevel, double startTime){
    waterClock=float(startTime);
    waveStep = {};
    openOcean = false;
    dryWaterGrids = false;
    shoreMirrored=false;
    probes.clear(); pendingProbes.clear();
    swTileWater.clear(); swTileShoreValid = false; swTilePending = -1;
    swAudio = {}; swTileAccum = 0;
    if(!gpu || !world) return;
    catchment.reset();
    using Grid = phys::Hydrology;
    for(int j=0;j<Grid::nz;++j) for(int i=0;i<Grid::nx;++i) {
        float x=SWASH_X0+(i+0.5f)*float(Grid::dx), z=SWASH_Z0+(j+0.5f)*float(Grid::dx);
        classifyGround(j*Grid::nx+i,x,z);
    }
    resetAtmosphere();
    initPores();
    const auto p=precipitationNow();
    const double waterC=Params::I().get("ocean.temperatureC",18);
    for(int k=0;k<Grid::count;++k){
        const double temperature=catchment.terrain[k]<seaLevel ? waterC : p.airTempC;
        catchment.columns[k]={temperature,temperature,0};
    }
    if(Params::I().get("surface.groundwater",1)>0.5)
        catchment.aquifer.initialize(catchment,seaLevel,Params::I().get("ocean.salinity",35),foliageWeather.soilMoisture);
    if(auto rivers=world->rivers())
        initialRiverGroundwater(catchment,*rivers,SHORE_X0,SHORE_Z0,seaLevel,Params::I().get("ocean.salinity",35));
    if(!initCarbonate()) std::fprintf(stderr,"[chemistry] invalid carbonate initial conditions\n");
    catchment.refresh(seaLevel,Params::I().get("ocean.salinity",35));
    catchmentDirty=true;
    gpu->immediateSubmit([&](VkCommandBuffer cmd){ uploadCatchment(cmd); });
    refreshWaveField();
    writeWaveUbo();
    SwashInitMode m = SwashInitMode::Beach;
    if(!parseSwashInitMode(mode, m)){
        fprintf(stderr,"[sim] unknown --sim-init '%s', falling back to beach\n", mode.c_str());
        m = SwashInitMode::Beach;
    }
    swashInitMode = m;
    const bool allowGpu = Params::I().get("physics.gpu", 1.0) > 0.5;
    if(!allowGpu || !gpuCoastReady){
        startCpuFallback(!allowGpu ? "physics.gpu=0" : "GPU backend unavailable");
        return;
    }
    SwashParams sp = readSwashParams();
    const size_t n = (size_t)SWASH_NX * (size_t)SWASH_NZ;
    std::vector<float> elev(n);
    for(int j=0;j<SWASH_NZ;j++){
        float z = SWASH_Z0 + ((float)j + 0.5f) * SWASH_CELL;
        for(int i=0;i<SWASH_NX;i++){
            float x = SWASH_X0 + ((float)i + 0.5f) * SWASH_CELL;
            float e = world->heightAt(x, z);
            float rockTop = world->rockTopAt(x, z);
            if(rockTop > e) e = rockTop;
            elev[(size_t)j * SWASH_NX + i] = e;
        }
    }
    std::vector<float> state, bed;
    float hExtra = std::fabs(sp.inflowMean) + std::fabs(sp.inflowAmp) + std::fabs(sp.inflowAmp2) + 0.5f;
    SwashInitResult r = buildSwashInitialState(*world, m, seaLevel, sp.inflowMean, hExtra, state, bed, &elev);
    if(m==SwashInitMode::Beach && !world->surfaceMode() && !world->riverMode() &&
       sp.enabled>0.5f && Params::I().get("swash.initialWaves",1)>0.5){
        const auto waves=CoastWorldSim::forcing(waveData.f,seaLevel);
        phys::seedBeachWaves(waves,waterClock,SWASH_NX,SWASH_NZ,SWASH_X0,SWASH_CELL,
            sp.gravity,sp.minDepth,sp.maxSpeed,
            [&](size_t k){ return state[k*4]; },
            [&](size_t k,double h,double qx,double qz){
                state[k*4]=float(h);
                state[k*4+1]=float(qx);
                state[k*4+2]=float(qz);
            });
        r.volumeM3=0;
        r.maxDepth=0;
        r.wetCells=0;
        for(size_t k=0;k<n;++k){
            float h=state[k*4];
            r.volumeM3+=h*swashCellArea();
            r.maxDepth=std::max(r.maxDepth,h);
            r.wetCells+=h>1e-3f;
        }
    }
    std::vector<float> foam(n * 4, 0.0f), foamAux(n * 4, 0.0f);
    {
        float iFt = std::max(0.0f, sp.foamInitFt), iFr = std::max(0.0f, sp.foamInitFr), iGb = std::max(0.0f, sp.foamInitGb);
        if(iFt > 0.0f || iFr > 0.0f || iGb > 0.0f){
            float aSub = std::max(1e-5f, sp.foamInitAb), aSurf = std::max(2e-5f, sp.foamInitAs);
            const float fourPi3 = 4.18879020478639f;
            float nb = (iGb > 0.0f) ? iGb / (fourPi3 * aSub * aSub * aSub) : 0.0f;
            float ns = ((iFt + iFr) > 0.0f) ? (iFt + iFr) / (fourPi3 * aSurf * aSurf * aSurf) : 0.0f;
            float wetThresh = std::max(sp.minDepth, 1e-3f);
            for(size_t k = 0; k < n; ++k){
                if(state[k * 4 + 0] > wetThresh){
                    foam[k * 4 + 0] = iFt; foam[k * 4 + 1] = iFr; foam[k * 4 + 2] = iGb; foam[k * 4 + 3] = nb;
                    foamAux[k * 4 + 0] = 0.0f; foamAux[k * 4 + 1] = 0.0f;
                    foamAux[k * 4 + 2] = ns; foamAux[k * 4 + 3] = std::max(0.0f, sp.foamInitAge);
                }
            }
        }
    }
    uploadSwashTextures(state, bed, foam, foamAux);
    cacheAcousticBed(elev);
    {
        auto& g = *gpu;
        Buf stg = g.createBuffer((VkDeviceSize)n * sizeof(float), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        if(stg.mapped) memcpy(stg.mapped, elev.data(), n * sizeof(float));
        g.immediateSubmit([&](VkCommandBuffer cmd){
            g.transition(cmd, swashElevTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
            VkBufferImageCopy c{}; c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
            c.imageExtent = {(uint32_t)SWASH_NX, (uint32_t)SWASH_NZ, 1};
            vkCmdCopyBufferToImage(cmd, stg.handle, swashElevTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
            g.transition(cmd, swashElevTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        });
        g.destroyBuffer(stg);
    }
    {
        auto& g = *gpu;
        std::vector<float> sh(n * 4u, 0.0f);
        for(size_t k = 0; k < n; k++){
            float wet = clampf(bed[k*4+0], 0.0f, 1.0f);
            float armour = 0.0f;
            if(world->matTex.size() >= (k + 1) * 4u){
                uint8_t flags = world->matTex[k*4u + 1u];
                if(flags & MF_ROCK) armour = 1.0f;
                else if(flags & MF_GRAVEL) armour = 0.35f;
            }
            sh[k*4+0] = wet; sh[k*4+1] = 0.0f; sh[k*4+2] = 0.0f; sh[k*4+3] = armour;
        }
        Buf stShore = g.createBuffer((VkDeviceSize)n * 16ull, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        if(stShore.mapped) memcpy(stShore.mapped, sh.data(), (size_t)n * 16ull);
        g.immediateSubmit([&](VkCommandBuffer cmd){
            g.transition(cmd, shoreTex[0], VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
            VkBufferImageCopy c{}; c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
            c.imageExtent = {(uint32_t)SHORE_NX, (uint32_t)SHORE_NZ, 1};
            vkCmdCopyBufferToImage(cmd, stShore.handle, shoreTex[0].image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
            g.transition(cmd, shoreTex[0], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
            g.transition(cmd, shoreTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        });
        g.destroyBuffer(stShore);
    }
    coast.reset();
    gpu->destroyBuffer(displayCells);
    releaseCoastStage();
    coastBackend = 1;
    swashCur = 0;
    simInitVolume = r.volumeM3;
    simMinBed = r.minBed;
    openOcean=world->surfaceMode() && m==SwashInitMode::Beach && r.maxBed<-40;
    // Both sides of the upload are zero above the initialization fringe.
    // A separate river mesh can still carry freshwater through this chart.
    dryWaterGrids=world->surfaceMode() && m==SwashInitMode::Beach && r.volumeM3==0 &&
                  r.minBed>seaLevel+0.25f;
    simFrame = 0;
    swashInited = true;
    swashSubstepWarned = 0;
    writeSceneSwashDescriptors();
    fprintf(stderr,"[coast] backend=GPU compute grid=%dx%d cell=%.3f seaLevel=%.3f volume_m3=%.5f min_bed=%.3f max_bed=%.3f max_depth=%.3f wet_cells=%d\n",
            SWASH_NX, SWASH_NZ, SWASH_CELL, seaLevel, r.volumeM3, r.minBed, r.maxBed, r.maxDepth, r.wetCells);
}

bool Renderer::canSkipOcean(const SwashParams& sp) const {
    if(!dryWaterGrids || sp.canonical<=0.5f) return false;
    // A cut in the height map lowers minimumTerrain immediately. Include
    // every possible bed depression, even at a newly exposed open face.
    const float source=sp.seaLevel+std::max(0.f,sp.inflowMean);
    const float margin=sp.maxDz+0.026f+std::max(sp.minDepth,sp.capillary);
    const auto& p=Params::I();
    return minimumTerrain>source+margin && p.get("lod.enabled",1)>0.5 &&
           p.get("lod.dryCoast",1)>0.5;
}

int Renderer::swashSubstepsFor(float dt){
    if(!gpu || !world) return 0;
    auto& P = Params::I();
    if(P.get("swash.enabled", 1.0) < 0.5) return 0;
    if(!swashInited) initSwash("beach", (float)P.get("ocean.tide", 0.0), waterClock);
    if(!(dt > 0.0f)) return 0;
    if(openOcean || !(P.get("core.gravity",9.81)>0)){
        // Shallow water is invalid at oceanic depths. Its gravity-wave
        // speed would also exceed the available substep budget. The
        // dispersive spectrum and catchment continue at their own clocks.
        reactions.clear();
        waveStep={};
        return 0;
    }
    if(coastBackend == 0) return 1;
    SwashParams sp = readSwashParams();
    if(canSkipOcean(sp)){
        // Retain one full-duration morphology step for rain, compaction,
        // wind sorting, drying and catchment delivery on the shore image.
        waveStep={};
        return 1;
    }
    int requested = std::max(1, (int)std::lround(sp.substeps));
    float hBound = std::max(1.0f, sp.seaLevel + std::fabs(sp.inflowMean) + std::fabs(sp.inflowAmp) + std::fabs(sp.inflowAmp2)
                                 - (float)simMinBed + 0.5f);
    float vAdvect = sp.maxSpeed;
    const bool forecast = sp.canonical > 0.5f && waveSignals.mapped &&
                          P.get("lod.enabled",1)>0.5 && P.get("lod.waveCfl",1)>0.5;
    if(waveStep.pending){
        if(forecast && vmaInvalidateAllocation(gpu->allocator,waveSignals.alloc,0,VK_WHOLE_SIZE)==VK_SUCCESS)
            waveStep.observe(static_cast<const float*>(waveSignals.mapped),COAST_SIGNAL_TILES);
        else waveStep.measured=0;
        waveStep.pending=false;
    }
    if(forecast){
        vAdvect = waveStep.advectiveBound(dt,sp.gravity,hBound,sp.maxSpeed,sp.seaLevel+sp.inflowMean,
            sp.windSpeed,P.getf("ocean.swell",1),!reactions.empty() || playerFootImpulse>0 || playerSpeed>0.02f);
        if(vAdvect < sp.maxSpeed){
            int reference = swashSubstepCount(dt, requested, sp.gravity, sp.maxSpeed, hBound, SWASH_CELL);
            requested = std::max(requested, WaveTimestep::dragSteps(dt, sp.gravity, sp.friction, sp.minDepth, reference));
        }
    }
    int nsub = swashSubstepCount(dt, requested, sp.gravity, vAdvect, hBound, SWASH_CELL);
    waveStep.substeps = nsub;
    if(nsub >= SWASH_SUB_MAX && !swashSubstepWarned){
        fprintf(stderr,"[sim] warning: CFL substep count capped at %d (frameDt=%.4f hBound=%.2f gravity=%.2f vAdvect=%.2f)\n", SWASH_SUB_MAX, dt, hBound, sp.gravity, vAdvect);
        swashSubstepWarned = 1;
    }
    return nsub;
}

void Renderer::classifyGround(int i,float x,float z) {
    using Material=phys::ColumnMaterial;
    const double land=world->heightAt(x,z), boulder=world->rockTopAt(x,z);
    catchment.terrain[i]=std::max(land,boulder);
    const unsigned flags=unsigned(world->materialRec(world->materialIndexAt(x,z)).p[5].x);
    // Both beach and dune sand retain moisture through cohesion. The
    // cohesion flag does not identify soil. It previously turned nearly
    // the entire intertidal sand bed into a much less permeable substrate.
    catchment.substrate[i]=boulder>land || (flags&(MF_ROCK|MF_CLIFF)) ? Material::Rock :
                          land<-5 ? Material::Water : land>3 ? Material::Soil : Material::Sand;
}

bool Renderer::initCarbonate(){
    auto& p=Params::I();
    if(p.get("surface.chemistry",1)<=0.5){
        catchment.disableCarbonate();
        return true;
    }
    return catchment.enableCarbonate(p.get("surface.calcite",1000*phys::CarbonateField::beachKgM2)*1e-3,
                                    p.get("surface.co2Pa",42),p.get("surface.grainMicrons",250)*1e-6,
                                    p.get("surface.labileCarbon",phys::CarbonateField::beachCarbonGm2));
}

void Renderer::advanceCatchment(double dt) {
    const auto p=precipitationNow();
    auto& params=Params::I();
    phys::Hydrology::Forcing f;
    f.rain=p.liquid()*Precipitation::maxFlux;
    f.snow=p.snowFraction*p.intensity*Precipitation::maxFlux;
    f.tempC=p.airTempC;
    f.salinity=params.get("ocean.salinity",35);
    f.tide=params.get("ocean.tide",0);
    f.thermodynamic=params.get("surface.energy",1)>0.5;
    if(catchment.carbonate.enabled()){
        auto& chemistry=catchment.carbonate.state;
        chemistry.co2Pa=params.get("surface.co2Pa",42);
        chemistry.grainDiameterM=1e-6*params.get("surface.grainMicrons",250);
    }
    f.reuse=params.get("lod.enabled",1)>0.5;
    auto& b=f.boundary;
    const double humidity=params.get("weather.humidity",-1);
    b.humidity=std::clamp(humidity<0 ? foliageWeather.humidity : humidity,0.0,1.0);
    f.evaporation*=std::clamp((1-b.humidity)*2.5,0.0,2.5);
    b.seaC=params.get("ocean.temperatureC",18);
    b.currentAm2=params.get("surface.current",0)*1e-9;
    b.heatWm2=params.get("surface.heat",0);
    b.windMs=params.get("wind.speed",4.5);
    const double cloud=std::clamp(params.get("sky.clouds",0.16),0.0,1.0);
    b.skyC=f.tempC-(1-0.85*cloud)*(20-12*b.humidity);
    // Use the same atmospheric bands as surface lighting. The reference
    // scene's radiance scale of six corresponds to one solar irradiance.
    if(f.thermodynamic && !weatherCoupled() && catchment.elapsed+dt>=phys::Hydrology::interval-1e-9){
        refreshOptics();
        const auto& tr=incident;
        V3 sun=World::sunDirection(params.get("sun.elevation",4),params.get("sun.azimuth",-9));
        const double direct=std::clamp(0.2126*tr[0]+0.7152*tr[1]+0.0722*tr[2],0.0,1.0);
        const double diffuse=0.25*(1-direct);
        b.solarWm2=1361*std::max(0.0f,sun.y)*(direct+diffuse)*(1-0.72*cloud)*
                   std::max(0.0,params.get("sun.intensity",6)/6);
    }
    if(weatherCoupled()){
        // The atmosphere already accounted for direct and diffuse shortwave
        // scattering. Applying a second cloud-cover multiplier loses energy.
        f.coupled=true;
        b.solarWm2=std::max(0.,air.now.solar);
        if(air.now.longwave>0)
            b.skyC=std::pow(air.now.longwave/5.670374419e-8,0.25)-273.15;
    }
    catchmentDirty |= catchment.advance(dt,f,std::span(fallout).first(falloutCount));
    falloutCount=0;
    advancePores(dt,f);
}

void Renderer::uploadCatchment(VkCommandBuffer cmd) {
    if(!catchmentDirty) return;
    using Grid=phys::Hydrology;
    auto& g=*gpu;
    constexpr size_t offset=Grid::count*sizeof(Grid::Snapshot);
    g.writeBuffer(catchmentStaging,catchment.image.data(),offset);
    g.writeBuffer(catchmentStaging,catchment.surface.data(),Grid::count*sizeof(Grid::SurfaceState),offset);
    constexpr size_t minerals=offset+Grid::count*sizeof(Grid::SurfaceState);
    mineralPixels.resize(Grid::count);
    const auto& s=catchment.carbonate.state;
    if(s.cells.empty()) std::fill(mineralPixels.begin(),mineralPixels.end(),F4{});
    else {
        // Projected area per mass of spherical grains. The wet diagnostic
        // channels are premultiplied by validity before bilinear filtering.
        const double projected=1.5e-3/(2710.*std::max(1e-6,s.grainDiameterM));
        for(size_t i=0;i<s.cells.size();++i){
            const auto& c=s.cells[i];
            mineralPixels[i]={float(c.calciteGm2()*projected),c.pH,c.omega,c.pH!=0?1.f:0.f};
        }
    }
    g.writeBuffer(catchmentStaging,mineralPixels.data(),Grid::count*sizeof(F4),minerals);
    auto upload=[&](Img& image,size_t start){
        g.transition(cmd,image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                     VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{};
        c.bufferOffset=start;
        c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
        c.imageExtent={Grid::nx,Grid::nz,1};
        vkCmdCopyBufferToImage(cmd,catchmentStaging.handle,image.image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&c);
        g.transition(cmd,image,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                     VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
    };
    upload(catchmentTex,0);
    upload(surfaceTex,offset);
    upload(mineralTex,minerals);
    catchmentDirty=false;
}

void Renderer::recordGpuCoastCompute(VkCommandBuffer cmd, double time, float dt, int nsub){
    if(!gpu || !world || nsub <= 0) return;
    uploadCatchment(cmd);
    // The swash and shore kernels both read this frame's deformation.
    cmdUploadFootprints(cmd);
    nsub = std::min(nsub, SWASH_SUB_MAX);
    auto& g = *gpu;
    SwashParams sp = readSwashParams();
    if(world->riverMode() && swashInitMode==SwashInitMode::Beach)
        sp.river=riverInlet(world->site.river,Params::I().get("swash.runoff",1));
    const bool shoreOnly=nsub==1 && canSkipOcean(sp);
    // A pulse is applied *after* the final water solve. Once either side
    // has accepted water, both must advance normally from the next frame.
    dryWaterGrids=shoreOnly && !catchment.hasRunoff();
    { FoamUB fub; fillFoamUB(fub, sp); g.writeBuffer(uboFoam, &fub, sizeof(fub), 0); }
    float dtSub = dt / (float)nsub;
    bool canonical = sp.canonical > 0.5f;
    // Without the morphology pass the inactive shore image has no producer.
    // Mirror just once on entry, before the water ping-pong pair can change
    // parity. Both descriptors then retain the same intact bed history.
    if(!canonical && !shoreMirrored){
        g.copyImage(cmd,shoreTex[swashCur],shoreTex[1-swashCur],SHORE_NX,SHORE_NZ);
        g.transition(cmd,shoreTex[swashCur],VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
            VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
            VK_ACCESS_TRANSFER_READ_BIT,VK_ACCESS_MEMORY_READ_BIT);
    }
    shoreMirrored=!canonical;
    const auto& params = Params::I();
    waveStep.pending = !shoreOnly && canonical && waveSignals.mapped && params.get("lod.enabled",1)>0.5 &&
                       params.get("lod.waveCfl",1)>0.5;
    if(!waveStep.pending) waveStep.measured=0;
    waveStep.gravity=sp.gravity;
    waveStep.wind=sp.windSpeed;
    waveStep.tide=sp.seaLevel+sp.inflowMean;
    waveStep.swell=params.getf("ocean.swell",1);
    const double rainFlux = precipitationNow().liquid() * Precipitation::maxFlux;
    const auto film = phys::shoreFilmStep(dtSub, sp.dryTau, rainFlux);
    int cur = swashCur;
    for(int s=0; s<nsub; ++s){
        SwashUB ub;
        // On planetary charts time is the end of the frame, matching the
        // CPU ocean boundary and the spectral waves just outside the patch.
        const bool oceanEdges=world->surfaceMode() && swashInitMode==SwashInitMode::Beach;
        const float subTime=float(time+(s+1-(oceanEdges?nsub:0))*double(dtSub));
        fillSwashUB(ub, sp, s, simFrame, subTime, dtSub);
        ub.u[6][2] = oceanEdges ? 1.0f : 0.0f;
        ub.u[9][3] = footprintStamps>0 ? 1.0f : 0.0f;
        bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
        ub.u[10][0] = playerFeet.x; ub.u[10][1] = playerFeet.z; ub.u[10][2] = 0.36f; ub.u[10][3] = wading ? 1.0f : 0.0f;
        ub.u[11][0] = playerVel.x; ub.u[11][1] = playerVel.z; ub.u[11][2] = playerFootImpulse; ub.u[11][3] = 0.0f;
        if(s==0 && !reactions.empty()){
            if(impulseTiles.build(reactions)){
                g.writeBuffer(impulseBuf,impulseTiles.words.data(),impulseTiles.words.size()*sizeof(float));
                ub.u[11][3] = impulseTiles.air ? 2 : 1;
            }
            reactions.clear();
        }
        g.writeBuffer(uboSwash, &ub, sizeof(ub), (size_t)s * (size_t)swashUboStride);
        if(canonical){
            ShoreUB sh{};
            sh.u[0][0]=(float)SWASH_NX; sh.u[0][1]=(float)SWASH_NZ; sh.u[0][2]=(float)s;
            sh.u[0][3]=(s==nsub-1 && waveStep.pending) ? 1.0f : 0.0f;
            sh.u[1][0]=SWASH_X0; sh.u[1][1]=SWASH_Z0; sh.u[1][2]=SWASH_CELL; sh.u[1][3]=dtSub;
            sh.u[2][0]=subTime; sh.u[2][1]=sp.seaLevel; sh.u[2][2]=sp.gravity; sh.u[2][3]=sp.friction;
            sh.u[3][0]=sp.capillary; sh.u[3][1]=sp.exnerErode; sh.u[3][2]=sp.exnerDeposit; sh.u[3][3]=sp.rhoBulk;
            sh.u[4][0]=sp.mobileDepth; sh.u[4][1]=sp.armourRate; sh.u[4][2]=sp.compactRate; sh.u[4][3]=sp.maxDz;
            sh.u[5][0]=sp.windSpeed; sh.u[5][1]=sp.windAngle; sh.u[5][2]=sp.windDrag; sh.u[5][3]=ub.u[9][3];
            sh.u[6][0]=sp.sedimentErode; sh.u[6][1]=sp.sedimentDeposit; sh.u[6][2]=sp.shoreShieldsCrit; sh.u[6][3]=sp.settling;
            sh.u[7][0]=sp.dryTau; sh.u[7][1]=(float)film.retention; sh.u[7][2]=(float)film.gain;
            sh.u[7][3]=(s==nsub-1 && catchment.hasRunoff()) ? 1.0f : 0.0f;
            g.writeBuffer(uboShore, &sh, sizeof(sh), (size_t)s * (size_t)swashUboStride);
        }
        int nxt = 1 - cur;
        auto toRO = [&](Img& im){ if(im.layout != VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL) g.transition(cmd, im, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT); };
        toRO(swashTex[cur]); toRO(bedTex[cur]); toRO(foamTex[cur]); toRO(foamAuxTex[cur]); if(canonical) toRO(shoreTex[cur]);
        auto toGen = [&](Img& im){ g.transition(cmd, im, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_WRITE_BIT); };
        if(shoreOnly){
            // Shore reads the zero state in place and may deposit runoff.
            // It never touches foam. Leave both gas images shader-readable.
            for(auto* im:{&swashTex[nxt],&bedTex[nxt]})
                g.transition(cmd,*im,VK_IMAGE_LAYOUT_GENERAL,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                    VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,VK_ACCESS_MEMORY_READ_BIT|VK_ACCESS_MEMORY_WRITE_BIT,
                    VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT);
        }else{
            toGen(swashTex[nxt]); toGen(bedTex[nxt]); toGen(foamTex[nxt]); toGen(foamAuxTex[nxt]);
        }
        if(canonical) toGen(shoreTex[nxt]);
        VkMemoryBarrier mb{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
        mb.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb.dstAccessMask = VK_ACCESS_SHADER_READ_BIT;
        vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &mb, 0, nullptr, 0, nullptr);
        uint32_t dyn = (uint32_t)s * swashUboStride;
        const bool fused = canonical && !shoreOnly && pipeFusedCoast;
        if(fused){
            VkDescriptorSet sets[]={dsetSwash[cur],dsetShore[cur]};
            uint32_t offsets[]={dyn,dyn};
            vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,pipeFusedCoast);
            vkCmdBindDescriptorSets(cmd,VK_PIPELINE_BIND_POINT_COMPUTE,fusedCoastLayout,0,2,sets,2,offsets);
            vkCmdDispatch(cmd, (SWASH_NX + 7) / 8, (SWASH_NZ + 7) / 8, 1);
        } else if(!shoreOnly){
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSwash);
            vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, swashPipeLayout, 0, 1, &dsetSwash[cur], 1, &dyn);
            vkCmdDispatch(cmd, (SWASH_NX + 7) / 8, (SWASH_NZ + 7) / 8, 1);
        }
        if(canonical && !fused){
            VkMemoryBarrier mb2{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
            mb2.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb2.dstAccessMask = VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT;
            vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &mb2, 0, nullptr, 0, nullptr);
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeShore);
            vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, shorePipeLayout, 0, 1, &dsetShore[cur], 1, &dyn);
            vkCmdDispatch(cmd, (SHORE_NX + 7) / 8, (SHORE_NZ + 7) / 8, 1);
        }
        auto toROall = [&](Img& im){ g.transition(cmd, im, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT); };
        toROall(swashTex[nxt]); toROall(bedTex[nxt]);
        if(!shoreOnly){ toROall(foamTex[nxt]); toROall(foamAuxTex[nxt]); }
        if(canonical) toROall(shoreTex[nxt]);
        mb.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb.dstAccessMask = VK_ACCESS_SHADER_READ_BIT;
        vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, 1, &mb, 0, nullptr, 0, nullptr);
        cur = nxt;
        simFrame++;
    }
    swashCur = cur;
}

void Renderer::recordSwashCompute(VkCommandBuffer cmd, double time, float dt, int nsub){
    if(!gpu || !world || nsub <= 0) return;
    auto& P = Params::I();
    if(P.get("swash.enabled", 1.0) < 0.5) return;
    if(coastBackend == 1){
        advanceFrameCatchment(dt);
        recordGpuCoastCompute(cmd, time, dt, nsub);
        recordProbes(cmd);
        return;
    }
    if(!coast) return;
    const bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
    const double rainFlux = precipitationNow().liquid() * Precipitation::maxFlux;
    advanceFrameCatchment(dt);
    coast->sim.params.reactions.swap(reactions);
    coast->step(time, dt, waveData.f, wading, playerFeet.x, playerFeet.z, playerVel.x, playerVel.z, playerFootImpulse, rainFlux);
    coast->receiveRunoff(catchment);
    uploadCatchment(cmd);
    if(!fillCoastStaging()) return;
    recordCoastUpload(cmd);
    ++simFrame;
    const auto& sim = coast->sim;
    const auto& grid = *sim.grid;
    const size_t n = (size_t)COAST_CPU_NX * (size_t)COAST_CPU_NZ;
    double sumSpd = 0.0, sumF = 0.0; float maxSpd = 0.0f; size_t wet = 0;
    for(size_t k=0;k<n;k++){
        const float h = (float)grid.h[k];
        if(!(h > 0.01f) || !std::isfinite(h)) continue;
        const float spd = (float)std::hypot(grid.qx[k], grid.qy[k]) / h;
        if(!std::isfinite(spd)) continue;
        maxSpd = std::max(maxSpd, spd); sumSpd += spd;
        sumF += std::min(std::max((float)grid.foam[k], 0.0f), 1.0f); ++wet;
    }
    if(wet > 0){
        swAudio.shoreFlow = (float)(sumSpd / (double)wet);
        const float foamMean = (float)(sumF / (double)wet);
        swAudio.foam = clampf(foamMean * 28.0f + swAudio.shoreFlow * 0.10f, 0.0f, 1.0f);
        const float spdBound = std::min(maxSpd, 3.0f);
        swAudio.waveEnergy = clampf(0.18f + 0.22f * std::min(swAudio.shoreFlow, 4.0f) + 0.20f * spdBound + 0.65f * swAudio.foam, 0.05f, 1.6f);
        swAudio.valid = true;
    }
}

void Renderer::stepSwash(double time, float dt){
    waterClock=float(time);
    advanceAtmosphere(dt);
    if(!gpu || !world) return;
    refreshWaveField();
    writeWaveUbo();
    int nsub = swashSubstepsFor(dt);
    if(nsub <= 0){ advanceCatchment(dt); return; }
    if(coastBackend == 1){
        auto& g = *gpu;
        VkCommandBuffer cmd = g.beginCmd();
        advanceCatchment(dt);
        recordGpuCoastCompute(cmd, time, dt, nsub);
        writeSceneSwashDescriptors();
        g.submitCmd(cmd, true);
        return;
    }
    if(!coast) return;
    const bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
    const double rainFlux = precipitationNow().liquid() * Precipitation::maxFlux;
    advanceCatchment(dt);
    coast->sim.params.reactions.swap(reactions);
    coast->step(time, dt, waveData.f, wading, playerFeet.x, playerFeet.z, playerVel.x, playerVel.z, playerFootImpulse, rainFlux);
    coast->receiveRunoff(catchment);
    ++simFrame;
}

bool Renderer::dumpSim(const std::string& prefix){
    if(!gpu || !swashInited){
        fprintf(stderr,"[sim] dumpSim: swash not initialized\n");
        return false;
    }
    auto& g = *gpu;
    g.waitIdle();
    const size_t n = (size_t)SWASH_NX * (size_t)SWASH_NZ;
    const VkDeviceSize bytes = (VkDeviceSize)n * 16;
    const bool canonicalShore = Params::I().get("shore.canonical", 1.0) > 0.5;
    Buf stS = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    Buf stB = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    Buf stSh = g.createBuffer((VkDeviceSize)n * 16ull, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_GPU_TO_CPU, true);
    auto release=[&](){ g.destroyBuffer(stS); g.destroyBuffer(stB); g.destroyBuffer(stSh); };
    if(!stS.mapped || !stB.mapped || !stSh.mapped){ release(); return false; }
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, swashTex[swashCur], stS.handle, SWASH_NX, SWASH_NZ);
        g.copyImageToBuffer(cmd, bedTex[swashCur], stB.handle, SWASH_NX, SWASH_NZ);
        if(canonicalShore) g.copyImageToBuffer(cmd, shoreTex[swashCur], stSh.handle, SHORE_NX, SHORE_NZ);
    });
    for(auto* b:{&stS,&stB,&stSh}){
        if(vmaInvalidateAllocation(g.allocator,b->alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS){
            release();
            return false;
        }
    }
    const float* S = (const float*)stS.mapped;
    const float* B = (const float*)stB.mapped;
    const float* SH = (const float*)stSh.mapped;
    const double A = swashCellArea();
    double vol = 0.0, foamMass = 0.0, strandedMass = 0.0, sedimentMass = 0.0;
    float maxSpeed = 0.0f;
    int wetCells = 0;
    const float minDepth = Params::I().getf("swash.minDepth", 1e-4f);
    // FNV-1a 64 over raw state/bed float bits (deterministic state hash)
    uint64_t hash = 1469598103934665603ull;
    auto mix=[&](const void* data, size_t len){
        const uint8_t* p = (const uint8_t*)data;
        for(size_t i=0;i<len;i++){ hash ^= (uint64_t)p[i]; hash *= 1099511628211ull; }
    };
    std::vector<uint8_t> pngDepth(n*4), pngSpeed(n*4), pngFoam(n*4), pngWet(n*4), pngShore(n*4);
    double shoreWet = 0.0, shoreComp = 0.0, shoreArmour = 0.0, shoreDzSum = 0.0, shoreDzMin = 1e30, shoreDzMax = -1e30;
    double morphMassKg = 0.0;
    const double rhoBulk = Params::I().get("shore.rhoBulk", 1643.0);
    auto enc=[&](float v)->uint8_t{ v = clampf(v, 0.0f, 1.0f); return (uint8_t)(v*255.0f + 0.5f); };
    for(size_t k=0;k<n;k++){
        const float* s = S + k*4;
        const float* b = B + k*4;
        float h = (std::isfinite(s[0]) && s[0] > 0.0f) ? s[0] : 0.0f;
        float qx = std::isfinite(s[1]) ? s[1] : 0.0f;
        float qy = std::isfinite(s[2]) ? s[2] : 0.0f;
        float F = std::isfinite(s[3]) ? clampf(s[3], 0.0f, 1e3f) : 0.0f;
        float wet = std::isfinite(b[0]) ? clampf(b[0], 0.0f, 1.0f) : 0.0f;
        float sed = std::isfinite(b[1]) ? std::max(0.0f, b[1]) : 0.0f;
        float str = std::isfinite(b[2]) ? std::max(0.0f, b[2]) : 0.0f;
        vol += (double)h * A;
        foamMass += (double)F * A;
        strandedMass += (double)str * A;
        sedimentMass += (double)sed * A;
        if(h > 1e-3f) wetCells++;
        if(h > std::max(minDepth, 1e-4f)){
            float sp = std::sqrt(qx*qx + qy*qy) / h;
            if(std::isfinite(sp)) maxSpeed = std::max(maxSpeed, sp);
        }
        pngDepth[k*4+0] = pngDepth[k*4+1] = pngDepth[k*4+2] = enc(h / 2.0f); pngDepth[k*4+3] = 255;
        float spd = h > 1e-4f ? std::sqrt(qx*qx + qy*qy) / h : 0.0f;
        pngSpeed[k*4+0] = pngSpeed[k*4+1] = pngSpeed[k*4+2] = enc(spd / 5.0f); pngSpeed[k*4+3] = 255;
        pngFoam[k*4+0] = enc(F); pngFoam[k*4+1] = enc(str); pngFoam[k*4+2] = enc(sed * 5.0f); pngFoam[k*4+3] = 255;
        pngWet[k*4+0] = pngWet[k*4+1] = pngWet[k*4+2] = enc(wet); pngWet[k*4+3] = 255;
        // canonical shore state readback (RGBA32F); zeros when canonical path is disabled
        float swet = canonicalShore ? SH[k*4+0] : 0.0f;
        float sdz  = canonicalShore ? SH[k*4+1] : 0.0f;
        float scomp = canonicalShore ? SH[k*4+2] : 0.0f;
        float sarm = canonicalShore ? SH[k*4+3] : 0.0f;
        if(!std::isfinite(swet)) swet = 0.0f;
        if(!std::isfinite(sdz)) sdz = 0.0f;
        if(!std::isfinite(scomp)) scomp = 0.0f;
        if(!std::isfinite(sarm)) sarm = 0.0f;
        shoreWet += swet; shoreComp += scomp; shoreArmour += sarm;
        shoreDzSum += sdz; shoreDzMin = std::min(shoreDzMin, (double)sdz); shoreDzMax = std::max(shoreDzMax, (double)sdz);
        morphMassKg += ((double)sed + rhoBulk * (double)sdz) * A;
        pngShore[k*4+0] = enc(swet);
        pngShore[k*4+1] = enc(0.5f + sdz * 250.0f);
        pngShore[k*4+2] = enc(scomp);
        pngShore[k*4+3] = enc(sarm);
    }
    mix(S, (size_t)bytes);
    mix(B, (size_t)bytes);
    release();
    double drift = (simInitVolume > 1e-9) ? 100.0 * (vol - simInitVolume) / simInitVolume : 0.0;
    bool saved = true;
    if(!prefix.empty()){
        std::string base = prefix;
        if(!base.empty()){
            char c = base.back();
            if(c != '_' && c != '/' && c != (char)92) base += "_";
        }
        auto writePng=[&](const std::string& suffix, const std::vector<uint8_t>& pixels){
            std::string path = base + suffix + ".png";
            int ok = writeRgbaPng(path, SWASH_NX, SWASH_NZ, pixels.data());
            if(!ok) saved = false;
            fprintf(stderr, "[sim] wrote %s (%dx%d) ok=%d\n", path.c_str(), SWASH_NX, SWASH_NZ, ok);
        };
        writePng("depth", pngDepth);
        writePng("speed", pngSpeed);
        writePng("foam", pngFoam);
        writePng("wetness", pngWet);
        writePng("shore", pngShore);
    }
    fprintf(stderr, "[sim] volume_m3 init=%.5f drift_pct=%.5f foam=%.4f stranded=%.4f max_speed=%.3f wet_cells=%d hash=%016llx now=%.5f sediment=%.4f\n",
            simInitVolume, drift, foamMass, strandedMass, maxSpeed, wetCells,
            (unsigned long long)hash, vol, sedimentMass);
    fprintf(stderr, "[sim] shore wet=%.4f dz_mean=%.6f dz_min=%.5f dz_max=%.5f comp=%.4f armour=%.4f morph_budget_kg=%.3f\n",
            shoreWet / (double)n, shoreDzSum / (double)n, (shoreDzMin > 1e29 ? 0.0 : shoreDzMin), (shoreDzMax < -1e29 ? 0.0 : shoreDzMax),
            shoreComp / (double)n, shoreArmour / (double)n, morphMassKg);
    return saved;
}

bool Renderer::resizeTargets(int width, int height){
    if(!gpu) return false;
    width = std::max(width, 32); height = std::max(height, 32);
    configureScale(width,height);
    auto plan = targetPlan(width, height);
    bool keepWindow = W == width && H == height;
    if(keepWindow && VW == plan.vw && VH == plan.vh && RW == plan.rw && RH == plan.rh &&
       BW == plan.bw && BH == plan.bh && stagedPost == plan.staged && layers==plan.clouds && targetsReady()) return true;

    auto& g = *gpu;
    g.waitIdle();
    for(auto fb : {fbRefl, fbMain, fbPostScene,fbBounce,fbSkyMain,fbSkyMirror}) if(fb) vkDestroyFramebuffer(g.device, fb, nullptr);
    fbSkyMain=fbSkyMirror=VK_NULL_HANDLE;
    fbRefl = fbMain = fbPostScene = fbBounce = VK_NULL_HANDLE;
    if(!keepWindow && fbLdr){
        vkDestroyFramebuffer(g.device, fbLdr, nullptr);
        fbLdr = VK_NULL_HANDLE;
    }
    destroySizeDependentImages(keepWindow);
    W = width; H = height;
    VW = plan.vw; VH = plan.vh; RW = plan.rw; RH = plan.rh; BW = plan.bw; BH = plan.bh;
    stagedPost = plan.staged;
    layers=plan.clouds;
    createSizeDependentImages();
    if(!targetsReady()){
        fprintf(stderr, "[vk] Resize to %dx%d failed to allocate render targets\n", W, H);
        return false;
    }
    createSizeFramebuffers();
    writeDescriptors();
    if(!keepWindow && uiImage){ uiImage->dirty = true; uiImage->dirtyRows = 0; }
    return true;
}
void Renderer::setShadowSize(int size){
    if(!gpu) return;
    size = targetPlan(W, H, size).shadow;
    if(size == requestedShadow) return;
    requestedShadow = size;
    if(size == SH) return;
    auto& g = *gpu;
    int p2 = 0;
    Img ni = allocateShadow(g, size, p2, SH);
    if(!ni.view) return;
    g.waitIdle();
    if(fbShadow){ vkDestroyFramebuffer(g.device, fbShadow, nullptr); fbShadow = VK_NULL_HANDLE; }
    if(shadowImg.image) g.destroyImage(shadowImg);
    shadowImg = ni;
    SH = p2;
    fbShadow = makeFB(g, shadowRP, {shadowImg.view}, SH, SH);
    shadowDirty = true;
    writeDescriptors();
    fprintf(stderr, "[tideline] shadow map resized -> %d px", SH); fputc(10, stderr);
}

// ---------------------------------------------------------------- windowed swapchain
bool Renderer::saveScreenshot(const std::string& path){
    if(!gpu) return false;
    gpu->waitIdle();
    return saveLdrPng(path);
}

bool Renderer::createSwapExchange(int width, int height){
    auto& g = *gpu;
    VkSurfaceKHR s = vkSurface;
    VkSurfaceCapabilitiesKHR caps{};
    VkResult r = vkGetPhysicalDeviceSurfaceCapabilitiesKHR(g.phys, s, &caps);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] vkGetPhysicalDeviceSurfaceCapabilitiesKHR failed: %s\n", vkResultStr(r)); return false; }
    uint32_t nf = 0;
    vkGetPhysicalDeviceSurfaceFormatsKHR(g.phys, s, &nf, nullptr);
    if(nf == 0){ fprintf(stderr, "[vk] surface reports no formats\n"); return false; }
    std::vector<VkSurfaceFormatKHR> fmts(nf);
    vkGetPhysicalDeviceSurfaceFormatsKHR(g.phys, s, &nf, fmts.data());
    VkSurfaceFormatKHR chosen = fmts[0];
    swapFormatSrgb = false;
    bool found = false;
    for(auto& f : fmts)
        if(f.format == VK_FORMAT_B8G8R8A8_UNORM && f.colorSpace == VK_COLOR_SPACE_SRGB_NONLINEAR_KHR){ chosen = f; found = true; break; }
    if(!found) for(auto& f : fmts)
        if(f.format == VK_FORMAT_R8G8B8A8_UNORM && f.colorSpace == VK_COLOR_SPACE_SRGB_NONLINEAR_KHR){ chosen = f; found = true; break; }
    if(!found) for(auto& f : fmts)
        if(f.format == VK_FORMAT_B8G8R8A8_SRGB && f.colorSpace == VK_COLOR_SPACE_SRGB_NONLINEAR_KHR){ chosen = f; found = true; swapFormatSrgb = true; break; }
    if(!found){
        chosen = fmts[0];
        swapFormatSrgb = (chosen.format == VK_FORMAT_B8G8R8A8_SRGB || chosen.format == VK_FORMAT_R8G8B8A8_SRGB);
    }
    swapFormat = chosen.format;

    uint32_t np = 0;
    vkGetPhysicalDeviceSurfacePresentModesKHR(g.phys, s, &np, nullptr);
    std::vector<VkPresentModeKHR> modes(np);
    if(np) vkGetPhysicalDeviceSurfacePresentModesKHR(g.phys, s, &np, modes.data());
    VkPresentModeKHR pm = VK_PRESENT_MODE_FIFO_KHR;
    if(preferNoVsync){
        bool hasMailbox = false, hasImmediate = false;
        for(auto m : modes){ if(m == VK_PRESENT_MODE_MAILBOX_KHR) hasMailbox = true; if(m == VK_PRESENT_MODE_IMMEDIATE_KHR) hasImmediate = true; }
        if(hasMailbox) pm = VK_PRESENT_MODE_MAILBOX_KHR;
        else if(hasImmediate) pm = VK_PRESENT_MODE_IMMEDIATE_KHR;
    } else {
        bool hasFifo = false;
        for(auto m : modes) if(m == VK_PRESENT_MODE_FIFO_KHR) hasFifo = true;
        if(!hasFifo && !modes.empty()) pm = modes[0];
    }
    swapPresentMode = pm;

    VkExtent2D ext{};
    if(caps.currentExtent.width != UINT32_MAX && caps.currentExtent.width != 0 && caps.currentExtent.height != 0){
        ext = caps.currentExtent;
    } else {
        uint32_t w = (uint32_t)std::max(width, 1), h = (uint32_t)std::max(height, 1);
        ext.width  = std::min(std::max(w, caps.minImageExtent.width),  caps.maxImageExtent.width);
        ext.height = std::min(std::max(h, caps.minImageExtent.height), caps.maxImageExtent.height);
    }
    if(ext.width == 0) ext.width = 1;
    if(ext.height == 0) ext.height = 1;

    uint32_t imageCount = std::max(caps.minImageCount, 3u);
    if(caps.maxImageCount && imageCount > caps.maxImageCount) imageCount = caps.maxImageCount;
    VkCompositeAlphaFlagBitsKHR comp = VK_COMPOSITE_ALPHA_OPAQUE_BIT_KHR;
    if(!(caps.supportedCompositeAlpha & VK_COMPOSITE_ALPHA_OPAQUE_BIT_KHR) &&
       (caps.supportedCompositeAlpha & VK_COMPOSITE_ALPHA_INHERIT_BIT_KHR)) comp = VK_COMPOSITE_ALPHA_INHERIT_BIT_KHR;

    VkSwapchainCreateInfoKHR ci{ VK_STRUCTURE_TYPE_SWAPCHAIN_CREATE_INFO_KHR };
    ci.surface = s;
    ci.minImageCount = imageCount;
    ci.imageFormat = chosen.format;
    ci.imageColorSpace = chosen.colorSpace;
    ci.imageExtent = ext;
    ci.imageArrayLayers = 1;
    ci.imageUsage = VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT;
    ci.imageSharingMode = VK_SHARING_MODE_EXCLUSIVE;
    ci.preTransform = caps.currentTransform;
    ci.compositeAlpha = comp;
    ci.presentMode = pm;
    ci.clipped = VK_TRUE;
    ci.oldSwapchain = VK_NULL_HANDLE;
    VkSwapchainKHR sc = VK_NULL_HANDLE;
    r = vkCreateSwapchainKHR(g.device, &ci, nullptr, &sc);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] vkCreateSwapchainKHR failed: %s\n", vkResultStr(r)); return false; }
    if(swapchain) vkDestroySwapchainKHR(g.device, swapchain, nullptr);
    swapchain = sc;
    swapExtent = ext;
    fprintf(stderr, "[tideline] swapchain: %ux%u fmt=%d presentMode=%d minImages=%u%s\n",
            ext.width, ext.height, (int)chosen.format, (int)pm, imageCount, swapFormatSrgb ? " (SRGB)" : " (UNORM)");
    return true;
}

bool Renderer::createSwapRenderResources(){
    auto& g = *gpu;
    swapRP = makeLdrSwapRP(g, swapFormat);
    if(!swapRP){ fprintf(stderr, "[tideline] swapchain render pass creation failed\n"); return false; }
    VkShaderModule sVS = g.createShader(SPV_post_vs, SPV_post_vs_size);
    VkShaderModule sFS = g.createShader(SPV_post_fs, SPV_post_fs_size);
    VkShaderModule sResolve = g.createShader(SPV_post_resolve, SPV_post_resolve_size);
    if(!sVS || !sFS || !sResolve){
        if(sResolve) vkDestroyShaderModule(g.device, sResolve, nullptr);
        if(sVS) vkDestroyShaderModule(g.device, sVS, nullptr);
        if(sFS) vkDestroyShaderModule(g.device, sFS, nullptr);
        fprintf(stderr, "[tideline] swapchain post shader module creation failed\n");
        return false;
    }
    std::vector<VkVertexInputBindingDescription> b0;
    std::vector<VkVertexInputAttributeDescription> a0;
    pipeSwapPost = g.makeGraphics(swapRP, postPipeLayout, sVS, "post_vs_main", sFS, "post_fs_main", b0, a0,
                                   VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false);
    pipeBelowSwap = g.makeGraphics(swapRP, postPipeLayout, sVS, "post_vs_main", sFS, "post_fs_main", b0, a0,
                                  VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS,
                                  VK_CULL_MODE_NONE, 1, false, true, &belowBaseSpec);
    pipeSwapResolve = g.makeGraphics(swapRP, postPipeLayout, sVS, "post_vs_main", sResolve, "post_resolve_main", b0, a0,
                                   VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false);
    vkDestroyShaderModule(g.device, sResolve, nullptr);
    vkDestroyShaderModule(g.device, sVS, nullptr);
    vkDestroyShaderModule(g.device, sFS, nullptr);
    if(!pipeSwapPost || !pipeSwapResolve){ fprintf(stderr, "[tideline] swapchain post pipeline creation failed\n"); return false; }
    return true;
}

bool Renderer::createSwapObjects(int width, int height){
    (void)width; (void)height;
    auto& g = *gpu;
    uint32_t count = 0;
    VkResult r = vkGetSwapchainImagesKHR(g.device, swapchain, &count, nullptr);
    if(r != VK_SUCCESS || count == 0){ fprintf(stderr, "[vk] vkGetSwapchainImagesKHR(count) failed: %s\n", vkResultStr(r)); return false; }
    swapImages.resize(count);
    r = vkGetSwapchainImagesKHR(g.device, swapchain, &count, swapImages.data());
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] vkGetSwapchainImagesKHR failed: %s\n", vkResultStr(r)); destroySwapObjects(); return false; }
    swapImages.resize(count);
    swapViews.assign(count, VK_NULL_HANDLE);
    swapFbs.assign(count, VK_NULL_HANDLE);
    // A frame fence covers rendering but the presentation engine may still be
    // waiting on its binary semaphore. Reacquiring that image makes reuse safe.
    semRender.assign(count,VK_NULL_HANDLE);
    VkSemaphoreCreateInfo sci{VK_STRUCTURE_TYPE_SEMAPHORE_CREATE_INFO};
    for(uint32_t i = 0; i < count; i++){
        if(vkCreateSemaphore(g.device,&sci,nullptr,&semRender[i])!=VK_SUCCESS){
            fprintf(stderr,"[vk] present semaphore creation failed\n");
            destroySwapObjects();
            return false;
        }
        VkImageViewCreateInfo vci{ VK_STRUCTURE_TYPE_IMAGE_VIEW_CREATE_INFO };
        vci.image = swapImages[i];
        vci.viewType = VK_IMAGE_VIEW_TYPE_2D;
        vci.format = swapFormat;
        vci.components = { VK_COMPONENT_SWIZZLE_IDENTITY, VK_COMPONENT_SWIZZLE_IDENTITY, VK_COMPONENT_SWIZZLE_IDENTITY, VK_COMPONENT_SWIZZLE_IDENTITY };
        vci.subresourceRange = { VK_IMAGE_ASPECT_COLOR_BIT, 0, 1, 0, 1 };
        r = vkCreateImageView(g.device, &vci, nullptr, &swapViews[i]);
        if(r != VK_SUCCESS){ fprintf(stderr, "[vk] swapchain image view failed: %s\n", vkResultStr(r)); destroySwapObjects(); return false; }
        swapFbs[i] = makeFB(g, swapRP, {swapViews[i]}, swapExtent.width, swapExtent.height);
    }
    return true;
}

void Renderer::destroySwapObjects(){
    if(!gpu) return;
    auto& g = *gpu;
    for(auto fb : swapFbs) if(fb) vkDestroyFramebuffer(g.device, fb, nullptr);
    for(auto v : swapViews) if(v) vkDestroyImageView(g.device, v, nullptr);
    for(auto s : semRender) if(s) vkDestroySemaphore(g.device,s,nullptr);
    semRender.clear();
    if(swapchain) vkDestroySwapchainKHR(g.device, swapchain, nullptr);
    swapFbs.clear(); swapViews.clear(); swapImages.clear();
    swapchain = VK_NULL_HANDLE;
}

bool Renderer::initSwapchain(VkSurfaceKHR surface, int width, int height){
    if(!gpu) return false;
    if(swapchainReady) shutdownSwapchain();
    auto& g = *gpu;
    vkSurface = surface;
    if(vkSurface == VK_NULL_HANDLE){ fprintf(stderr, "[tideline] initSwapchain: null surface\n"); return false; }
    if(!vkCreateSwapchainKHR || !vkAcquireNextImageKHR || !vkQueuePresentKHR || !vkGetPhysicalDeviceSurfaceCapabilitiesKHR){
        fprintf(stderr, "[tideline] initSwapchain: swapchain functions not loaded\n");
        return false;
    }
    if(!createSwapExchange(width, height)){ shutdownSwapchain(); return false; }
    if(!createSwapRenderResources()){ shutdownSwapchain(); return false; }

    VkSemaphoreCreateInfo sci{ VK_STRUCTURE_TYPE_SEMAPHORE_CREATE_INFO };
    if(vkCreateSemaphore(g.device, &sci, nullptr, &semAcquire) != VK_SUCCESS){
        fprintf(stderr, "[tideline] initSwapchain: semaphore creation failed\n");
        shutdownSwapchain(); return false;
    }
    VkFenceCreateInfo fci{ VK_STRUCTURE_TYPE_FENCE_CREATE_INFO };
    fci.flags = VK_FENCE_CREATE_SIGNALED_BIT;
    if(vkCreateFence(g.device, &fci, nullptr, &fence) != VK_SUCCESS){
        fprintf(stderr, "[tideline] initSwapchain: fence creation failed\n");
        shutdownSwapchain(); return false;
    }
    VkCommandBufferAllocateInfo ai{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO };
    ai.commandPool = g.cmdPool; ai.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY; ai.commandBufferCount = 2;
    VkCommandBuffer pair[2]{};
    if(vkAllocateCommandBuffers(g.device, &ai, pair) != VK_SUCCESS){
        fprintf(stderr, "[tideline] initSwapchain: frame command buffer allocation failed\n");
        shutdownSwapchain(); return false;
    }
    frameCmd=pair[0];
    presentCmd=pair[1];
    if(!createSwapObjects((int)swapExtent.width, (int)swapExtent.height)){ shutdownSwapchain(); return false; }

    if(!resizeTargets((int)swapExtent.width, (int)swapExtent.height)){ shutdownSwapchain(); return false; }
    swapOutOfDate = false;
    everPresented = false;
    swapchainReady = true;
    fprintf(stderr, "[tideline] swapchain ready: %ux%u format=%d presentMode=%d\n",
            swapExtent.width, swapExtent.height, (int)swapFormat, (int)swapPresentMode);
    return true;
}

bool Renderer::resizeSwapchain(int width, int height){
    if(!gpu || !swapchainReady || vkSurface == VK_NULL_HANDLE) return false;
    auto& g = *gpu;
    g.waitIdle();
    destroySwapObjects();
    if(pipeSwapResolve){ vkDestroyPipeline(g.device,pipeSwapResolve,nullptr); pipeSwapResolve=VK_NULL_HANDLE; }
    if(pipeBelowSwap){ vkDestroyPipeline(g.device,pipeBelowSwap,nullptr); pipeBelowSwap=VK_NULL_HANDLE; }
    if(pipeSwapPost){ vkDestroyPipeline(g.device, pipeSwapPost, nullptr); pipeSwapPost = VK_NULL_HANDLE; }
    if(swapRP){ vkDestroyRenderPass(g.device, swapRP, nullptr); swapRP = VK_NULL_HANDLE; }
    if(!createSwapExchange(width, height)){ swapchainReady = false; return false; }
    if(!createSwapRenderResources()){ swapchainReady = false; return false; }
    if(!createSwapObjects((int)swapExtent.width, (int)swapExtent.height)){ swapchainReady = false; return false; }
    if(!resizeTargets((int)swapExtent.width, (int)swapExtent.height)){ shutdownSwapchain(); return false; }
    swapOutOfDate = false;
    return true;
}

void Renderer::shutdownSwapchain(){
    if(!gpu) return;
    auto& g = *gpu;
    g.waitIdle();
    if(frameCmd){ vkFreeCommandBuffers(g.device, g.cmdPool, 1, &frameCmd); frameCmd = VK_NULL_HANDLE; }
    if(presentCmd){ vkFreeCommandBuffers(g.device,g.cmdPool,1,&presentCmd); presentCmd=VK_NULL_HANDLE; }
    destroySwapObjects();
    if(pipeSwapResolve){ vkDestroyPipeline(g.device,pipeSwapResolve,nullptr); pipeSwapResolve=VK_NULL_HANDLE; }
    if(pipeBelowSwap){ vkDestroyPipeline(g.device,pipeBelowSwap,nullptr); pipeBelowSwap=VK_NULL_HANDLE; }
    if(pipeSwapPost){ vkDestroyPipeline(g.device, pipeSwapPost, nullptr); pipeSwapPost = VK_NULL_HANDLE; }
    if(swapRP){ vkDestroyRenderPass(g.device, swapRP, nullptr); swapRP = VK_NULL_HANDLE; }
    if(semAcquire){ vkDestroySemaphore(g.device, semAcquire, nullptr); semAcquire = VK_NULL_HANDLE; }
    if(fence){ vkDestroyFence(g.device, fence, nullptr); fence = VK_NULL_HANDLE; }
    swapchainReady = false;
    everPresented = false;
    swapOutOfDate = false;
}

bool Renderer::updateTargets(double fallbackMs){
    if(deferTargetResize) return true;
    auto& g=*gpu;
    if(!configureScale(W,H)){
        double fixed=tsValid ? lastPassMs[0] + (stagedPost ? lastPassMs[5]*0.6 : 0) : 0;
        adaptive.sample(tsValid ? lastGpuMs : fallbackMs,fixed,double(VW)/W);
    }
    // Poll infrequently, with a dead band to suppress allocator noise and
    // avoid resizing every frame on devices with shared system memory.
    if(g.hasMemoryBudget && ++budgetFrame % 120 == 0){
        vmaSetCurrentFrameIndex(g.allocator, budgetFrame);
        TargetPlan current{VW, VH, RW, RH, BW, BH, SH, stagedPost, !headless,layers};
        uint64_t budget = g.localTextureBudget(current.total(W, H));
        if(budget + 16 * textureMiB < autoBudget || budget > autoBudget + 32 * textureMiB)
            autoBudget = budget;
    }
    auto targets = targetPlan(W, H);
    if(targets.shadow != requestedShadow) setShadowSize(targets.shadow);
    if(targets.vw != VW || targets.vh != VH || targets.rw != RW || targets.rh != RH ||
       targets.bw != BW || targets.bh != BH || targets.staged != stagedPost || targets.clouds!=layers){
        if(!resizeTargets(W, H)) return false;
    }
    return true;
}

bool Renderer::presentFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    if(!gpu || !swapchainReady) return false;
    auto& g = *gpu;
    swapOutOfDate = false;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0), time);
    // Advance the CPU air column while the preceding offscreen draws run.
    // It only needs the last catchment budget. Mapped uploads and both
    // shoreline readbacks still occur after the fence.
    const double airStart=profileMs();
    advanceAtmosphere(advanceParticles ? dt : 0);
    const double waitStart=profileMs();
    if(vkWaitForFences(g.device, 1, &fence, VK_TRUE, UINT64_MAX) != VK_SUCCESS) return false;
    double elapsed=(!tsValid && submittedMs>0) ? profileMs()-submittedMs : 0;
    submittedMs=0;
    if(tsPending){
        if(breakdown) cpu.wait=profileMs()-waitStart;
        tsReadback();
        tsPending = false;
    }
    if(!updateTargets(elapsed)) return false;
    beginProfile();
    if(breakdown) cpu.start-=waitStart-airStart;
    consumeCoastTiles();
    consumeProbes();
    prepareDetail(cam);
    uploadActors();
    publishPores();
    double foliageStart=breakdown?profileMs():0;
    stepFoliage(time, dt);
    double beforeAcquire=breakdown?profileMs():0;
    if(breakdown) cpu.vegetation=beforeAcquire-foliageStart;
    uint32_t img = 0;
    VkResult r = vkAcquireNextImageKHR(g.device, swapchain, UINT64_MAX, semAcquire, VK_NULL_HANDLE, &img);
    if(breakdown) cpu.acquire=profileMs()-beforeAcquire;
    if(r == VK_ERROR_OUT_OF_DATE_KHR){ swapOutOfDate = true; return false; }
    if(r != VK_SUCCESS && r != VK_SUBOPTIMAL_KHR){
        fprintf(stderr, "[vk] vkAcquireNextImageKHR failed: %s\n", vkResultStr(r));
        return false;
    }
    bool suboptimal = (r == VK_SUBOPTIMAL_KHR);
    if(img >= swapFbs.size()){ swapOutOfDate = true; return false; }
    vkResetFences(g.device, 1, &fence);

    buildClipMatrices(cam);
    updateUboBuffers(cam, time, dt);
    prepareRayLighting(cam);

    // Upload the CPU UI overlay into uiStaging (copied to uiTex inside frameCmd).
    int uiRows = 0;
    if(uiImage && uiImage->dirty && uiImage->w == W && uiImage->h == H && uiStaging.mapped &&
       uiImage->pixels.size() >= (size_t)W*(size_t)H*4){
        uiRows = uiImage->dirtyRows > 0 ? std::min(H, uiImage->dirtyRows) : H;
        g.writeBuffer(uiStaging, uiImage->pixels.data(), (size_t)W * uiRows * 4);
        uiImage->dirty = false;
        uiImage->dirtyRows = 0;
    } else if(uiPixels && uiStaging.mapped){
        uiRows = H;
        g.writeBuffer(uiStaging, uiPixels, (size_t)W * H * 4);
    }

    if(breakdown) cpu.prepare=profileMs()-cpu.start-cpu.acquire;
    if(vkResetCommandBuffer(frameCmd, 0) != VK_SUCCESS) return false;
    VkCommandBufferBeginInfo bi{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO };
    bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
    if(vkBeginCommandBuffer(frameCmd, &bi) != VK_SUCCESS) return false;
    if(tsValid){
        vkCmdResetQueryPool(frameCmd, tsPool, 0, StampCount);
        tsWrite(frameCmd, 0);
    }
    if(advanceParticles){
        int nsub = swashSubstepsFor(dt);
        if(nsub<=0){ advanceFrameCatchment(dt); uploadCatchment(frameCmd); }
        if(nsub > 0){
            recordSwashCompute(frameCmd, time, dt, nsub);
            writeSceneSwashDescriptors();
        }
        if(coastBackend == 1) recordCoastTiles(frameCmd, time, dt);
    }
    tsWrite(frameCmd, 1);
    cmdUploadUi(frameCmd, uiRows);
    cmdScene(frameCmd, cam, time, dt, advanceParticles);
    cmdBloom(frameCmd);
    tsWrite(frameCmd, 5);
    cmdPostScene(frameCmd);
    mark(frameCmd,ScenePost);
    if(!pendingShotPath.empty()) cmdPostLdr(frameCmd);
    if(vkEndCommandBuffer(frameCmd) != VK_SUCCESS) return false;
    if(vkResetCommandBuffer(presentCmd,0)!=VK_SUCCESS || vkBeginCommandBuffer(presentCmd,&bi)!=VK_SUCCESS) return false;
    cmdPostSwap(presentCmd, img);
    tsWrite(presentCmd, 6);
    if(vkEndCommandBuffer(presentCmd)!=VK_SUCCESS) return false;
    if(breakdown) cpu.record=profileMs()-cpu.start-cpu.prepare-cpu.acquire;

    VkPipelineStageFlags waitStage = VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT;
    // Only final composition touches the acquired image. Let offscreen draws
    // run while it is busy. Both batches share the simulation readback fence.
    VkSubmitInfo si[2]{{VK_STRUCTURE_TYPE_SUBMIT_INFO},{VK_STRUCTURE_TYPE_SUBMIT_INFO}};
    si[0].commandBufferCount=1; si[0].pCommandBuffers=&frameCmd;
    si[1].waitSemaphoreCount=1; si[1].pWaitSemaphores=&semAcquire; si[1].pWaitDstStageMask=&waitStage;
    si[1].commandBufferCount=1; si[1].pCommandBuffers=&presentCmd;
    si[1].signalSemaphoreCount=1; si[1].pSignalSemaphores=&semRender[img];
    if(!tsValid) submittedMs=profileMs();
    r = vkQueueSubmit(g.queue, 2, si, fence);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] present vkQueueSubmit failed: %s\n", vkResultStr(r)); return false; }
    tsPending = tsValid;

    VkPresentInfoKHR pi{ VK_STRUCTURE_TYPE_PRESENT_INFO_KHR };
    pi.waitSemaphoreCount = 1; pi.pWaitSemaphores = &semRender[img];
    pi.swapchainCount = 1; pi.pSwapchains = &swapchain; pi.pImageIndices = &img;
    r = vkQueuePresentKHR(g.presentQueue ? g.presentQueue : g.queue, &pi);
    everPresented = true;
    if(r == VK_ERROR_OUT_OF_DATE_KHR || r == VK_SUBOPTIMAL_KHR || suboptimal){
        swapOutOfDate = true;
        return false;
    }
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] vkQueuePresentKHR failed: %s\n", vkResultStr(r)); return false; }
    return true;
}

} // namespace tl
