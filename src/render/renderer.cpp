#include "sim/checkpoint.h"
#include "physics/engine/timestep.h"
#include "render/renderer.h"
#include "render/grid_lod.h"
#include <cstdlib>
#include "core/params.h"
#include "core/precipitation.h"
#include "shaders_embedded.h"
#include "stb_image_write.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <chrono>
#include <algorithm>
#include <map>
#include <fstream>

namespace tl {

enum {
    U_CLIP0=0, U_CLIP1, U_CLIP2, U_CLIP3, U_CAMPOS, U_CAMRIGHT, U_CAMUP, U_CAMFWD,
    U_SUNDIR, U_SUNCOLOR, U_SUNVP0, U_SUNVP1, U_SUNVP2, U_SUNVP3,
    U_P0, U_P1, U_P2, U_P3, U_P4, U_P5, U_P6, U_P7, U_P8, U_P9, U_P10, U_P11, U_P12,
    U_P13, U_P14, U_P15, U_P16, U_P17, U_REFLVP0, U_REFLVP1, U_REFLVP2, U_REFLVP3, U_WAVE, U_P18 = U_WAVE + 23
};
static inline void set4(UboData& d, int idx, float x, float y, float z, float w){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=w; }
static inline void setRows(UboData& d, int base, const float rows[4][4]){
    for(int r=0;r<4;r++) for(int c=0;c<4;c++) d.f[base+r][c]=rows[r][c];
}
static inline void setVec4(UboData& d, int idx, float x, float y, float z){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=0; }

static const int SKY_W = 1024, SKY_H = 512;
// No floating ambient dust: type 0 = fine wind-lifted sand grains, type 1 = saltating sand,
// type 2 = breaking-wave spray droplets (emitted from the swash state), type 3 = footstep splash.
static const int DUST_COUNT = 300, SAND_COUNT = 1500, SPRAY_COUNT = 4000;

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
    deps[0].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT;
    deps[0].dstStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT;
    deps[0].dstAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT|VK_PIPELINE_STAGE_LATE_FRAGMENT_TESTS_BIT;
    deps[1].dstStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_VERTEX_SHADER_BIT|VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT|VK_PIPELINE_STAGE_TRANSFER_BIT;
    deps[1].srcAccessMask=VK_ACCESS_COLOR_ATTACHMENT_WRITE_BIT|VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].dstAccessMask=VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_TRANSFER_READ_BIT;
    VkRenderPassCreateInfo ci{ VK_STRUCTURE_TYPE_RENDER_PASS_CREATE_INFO };
    ci.attachmentCount=2; ci.pAttachments=atts; ci.subpassCount=1; ci.pSubpasses=&sub; ci.dependencyCount=2; ci.pDependencies=deps;
    VkRenderPass rp=VK_NULL_HANDLE; VKREQ(vkCreateRenderPass(g.device,&ci,nullptr,&rp)); return rp;
}
VkRenderPass makeDepthOnlyRP(Gpu& g, VkFormat depthFmt, VkImageLayout finalLayout){
    VkAttachmentDescription att{}; att.format=depthFmt; att.samples=VK_SAMPLE_COUNT_1_BIT;
    att.loadOp=VK_ATTACHMENT_LOAD_OP_CLEAR; att.storeOp=VK_ATTACHMENT_STORE_OP_STORE;
    att.stencilLoadOp=VK_ATTACHMENT_LOAD_OP_DONT_CARE; att.stencilStoreOp=VK_ATTACHMENT_STORE_OP_DONT_CARE;
    att.initialLayout=VK_IMAGE_LAYOUT_UNDEFINED; att.finalLayout=finalLayout;
    VkAttachmentReference depthRef{0, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL};
    VkSubpassDescription sub{}; sub.pipelineBindPoint=VK_PIPELINE_BIND_POINT_GRAPHICS; sub.pDepthStencilAttachment=&depthRef;
    VkSubpassDependency deps[2]{};
    deps[0].srcSubpass=VK_SUBPASS_EXTERNAL; deps[0].dstSubpass=0;
    deps[0].srcStageMask=VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT; deps[0].dstStageMask=VK_PIPELINE_STAGE_EARLY_FRAGMENT_TESTS_BIT;
    deps[0].dstAccessMask=VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT;
    deps[1].srcSubpass=0; deps[1].dstSubpass=VK_SUBPASS_EXTERNAL;
    deps[1].srcStageMask=VK_PIPELINE_STAGE_LATE_FRAGMENT_TESTS_BIT; deps[1].dstStageMask=VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_VERTEX_SHADER_BIT;
    deps[1].srcAccessMask=VK_ACCESS_DEPTH_STENCIL_ATTACHMENT_WRITE_BIT; deps[1].dstAccessMask=VK_ACCESS_SHADER_READ_BIT;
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

TargetPlan Renderer::targetPlan(int width, int height, int shadow) const {
    auto& p = Params::I();
    uint64_t user = uint64_t(std::clamp(p.get("render.textureMiB", 0), 0., 8192.) * textureMiB);
    uint64_t budget = user ? std::min(user, autoBudget) : autoBudget;
    if(!shadow) shadow = int(std::clamp(p.get("shadow.size", 2048), 512., 32768.));
    // Even disabled passes have valid descriptors and a minimal clear target.
    double reflection = p.get("refl.enabled", 1) > 0 ? std::clamp(p.get("refl.scale", 0.5), 0.25, 0.5) : 0;
    double bloom = p.get("post.bloom", 0.65) > 0 ? std::clamp(p.get("post.bloomScale", 0.5), 0.25, 0.5) : 0;
    auto plan = planTargets(width, height, std::min(adaptive.limit, p.get("render.scale", 1)),
                            reflection, bloom, shadow, budget);
    if(!hdr.image || W != width || H != height || VW != plan.vw || VH != plan.vh ||
       RW != plan.rw || RH != plan.rh || BW != plan.bw || BH != plan.bh || requestedShadow != plan.shadow){
        fprintf(stderr, "[vk] Texture estimate %llu MiB, budget %llu MiB (%s), scene %dx%d reflection %dx%d bloom %dx%d shadow %d%s\n",
            (unsigned long long)(plan.total(width, height) >> 20), (unsigned long long)(budget >> 20),
            gpu->hasMemoryBudget ? "VK_EXT_memory_budget" : "VMA estimate",
            plan.vw, plan.vh, plan.rw, plan.rh, plan.bw, plan.bh, plan.shadow,
            plan.total(width, height) > budget ? " (minimum targets exceed budget)" : "");
    }
    return plan;
}

bool Renderer::targetsReady() const {
    return shadowImg.view && hdr.view && ldrImg.view && depthImg.view && reflImg.view &&
           reflDepth.view && bloomA.view && bloomB.view && uiTex.view && uiStaging.mapped;
}

// ---------------------------------------------------------------- init / shutdown
bool Renderer::init(Gpu& g, World& w, int width, int height, const std::string& shot, bool headlessMode){
    fprintf(stderr,"[dbg] renderer.init start\n"); fflush(stderr);
    gpu=&g; world=&w; W=width; H=height; shotPath=shot; headless=headlessMode;
    const auto& limits = g.props.limits;
    if(width <= 0 || height <= 0 || width > (int)std::min(limits.maxFramebufferWidth, limits.maxImageDimension2D) ||
       height > (int)std::min(limits.maxFramebufferHeight, limits.maxImageDimension2D)){
        fprintf(stderr, "[vk] Unsupported output size %dx%d\n", width, height);
        return false;
    }
    autoBudget = g.localTextureBudget();
    adaptive = {};
    const auto plan = targetPlan(W, H);
    VW = plan.vw; VH = plan.vh; RW = plan.rw; RH = plan.rh; BW = plan.bw; BH = plan.bh;
    requestedShadow = plan.shadow;
    particleCount = DUST_COUNT + SAND_COUNT + SPRAY_COUNT;

    fprintf(stderr,"[dbg] createImages...\n"); fflush(stderr);
    createImages(W, H);
    if(!targetsReady()){
        fprintf(stderr, "[vk] Render target allocation failed. Try a smaller resolution.\n");
        return false;
    }
    if(!swashTex[0].image || !bedTex[0].image || !foamTex[0].image || !foamAuxTex[0].image || !shoreTex[0].image || !catchmentTex.image || !surfaceTex.image || !catchmentStaging.mapped || !matTex.image){
        fprintf(stderr,"[vk] FATAL: coast texture allocation failed\n"); return false;
    }
    for(int i=0;i<5;i++) if(!coastStage[i].handle){ fprintf(stderr,"[vk] FATAL: coast staging allocation failed (%d)\n", i); return false; }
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
        .add(30, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT).b);

    simLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    skyGenLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    bloomLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
    postLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(6, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(7, VK_DESCRIPTOR_TYPE_SAMPLER, VK_SHADER_STAGE_FRAGMENT_BIT)
        .add(8, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT).b);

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
        .add(15, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);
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
    postPipeLayout = g.createPipeLayout({postLayout});
    swashPipeLayout = g.createPipeLayout({swashLayout});
    shorePipeLayout = g.createPipeLayout({shoreLayout});
    tilePipeLayout = g.createPipeLayout({tileLayout});

    // UBO buffers (host visible, mapped)
    uboMain = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboReflect = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
    uboShadow = g.createBuffer(sizeof(UboData), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);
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
            qci.queryCount = 8;
            if(vkCreateQueryPool(g.device, &qci, nullptr, &tsPool) == VK_SUCCESS){
                tsValid = true;
                fprintf(stderr, "[perf] GPU timestamp queries enabled (%u bits, %.3f ns/tick)\n", tsBits, tsPeriodNs);
            }
        }
    }

    descPool = g.createPool(48, {
        {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, 64},
        {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER_DYNAMIC, 8},
        {VK_DESCRIPTOR_TYPE_SAMPLER, 32},
        {VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, 192},
        {VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, 48},
        {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 24},
    });
    fprintf(stderr,"[dbg] createDescriptorSets...\n"); fflush(stderr);
    createDescriptorSets();
    fprintf(stderr,"[dbg] createPipelines...\n"); fflush(stderr);
    createPipelines();
    fprintf(stderr,"[dbg] writeDescriptors...\n"); fflush(stderr);
    writeDescriptors();
    gpuCoastReady = pipeSwash && pipeShore && pipeCoastTiles && dsetSwash[0] && dsetShore[0] && dsetTiles && uboSwash.handle && uboShore.handle && uboFoam.handle && waveUbo.handle;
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
    di(hdr); di(depthImg); di(reflImg); di(reflDepth); di(bloomA); di(bloomB);
}

void Renderer::destroyImages(){
    if(!gpu) return;
    auto& g = *gpu;
    destroySizeDependentImages();
    auto di=[&](Img& i){ g.destroyImage(i); };
    di(heightTex); di(skyLut); di(shadowImg); di(dummy16); di(dummyR32); di(dummy8); di(swashElevTex); di(cloudNoiseTex); di(cloudShapeTex);
    di(matTex);
    for(int k=0;k<2;k++){ di(swashTex[k]); di(bedTex[k]); di(shoreTex[k]); di(foamTex[k]); di(foamAuxTex[k]); }
    di(catchmentTex); di(surfaceTex);
    g.destroyBuffer(catchmentStaging);
    for(int k=0;k<5;k++) g.destroyBuffer(coastStage[k]);
    g.destroyBuffer(footprintStaging);
    g.destroyBuffer(swReadBuf);
    g.destroyBuffer(probeBuffer);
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
    for(auto p:{pipeSky,pipeTerrain,pipeRock,pipeDepth,pipeOcean,pipeParticles,pipePost,pipeBloomPre,pipeBloomH,pipeBloomV,pipeSkyGen,pipeSim,pipeSwash,pipeShore,pipeCoastTiles,pipeFoliage,pipeFoliageDepth})
        if(p) vkDestroyPipeline(gpu->device,p,nullptr);
    for(auto rp:{shadowRP,reflRP,mainRP,ldrRP}) if(rp) vkDestroyRenderPass(gpu->device,rp,nullptr);
    for(auto fb:{fbShadow,fbRefl,fbMain,fbLdr}) if(fb) vkDestroyFramebuffer(gpu->device,fb,nullptr);
    for(auto l:{scenePipeLayout,simPipeLayout,skyGenPipeLayout,bloomPipeLayout,postPipeLayout,swashPipeLayout,shorePipeLayout,tilePipeLayout}) if(l) vkDestroyPipelineLayout(gpu->device,l,nullptr);
    for(auto l:{sceneLayout,simLayout,skyGenLayout,bloomLayout,postLayout,swashLayout,shoreLayout,tileLayout}) if(l) vkDestroyDescriptorSetLayout(gpu->device,l,nullptr);
    if(descPool) vkDestroyDescriptorPool(gpu->device,descPool,nullptr);
    if(tsPool) vkDestroyQueryPool(gpu->device, tsPool, nullptr);
    for(auto s:{sampClamp,sampSky,sampNoise,sampShadow}) if(s) vkDestroySampler(gpu->device,s,nullptr);
    for(auto* b:{&terrainVB,&terrainIB,&oceanVB,&oceanIB,&rockVB,&rockIB,&foliageVB,&foliageIB,&foliageNodeBuf,&foliagePlantBuf,&particlesBuf,&uboMain,&uboReflect,&uboShadow,&uboPost,&uboSky,&uboBloomPre,&uboBloomH,&uboBloomV,&uboSim,&uboSwash,&uboShore,&uboFoam,&waveUbo,&worldDataBuf})
        gpu->destroyBuffer(*b);
    destroyImages();
    gpu = nullptr;
}

void Renderer::createWindowImages(){
    auto& g = *gpu;
    uiTex = g.createImage((uint32_t)W, (uint32_t)H, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    uiStaging = g.createBuffer((VkDeviceSize)W*(VkDeviceSize)H*4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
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
    hdr = g.createImage(VW, VH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    depthImg = g.createImage(VW, VH, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    reflImg = g.createImage(RW, RH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    reflDepth = g.createImage(RW, RH, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    bloomA = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    bloomB = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    if(ldrImg.view) return; // only scene resolution changed
    ldrImg = g.createImage(W, H, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    createWindowImages();
}

void Renderer::createSizeFramebuffers(){
    auto& g = *gpu;
    fbRefl = makeFB(g, reflRP, {reflImg.view, reflDepth.view}, RW, RH);
    fbMain = makeFB(g, mainRP, {hdr.view, depthImg.view}, VW, VH);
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
    catchmentStaging = g.createBuffer(Grid::count*(sizeof(Grid::Snapshot)+sizeof(Grid::SurfaceState)),VK_BUFFER_USAGE_TRANSFER_SRC_BIT,
                                      VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    matTex = g.createImage(SHORE_NX, SHORE_NZ, VK_FORMAT_R8G8B8A8_UNORM,
                           VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    uploadWorldData();
    swashElevTex = g.createImage(SWASH_NX, SWASH_NZ, VK_FORMAT_R32_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    // Tileable procedural cloud noise volume (512^2 RGBA8): R=low fbm, G=mid fbm, B=inverted
    // Worley billows, A=fine detail. Generated once on CPU; sampled per-pixel (texture taps, not
    // noise octaves) by the sky shader so clouds stay crisp at native resolution.
    cloudNoiseTex = g.createImage(512, 512, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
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
    swReadBuf = g.createBuffer((VkDeviceSize)SWASH_NX * SWASH_NZ * 16ull, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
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
                                  VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        swTileShoreBuf[k] = g.createBuffer((VkDeviceSize)32 * 20 * 16,
                                  VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    }
    {
        const VkDeviceSize stageBytes = (VkDeviceSize)SWASH_NX * (VkDeviceSize)SWASH_NZ * 16ull;
        for(int k=0;k<5;k++) coastStage[k] = g.createBuffer(stageBytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    }
    footprintCpu.assign((size_t)FOOTPRINT_RES * FOOTPRINT_RES * 4, 0);
    footprintDirty = {};
    footprintStamps = 0;
    // 3D tileable cloud shape/detail volume (64^3 RGBA8): R=base fbm, G=mid fbm/billow,
    // B=inverted 3D Worley puffs, A=high-frequency erosion detail. Generated once on CPU.
    cloudShapeTex = g.createImage3D(64, 64, 64, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    sampClamp = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);
    sampShadow = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE,
                                 VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE,
                                 0, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, true);
    sampSky = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);
    sampNoise = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_REPEAT, 0.0f, VK_SAMPLER_ADDRESS_MODE_REPEAT);

    // upload zeros into dummy8 (transparent UI) and transition all dummies to sampled
    uint8_t zero8[4] = {0,0,0,0};
    Buf stg = g.createBuffer(4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    memcpy(stg.mapped, zero8, 4);
    Buf cloudStg = g.createBuffer((VkDeviceSize)512 * 512 * 4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(cloudStg.mapped) memcpy(cloudStg.mapped, nz.data(), (size_t)512 * 512 * 4);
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
    });
    g.destroyBuffer(stg);
    g.destroyBuffer(cloudStg);
    skyLut.layout = VK_IMAGE_LAYOUT_UNDEFINED;
}

void Renderer::createRenderPasses(){
    auto& g = *gpu;
    shadowRP = makeDepthOnlyRP(g, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    reflRP = makeColorDepthRP(g, VK_FORMAT_R16G16B16A16_SFLOAT, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, false, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL);
    mainRP = makeColorDepthRP(g, VK_FORMAT_R16G16B16A16_SFLOAT, VK_FORMAT_D32_SFLOAT, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, false, VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL);
    ldrRP = makeLdrRP(g, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL);
    fbShadow = makeFB(g, shadowRP, {shadowImg.view}, SH, SH);
    createSizeFramebuffers();
}

void Renderer::uploadWorldData(){
    auto& g = *gpu;
    WorldData wd{};
    for(int i=0;i<32 && i<(int)world->materials.size();i++) wd.mat[i] = world->materials[(size_t)i];
    for(int i=0;i<64 && i<(int)world->rocks.size();i++) wd.rock[i] = world->rocks[(size_t)i];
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

bool Renderer::streamPlanet(CameraState& cam, Checkpoint* session){
    if(!gpu || !world || !world->isPlanet || std::abs(cam.pos.x)<=96.0f) return false;
    const int shift = cam.pos.x>0 ? 1 : -1;
    const int64_t destination=world->planetSector+shift;
    const auto inPack=[](const auto& b){return b.held || b.stowed;};
    if(session){
        if(session->sectors.size()>=256 && !session->sectors.count(destination)) return false;
        captureSession(*session,cam,session->time);
    } else if(std::any_of(foliage.detached.begin(),foliage.detached.end(),inPack)) return false;
    auto& g = *gpu;
    if(vkDeviceWaitIdle(g.device)!=VK_SUCCESS || !world->loadSector(destination)) return false;
    if(session){
        // A plant remains harvested in its home sector even when the player
        // drops the item somewhere else. Transfer the actual body just once.
        std::vector<phys::fol::DetachedPart> pack;
        for(auto& b:session->items) if(inPack(b)){
            if(!b.transported) session->removed.push_back({b.plant,b.leaf,b.shape});
            b.transported=true;
            b.pos[0]-=shift*World::sectorWidth;
            pack.push_back(b);
        }
        std::erase_if(session->items,inPack);
        session->swapRegion(session->sectors[session->sector]);
        session->sector=world->planetSector;
        auto it=session->sectors.find(world->planetSector);
        if(it!=session->sectors.end()){
            session->swapRegion(it->second);
            session->sectors.erase(it);
        }
        session->items.insert(session->items.end(),pack.begin(),pack.end());
    }
    cam.pos.x -= shift*World::sectorWidth;
    uploadWorldData();
    // Terrain and ocean share their existing grid buffers. Only rock geometry
    // and its collision BVH change with the resident procedural records.
    g.destroyBuffer(rockVB);
    g.destroyBuffer(rockIB);
    generateMeshes(true);
    foliageAccum = 0;
    foliageRanges.clear();
    foliagePlantRange.clear();
    foliageIndexCount = 0;
    // Habitat selection must never see water or footprints from another sector.
    coast.reset();
    probes.clear();
    pendingProbes.clear();
    footprintStamps=0;
    initFoliage();
    if(session && !session->work.elevation.empty()) restoreTerrain(*session);
    else uploadHeightmap();
    g.destroyBuffer(particlesBuf);
    initParticles();
    std::fill(footprintCpu.begin(),footprintCpu.end(),0);
    footprintDirty = {0,0,FOOTPRINT_RES-1,FOOTPRINT_RES-1};
    footprintStamps = 0;
    g.immediateSubmit([&](VkCommandBuffer cmd){cmdUploadFootprints(cmd);});
    reactions.clear();
    swAudio = {};
    initSwash("beach",Params::I().getf("ocean.tide",0));
    if(session) restoreSession(*session);
    writeDescriptors();
    shadowDirty = true;
    return true;
}

void Renderer::restoreTerrain(const Checkpoint& session){
    // Generate base plants before applying slope edits. Otherwise rejection
    // sampling can shift plant indices and attach harvest records to new trees.
    if(session.work.elevation.empty()) return;
    for(auto [index,h]:session.work.elevation) world->heights.at(index)=h;
    uploadHeightmap();
}

void Renderer::uploadHeightmap(){
    auto& g = *gpu;
    size_t bytes = (size_t)World::HM * World::HM * sizeof(float);
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.writeBuffer(stg,world->heights.data(),bytes);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, heightTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={(uint32_t)World::HM,(uint32_t)World::HM,1};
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
        constexpr int tile=32;
        std::vector<float> y;
        if(!ocean){
            y.resize(size_t(nx)*nz);
            for(size_t n=0;n<y.size();++n) y[n]=world->heightAt(v[2*n],v[2*n+1]);
        }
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
                    else {
                        float ymin=y[lo/2], ymax=ymin;
                        for(int j=z;j<=z1;++j) for(int i=x;i<=x1;++i){
                            ymin=std::min(ymin,y[j*nx+i]);
                            ymax=std::max(ymax,y[j*nx+i]);
                        }
                        batch.y=0.5f*(ymin+ymax);
                        batch.halfY=0.5f*(ymax-ymin)+0.12f;
                    }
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
                else batch.error[l]=gridError(idx,first,v,y,nx)+(active ? 0.08f : 0.003f);
            }
        }
        return idx;
    };
    // ---- terrain grid (x in [-300,300], z in [-140,300]), refined to 0.5x0.55 m across the
    // whole swash/shoreline band so the piecewise-linear shoreline is no longer 1.36 m faceted.
    if(!rocksOnly){
        std::vector<float> xs = buildAxis(-300.0f, 300.0f, -136.0f, 136.0f, 0.50f, 1.16f, 8.0f);
        std::vector<float> zs = buildAxis(-140.0f, 300.0f, -28.0f, 48.0f, 0.55f, 1.17f, 8.0f);
        int NX = (int)xs.size(), NZ = (int)zs.size();
        std::vector<float> v; v.reserve((size_t)NX*NZ*2);
        for(int j=0;j<NZ;j++) for(int i=0;i<NX;i++){ v.push_back(xs[i]); v.push_back(zs[j]); }
        auto idx = gridIndices(NX, NZ, v, terrainBatches, false);
        terrainIndexCount=uint32_t((NX-1)*(NZ-1)*6);
        uploadMesh(terrainVB, terrainIB, v, idx);
    }
    // ---- ocean nonuniform grid: 1x0.70 m cells across the swash shoreline
    // (x +-140, z -72..20), coarsening to 20 km offshore and 300 m inland for storm tides.
    if(!rocksOnly){
        std::vector<float> xs = buildAxis(-20000.0f, 20000.0f, -140.0f, 140.0f, 1.00f, 1.07f, 1500.0f);
        std::vector<float> zs = buildAxis(-20000.0f, 300.0f, -72.0f, 20.0f, 0.70f, 1.075f, 1500.0f);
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
        generateRockMeshData(*world, v, idx);
        rockAudioMesh.build(v, idx, world->rocks, world->materials);
        // Consecutive rock triangles share a local bounding box. Small groups
        // also cover partial visibility of large outcrops.
        rockBatches.clear();
        for(uint32_t first = 0; first < idx.size(); ){
            uint32_t count = std::min<uint32_t>(3072, (uint32_t)idx.size() - first);
            float x0 = v[12*idx[first]], z0 = v[12*idx[first]+2], x1 = x0, z1 = z0;
            for(uint32_t j = first; j < first + count; ++j){
                float x = v[12*idx[j]], z = v[12*idx[j]+2];
                x0 = std::min(x0,x); x1 = std::max(x1,x);
                z0 = std::min(z0,z); z1 = std::max(z1,z);
            }
            rockBatches.push_back({first, count, (x0+x1)*0.5f, (z0+z1)*0.5f,
                                   (x1-x0)*0.5f, (z1-z0)*0.5f});
            first += count;
        }
        rockIndexCount=(uint32_t)idx.size();
        uploadMesh(rockVB, rockIB, v, idx);
        fprintf(stderr, "[tideline] meshes: terrain %u tris, ocean %u tris, rocks %u tris\n",
                terrainIndexCount/3, oceanIndexCount/3, rockIndexCount/3);
    }
}


// ---------------------------------------------------------------- procedural cellular foliage
void Renderer::initFoliage(){
    if(!gpu || !world) return;
    auto& P = Params::I();
    if(P.get("foliage.enabled", 1.0) <= 0.5){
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
    foliageWeather.cloudCover = P.getf("sky.clouds", 0.16f);
    foliageWeather.sunElevationRad = (double)P.getf("sun.elevation", 12.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunAzimuthRad = (double)P.getf("sun.azimuth", 0.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunIntensity = P.getf("sun.intensity", 1.0f);
    foliageWeather.seaLevel = P.getf("ocean.tide", 0.0f);
    foliageWeather.soilMoisture = 0.58;
    foliageWeather.saltSpray = 0.08;
    double density = std::max(0.0, (double)P.getf("foliage.density", 1.0f));
    int nGrass = (int)std::lround(110.0 * density);
    int nShrub = (int)std::lround(26.0 * density);
    int nPalm  = (int)std::lround(12.0 * density);
    int nPine  = (int)std::lround(16.0 * density);
    uint64_t rng = 0x9E3779B97F4A7C15ull ^ world->variation();
    if(world->isPlanet){
        const auto& c = world->site;
        foliageWeather.airTempC = c.annualTempC;
        foliageWeather.soilMoisture = std::clamp(c.annualRainM/(c.annualRainM+0.6),0.06,0.98);
        double growth = std::clamp(c.annualRainM+0.12,0.10,1.4) *
                        std::clamp((c.annualTempC+10.0)/19.0,0.0,1.0);
        nGrass = int(std::lround(nGrass*growth));
        nShrub = int(std::lround(nShrub*growth));
        nPalm = int(std::lround(nPalm*growth*std::clamp((c.annualTempC-15)/8,0.0,1.0)));
        nPine = int(std::lround(nPine*growth*std::clamp((25-c.annualTempC)/10,0.0,1.0)));
        rng ^= uint64_t(world->planetSector)*0xD37A11E5EED12345ull;
    }
    auto rnd = [&]() -> double {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return (double)((rng * 2685821657736338717ull) >> 32 & 0xFFFFFFu) / 16777216.0;
    };
    auto clearOfRocks = [&](float x, float z) -> bool {
        for(const auto& r : world->rocks){
            float dx = x - r.centerRad.x, dz = z - r.centerRad.z;
            float rx = std::max(0.5f, r.radiiRot.x) * 1.18f, rz = std::max(0.5f, r.radiiRot.z) * 1.18f;
            float d = (dx*dx)/(rx*rx) + (dz*dz)/(rz*rz);
            if(d < 1.0f) return false;
        }
        return true;
    };
    std::vector<phys::fol::PlantPlacement> placements;
    auto clearOfCameras = [&](float x, float z, float rad) -> bool {
        for(const auto& pre : world->presets){
            float dx = x - pre.x, dz = z - pre.z;
            if(dx*dx + dz*dz < rad*rad) return false;
        }
        return true;
    };
    auto sparse = [&](float x, float z, phys::fol::Species sp, float minDist) -> bool {
        for(const auto& pl : placements){
            if(pl.species != sp) continue;
            float dx = (float)pl.x - x, dz = (float)pl.z - z;
            if(dx*dx + dz*dz < minDist*minDist) return false;
        }
        return true;
    };
    auto tryPlace = [&](phys::fol::Species sp, int target, float sMin, float sMax, float hMin, float hMax, float slopeMax, float minDist, uint32_t seedBase){
        int placed = 0, tries = 0;
        while(placed < target && tries++ < target * 80){
            float x = -88.0f + 176.0f * (float)rnd();
            float s = sMin + (sMax - sMin) * (float)rnd();
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < hMin || h > hMax) continue;
            if(world->slope(x, z) > slopeMax) continue;
            if(!clearOfRocks(x, z)) continue;
            float camRad = (sp == phys::fol::Species::CoconutPalm) ? 2.2f : (sp == phys::fol::Species::DuneGrass ? 0.8f : 1.5f);
            if(!clearOfCameras(x, z, camRad)) continue;
            if(!sparse(x, z, sp, minDist)) continue;
            phys::fol::PlantPlacement pl;
            pl.species = sp; pl.x = x; pl.y = h + 0.03f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = seedBase + (uint32_t)(rnd() * 100000.0) + (uint32_t)placed * 17u;
            placements.push_back(pl);
            placed++;
        }
    };
    // dune-grass clumps (amphitropical tussocks): clustered distribution + scattered outliers
    {
        struct Cl { float x, s; };
        std::vector<Cl> clumps;
        int nClumps = std::max(4, nGrass / 6);
        for(int ci = 0; ci < nClumps; ++ci){
            for(int a = 0; a < 24; ++a){
                float x = -80.0f + 160.0f * (float)rnd();
                // two bands: incipient foredune (2..10 m) and main dune (12..38 m)
                float b = rnd();
                float s0 = (b < 0.42) ? (2.0f + 8.0f * (float)rnd()) : (12.0f + 26.0f * (float)rnd());
                float z0 = world->shoreZ(x) + s0;
                if(world->heightAt(x, z0) > 0.09f && clearOfRocks(x, z0) && clearOfCameras(x, z0, 0.8f)){ clumps.push_back({x, s0}); break; }
            }
        }
        int placed = 0, tries = 0;
        while(placed < nGrass && tries++ < nGrass * 100){
            float x, s;
            if(!clumps.empty() && (placed % 5 != 0)){
                const auto& c = clumps[(size_t)(rnd() * (double)clumps.size()) % clumps.size()];
                float ang = (float)(rnd() * 6.2831853);
                float rad = (float)(0.15 + 2.4 * std::pow(rnd(), 0.7));
                x = c.x + std::cos(ang) * rad;
                s = c.s + std::sin(ang) * rad * 0.7f;
            } else {
                x = -84.0f + 168.0f * (float)rnd();
                s = 2.0f + 32.0f * (float)rnd();
            }
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < 0.09f || h > 4.2f || world->slope(x, z) > 0.38f) continue;
            if(!clearOfRocks(x, z)) continue;
            if(!clearOfCameras(x, z, 0.8f)) continue;
            if(!sparse(x, z, phys::fol::Species::DuneGrass, 0.34f)) continue;
            phys::fol::PlantPlacement pl;
            pl.species = phys::fol::Species::DuneGrass; pl.x = x; pl.y = h + 0.025f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = 1001u + (uint32_t)(rnd() * 100000.0) + (uint32_t)placed * 17u;
            placements.push_back(pl); placed++;
        }
    }
    // sparse young pioneer clumps along the upper-beach / drift line (wrack line sea oats)
    {
        int placed = 0;
        for(float px = -82.0f; px <= 82.0f; px += 2.35f){
            if(placed > 74 || density < 0.2) break;
            float x = px + (float)(rnd() - 0.5) * 1.4f;
            float s = 1.9f + (float)rnd() * 3.6f;
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < 0.075f || h > 2.0f || world->slope(x, z) > 0.30f) continue;
            if(!clearOfRocks(x, z)) continue;
            if(!clearOfCameras(x, z, 0.6f)) continue;
            if(rnd() > 0.72) continue;
            phys::fol::PlantPlacement pl;
            pl.species = phys::fol::Species::DuneGrass; pl.x = x; pl.y = h + 0.025f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = 7001u + (uint32_t)(rnd() * 100000.0);
            pl.ageDays = 55.0 + rnd() * 38.0;
            placements.push_back(pl); placed++;
        }
    }
    tryPlace(phys::fol::Species::BeachShrub, nShrub, 4.0f, 44.0f, 0.20f, 6.0f, 0.34f, 1.3f, 2301u);
    tryPlace(phys::fol::Species::CoconutPalm, nPalm, 3.2f, 27.0f, 0.22f, 4.2f, 0.28f, 4.8f, 3701u);
    tryPlace(phys::fol::Species::CoastalPine, nPine, 8.0f, 95.0f, 0.8f, 24.0f, 0.78f, 3.6f, 5101u);
    foliage.initialize(placements, foliageWeather);
    if(P.get("ecology.enabled",1.0)>0.5) foliage.seedWildlife(world->seed,sceneQuery());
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

void Renderer::rebuildFoliageMesh(){
    if(!gpu || !world) return;
    auto& g = *gpu;
    if(foliageVB.handle){ g.destroyBuffer(foliageVB); foliageVB = Buf{}; }
    if(foliageIB.handle){ g.destroyBuffer(foliageIB); foliageIB = Buf{}; }
    foliageIndexCount = 0; foliageVertexCount = 0;
    if(foliage.plants.empty()){ foliageMeshVersion = foliage.structureVersion; return; }
    std::vector<float> v; std::vector<uint32_t> idx;
    v.reserve(1 << 18);
    // Group whole plants once by root position, avoiding a map lookup per triangle.
    struct RangeBuild {
        std::vector<uint32_t> tris, coarse, plantIds;
        std::vector<float> tubes[2];
        float minx = 1e9f, maxx = -1e9f, minz = 1e9f, maxz = -1e9f;
    };
    std::map<std::pair<int,int>, RangeBuild> buckets;
    uint32_t nodeBase = 0;
    const double PI2 = 6.283185307179586;
    auto addVert = [&](double px, double py, double pz, double nx, double ny, double nz, float u, float vv,
                       int node, int plant, float tissue, float ao) -> uint32_t {
        uint32_t id = (uint32_t)(v.size() / 12);
        v.push_back((float)px); v.push_back((float)py); v.push_back((float)pz);
        v.push_back((float)nx); v.push_back((float)ny); v.push_back((float)nz);
        v.push_back(u); v.push_back(vv);
        v.push_back((float)node); v.push_back((float)plant); v.push_back(tissue); v.push_back(ao);
        return id;
    };
    auto addQuadIdx = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d){
        idx.push_back(a); idx.push_back(b); idx.push_back(c);
        idx.push_back(b); idx.push_back(d); idx.push_back(c);
    };
    for(size_t pi = 0; pi < foliage.plants.size(); ++pi){
        const auto& p = foliage.plants[pi];
        const float px = (float)p.x, pz = (float)p.z;
        auto& cell = buckets[{(int)std::floor(px / 24.0f), (int)std::floor(pz / 24.0f)}];
        cell.plantIds.push_back(uint32_t(pi));
        cell.minx = std::min(cell.minx, px); cell.maxx = std::max(cell.maxx, px);
        cell.minz = std::min(cell.minz, pz); cell.maxz = std::max(cell.maxz, pz);
        idx.clear();
        size_t copied = 0;
        auto copySolidParts = [&]{
            cell.coarse.insert(cell.coarse.end(), idx.begin() + copied, idx.end());
            copied = idx.size();
        };
        for(size_t ni = 0; ni < p.nodes.size(); ++ni){
            const auto& n = p.nodes[ni];
            uint32_t gn = nodeBase + (uint32_t)ni;
            if(n.kind == phys::fol::NodeKind::Root) continue;
            if(n.kind == phys::fol::NodeKind::Stem || n.kind == phys::fol::NodeKind::Branch){
                auto& stream = cell.tubes[n.kind == phys::fol::NodeKind::Stem ? 0 : 1];
                stream.insert(stream.end(), {float(n.radiusBase), float(n.radiusTip), float(n.length),
                                             float(gn), float(pi)});
            } else if(n.kind == phys::fol::NodeKind::Leaf && n.leafIndex < p.leaves.size()){
                const auto& lf = p.leaves[(size_t)n.leafIndex];
                double L = lf.length, W = lf.width;
                auto addRibbon = [&](const std::vector<double>& lx, const std::vector<double>& ly, const std::vector<double>& lz,
                                     const std::vector<double>& rx, const std::vector<double>& ry, const std::vector<double>& rz,
                                     double nx, double ny, double nz, float tissue, float ao0, float ao1){
                    int ns = (int)lx.size();
                    if(ns < 2) return;
                    uint32_t base = (uint32_t)(v.size() / 12);
                    auto left = [&](int k){ return V3{(float)lx[k], (float)ly[k], (float)lz[k]}; };
                    auto right = [&](int k){ return V3{(float)rx[k], (float)ry[k], (float)rz[k]}; };
                    for(int ss = 0; ss < ns; ++ss){
                        float t = (float)ss / (float)(ns - 1);
                        float ao = ao0 + (ao1 - ao0) * t;
                        // Follow the curved midrib and give the edges a shallow rolled profile.
                        int a = std::max(0, ss - 1), b = std::min(ns - 1, ss + 1);
                        V3 along = left(b) + right(b) - left(a) - right(a);
                        V3 across = right(ss) - left(ss);
                        if(dot(across, across) < 1e-12f) across = right(a) - left(a);
                        V3 normal = cross(across, along);
                        normal = dot(normal, normal) > 1e-18f ? normalize(normal) : V3{(float)nx, (float)ny, (float)nz};
                        V3 roll = normalize(across) * (tissue == 2.0f ? 0.38f : 0.15f);
                        V3 ln = normalize(normal + roll), rn = normalize(normal - roll);
                        addVert(lx[ss], ly[ss], lz[ss], ln.x, ln.y, ln.z, 0.0f, t, (int)gn, (int)pi, tissue, ao);
                        addVert(rx[ss], ry[ss], rz[ss], rn.x, rn.y, rn.z, 1.0f, t, (int)gn, (int)pi, tissue, ao);
                    }
                    // The coarse index stream shares the original vertices, including roots,
                    // tips and their exact simulation node IDs. Keep solid geometry intact.
                    copySolidParts();
                    for(int ss = 0; ss < ns - 1; ss += 2){
                        uint32_t a = base + ss*2, b = base + std::min(ss + 2, ns - 1)*2;
                        cell.coarse.insert(cell.coarse.end(), {a, a+1, b, a+1, b+1, b});
                    }
                    for(int ss = 0; ss < ns - 1; ++ss)
                        addQuadIdx(base + ss*2, base + ss*2 + 1, base + ss*2 + 2, base + ss*2 + 3);
                    copied = idx.size();
                };
                if(lf.shape == phys::fol::LeafShape::GrassBlade){
                    // Bend along a circular arc to preserve blade length, with a stable
                    // twist about the local tangent. The node still drives sway and growth.
                    int ns = 5;
                    double turn = 0.38 + 0.87 * std::fmod((gn + 1) * 0.618033989, 1.0);
                    double twist = 2.0 * std::fmod((gn + 1) * 0.754877666, 1.0) - 1.0;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * W * (0.84 + 0.16 * std::sin(PI * t)) * std::pow(1.0 - t, 0.52);
                        double sn = std::sin(t * turn), cs = std::cos(t * turn);
                        double yy = L * sn / turn, zz = L * (cs - 1.0) / turn;
                        double theta = twist * (0.22 + 1.27 * t);
                        double wx = w * std::cos(theta), wz = w * std::sin(theta);
                        lx[k] = -wx; ly[k] = yy - wz * sn; lz[k] = zz - wz * cs;
                        rx[k] =  wx; ry[k] = yy + wz * sn; rz[k] = zz + wz * cs;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 2.0f, 0.55f, 1.0f);
                } else if(lf.shape == phys::fol::LeafShape::BroadLeaf){
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double prof = std::pow(std::sin(PI * std::max(0.02, std::min(0.98, t))), 0.72);
                        double w = 0.5 * W * prof;
                        double yy = t * L;
                        double zz = -0.10 * L * t * t + 0.025 * L * std::sin(PI * t);
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 1.0f, 0.62f, 1.0f);
                } else if(lf.shape == phys::fol::LeafShape::PalmFrond){
                    int ns = 7;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.030, L * 0.024) * (1.0 - 0.68 * t);
                        double yy = t * L;
                        double zz = -0.16 * L * t * t;
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 3.0f, 0.55f, 1.0f);
                    int nl = 18;
                    for(int k = 0; k < nl; ++k){
                        double t = 0.07 + 0.90 * ((double)k / (double)(nl - 1));
                        double prof = std::pow(std::sin(PI * std::max(0.05, std::min(0.95, t))), 0.52);
                        double ll = W * (0.55 + 0.12 * (k * 0.37 - std::floor(k * 0.37))) * prof;
                        double by = t * L;
                        double bz = -0.16 * L * t * t;
                        for(int side = -1; side <= 1; side += 2){
                            double dx = side * 0.95, dy = 0.38, dz = -0.22 - 0.42 * t;
                            double dl = std::sqrt(dx*dx + dy*dy + dz*dz);
                            dx /= dl; dy /= dl; dz /= dl;
                            double px = -dy, py = dx, pz = 0.0;
                            double pl = std::sqrt(px*px + py*py);
                            if(pl > 1e-5){ px /= pl; py /= pl; }
                            double bw = std::max(0.022, ll * 0.095);
                            std::vector<double> bx0, by0, bz0, bx1, by1, bz1;
                            const double ts[3] = {0.0, 0.45, 1.0};
                            const double ws[3] = {0.85, 0.75, 0.03};
                            for(int q = 0; q < 3; ++q){
                                double u = ts[q];
                                double cx = dx * ll * u;
                                double cy = by + dy * ll * u;
                                double cz = bz + dz * ll * u - 0.16 * ll * u * u;
                                double ww = bw * ws[q];
                                bx0.push_back(cx - px * ww); by0.push_back(cy - py * ww); bz0.push_back(cz);
                                bx1.push_back(cx + px * ww); by1.push_back(cy + py * ww); bz1.push_back(cz);
                            }
                            addRibbon(bx0, by0, bz0, bx1, by1, bz1, 0.0, 0.28, 0.96, 3.0f, 0.58f, 1.0f);
                        }
                    }
                } else if(lf.shape == phys::fol::LeafShape::PineCluster){
                    int nn = 8;
                    for(int k = 0; k < nn; ++k){
                        double ang = -1.35 + 2.70 * ((double)k / (double)(nn - 1));
                        double sx = std::sin(ang), cy = std::cos(ang);
                        double nl = L * (0.72 + 0.28 * std::cos(ang));
                        int ns = 2;
                        std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                        double sideX = cy, sideY = -sx * 0.7;
                        double sl = std::sqrt(sideX*sideX + sideY*sideY); sideX /= sl; sideY /= sl;
                        for(int q = 0; q < ns; ++q){
                            double t = (double)q / (double)(ns - 1);
                            double w = 0.5 * std::max(0.010, L * 0.050) * (1.0 - 0.78 * t);
                            double px = sx * nl * t;
                            double py = cy * nl * t * 0.82;
                            double pz = -0.10 * nl * t * t;
                            lx[q] = px - sideX * w; ly[q] = py - sideY * w; lz[q] = pz;
                            rx[q] = px + sideX * w; ry[q] = py + sideY * w; rz[q] = pz;
                        }
                        addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 4.0f, 0.5f, 1.0f);
                    }
                } else if(lf.shape == phys::fol::LeafShape::FlowerCluster){
                    // small stem + 4-5 open flowers (5 petals + yellow centre disc each)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.004, L * 0.045) * (1.0 - 0.5 * t);
                        lx[k] = -w; ly[k] = t * L; lz[k] = 0.0;
                        rx[k] = w; ry[k] = t * L; rz[k] = 0.0;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 1.0f, 0.7f, 1.0f);
                    int nf = 4;
                    double fr = std::max(0.034, W * 0.50);
                    for(int f = 0; f < nf; ++f){
                        double fa = f * 2.39996323 + L * 17.0;
                        double fx = std::cos(fa) * W * 0.34;
                        double fz = std::sin(fa) * W * 0.30 - 0.004;
                        double fy = L * (0.34 + 0.60 * ((double)f / (double)(nf - 1))) + (f & 1 ? 0.012 : -0.004);
                        double rr = fr * (0.82 + 0.22 * (double)((f * 7) % 5) / 5.0);
                        double phase = fa * 1.7;
                        for(int pidx = 0; pidx < 5; ++pidx){
                            double ang = phase + pidx * 6.283185307 / 5.0;
                            double dx = std::cos(ang), dy = std::sin(ang) * 0.92;
                            double px = -dy, py = dx;
                            double wx = rr * 0.24, wy = wx * 0.72;
                            double bx = fx + dx * rr * 0.13, by = fy + dy * rr * 0.13, bz = fz + 0.008;
                            double tx = fx + dx * rr, ty = fy + dy * rr, tz = fz + 0.012;
                            uint32_t vb0 = addVert(bx - px * wx * 0.55, by - py * wy * 0.55, bz,
                                                   0.0, 0.0, 1.0, 0.0f, 0.0f, (int)gn, (int)pi, 5.0f, 0.82f);
                            uint32_t vb1 = addVert(bx + px * wx * 0.55, by + py * wy * 0.55, bz,
                                                   0.0, 0.0, 1.0, 1.0f, 0.0f, (int)gn, (int)pi, 5.0f, 0.82f);
                            uint32_t vt0 = addVert(tx - px * wx * 0.16, ty - py * wy * 0.16, tz,
                                                   0.0, 0.0, 1.0, 0.25f, 1.0f, (int)gn, (int)pi, 5.0f, 1.0f);
                            uint32_t vt1 = addVert(tx + px * wx * 0.16, ty + py * wy * 0.16, tz,
                                                   0.0, 0.0, 1.0, 0.75f, 1.0f, (int)gn, (int)pi, 5.0f, 1.0f);
                            idx.push_back(vb0); idx.push_back(vb1); idx.push_back(vt0);
                            idx.push_back(vb1); idx.push_back(vt1); idx.push_back(vt0);
                        }
                        // yellow centre
                        double cr = rr * 0.24;
                        double cz = fz + 0.022;
                        uint32_t c0 = addVert(fx - cr, fy - cr, cz, 0,0,1, 0.25f, 0.25f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c1 = addVert(fx + cr, fy - cr, cz, 0,0,1, 0.75f, 0.25f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c2 = addVert(fx + cr, fy + cr, cz, 0,0,1, 0.75f, 0.75f, (int)gn, (int)pi, 9.0f, 1.0f);
                        uint32_t c3 = addVert(fx - cr, fy + cr, cz, 0,0,1, 0.25f, 0.75f, (int)gn, (int)pi, 9.0f, 1.0f);
                        addQuadIdx(c0, c1, c3, c2);
                    }
                } else if(lf.shape == phys::fol::LeafShape::SeedHead){
                    // culm + alternating grain spikelets (sea-oats panicle)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.004, W * 0.68) * (1.0 - 0.45 * t);
                        double yy = t * L;
                        double zz = -0.10 * L * t * t;
                        lx[k] = -w; ly[k] = yy; lz[k] = zz;
                        rx[k] = w; ry[k] = yy; rz[k] = zz;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 6.0f, 0.6f, 1.0f);
                    int nsp = 6;
                    for(int k = 0; k < nsp; ++k){
                        double t = 0.40 + 0.58 * ((double)k / (double)(nsp - 1));
                        double side = (k & 1) ? 1.0 : -1.0;
                        double by = t * L;
                        double bz = -0.10 * L * t * t;
                        double sl = L * 0.20 * (0.75 + 0.25 * std::sin(PI * t));
                        double dx = side * 0.75, dy = 0.45, dz = 0.10;
                        double dl = std::sqrt(dx*dx + dy*dy + dz*dz); dx/=dl; dy/=dl; dz/=dl;
                        double px = -dy * side, py = dx * side;
                        double ww = std::max(0.010, sl * 0.16);
                        double mx = dx * sl * 0.45, my = by + dy * sl * 0.45, mz = bz + dz * sl * 0.45;
                        double tx = dx * sl, ty = by + dy * sl, tz = bz + dz * sl;
                        (void)mx; (void)my; (void)mz;
                        uint32_t a0 = addVert(0 - px*ww*0.5, by - py*ww*0.5, bz, 0,0,1, 0.0f, 0.0f, (int)gn, (int)pi, 6.0f, 0.75f);
                        uint32_t a1 = addVert(0 + px*ww*0.5, by + py*ww*0.5, bz, 0,0,1, 1.0f, 0.0f, (int)gn, (int)pi, 6.0f, 0.75f);
                        uint32_t a2 = addVert(tx - px*ww*0.25, ty - py*ww*0.25, tz, 0,0,1, 0.2f, 1.0f, (int)gn, (int)pi, 6.0f, 1.0f);
                        uint32_t a3 = addVert(tx + px*ww*0.25, ty + py*ww*0.25, tz, 0,0,1, 0.8f, 1.0f, (int)gn, (int)pi, 6.0f, 1.0f);
                        idx.push_back(a0); idx.push_back(a1); idx.push_back(a2);
                        idx.push_back(a1); idx.push_back(a3); idx.push_back(a2);
                    }
                } else if(lf.shape == phys::fol::LeafShape::CoconutCluster){
                    // short stalk + low-poly coconuts (green/brown husk in shader)
                    int ns = 4;
                    std::vector<double> lx(ns), ly(ns), lz(ns), rx(ns), ry(ns), rz(ns);
                    for(int k = 0; k < ns; ++k){
                        double t = (double)k / (double)(ns - 1);
                        double w = 0.5 * std::max(0.02, L * 0.05) * (1.0 - 0.4 * t);
                        lx[k] = -w; ly[k] = -t * L * 0.25; lz[k] = 0.0;
                        rx[k] = w; ry[k] = -t * L * 0.25; rz[k] = 0.0;
                    }
                    addRibbon(lx, ly, lz, rx, ry, rz, 0.0, 0.0, 1.0, 0.0f, 0.45f, 0.65f);
                    int nnuts = 4;
                    double nutR = std::max(0.11, W * 0.44);
                    for(int n = 0; n < nnuts; ++n){
                        double ang = n * 1.7 + L * 11.0;
                        double rr = nutR * (0.82 + 0.20 * ((n * 3) % 4) / 4.0);
                        double cx = std::cos(ang) * nutR * 0.85;
                        double cz = std::sin(ang) * nutR * 0.70;
                        double cy = -L * (0.24 + 0.26 * (double)n / (double)(nnuts - 1)) - rr * 0.65;
                        int slices = 6, stacks = 4;
                        uint32_t base = (uint32_t)(v.size() / 12);
                        for(int st = 0; st <= stacks; ++st){
                            double th = PI * (double)st / (double)stacks;
                            double sy = std::cos(th), sr = std::sin(th);
                            for(int sl = 0; sl <= slices; ++sl){
                                double ph = 6.283185307 * (double)sl / (double)slices;
                                double nx = sr * std::cos(ph), ny = sy, nz = sr * std::sin(ph);
                                addVert(cx + nx * rr, cy + ny * rr * 1.08, cz + nz * rr * 0.90,
                                        nx, ny, nz, (float)sl / (float)slices, (float)st / (float)stacks,
                                        (int)gn, (int)pi, 7.0f, 0.58f + 0.38f * (float)st / (float)stacks);
                            }
                        }
                        for(int st = 0; st < stacks; ++st) for(int sl = 0; sl < slices; ++sl){
                            uint32_t i0 = base + (uint32_t)(st * (slices + 1) + sl);
                            uint32_t i1 = i0 + 1;
                            uint32_t i2 = base + (uint32_t)((st + 1) * (slices + 1) + sl);
                            uint32_t i3 = i2 + 1;
                            addQuadIdx(i0, i1, i2, i3);
                        }
                    }
                } else if(lf.shape == phys::fol::LeafShape::PineCone){
                    int ncones = 3;
                    for(int c = 0; c < ncones; ++c){
                        double side = (c == 0) ? 0.0 : ((c == 1) ? -1.0 : 1.0);
                        double cx = side * W * 0.36;
                        double cy = L * 0.10;
                        double cz = 0.0;
                        double cl = L * 0.55;
                        double cw = std::max(0.028, W * 0.42);
                        double ph = c * 1.9 + L * 9.0;
                        int slices = 5;
                        uint32_t botI = addVert(cx, cy, cz, 0, -1, 0, 0.5f, 0.0f, (int)gn, (int)pi, 8.0f, 0.55f);
                        uint32_t topI = addVert(cx, cy + cl, cz, 0, 1, 0, 0.5f, 1.0f, (int)gn, (int)pi, 8.0f, 0.95f);
                        uint32_t ringBase = (uint32_t)(v.size() / 12);
                        for(int sl = 0; sl <= slices; ++sl){
                            double ph2 = 6.283185307 * (double)sl / (double)slices + ph;
                            double nx = std::cos(ph2), nz = std::sin(ph2);
                            addVert(cx + nx * cw, cy + cl * 0.45, cz + nz * cw, nx, 0.25, nz,
                                    (float)sl / (float)slices, 0.45f, (int)gn, (int)pi, 8.0f, 0.85f);
                        }
                        for(int sl = 0; sl < slices; ++sl){
                            uint32_t r0 = ringBase + (uint32_t)sl, r1 = r0 + 1;
                            idx.push_back(botI); idx.push_back(r0); idx.push_back(r1);
                            idx.push_back(r0); idx.push_back(topI); idx.push_back(r1);
                        }
                    }
                }
            }
        }
        copySolidParts();
        cell.tris.insert(cell.tris.end(), idx.begin(), idx.end());
        nodeBase += (uint32_t)p.nodes.size();
    }
    // Pack full-detail cells contiguously, followed by coarse cells in the same
    // order, so adjacent visible cells of the same LOD can share one draw.
    foliageRanges.clear();
    foliagePlantRange.resize(foliage.plants.size());
    idx.clear();
    size_t total = 0;
    for(const auto& [key, cell] : buckets) total += cell.tris.size() + cell.coarse.size();
    idx.reserve(total);
    for(const auto& [key, cell] : buckets){
        FoliageDrawRange dr;
        dr.first = (uint32_t)idx.size();
        dr.count = (uint32_t)cell.tris.size();
        idx.insert(idx.end(), cell.tris.begin(), cell.tris.end());
        dr.cx = 0.5f * (cell.minx + cell.maxx);
        dr.cz = 0.5f * (cell.minz + cell.maxz);
        float dx = cell.maxx - cell.minx, dz = cell.maxz - cell.minz;
        dr.radius = 0.5f * std::sqrt(dx*dx + dz*dz) + 11.0f;
        dr.plantRadius = dr.radius;
        for(auto pi : cell.plantIds) foliagePlantRange[pi] = uint32_t(foliageRanges.size());
        foliageRanges.push_back(dr);
    }
    foliageIndexCount = (uint32_t)idx.size();
    size_t range = 0;
    for(const auto& [key, cell] : buckets){
        auto& dr = foliageRanges[range++];
        dr.coarseFirst = (uint32_t)idx.size();
        dr.coarseCount = (uint32_t)cell.coarse.size();
        idx.insert(idx.end(), cell.coarse.begin(), cell.coarse.end());
    }
    // The same two ring meshes cover every tree, fallen limb and constructed
    // part. A 20-byte instance record points to the original animated node.
    for(int kind = 0; kind < 2; ++kind){
        int sides = kind == 0 ? 7 : 5;
        uint32_t base = uint32_t(v.size() / 12);
        for(int ring = 0; ring < 2; ++ring){
            for(int side = 0; side <= sides; ++side){
                double angle = PI2 * side / sides;
                double x = std::cos(angle), z = std::sin(angle);
                addVert(x, ring, z, x, 0, z, float(side)/sides, ring * 1.1f,
                        0, 0, -1.0f, 0.62f + 0.38f * ring);
            }
        }
        tubeIndexFirst[kind] = uint32_t(idx.size());
        for(int side = 0; side < sides; ++side){
            uint32_t a = base + side, b = a + sides + 1;
            addQuadIdx(a, a+1, b, b+1);
        }
        tubeIndexCount[kind] = uint32_t(idx.size()) - tubeIndexFirst[kind];
    }
    foliageVertexCount = uint32_t(v.size() / 12);
    foliageInstanceOffset = v.size() * sizeof(float);
    v.insert(v.end(), 5, 0.0f); // instance zero for ordinary leaf geometry
    uint32_t nextInstance = 1;
    for(int kind = 0; kind < 2; ++kind){
        range = 0;
        for(const auto& [key, cell] : buckets){
            auto& dr = foliageRanges[range++];
            const auto& stream = cell.tubes[kind];
            dr.tubeFirst[kind] = nextInstance;
            dr.tubeCount[kind] = uint32_t(stream.size() / 5);
            nextInstance += dr.tubeCount[kind];
            foliageIndexCount += dr.tubeCount[kind] * tubeIndexCount[kind];
            v.insert(v.end(), stream.begin(), stream.end());
        }
    }
    fprintf(stderr, "[foliage] %u stem and branch instances, %u bytes each\n", nextInstance - 1, 20u);
    size_t vbBytes = v.size() * sizeof(float), ibBytes = idx.size() * sizeof(uint32_t);
    foliageVB = g.createBuffer(vbBytes, VK_BUFFER_USAGE_VERTEX_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    foliageIB = g.createBuffer(ibBytes, VK_BUFFER_USAGE_INDEX_BUFFER_BIT | VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    g.uploadToBuffer(foliageVB, v.data(), vbBytes);
    g.uploadToBuffer(foliageIB, idx.data(), ibBytes);
    foliageMeshVersion = foliage.structureVersion;
}

void Renderer::uploadFoliageBuffers(){
    if(!gpu || !foliageReady) return;
    auto& g = *gpu;
    size_t nn = foliage.snapshot.nodes.size(), np = foliage.snapshot.plants.size();
    if(nn == 0 || np == 0) return;
    if((uint32_t)nn > foliageNodeCap || (uint32_t)np > foliagePlantCap){
        uint32_t ncap = std::max(2048u, foliageNodeCap); while(ncap < nn) ncap *= 2;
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
    if(foliageNodeBuf.mapped) g.writeBuffer(foliageNodeBuf, foliage.snapshot.nodes.data(), nn * sizeof(phys::fol::FoliageGpuNode));
    if(foliagePlantBuf.mapped) g.writeBuffer(foliagePlantBuf, foliage.snapshot.plants.data(), np * sizeof(phys::fol::FoliageGpuPlant));
}

int Renderer::harvestNear(float x, float z, float vx, float vz){
    if(!gpu || !world || !foliageReady) return -1;
    int shape = foliage.harvestNearest((double)x, (double)z, (double)vx, (double)vz);
    // Only the CPU snapshot is safe to update from input handling. The
    // previous draw can still be reading the mapped foliage buffers.
    if(shape >= 0) shadowDirty = true;
    return shape;
}

static Precipitation scenePrecipitation(const phys::fol::FoliageWeather& weather){
    return precipitation(Params::I(), float(weather.rainRate / Precipitation::maxFlux), float(weather.airTempC));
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
    reactions.clear();
    foliage.motion.strongest = {};
    if(!gpu || !world || !foliageReady) return;
    auto& P = Params::I();
    static_cast<phys::SceneQuery&>(foliageWeather) = sceneQuery();
    if(P.get("foliage.enabled", 1.0) <= 0.5) return;
    // Live parameters always reflected; external weather supplies temperature/humidity/rain/soil.
    foliageWeather.windSpeed = P.getf("wind.speed", 4.5f) * P.getf("foliage.windResponse", 1.0f);
    foliageWeather.windDirRad = P.getf("wind.angle", 0.0f);
    foliageWeather.cloudCover = P.getf("sky.clouds", 0.16f);
    foliageWeather.sunElevationRad = (double)P.getf("sun.elevation", 12.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunAzimuthRad = (double)P.getf("sun.azimuth", 0.0f) * 3.14159265358979323846 / 180.0;
    foliageWeather.sunIntensity = P.getf("sun.intensity", 1.0f);
    foliageWeather.seaLevel = P.getf("ocean.tide", 0.0f);
    if(swAudio.valid){
        // new-engine coastal solver readback (foam/shore flow/wave energy) drives airborne salt
        // deposition and root-zone wetting seen by the botany engine.
        foliageWeather.saltSpray = std::min(0.9, std::max(0.0, (double)foliageWeather.saltSpray + 0.16 * swAudio.foam + 0.035 * swAudio.waveEnergy));
        foliageWeather.soilMoisture = std::min(1.0, std::max(0.06, (double)foliageWeather.soilMoisture + 0.10 * swAudio.foam + 0.02 * (double)std::min(swAudio.shoreFlow, 2.0f)));
    }
    foliageWeather.time = time;
    double growth = std::max(0.0, (double)P.getf("foliage.growth", 1.0f));
    // Cellular growth and rigid contacts run on independent fixed clocks.
    const int plantsDue = phys::consumeTicks(foliageAccum,dt,0.05,5);
    if(plantsDue){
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
        if(catchment.activeWeather() && !foliage.plants.empty()){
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
                double base=local.soilMoisture<0 ? foliageWeather.soilMoisture : local.soilMoisture;
                local.soilMoisture=std::min(1.0,base+(1-base)*c.soil/Grid::soilCapacity);
                local.saltMul=std::min(2.2,local.saltMul+c.brine/(35*Grid::soilCapacity));
            }
            localsPtr=&foliageLocals;
        }
        auto localWeather = foliageWeather;
        const auto precip = scenePrecipitation(foliageWeather);
        localWeather.rainRate = precip.liquid() * Precipitation::maxFlux;
        localWeather.airTempC = precip.airTempC;
        for(int tick=0;tick<plantsDue;++tick){
            localWeather.time = time - foliageAccum - (plantsDue-tick-1)*0.05;
            foliage.stepPlants(0.05,localWeather,growth,localsPtr,&detailView);
        }
        foliage.updateSnapshot();
    }
    const bool structureChanged = foliage.structureVersion != foliageMeshVersion;
    // Construction and planting can change node indices between growth ticks.
    if(foliage.structureVersion != foliageMeshVersion){
        rebuildFoliageMesh();
        shadowDirty = true;
    }
    foliage.stepDetached(dt,foliageWeather);
    for (const auto& part : foliage.detached) {
        const auto& j = part.waterReaction;
        if (j.x*j.x+j.z*j.z>1e-14 || part.entryImpulse>0)
            reactions.push_back({part.pos[0],part.pos[2],j.x,j.z,part.entryImpulse});
    }
    if(!foliage.detached.empty()){
        foliage.updateDetachedTransforms();
        // A carried or dropped organ can travel beyond its parent cell's bounds.
        for(auto& range : foliageRanges) range.radius = range.plantRadius;
        for(const auto& part : foliage.detached){
            if(part.stowed || part.plant >= foliagePlantRange.size()) continue;
            auto& range = foliageRanges[foliagePlantRange[part.plant]];
            float distance = std::hypot(float(part.pos[0])-range.cx, float(part.pos[2])-range.cz);
            range.radius = std::max(range.radius, distance + 1.0f);
        }
    }
    if(plantsDue || structureChanged || !foliage.detached.empty()) uploadFoliageBuffers();
}

void Renderer::initParticles(){
    auto& g = *gpu;
    struct PData { float a[4]; float b[4]; };
    std::vector<PData> ps(particleCount);
    RNG rng(0xC0FFEEu ^ world->variation());
    for(int i=0;i<particleCount;i++){
        if(i < DUST_COUNT){
            // Fine wind-lifted sand grains: start just above the beach surface near the view.
            float x = rng.range(-24,24), z = rng.range(0,34);
            float bed = std::max(world->heightAt(x,z), 0.02f);
            ps[i].a[0]=x; ps[i].a[1]=bed + rng.range(0.02f,0.35f); ps[i].a[2]=z; ps[i].a[3]=rng.range(0.0006f, 0.0016f);
            ps[i].b[0]=0.2f; ps[i].b[1]=0.1f; ps[i].b[2]=0.1f; ps[i].b[3]=0.0f;
        } else if(i < DUST_COUNT + SAND_COUNT){
            // Saltating sand grains hopping along the ground.
            float x = rng.range(-22,22), z = rng.range(-2,30);
            float bed = std::max(world->heightAt(x,z), 0.02f);
            ps[i].a[0]=x; ps[i].a[1]=bed + 0.015f; ps[i].a[2]=z; ps[i].a[3]=rng.range(0.0007f, 0.0019f);
            ps[i].b[0]=0.4f; ps[i].b[1]=rng.range(0.0f,0.4f); ps[i].b[2]=0.0f; ps[i].b[3]=1.0f;
        } else {
            // Wave spray droplets: dead below the bed on start-up, respawned from the simulated
            // breaking/foam state by the compute kernel (no analytic shoreline placement).
            float x = rng.range(-40,40), z = rng.range(-6,30);
            ps[i].a[0]=x; ps[i].a[1]=-100.0f; ps[i].a[2]=z; ps[i].a[3]=rng.range(0.004f, 0.016f);
            ps[i].b[0]=0.0f; ps[i].b[1]=0.0f; ps[i].b[2]=0.0f; ps[i].b[3]=2.0f;
        }
    }
    particlesBuf = g.createBuffer(ps.size()*sizeof(PData), VK_BUFFER_USAGE_STORAGE_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    g.uploadToBuffer(particlesBuf, ps.data(), ps.size()*sizeof(PData));
}

void Renderer::createDescriptorSets(){
    auto& g = *gpu;
    auto alloc=[&](VkDescriptorSetLayout l){ return g.allocSet(descPool, l); };
    dsetShadow = alloc(sceneLayout);
    dsetReflect = alloc(sceneLayout);
    dsetMain = alloc(sceneLayout);
    dsetSim = alloc(simLayout);
    dsetSky = alloc(skyGenLayout);
    dsetBloomPre = alloc(bloomLayout);
    dsetBloomH = alloc(bloomLayout);
    dsetBloomV = alloc(bloomLayout);
    dsetPost = alloc(postLayout);
    dsetSwash[0] = alloc(swashLayout);
    dsetSwash[1] = alloc(swashLayout);
    dsetShore[0] = alloc(shoreLayout);
    dsetShore[1] = alloc(shoreLayout);
    dsetTiles = alloc(tileLayout);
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
        writeImg(g, ds, 6, dummy16.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 7, sampSky);
        writeImg(g, ds, 8, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 9, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 10, particlesBuf, VK_WHOLE_SIZE);
        writeImg(g, ds, 11, footprintImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 13, cloudNoiseTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 14, matTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 15, shoreTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 16, worldDataBuf, sizeof(WorldData));
        writeImg(g, ds, 17, cloudShapeTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 18, sampNoise);
        writeImg(g, ds, 19, catchmentTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 20, surfaceTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 30, sampShadow);
        writeImg(g, ds, 25, foamTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 26, foamAuxTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 27, dummy16.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        if(foliageNodeBuf.handle) writeSsbo(g, ds, 28, foliageNodeBuf, VK_WHOLE_SIZE);
        if(foliagePlantBuf.handle) writeSsbo(g, ds, 29, foliagePlantBuf, VK_WHOLE_SIZE);
    };
    writeScene(dsetShadow, uboShadow, dummy16.view);
    writeScene(dsetReflect, uboReflect, dummy16.view);
    writeScene(dsetMain, uboMain, reflForMain);

    writeUbo(g, dsetSim, 0, uboSim);
    writeSsbo(g, dsetSim, 1, particlesBuf, VK_WHOLE_SIZE);
    writeImg(g, dsetSim, 2, heightTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeSampler(g, dsetSim, 3, sampClamp);
    writeImg(g, dsetSim, 4, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 5, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);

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

    writeUbo(g, dsetPost, 0, uboPost);
    writeSampler(g, dsetPost, 1, sampClamp);
    writeImg(g, dsetPost, 2, hdr.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetPost, 3, bloomA.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetPost, 4, uiTex.view ? uiTex.view : dummy8.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetPost, 5, cloudNoiseTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetPost, 6, cloudShapeTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeSampler(g, dsetPost, 7, sampNoise);
    writeImg(g, dsetPost, 8, skyLut.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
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
        writeImg(g, ds, 27, dummy16.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    };
    upd(dsetShadow); upd(dsetReflect); upd(dsetMain);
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
    upd(dsetShadow); upd(dsetReflect); upd(dsetMain);
    writeFoamSceneDescriptors();
    writeImg(g, dsetSim, 4, swashTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 5, bedTex[cur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
}

void Renderer::createPipelines(){
    auto& g = *gpu;
    auto mod=[&](const uint32_t* words, uint32_t count){ return g.createShader(words, count); };
    VkShaderModule sSkyGen = mod(SPV_sky_gen, SPV_sky_gen_size);
    VkShaderModule sSkyVS = mod(SPV_sky_vs, SPV_sky_vs_size), sSkyFS = mod(SPV_sky_fs, SPV_sky_fs_size);
    VkShaderModule sTerrVS = mod(SPV_terrain_vs, SPV_terrain_vs_size), sTerrFS = mod(SPV_terrain_fs, SPV_terrain_fs_size);
    VkShaderModule sOceanVS = mod(SPV_ocean_vs, SPV_ocean_vs_size), sOceanFS = mod(SPV_ocean_fs, SPV_ocean_fs_size);
    VkShaderModule sRockVS = mod(SPV_rock_vs, SPV_rock_vs_size), sRockFS = mod(SPV_rock_fs, SPV_rock_fs_size);
    VkShaderModule sDepthVS = mod(SPV_depth_vs, SPV_depth_vs_size), sDepthFS = mod(SPV_depth_fs, SPV_depth_fs_size);
    VkShaderModule sPartSim = mod(SPV_particles_sim, SPV_particles_sim_size);
    VkShaderModule sPartVS = mod(SPV_particles_vs, SPV_particles_vs_size), sPartFS = mod(SPV_particles_fs, SPV_particles_fs_size);
    VkShaderModule sBloomPre = mod(SPV_bloom_pre, SPV_bloom_pre_size), sBloomH = mod(SPV_bloom_h, SPV_bloom_h_size), sBloomV = mod(SPV_bloom_v, SPV_bloom_v_size);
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

    pipeSky = g.makeGraphics(mainRP, scenePipeLayout, sSkyVS, "sky_vs_main", sSkyFS, "sky_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, false, VK_COMPARE_OP_LESS_OR_EQUAL, VK_CULL_MODE_NONE, 1, true);
    pipeTerrain = g.makeGraphics(mainRP, scenePipeLayout, sTerrVS, "terrain_vs_main", sTerrFS, "terrain_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeRock = g.makeGraphics(mainRP, scenePipeLayout, sRockVS, "rock_vs_main", sRockFS, "rock_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeDepth = g.makeGraphics(shadowRP, scenePipeLayout, sDepthVS, "depth_vs_main", sDepthFS, "depth_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 0, true);
    pipeOcean = g.makeGraphics(mainRP, scenePipeLayout, sOceanVS, "ocean_vs_main", sOceanFS, "ocean_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 1, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeParticles = g.makeGraphics(mainRP, scenePipeLayout, sPartVS, "particles_vs_main", sPartFS, "particles_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_STRIP, 1, true, false, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipePost = g.makeGraphics(ldrRP, postPipeLayout, sPostVS, "post_vs_main", sPostFS, "post_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false);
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

    for(auto m:{sSkyGen,sSkyVS,sSkyFS,sTerrVS,sTerrFS,sOceanVS,sOceanFS,sRockVS,sRockFS,sDepthVS,sDepthFS,sPartSim,sPartVS,sPartFS,sBloomPre,sBloomH,sBloomV,sPostVS,sPostFS,sSwash,sShore,sTiles,sFolVS,sFolFS,sFolDepthFS})
        if(m) vkDestroyShaderModule(g.device, m, nullptr);
}

// ---------------------------------------------------------------- UBO building
void Renderer::buildClipMatrices(const CameraState& cam){
    auto& P = Params::I();
    seaLevel = (float)P.get("ocean.tide", 0.0);
    V3 fwd, right, up; World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
    float fov = radians(cam.fovDeg);
    float aspect = (float)W/(float)H;
    M4 proj = perspective(fov, aspect, 0.15f, 30000.0f);
    M4 view = lookAt(cam.pos, cam.pos + fwd, up);
    M4 clip = proj * view;
    matRows(clip, clipMain);
    M4 mirror = mirrorY(seaLevel);
    M4 clipR = proj * (view * mirror);
    matRows(clipR, clipRefl);
    // Reflection pass clip: shift clip z by -D*(wp.y - seaLevel) so submerged terrain/rocks
    // mirrored above the water plane fail the far clip (z>w) and do not occlude the reflection;
    // x/y/w rows are unchanged so the projective water lookup stays exact.
    {
        const float clipD = 0.25f;
        clipRefl[2][1] -= clipD;
        clipRefl[2][3] += clipD * seaLevel;
    }

    // sun / shadow camera
    double el = P.get("sun.elevation", 2.35), az = P.get("sun.azimuth", -9.0);
    lightDir = World::sunDirection(el, az);
    float inten = (float)P.get("sun.intensity", 14.0);
    sunDirIntensity = { lightDir.x, lightDir.y, lightDir.z, inten };
    sunColor = { (float)P.get("sun.color.r", 1.0), (float)P.get("sun.color.g", 1.0), (float)P.get("sun.color.b", 1.0), 1.0f };
    // Keep sampling the same light projection until the shadow map is redrawn.
    // Snap the camera focus in metres to avoid invalidating the cache every step.
    V3 focus{std::round((cam.pos.x + fwd.x*8.0f)/4)*4, 0,
             std::round((cam.pos.z + fwd.z*8.0f)/4)*4};
    float key[5] = {(float)el, (float)az, focus.x, focus.z, (float)SH};
    for(int k=0;k<5;k++) if(key[k] != shadowKey[k]){ shadowKey[k] = key[k]; shadowDirty = true; }
    if(!shadowDirty) return;
    focus.y = world->heightAt(focus.x, focus.z) + 0.45f;
    V3 eye = focus + lightDir * 120.0f;
    M4 viewS = lookAt(eye, focus, lightDir.y > 0.999f ? V3{0,0,1} : V3{0,1,0});
    M4 projS = ortho(-28.0f, 28.0f, -28.0f, 28.0f, 1.0f, 280.0f);
    M4 clipS = projS * viewS;
    matRows(clipS, clipShadow);
}

// RGB atmospheric transmittance of direct sunlight: 10-band CIE-1931 CMF-integrated spectral
// integration through the layered atmosphere (Rayleigh N2/O2, humid marine + free-troposphere +
// Junge aerosol, ozone Chappuis), with the SAME band tables/weights as shaders/sky_gen.slang.
// Surfaced to shaders via U_P8.yzw.
static void sunTransmittanceCpu(const V3& dir, double haze, float out[3]){
    out[0]=out[1]=out[2]=0.0f;
    if(dir.y <= 0.0) return;
    const double R = 6371000.0, TOP = 100000.0;
    const double sr[10] = { 4.180206e-05, 3.161914e-05, 2.435654e-05, 1.906446e-05, 1.513474e-05,
                            1.216736e-05, 9.728333e-06, 7.625971e-06, 5.799017e-06, 4.306848e-06 };
    const double sm[10] = { 3.057348e-05, 2.792154e-05, 2.565108e-05, 2.368801e-05, 2.197594e-05,
                            2.047125e-05, 1.903567e-05, 1.758739e-05, 1.608962e-05, 1.460688e-05 };
    const double so[10] = { 1.0e-8, 2.5e-8, 9.0e-8, 3.5e-7, 9.5e-7, 1.6e-6, 1.8e-6, 5.5e-7, 9.0e-8, 1.5e-8 };
    const double wr[10] = { 0.020181, 0.038361, -0.053305, -0.168314, -0.148329, 0.170405, 0.606253, 0.458763, 0.073457, 0.002528 };
    const double wg[10] = { -0.022681, -0.054238, 0.037033, 0.234411, 0.426296, 0.338223, 0.090659, -0.039849, -0.009513, -0.000341 };
    const double wb[10] = { 0.174862, 0.556901, 0.342244, 0.050127, -0.040782, -0.047968, -0.027760, -0.006905, -0.000697, -0.000022 };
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
    double rgb[3] = {0,0,0};
    for(int k=0;k<10;k++){
        double tk = std::exp(-(sr[k]*tauR + sm[k]*haze*1.06*tauM + so[k]*tauO)) * fade;
        rgb[0] += wr[k]*tk; rgb[1] += wg[k]*tk; rgb[2] += wb[k]*tk;
    }
    for(int k=0;k<3;k++) out[k] = (float)std::max(0.0, rgb[k]);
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
    float mssResolved = 0.0f;
    for(int i=0;i<nComps;i++){
        float A = waveData.f[3+i][3];
        float k0 = waveData.f[3+i][2];
        sumA += A;
        mssResolved += 0.5f * A * A * k0 * k0;
    }
    float mssTotal = 0.003f + 0.00512f * Uc;
    mssTotal = std::min(std::max(mssTotal, 0.003f), 0.35f);
    float sigmaTotal = std::sqrt(mssTotal);
    float sigmaUnres = std::sqrt(std::max(mssTotal - mssResolved, 0.0004f));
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
    if(passMode == 1) cp.y = 2.0f*seaLevel - cp.y;
    if(camPosOverride.x != 0.0f || camPosOverride.y != 0.0f || camPosOverride.z != 0.0f) cp = camPosOverride;
    setRows(d, U_SUNVP0, clipShadow);
    set4(d, U_CAMPOS, cp.x, cp.y, cp.z, (float)time);
    set4(d, U_CAMRIGHT, right.x, right.y, right.z, tanH);
    set4(d, U_CAMUP, up.x, up.y, up.z, aspect);
    set4(d, U_CAMFWD, fwd.x, fwd.y, fwd.z, (float)passMode);
    set4(d, U_SUNDIR, sunDirIntensity.x, sunDirIntensity.y, sunDirIntensity.z, sunDirIntensity.w);
    const auto precip = scenePrecipitation(foliageWeather);
    const auto strike = lightningAt(P, precip, time);
    set4(d, U_SUNCOLOR, sunColor.x, sunColor.y, sunColor.z, strike.flash);
    set4(d, U_P0, (float)pw, (float)ph, 1.0f/(float)pw, 1.0f/(float)ph);
    set4(d, U_P1, (float)time, dt, seaLevel, (float)P.get("wind.speed", 4.5));
    set4(d, U_P2, (float)P.get("ocean.swell", 1.0), (float)P.get("ocean.choppiness", 0.6), (float)P.get("ocean.foam", 0.85), (float)P.get("ocean.roughness", 0.09));
    set4(d, U_P3, (float)P.get("sand.wetness", 1.0), (float)P.get("sand.ripples", 1.0), (float)P.get("sky.haze", 1.0), (float)P.get("sky.clouds", 0.16));
    set4(d, U_P4, (float)P.get("post.exposure", 1.0), (float)P.get("post.bloom", 0.65), (float)P.get("post.grain", 0.0), (float)P.get("post.vignette", 1.0));
    set4(d, U_P5, (float)passMode, (float)time, (float)P.get("shore.capillary", 0.20), (float)P.get("shadow.strength", 1.0));
    float camUnderFlag = 0.0f;
    float tideNow = (float)P.get("ocean.tide", 0.0);
    float camBed = world ? world->heightAt(cam.pos.x, cam.pos.z) : -5.0f;
    float camWaveH = evalWaveHeightCpu(cam.pos.x, cam.pos.z, (float)time, tideNow - camBed);
    float camSurf = tideNow + camWaveH;
    if(passMode == 0){
        if(cam.pos.y < camSurf - 0.003f) camUnderFlag = 1.0f;
    }
    if(passMode == 0){
        lastCamUnder = camUnderFlag > 0.5f;
        lastCamDepth = std::max(0.0f, camSurf - cam.pos.y);
    }
    set4(d, U_P6, 0.15f, 30000.0f, (float)P.get("debug.view", 0.0), camUnderFlag);
    set4(d, U_P7, (float)P.get("shadow.bias", 0.00008), 1.0f/SH, 1.5f*56.0f/(279.0f*SH), (float)P.get("swash.foam.population", 1.0));
    {
        float tr[3];
        double el2 = P.get("sun.elevation", 2.35), az2 = P.get("sun.azimuth", -9.0);
        V3 sd = World::sunDirection(el2, az2);
        sunTransmittanceCpu(sd, P.get("sky.haze", 1.0), tr);
        set4(d, U_P8, (float)particleCount, tr[0], tr[1], tr[2]);
    }
    // Scene p9.w carries spray salinity. Post and compute overwrite p9 in their own copies.
    set4(d, U_P9, strike.x, strike.z, seaLevel, P.getf("ocean.salinity", 35.0f));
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
    // W1 water optics clarity -> p18 slot 59
    precipitationCount = !lastCamUnder && d.f[U_P6][2] == 0.0f ? uint32_t(24000 * precip.intensity) : 0;
    set4(d, U_P18, 0.35f, (float)P.get("refl.enabled", 1.0), precip.intensity, precip.snowFraction);
    // reflection camera VP rows (mirrored view-projection) for wave-plane projective lookup
    setRows(d, U_REFLVP0, clipRefl);
    // shared WaveUB (23 float4 = 368 B) embedded in FrameUB tail slots 36..58
    for(int i=0;i<23;i++) for(int c=0;c<4;c++) d.f[U_WAVE+i][c] = waveData.f[i][c];
}

int Renderer::resolvedQuality() const {
    int q = (int)std::lround(Params::I().get("render.quality", 1.0));
    return std::max(0, std::min(2, q));
}

void Renderer::tsWrite(VkCommandBuffer cmd, uint32_t idx){
    if(!tsValid || !tsPool) return;
    vkCmdWriteTimestamp(cmd, VK_PIPELINE_STAGE_BOTTOM_OF_PIPE_BIT, tsPool, idx);
}

void Renderer::tsReadback(){
    if(!tsValid || !tsPool) return;
    uint64_t q[8]{};
    VkResult r = vkGetQueryPoolResults(gpu->device, tsPool, 0, 7, sizeof(q), q, sizeof(uint64_t), VK_QUERY_RESULT_64_BIT);
    if(r != VK_SUCCESS) return;
    auto dt = [&](int a, int b)->double {
        if(q[b] < q[a]) return 0.0;
        return (double)(q[b] - q[a]) * (double)tsPeriodNs * 1e-6;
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
        fprintf(stderr, "[perf] gpu_total=%.2f ms swash=%.2f sky=%.2f refl=%.2f main=%.2f bloom=%.2f post=%.2f quality=%d wave_steps=%d signal_mps=%.3f\n",
                lastPassMs[6], lastPassMs[0], lastPassMs[1], lastPassMs[2], lastPassMs[3],
                lastPassMs[4], lastPassMs[5], resolvedQuality(), waveStep.substeps, waveStep.measured);
        fprintf(stderr,"[detail] grid_triangles=%u/%u tiles=%u,%u,%u canopy_groups=%u,%u plants_updated=%u deferred=%u\n",
                detailStats.gridTriangles,detailStats.fullTriangles,detailStats.lod[0],detailStats.lod[1],
                detailStats.lod[2],detailStats.leafGroups[0],detailStats.leafGroups[1],
                foliage.advancedPlants,foliage.deferredPlants);
    }
}

void Renderer::updateUboBuffers(const CameraState& cam, double time, float dt){
    auto& g = *gpu;
    refreshWaveField();
    writeWaveUbo();
    // Reuse the ten-band solar integration and live wave parameters across passes.
    UboData frame;
    setCommon(frame, cam, time, dt, 0, VW, VH, V3{});
    setRows(frame, U_CLIP0, clipMain);
    g.writeBuffer(uboMain, &frame, sizeof(frame));
    g.writeBuffer(uboSim, &frame, sizeof(frame));
    UboData d = frame;
    set4(d, U_P0, (float)RW, (float)RH, 1.0f/RW, 1.0f/RH);
    d.f[U_CAMPOS][1] = 2*seaLevel - cam.pos.y;
    d.f[U_CAMFWD][3] = d.f[U_P5][0] = 1.0f;
    d.f[U_P6][3] = 0;
    setRows(d, U_CLIP0, clipRefl);
    g.writeBuffer(uboReflect, &d, sizeof(d));
    if(shadowDirty){
        d = frame;
        d.f[U_CAMFWD][3] = d.f[U_P5][0] = 2.0f;
        d.f[U_P6][3] = 0;
        setRows(d, U_CLIP0, clipShadow);
        g.writeBuffer(uboShadow, &d, sizeof(d));
    }
    d = frame;
    set4(d, U_P0, (float)W, (float)H, 1.0f/W, 1.0f/H);
    if(skyDirty){
        set4(d, U_P9, (float)SKY_W, (float)SKY_H, 0, 0);
        g.writeBuffer(uboSky, &d, sizeof(d));
    }
    set4(d, U_P9, 0, 0, seaLevel, (swapchainReady && swapFormatSrgb) ? 0.0f : 1.0f);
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

void Renderer::simParticles(double time, float dt){
    auto& g = *gpu;
    buildClipMatrices(CameraState{});
    UboData d;
    CameraState dummy; // sim only uses time/wind/particle count/sea
    // Construct common with a neutral camera (fields are irrelevant except p1/p8/p9)
    setCommon(d, dummy, time, dt, 0, W, H, V3{});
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
    g.transition(cmd, bloomB, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_WRITE_BIT);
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

void Renderer::cmdPostLdr(VkCommandBuffer cmd){
    VkClearValue cv{}; cv.color = {{0.0f,0.0f,0.0f,1.0f}};
    VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
    bi.renderPass=ldrRP; bi.framebuffer=fbLdr; bi.renderArea={{0,0},{(uint32_t)W,(uint32_t)H}}; bi.clearValueCount=1; bi.pClearValues=&cv;
    vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
    VkViewport vp{0,0,(float)W,(float)H,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
    VkRect2D sc{{0,0},{(uint32_t)W,(uint32_t)H}}; vkCmdSetScissor(cmd,0,1,&sc);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipePost);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, postPipeLayout, 0, 1, &dsetPost, 0, nullptr);
    vkCmdDraw(cmd, 3, 1, 0, 0);
    vkCmdEndRenderPass(cmd);
    ldrImg.layout = VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL;
}

void Renderer::cmdPostSwap(VkCommandBuffer cmd, uint32_t imageIndex){
    VkClearValue cv{}; cv.color = {{0.0f,0.0f,0.0f,1.0f}};
    VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
    bi.renderPass=swapRP; bi.framebuffer=swapFbs[imageIndex]; bi.renderArea={{0,0},swapExtent};
    bi.clearValueCount=1; bi.pClearValues=&cv;
    vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
    VkViewport vp{0,0,(float)swapExtent.width,(float)swapExtent.height,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
    VkRect2D sc{{0,0},swapExtent}; vkCmdSetScissor(cmd,0,1,&sc);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeSwapPost);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, postPipeLayout, 0, 1, &dsetPost, 0, nullptr);
    vkCmdDraw(cmd, 3, 1, 0, 0);
    vkCmdEndRenderPass(cmd);
}

SurfWater Renderer::surfWaterAt(float x, float z) const {
    constexpr int nx = SHORE_NX/32, nz = SHORE_NZ/32;
    constexpr float tileSide = 32*SHORE_CELL;
    float u = (x-SHORE_X0)/tileSide, v = (z-SHORE_Z0)/tileSide;
    if (!(u>=0 && v>=0 && u<nx && v<nz)) return {};
    SurfWaterSum sum;
    if (coastBackend==0 && coast && coast->sim.grid) {
        // The CPU fallback has no readback. Sample the same 8 m footprint
        // around the caller on demand at the propagation refresh cadence.
        const auto& sim = coast->sim;
        const auto& grid = *sim.grid;
        const int cx = int((x-sim.x0)/sim.cell), cz = int((z-sim.z0)/sim.cell);
        const int r = int(std::round(0.5*tileSide/sim.cell));
        for (int j=std::max(0,cz-r);j<std::min(sim.ny,cz+r);++j)
        for (int i=std::max(0,cx-r);i<std::min(sim.nx,cx+r);++i) {
            const size_t k = size_t(j)*sim.nx+i;
            ++sum.cells;
            if (grid.h[k]<=0.01) continue;
            ++sum.wet;
            sum.surface += grid.Ns[k]; sum.submerged += grid.Nb[k];
            sum.gas += grid.Gb[k]; sum.tke += sim.tke[k]; sum.depth += grid.h[k];
        }
    } else if (coastBackend==1 && swTileWater.size()==nx*nz) {
        u = std::max(0.0f,u-0.5f); v = std::max(0.0f,v-0.5f);
        int i = int(u), j = int(v);
        for (int a=0;a<=1;++a) for (int b=0;b<=1;++b) {
            const auto& tile = swTileWater[std::min(j+b,nz-1)*nx+std::min(i+a,nx-1)];
            sum.add(tile,(a ? u-i : 1-(u-i))*(b ? v-j : 1-(v-j)));
        }
    }
    return sum.mean();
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

void Renderer::cmdSwashReadback(VkCommandBuffer cmd){
    if(!gpu || !swashInited || !swReadBuf.mapped) return;
    auto& g = *gpu;
    Img& src = swashTex[swashCur];
    g.transition(cmd, src, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL,
                 VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                 VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_TRANSFER_READ_BIT);
    VkBufferImageCopy c{};
    c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
    c.imageExtent = {(uint32_t)SWASH_NX, (uint32_t)SWASH_NZ, 1};
    vkCmdCopyImageToBuffer(cmd, src.image, VK_IMAGE_LAYOUT_TRANSFER_SRC_OPTIMAL, swReadBuf.handle, 1, &c);
    g.transition(cmd, src, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                 VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                 VK_ACCESS_TRANSFER_READ_BIT, VK_ACCESS_SHADER_READ_BIT);
    swReadPending = true;
}

void Renderer::consumeSwashReadback(){
    if(!swReadPending || !swReadBuf.mapped) return;
    swReadPending = false;
    const float* S = (const float*)swReadBuf.mapped;
    const size_t n = (size_t)SWASH_NX * (size_t)SWASH_NZ;
    double sumSpd = 0.0, sumF = 0.0;
    float maxSpd = 0.0f;
    size_t wet = 0;
    for(size_t k = 0; k < n; k++){
        float h = S[k * 4 + 0];
        if(!(h > 0.01f) || !std::isfinite(h)) continue;
        float qx = S[k * 4 + 1], qy = S[k * 4 + 2], F = S[k * 4 + 3];
        if(!std::isfinite(qx) || !std::isfinite(qy)) continue;
        float spd = std::sqrt(qx * qx + qy * qy) / h;
        if(!std::isfinite(spd)) continue;
        if(spd > maxSpd) maxSpd = spd;
        sumSpd += spd;
        if(std::isfinite(F)) sumF += std::min(std::max(F, 0.0f), 1.0f);
        ++wet;
    }
    if(wet > 0){
        swAudio.shoreFlow = (float)(sumSpd / (double)wet);
        float foamMean = (float)(sumF / (double)wet);
        swAudio.foam = clampf(foamMean * 28.0f + swAudio.shoreFlow * 0.10f, 0.0f, 1.0f);
        float spdBound = std::min(maxSpd, 3.0f);
        swAudio.waveEnergy = clampf(0.18f + 0.22f * std::min(swAudio.shoreFlow, 4.0f)
                                    + 0.20f * spdBound + 0.65f * swAudio.foam, 0.05f, 1.6f);
        swAudio.valid = true;
    }
    // Strict GPU snapshot validation: any NaN/Inf/negative depth triggers automatic CPU fallback.
    bool bad = false;
    for(size_t k = 0; k < n && !bad; ++k){
        const float h = S[k*4+0], qx = S[k*4+1], qy = S[k*4+2], F = S[k*4+3];
        if(!std::isfinite(h) || !std::isfinite(qx) || !std::isfinite(qy) || !std::isfinite(F) || h < -1e-6f || h > 1e4f) bad = true;
    }
    if(bad && coastBackend == 1){
        ++coastValidationFails;
        fprintf(stderr, "[coast] GPU snapshot validation failed (%llu); switching to CPU fallback\n", (unsigned long long)coastValidationFails);
        swashInited = false;
        startCpuFallback("GPU snapshot validation failure");
    }
}

void Renderer::computeBloomAndPost(VkCommandBuffer cmd, bool swapchainTarget){
    cmdBloom(cmd);
    tsWrite(cmd, 5);
    if(!swapchainTarget) cmdPostLdr(cmd);
    tsWrite(cmd, 6);
}

void Renderer::cmdScene(VkCommandBuffer cmd, const CameraState& cam, double time, float dt, bool advanceParticles){
    cmdUploadFootprints(cmd); // Also cover paused frames and the CPU coast backend.
    if(skyDirty){ cmdGenerateSky(cmd); skyDirty = false; }
    if(advanceParticles) cmdParticles(cmd, true, time, dt);
    tsWrite(cmd, 2);

    // Project the frustum onto XZ. Its widest horizontal angle occurs at the
    // corner with least forward reach. Looking straight up/down sees all azimuths.
    float tanY = std::tan(radians(cam.fovDeg)*0.5f);
    float pitch = radians(cam.pitchDeg), yaw = radians(cam.yawDeg);
    float reach = std::cos(pitch) - std::abs(std::sin(pitch))*tanY;
    float span = tanY * (float)W/H;
    float sx = std::sin(yaw), cz = std::cos(yaw);
    const auto& params=Params::I();
    const float waveScale=std::max(1.0f,params.getf("ocean.swell",1))*
                          std::max(1.0f,params.getf("wind.speed",4.5f)/10);
    auto drawVisible = [&](std::vector<Batch>& batches, int pass=0){
        bool grid=&batches!=&rockBatches, ocean=&batches==&oceanBatches;
        float sensitivity=grid ? params.getf(ocean?"ocean.lod":"terrain.detail",1) : 1;
        if(ocean) sensitivity*=waveScale;
        if(pass) sensitivity*=float(RH)/std::max(1,VH);
        uint32_t first=0, count=0;
        for(auto& b : batches){
            auto outside = [&](float nx, float nz){
                return nx*(b.x-cam.pos.x) + nz*(b.z-cam.pos.z)
                     + std::abs(nx)*b.halfX + std::abs(nz)*b.halfZ < -0.01f;
            };
            bool culled = reach > 0 && (outside(span*sx+reach*cz, -span*cz+reach*sx)
                                     || outside(span*sx-reach*cz, -span*cz-reach*sx));
            if(culled) continue;
            uint32_t next=b.first, n=b.count;
            if(grid){
                const float y=ocean ? seaLevel : b.y;
                const float radius=std::sqrt(b.halfX*b.halfX+b.halfY*b.halfY+b.halfZ*b.halfZ);
                auto feature=detailView.sample({b.x,pass ? 2*seaLevel-y : y,b.z},radius);
                int& level=b.level[pass];
                level=feature.meshLevel(b.error[0]*sensitivity,b.error[1]*sensitivity,level);
                if(level && !b.reducedSize[level-1]) level=0;
                if(level){
                    next=b.reduced[level-1];
                    n=b.reducedSize[level-1];
                }
                if(!pass){
                    detailStats.gridTriangles+=n/3;
                    detailStats.fullTriangles+=b.count/3;
                    ++detailStats.lod[level];
                }
            }
            if(count && first+count!=next){
                vkCmdDrawIndexed(cmd,count,1,first,0,0);
                count=0;
            }
            if(!count) first=next;
            count+=n;
        }
        if(count) vkCmdDrawIndexed(cmd, count, 1, first, 0, 0);
    };
    // foliage draw ranges visible in the active camera / shadow region (spatial cell culling)
    V3 folFwd, folRight, folUp;
    World::cameraBasis(cam.yawDeg, cam.pitchDeg, folFwd, folRight, folUp);
    const float folTan = std::tan(radians(cam.fovDeg) * 0.5f);
    const float folAspect = (float)W / (float)std::max(1, H);
    const float folDiagHalf = std::atan(std::sqrt(folTan * folTan * (1.0f + folAspect * folAspect)));
    const float folCosHalf = std::cos(folDiagHalf + 0.30f);
    auto drawFoliagePass = [&](VkCommandBuffer c, bool shadowPass, VkPipeline pipe, VkDescriptorSet ds){
        if(!foliageReady || foliageIndexCount == 0 || !pipe) return;
        vkCmdBindPipeline(c, VK_PIPELINE_BIND_POINT_GRAPHICS, pipe);
        vkCmdBindDescriptorSets(c, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &ds, 0, nullptr);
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
            float dx = dr.cx - cam.pos.x, dz = dr.cz - cam.pos.z;
            float dist = std::sqrt(dx*dx + dz*dz);
            float maxDist = shadowPass ? (92.0f + dr.radius) : (235.0f + dr.radius);
            if(dist > maxDist) continue;
            if(dist > dr.radius){
                float inv = 1.0f / dist;
                float dotf = (dx * folFwd.x + dz * folFwd.z) * inv;
                float marg = dr.radius * inv;
                if(dotf < -marg) continue;
                if(!shadowPass && dotf < folCosHalf - marg) continue;
            }
            for(int k = 0; k < 2; ++k){
                if(!dr.tubeCount[k]) continue;
                if(instanceFirst[k] + instanceCount[k] != dr.tubeFirst[k]) drawTubes(k);
                if(!instanceCount[k]) instanceFirst[k] = dr.tubeFirst[k];
                instanceCount[k] += dr.tubeCount[k];
            }
            bool coarse=false;
            if(!shadowPass){
                auto feature=detailView.sample({dr.cx,world->heightAt(dr.cx,dr.cz),dr.cz},dr.radius);
                dr.level=feature.meshLevel(0.05f,1e8f,dr.level);
                coarse=dr.level!=0;
                ++detailStats.leafGroups[coarse];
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
        drawTubes(0);
        drawTubes(1);
    };
    // ---- shadow map pass (cached; static sun + static rocks => only update on light change)
    if(shadowDirty) {
        VkClearValue cv{}; cv.depthStencil = {1.0f, 0};
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=shadowRP; bi.framebuffer=fbShadow; bi.renderArea={{0,0},{(uint32_t)SH,(uint32_t)SH}}; bi.clearValueCount=1; bi.pClearValues=&cv;
        vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
        VkViewport vp{0,0,(float)SH,(float)SH,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
        VkRect2D sc{{0,0},{(uint32_t)SH,(uint32_t)SH}}; vkCmdSetScissor(cmd,0,1,&sc);
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeDepth);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &dsetShadow, 0, nullptr);
        VkDeviceSize off=0; vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
        vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
        vkCmdDrawIndexed(cmd, rockIndexCount, 1, 0, 0, 0);
        if(Params::I().get("foliage.enabled", 1.0) > 0.5) drawFoliagePass(cmd, true, pipeFoliageDepth, dsetShadow);
        vkCmdEndRenderPass(cmd);
        shadowImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        shadowDirty = false;
    }
    bool skyOnly = (int)Params::I().get("debug.view", 0.0) == 7;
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
        if(!skyOnly && Params::I().get("refl.enabled", 1.0) > 0.0){
            VkDeviceSize off=0;
            // terrain (sheet/water overlay is guarded off for passMode>0.5 in terrain.slang)
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeTerrain);
            vkCmdBindVertexBuffers(cmd, 0, 1, &terrainVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, terrainIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(terrainBatches,1);
            // rocks
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
            vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(rockBatches);
            // Particles (spray/sand) are omitted from the half-res planar reflection pass: they
            // are sub-pixel at reflection resolution and cost 960k vertex invocations per frame;
            // sky, clouds, terrain and rocks still reflect.
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeSky);
            vkCmdDraw(cmd, 3, 1, 0, 0);
        }
        vkCmdEndRenderPass(cmd);
        reflImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        reflDepth.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL;
    }
    tsWrite(cmd, 3);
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
            // terrain
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeTerrain);
            vkCmdBindVertexBuffers(cmd, 0, 1, &terrainVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, terrainIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(terrainBatches);
            // rocks
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
            vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(rockBatches);
            // procedural cellular foliage (trunks, fronds, leaves, blades, needles)
            if(Params::I().get("foliage.enabled", 1.0) > 0.5) drawFoliagePass(cmd, false, pipeFoliage, dsetMain);
            // ocean
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeOcean);
            vkCmdBindVertexBuffers(cmd, 0, 1, &oceanVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, oceanIB.handle, 0, VK_INDEX_TYPE_UINT32);
            drawVisible(oceanBatches);
        }
        // Transparent particles need the background in the colour buffer.
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeSky);
        vkCmdDraw(cmd, 3, 1, 0, 0);
        if(!skyOnly){
            // particles
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeParticles);
            // Additional vertices are analytic precipitation, with no simulation
            // buffer traffic. Leave submerged and diagnostic views unobstructed.
            vkCmdDraw(cmd, 4, particleCount + precipitationCount, 0, 0);
        }
        vkCmdEndRenderPass(cmd);
        hdr.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        depthImg.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL;
    }
    tsWrite(cmd, 4);
}

bool Renderer::renderFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    (void)uiPixels;
    if(!gpu) return false;
    auto& g = *gpu;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0));
    consumeProbes();
    prepareDetail(cam);
    stepFoliage(time, dt);
    buildClipMatrices(cam);
    updateUboBuffers(cam, time, dt);
    VkCommandBuffer cmd = g.beginCmd();
    if(tsValid){
        vkCmdResetQueryPool(cmd, tsPool, 0, 8);
        tsWrite(cmd, 0);
    }
    if(advanceParticles){
        int nsub = swashSubstepsFor(dt);
        if(nsub<=0){ advanceCatchment(dt); uploadCatchment(cmd); }
        if(nsub > 0){
            recordSwashCompute(cmd, time, dt, nsub);
            writeSceneSwashDescriptors();
            if(headlessAudio) recordCoastTiles(cmd,time,dt);
        }
    }
    tsWrite(cmd, 1);
    cmdScene(cmd, cam, time, dt, advanceParticles);
    computeBloomAndPost(cmd, false);
    g.submitCmd(cmd, true);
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
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, ldrImg, stg.handle, W, H);
    });
    int ok = writeRgbaPng(path, W, H, stg.mapped);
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
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.immediateSubmit([&](VkCommandBuffer cmd){ g.copyImageToBuffer(cmd, reflImg, stg.handle, RW, RH); });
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
void Renderer::fillCoastStaging(){
    if(!coast || !gpu) return;
    auto& sim = coast->sim;
    const size_t nGpu = (size_t)SWASH_NX * (size_t)SWASH_NZ;
    if(nGpu == 0 || !coastStage[0].mapped) return;
    float* st = (float*)coastStage[0].mapped;
    float* bd = (float*)coastStage[1].mapped;
    float* fm = (float*)coastStage[2].mapped;
    float* fa = (float*)coastStage[3].mapped;
    float* sh = (float*)coastStage[4].mapped;
    const auto& g = *sim.grid;
    auto fin = [](double v)->float { return (std::isfinite(v) && std::fabs(v) < 1e12) ? (float)v : 0.0f; };
    // CPU fallback grid is upsampled into full-resolution snapshot textures.
    for(int j=0;j<SWASH_NZ;j++){
        const int cj = std::min(COAST_CPU_NZ - 1, std::max(0, (int)((long long)j * COAST_CPU_NZ / SWASH_NZ)));
        for(int i=0;i<SWASH_NX;i++){
            const int ci = std::min(COAST_CPU_NX - 1, std::max(0, (int)((long long)i * COAST_CPU_NX / SWASH_NX)));
            const size_t kc = (size_t)cj * COAST_CPU_NX + ci;
            const size_t kg = (size_t)j * SWASH_NX + i;
            st[kg*4+0] = fin(g.h[kc]);
            st[kg*4+1] = fin(g.qx[kc]);
            st[kg*4+2] = fin(g.qy[kc]);
            st[kg*4+3] = fin(g.foam[kc]);
            bd[kg*4+0] = fin(sim.wetness[kc]);
            bd[kg*4+1] = fin(sim.sediment[kc]);
            bd[kg*4+2] = fin(sim.stranded[kc]);
            bd[kg*4+3] = fin(sim.tke[kc]);
            fm[kg*4+0] = fin(g.Ft[kc]);
            fm[kg*4+1] = fin(g.Fr[kc]);
            fm[kg*4+2] = fin(g.Gb[kc]);
            fm[kg*4+3] = fin(g.Nb[kc]);
            fa[kg*4+0] = fin(sim.foamDx[kc]);
            fa[kg*4+1] = fin(sim.foamDz[kc]);
            fa[kg*4+2] = fin(g.Ns[kc]);
            fa[kg*4+3] = fin(g.foamAge[kc]);
            sh[kg*4+0] = fin(sim.wetness[kc]);
            sh[kg*4+1] = fin(g.bed[kc] - sim.baseElev[kc]);
            sh[kg*4+2] = fin(sim.compaction[kc]);
            sh[kg*4+3] = fin(sim.armour[kc]);
        }
    }
    auto& vk = *gpu;
    for(int i=0;i<5;i++) vmaFlushAllocation(vk.allocator, coastStage[i].alloc, 0, VK_WHOLE_SIZE);
}

void Renderer::recordCoastUpload(VkCommandBuffer cmd){
    if(!gpu) return;
    auto& g = *gpu;
    Img* imgs[5] = { &swashTex[0], &bedTex[0], &foamTex[0], &foamAuxTex[0], &shoreTex[0] };
    for(int i=0;i<5;i++){
        Img& im = *imgs[i];
        g.transition(cmd, im, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                     VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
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
    fillCoastStaging();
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
    coastBackend = 0;
    swashCur = 0;
    fprintf(stderr,"[coast] CPU fallback active (%s): grid=%dx%d cell=%.3f\n", reason ? reason : "", COAST_CPU_NX, COAST_CPU_NZ, COAST_CPU_CELL);
    coast = std::make_unique<CoastWorldSim>();
    if(!coast->init(*world, swashInitModeName(swashInitMode), (float)Params::I().get("ocean.tide", 0.0), (double)Params::I().get("shore.capillary", 0.2))) return;
    if(swashInitMode == SwashInitMode::Beach) coast->applyInitialWaveField(waveData.f);
    // Upsample CPU base elevation into full-res swashElevTex.
    {
        const size_t nGpu = (size_t)SWASH_NX * (size_t)SWASH_NZ;
        std::vector<float> elev(nGpu);
        for(int j=0;j<SWASH_NZ;j++){
            const int cj = std::min(COAST_CPU_NZ - 1, (int)((long long)j * COAST_CPU_NZ / SWASH_NZ));
            for(int i=0;i<SWASH_NX;i++){
                const int ci = std::min(COAST_CPU_NX - 1, (int)((long long)i * COAST_CPU_NX / SWASH_NX));
                elev[(size_t)j * SWASH_NX + i] = (float)coast->sim.baseElev[(size_t)cj * COAST_CPU_NX + ci];
            }
        }
        auto& g = *gpu;
        Buf stg = g.createBuffer((VkDeviceSize)nGpu * sizeof(float), VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
        if(stg.mapped) memcpy(stg.mapped, elev.data(), nGpu * sizeof(float));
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
    simFrame = 0;
    swashInited = true;
    swashSubstepWarned = 0;
    writeSceneSwashDescriptors();
}

void Renderer::initSwash(const std::string& mode, float seaLevel){
    waveStep = {};
    probes.clear(); pendingProbes.clear();
    swTileWater.clear(); swTileShoreValid = false; swTilePending = -1;
    swAudio = {}; swTileAccum = 0;
    if(!gpu || !world) return;
    catchment.reset();
    const auto p=scenePrecipitation(foliageWeather);
    const double waterC=Params::I().get("ocean.temperatureC",18);
    using Grid = phys::Hydrology;
    for(int j=0;j<Grid::nz;++j) for(int i=0;i<Grid::nx;++i) {
        float x=SWASH_X0+(i+0.5f)*float(Grid::dx), z=SWASH_Z0+(j+0.5f)*float(Grid::dx);
        const int k=j*Grid::nx+i;
        classifyGround(k,x,z);
        const double temperature=catchment.terrain[k]<seaLevel ? waterC : p.airTempC;
        catchment.columns[k]={temperature,temperature,0};
    }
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
    coastBackend = 1;
    swashCur = 0;
    simInitVolume = r.volumeM3;
    simMinBed = r.minBed;
    simFrame = 0;
    swashInited = true;
    swashSubstepWarned = 0;
    writeSceneSwashDescriptors();
    fprintf(stderr,"[coast] backend=GPU compute grid=%dx%d cell=%.3f seaLevel=%.3f volume_m3=%.5f min_bed=%.3f max_bed=%.3f max_depth=%.3f wet_cells=%d\n",
            SWASH_NX, SWASH_NZ, SWASH_CELL, seaLevel, r.volumeM3, r.minBed, r.maxBed, r.maxDepth, r.wetCells);
}

int Renderer::swashSubstepsFor(float dt){
    if(!gpu || !world) return 0;
    auto& P = Params::I();
    if(P.get("swash.enabled", 1.0) < 0.5) return 0;
    if(!swashInited) initSwash("beach", (float)P.get("ocean.tide", 0.0));
    if(!(dt > 0.0f)) return 0;
    if(coastBackend == 0) return 1;
    SwashParams sp = readSwashParams();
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
    catchment.substrate[i]=boulder>land || (flags&(MF_ROCK|MF_CLIFF)) ? Material::Rock :
                          land<-5 ? Material::Water : (flags&MF_COHESIVE) || land>3 ?
                          Material::Soil : Material::Sand;
}

void Renderer::advanceCatchment(double dt) {
    const auto p=scenePrecipitation(foliageWeather);
    auto& params=Params::I();
    phys::Hydrology::Forcing f;
    f.rain=p.liquid()*Precipitation::maxFlux;
    f.snow=p.snowFraction*p.intensity*Precipitation::maxFlux;
    f.tempC=p.airTempC;
    f.salinity=params.get("ocean.salinity",35);
    f.tide=params.get("ocean.tide",0);
    f.thermodynamic=params.get("surface.energy",1)>0.5;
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
    if(f.thermodynamic && catchment.elapsed+dt>=phys::Hydrology::interval-1e-9){
        float tr[3]{};
        V3 sun=World::sunDirection(params.get("sun.elevation",4),params.get("sun.azimuth",-9));
        sunTransmittanceCpu(sun,params.get("sky.haze",1),tr);
        const double direct=std::clamp(0.2126*tr[0]+0.7152*tr[1]+0.0722*tr[2],0.0,1.0);
        const double diffuse=0.25*(1-direct);
        b.solarWm2=1361*std::max(0.0f,sun.y)*(direct+diffuse)*(1-0.72*cloud)*
                   std::max(0.0,params.get("sun.intensity",6)/6);
    }
    catchmentDirty |= catchment.advance(dt,f);
}

void Renderer::uploadCatchment(VkCommandBuffer cmd) {
    if(!catchmentDirty) return;
    using Grid=phys::Hydrology;
    auto& g=*gpu;
    constexpr size_t offset=Grid::count*sizeof(Grid::Snapshot);
    g.writeBuffer(catchmentStaging,catchment.image.data(),offset);
    g.writeBuffer(catchmentStaging,catchment.surface.data(),Grid::count*sizeof(Grid::SurfaceState),offset);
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
    catchmentDirty=false;
}

void Renderer::recordGpuCoastCompute(VkCommandBuffer cmd, double time, float dt, int nsub){
    if(!gpu || !world || nsub <= 0) return;
    advanceCatchment(dt);
    uploadCatchment(cmd);
    // The swash and shore kernels both read this frame's deformation.
    cmdUploadFootprints(cmd);
    nsub = std::min(nsub, SWASH_SUB_MAX);
    auto& g = *gpu;
    SwashParams sp = readSwashParams();
    { FoamUB fub; fillFoamUB(fub, sp); g.writeBuffer(uboFoam, &fub, sizeof(fub), 0); }
    float dtSub = dt / (float)nsub;
    bool canonical = sp.canonical > 0.5f;
    const auto& params = Params::I();
    waveStep.pending = canonical && waveSignals.mapped && params.get("lod.enabled",1)>0.5 &&
                       params.get("lod.waveCfl",1)>0.5;
    if(!waveStep.pending) waveStep.measured=0;
    waveStep.gravity=sp.gravity;
    waveStep.wind=sp.windSpeed;
    waveStep.tide=sp.seaLevel+sp.inflowMean;
    waveStep.swell=params.getf("ocean.swell",1);
    const double rainFlux = scenePrecipitation(foliageWeather).liquid() * Precipitation::maxFlux;
    const auto film = phys::shoreFilmStep(dtSub, sp.dryTau, rainFlux);
    int cur = swashCur;
    for(int s=0; s<nsub; ++s){
        SwashUB ub;
        fillSwashUB(ub, sp, s, simFrame, (float)(time + (s + 1) * (double)dtSub), dtSub);
        ub.u[9][3] = footprintStamps>0 ? 1.0f : 0.0f;
        bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
        ub.u[10][0] = playerFeet.x; ub.u[10][1] = playerFeet.z; ub.u[10][2] = 0.36f; ub.u[10][3] = wading ? 1.0f : 0.0f;
        ub.u[11][0] = playerVel.x; ub.u[11][1] = playerVel.z; ub.u[11][2] = playerFootImpulse; ub.u[11][3] = 0.0f;
        if(s==0 && !reactions.empty()){
            // Keep the largest impulses under a bounded GPU uniform budget.
            const size_t count = std::min<size_t>(8,reactions.size());
            if(count<reactions.size())
                std::partial_sort(reactions.begin(),reactions.begin()+count,reactions.end(),
                    [](auto a, auto b){ return a.jx*a.jx+a.jz*a.jz+a.radial*a.radial > b.jx*b.jx+b.jz*b.jz+b.radial*b.radial; });
            ub.u[11][3] = float(count);
            for(size_t i=0;i<count;++i){
                auto& r = reactions[i];
                float* u = ub.u[12+i];
                swashWorldToCell(float(r.x),float(r.z),u[0],u[1]);
                u[2] = float(r.jx/(1025*swashCellArea()));
                u[3] = float(r.jz/(1025*swashCellArea()));
                ub.u[20+i/4][i%4] = float(0.25*r.radial/(1025*swashCellArea()));
            }
            reactions.clear();
        }
        g.writeBuffer(uboSwash, &ub, sizeof(ub), (size_t)s * (size_t)swashUboStride);
        if(canonical){
            ShoreUB sh{};
            sh.u[0][0]=(float)SWASH_NX; sh.u[0][1]=(float)SWASH_NZ; sh.u[0][2]=(float)s;
            sh.u[0][3]=(s==nsub-1 && waveStep.pending) ? 1.0f : 0.0f;
            sh.u[1][0]=SWASH_X0; sh.u[1][1]=SWASH_Z0; sh.u[1][2]=SWASH_CELL; sh.u[1][3]=dtSub;
            sh.u[2][0]=(float)(time + (s + 1) * (double)dtSub); sh.u[2][1]=sp.seaLevel; sh.u[2][2]=sp.gravity; sh.u[2][3]=sp.friction;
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
        toGen(swashTex[nxt]); toGen(bedTex[nxt]); toGen(foamTex[nxt]); toGen(foamAuxTex[nxt]); if(canonical) toGen(shoreTex[nxt]);
        VkMemoryBarrier mb{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
        mb.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb.dstAccessMask = VK_ACCESS_SHADER_READ_BIT;
        vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &mb, 0, nullptr, 0, nullptr);
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSwash);
        uint32_t dyn = (uint32_t)s * swashUboStride;
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, swashPipeLayout, 0, 1, &dsetSwash[cur], 1, &dyn);
        vkCmdDispatch(cmd, (SWASH_NX + 7) / 8, (SWASH_NZ + 7) / 8, 1);
        if(canonical){
            VkMemoryBarrier mb2{ VK_STRUCTURE_TYPE_MEMORY_BARRIER };
            mb2.srcAccessMask = VK_ACCESS_SHADER_WRITE_BIT; mb2.dstAccessMask = VK_ACCESS_SHADER_READ_BIT | VK_ACCESS_SHADER_WRITE_BIT;
            vkCmdPipelineBarrier(cmd, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, 0, 1, &mb2, 0, nullptr, 0, nullptr);
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeShore);
            vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, shorePipeLayout, 0, 1, &dsetShore[cur], 1, &dyn);
            vkCmdDispatch(cmd, (SHORE_NX + 7) / 8, (SHORE_NZ + 7) / 8, 1);
        }
        auto toROall = [&](Img& im){ g.transition(cmd, im, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT); };
        toROall(swashTex[nxt]); toROall(bedTex[nxt]); toROall(foamTex[nxt]); toROall(foamAuxTex[nxt]); if(canonical) toROall(shoreTex[nxt]);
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
        recordGpuCoastCompute(cmd, time, dt, nsub);
        recordProbes(cmd);
        return;
    }
    if(!coast) return;
    const bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
    const double rainFlux = scenePrecipitation(foliageWeather).liquid() * Precipitation::maxFlux;
    advanceCatchment(dt);
    coast->sim.params.reactions.swap(reactions);
    coast->step(time, dt, waveData.f, wading, playerFeet.x, playerFeet.z, playerVel.x, playerVel.z, playerFootImpulse, rainFlux);
    coast->receiveRunoff(catchment);
    uploadCatchment(cmd);
    fillCoastStaging();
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
    if(!gpu || !world) return;
    refreshWaveField();
    writeWaveUbo();
    int nsub = swashSubstepsFor(dt);
    if(nsub <= 0){ advanceCatchment(dt); return; }
    if(coastBackend == 1){
        auto& g = *gpu;
        VkCommandBuffer cmd = g.beginCmd();
        recordGpuCoastCompute(cmd, time, dt, nsub);
        writeSceneSwashDescriptors();
        g.submitCmd(cmd, true);
        return;
    }
    if(!coast) return;
    const bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
    const double rainFlux = scenePrecipitation(foliageWeather).liquid() * Precipitation::maxFlux;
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
    Buf stS = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stB = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stSh = g.createBuffer((VkDeviceSize)n * 16ull, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, swashTex[swashCur], stS.handle, SWASH_NX, SWASH_NZ);
        g.copyImageToBuffer(cmd, bedTex[swashCur], stB.handle, SWASH_NX, SWASH_NZ);
        if(canonicalShore) g.copyImageToBuffer(cmd, shoreTex[swashCur], stSh.handle, SHORE_NX, SHORE_NZ);
    });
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
    g.destroyBuffer(stS);
    g.destroyBuffer(stB);
    g.destroyBuffer(stSh);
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
    auto plan = targetPlan(width, height);
    bool keepWindow = W == width && H == height;
    if(keepWindow && VW == plan.vw && VH == plan.vh && RW == plan.rw && RH == plan.rh &&
       BW == plan.bw && BH == plan.bh && targetsReady()) return true;

    auto& g = *gpu;
    g.waitIdle();
    for(auto fb : {fbRefl, fbMain}) if(fb) vkDestroyFramebuffer(g.device, fb, nullptr);
    fbRefl = fbMain = VK_NULL_HANDLE;
    if(!keepWindow && fbLdr){
        vkDestroyFramebuffer(g.device, fbLdr, nullptr);
        fbLdr = VK_NULL_HANDLE;
    }
    destroySizeDependentImages(keepWindow);
    W = width; H = height;
    VW = plan.vw; VH = plan.vh; RW = plan.rw; RH = plan.rh; BW = plan.bw; BH = plan.bh;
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
    shadowKey[4] = -999.0f;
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

    uint32_t imageCount = std::max(caps.minImageCount, 2u);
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
    if(!sVS || !sFS){
        if(sVS) vkDestroyShaderModule(g.device, sVS, nullptr);
        if(sFS) vkDestroyShaderModule(g.device, sFS, nullptr);
        fprintf(stderr, "[tideline] swapchain post shader module creation failed\n");
        return false;
    }
    std::vector<VkVertexInputBindingDescription> b0;
    std::vector<VkVertexInputAttributeDescription> a0;
    pipeSwapPost = g.makeGraphics(swapRP, postPipeLayout, sVS, "post_vs_main", sFS, "post_fs_main", b0, a0,
                                   VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false);
    vkDestroyShaderModule(g.device, sVS, nullptr);
    vkDestroyShaderModule(g.device, sFS, nullptr);
    if(!pipeSwapPost){ fprintf(stderr, "[tideline] swapchain post pipeline creation failed\n"); return false; }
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
    for(uint32_t i = 0; i < count; i++){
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
    if(vkCreateSemaphore(g.device, &sci, nullptr, &semAcquire) != VK_SUCCESS ||
       vkCreateSemaphore(g.device, &sci, nullptr, &semRender) != VK_SUCCESS){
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
    ai.commandPool = g.cmdPool; ai.level = VK_COMMAND_BUFFER_LEVEL_PRIMARY; ai.commandBufferCount = 1;
    if(vkAllocateCommandBuffers(g.device, &ai, &frameCmd) != VK_SUCCESS){
        fprintf(stderr, "[tideline] initSwapchain: frame command buffer allocation failed\n");
        shutdownSwapchain(); return false;
    }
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
    destroySwapObjects();
    if(pipeSwapPost){ vkDestroyPipeline(g.device, pipeSwapPost, nullptr); pipeSwapPost = VK_NULL_HANDLE; }
    if(swapRP){ vkDestroyRenderPass(g.device, swapRP, nullptr); swapRP = VK_NULL_HANDLE; }
    if(semAcquire){ vkDestroySemaphore(g.device, semAcquire, nullptr); semAcquire = VK_NULL_HANDLE; }
    if(semRender){ vkDestroySemaphore(g.device, semRender, nullptr); semRender = VK_NULL_HANDLE; }
    if(fence){ vkDestroyFence(g.device, fence, nullptr); fence = VK_NULL_HANDLE; }
    swapchainReady = false;
    everPresented = false;
    swapOutOfDate = false;
}

bool Renderer::presentFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    if(!gpu || !swapchainReady) return false;
    auto& g = *gpu;
    swapOutOfDate = false;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0));
    if(vkWaitForFences(g.device, 1, &fence, VK_TRUE, UINT64_MAX) != VK_SUCCESS) return false;
    if(tsPending){
        tsReadback();
        tsPending = false;
        adaptive.sample(Params::I().get("render.targetFps", 0), lastGpuMs, double(VW) / W);
    }
    // Poll infrequently, with a dead band to suppress allocator noise and
    // avoid resizing every frame on devices with shared system memory.
    if(g.hasMemoryBudget && ++budgetFrame % 120 == 0){
        vmaSetCurrentFrameIndex(g.allocator, budgetFrame);
        TargetPlan current{VW, VH, RW, RH, BW, BH, SH};
        uint64_t budget = g.localTextureBudget(current.total(W, H));
        if(budget + 16 * textureMiB < autoBudget || budget > autoBudget + 32 * textureMiB)
            autoBudget = budget;
    }
    auto targets = targetPlan(W, H);
    if(targets.shadow != requestedShadow) setShadowSize(targets.shadow);
    if(targets.vw != VW || targets.vh != VH || targets.rw != RW || targets.rh != RH ||
       targets.bw != BW || targets.bh != BH){
        if(!resizeTargets(W, H)) return false;
    }
    consumeCoastTiles();
    consumeProbes();
    prepareDetail(cam);
    stepFoliage(time, dt);
    uint32_t img = 0;
    VkResult r = vkAcquireNextImageKHR(g.device, swapchain, UINT64_MAX, semAcquire, VK_NULL_HANDLE, &img);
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

    if(vkResetCommandBuffer(frameCmd, 0) != VK_SUCCESS) return false;
    VkCommandBufferBeginInfo bi{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO };
    bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
    if(vkBeginCommandBuffer(frameCmd, &bi) != VK_SUCCESS) return false;
    if(tsValid){
        vkCmdResetQueryPool(frameCmd, tsPool, 0, 8);
        tsWrite(frameCmd, 0);
    }
    if(advanceParticles){
        int nsub = swashSubstepsFor(dt);
        if(nsub<=0){ advanceCatchment(dt); uploadCatchment(frameCmd); }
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
    if(!pendingShotPath.empty()) cmdPostLdr(frameCmd);
    cmdPostSwap(frameCmd, img);
    tsWrite(frameCmd, 6);
    if(vkEndCommandBuffer(frameCmd) != VK_SUCCESS) return false;

    VkPipelineStageFlags waitStage = VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT;
    VkSubmitInfo si{ VK_STRUCTURE_TYPE_SUBMIT_INFO };
    si.waitSemaphoreCount = 1; si.pWaitSemaphores = &semAcquire; si.pWaitDstStageMask = &waitStage;
    si.commandBufferCount = 1; si.pCommandBuffers = &frameCmd;
    si.signalSemaphoreCount = 1; si.pSignalSemaphores = &semRender;
    r = vkQueueSubmit(g.queue, 1, &si, fence);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] present vkQueueSubmit failed: %s\n", vkResultStr(r)); return false; }
    tsPending = tsValid;

    VkPresentInfoKHR pi{ VK_STRUCTURE_TYPE_PRESENT_INFO_KHR };
    pi.waitSemaphoreCount = 1; pi.pWaitSemaphores = &semRender;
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
