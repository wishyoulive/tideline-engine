#include "render/renderer.h"
#include "core/params.h"
#include "shaders_embedded.h"
#include "stb_image_write.h"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <map>

namespace tl {

enum {
    U_CLIP0=0, U_CLIP1, U_CLIP2, U_CLIP3, U_CAMPOS, U_CAMRIGHT, U_CAMUP, U_CAMFWD,
    U_SUNDIR, U_SUNCOLOR, U_SUNVP0, U_SUNVP1, U_SUNVP2, U_SUNVP3,
    U_P0, U_P1, U_P2, U_P3, U_P4, U_P5, U_P6, U_P7, U_P8, U_P9, U_P10, U_P11, U_P12
};
static inline void set4(UboData& d, int idx, float x, float y, float z, float w){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=w; }
static inline void setRows(UboData& d, int base, const float rows[4][4]){
    for(int r=0;r<4;r++) for(int c=0;c<4;c++) d.f[base+r][c]=rows[r][c];
}
static inline void setVec4(UboData& d, int idx, float x, float y, float z){ d.f[idx][0]=x; d.f[idx][1]=y; d.f[idx][2]=z; d.f[idx][3]=0; }

static const int SKY_W = 2048, SKY_H = 1024;
// No floating ambient dust: type 0 = fine wind-lifted sand grains, type 1 = saltating sand,
// type 2 = breaking-wave spray droplets (emitted from the swash state), type 3 = footstep splash.
static const int DUST_COUNT = 8000, SAND_COUNT = 18000, SPRAY_COUNT = 38000;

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
void writeUbo(Gpu& g, VkDescriptorSet ds, uint32_t binding, const Buf& b, VkDeviceSize range = sizeof(UboData)){
    VkDescriptorBufferInfo bi{}; bi.buffer=b.handle; bi.offset=0; bi.range=range;
    VkWriteDescriptorSet w{ VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET };
    w.dstSet=ds; w.dstBinding=binding; w.descriptorCount=1; w.descriptorType=VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER; w.pBufferInfo=&bi;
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

// ---------------------------------------------------------------- init / shutdown
bool Renderer::init(Gpu& g, World& w, int width, int height, const std::string& shot, bool headlessMode){
    fprintf(stderr,"[dbg] renderer.init start\n"); fflush(stderr);
    gpu=&g; world=&w; W=width; H=height; shotPath=shot; headless=headlessMode;
    RW = std::max(2, W*2/3); RH = std::max(2, H*2/3);
    BW = std::max(1, W/2); BH = std::max(1, H/2);
    auto& P = Params::I();
    SH = (int)clampf((float)P.get("shadow.size", 2048.0), 512.0f, 8192.0f);
    SH = (int)std::pow(2.0f, std::round(std::log2((float)SH)));
    particleCount = DUST_COUNT + SAND_COUNT + SPRAY_COUNT;

    fprintf(stderr,"[dbg] createImages...\n"); fflush(stderr);
    createImages(W, H);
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
        .add(11, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT).b);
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
        .add(4, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_FRAGMENT_BIT).b);
    swashLayout = g.createSetLayout(DescLayoutBuilder()
        .add(0, VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(1, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(2, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(3, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(4, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT)
        .add(5, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, VK_SHADER_STAGE_COMPUTE_BIT).b);

    scenePipeLayout = g.createPipeLayout({sceneLayout});
    simPipeLayout = g.createPipeLayout({simLayout});
    skyGenPipeLayout = g.createPipeLayout({skyGenLayout});
    bloomPipeLayout = g.createPipeLayout({bloomLayout});
    postPipeLayout = g.createPipeLayout({postLayout});
    swashPipeLayout = g.createPipeLayout({swashLayout});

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
    uboSwash = g.createBuffer(sizeof(SwashUB), VK_BUFFER_USAGE_UNIFORM_BUFFER_BIT, VMA_MEMORY_USAGE_CPU_TO_GPU, true);

    uploadHeightmap();
    generateMeshes();
    initParticles();

    descPool = g.createPool(32, {
        {VK_DESCRIPTOR_TYPE_UNIFORM_BUFFER, 32},
        {VK_DESCRIPTOR_TYPE_SAMPLER, 24},
        {VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE, 64},
        {VK_DESCRIPTOR_TYPE_STORAGE_IMAGE, 24},
        {VK_DESCRIPTOR_TYPE_STORAGE_BUFFER, 8},
    });
    fprintf(stderr,"[dbg] createDescriptorSets...\n"); fflush(stderr);
    createDescriptorSets();
    fprintf(stderr,"[dbg] createPipelines...\n"); fflush(stderr);
    createPipelines();
    fprintf(stderr,"[dbg] writeDescriptors...\n"); fflush(stderr);
    writeDescriptors();
    skyDirty = true;
    return true;
}

void Renderer::destroyWindowImages(){
    if(!gpu) return;
    auto& g = *gpu;
    g.destroyImage(uiTex);
    g.destroyBuffer(uiStaging);
    uiUploadPending = false;
}

void Renderer::destroySizeDependentImages(){
    if(!gpu) return;
    auto& g = *gpu;
    destroyWindowImages();
    auto di=[&](Img& i){ g.destroyImage(i); };
    di(hdr); di(depthImg); di(reflImg); di(reflDepth); di(bloomA); di(bloomB); di(ldrImg);
}

void Renderer::destroyImages(){
    if(!gpu) return;
    auto& g = *gpu;
    destroySizeDependentImages();
    auto di=[&](Img& i){ g.destroyImage(i); };
    di(heightTex); di(skyLut); di(shadowImg); di(dummy16); di(dummyR32); di(dummy8);
    for(int k=0;k<2;k++){ di(swashTex[k]); di(bedTex[k]); }
    g.destroyBuffer(footprintStaging);
    di(footprintImg);
}

void Renderer::shutdown(){
    if(!gpu) return;
    gpu->waitIdle();
    shutdownSwapchain();
    for(auto p:{pipeSky,pipeTerrain,pipeRock,pipeDepth,pipeOcean,pipeParticles,pipePost,pipeBloomPre,pipeBloomH,pipeBloomV,pipeSkyGen,pipeSim,pipeSwash})
        if(p) vkDestroyPipeline(gpu->device,p,nullptr);
    for(auto rp:{shadowRP,reflRP,mainRP,ldrRP}) if(rp) vkDestroyRenderPass(gpu->device,rp,nullptr);
    for(auto fb:{fbShadow,fbRefl,fbMain,fbLdr}) if(fb) vkDestroyFramebuffer(gpu->device,fb,nullptr);
    for(auto l:{scenePipeLayout,simPipeLayout,skyGenPipeLayout,bloomPipeLayout,postPipeLayout,swashPipeLayout}) if(l) vkDestroyPipelineLayout(gpu->device,l,nullptr);
    for(auto l:{sceneLayout,simLayout,skyGenLayout,bloomLayout,postLayout,swashLayout}) if(l) vkDestroyDescriptorSetLayout(gpu->device,l,nullptr);
    if(descPool) vkDestroyDescriptorPool(gpu->device,descPool,nullptr);
    for(auto s:{sampClamp,sampSky}) if(s) vkDestroySampler(gpu->device,s,nullptr);
    for(auto* b:{&terrainVB,&terrainIB,&oceanVB,&oceanIB,&rockVB,&rockIB,&particlesBuf,&uboMain,&uboReflect,&uboShadow,&uboPost,&uboSky,&uboBloomPre,&uboBloomH,&uboBloomV,&uboSim,&uboSwash})
        gpu->destroyBuffer(*b);
    destroyImages();
    gpu = nullptr;
}

void Renderer::createWindowImages(){
    auto& g = *gpu;
    uiTex = g.createImage((uint32_t)W, (uint32_t)H, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    uiStaging = g.createBuffer((VkDeviceSize)W*(VkDeviceSize)H*4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    if(uiStaging.mapped) memset(uiStaging.mapped, 0, (size_t)W*(size_t)H*4);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={(uint32_t)W,(uint32_t)H,1};
        vkCmdCopyBufferToImage(cmd, uiStaging.handle, uiTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    uiUploadPending = false;
}

void Renderer::createSizeDependentImages(){
    auto& g = *gpu;
    hdr = g.createImage(W, H, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    depthImg = g.createImage(W, H, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    reflImg = g.createImage(RW, RH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    reflDepth = g.createImage(RW, RH, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
    bloomA = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    bloomB = g.createImage(BW, BH, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    ldrImg = g.createImage(W, H, VK_FORMAT_R8G8B8A8_UNORM, VK_IMAGE_USAGE_COLOR_ATTACHMENT_BIT|VK_IMAGE_USAGE_TRANSFER_SRC_BIT);
    createWindowImages();
}

void Renderer::createSizeFramebuffers(){
    auto& g = *gpu;
    fbRefl = makeFB(g, reflRP, {reflImg.view, reflDepth.view}, RW, RH);
    fbMain = makeFB(g, mainRP, {hdr.view, depthImg.view}, W, H);
    fbLdr = makeFB(g, ldrRP, {ldrImg.view}, W, H);
}

void Renderer::createImages(int width, int height){
    auto& g = *gpu;
    // heightmap
    heightTex = g.createImage(World::HM, World::HM, VK_FORMAT_R32_SFLOAT, VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    // sky LUT
    skyLut = g.createImage(SKY_W, SKY_H, VK_FORMAT_R16G16B16A16_SFLOAT, VK_IMAGE_USAGE_STORAGE_BIT|VK_IMAGE_USAGE_SAMPLED_BIT);
    // shadow map (fixed size)
    shadowImg = g.createImage(SH, SH, VK_FORMAT_D32_SFLOAT, VK_IMAGE_USAGE_DEPTH_STENCIL_ATTACHMENT_BIT|VK_IMAGE_USAGE_SAMPLED_BIT, VK_IMAGE_ASPECT_DEPTH_BIT);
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
    }
    // Persistent sand deformation / footprint map: 2048^2 RGBA8 covering 160 m x 160 m
    // (world x -80..80, z -24..136 -> 7.8 cm/texel), state updated by player footsteps.
    footprintImg = g.createImage(2048, 2048, VK_FORMAT_R8G8B8A8_UNORM,
                                 VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT);
    footprintStaging = g.createBuffer((VkDeviceSize)2048 * 2048 * 4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    footprintCpu.assign((size_t)2048 * 2048 * 4, 0);
    if(footprintStaging.mapped) memset(footprintStaging.mapped, 0, (size_t)2048 * 2048 * 4);
    sampClamp = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);
    sampSky = g.createSampler(VK_FILTER_LINEAR, VK_SAMPLER_ADDRESS_MODE_REPEAT, VK_SAMPLER_MIPMAP_MODE_NEAREST, VK_SAMPLER_ADDRESS_MODE_CLAMP_TO_EDGE);

    // upload zeros into dummy8 (transparent UI) and transition all dummies to sampled
    uint8_t zero8[4] = {0,0,0,0};
    Buf stg = g.createBuffer(4, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    memcpy(stg.mapped, zero8, 4);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, dummy8, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={1,1,1};
        vkCmdCopyBufferToImage(cmd, stg.handle, dummy8.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, dummy8, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, dummy16, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, dummyR32, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy fc{}; fc.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1}; fc.imageExtent = {2048, 2048, 1};
        vkCmdCopyBufferToImage(cmd, footprintStaging.handle, footprintImg.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &fc);
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stg);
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

void Renderer::uploadHeightmap(){
    auto& g = *gpu;
    size_t bytes = (size_t)World::HM * World::HM * sizeof(float);
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    memcpy(stg.mapped, world->heights.data(), bytes);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, heightTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={(uint32_t)World::HM,(uint32_t)World::HM,1};
        vkCmdCopyBufferToImage(cmd, stg.handle, heightTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, heightTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stg);
}

// ---------------------------------------------------------------- procedural geometry
namespace {
struct IcoCache {
    std::vector<V3> verts; std::vector<uint32_t> faces;
};
std::map<int, IcoCache> gIco;
const IcoCache& getIco(int subdiv){
    auto it=gIco.find(subdiv); if(it!=gIco.end()) return it->second;
    IcoCache c;
    const float t=(1.0f+std::sqrt(5.0f))*0.5f;
    V3 v[12] = {
        normalize(V3{-1,t,0}), normalize(V3{1,t,0}), normalize(V3{-1,-t,0}), normalize(V3{1,-t,0}),
        normalize(V3{0,-1,t}), normalize(V3{0,1,t}), normalize(V3{0,-1,-t}), normalize(V3{0,1,-t}),
        normalize(V3{t,0,-1}), normalize(V3{t,0,1}), normalize(V3{-t,0,-1}), normalize(V3{-t,0,1})
    };
    for(auto& p:v) c.verts.push_back(p);
    uint32_t f[20][3] = {
        {0,11,5},{0,5,1},{0,1,7},{0,7,10},{0,10,11},{1,5,9},{5,11,4},{11,10,2},{10,7,6},{7,1,8},
        {3,9,4},{3,4,2},{3,2,6},{3,6,8},{3,8,9},{4,9,5},{2,4,11},{6,2,10},{8,6,7},{9,8,1}
    };
    for(auto& t3:f){ c.faces.push_back(t3[0]); c.faces.push_back(t3[1]); c.faces.push_back(t3[2]); }
    for(int s=0;s<subdiv;s++){
        std::map<uint64_t,uint32_t> mid;
        auto midpoint=[&](uint32_t a,uint32_t b)->uint32_t{
            uint64_t key = a<b ? ((uint64_t)a<<32)|b : ((uint64_t)b<<32)|a;
            auto it2=mid.find(key); if(it2!=mid.end()) return it2->second;
            V3 m = normalize((c.verts[a]+c.verts[b])*0.5f);
            uint32_t idx=(uint32_t)c.verts.size(); c.verts.push_back(m); mid[key]=idx; return idx;
        };
        std::vector<uint32_t> nf; nf.reserve(c.faces.size()*4);
        for(size_t i=0;i<c.faces.size();i+=3){
            uint32_t a=c.faces[i], b=c.faces[i+1], d=c.faces[i+2];
            uint32_t ab=midpoint(a,b), bc=midpoint(b,d), ca=midpoint(d,a);
            nf.insert(nf.end(), {a,ab,ca, b,bc,ab, d,ca,bc, ab,bc,ca});
        }
        c.faces.swap(nf);
    }
    return gIco.emplace(subdiv, std::move(c)).first->second;
}
} // namespace

void Renderer::generateMeshes(){
    auto& g = *gpu;
    auto uploadMesh = [&](Buf& vb, Buf& ib, const std::vector<float>& vdata, const std::vector<uint32_t>& idata){
        size_t vbBytes = vdata.size()*sizeof(float), ibBytes = idata.size()*sizeof(uint32_t);
        vb = g.createBuffer(vbBytes, VK_BUFFER_USAGE_VERTEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
        ib = g.createBuffer(ibBytes, VK_BUFFER_USAGE_INDEX_BUFFER_BIT|VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
        g.uploadToBuffer(vb, vdata.data(), vbBytes);
        g.uploadToBuffer(ib, idata.data(), ibBytes);
    };
    // ---- terrain grid (x in [-300,300], z in [-140,300])
    {
        int NX=440, NZ=330;
        std::vector<float> v; v.reserve(NX*NZ*2);
        for(int j=0;j<NZ;j++){
            float z = -140.0f + (float)j/(NZ-1)*440.0f;
            for(int i=0;i<NX;i++){
                float x = -300.0f + (float)i/(NX-1)*600.0f;
                v.push_back(x); v.push_back(z);
            }
        }
        std::vector<uint32_t> idx; idx.reserve((NX-1)*(NZ-1)*6);
        for(int j=0;j<NZ-1;j++) for(int i=0;i<NX-1;i++){
            uint32_t a=j*NX+i, b=a+1, c=a+NX, d=c+1;
            idx.push_back(a); idx.push_back(b); idx.push_back(c);
            idx.push_back(b); idx.push_back(d); idx.push_back(c);
        }
        terrainIndexCount=(uint32_t)idx.size();
        uploadMesh(terrainVB, terrainIB, v, idx);
    }
    // ---- ocean nonuniform grid (dense near shore/camera, logarithmic to horizon)
    {
        std::vector<float> xs, zs;
        for(float x=-70.0f; x<=70.001f; x+=0.42f) xs.push_back(x);
        for(int i=1;i<=44;i++){ float d=70.0f*std::pow(6500.0f/70.0f, (float)i/44.0f); xs.push_back(d); xs.push_back(-d); }
        std::sort(xs.begin(), xs.end());
        for(float z=-48.0f; z<=16.001f; z+=0.28f) zs.push_back(z);
        for(int i=1;i<=64;i++){ float d=48.0f*std::pow(16000.0f/48.0f, (float)i/64.0f); zs.push_back(-d); }
        std::sort(zs.begin(), zs.end());
        int NX=(int)xs.size(), NZ=(int)zs.size();
        std::vector<float> v; v.reserve(NX*NZ*2);
        for(int j=0;j<NZ;j++) for(int i=0;i<NX;i++){ v.push_back(xs[i]); v.push_back(zs[j]); }
        std::vector<uint32_t> idx; idx.reserve((NX-1)*(NZ-1)*6);
        for(int j=0;j<NZ-1;j++) for(int i=0;i<NX-1;i++){
            uint32_t a=j*NX+i, b=a+1, c=a+NX, d=c+1;
            idx.push_back(a); idx.push_back(b); idx.push_back(c);
            idx.push_back(b); idx.push_back(d); idx.push_back(c);
        }
        oceanIndexCount=(uint32_t)idx.size();
        uploadMesh(oceanVB, oceanIB, v, idx);
    }
    // ---- sculpted granite boulders merged into one mesh
    {
        std::vector<float> v; std::vector<uint32_t> idx;
        for(auto& b : world->boulders){
            const IcoCache& ico = getIco(b.subdiv);
            V3 off{ b.seed*0.137f, b.seed*0.271f, b.seed*0.071f };
            std::vector<V3> pos(ico.verts.size());
            float bed = world->heightAt(b.x, b.z);
            V3 center{ b.x, bed + b.ry*0.26f, b.z };
            float cy=std::cos(b.rot), sy=std::sin(b.rot);
            for(size_t i=0;i<ico.verts.size();i++){
                V3 d = ico.verts[i];
                float n1 = fbm3(d.x*1.45f+off.x, d.y*1.45f+off.y, d.z*1.45f+off.z, 4, b.seed);
                float n2 = fbm3(d.x*3.7f-off.x, d.y*3.7f-off.y, d.z*3.7f-off.z, 3, b.seed+7);
                float n3 = fbm3(d.x*9.0f+off.z, d.y*9.0f+off.x, d.z*9.0f+off.y, 2, b.seed+13);
                float r = 1.0f + 0.46f*(n1-0.5f)*1.4f + 0.17f*(n2-0.5f);
                float facet = std::floor(n2*7.0f)/7.0f;
                r = mixf(r, 1.0f + 0.42f*(n1-0.5f) + 0.16f*(facet-0.5f), 0.52f);
                r += 0.025f*(n3-0.5f);
                if(d.y < -0.15f) r *= 1.0f + (d.y+0.15f)*0.22f;
                V3 lp{ d.x*r*b.rx, d.y*r*b.ry, d.z*r*b.rz };
                // rotated around Y
                V3 rp{ lp.x*cy + lp.z*sy, lp.y, -lp.x*sy + lp.z*cy };
                pos[i] = center + rp;
            }
            std::vector<V3> nrm(pos.size(), V3{0,0,0});
            uint32_t base=(uint32_t)(v.size()/6);
            for(size_t i=0;i<ico.faces.size();i+=3){
                uint32_t a=ico.faces[i], c=ico.faces[i+1], d=ico.faces[i+2];
                V3 fn = cross(pos[c]-pos[a], pos[d]-pos[a]);
                nrm[a]+=fn; nrm[c]+=fn; nrm[d]+=fn;
                idx.push_back(base+a); idx.push_back(base+c); idx.push_back(base+d);
            }
            for(size_t i=0;i<pos.size();i++){
                V3 n = normalize(nrm[i]);
                v.push_back(pos[i].x); v.push_back(pos[i].y); v.push_back(pos[i].z);
                v.push_back(n.x); v.push_back(n.y); v.push_back(n.z);
            }
        }
        rockIndexCount=(uint32_t)idx.size();
        uploadMesh(rockVB, rockIB, v, idx);
        fprintf(stderr, "[tideline] meshes: terrain %u tris, ocean %u tris, rocks %u tris\n",
                terrainIndexCount/3, oceanIndexCount/3, rockIndexCount/3);
    }
}

void Renderer::initParticles(){
    auto& g = *gpu;
    struct PData { float a[4]; float b[4]; };
    std::vector<PData> ps(particleCount);
    RNG rng(0xC0FFEEu);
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
        writeImg(g, ds, 6, dummy16.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSampler(g, ds, 7, sampSky);
        writeImg(g, ds, 8, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 9, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeSsbo(g, ds, 10, particlesBuf, VK_WHOLE_SIZE);
        writeImg(g, ds, 11, footprintImg.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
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

    writeSwashDescriptors();
}

// Swash compute descriptor sets: two parity sets cover both ping-pong directions.
// dsetSwash[p] reads swashTex[p]/bedTex[p] and writes swashTex[1-p]/bedTex[1-p].
void Renderer::writeSwashDescriptors(){
    auto& g = *gpu;
    for(int p=0;p<2;p++){
        VkDescriptorSet ds = dsetSwash[p];
        writeUbo(g, ds, 0, uboSwash, sizeof(SwashUB));
        writeImg(g, ds, 1, heightTex.view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 2, swashTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 3, bedTex[p].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 4, swashTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
        writeImg(g, ds, 5, bedTex[1-p].view, VK_IMAGE_LAYOUT_GENERAL, VK_DESCRIPTOR_TYPE_STORAGE_IMAGE);
    }
}

// Scene sets bind the current (read-only) swash state/bed images at bindings 8 and 9.
void Renderer::writeSceneSwashDescriptors(){
    if(!gpu) return;
    auto& g = *gpu;
    auto upd=[&](VkDescriptorSet ds){
        writeImg(g, ds, 8, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
        writeImg(g, ds, 9, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    };
    upd(dsetShadow); upd(dsetReflect); upd(dsetMain);
    writeImg(g, dsetSim, 4, swashTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
    writeImg(g, dsetSim, 5, bedTex[swashCur].view, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL);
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
    VkShaderModule sSwash = mod(SPV_swash_sim, SPV_swash_sim_size);

    pipeSkyGen = g.makeCompute(skyGenPipeLayout, sSkyGen, "sky_gen_main");
    pipeSim = g.makeCompute(simPipeLayout, sPartSim, "particles_sim_main");
    pipeSwash = g.makeCompute(swashPipeLayout, sSwash, "swash_step_main");
    pipeBloomPre = g.makeCompute(bloomPipeLayout, sBloomPre, "bloom_pre_main");
    pipeBloomH = g.makeCompute(bloomPipeLayout, sBloomH, "bloom_h_main");
    pipeBloomV = g.makeCompute(bloomPipeLayout, sBloomV, "bloom_v_main");

    std::vector<VkVertexInputBindingDescription> b2 = {{0, 8, VK_VERTEX_INPUT_RATE_VERTEX}};
    std::vector<VkVertexInputAttributeDescription> a2 = {{0, 0, VK_FORMAT_R32G32_SFLOAT, 0}};
    std::vector<VkVertexInputBindingDescription> b3 = {{0, 24, VK_VERTEX_INPUT_RATE_VERTEX}};
    std::vector<VkVertexInputAttributeDescription> a3 = {{0, 0, VK_FORMAT_R32G32B32_SFLOAT, 0}, {1, 0, VK_FORMAT_R32G32B32_SFLOAT, 12}};
    std::vector<VkVertexInputBindingDescription> b0; std::vector<VkVertexInputAttributeDescription> a0;

    pipeSky = g.makeGraphics(mainRP, scenePipeLayout, sSkyVS, "sky_vs_main", sSkyFS, "sky_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeTerrain = g.makeGraphics(mainRP, scenePipeLayout, sTerrVS, "terrain_vs_main", sTerrFS, "terrain_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeRock = g.makeGraphics(mainRP, scenePipeLayout, sRockVS, "rock_vs_main", sRockFS, "rock_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeDepth = g.makeGraphics(shadowRP, scenePipeLayout, sDepthVS, "depth_vs_main", sDepthFS, "depth_fs_main", b3, a3,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, true, true, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 0, true);
    pipeOcean = g.makeGraphics(mainRP, scenePipeLayout, sOceanVS, "ocean_vs_main", sOceanFS, "ocean_fs_main", b2, a2,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 1, true, false, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipeParticles = g.makeGraphics(mainRP, scenePipeLayout, sPartVS, "particles_vs_main", sPartFS, "particles_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 2, true, false, VK_COMPARE_OP_LESS, VK_CULL_MODE_NONE, 1, true);
    pipePost = g.makeGraphics(ldrRP, postPipeLayout, sPostVS, "post_vs_main", sPostFS, "post_fs_main", b0, a0,
                             VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST, 0, false, false, VK_COMPARE_OP_ALWAYS, VK_CULL_MODE_NONE, 1, false);

    for(auto m:{sSkyGen,sSkyVS,sSkyFS,sTerrVS,sTerrFS,sOceanVS,sOceanFS,sRockVS,sRockFS,sDepthVS,sDepthFS,sPartSim,sPartVS,sPartFS,sBloomPre,sBloomH,sBloomV,sPostVS,sPostFS,sSwash})
        if(m) vkDestroyShaderModule(g.device, m, nullptr);
}

// ---------------------------------------------------------------- UBO building
void Renderer::buildClipMatrices(const CameraState& cam){
    auto& P = Params::I();
    seaLevel = (float)P.get("ocean.tide", 0.0);
    V3 fwd, right, up; World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
    float fov = radians(cam.fovDeg);
    float aspect = (float)W/(float)H;
    M4 proj = perspective(fov, aspect, 0.1f, 22000.0f);
    M4 view = lookAt(cam.pos, cam.pos + fwd, up);
    M4 clip = proj * view;
    matRows(clip, clipMain);
    M4 mirror = mirrorY(seaLevel);
    M4 clipR = proj * (view * mirror);
    matRows(clipR, clipRefl);

    // sun / shadow camera
    double el = P.get("sun.elevation", 2.35), az = P.get("sun.azimuth", -9.0);
    lightDir = World::sunDirection(el, az);
    float inten = (float)P.get("sun.intensity", 14.0);
    sunDirIntensity = { lightDir.x, lightDir.y, lightDir.z, inten };
    sunColor = { (float)P.get("sun.color.r", 1.0), (float)P.get("sun.color.g", 0.86), (float)P.get("sun.color.b", 0.68), 1.0f };
    V3 focus{ clampf(cam.pos.x + fwd.x*8.0f, -22.0f, 22.0f), 0.35f, clampf(cam.pos.z + fwd.z*8.0f, -18.0f, 28.0f) };
    focus.y = world->heightAt(focus.x, focus.z) + 0.45f;
    V3 eye = focus + lightDir * 120.0f;
    M4 viewS = lookAt(eye, focus, V3{0,1,0});
    M4 projS = ortho(-28.0f, 28.0f, -28.0f, 28.0f, 1.0f, 280.0f);
    M4 clipS = projS * viewS;
    matRows(clipS, clipShadow);
}

void Renderer::setCommon(UboData& d, const CameraState& cam, double time, float dt, int passMode, int pw, int ph, V3 camPosOverride){
    memset(&d, 0, sizeof(d));
    auto& P = Params::I();
    V3 fwd, right, up; World::cameraBasis(cam.yawDeg, cam.pitchDeg, fwd, right, up);
    float tanH = std::tan(radians(cam.fovDeg) * 0.5f);
    float aspect = (float)W/(float)H;
    V3 cp = cam.pos;
    if(passMode == 1) cp.y = 2.0f*seaLevel - cp.y;
    if(camPosOverride.x != 0.0f || camPosOverride.y != 0.0f || camPosOverride.z != 0.0f) cp = camPosOverride;
    set4(d, U_CAMPOS, cp.x, cp.y, cp.z, (float)time);
    set4(d, U_CAMRIGHT, right.x, right.y, right.z, tanH);
    set4(d, U_CAMUP, up.x, up.y, up.z, aspect);
    set4(d, U_CAMFWD, fwd.x, fwd.y, fwd.z, (float)passMode);
    set4(d, U_SUNDIR, sunDirIntensity.x, sunDirIntensity.y, sunDirIntensity.z, sunDirIntensity.w);
    set4(d, U_SUNCOLOR, sunColor.x, sunColor.y, sunColor.z, 1.0f);
    set4(d, U_P0, (float)W, (float)H, 1.0f/(float)W, 1.0f/(float)H);
    set4(d, U_P1, (float)time, dt, seaLevel, (float)P.get("wind.speed", 4.5));
    set4(d, U_P2, (float)P.get("ocean.swell", 1.0), (float)P.get("ocean.choppiness", 0.6), (float)P.get("ocean.foam", 0.85), (float)P.get("ocean.roughness", 0.09));
    set4(d, U_P3, (float)P.get("sand.wetness", 1.0), (float)P.get("sand.ripples", 1.0), (float)P.get("sky.haze", 1.0), (float)P.get("sky.clouds", 0.55));
    set4(d, U_P4, (float)P.get("post.exposure", 1.0), (float)P.get("post.bloom", 0.65), (float)P.get("post.grain", 0.0), (float)P.get("post.vignette", 1.0));
    set4(d, U_P5, (float)passMode, (float)time, 0.0f, (float)P.get("shadow.strength", 1.0));
    set4(d, U_P6, 0.1f, 22000.0f, (float)P.get("debug.view", 0.0), 0.0f);
    set4(d, U_P7, (float)P.get("shadow.bias", 0.0012), 1.0f/(float)SH, 0.0045f, 0.0f);
    set4(d, U_P8, (float)particleCount, 0.0f, 0.0f, 0.0f);
    set4(d, U_P9, 0.0f, 0.0f, seaLevel, 0.0f);
    float wa = (float)P.get("wind.angle", 0.0);
    set4(d, U_P10, playerFeet.x, playerFeet.y, playerFeet.z, playerSpeed);
    set4(d, U_P11, playerVel.x, playerVel.y, playerVel.z, playerFootImpulse);
    set4(d, U_P12, std::sin(wa), std::cos(wa), 0.0f, 0.0f);
}

void Renderer::updateUboBuffers(const CameraState& cam, double time, float dt){
    auto& g = *gpu;
    UboData d;
    // main
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    setRows(d, U_CLIP0, clipMain); writeUboData: g.writeBuffer(uboMain, &d, sizeof(d));
    // reflection
    setCommon(d, cam, time, dt, 1, W, H, V3{});
    setRows(d, U_CLIP0, clipRefl); g.writeBuffer(uboReflect, &d, sizeof(d));
    // shadow
    setCommon(d, cam, time, dt, 2, W, H, V3{});
    setRows(d, U_CLIP0, clipShadow); g.writeBuffer(uboShadow, &d, sizeof(d));
    // post
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    // u.p9.w = 1 -> post.slang encodes linear->sRGB itself (UNORM targets: headless ldrImg + UNORM swapchain)
    set4(d, U_P9, 0.0f, 0.0f, seaLevel, (swapchainReady && swapFormatSrgb) ? 0.0f : 1.0f);
    g.writeBuffer(uboPost, &d, sizeof(d));
    // sky gen
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    set4(d, U_P9, (float)SKY_W, (float)SKY_H, 0.0f, 0.0f);
    g.writeBuffer(uboSky, &d, sizeof(d));
    // bloom passes
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    set4(d, U_P9, (float)BW, (float)BH, 0.0f, 0.0f);
    g.writeBuffer(uboBloomPre, &d, sizeof(d));
    g.writeBuffer(uboBloomH, &d, sizeof(d));
    g.writeBuffer(uboBloomV, &d, sizeof(d));
    // particle sim
    setCommon(d, cam, time, dt, 0, W, H, V3{});
    setRows(d, U_CLIP0, clipMain);
    g.writeBuffer(uboSim, &d, sizeof(d));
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
    const float X0 = -80.0f, Z0 = -24.0f, SIZE = 160.0f, RES = 2048.0f;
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
            uint8_t* px = dst + ((size_t)z * 2048u + (size_t)x) * 4u;
            px[0] = (uint8_t)std::max<int>(px[0], (int)std::lround(clampf(dep * strength, 0.0f, 1.0f) * 255.0f));
            px[1] = (uint8_t)std::max<int>(px[1], (int)std::lround(clampf(comp, 0.0f, 1.0f) * 255.0f));
            px[2] = (uint8_t)std::max<int>(px[2], (int)std::lround(clampf(wetness * strength, 0.0f, 1.0f) * 255.0f));
            px[3] = (uint8_t)std::max<int>(px[3], (int)std::lround(clampf(rim * strength, 0.0f, 1.0f) * 255.0f));
            any = true;
        }
    }
    if(!any) return false;
    ++footprintStamps;
    if(footprintStaging.mapped) memcpy(footprintStaging.mapped, footprintCpu.data(), footprintCpu.size());
    auto& g = *gpu;
    int w = x1 - x0 + 1, h = z1 - z0 + 1;
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                     VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_TRANSFER_WRITE_BIT);
        VkBufferImageCopy c{};
        c.bufferOffset = ((VkDeviceSize)z0 * 2048ull + (VkDeviceSize)x0) * 4ull;
        c.bufferRowLength = 2048; c.bufferImageHeight = 2048;
        c.imageSubresource = {VK_IMAGE_ASPECT_COLOR_BIT, 0, 0, 1};
        c.imageOffset = {x0, z0, 0};
        c.imageExtent = {(uint32_t)w, (uint32_t)h, 1};
        vkCmdCopyBufferToImage(cmd, footprintStaging.handle, footprintImg.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
        g.transition(cmd, footprintImg, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT,
                     VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    });
    return true;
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
    g.transition(cmd, bloomB, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_WRITE_BIT);
    vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeBloomH);
    vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, bloomPipeLayout, 0, 1, &dsetBloomH, 0, nullptr);
    vkCmdDispatch(cmd, (BW+7)/8, (BH+7)/8, 1);
    memBar(VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT|VK_ACCESS_SHADER_WRITE_BIT);
    // V blur: bloomB -> bloomA
    g.transition(cmd, bloomB, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
    g.transition(cmd, bloomA, VK_IMAGE_LAYOUT_GENERAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_WRITE_BIT);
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

void Renderer::cmdUploadUi(VkCommandBuffer cmd){
    if(!uiUploadPending || !gpu) return;
    auto& g = *gpu;
    uiUploadPending = false;
    g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_TRANSFER_BIT, 0, VK_ACCESS_TRANSFER_WRITE_BIT);
    VkBufferImageCopy c{}; c.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1}; c.imageExtent={(uint32_t)W,(uint32_t)H,1};
    vkCmdCopyBufferToImage(cmd, uiStaging.handle, uiTex.image, VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL, 1, &c);
    g.transition(cmd, uiTex, VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TRANSFER_BIT, VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT|VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, VK_ACCESS_TRANSFER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
}

void Renderer::computeBloomAndPost(VkCommandBuffer cmd, bool swapchainTarget){
    cmdBloom(cmd);
    if(!swapchainTarget) cmdPostLdr(cmd);
}

void Renderer::cmdScene(VkCommandBuffer cmd, const CameraState& cam, double time, float dt, bool advanceParticles){
    (void)cam;
    if(skyDirty){ cmdGenerateSky(cmd); skyDirty = false; }
    if(advanceParticles) cmdParticles(cmd, true, time, dt);

    // ---- shadow map pass
    {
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
        vkCmdEndRenderPass(cmd);
        shadowImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
    }
    // ---- reflection pass (planar mirror): sky + rocks with mirrored clip matrix
    {
        VkClearValue cv[2]{};
        cv[0].color = {{0.05f,0.04f,0.05f,1.0f}}; cv[1].depthStencil = {1.0f, 0};
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=reflRP; bi.framebuffer=fbRefl; bi.renderArea={{0,0},{(uint32_t)RW,(uint32_t)RH}}; bi.clearValueCount=2; bi.pClearValues=cv;
        vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
        VkViewport vp{0,0,(float)RW,(float)RH,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
        VkRect2D sc{{0,0},{(uint32_t)RW,(uint32_t)RH}}; vkCmdSetScissor(cmd,0,1,&sc);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &dsetReflect, 0, nullptr);
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeSky);
        vkCmdDraw(cmd, 3, 1, 0, 0);
        if((int)Params::I().get("debug.view", 0.0) != 7){
            vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
            VkDeviceSize off=0; vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
            vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
            vkCmdDrawIndexed(cmd, rockIndexCount, 1, 0, 0, 0);
        }
        vkCmdEndRenderPass(cmd);
        reflImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        reflDepth.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL;
    }
    // ---- main HDR pass
    {
        VkClearValue cv[2]{};
        cv[0].color = {{0.0f,0.0f,0.0f,1.0f}}; cv[1].depthStencil = {1.0f, 0};
        VkRenderPassBeginInfo bi{ VK_STRUCTURE_TYPE_RENDER_PASS_BEGIN_INFO };
        bi.renderPass=mainRP; bi.framebuffer=fbMain; bi.renderArea={{0,0},{(uint32_t)W,(uint32_t)H}}; bi.clearValueCount=2; bi.pClearValues=cv;
        vkCmdBeginRenderPass(cmd, &bi, VK_SUBPASS_CONTENTS_INLINE);
        VkViewport vp{0,0,(float)W,(float)H,0,1}; vkCmdSetViewport(cmd,0,1,&vp);
        VkRect2D sc{{0,0},{(uint32_t)W,(uint32_t)H}}; vkCmdSetScissor(cmd,0,1,&sc);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, scenePipeLayout, 0, 1, &dsetMain, 0, nullptr);
        // sky
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeSky);
        vkCmdDraw(cmd, 3, 1, 0, 0);
        // terrain
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeTerrain);
        VkDeviceSize off=0; vkCmdBindVertexBuffers(cmd, 0, 1, &terrainVB.handle, &off);
        vkCmdBindIndexBuffer(cmd, terrainIB.handle, 0, VK_INDEX_TYPE_UINT32);
        vkCmdDrawIndexed(cmd, terrainIndexCount, 1, 0, 0, 0);
        // rocks
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeRock);
        vkCmdBindVertexBuffers(cmd, 0, 1, &rockVB.handle, &off);
        vkCmdBindIndexBuffer(cmd, rockIB.handle, 0, VK_INDEX_TYPE_UINT32);
        vkCmdDrawIndexed(cmd, rockIndexCount, 1, 0, 0, 0);
        // ocean
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeOcean);
        vkCmdBindVertexBuffers(cmd, 0, 1, &oceanVB.handle, &off);
        vkCmdBindIndexBuffer(cmd, oceanIB.handle, 0, VK_INDEX_TYPE_UINT32);
        vkCmdDrawIndexed(cmd, oceanIndexCount, 1, 0, 0, 0);
        // particles
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_GRAPHICS, pipeParticles);
        vkCmdDraw(cmd, particleCount * 6, 1, 0, 0);
        vkCmdEndRenderPass(cmd);
        hdr.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
        depthImg.layout = VK_IMAGE_LAYOUT_DEPTH_STENCIL_ATTACHMENT_OPTIMAL;
    }
}

bool Renderer::renderFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    (void)uiPixels;
    if(!gpu) return false;
    auto& g = *gpu;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0));
    if(advanceParticles) stepSwash(time, dt);
    buildClipMatrices(cam);
    updateUboBuffers(cam, time, dt);
    VkCommandBuffer cmd = g.beginCmd();
    cmdScene(cmd, cam, time, dt, advanceParticles);
    computeBloomAndPost(cmd, false);
    g.submitCmd(cmd, true);
    return true;
}

bool Renderer::saveLdrPng(const std::string& path){
    if(!gpu) return false;
    auto& g = *gpu;
    size_t bytes = (size_t)W * H * 4;
    Buf stg = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, ldrImg, stg.handle, W, H);
    });
    ldrImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
    int ok = stbi_write_png(path.c_str(), W, H, 4, stg.mapped, W*4);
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
    reflImg.layout = VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL;
    std::vector<uint8_t> out((size_t)RW*RH*4);
    const uint16_t* src = (const uint16_t*)stg.mapped;
    for(size_t i=0;i<(size_t)RW*RH;i++){
        float r = halfToFloat(src[i*4+0]), gg = halfToFloat(src[i*4+1]), b = halfToFloat(src[i*4+2]);
        auto enc=[&](float x){ x = x/(1.0f+fabsf(x)); x = powf(fmaxf(x,0.0f), 1.0f/2.2f); return (uint8_t)clampf(x*255.0f+0.5f,0,255); };
        out[i*4+0]=enc(r); out[i*4+1]=enc(gg); out[i*4+2]=enc(b); out[i*4+3]=255;
    }
    g.destroyBuffer(stg);
    int ok = stbi_write_png(path.c_str(), RW, RH, 4, out.data(), RW*4);
    fprintf(stderr, "[tideline] wrote refl debug %s (%dx%d) ok=%d\n", path.c_str(), RW, RH, ok);
    return ok!=0;
}


// ---------------------------------------------------------------- swash simulation
void Renderer::uploadSwashTextures(const std::vector<float>& state, const std::vector<float>& bed){
    auto& g = *gpu;
    const size_t bytes = (size_t)SWASH_NX * (size_t)SWASH_NZ * 4 * sizeof(float);
    Buf stState = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stBed   = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_SRC_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    memcpy(stState.mapped, state.data(), bytes);
    memcpy(stBed.mapped, bed.data(), bytes);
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
        // parity-1 targets start in SHADER_READ_ONLY layout (undefined content; first step writes them)
        g.transition(cmd, swashTex[1], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, 0);
        g.transition(cmd, bedTex[1],   VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL, VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT, 0, 0);
    });
    g.destroyBuffer(stState);
    g.destroyBuffer(stBed);
}

void Renderer::initSwash(const std::string& mode, float seaLevel){
    if(!gpu || !world) return;
    SwashInitMode m = SwashInitMode::Beach;
    bool ok = parseSwashInitMode(mode, m);
    if(!ok){
        fprintf(stderr,"[sim] unknown --sim-init '%s', falling back to beach\n", mode.c_str());
        m = SwashInitMode::Beach;
    }
    swashInitMode = m;
    SwashParams sp = readSwashParams();
    std::vector<float> state, bed;
    float hExtra = std::fabs(sp.inflowMean) + std::fabs(sp.inflowAmp) + std::fabs(sp.inflowAmp2) + 0.5f;
    SwashInitResult r = buildSwashInitialState(*world, m, seaLevel, sp.inflowMean, hExtra, state, bed);
    uploadSwashTextures(state, bed);
    swashCur = 0;
    simInitVolume = r.volumeM3;
    simMinBed = r.minBed;
    simFrame = 0;
    swashInited = true;
    swashSubstepWarned = 0;
    writeSceneSwashDescriptors();
    fprintf(stderr,"[sim] init mode=%s grid=%dx%d cell=%.2f seaLevel=%.3f volume_m3=%.5f min_bed=%.3f max_bed=%.3f max_depth=%.3f hBound=%.2f wet_cells=%d\n",
            swashInitModeName(m), SWASH_NX, SWASH_NZ, SWASH_CELL, seaLevel, r.volumeM3,
            r.minBed, r.maxBed, r.maxDepth, r.hBound, r.wetCells);
}

void Renderer::stepSwash(double time, float dt){
    if(!gpu || !world) return;
    auto& P = Params::I();
    if(P.get("swash.enabled", 1.0) < 0.5) return;
    if(!swashInited) initSwash("beach", (float)P.get("ocean.tide", 0.0));
    if(!(dt > 0.0f)) return;
    SwashParams sp = readSwashParams();
    int requested = std::max(1, (int)std::lround(sp.substeps));
    float hBound = std::max(1.0f, sp.seaLevel + std::fabs(sp.inflowMean) + std::fabs(sp.inflowAmp) + std::fabs(sp.inflowAmp2)
                                 - (float)simMinBed + 0.5f);
    int nsub = swashSubstepCount(dt, requested, sp.gravity, sp.maxSpeed, hBound, SWASH_CELL);
    if(nsub >= SWASH_SUB_MAX && !swashSubstepWarned){
        fprintf(stderr,"[sim] warning: CFL substep count capped at %d (frameDt=%.4f hBound=%.2f gravity=%.2f maxSpeed=%.2f); solver may be under-resolved in time\n",
                SWASH_SUB_MAX, dt, hBound, sp.gravity, sp.maxSpeed);
        swashSubstepWarned = 1;
    }
    float dtSub = dt / (float)nsub;
    auto& g = *gpu;
    for(int s=0; s<nsub; ++s){
        SwashUB ub;
        fillSwashUB(ub, sp, s, simFrame, (float)(time + (s + 1) * (double)dtSub), dtSub);
        // live player wading coupling (zero strength in headless --shot keeps baseline bit-identical)
        bool wading = (playerSpeed > 0.02f || playerFootImpulse > 0.0f) && std::isfinite(playerFeet.x) && std::isfinite(playerFeet.z);
        ub.u[10][0] = playerFeet.x; ub.u[10][1] = playerFeet.z; ub.u[10][2] = 0.36f; ub.u[10][3] = wading ? 1.0f : 0.0f;
        ub.u[11][0] = playerVel.x; ub.u[11][1] = playerVel.z; ub.u[11][2] = playerFootImpulse; ub.u[11][3] = 0.0f;
        g.writeBuffer(uboSwash, &ub, sizeof(ub));
        int cur = swashCur, nxt = 1 - cur;
        VkCommandBuffer cmd = g.beginCmd();
        // inputs read-only, outputs writable (GENERAL for storage image)
        g.transition(cmd, swashTex[cur], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, bedTex[cur], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, swashTex[nxt], VK_IMAGE_LAYOUT_GENERAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_WRITE_BIT);
        g.transition(cmd, bedTex[nxt], VK_IMAGE_LAYOUT_GENERAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT,
                     VK_ACCESS_SHADER_READ_BIT, VK_ACCESS_SHADER_WRITE_BIT);
        vkCmdBindPipeline(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, pipeSwash);
        vkCmdBindDescriptorSets(cmd, VK_PIPELINE_BIND_POINT_COMPUTE, swashPipeLayout, 0, 1, &dsetSwash[cur], 0, nullptr);
        vkCmdDispatch(cmd, (SWASH_NX + 7) / 8, (SWASH_NZ + 7) / 8, 1);
        // publish outputs for next substep and for graphics sampling
        g.transition(cmd, swashTex[nxt], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                     VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.transition(cmd, bedTex[nxt], VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                     VK_PIPELINE_STAGE_COMPUTE_SHADER_BIT, VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                     VK_ACCESS_SHADER_WRITE_BIT, VK_ACCESS_SHADER_READ_BIT);
        g.submitCmd(cmd, true);
        swashCur = nxt;
        simFrame++;
    }
    writeSceneSwashDescriptors();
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
    Buf stS = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    Buf stB = g.createBuffer(bytes, VK_BUFFER_USAGE_TRANSFER_DST_BIT, VMA_MEMORY_USAGE_CPU_ONLY, true);
    g.immediateSubmit([&](VkCommandBuffer cmd){
        g.copyImageToBuffer(cmd, swashTex[swashCur], stS.handle, SWASH_NX, SWASH_NZ);
        g.copyImageToBuffer(cmd, bedTex[swashCur], stB.handle, SWASH_NX, SWASH_NZ);
    });
    const float* S = (const float*)stS.mapped;
    const float* B = (const float*)stB.mapped;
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
    std::vector<uint8_t> pngDepth(n*4), pngSpeed(n*4), pngFoam(n*4), pngWet(n*4);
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
    }
    mix(S, (size_t)bytes);
    mix(B, (size_t)bytes);
    g.destroyBuffer(stS);
    g.destroyBuffer(stB);
    double drift = (simInitVolume > 1e-9) ? 100.0 * (vol - simInitVolume) / simInitVolume : 0.0;
    if(!prefix.empty()){
        std::string base = prefix;
        if(!base.empty()){
            char c = base.back();
            if(c != '_' && c != '/' && c != (char)92) base += "_";
        }
        auto writePng=[&](const std::string& suffix, const std::vector<uint8_t>& pixels){
            std::string path = base + suffix + ".png";
            int ok = stbi_write_png(path.c_str(), SWASH_NX, SWASH_NZ, 4, pixels.data(), SWASH_NX*4);
            fprintf(stderr, "[sim] wrote %s (%dx%d) ok=%d\n", path.c_str(), SWASH_NX, SWASH_NZ, ok);
        };
        writePng("depth", pngDepth);
        writePng("speed", pngSpeed);
        writePng("foam", pngFoam);
        writePng("wetness", pngWet);
    }
    fprintf(stderr, "[sim] volume_m3 init=%.5f drift_pct=%.5f foam=%.4f stranded=%.4f max_speed=%.3f wet_cells=%d hash=%016llx now=%.5f sediment=%.4f\n",
            simInitVolume, drift, foamMass, strandedMass, maxSpeed, wetCells,
            (unsigned long long)hash, vol, sedimentMass);
    return true;
}

void Renderer::resizeTargets(int width, int height){
    if(!gpu) return;
    width = std::max(width, 32); height = std::max(height, 32);
    auto& g = *gpu;
    g.waitIdle();
    for(auto fb : {fbRefl, fbMain, fbLdr}) if(fb) vkDestroyFramebuffer(g.device, fb, nullptr);
    fbRefl = fbMain = fbLdr = VK_NULL_HANDLE;
    destroySizeDependentImages();
    W = width; H = height; RW = std::max(2, W*2/3); RH = std::max(2, H*2/3); BW = std::max(1, W/2); BH = std::max(1, H/2);
    createSizeDependentImages();
    createSizeFramebuffers();
    writeDescriptors();
    fprintf(stderr, "[tideline] resizeTargets -> %dx%d (refl %dx%d, bloom %dx%d)\n", W, H, RW, RH, BW, BH);
}
void Renderer::setShadowSize(int size){
    fprintf(stderr, "[tideline] setShadowSize runtime resize not implemented yet (requested %d)\n", size);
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

    resizeTargets((int)swapExtent.width, (int)swapExtent.height);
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
    resizeTargets((int)swapExtent.width, (int)swapExtent.height);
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
    uiUploadPending = false;
}

bool Renderer::presentFrame(const CameraState& cam, double time, float dt, bool advanceParticles, const uint8_t* uiPixels){
    if(!gpu || !swapchainReady) return false;
    auto& g = *gpu;
    swapOutOfDate = false;
    if(!swashInited) initSwash("beach", (float)Params::I().get("ocean.tide", 0.0));
    if(vkWaitForFences(g.device, 1, &fence, VK_TRUE, UINT64_MAX) != VK_SUCCESS) return false;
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

    if(advanceParticles) stepSwash(time, dt);
    buildClipMatrices(cam);
    updateUboBuffers(cam, time, dt);

    // Upload the CPU UI overlay into uiStaging (copied to uiTex inside frameCmd).
    bool uiUpload = false;
    if(uiImage && uiImage->dirty && uiImage->w == W && uiImage->h == H && uiStaging.mapped &&
       uiImage->pixels.size() >= (size_t)W*(size_t)H*4){
        memcpy(uiStaging.mapped, uiImage->pixels.data(), (size_t)W*(size_t)H*4);
        vmaFlushAllocation(g.allocator, uiStaging.alloc, 0, VK_WHOLE_SIZE);
        uiImage->dirty = false;
        uiUpload = true;
    } else if(uiPixels && uiStaging.mapped){
        memcpy(uiStaging.mapped, uiPixels, (size_t)W*(size_t)H*4);
        vmaFlushAllocation(g.allocator, uiStaging.alloc, 0, VK_WHOLE_SIZE);
        uiUpload = true;
    }
    uiUploadPending = uiUpload;

    if(vkResetCommandBuffer(frameCmd, 0) != VK_SUCCESS) return false;
    VkCommandBufferBeginInfo bi{ VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO };
    bi.flags = VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT;
    if(vkBeginCommandBuffer(frameCmd, &bi) != VK_SUCCESS) return false;
    cmdUploadUi(frameCmd);
    cmdScene(frameCmd, cam, time, dt, advanceParticles);
    cmdBloom(frameCmd);
    if(!pendingShotPath.empty()) cmdPostLdr(frameCmd);
    cmdPostSwap(frameCmd, img);
    if(vkEndCommandBuffer(frameCmd) != VK_SUCCESS) return false;

    VkPipelineStageFlags waitStage = VK_PIPELINE_STAGE_COLOR_ATTACHMENT_OUTPUT_BIT;
    VkSubmitInfo si{ VK_STRUCTURE_TYPE_SUBMIT_INFO };
    si.waitSemaphoreCount = 1; si.pWaitSemaphores = &semAcquire; si.pWaitDstStageMask = &waitStage;
    si.commandBufferCount = 1; si.pCommandBuffers = &frameCmd;
    si.signalSemaphoreCount = 1; si.pSignalSemaphores = &semRender;
    r = vkQueueSubmit(g.queue, 1, &si, fence);
    if(r != VK_SUCCESS){ fprintf(stderr, "[vk] present vkQueueSubmit failed: %s\n", vkResultStr(r)); return false; }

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
