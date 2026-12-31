#include "render/renderer.h"
#include "render/scene_triangles.h"
#include "core/params.h"
#include "shaders_embedded.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace tl {

// This layout only extends the common graphics layout. Set 0 (sun pages,
// material textures, water state and camera) stays bound across both paths.
bool Renderer::createRayPipeline(){
    auto& g=*gpu;
    if(!g.hasRayQuery) return false;
    rays.binding=g.createSetLayout({{0,VK_DESCRIPTOR_TYPE_ACCELERATION_STRUCTURE_KHR,1,
                                     VK_SHADER_STAGE_FRAGMENT_BIT,nullptr}});
    if(!rays.binding) return false;
    rays.layout=g.createPipeLayout({sceneLayout,rays.binding});
    if(!rays.layout) return false;
    rays.pool=g.createPool(1,{{VK_DESCRIPTOR_TYPE_ACCELERATION_STRUCTURE_KHR,1}});
    if(!rays.pool) return false;
    rays.set=g.allocSet(rays.pool,rays.binding);
    if(!rays.set) return false;

    auto vs=g.createShader(SPV_terrain_ray_vs,SPV_terrain_ray_vs_size);
    auto fs=g.createShader(SPV_terrain_ray_fs,SPV_terrain_ray_fs_size);
    if(vs && fs){
        uint32_t pass=world->surfaceMode() ? 5 : 1;
        VkSpecializationMapEntry entry{0,0,sizeof(pass)};
        VkSpecializationInfo spec{1,&entry,sizeof(pass),&pass};
        rays.pipeline=g.makeGraphics(mainRP,rays.layout,vs,"terrain_vs_main",fs,"terrain_fs_main",
            {{0,8,VK_VERTEX_INPUT_RATE_VERTEX}},{{0,0,VK_FORMAT_R32G32_SFLOAT,0}},
            VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,0,true,true,VK_COMPARE_OP_LESS,VK_CULL_MODE_NONE,
            1,true,true,&spec);
    }
    if(vs) vkDestroyShaderModule(g.device,vs,nullptr);
    if(fs) vkDestroyShaderModule(g.device,fs,nullptr);
    return rays.pipeline!=VK_NULL_HANDLE;
}

void Renderer::destroyRayLighting(){
    auto device=gpu->device;
    if(rays.pipeline) vkDestroyPipeline(device,rays.pipeline,nullptr);
    if(rays.pool) vkDestroyDescriptorPool(device,rays.pool,nullptr);
    if(rays.layout) vkDestroyPipelineLayout(device,rays.layout,nullptr);
    if(rays.binding) vkDestroyDescriptorSetLayout(device,rays.binding,nullptr);
    rays.pipeline=VK_NULL_HANDLE;
    rays.pool=VK_NULL_HANDLE;
    rays.layout=VK_NULL_HANDLE;
    rays.binding=VK_NULL_HANDLE;
    rays.set=VK_NULL_HANDLE;
    rays.scene.clear();
    rays.active=rays.requested=rays.failed=false;
    rays.dirty=true;
    rays.settling=0;
}

// Run only after the previous frame has completed, before recording any
// draw that could read the TLAS. The old scene must never shade edited land.
void Renderer::prepareRayLighting(const CameraState& cam){
    auto& p=Params::I();
    rays.active=false;
    if(p.get("render.rayTracing",0)<=0.5){
        if(rays.requested){
            destroyRayLighting();
            std::fprintf(stderr,"[rt] disabled, using raster lighting\n");
        }
        return;
    }
    const auto cap=uint64_t(std::clamp(p.get("render.rayMiB",64),0.,256.)*textureMiB);
    const bool changed=!rays.requested || cap!=rays.budget;
    rays.requested=true;
    rays.budget=cap;
    if(!gpu->hasRayQuery){
        if(changed) std::fprintf(stderr,"[rt] raster fallback, VK_KHR_ray_query unavailable\n");
        return;
    }
    if(changed){
        rays.scene.clear();
        rays.failed=false;
        rays.settling=0;
    }
    if(lastCamUnder || p.get("shadow.strength",1)<=0 || p.get("shadow.terrain",1)<=0.5 || p.get("debug.view",0)!=0 ||
       p.get("debug.surface",0)!=0 || p.get("render.terrainVariants",1)<=0.5) return;

    // Geometry is anchored in world coordinates. Choose a 24 m square
    // half-extent for a 14 m receiver range plus 5 m rays and 5 m travel.
    const bool moved=std::abs(cam.pos.x-rays.origin.x)>5 || std::abs(cam.pos.z-rays.origin.z)>5;
    if(rays.dirty || moved){
        const bool replacing=rays.scene.ready();
        rays.scene.clear();
        if(!headless && rays.dirty && (replacing || rays.settling)) rays.settling=2;
        rays.dirty=false;
        rays.failed=false;
        rays.origin=cam.pos;
    }
    if(rays.settling){ --rays.settling; return; }
    if(rays.failed || deferTargetResize) return;
    if(rays.scene.ready()){ rays.active=true; return; }

    auto fallback=[&](const char* reason){
        rays.scene.clear();
        rays.failed=true;
        std::fprintf(stderr,"[rt] raster fallback, %s (cap %llu bytes)\n",reason,
                     (unsigned long long)cap);
    };
    const auto available=std::min<uint64_t>(cap,gpu->localTextureBudget());
    const auto geometryCap=std::min<uint64_t>(8*textureMiB,available/2);
    std::span<const float> clastStream;
    if(!clastRest.empty()){
        if(!clastVB.mapped){ fallback("fragment vertices unavailable"); return; }
        clastStream={static_cast<const float*>(clastVB.mapped),clastRest.size()};
    }
    SceneTriangles mesh;
    if(!mesh.gather(*world,rockAudioMesh,terrainX,terrainZ,cam.pos,24,geometryCap,clastStream)){
        fallback("no local triangles or geometry over budget");
        return;
    }
    const uint64_t staging=mesh.vertices.capacity()*sizeof(V3)+mesh.indices.capacity()*sizeof(uint32_t);
    if(staging>=available || !rays.scene.build(*gpu,mesh.vertices,mesh.indices,available-staging)){
        fallback("acceleration build unavailable or over budget");
        return;
    }
    if(!rays.pipeline && !createRayPipeline()){
        destroyRayLighting();
        rays.requested=true;
        rays.dirty=false;
        fallback("unable to create query pipeline");
        return;
    }
    if(!rays.scene.writeDescriptor(rays.set,0)){
        fallback("missing acceleration descriptor");
        return;
    }
    rays.origin=cam.pos;
    rays.active=true;
    ++rays.builds;
    std::fprintf(stderr,"[rt] active terrain=%u rock=%u gravel=%u clast=%u bytes=%llu\n",
                 mesh.groundTriangles,mesh.rockTriangles,mesh.gravelTriangles,mesh.clastTriangles,
                 (unsigned long long)rays.scene.residentBytes());
}

} // namespace tl
