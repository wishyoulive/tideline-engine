#include "render/renderer.h"
#include "sim/coast_archive.h"
#include "sim/cpu_coast_archive.h"
#include "sim/coast_remap.h"
#include "core/params.h"
#include <algorithm>
#include <cstring>

namespace tl {
namespace {
using State=CoastCheckpoint;
State::Block packBytes(const void* ptr,size_t size){
    return packState({static_cast<const uint8_t*>(ptr),size});
}
} // namespace

// CPU stepping reuses these buffers each frame. GPU play only needs them at
// save or load time. Keep them outside the normal resident GPU working set.
void Renderer::releaseCoastStage(){
    for(auto& b:coastStage) if(b.handle) gpu->destroyBuffer(b);
}
bool Renderer::ensureCoastStage(){
    for(auto& b:coastStage){
        if(b.mapped) continue;
        b=gpu->createBuffer(State::planeBytes,VK_BUFFER_USAGE_TRANSFER_SRC_BIT |
            VK_BUFFER_USAGE_TRANSFER_DST_BIT,VMA_MEMORY_USAGE_CPU_ONLY,true);
        if(!b.mapped){
            releaseCoastStage();
            std::fprintf(stderr,"[save] could not allocate coast staging buffers\n");
            return false;
        }
    }
    return true;
}

bool Renderer::captureCoast(CoastCheckpoint& dest){
    if(!swashInited || !gpu || !world || particleCount!=sceneParticles) return false;
    auto& g=*gpu;
    if(vkDeviceWaitIdle(g.device)!=VK_SUCCESS) return false;
    // Finish exactly the work the next tick would consume, before copying.
    consumeProbes();
    consumeCoastTiles();
    State next;
    next.backend=coastBackend;
    next.mode=int(swashInitMode);
    next.initialVolume=simInitVolume;
    next.minBed=simMinBed;
    next.frame=simFrame;
    next.tileTime=swTileAccum;
    next.sound=swAudio;
    next.shoreValid=swTileShoreValid;
    if(swTileShoreValid) next.shore=swTileShoreData;
    next.water=swTileWater;
    next.probes=probes;
    if(!probes.empty()) next.samples=probeData;
    next.step=waveStep;
    if(next.step.pending){
        if(vmaInvalidateAllocation(g.allocator,waveSignals.alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS) return false;
        next.step.observe(static_cast<const float*>(waveSignals.mapped),COAST_SIGNAL_TILES);
        next.step.pending=false;
    }
    if(coastBackend==0){
        if(!coast || !coast->sim.grid) return false;
        next.cpu=encodeCpuCoast(coast->sim);
        if(next.cpu.empty()) return false;
    } else if(!ensureCoastStage()) return false;
    auto dust=g.createBuffer(State::particleBytes,VK_BUFFER_USAGE_TRANSFER_DST_BIT,
                             VMA_MEMORY_USAGE_GPU_TO_CPU,true);
    if(dust.mapped){
        g.immediateSubmit([&](VkCommandBuffer cmd){
            if(coastBackend==1){
                std::array<Img*,5> planes={&swashTex[swashCur],&bedTex[swashCur],&foamTex[swashCur],
                                          &foamAuxTex[swashCur],&shoreTex[swashCur]};
                for(unsigned i=0;i<planes.size();++i)
                    g.copyImageToBuffer(cmd,*planes[i],coastStage[i].handle,SWASH_NX,SWASH_NZ);
            }
            VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
            barrier.srcAccessMask=VK_ACCESS_MEMORY_WRITE_BIT;
            barrier.dstAccessMask=VK_ACCESS_TRANSFER_READ_BIT;
            vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,
                                 0,1,&barrier,0,nullptr,0,nullptr);
            VkBufferCopy area{0,0,State::particleBytes};
            vkCmdCopyBuffer(cmd,particlesBuf.handle,dust.handle,1,&area);
        });
        if(vmaInvalidateAllocation(g.allocator,dust.alloc,0,VK_WHOLE_SIZE)==VK_SUCCESS)
            next.particles=packBytes(dust.mapped,State::particleBytes);
    }
    if(dust.handle) g.destroyBuffer(dust);
    bool ok=!next.particles.empty();
    if(coastBackend==1){
        for(int i=0;i<5 && ok;++i){
            auto& b=coastStage[i];
            if(vmaInvalidateAllocation(g.allocator,b.alloc,0,VK_WHOLE_SIZE)==VK_SUCCESS)
                next.planes[i]=packBytes(b.mapped,State::planeBytes);
            ok=!next.planes[i].empty();
        }
        releaseCoastStage();
    }
    if(ok) dest=std::move(next);
    return ok;
}

bool Renderer::restoreCoast(const State& s){
    if(!s.active()) return true;
    if(!swashInited || !gpu || !world || particleCount!=sceneParticles) return false;
    auto& g=*gpu;
    std::vector<uint8_t> dust,raw;
    if(!unpackParticles(s.particles,dust)) return false;
    if((coastBackend==1 || s.backend==1 || !displayCells.mapped) && !ensureCoastStage()) return false;
    const bool chart=world->surfaceMode() && s.mode==int(SwashInitMode::Beach);
    bool emptyWater=coastBackend==1 && s.backend==1 && chart && s.initialVolume==0;
    auto restoreFields=[&](){
        std::array<float*,5> dst;
        for(int i=0;i<5;++i) dst[i]=static_cast<float*>(coastStage[i].mapped);
        std::vector<float> terrain;
        if(s.backend!=coastBackend){
            terrain.resize(SWASH_NX*SWASH_NZ);
            for(int j=0;j<SWASH_NZ;++j) for(int i=0;i<SWASH_NX;++i){
                float x,z;
                swashCellCenter(i,j,x,z);
                terrain[j*SWASH_NX+i]=std::max(world->heightAt(x,z),world->rockTopAt(x,z));
            }
        }
        if(s.backend==0){
            CoastWorldSim temporary;
            if(coastBackend==1 && !temporary.init(*world,swashInitModeName(SwashInitMode(s.mode)),
                Params::I().getf("ocean.tide",0),Params::I().get("shore.capillary",0.2))) return false;
            auto& sim=coastBackend==1 ? temporary.sim : coast->sim;
            if(!decodeCpuCoast(sim,s.cpu)) return false;
            if(chart){
                // CPU archives contain absolute bed heights. A shovel may
                // have changed this chart while its waves were inactive.
                // Rebase the eroded bed before any backend conversion,
                // retaining the conserved water, sediment and momentum.
                for(int j=0;j<sim.ny;++j) for(int i=0;i<sim.nx;++i){
                    const double x=sim.x0+(i+.5)*sim.cell,z=sim.z0+(j+.5)*sim.cell;
                    const double h=std::max(world->heightAt(x,z),world->rockTopAt(x,z));
                    const int k=j*sim.nx+i;
                    if(h!=sim.baseElev[k]){
                        sim.grid->bed[k]+=h-sim.baseElev[k];
                        sim.baseElev[k]=h;
                    }
                    sim.material[k]=CoastWorldSim::materialAt(*world,x,z);
                }
            }
            if(coastBackend==1 && !raiseCoast(sim,dst,terrain.data())) return false;
        } else {
            std::array<const float*,5> src;
            for(int i=0;i<5;++i){
                if(!unpackPlane(s.planes[i],i,raw)) return false;
                // The fifth image stores independent wind, rain and footprint
                // history. Only truly empty water/bed/gas planes can sleep.
                if(i<4 && emptyWater)
                    emptyWater=std::all_of(raw.begin(),raw.end(),[](uint8_t b){return b==0;});
                std::memcpy(dst[i],raw.data(),State::planeBytes);
                src[i]=dst[i];
            }
            if(coastBackend==0 && !lowerCoast(coast->sim,src,terrain.data())) return false;
        }
        if(coastBackend==0) return fillCoastStaging();
        else for(auto& b:coastStage)
            if(vmaFlushAllocation(g.allocator,b.alloc,0,VK_WHOLE_SIZE)!=VK_SUCCESS) return false;
        return true;
    };
    if(!restoreFields()){
        if(coastBackend==1 || displayCells.mapped) releaseCoastStage();
        return false;
    }
    g.immediateSubmit([&](VkCommandBuffer cmd){
        recordCoastUpload(cmd);
        if(emptyWater && !dryWaterGrids){
            // Only the active fields are saved. The dormant solver also
            // reads the spare images without a preceding swash dispatch.
            VkImageSubresourceRange range{VK_IMAGE_ASPECT_COLOR_BIT,0,1,0,1};
            VkClearColorValue clear{};
            for(auto* im:{&swashTex[1],&bedTex[1],&foamTex[1],&foamAuxTex[1]}){
                g.transition(cmd,*im,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,
                    VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_PIPELINE_STAGE_TRANSFER_BIT,
                    VK_ACCESS_MEMORY_READ_BIT|VK_ACCESS_MEMORY_WRITE_BIT,VK_ACCESS_TRANSFER_WRITE_BIT);
                vkCmdClearColorImage(cmd,im->image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,&clear,1,&range);
                g.transition(cmd,*im,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,
                    VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                    VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
            }
        }
    });
    dryWaterGrids=emptyWater;
    if(coastBackend==1 || displayCells.mapped) releaseCoastStage();
    g.uploadToBuffer(particlesBuf,dust.data(),dust.size());
    swashCur=0;
    swashInitMode=SwashInitMode(s.mode);
    simFrame=s.frame;
    simInitVolume=s.initialVolume;
    simMinBed=chart ? std::min(simMinBed,s.minBed) : s.minBed;
    swAudio=s.sound;
    swTileAccum=s.tileTime;
    swTilePending=-1;
    pendingProbes.clear();
    if(coastBackend==s.backend){
        waveStep=s.step;
        swTileShoreValid=s.shoreValid;
        swTileShoreData=s.shore;
        swTileWater=s.water;
        probes=s.probes;
        probeData=s.samples;
    } else {
        // The prior backend's signal speeds and patch indices no longer apply.
        waveStep={};
        swTileShoreValid=false;
        swTileWater.clear();
        probes.clear();
        if(coastBackend==1){
            g.immediateSubmit([&](VkCommandBuffer cmd){recordProbes(cmd);});
            consumeProbes();
        }
    }
    writeSceneSwashDescriptors();
    return true;
}

} // namespace tl
