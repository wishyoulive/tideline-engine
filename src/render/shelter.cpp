#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/precipitation.h"

namespace tl {

// Step the same sheet used by the exposure and checkpoint paths. Geometry is
// staged on the CPU here. Only publish it after the previous GPU fence signals.
void Renderer::stageShelters(Checkpoint& session,double dt){
    const size_t previous=shelterIndices.size();
    shelterIndices.clear();
    shelterVertices.clear();
    if(previous || !session.work.camps.empty()) shelterUpload=true;
    if(session.work.camps.empty()) return;
    auto scene=sceneQuery();
    const auto& p=Params::I();
    const auto rain=precipitation(p,float(foliageWeather.rainRate/Precipitation::maxFlux),
                                 float(foliageWeather.airTempC));
    double speed=p.get("wind.speed",4.5), angle=p.get("wind.angle",0);
    phys::rd::Vec3 air{speed*std::sin(angle),0,speed*std::cos(angle)};
    int steps=std::clamp(int(p.get("fabric.substeps",8)+0.5),4,32);
    uint32_t i=0;
    for(auto& camp:session.work.camps){
        ++i;
        if(!camp.roof) continue;
        auto& cloth=camp.membrane;
        int solve=steps;
        if(detailView.enabled && speed<10 && !cloth.ruptures()){
            auto view=detailView.sample({float(camp.x),float(camp.y+1.8),float(camp.z)},1.6f);
            // Keep the 120 Hz contact clock. Reduce the internal predictions
            // only when the 8 mm contact thickness is well below one pixel.
            if(!view.protectedArea && view.pixelsPerMetre*0.008f<0.25f*view.tolerance)
                solve=std::max(4,solve/2);
        }
        if(dt>0) cloth.advance(dt,scene,air,rain.liquid()*Precipitation::maxFlux,solve);
        auto first=uint32_t(shelterVertices.size());
        float fibre=float(hash32(session.seed^i)>>8)*(1.f/16777216.f);
        for(const auto& n:cloth.nodes){
            shelterVertices.push_back({{float(n.pos.x),float(n.pos.y),float(n.pos.z)},
                                       {float(n.normal.x),float(n.normal.y),float(n.normal.z)},
                                       {float(n.u),float(n.v),float(n.water/phys::Fabric::Material{}.capacity)},
                                       {fibre,0,0}});
        }
        for(uint32_t index:cloth.indices) shelterIndices.push_back(first+index);
    }
    if(previous!=shelterIndices.size()) shadowDirty=true;
}

void Renderer::uploadShelters(){
    if(!shelterUpload) return;
    shelterUpload=false;
    if(shelterIndices.empty()) return;
    auto upload=[&](Buf& buf,auto& data,VkBufferUsageFlags usage){
        VkDeviceSize bytes=data.size()*sizeof(data[0]);
        if(buf.size<bytes || !buf.mapped){
            gpu->destroyBuffer(buf);
            buf=gpu->createBuffer(bytes*2,usage,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
        }
        if(buf.mapped) gpu->writeBuffer(buf,data.data(),bytes);
        else shelterUpload=true;
    };
    upload(shelterVB,shelterVertices,VK_BUFFER_USAGE_VERTEX_BUFFER_BIT);
    upload(shelterIB,shelterIndices,VK_BUFFER_USAGE_INDEX_BUFFER_BIT);
}

void Renderer::drawShelters(VkCommandBuffer cmd,bool depthOnly){
    if(shelterIndices.empty() || shelterUpload) return;
    VkDeviceSize offset=0;
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,depthOnly?pipeDepth:pipeWeave);
    vkCmdBindVertexBuffers(cmd,0,1,&shelterVB.handle,&offset);
    vkCmdBindIndexBuffer(cmd,shelterIB.handle,0,VK_INDEX_TYPE_UINT32);
    vkCmdDrawIndexed(cmd,uint32_t(shelterIndices.size()),1,0,0,0);
}

} // namespace tl
