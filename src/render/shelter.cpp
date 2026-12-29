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
    phys::CampFrame::Loads load;
    load.wind={speed*std::sin(angle),0,speed*std::cos(angle)};
    load.rainKgM2s=rain.liquid()*Precipitation::maxFlux;
    load.snowKgM2s=rain.intensity*rain.snowFraction*Precipitation::maxFlux;
    load.airTempC=rain.airTempC;
    load.humidity=std::clamp(foliageWeather.humidity,0.,1.);
    const double pressure=weatherCoupled() ? air.now.pressure : p.get("weather.pressure",101325);
    load.airDensity=std::clamp(pressure/(287.05*(load.airTempC+273.15)),0.,1000.);
    int steps=std::clamp(int(p.get("fabric.substeps",8)+0.5),4,32);
    uint32_t i=0;
    for(auto& camp:session.work.camps){
        ++i;
        if(!camp.roof) continue;
        auto& cloth=camp.membrane;
        int solve=steps;
        if(detailView.enabled && speed<10 && !cloth.ruptures() && !camp.frame.failed()){
            auto view=detailView.sample({float(camp.x),float(camp.y+1.8),float(camp.z)},1.6f);
            // Keep the 120 Hz contact clock. Reduce the internal predictions
            // only when the 8 mm contact thickness is well below one pixel.
            if(!view.protectedArea && view.pixelsPerMetre*0.008f<0.25f*view.tolerance)
                solve=std::max(4,solve/2);
        }
        double impactJ=0;
        if(dt>0 && camp.advanceRoof(dt,scene,load,solve,&impactJ)) shadowDirty=true;
        if(impactJ>0){
            auto centre=camp.mount().point(0.5,0.5);
            contacts.emit({{float(centre.x),float(centre.y),float(centre.z)},ContactMaterial::Timber,
                           float(impactJ),2*float(phys::CampFrame::halfX),float(camp.frame.wetness())});
        }
        auto first=uint32_t(shelterVertices.size());
        float fibre=float(hash32(session.seed^i)>>8)*(1.f/16777216.f);
        // Snow mass per horizontal square metre, converted to water-equivalent mm.
        const float snow=float(camp.frame.snowKg()/phys::CampFrame::planArea);
        for(const auto& n:cloth.nodes){
            shelterVertices.push_back({{float(n.pos.x),float(n.pos.y),float(n.pos.z)},
                                       {float(n.normal.x),float(n.normal.y),float(n.normal.z)},
                                       {float(n.u),float(n.v),float(n.water/phys::Fabric::Material{}.capacity)},
                                       {fibre,n.attached ? snow : 0.f,0}});
        }
        for(uint32_t index:cloth.indices) shelterIndices.push_back(first+index);
    }
    if(previous!=shelterIndices.size()) shadowDirty=true;
}

// Both animated meshes use the 48-byte solid stream. Upload only once the
// previous frame has released the buffers and retain capacity between poses.
void Renderer::uploadActors(){
    // Between 20 Hz growth snapshots the sheet and its rigid supporting
    // poles can move several centimetres. Publish just those node ranges.
    if(shelterUpload && !shelterIndices.empty() && foliageReady && foliageNodeBuf.mapped &&
       foliage.snapshot.structureVersion==foliage.structureVersion){
        auto& snapshot=foliage.snapshot;
        for(size_t i=0;i<foliage.plants.size();++i){
            const auto& p=foliage.plants[i];
            if(!p.construction || i>=snapshot.plantNodeBase.size()) continue;
            const size_t start=snapshot.plantNodeBase[i];
            if(start+p.nodes.size()>snapshot.nodes.size() || start+p.nodes.size()>foliageNodeCap) continue;
            for(size_t n=0;n<p.nodes.size();++n){
                auto& node=snapshot.nodes[start+n];
                for(int k=0;k<3;++k) node.pos[k]=float(p.nodes[n].worldPos[k]);
                for(int k=0;k<4;++k) node.quat[k]=float(p.nodes[n].worldQuat[k]);
            }
            const size_t stride=sizeof(phys::fol::FoliageGpuNode);
            gpu->writeBuffer(foliageNodeBuf,snapshot.nodes.data()+start,p.nodes.size()*stride,start*stride);
        }
    }
    auto upload=[&](Buf& buf,auto& data,VkBufferUsageFlags usage){
        VkDeviceSize bytes=data.size()*sizeof(data[0]);
        if(buf.size<bytes || !buf.mapped){
            gpu->destroyBuffer(buf);
            buf=gpu->createBuffer(bytes*2,usage,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
        }
        if(!buf.mapped) return false;
        gpu->writeBuffer(buf,data.data(),bytes);
        return true;
    };
    auto publish=[&](bool& dirty,Buf& vb,Buf& ib,auto& vertices,auto& indices){
        if(!dirty) return;
        dirty=!indices.empty() && (!upload(vb,vertices,VK_BUFFER_USAGE_VERTEX_BUFFER_BIT) ||
                                   !upload(ib,indices,VK_BUFFER_USAGE_INDEX_BUFFER_BIT));
    };
    publish(shelterUpload,shelterVB,shelterIB,shelterVertices,shelterIndices);
    publish(handUpload,handVB,handIB,handMesh.vertices,handMesh.indices);
}

void Renderer::drawActors(VkCommandBuffer cmd,bool depthOnly){
    auto draw=[&](VkPipeline pipeline,const Buf& vb,const Buf& ib,uint32_t count){
        if(!count) return;
        VkDeviceSize offset=0;
        vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,depthOnly?pipeDepth:pipeline);
        vkCmdBindVertexBuffers(cmd,0,1,&vb.handle,&offset);
        vkCmdBindIndexBuffer(cmd,ib.handle,0,VK_INDEX_TYPE_UINT32);
        vkCmdDrawIndexed(cmd,count,1,0,0,0);
    };
    if(!shelterUpload) draw(pipeWeave,shelterVB,shelterIB,uint32_t(shelterIndices.size()));
    if(!handUpload) draw(pipeGrip,handVB,handIB,uint32_t(handMesh.indices.size()));
}

} // namespace tl
