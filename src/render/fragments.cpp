#include "render/renderer.h"
#include "core/params.h"
#include <cstring>

namespace tl {

void Renderer::addClastBodies(size_t first){
    for(size_t i=first; i<world->clasts.size(); ++i){
        const RockClast& c=world->clasts[i];
        phys::RoundBody& b=clasts.emplace_back();
        b.pos[0]=c.center.x; b.pos[1]=c.center.y; b.pos[2]=c.center.z;
        b.radius=c.radius;
        b.massKg=c.massKg;
        b.dragArea=phys::rd::kPi*b.radius*b.radius;
        const int material=int(world->rocks[c.parent].ident.y);
        b.contactMaterial=material==5 ? phys::rd::RIGID_BASALT : phys::rd::RIGID_GRANITE;
    }
}

void Renderer::rebuildClasts(){
    rays.dirty=true;
    // Called after a fence at a fracture or sector boundary. Keep the host
    // lattice coordinates of each vertex when rotating the visible fragment.
    auto& g=*gpu;
    g.destroyBuffer(clastVB);
    clastRest.clear();
    clastFirst.clear();
    if(clasts.empty()) return;
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    for(const auto& c:world->clasts){
        clastFirst.push_back(uint32_t(clastRest.size()/12));
        generateRockClastMeshData(*world,c,vertices,indices);
        for(auto j:indices){
            const auto* v=vertices.data()+12*j;
            clastRest.insert(clastRest.end(),v,v+12);
        }
    }
    clastFirst.push_back(uint32_t(clastRest.size()/12));
    if(clastRest.empty()) return;
    clastVB=g.createBuffer(clastRest.size()*sizeof(float),VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
                          VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    updateClasts(true);
}

void Renderer::updateClasts(bool force){
    if(clasts.empty() || !clastVB.mapped) return;
    auto* stream=static_cast<float*>(clastVB.mapped);
    size_t first=clastRest.size(), end=0;
    for(size_t i=0;i<clasts.size();++i){
        const auto& b=clasts[i];
        // Keep the final substep in which the fragment came to rest.
        if(!force && b.resting && b.stillTime>0.40 &&
           world->clasts[i].center.x==float(b.pos[0]) && world->clasts[i].center.y==float(b.pos[1]) &&
           world->clasts[i].center.z==float(b.pos[2])) continue;
        phys::rd::Quat rotation(b.quat[3],b.quat[0],b.quat[1],b.quat[2]);
        world->clasts[i].center={float(b.pos[0]),float(b.pos[1]),float(b.pos[2])};
        size_t start=12*clastFirst[i];
        first=std::min(first,start);
        end=12*clastFirst[i+1];
        for(size_t v=start;v<end;v+=12){
            auto p=rotation.rotate({clastRest[v],clastRest[v+1],clastRest[v+2]});
            auto n=rotation.rotate({clastRest[v+3],clastRest[v+4],clastRest[v+5]});
            for(int k=0;k<3;++k){
                stream[v+k]=float(p[k]+b.pos[k]);
                stream[v+k+3]=float(n[k]);
            }
            if(force) std::memcpy(stream+v+6,clastRest.data()+v+6,6*sizeof(float));
        }
    }
    if(end>first){
        rays.dirty=true;
        vmaFlushAllocation(gpu->allocator,clastVB.alloc,first*sizeof(float),(end-first)*sizeof(float));
        shadowDirty=true;
    }
}

void Renderer::drawClasts(VkCommandBuffer cmd){
    if(clasts.empty() || !clastVB.mapped) return;
    VkDeviceSize offset=0;
    vkCmdBindVertexBuffers(cmd,0,1,&clastVB.handle,&offset);
    vkCmdDraw(cmd,clastFirst.back(),1,0,0);
}

void Renderer::advanceLooseBodies(double dt){
    auto air=foliageWeather;
    air.windSpeed=Params::I().get("wind.speed",4.5);
    air.windDirRad=Params::I().get("wind.angle",0);
    foliage.stepDetached(dt,air,clasts);
    advanceRocks(dt);
    auto react=[&](const phys::RoundBody& b){
        const auto& j=b.waterReaction;
        if(j.x*j.x+j.z*j.z>1e-14 || b.entryImpulse>0)
            reactions.push_back({b.pos[0],b.pos[2],j.x,j.z,b.entryImpulse});
    };
    for(const auto& p:foliage.detached) react(p);
    for(const auto& branch:foliage.branches) react(branch);
    for(const auto& p:clasts) react(p);
    if(dt>0) updateClasts();
}

} // namespace tl
