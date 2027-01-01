#include "render/ground_draw.h"
#include "render/ground_mesh.h"
#include "render/litter.h"
#include "shaders_embedded.h"
#include "world/world.h"
#include <cmath>
#include <cstdio>

namespace tl {
bool GroundDraw::build(Gpu& g,VkRenderPass main,VkRenderPass shadow,VkPipelineLayout layout){
    if(color && depth) return true;
    std::vector<GroundVertex> v;
    std::vector<uint32_t> idx;
    for(unsigned i=0;i<groups;++i){
        auto mesh=groundMesh(i/levels,i%levels);
        geometry[i]={uint32_t(idx.size()),uint32_t(mesh.indices.size())};
        for(auto tri:mesh.indices) idx.push_back(uint32_t(v.size())+tri);
        v.insert(v.end(),mesh.vertices.begin(),mesh.vertices.end());
    }
    auto vb=v.size()*sizeof(GroundVertex),ib=idx.size()*sizeof(uint32_t);
    vertices=g.createBuffer(vb,VK_BUFFER_USAGE_TRANSFER_DST_BIT|VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
                            VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    indices=g.createBuffer(ib,VK_BUFFER_USAGE_TRANSFER_DST_BIT|VK_BUFFER_USAGE_INDEX_BUFFER_BIT,
                           VMA_MEMORY_USAGE_AUTO_PREFER_DEVICE);
    if(!vertices.handle || !indices.handle) return false;
    g.uploadToBuffer(vertices,v.data(),vb);
    g.uploadToBuffer(indices,idx.data(),ib);
    auto vs=g.createShader(SPV_ground_vs,SPV_ground_vs_size);
    auto fs=g.createShader(SPV_ground_fs,SPV_ground_fs_size);
    auto zs=g.createShader(SPV_ground_depth_fs,SPV_ground_depth_fs_size);
    if(vs && fs && zs){
        std::vector<VkVertexInputBindingDescription> bindings={
            {0,sizeof(GroundVertex),VK_VERTEX_INPUT_RATE_VERTEX},
            {1,sizeof(GroundTuft),VK_VERTEX_INPUT_RATE_INSTANCE}};
        constexpr auto vec4=VK_FORMAT_R32G32B32A32_SFLOAT;
        std::vector<VkVertexInputAttributeDescription> attributes={
            {0,0,VK_FORMAT_R32G32B32_SFLOAT,offsetof(GroundVertex,position)},
            {1,0,VK_FORMAT_R32G32B32_SFLOAT,offsetof(GroundVertex,normal)},
            {2,0,vec4,offsetof(GroundVertex,u)},
            {3,1,vec4,offsetof(GroundTuft,x)},
            {4,1,vec4,offsetof(GroundTuft,height)},
            {5,1,vec4,offsetof(GroundTuft,nx)}};
        auto make=[&](VkRenderPass pass,VkShaderModule module,const char* entry,int colors){
            return g.makeGraphics(pass,layout,vs,"ground_vs_main",module,entry,bindings,attributes,
                VK_PRIMITIVE_TOPOLOGY_TRIANGLE_LIST,0,true,true,VK_COMPARE_OP_LESS,VK_CULL_MODE_NONE,colors,true);
        };
        color=make(main,fs,"ground_fs_main",1);
        depth=make(shadow,zs,"ground_depth_fs_main",0);
    }
    for(auto m:{vs,fs,zs}) if(m) vkDestroyShaderModule(g.device,m,nullptr);
    return color && depth;
}

void GroundDraw::invalidate(){
    tiles.clear();
    resident=visible=triangles=0;
    lastRange=-1;
}

void GroundDraw::reset(Gpu& g,const World& world,std::span<const GroundCrown> crowns){
    invalidate();
    field.reset(world,crowns);
    g.destroyImage(litter);
    if(crowns.empty()) return;
    LitterMap material;
    material.build(crowns,world.seed);
    auto bytes=material.pixels.size()*sizeof(LitterMap::Pixel);
    auto stage=g.createBuffer(bytes,VK_BUFFER_USAGE_TRANSFER_SRC_BIT,VMA_MEMORY_USAGE_CPU_ONLY,true);
    if(!stage.mapped){ g.destroyBuffer(stage); return; }
    g.writeBuffer(stage,material.pixels.data(),bytes);
    litter=g.createImage(material.size,material.size,VK_FORMAT_R8G8B8A8_UNORM,
        VK_IMAGE_USAGE_SAMPLED_BIT|VK_IMAGE_USAGE_TRANSFER_DST_BIT,
        VK_IMAGE_ASPECT_COLOR_BIT,VK_SAMPLE_COUNT_1_BIT,material.levels);
    if(litter.view) g.immediateSubmit([&](VkCommandBuffer cmd){
        std::array<VkBufferImageCopy,LitterMap::levels> copies{};
        for(unsigned i=0;i<copies.size();++i){
            uint32_t n=material.size>>i;
            copies[i].bufferOffset=material.offset[i]*sizeof(LitterMap::Pixel);
            copies[i].imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,i,0,1};
            copies[i].imageExtent={n,n,1};
        }
        g.transition(cmd,litter,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,VK_PIPELINE_STAGE_TOP_OF_PIPE_BIT,
                     VK_PIPELINE_STAGE_TRANSFER_BIT,0,VK_ACCESS_TRANSFER_WRITE_BIT);
        vkCmdCopyBufferToImage(cmd,stage.handle,litter.image,litter.layout,uint32_t(copies.size()),copies.data());
        g.transition(cmd,litter,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,VK_PIPELINE_STAGE_TRANSFER_BIT,
                     VK_PIPELINE_STAGE_FRAGMENT_SHADER_BIT,VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
    });
    g.destroyBuffer(stage);
}

void GroundDraw::shutdown(Gpu& g){
    g.destroyImage(litter);
    releaseGeometry(g);
}

void GroundDraw::releaseGeometry(Gpu& g){
    for(auto pipe:{color,depth}) if(pipe) vkDestroyPipeline(g.device,pipe,nullptr);
    color=depth=VK_NULL_HANDLE;
    g.destroyBuffer(vertices);
    g.destroyBuffer(indices);
    g.destroyBuffer(roots);
    invalidate();
}

void GroundDraw::select(const World& world,const detail::View& view,float range,float density){
    constexpr int tile=GroundCoverField::tileSize;
    const auto eye=view.eye;
    if(density!=lastDensity) tiles.clear();
    for(auto& group:ordered) group.clear();
    for(auto& group:spans) group.clear();
    resident=0;
    if(!(density>0 && range>0 && std::isfinite(dot(eye,eye)))) return;
    if(std::max(std::abs(eye.x),std::abs(eye.z))>World::HM_SPAN*.5f+range) return;
    const int left=int(std::floor((eye.x-range)/tile)),right=int(std::floor((eye.x+range)/tile));
    const int rear=int(std::floor((eye.z-range)/tile)),front=int(std::floor((eye.z+range)/tile));
    std::erase_if(tiles,[&](const auto& it){
        auto [x,z]=it.first;
        return x<left-1 || x>right+1 || z<rear-1 || z>front+1;
    });
    for(int x=left;x<=right;++x) for(int z=rear;z<=front;++z){
        float cx=(x+.5f)*tile,cz=(z+.5f)*tile;
        const float dx=std::max(std::abs(cx-eye.x)-tile*.5f,0.f);
        const float dz=std::max(std::abs(cz-eye.z)-tile*.5f,0.f);
        if(dx*dx+dz*dz>=range*range) continue;
        auto [it,missing]=tiles.try_emplace(Coord{x,z});
        if(missing) field.tile(world,x,z,it->second,density);
        if(it->second.empty()) continue;
        std::array<uint32_t,groups> start;
        for(int i=0;i<groups;++i) start[i]=uint32_t(ordered[i].size());
        float low=1.e9f,high=-1.e9f;
        for(auto root:it->second){
            if(root.kind<1.5f){
                root.width*=1.55f+.52f*root.moisture;
                root.height*=1.13f+.36f*root.moisture;
            }
            V3 delta=V3{root.x,root.y,root.z}-eye;
            const float dist=std::sqrt(dot(delta,delta));
            if(dist>=range) continue;
            int level=0;
            if(view.enabled){
                // The projected silhouette of litter is set by leaf length.
                float dimension=std::max(root.height,root.width*.65f);
                float pixels=dimension*view.focal/std::max(.1f,dist)/view.tolerance;
                pixels*=.85f+.3f*root.seed;
                if(pixels<.85f) continue;
                level=pixels>19.f?0:pixels>6.f?1:2;
            }
            // Spread the turnover of individual tufts across the outer
            // annulus. Young blades have less visible height and spread.
            const float edge=range*(.74f+.26f*root.seed);
            const float fade=std::clamp(8.f*(1-dist/edge),0.f,1.f);
            if(fade<=.04f) continue;
            root.height*=fade;
            root.width*=fade;
            low=std::min(low,root.y); high=std::max(high,root.y);
            ordered[levels*int(root.kind)+level].push_back(root);
            ++resident;
        }
        for(int group=0;group<groups;++group){
            uint32_t n=uint32_t(ordered[group].size())-start[group];
            if(n) spans[group].push_back({{cx,(high+low)*.5f,cz},{tile*.5f+1.25f,(high-low)*.5f+1.6f,tile*.5f+1.25f},
                                         start[group],n});
        }
    }
}

void GroundDraw::update(Gpu& g,const World& world,const detail::View& view,float range,float density,
                        VkRenderPass main,VkRenderPass shadow,VkPipelineLayout layout){
    visible=triangles=0;
    const float focal=view.enabled?view.focal/view.tolerance:0;
    if(range==lastRange && density==lastDensity && focal==lastFocal &&
       dot(view.eye-lastEye,view.eye-lastEye)<.0025f) return;
    select(world,view,range,density);
    lastEye=view.eye; lastRange=range; lastDensity=density; lastFocal=focal;
    if(!resident) return;
    if(!build(g,main,shadow,layout)){
        std::fprintf(stderr,"[cover] Could not create ground geometry\n");
        releaseGeometry(g);
        return;
    }
    if(!roots.mapped || roots.size<resident*sizeof(GroundTuft)){
        g.destroyBuffer(roots);
        size_t capacity=512;
        while(capacity<resident) capacity*=2;
        roots=g.createBuffer(capacity*sizeof(GroundTuft),VK_BUFFER_USAGE_VERTEX_BUFFER_BIT,
                             VMA_MEMORY_USAGE_CPU_TO_GPU,true);
    }
    if(!roots.mapped){ invalidate(); return; }
    uint32_t at=0;
    for(int i=0;i<groups;++i){
        for(auto& range:spans[i]) range.first+=at;
        const auto& batch=ordered[i];
        std::copy(batch.begin(),batch.end(),static_cast<GroundTuft*>(roots.mapped)+at);
        at+=uint32_t(batch.size());
    }
    vmaFlushAllocation(g.allocator,roots.alloc,0,resident*sizeof(GroundTuft));
}

void GroundDraw::draw(VkCommandBuffer cmd,const Frustum& frustum,bool cull,bool mirror,float texel){
    bool shadow=texel>0;
    if(!resident || !roots.mapped || texel>.14f) return;
    vkCmdBindPipeline(cmd,VK_PIPELINE_BIND_POINT_GRAPHICS,shadow?depth:color);
    VkBuffer buffers[]={vertices.handle,roots.handle};
    VkDeviceSize offsets[]={0,0};
    vkCmdBindVertexBuffers(cmd,0,2,buffers,offsets);
    vkCmdBindIndexBuffer(cmd,indices.handle,0,VK_INDEX_TYPE_UINT32);
    for(int group=0;group<groups;++group){
        int level=group%levels;
        if(shadow) level=std::max(level,texel>.048f?2:texel>.018f?1:0);
        else if(mirror) level=std::min(level+1,levels-1);
        auto mesh=geometry[levels*(group/levels)+level];
        uint32_t first=0,n=0;
        auto flush=[&](){
            if(!n) return;
            vkCmdDrawIndexed(cmd,mesh.count,n,mesh.first,0,first);
            if(!shadow && !mirror){ visible+=n; triangles+=(mesh.count/3)*n; }
            n=0;
        };
        for(const auto& span:spans[group]){
            if(cull && !frustum.box(span.center,span.extent)){ flush(); continue; }
            if(!n) first=span.first;
            n+=span.count;
        }
        flush();
    }
}
} // namespace tl
