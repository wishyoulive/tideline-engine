#include "render/foliage_geometry.h"
#include "render/renderer.h"
#include "physics/engine/fabric.h"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <map>

namespace tl {

// Keep the exact elevations uploaded to swashElevTex, including partial
// patches after a dig or rock movement. Each 2 m tile bounds both the texture
// and the full bilinear footprint of the terrain used by the leaf clamp.
void Renderer::cacheAcousticBed(std::span<const float> data,int x0,int z0,int width){
    if(headless && !headlessAudio) return;
    static_assert(World::HM_SPAN==World::HM && SWASH_CELL==0.25f);
    int height=int(data.size()/width);
    audioBed.resize(SWASH_NX*SWASH_NZ);
    audioBedTop.resize(COAST_SIGNAL_TILES);
    for(int j=0;j<height;++j)
        std::copy_n(data.data()+j*width,width,audioBed.data()+(z0+j)*SWASH_NX+x0);
    for(int j=z0/8;j<(z0+height+7)/8;++j) for(int i=x0/8;i<(x0+width+7)/8;++i){
        float high=-1e30f;
        for(int z=8*j;z<8*j+8;++z) for(int x=8*i;x<8*i+8;++x)
            high=std::max(high,audioBed[z*SWASH_NX+x]);
        const int x=int(SWASH_X0-World::HM_MIN)+2*i, z=int(SWASH_Z0-World::HM_MIN)+2*j;
        for(int dz=-1;dz<=2;++dz) for(int dx=-1;dx<=2;++dx)
            high=std::max(high,world->heights[(z+dz)*World::HM+x+dx]);
        audioBedTop[j*(SWASH_NX/8)+i]=high;
    }
}

const AcousticGeometry* Renderer::acousticMotion(float time){
    auto& p=Params::I();
    float angle=p.getf("wind.angle",0);
    MovingMesh::Wind wind{time,p.getf("wind.speed",4.5f),p.getf("foliage.windResponse",1),
                          {std::sin(angle),std::cos(angle)}};
    auto ground=[](const void* user,float x,float z,float radius){
        const auto& r=*static_cast<const Renderer*>(user);
        float u=(x-SWASH_X0)/SWASH_CELL, v=(z-SWASH_Z0)/SWASH_CELL;
        if(radius>0){
            float d=radius/SWASH_CELL;
            if(u<d || v<d || u+d>=SWASH_NX || v+d>=SWASH_NZ || r.audioBedTop.empty()) return 1e30f;
            float high=-1e30f;
            for(int j=int(v-d)/8;j<=int(v+d)/8;++j)
                for(int i=int(u-d)/8;i<=int(u+d)/8;++i)
                    high=std::max(high,r.audioBedTop[j*(SWASH_NX/8)+i]);
            return high;
        }
        float h=r.world->heightAt(x,z);
        if(u<0 || v<0 || u>=SWASH_NX || v>=SWASH_NZ || r.audioBed.empty()) return h;
        return std::max(h,r.audioBed[int(v)*SWASH_NX+int(u)]);
    };
    std::span<const MovingMesh::Node> nodes;
    if(foliageReady && foliageMeshVersion==foliage.snapshot.structureVersion &&
       p.get("foliage.enabled",1)>0.5) nodes=foliage.snapshot.nodes;
    movingAudio.begin(nodes,wind,this,ground,pickedActive ? audioHeldNode : UINT32_MAX);
    movingAudio.addClasts(clasts,clastRest,clastFirst);
    for(size_t i=0;i+2<shelterIndices.size();i+=3){
        const auto& a=shelterVertices[shelterIndices[i]];
        const auto& b=shelterVertices[shelterIndices[i+1]];
        const auto& c=shelterVertices[shelterIndices[i+2]];
        constexpr phys::Fabric::Material cloth{};
        movingAudio.addTriangle(a.p,b.p,c.p,float(cloth.arealMass+
            cloth.capacity*(a.uvWet.z+b.uvWet.z+c.uvWet.z)/3+(a.info.y+b.info.y+c.info.y)/3));
    }
    for(size_t i=0;i+2<handMesh.indices.size();i+=3){
        auto point=[&](size_t j){ return handMesh.vertices[handMesh.indices[j]].p; };
        movingAudio.addTriangle(point(i),point(i+1),point(i+2));
    }
    return &movingAudio;
}

uint32_t Renderer::prepareHeldOrgan(uint32_t gpuNode){
    using Shape=phys::fol::LeafShape;
    auto& snapshot=foliage.snapshot;
    for(const auto& d:foliage.detached){
        if(!d.held || d.stowed || d.plant>=foliage.plants.size() || d.plant>=snapshot.plantNodeBase.size()) continue;
        const bool coconut=d.shape==uint8_t(Shape::CoconutCluster);
        if(!coconut && d.shape!=uint8_t(Shape::PineCone)) continue;
        size_t source=snapshot.plantNodeBase[d.plant]+size_t(d.node);
        if(source>=snapshot.nodes.size() || snapshot.nodePlant[source]!=d.plant || snapshot.nodes[source].scale>=0)
            continue;
        uint32_t seed=(foliage.plants[d.plant].seed^(d.leaf*0x9e3779b9u))|1u;
        std::array<uint32_t,6> key{gpuNode,d.plant,d.shape,seed,
            std::bit_cast<uint32_t>(float(d.length)),std::bit_cast<uint32_t>(float(d.width))};
        if(pickedKey!=key || !pickedVB.handle || !pickedIB.handle){
            std::vector<float> vertices;
            std::vector<uint32_t> indices,unused;
            canopy::OrganMesh mesh{vertices,indices,unused,float(gpuNode),float(d.plant),
                                   float(d.length),float(d.width),seed};
            mesh.fruit(coconut,true);
            // The previous frame's fence has signalled. Never write into
            // the persistent whole-canopy mesh, even for transported fruit.
            auto upload=[&](Buf& b,const auto& data,VkBufferUsageFlags usage){
                size_t bytes=data.size()*sizeof(data[0]);
                if(!b.mapped || b.size<bytes){
                    gpu->destroyBuffer(b);
                    b=gpu->createBuffer(bytes,usage,VMA_MEMORY_USAGE_CPU_TO_GPU,true);
                }
                if(!b.mapped) return false;
                gpu->writeBuffer(b,data.data(),bytes);
                return true;
            };
            if(!upload(pickedVB,vertices,VK_BUFFER_USAGE_VERTEX_BUFFER_BIT) ||
               !upload(pickedIB,indices,VK_BUFFER_USAGE_INDEX_BUFFER_BIT)){
                pickedKey={};
                return UINT32_MAX; // leave the ordinary fruit visible
            }
            pickedKey=key;
            pickedIndexCount=uint32_t(indices.size());
            if(!headless || headlessAudio) movingAudio.inspection(vertices,indices);
        }
        audioHeldNode=uint32_t(source);
        return uint32_t(source);
    }
    return UINT32_MAX;
}

void Renderer::rebuildFoliageMesh(){
    if(!gpu || !world) return;
    auto& g = *gpu;
    if(foliageVB.handle){ g.destroyBuffer(foliageVB); foliageVB = Buf{}; }
    if(foliageIB.handle){ g.destroyBuffer(foliageIB); foliageIB = Buf{}; }
    foliageIndexCount = 0; foliageVertexCount = 0;
    const bool acoustic=!headless || headlessAudio;
    movingAudio.clearCanopy();
    if(acoustic) pickedKey={};
    if(foliage.plants.empty()){ foliageMeshVersion = foliage.structureVersion; return; }
    std::vector<float> v; std::vector<uint32_t> idx;
    v.reserve(size_t(foliage.totalLeaves()) * 12 * 36 + 4096);
    // Group whole plants once by root position, avoiding a map lookup per triangle.
    struct RangeBuild {
        std::vector<uint32_t> tris, coarse, plantIds;
        std::vector<std::pair<uint32_t,float>> organEnds;
        std::vector<float> tubes[2];
        V3 lo{1e9f,1e9f,1e9f},hi{-1e9f,-1e9f,-1e9f};
    };
    std::map<std::pair<int,int>, RangeBuild> buckets;
    std::vector<float> path,reach(foliage.plants.size());
    uint32_t nodeBase = 0;
    constexpr int tubeSides[]{12,5};
    constexpr double turn = 6.283185307179586;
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
    auto organReach = [&](size_t first) {
        float maxSq=0;
        for(size_t j=first;j<v.size();j+=12) {
            V3 x{v[j],v[j+1],v[j+2]};
            maxSq=std::max(maxSq,dot(x,x));
        }
        return std::sqrt(maxSq);
    };
    for(size_t pi = 0; pi < foliage.plants.size(); ++pi){
        const auto& p = foliage.plants[pi];
        V3 anchor{float(p.x),float(p.y),float(p.z)};
        auto& cell = buckets[{int(std::floor(anchor.x/12)), int(std::floor(anchor.z/12))}];
        cell.plantIds.push_back(uint32_t(pi));
        // Bound every orientation of a branch by the sum of attachment
        // lengths to its root. The foliage solver lists parents first.
        path.resize(p.nodes.size());
        // First meristem and mature trunk can both be parentless.
        float collar=0;
        if(!p.animal && !p.construction && !p.looseOrgan) {
            bool structural=false;
            for(const auto& n:p.nodes) if(n.parent<0 && !n.separated()) {
                if(n.kind==phys::fol::NodeKind::Stem) collar=std::max(collar,float(n.radiusBase));
                if(n.kind==phys::fol::NodeKind::Root && n.radiusBase>=0.012) structural=true;
            }
            if(!structural) collar=0;
        }
        // Include the lateral sweep of the longest post if its frame folds.
        float radius=p.animal?0.45f:(p.construction?6.5f:0.0f);
        for(size_t ni = 0; ni < p.nodes.size(); ++ni){
            const auto& n = p.nodes[ni];
            size_t firstIndex=cell.tris.size();
            float kgM2=0;
            path[ni]=length(V3{float(n.attach[0]),float(n.attach[1]),float(n.attach[2])});
            if(n.parent>=0) path[ni]+=path[n.parent];
            uint32_t gn = nodeBase + (uint32_t)ni;
            if(n.kind == phys::fol::NodeKind::Root) {
                if(n.separated() || p.animal || p.construction || p.looseOrgan) continue;
                size_t start=v.size();
                canopy::OrganMesh mesh{v,cell.tris,cell.coarse,float(gn),float(pi),float(n.length),
                                       2*float(n.radiusBase),(p.seed ^ (uint32_t(ni)*0x9e3779b9u)) | 1u};
                mesh.root(n,collar);
                // A lateral can reach farther than the root axis. Include
                // the whole mesh for arbitrary plant yaw and fall angle.
                radius=std::max(radius,path[ni]+organReach(start));
            } else if(n.kind == phys::fol::NodeKind::Stem || n.kind == phys::fol::NodeKind::Branch){
                const bool thick=n.kind==phys::fol::NodeKind::Stem && n.radiusBase>0.042;
                auto& stream = cell.tubes[thick ? 0 : 1];
                // Keep the short collar extension for grasses and saplings.
                // Structural roots instead meet a matching ring at stem height.
                bool rooted=n.parent<0 && !p.animal && !p.construction && !p.looseOrgan;
                bool crown=rooted && collar>0 && float(n.radiusBase)==collar && !n.separated();
                float base=float(n.radiusBase)*(rooted && !crown?-1.0f:1.0f);
                if(crown) {
                    size_t start=v.size();
                    canopy::OrganMesh mesh{v,cell.tris,cell.coarse,float(gn),float(pi),float(n.length),
                                           2*collar,p.seed};
                    mesh.rootCrown(collar);
                    radius=std::max(radius,path[ni]+organReach(start));
                }
                radius=std::max(radius,path[ni]+float(n.length+std::max(n.radiusBase,n.radiusTip)));
                // Where the segment starts at its parent's tip, reuse that
                // ring in the vertex shader. The fractional part of plantId
                // carries the parent offset in exact 1/256 units, preserving
                // the 20-byte tube instance and all integer plant IDs.
                float plantId=float(pi);
                if(n.parent>=0 && pi<65536 && ni-size_t(n.parent)<256) {
                    const auto& parent=p.nodes[n.parent];
                    if(n.kind==parent.kind && (n.kind!=phys::fol::NodeKind::Stem || thick==(parent.radiusBase>0.042)) &&
                       n.attach[0]==0 && n.attach[2]==0 &&
                       std::abs(n.attach[1]-parent.length)<1e-7) {
                        base=float(parent.radiusTip);
                        plantId+=float(ni-n.parent)/256.0f;
                    }
                }
                stream.insert(stream.end(), {base,float(n.radiusTip),float(n.length),float(gn),plantId});
            } else if(n.kind == phys::fol::NodeKind::Leaf && n.leafIndex < p.leaves.size()){
                const auto& lf = p.leaves[n.leafIndex];
                canopy::OrganMesh mesh{v,cell.tris,cell.coarse,float(gn),float(pi),float(lf.length),
                               float(lf.width), (p.seed ^ (n.leafIndex*0x9e3779b9u)) | 1u};
                const size_t start=v.size();
                mesh.make(lf.shape,n.leafIndex);
                if(lf.area>0) kgM2=float(n.massKg/lf.area);
                // Include the length error of the vertex bend approximation.
                radius=std::max(radius,path[ni]+1.04f*organReach(start));
            }
            if(acoustic && cell.tris.size()>firstIndex)
                cell.organEnds.emplace_back(uint32_t(cell.tris.size()),kgM2);
        }
        reach[pi]=radius+0.18f;
        V3 r{reach[pi],reach[pi],reach[pi]};
        cell.lo=vmin(cell.lo,anchor-r);
        cell.hi=vmax(cell.hi,anchor+r);
        nodeBase += (uint32_t)p.nodes.size();
    }
    // Pack full-detail cells contiguously, followed by coarse cells in the same
    // order, so adjacent visible cells of the same LOD can share one draw.
    foliageRanges.clear();
    foliagePlantRange.resize(foliage.plants.size());
    idx.clear();
    size_t total = 0;
    size_t acousticVertices=v.size()/12,acousticIndices=0;
    for(const auto& [key, cell] : buckets){
        total+=cell.tris.size()+cell.coarse.size();
        acousticIndices+=cell.tris.size();
        for(int kind=0;kind<2;++kind){
            const auto count=cell.tubes[kind].size()/5;
            acousticVertices+=count*(2*tubeSides[kind]+4);
            acousticIndices+=count*12*tubeSides[kind];
        }
    }
    if(acoustic) movingAudio.reserveCanopy(acousticVertices,acousticIndices);
    idx.reserve(total + 12 * (tubeSides[0] + tubeSides[1])); // sides and end caps of the shared rings
    for(const auto& [key, cell] : buckets){
        FoliageDrawRange dr;
        dr.first = (uint32_t)idx.size();
        dr.count = (uint32_t)cell.tris.size();
        // Retain the same spatial ordering for acoustic bounds. Audio
        // always uses the full silhouette, independent of camera LOD.
        size_t first=0;
        for(auto [end,kgM2]:cell.organEnds){
            movingAudio.addOrgan(v,std::span(cell.tris).subspan(first,end-first),kgM2);
            first=end;
        }
        idx.insert(idx.end(), cell.tris.begin(), cell.tris.end());
        V3 centre=(cell.lo+cell.hi)*0.5f;
        dr.cx=centre.x; dr.cy=centre.y; dr.cz=centre.z;
        for(auto pi : cell.plantIds) {
            const auto& p=foliage.plants[pi];
            V3 anchor{float(p.x),float(p.y),float(p.z)};
            dr.radius=std::max(dr.radius,length(centre-anchor)+reach[pi]);
            foliagePlantRange[pi]=uint32_t(foliageRanges.size());
        }
        dr.plantRadius = dr.radius;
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
        const int sides = tubeSides[kind];
        uint32_t base = uint32_t(v.size() / 12);
        for(int ring = 0; ring < 2; ++ring){
            for(int side = 0; side <= sides; ++side){
                double angle = turn * side / sides;
                double x = std::cos(angle), z = std::sin(angle);
                addVert(x, ring, z, x, 0, z, float(side)/sides, ring * 1.1f,
                        0, 0, -1.0f, 0.62f + 0.38f * ring);
            }
        }
        auto bottom=addVert(0,0,0,0,-1,0,0.5f,0,0,0,-1.0f,0.4f);
        auto top=addVert(0,1,0,0,1,0,0.5f,1,0,0,-1.0f,0.98f);
        tubeIndexFirst[kind] = uint32_t(idx.size());
        for(int side = 0; side < sides; ++side){
            uint32_t a = base + side, b = a + sides + 1;
            addQuadIdx(a, a+1, b, b+1);
            idx.insert(idx.end(),{bottom,a+1,a,top,b,b+1});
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
            if(acoustic && !stream.empty())
                movingAudio.addTubes(v,std::span(idx).subspan(tubeIndexFirst[kind],tubeIndexCount[kind]),stream);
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

} // namespace tl
