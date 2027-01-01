#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "physics/engine/plant_archive.h"
#include "physics/engine/branch_tool.h"
#include "physics/engine/succession.h"
#include "sim/state_block.h"
#include "core/params.h"
#include <cstring>

namespace tl {
namespace {
using namespace phys;
using namespace phys::fol;

// Buildings use the existing stem mesh pipeline and shadow passes. A frame is
// a set of tapered timber sections, each oriented between its endpoints.
bool placeStructure(Plant& p,const Fieldwork::Camp& c) {
    const int logs=c.roof ? int(std::ceil(std::clamp(c.fuel,0.,Fieldwork::stockLimit)/2)) : 0;
    const bool resized=p.nodes.size()!=size_t(8+logs);
    if(resized) p.nodes.resize(8+logs);
    bool changed=resized;
    size_t member=0;
    auto beam=[&](rd::Vec3 a,rd::Vec3 b,double r) {
        auto& node=p.nodes[member++];
        node.attach[0]=a.x; node.attach[1]=a.y; node.attach[2]=a.z;
        auto axis=rd::normalized(b-a);
        auto q=rd::Quat(axis.y+1,axis.z,0,-axis.x).normalized();
        node.restQuat[0]=q.x; node.restQuat[1]=q.y; node.restQuat[2]=q.z; node.restQuat[3]=q.w;
        node.radiusBase=r; node.radiusTip=r*CampFrame::taper; node.length=rd::length(b-a);
    };
    if(c.roof) {
        for(const auto& pole:c.frame.pose()) beam(pole.a,pole.b,pole.radius);
        // Three staggered courses under the low eave. Vary the last
        // log's radius so the stack has the exact harvested timber volume.
        constexpr double length=.83,t=CampFrame::taper;
        const double volume=rd::kPi*length*(1+t+t*t)/3;
        const double full=std::sqrt(2/(volume*CampFrame::density));
        for(int i=0;i<logs;++i){
            int layer=i<5 ? 0 : i<9 ? 1 : 2;
            int slot=i-(layer==0 ? 0 : layer==1 ? 5 : 9);
            const double mass=std::min(2.,c.fuel-2*i);
            const double radius=std::sqrt(mass/(volume*CampFrame::density));
            const double z=.79-(layer+2*slot)*full;
            const double y=layer*1.72*full+radius;
            const double x=-.44+.022*(i%3);
            if(p.nodes[member].radiusBase!=radius) changed=true;
            p.nodes[member].massKg=mass;
            beam({x,y,z},{x+length,y,z},radius);
        }
    } else for(int k=0;k<8;++k){
        const float a=k*PI/4;
        beam({0.32f*std::cos(a),0.04f,0.32f*std::sin(a)},
             {-0.06f*std::cos(a),0.36f,-0.06f*std::sin(a)},0.046);
    }
    computeTransforms(p);
    return changed;
}
Plant structure(const Fieldwork::Camp& c) {
    Plant p;
    p.construction=true;
    p.x=c.x; p.y=c.y; p.z=c.z;
    placeStructure(p,c);
    return p;
}
void plantSeed(FoliageSystem& f, const FoliageWeather& weather,const Fieldwork::Planting& s) {
    Plant p;
    PlantPlacement site{Species::BeachShrub,s.x,s.y,s.z,0,s.seed,30};
    if(initPlant(p,site,weather)) insertPlant(f,std::move(p));
}
}

bool Renderer::captureSession(Checkpoint& s,const CameraState& cam,double time) {
    if(!captureCoast(s.coast)) return false;
    if(foliageReady){
        auto bytes=encodePlants(foliage);
        if(bytes.empty()) return false;
        auto packed=packState(bytes);
        if(packed.empty()) return false;
        s.canopy=std::move(packed);
    } else s.canopy.clear();
    s.plantTime=foliageAccum;
    s.contactTime=foliage.motion.elapsed();
    s.contactTicks=foliage.motion.ticks;
    s.contactDropped=foliage.motion.dropped;
    s.seed=world->seed; s.planet=world->isPlanet; s.river=world->riverMode();
    s.latitude=world->latitude; s.longitude=world->longitude; s.sector=world->planetSector;
    s.eye=cam.pos; s.yaw=cam.yawDeg; s.pitch=cam.pitchDeg;
    s.fov=cam.fovDeg;
    s.atmosphere=air.snapshot();
    s.captureSettings();
    s.airClock=airClock;
    s.airWater=airWater;
    s.airHeat=airHeat;
    s.time=time;
    s.density=Params::I().get("foliage.density",1);
    s.walking=Params::I().get("camera.walkMode",0)>0.5;
    s.items=foliage.detached;
    s.rockMotion=settlement.state();
    s.fragments=clasts;
    s.pores.clear();
    for(auto& site:pores) s.pores.push_back({site.gas.snapshot(),site.flux});
    s.poreTime=poreTime;
    s.wildlife=Params::I().get("ecology.enabled",1)>0.5;
    s.crabs=foliage.crabs;
    s.footprints.clear();
    if(footprintStamps) for(size_t i=0;i<footprintCpu.size();i+=4){
        uint32_t px=0;
        std::memcpy(&px,footprintCpu.data()+i,4);
        if(px) s.footprints[uint32_t(i/4)]=px;
    }
    s.hydroTime=catchment.elapsed;
    s.columns=catchment.columns;
    s.hydroBudget=catchment.budget;
    s.groundwater=catchment.aquifer.state;
    s.carbonate=catchment.carbonate.state;
    s.reservoirs.clear();
    for(uint32_t i=0;i<catchment.cells.size();++i){
        auto c=catchment.cells[i];
        if(c.water || c.snow || c.soil || c.brine || c.salt) s.reservoirs[i]=c;
    }
    return true;
}

bool Renderer::restoreSession(Checkpoint& s,bool newRegion) {
    contacts.clear();
    if(!s.canopy.empty()){
        std::vector<uint8_t> bytes;
        FoliageSystem candidate;
        if(!unpackState(s.canopy,bytes,plant_archive::maxBytes) ||
           !decodePlants(candidate,bytes) || !bindPlantActors(candidate,s.crabs,s.items)) return false;
        foliage=std::move(candidate);
        forest.sites.reconcile(foliage);
        wood.rebuild(foliage);
        campWood.rebuild(foliage,true);
        foliageReady=true;
    }
    foliageAccum=s.plantTime;
    if(!foliage.motion.restoreClock(s.contactTime,s.contactTicks,s.contactDropped)) return false;
    if(!restoreRockStrikes(s)) return false;
    initPores(&s);
    if(!restoreCoast(s.coast)) return false;
    if(!s.atmosphere.empty()){
        if(!air.restore(s.atmosphere)) return false;
        airClock=s.airClock;
        airWater=s.airWater;
        airHeat=s.airHeat;
        climateDirty=true;
    }
    for(auto [i,px]:s.footprints) std::memcpy(footprintCpu.data()+4*i,&px,4);
    if(!s.footprints.empty()){
        footprintDirty={0,0,FOOTPRINT_RES-1,FOOTPRINT_RES-1};
        footprintStamps=1;
    }
    for(auto& [i,c]:s.reservoirs) if(i<catchment.cells.size()) catchment.cells[i]=c;
    catchment.elapsed=s.hydroTime;
    if(s.columns.size()==Hydrology::count) catchment.columns=s.columns;
    catchment.budget=s.hydroBudget;
    if(s.groundwater.cells.size()==Hydrology::count) catchment.aquifer.state=s.groundwater;
    if(s.carbonate.cells.empty()){
        // On migration, seed dissolved inventories from the restored
        // water and salt. Seeding from a pristine beach loses the brine.
        if(!initCarbonate()) return false;
    } else if(!catchment.restoreCarbonate(s.carbonate)) return false;
    if(s.atmosphere.empty()) resetAtmosphere();
    if(!catchment.cells.empty()){
        catchment.refresh(Params::I().get("ocean.tide",0),Params::I().get("ocean.salinity",35));
        catchmentDirty=true;
    }
    clearGrip();
    if(!foliageReady){ stageShelters(s,0); return true; }
    if(!s.canopy.empty()){
        // Geometry, cuts and living organs were restored together. Applying
        // the legacy construction log here would plant each sapling twice.
        restoreGrip({s.eye,s.yaw,s.pitch,s.fov},s.player);
        stageShelters(s,0);
        rebuildFoliageMesh();
        uploadFoliageBuffers();
        shadowDirty=true;
        return true;
    }
    // Legacy saves replay planted crops and construction by slot. Remove
    // the freshly seeded tail before restoring those pre-bird indices.
    // A first visit also has no archive, but keeps its new population.
    if(!newRegion && !foliage.shorebirds.empty()){
        size_t first=foliage.shorebirds.front().rig;
        if(first+foliage.shorebirds.size()!=foliage.plants.size()) return false;
        foliage.plants.resize(first);
        foliage.shorebirds.clear();
        ++foliage.structureVersion;
    }
    if(!s.crabs.empty()) foliage.restoreWildlife(s.crabs);
    for(auto& seed:s.work.planted) plantSeed(foliage,foliageWeather,seed);
    for(auto& c:s.work.camps) foliage.plants.push_back(structure(c));
    const auto plantCount=foliage.plants.size();
    auto removeLeaf=[&](uint32_t plant,uint32_t leaf,uint8_t shape){
        if(plant>=plantCount) return -1;
        auto& p=foliage.plants[plant];
        if(leaf>=p.leaves.size()) return -1;
        auto& organ=p.leaves[leaf];
        if(uint8_t(organ.shape)!=shape || organ.node<0 || size_t(organ.node)>=p.nodes.size()) return -1;
        organ.abscised=true;
        organ.alive=false;
        for(size_t i=0;i<organ.cellCount && organ.firstCell+i<p.cells.size();++i)
            p.cells[organ.firstCell+i].alive=0;
        return organ.node;
    };
    for(const auto& r:s.removed) removeLeaf(r.plant,r.leaf,r.shape);
    for(auto b:s.items){
        if(b.transported || removeLeaf(b.plant,b.leaf,b.shape)!=int(b.node)){
            // Recreate just the original procedural mesh with an independent
            // snapshot node. No carbon, living cells or second harvest.
            b.transported=true;
            b.plant=uint32_t(foliage.plants.size());
            b.node=b.leaf=0;
            Plant& p=foliage.plants.emplace_back();
            p.dead=p.looseOrgan=true;
            if(b.surfaceSeed) p.seed=b.surfaceSeed;
            p.x=b.pos[0]; p.y=b.pos[1]; p.z=b.pos[2];
            auto& node=p.nodes.emplace_back();
            node.kind=NodeKind::Leaf;
            node.leafIndex=0;
            auto& organ=p.leaves.emplace_back();
            organ.shape=LeafShape(b.shape);
            organ.node=0;
            organ.length=b.length;
            organ.width=b.width;
            organ.alive=false;
            organ.abscised=true;
        }
        foliage.detached.push_back(b);
    }
    restoreGrip({s.eye,s.yaw,s.pitch,s.fov},s.player);
    updateFieldwork(s,0);
    foliage.updateSnapshot();
    wood.rebuild(foliage);
    if(foliage.plants.size()!=plantCount || !s.work.camps.empty() || !s.work.planted.empty()){
        ++foliage.structureVersion;
        rebuildFoliageMesh();
    }
    uploadFoliageBuffers();
    shadowDirty=true;
    return true;
}

void Renderer::updateFieldwork(Checkpoint& s,double dt) {
    stageShelters(s,dt);
    if(s.work.camps.empty() && campWood.size()) campWood.clear();
    if(s.work.cuts.empty() && s.work.camps.empty()) return;
    if(!s.work.camps.empty() && !catchment.heatWm2.empty()){
        std::fill(catchment.heatWm2.begin(),catchment.heatWm2.end(),0);
        for(const auto& camp:s.work.camps){
            if(camp.powerW<=0) continue;
            const int x=int(std::floor((camp.x-SWASH_X0)/Hydrology::dx));
            const int z=int(std::floor((camp.z-SWASH_Z0)/Hydrology::dx));
            if(x>=0 && z>=0 && x<Hydrology::nx && z<Hydrology::nz)
                catchment.heatWm2[z*Hydrology::nx+x]+=0.15*camp.powerW/(Hydrology::dx*Hydrology::dx);
        }
    }
    size_t camp=0;
    bool falling=false, stockChanged=false;
    for(auto& p:foliage.plants) {
        if(p.animal || p.looseOrgan) continue;
        if(p.construction){
            if(camp<s.work.camps.size()){
                const auto& c=s.work.camps[camp++];
                p.ember=c.roof ? 0.f : float(std::min(1.0,c.fuel*10));
                if(c.roof) stockChanged|=placeStructure(p,c);
            }
            continue;
        }
        auto it=s.work.cuts.find(p.seed);
        if(it==s.work.cuts.end() || it->second.fraction<1) continue;
        auto& cut=it->second;
        if(p.fallAngle>=1.53) continue;
        // Gravity acting about a remaining hinge at the base of the trunk.
        cut.speed+=dt*1.5*Params::I().get("core.gravity",9.81)*std::sin(cut.angle)/std::max(0.4,p.height);
        cut.angle=std::clamp(cut.angle+dt*cut.speed,0.001,1.53);
        p.fallAngle=cut.angle; p.fallYaw=cut.yaw;
        p.dead=true;
        computeTransforms(p);
        falling=true;
        shadowDirty=true;
    }
    if(stockChanged){
        ++foliage.structureVersion;
        foliage.updateSnapshot();
        shadowDirty=true;
    }
    if(camp && Params::I().get("foliage.enabled",1)>.5) campWood.rebuild(foliage,true);
    if(falling) wood.rebuild(foliage);
}

void Renderer::refreshGround(float cx,float cz,bool all) {
    undergrowth.invalidate();
    if(!all) buildMaterialPatch(*world,world->matTex,cx,cz,1.6f);
    std::vector<size_t> changed;
    for(size_t i=0;i<gravel.pieces.size();++i){
        auto& p=gravel.pieces[i];
        // One terrain sample affects a two-metre square under bilinear
        // filtering. Keep each stone rigid and move it by its centre.
        if(!all && (std::abs(p.x-cx)>1 || std::abs(p.z-cz)>1)) continue;
        float offset=world->heightAt(p.x,p.z)-p.bed;
        if(offset==p.offset) continue;
        p.offset=offset;
        rockMargin=std::max(rockMargin,std::abs(p.offset-p.baked));
        changed.push_back(i);
    }
    if(changed.empty()) return;
    rockAudioMesh.refitVertical(world->rocks,0,&gravel);
    rays.dirty=true;
    std::vector<float> patch;
    gpu->immediateSubmit([&](VkCommandBuffer cmd){
        for(auto i:changed) {
            const auto& p=gravel.pieces[i];
            const auto first=gravel.vertices.begin()+12*p.first;
            patch.assign(first,first+12*p.count);
            for(size_t k=1;k<patch.size();k+=12) patch[k]+=p.offset;
            vkCmdUpdateBuffer(cmd,rockVB.handle,48*(gravel.base+p.first),
                              patch.size()*sizeof(float),patch.data());
        }
        VkMemoryBarrier barrier{VK_STRUCTURE_TYPE_MEMORY_BARRIER};
        barrier.srcAccessMask=VK_ACCESS_TRANSFER_WRITE_BIT;
        barrier.dstAccessMask=VK_ACCESS_VERTEX_ATTRIBUTE_READ_BIT;
        vkCmdPipelineBarrier(cmd,VK_PIPELINE_STAGE_TRANSFER_BIT,VK_PIPELINE_STAGE_VERTEX_INPUT_BIT,
                             0,1,&barrier,0,nullptr,0,nullptr);
    });
}

// Patch coastal cell centres without restarting waves or erasing bed transport.
void Renderer::refreshBed(float cx,float cz,float radius) {
    auto height=[&](float xx,float zz){return std::max(world->heightAt(xx,zz),world->rockTopAt(xx,zz));};
    auto patch=[&](int nx,int nz,double cell,auto write){
        int a=int((cx-SWASH_X0)/cell), b=int((cz-SWASH_Z0)/cell);
        int n=int(std::ceil(radius/cell))+1;
        for(int row=std::max(0,b-n);row<std::min(nz,b+n+1);++row)
        for(int col=std::max(0,a-n);col<std::min(nx,a+n+1);++col)
            write(row*nx+col,height(float(SWASH_X0+(col+0.5)*cell),float(SWASH_Z0+(row+0.5)*cell)));
    };
    if(coast && coast->sim.grid){
        auto& sim=coast->sim;
        patch(sim.nx,sim.ny,sim.cell,[&](int k,float h){
            sim.grid->bed[k]+=h-sim.baseElev[k]; sim.baseElev[k]=h;
            sim.material[k]=CoastWorldSim::materialAt(*world,sim.x0+(k%sim.nx+0.5)*sim.cell,
                                                     sim.z0+(k/sim.nx+0.5)*sim.cell);
        });
    }
    const int ix=int((cx-SWASH_X0)/SWASH_CELL), iz=int((cz-SWASH_Z0)/SWASH_CELL);
    const int width=int(std::ceil(radius/SWASH_CELL))+(coast ? 8 : 1);
    int x0=std::max(0,ix-width),z0=std::max(0,iz-width);
    int x1=std::min(SWASH_NX,ix+width+1),z1=std::min(SWASH_NZ,iz+width+1);
    if(x1>x0 && z1>z0){
        std::vector<float> data((x1-x0)*(z1-z0));
        for(int b=z0;b<z1;++b) for(int a=x0;a<x1;++a){
            float xx,zz; swashCellCenter(a,b,xx,zz);
            const float h=coast ? displayElevation(a,b) : height(xx,zz);
            data[(b-z0)*(x1-x0)+a-x0]=h;
            simMinBed=std::min(simMinBed,double(h));
        }
        auto& g=*gpu;
        const size_t bytes=data.size()*sizeof(float);
        auto buf=g.createBuffer(2*bytes,VK_BUFFER_USAGE_TRANSFER_SRC_BIT,VMA_MEMORY_USAGE_CPU_ONLY,true);
        if(!buf.mapped){ g.destroyBuffer(buf); return; }
        cacheAcousticBed(data,x0,z0,x1-x0);
        auto* staging=static_cast<uint8_t*>(buf.mapped);
        std::memcpy(staging,data.data(),bytes);
        for(int b=z0;b<z1;++b)
            std::memcpy(staging+bytes+4*(b-z0)*(x1-x0),world->matTex.data()+4*(b*SWASH_NX+x0),4*(x1-x0));
        vmaFlushAllocation(g.allocator,buf.alloc,0,2*bytes);
        g.immediateSubmit([&](VkCommandBuffer cmd){
            g.transition(cmd,swashElevTex,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                VK_PIPELINE_STAGE_TRANSFER_BIT,VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_TRANSFER_WRITE_BIT);
            VkBufferImageCopy copy{};
            copy.imageSubresource={VK_IMAGE_ASPECT_COLOR_BIT,0,0,1};
            copy.imageOffset={x0,z0,0};
            copy.imageExtent={uint32_t(x1-x0),uint32_t(z1-z0),1};
            vkCmdCopyBufferToImage(cmd,buf.handle,swashElevTex.image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&copy);
            g.transition(cmd,swashElevTex,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,VK_PIPELINE_STAGE_TRANSFER_BIT,
                VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
            // An exposed mineral or newly buried rock changes the same
            // cell's hydraulic roughness and optical material.
            copy.bufferOffset=bytes;
            g.transition(cmd,matTex,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,
                VK_PIPELINE_STAGE_TRANSFER_BIT,VK_ACCESS_SHADER_READ_BIT,VK_ACCESS_TRANSFER_WRITE_BIT);
            vkCmdCopyBufferToImage(cmd,buf.handle,matTex.image,VK_IMAGE_LAYOUT_TRANSFER_DST_OPTIMAL,1,&copy);
            g.transition(cmd,matTex,VK_IMAGE_LAYOUT_SHADER_READ_ONLY_OPTIMAL,VK_PIPELINE_STAGE_TRANSFER_BIT,
                VK_PIPELINE_STAGE_ALL_COMMANDS_BIT,VK_ACCESS_TRANSFER_WRITE_BIT,VK_ACCESS_SHADER_READ_BIT);
        });
        g.destroyBuffer(buf);
    }
    if(!catchment.terrain.empty()) patch(Hydrology::nx,Hydrology::nz,Hydrology::dx,
        [&](int k,float){
            classifyGround(k,SWASH_X0+float((k%Hydrology::nx+0.5)*Hydrology::dx),
                             SWASH_Z0+float((k/Hydrology::nx+0.5)*Hydrology::dx));
        });
    shadowDirty=true;
}

const char* Renderer::useTool(Checkpoint& s,const CameraState& cam,char action) {
    auto& work=s.work;
    const bool creator=!s.survival;
    if(action=='L'){
        if(!foliageReady) return "Enable foliage for pruning";
        if(!creator && work.edge<=0) return "Tool worn out";
        V3 f,right,up;
        World::cameraBasis(cam.yawDeg,cam.pitchDeg,f,right,up);
        const auto hit=aimBranch(foliage,{cam.pos.x,cam.pos.y,cam.pos.z},{f.x,f.y,f.z},2.35);
        if(!hit) return "Aim at a branch within reach";
        if(hit->trunk) return "Aim past the trunk or press H to fell";
        RockMesh::Hit block;
        if(rockAudioMesh.intersect(cam.pos,f,float(hit->distance),block)) return "Rock blocks the tool";
        for(float t=0;t<hit->distance;t+=0.08f){
            V3 p=cam.pos+f*t;
            if(p.y<world->heightAt(p.x,p.z)) return "Terrain blocks the tool";
        }
        auto blow=branchBlow(foliage.plants[hit->plant],*hit,creator?1:work.edge);
        if(!(blow.impulseNs>0)) return "Aim at living wood";
        auto& plant=foliage.plants[hit->plant];
        contacts.emit({{float(hit->point.x),float(hit->point.y),float(hit->point.z)},
                       ContactMaterial::Timber,float(blow.workJ),float(plant.nodes[hit->node].length),
                       float(plant.turgor)});
        if(!creator) work.edge=std::max(0.,work.edge-0.009);
        bool released=foliage.strikeBranch(hit->plant,hit->node,hit->point,
                                         hit->direction*blow.impulseNs,blow.durationS);
        if(released) wood.rebuild(foliage);
        shadowDirty=true;
        return released ? "Branch broke free" : "Branch flexed";
    }
    const float yaw=radians(cam.yawDeg);
    const float x=cam.pos.x+1.6f*std::sin(yaw), z=cam.pos.z-1.6f*std::cos(yaw);
    const auto surface=surfaceAt(x,z);
    if(cam.pos.y-surface.bed>3.5 || cam.pos.y<surface.bed) return "Move closer to the ground";
    const auto access=campAccess(s,cam);
    auto* stock=access.shelter>=0 ? &work.camps[access.shelter] : nullptr;
    const auto otherKg=carriedOrgans()+s.player.vessel.mass();
    if(action=='R'){
        for(auto& c:work.camps) if(c.roof && std::hypot(x-c.x,z-c.z)<1.45 && c.frame.repairKg()>0){
            if(&c!=stock) return "Move closer to the damaged shelter";
            for(unsigned i=0;i<4;++i){
                const auto foot=CampFrame::foot(i);
                if(surfaceAt(c.x+foot.x,c.z+foot.z).bed<=c.y-CampFrame::buried)
                    return "Fill in the missing ground under the posts";
            }
            if(!work.mend(c,creator)) return "More timber needed to repair frame";
            updateFieldwork(s,0);
            shadowDirty=true;
            return "Frame repaired";
        }
        if(!work.repair(stock,creator)) return "Need timber and a worn tool";
        if(stock) updateFieldwork(s,0);
        return "Tool repaired";
    }
    if(action=='Q' || action=='B'){
        const int i=int(std::floor(x-World::HM_MIN)), j=int(std::floor(z-World::HM_MIN));
        if(i<0 || j<0 || i>=World::HM || j>=World::HM) return "Beyond the terrain";
        bool covered=world->rockTopAt(x,z)>surface.bed;
        // A blade can reach a short way beneath a stone from the exposed
        // sand on the player's side. Never tunnel through a solid core.
        if(covered) {
            float px=x-0.60f*std::sin(yaw),pz=z+0.60f*std::cos(yaw);
            if(action!='Q' || world->rockTopAt(px,pz)>world->heightAt(px,pz) ||
               surfaceAt(px,pz).hard) return "Rock blocks the shovel";
        } else if(surface.hard) return "Rock blocks the shovel";
        const uint32_t index=j*World::HM+i;
        const double density=std::max(500.0f,world->materialRec(covered?MAT_SAND:surface.material).p[0].x);
        const double force=creator?500:180*work.edge;
        const float before=world->heights[index];
        const double sand=work.sand,edge=work.edge;
        float next;
        if(!work.earthwork(index,before,density,surface.wetness,action=='B',creator,world->surfaceMode(),otherKg,&next))
            return action=='B' ? "No sand to deposit" : "Unload sand or repair the tool";
        const double dz=double(next)-before;
        if(world->surfaceMode()){
            if(!s.earthworks.change(world->planetSector,index,dz)){
                work.sand=sand;
                work.edge=edge;
                return "Terrain height limit reached";
            }
        } else work.elevation[index]=next;
        pristineHeights.try_emplace(index,before);
        const double travel=std::abs(dz);
        // Each stroke edits one square metre. A deposit falls from shovel
        // height, whereas the blade works through the actual cut depth.
        const double effort=action=='B' ? density*travel*sceneQuery().gravity*0.35 : force*travel;
        contacts.emit({{x,float(surface.bed),z},ContactMaterial::Sand,float(effort),1.f,float(surface.wetness)});
        gpu->waitIdle();
        world->heights[index]=next;
        uploadHeightmap(int(index));
        float cx=i+0.5f+World::HM_MIN,cz=j+0.5f+World::HM_MIN;
        settlement.wake(*world,cx,cz,1.);
        refreshGround(cx,cz);
        refreshBed(cx,cz,1.6f);
        return action=='B' ? "Sand deposited" : "Sand excavated";
    }
    if(!foliageReady) return "Enable foliage for fieldwork";
    if(action=='H'){
        Plant* target=nullptr;
        double range=1.25;
        for(auto& p:foliage.plants){
            if(p.animal || p.construction || p.dead || p.species==Species::DuneGrass) continue;
            double d=std::hypot(x-p.x,z-p.z);
            if(d<range){ target=&p; range=d; }
        }
        if(!target) return "Face a nearby shrub or tree";
        const float strike=creator?55.f:float(55*work.edge);
        const double before=work.timber;
        if(!work.chop(*target,rd::kPi-yaw,creator,otherKg)) return "Tool worn out";
        contacts.emit({{float(target->x),float(target->y+0.75),float(target->z)},ContactMaterial::Timber,
                       strike,float(target->height),float(target->turgor)});
        if(work.cuts[target->seed].fraction<1) return "Notch cut";
        return work.timber>before ? "Trunk fractured, branches collected" : "Trunk fractured, pack full";
    }
    if(surface.depth>0.04 || surface.hard) return "Find dry level sand";
    if(action=='N'){
        if(work.planted.size()>=512) return "Planting limit reached";
        auto* seed=Player::held(foliage.detached);
        if(!creator && (!seed || seed->shape!=uint8_t(LeafShape::SeedHead) || !seed->dryFoodKg))
            return "Hold a seed head to sow";
        if(!creator){ seed->massKg-=seed->dryFoodKg; seed->dryFoodKg=0; }
        work.planted.push_back({x,surface.bed,z,world->seed^uint32_t(0x92a97b21u+work.planted.size())});
        plantSeed(foliage,foliageWeather,work.planted.back());
    } else {
        const size_t before=work.camps.size();
        if(action=='J' && !creator && work.available(stock)<CampFrame::standardKg) return "Shelter needs 12 kg of timber";
        if(!work.build(x,surface.bed,z,action=='J',creator,stock)) return "Need timber or a clear site";
        if(work.camps.size()==before){
            updateFieldwork(s,0);
            return "Fire refuelled";
        }
        foliage.plants.push_back(structure(work.camps.back()));
        ++foliage.structureVersion;
        updateFieldwork(s,0);
    }
    foliage.updateSnapshot();
    shadowDirty=true;
    return action=='N' ? "Planted a shrub" : action=='J' ? "Shelter built" : "Fire lit";
}
} // namespace tl
