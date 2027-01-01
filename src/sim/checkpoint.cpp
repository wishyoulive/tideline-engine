#include "sim/checkpoint.h"
#include "sim/region_storage.h"
#include "core/params.h"
#include "sim/state_block.h"
#include "sim/coast_archive.h"
#include "sim/carbonate_archive.h"
#include "sim/atmosphere.h"
#include "sim/cpu_coast_archive.h"
#include "physics/engine/plant_archive.h"
#include "world/surface_region.h"
#include <algorithm>
#include <bit>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <type_traits>

namespace tl {
namespace {
// Stream packed regions without copying the world or allocating the file size.
// Little-endian fields have no struct padding or process-local addresses.
// The original checksum is maintained across chunks for save compatibility.
constexpr uint64_t legacyLimit=2ull<<30;
constexpr uint32_t regionVersion=19;
constexpr uint32_t suppliesVersion=20;
constexpr uint32_t earthworksVersion=21;
bool carried(const Region& s){
    const auto& b=s.carbonate.budget.carried;
    return s.hydroBudget.carriedKg || s.hydroBudget.carriedSaltG ||
           b.carbon || b.alkalinity || b.calcium || b.oxygen;
}
bool surfaceChart(const Checkpoint& s){
    return s.planet && !s.river && surfaceRegionValid(s.sector);
}
void checksum(uint32_t& check,const void* data,size_t n){
    auto bytes=static_cast<const uint8_t*>(data);
    for(size_t i=0;i<n;++i) check=(check^bytes[i])*16777619u;
}
bool simulationSetting(const std::string& path){
    // Keep quality, resolution, audio volume and input preferences local
    // to this machine. Restore the forcing used to advance saved fields.
    for(auto prefix:{"core.","ecology.","fabric.","foliage.","lod.","ocean.","particles.",
                     "physics.","player.","rock.","sand.","shore.","sim.","sky.","sun.",
                     "surface.","swash.","terrain.","weather.","wind."})
        if(path.starts_with(prefix)) return true;
    return false;
}
template<bool reading>
struct Archive {
    std::conditional_t<reading,std::istream,std::ostream>& file;
    uint64_t remaining;
    uint32_t check=2166136261u;
    bool good=true;
    template<class T> void raw(T* src,size_t n){
        if(!good || n>remaining){ good=false; return; }
        if(!n) return;
        if constexpr(reading) file.read(reinterpret_cast<char*>(src),std::streamsize(n));
        else file.write(reinterpret_cast<const char*>(src),std::streamsize(n));
        if(!file){ good=false; return; }
        checksum(check,src,n);
        remaining-=n;
    }
    template<class T> void value(T& v){
        static_assert(std::endian::native==std::endian::little);
        static_assert(std::is_arithmetic_v<T>);
        if constexpr(std::is_same_v<std::remove_cv_t<T>,bool>){
            uint8_t b=v;
            raw(&b,1);
            if(b>1) good=false;
            if constexpr(reading) v=b!=0;
        } else {
            raw(&v,sizeof(v));
            if constexpr(std::is_floating_point_v<T>) good &= std::isfinite(v) && std::abs(v)<1e14;
        }
    }
    template<class... T> void operator()(T&... fields){ (value(fields),...); }
    template<class T> void array(T& a){ for(auto& v:a) value(v); }
    template<class V> void block(V& v,size_t limit){
        uint32_t n=uint32_t(v.size());
        value(n);
        if(!good || n>remaining || n>limit || v.size()>limit){ good=false; return; }
        if constexpr(reading) v.resize(n);
        raw(v.data(),n);
    }
    template<class V,class F> void list(V& v,uint32_t limit,F record){
        uint32_t count=uint32_t(v.size());
        value(count);
        if(!good || count>limit || count>remaining || v.size()>limit){ good=false; return; }
        if constexpr(reading) v.resize(count);
        for(auto& item:v){ record(item); if(!good) break; }
    }
    template<class M,class F> void sparse(M& m,uint32_t limit,uint32_t bound,F record,bool ordered=false){
        uint32_t count=uint32_t(m.size());
        value(count);
        if(!good || count>limit || count>remaining/4 || m.size()>limit){ good=false; return; }
        if constexpr(reading){
            for(uint32_t i=0;i<count;++i){
                uint32_t k=0;
                value(k);
                if(!good || k>=bound || (ordered ? !m.empty() && m.rbegin()->first>=k : m.count(k)!=0)){
                    good=false;
                    return;
                }
                record(m[k]);
            }
        } else for(auto& [k,v]:m){
            if(k>=bound || !good){ good=false; return; }
            value(k);
            record(v);
        }
    }
};

template<bool reading,class E>
bool terrainEdits(Archive<reading>& a,E& table){
    uint64_t count=table.size();
    a(count);
    // A chart key, a cell count and at least one index and signed volume.
    if(!a.good || count==0 || count>6*surfaceFaceSize || count>a.remaining/24) return false;
    auto cells=[&](auto& m){
        constexpr uint32_t n=Earthworks::side*Earthworks::side;
        a.sparse(m,n,n,[&](auto& volume){
            a(volume);
            a.good &= volume!=0 && std::abs(volume)<=Earthworks::maxVolume;
        },true);
        return a.good && !m.empty();
    };
    if constexpr(reading){
        for(uint64_t i=0;i<count;++i){
            int64_t id=0;
            a(id);
            if(!a.good || !surfaceRegionValid(id) || (!table.empty() && id<=table.rbegin()->first)) return false;
            if(!cells(table[id])) return false;
        }
    } else for(const auto& [id,m]:table){
        a(id);
        if(!surfaceRegionValid(id) || !cells(m)) return false;
    }
    return true;
}

template<bool reading,class S>
void coastState(Archive<reading>& a,S& s){
    using State=CoastCheckpoint;
    a(s.backend);
    if(!a.good || s.backend==-1) return;
    auto& w=s.step;
    auto& sound=s.sound;
    a(s.mode,s.frame,s.initialVolume,s.minBed,s.tileTime,w.measured,w.gravity,w.tide,
      w.wind,w.swell,w.substeps,sound.waveEnergy,sound.shoreFlow,sound.foam,sound.valid,s.shoreValid);
    a.good &= (s.backend==0 || s.backend==1) && s.mode>=0 && s.mode<=int(SwashInitMode::Channel) &&
              s.initialVolume>=0 && s.tileTime>=0 && s.tileTime<0.05 && w.measured>=0 &&
              w.substeps>=0 && w.substeps<=SWASH_SUB_MAX && !w.pending;
    a.list(s.probes,State::maxPatches,[&](auto& p){
        a(p.x,p.z);
        a.good &= p.x>=0 && p.x<=SWASH_NX-State::patchSide && p.z>=0 && p.z<=SWASH_NZ-State::patchSide;
    });
    a.list(s.samples,2*State::maxPatches*State::patchCells,[&](auto& p){a(p.x,p.y,p.z,p.w);});
    a.good &= s.samples.size()==2*State::patchCells*s.probes.size();
    constexpr size_t tiles=(SWASH_NX/32)*(SWASH_NZ/32);
    a.list(s.water,tiles,[&](auto& t){
        a(t.cells,t.wet,t.surface,t.submerged,t.gas,t.tke,t.depth);
        a.good &= t.cells==1024 && t.mean().valid();
    });
    a.list(s.shore,4*tiles,[&](auto& f){a(f);});
    a.good &= (s.water.empty() || s.water.size()==tiles) &&
              (s.shoreValid ? s.shore.size()==4*tiles : s.shore.empty());
    if(!a.good) return;
    std::vector<uint8_t> raw;
    a.block(s.particles,State::particleBytes+32);
    if(a.good) a.good=unpackParticles(s.particles,raw);
    if(s.backend==0){
        a.block(s.cpu,65u<<20);
        if(a.good) a.good=validCpuCoast(s.cpu,COAST_CPU_NX,COAST_CPU_NZ);
        for(const auto& plane:s.planes) a.good &= plane.empty();
    } else {
        a.good &= s.cpu.empty();
        for(int i=0;i<5 && a.good;++i){
            a.block(s.planes[i],State::planeBytes+State::planeBytes/state_block::block+16);
            if(a.good) a.good=unpackPlane(s.planes[i],i,raw);
        }
    }
}

template<bool reading,class R>
void region(Archive<reading>& a, R& s, uint32_t version,bool surface){
    if(version>=suppliesVersion){
        bool present=carried(s);
        a(present);
        if(present){
            auto& b=s.carbonate.budget.carried;
            a(s.hydroBudget.carriedKg,s.hydroBudget.carriedSaltG,b.carbon,b.alkalinity,b.calcium,b.oxygen);
        }
    }
    auto body=[&](auto& b){
        if(version<7) return;
        auto& j=b.waterReaction;
        a(b.entryImpulse,b.contactMaterial,j.x,j.y,j.z);
        a.good &= b.contactMaterial>=0 && b.contactMaterial<phys::rd::RIGID_MATERIAL_COUNT;
    };
    auto& w=s.work;
    a(w.timber,w.sand,w.edge,w.exposure);
    a.good &= w.timber>=0 && w.sand>=0 && w.edge>=0 && w.edge<=1 && w.exposure>=0 && w.exposure<=1;
    a.sparse(w.elevation,1048576,1048576,[&](auto& h){a(h); a.good &= std::abs(h)<=(surface?16000:2000);});
    a.sparse(w.cuts,8192,UINT32_MAX,[&](auto& c){a(c.fraction,c.yaw,c.angle,c.speed);});
    a.list(w.planted,512,[&](auto& v){a(v.x,v.y,v.z,v.seed);});
    a.list(w.camps,64,[&](auto& c){
        a(c.x,c.y,c.z,c.fuel,c.roof);
        a.good &= std::abs(c.x)<1e5 && std::abs(c.z)<1e5 && std::abs(c.y)<1e5 && c.fuel>=0;
        if(!a.good || !c.roof) return;
        a.good &= c.fuel<=phys::Fieldwork::stockLimit+1e-8;
        if(version>=16){
            std::vector<double> timber;
            if constexpr(!reading) timber=c.frame.snapshot();
            a.list(timber,26,[&](double& v){a(v);});
            phys::CampFrame frame;
            a.good &= frame.restore(timber);
            if constexpr(reading) if(a.good) c.frame=std::move(frame);
        } else if constexpr(reading) {
            // Retain the purchased mass of shelters built before frame mechanics.
            c.frame=phys::CampFrame(phys::CampFrame::legacyKg);
            if(version<4) a.good &= c.membrane.shelter({c.x,c.y,c.z});
        }
        if(version>=4){
            std::vector<double> state;
            if constexpr(!reading) state=c.membrane.snapshot();
            a.list(state,4096,[&](double& v){a(v);});
            if(a.good){
                // Validate geometry, pins and independent degrees of freedom
                // in both directions before accepting a checkpoint.
                phys::Fabric verify;
                const auto rim=c.mount();
                a.good &= verify.shelter({c.x,c.y,c.z}) && verify.restore(state,&rim);
                if constexpr(reading) if(a.good) c.membrane=std::move(verify);
            }
        }
    });
    if(version>=15) {
        a(s.rockMotion.awake,s.rockMotion.elapsed);
        a.sparse(s.rockMotion.rocks,64,64,[&](auto& m){a(m.depth,m.speed);});
        a.good &= s.rockMotion.valid();
    }
    double lastDepth[64]{};
    a.list(s.strikes,256,[&](auto& hit){
        a(hit.rock,hit.point.x,hit.point.y,hit.point.z,hit.energy);
        if(version>=15) a(hit.depth);
        if(hit.rock>=64) { a.good=false; return; }
        a.good &= hit.depth>=lastDepth[hit.rock] && hit.depth<=s.rockMotion.depth(hit.rock);
        lastDepth[hit.rock]=hit.depth;
        a.good &= hit.energy>0 && hit.energy<=1e6 && std::abs(hit.point.x)<=2048 &&
                  std::abs(hit.point.z)<=2048 && std::abs(hit.point.y)<=2048;
    });
    if(version>=6){
        a(s.poreTime);
        a.good &= s.poreTime>=0 && s.poreTime<phys::Hydrology::interval;
        a.list(s.pores,64,[&](auto& site){
            auto& b=site.flux;
            a.array(site.cells);
            a(b.waterKg,b.saltKg,b.energyJ,b.dryAirKg,b.bubbleKg,b.pendingKg,b.emittedM3,b.unresolvedKg);
            a.good &= phys::FractureGas::validSnapshot(site.cells) && b.pendingKg>=0 &&
                      b.bubbleKg>=b.pendingKg && b.emittedM3>=0 && b.unresolvedKg>=0;
        });
    }
    if(version>=3){
        // Geometry, radius and mass are reconstructed from the fracture
        // history. Store only independent dynamic degrees of freedom.
        a.list(s.fragments,1280,[&](auto& b){
            a.array(b.pos); a.array(b.vel); a.array(b.quat); a.array(b.angVel);
            a(b.ageS,b.stillTime,b.resting,b.inWater);
            body(b);
            double norm=0;
            for(auto v:b.quat) norm+=v*v;
            a.good &= std::abs(norm-1)<1e-4 && b.ageS>=0 && b.stillTime>=0;
            for(auto v:b.pos) a.good &= std::abs(v)<1e5;
            for(auto v:b.vel) a.good &= std::abs(v)<1e4;
            for(auto v:b.angVel) a.good &= std::abs(v)<1e6;
        });
        a.good &= s.fragments.size()<=5*s.strikes.size();
    }
    a.list(s.removed,16384,[&](auto& r){a(r.plant,r.leaf,r.shape);});
    unsigned held=0;
    a.list(s.items,16384,[&](auto& b){
        a(b.plant,b.node,b.leaf,b.shape,b.transported,b.length,b.width);
        // Surface charts arrived in v17. A harvested sedge spike keeps
        // its own organ ID while travelling between those regions.
        a.good &= b.shape>=4 && b.shape<=(version>=17?uint8_t(phys::fol::LeafShape::SedgeSpike):7) &&
                  b.length>0 && b.length<10 && b.width>0 && b.width<10;
        a.array(b.pos); a.array(b.vel); a.array(b.quat); a.array(b.angVel); a.array(b.centerLocal);
        a(b.massKg,b.radius,b.dragArea,b.ageS,b.groundY,b.resting,b.held,b.stowed,
          b.stillTime,b.inWater,b.waterKg,b.dryFoodKg,b.saltKg,b.originalMassKg,b.spoilage);
        if(version>=13) a(b.surfaceSeed,b.film);
        a.good &= b.film>=0 && b.film<=1 && b.spoilage>=0 && b.spoilage<=1;
        body(b);
        held+=b.held;
        a.good &= held<=1 && b.massKg>0 && b.massKg<1e5 && b.radius>=0.001 && b.radius<10 &&
            b.dragArea>=0 && b.waterKg>=0 && b.dryFoodKg>=0 && b.saltKg>=0 && b.saltKg<=b.waterKg &&
            b.servingKg()<b.massKg && !(b.held && b.stowed);
        for (auto x:b.pos) a.good &= std::abs(x)<1e5;
    });
    a.sparse(s.footprints,4194304,4194304,[&](auto& px){a(px);});
    a(s.hydroTime);
    a.good &= s.hydroTime>=0 && s.hydroTime<phys::Hydrology::interval;
    a.sparse(s.reservoirs,phys::Hydrology::count,phys::Hydrology::count,
        [&](auto& c){
            a(c.snow,c.water,c.salt,c.soil,c.brine);
            a.good &= c.snow>=0 && c.water>=0 && c.salt>=0 && c.soil>=0 &&
                      c.soil<=phys::Hydrology::soilCapacity+1e-8 && c.brine>=0;
        });
    if(version>=2){
        a.list(s.columns,phys::Hydrology::count,[&](auto& c){
            a(c.surfaceC,c.deepC,c.chargeCm2);
            a.good &= c.surfaceC>-273.15 && c.surfaceC<=1500 && c.deepC>-273.15 &&
                      c.deepC<=1500 && std::abs(c.chargeCm2)<1e-3;
        });
        a.good &= s.columns.empty() || s.columns.size()==phys::Hydrology::count;
        auto& b=s.hydroBudget;
        a(b.precipitation,b.evaporation,b.drainage,b.marineSalt,b.runoff,b.exportedSalt,b.leachedSalt,
          b.externalJ,b.exportedJ,b.jouleJ,b.groundC,b.sensibleJ);
        a.good &= b.precipitation>=0 && b.drainage>=0 && b.marineSalt>=0 && b.runoff>=0 &&
                  b.exportedSalt>=0 && b.leachedSalt>=0 && b.jouleJ>=0;
    }
    if(version>=5){
        auto& field=s.groundwater;
        auto parcel=[&](auto& p){ a(p.water,p.salt,p.heat); };
        constexpr int count=phys::Hydrology::count;
        a.list(field.cells,count,[&](auto& p){
            parcel(p);
            a.good &= phys::Groundwater::valid(p);
        });
        a.good &= field.cells.empty() || field.cells.size()==count;
        a(field.elapsed,field.transpiredKg,field.latentJ,field.sedimentHeatJ);
        a.good &= field.elapsed>=0 && field.elapsed<phys::Groundwater::interval && field.transpiredKg>=0;
        parcel(field.sea); parcel(field.springs); parcel(field.recharge); parcel(field.uptake);
    }
    a.list(s.crabs,64,[&](auto& c){
        a(c.x,c.z,c.vx,c.vz,c.yaw,c.gait,c.reserveKg,c.age,c.wasteKg,c.trait,c.generation,c.alive);
        if(version>=14) a(c.alert,c.retreatX,c.retreatZ,c.feeding,c.detour);
        a.good &= c.validEncounter() && c.reserveKg>=0 && c.wasteKg>=0 && c.age>=0;
    });
    if(version>=7){
        a(s.plantTime,s.contactTime,s.contactTicks,s.contactDropped);
        a.good &= s.plantTime>=0 && s.plantTime<0.05 && s.contactTime>=0 &&
                  s.contactTime<phys::SceneMotion::interval;
        constexpr size_t limit=phys::fol::plant_archive::maxBytes;
        a.block(s.canopy,limit+limit/state_block::block+16);
        if(s.canopy.empty()){
            for(const auto& part:s.items)
                if(part.shape==uint8_t(phys::fol::LeafShape::SedgeSpike) && !part.transported) a.good=false;
        }
        if(a.good && !s.canopy.empty()){
            std::vector<uint8_t> bytes;
            a.good=unpackState(s.canopy,bytes,limit) &&
                   phys::fol::validPlantArchive(bytes,s.crabs,s.items);
            if(a.good && version<17){
                uint32_t tag;
                std::memcpy(&tag,bytes.data(),sizeof(tag));
                a.good=tag!=phys::fol::plant_archive::withWetland;
            }
        }
    }
    if(version>=8) coastState(a,s.coast);
    if(version>=9){
        a(s.hydroBudget.airSensibleJ,s.airClock,s.airWater,s.airHeat);
        a.good &= s.airClock>=0 && s.airClock<phys::Hydrology::interval;
        // Weather energy and water totals span a whole column, with a
        // wider range than ordinary actor positions and local inventories.
        uint32_t n=uint32_t(s.atmosphere.size());
        a(n);
        if(!a.good || n>Atmosphere::maxState || s.atmosphere.size()>Atmosphere::maxState){ a.good=false; return; }
        if constexpr(reading) s.atmosphere.resize(n);
        a.raw(s.atmosphere.data(),n*sizeof(double));
        if(n && a.good){
            Atmosphere test;
            a.good=test.restore(s.atmosphere);
        }
    }
    if(version>=10) carbonateArchive<reading>(a,s.carbonate,!s.groundwater.cells.empty(),version);
    if(version>=suppliesVersion && s.carbonate.cells.empty()){
        const auto& b=s.carbonate.budget.carried;
        a.good &= !b.carbon && !b.alkalinity && !b.calcium && !b.oxygen;
    }
}

// These immutable records already passed region validation on eviction.
// Check every page while forwarding it into the destination checksum.
bool copyRecord(Archive<false>& a,const region_storage::Record& record){
    std::array<char,region_storage::pageBytes> buffer;
    uint64_t left=record.bytes;
    uint32_t check=2166136261u;
    for(auto page:record.pages){
        size_t n=size_t(std::min<uint64_t>(left,buffer.size()));
        if(!n || !record.backing->read(page,buffer.data(),n)) return false;
        checksum(check,buffer.data(),n);
        a.raw(buffer.data(),n);
        if(!a.good) return false;
        left-=n;
    }
    return left==0 && check==record.check;
}
} // namespace

struct CheckpointArchive {
    template<bool reading,class C>
    static bool encode(Archive<reading>&,C&);
};

template<bool reading,class C>
bool CheckpointArchive::encode(Archive<reading>& a, C& s) {
    // Empty chemistry records have the same representation in v17–19.
    // Any active chemistry block, including one in a cold record, uses
    // the new format regardless of access history or cache residency.
    uint32_t tag=0x45444954, version=s.inactiveCount()<=Checkpoint::residentLimit ? 17 : 18;
    if constexpr(!reading){
        if(!s.carbonate.cells.empty() ||
           std::any_of(s.sectors.begin(),s.sectors.end(),[](auto& p){return !p.second.carbonate.cells.empty();}) ||
           std::any_of(s.cold.begin(),s.cold.end(),[](auto& p){return p.second->chemistry;}))
            version=regionVersion;
        if(s.player.vessel.level || s.player.illness.onset || s.player.illness.severity || carried(s) ||
           std::any_of(s.sectors.begin(),s.sectors.end(),[](auto& p){return carried(p.second);}) ||
           std::any_of(s.cold.begin(),s.cold.end(),[](auto& p){return p.second->carried;}))
            version=suppliesVersion;
        if(!s.earthworks.volume.empty()) version=earthworksVersion;
    }
    a(tag,version);
    if(tag!=0x45444954 || version<1 || version>earthworksVersion) return false;
    if constexpr(reading) if(version<18 && a.remaining>legacyLimit-12) return false;
    a(s.seed,s.planet,s.survival,s.sector,s.latitude,s.longitude,s.time,s.density,
      s.eye.x,s.eye.y,s.eye.z,s.yaw,s.pitch,s.walking,s.wildlife);
    if(version>=11) a(s.river);
    if(s.river && !s.planet) return false;
    const bool surface=version>=17 && s.planet && !s.river && surfaceRegionValid(s.sector);
    if(std::abs(s.latitude)>90 || std::abs(s.longitude)>180 || s.density<0 || s.density>3 ||
       std::abs(s.eye.x)>1e5 || std::abs(s.eye.z)>1e5 || std::abs(s.yaw)>360 || std::abs(s.pitch)>90 ||
       !regionKeyValid(s.sector,surface)) return false;
    auto& p=s.player;
    a(p.waterKg,p.energyJ,p.stomachWaterKg,p.stomachFoodKg,p.stomachSaltKg,
      p.fatigue,p.wetness,p.chill,p.biteCooldown);
    // Older saves counted all dry food as digestible starch. Keep unlabelled
    // mass as starch so an upgrade cannot create or erase pending energy.
    if(version>=12) a(p.digestion.lipidKg,p.digestion.proteinKg,
                      p.digestion.residueKg,p.digestion.saltLoadKg);
    if(version>=suppliesVersion){
        auto& v=p.vessel;
        auto& q=v.contents;
        auto& t=q.traces;
        a(v.level,v.heating,q.waterKg,q.saltKg,q.tempC,q.untreated,q.iceKg,
          t.dic,t.alkalinity,t.calcium,t.oxygen,p.illness.onset,p.illness.severity);
    }
    a.good &= p.validNutrition();
    if(version>=8){
        a(s.fov);
        a.good &= s.fov>0 && s.fov<180;
        std::string last;
        a.list(s.settings,2048,[&](auto& p){
            a.block(p.path,128);
            a(p.value);
            a.good &= p.path>last && simulationSetting(p.path);
            last=p.path;
        });
    }
    if(version>=earthworksVersion && (!surface || !terrainEdits(a,s.earthworks.volume))) return false;
    region(a,s,version,surface);
    if(!a.good) return false;
    uint64_t count=s.inactiveCount();
    if(version<18){
        uint32_t legacy=uint32_t(count);
        a(legacy);
        if(legacy>256) return false;
        count=legacy;
    } else a(count);
    // The address space excludes the active ID. Even the oldest record
    // contains its key and four doubles of player/fieldwork state.
    const uint64_t maxRegions=surface ? 6*surfaceFaceSize-1 : 300000;
    if(!a.good || count>maxRegions || count>a.remaining/40) return false;
    if constexpr(reading){
        int64_t previous=INT64_MIN;
        for(uint64_t i=0;i<count;++i){
            int64_t id=0;
            a(id);
            if(!a.good || !regionKeyValid(id,surface) || id==s.sector ||
               (version>=18 && id<=previous) || s.sectors.contains(id) || s.cold.contains(id)) return false;
            previous=id;
            Region entry;
            region(a,entry,version,surface);
            if(!a.good) return false;
            if(s.sectors.size()<Checkpoint::residentLimit) s.sectors.emplace(id,std::move(entry));
            else if(!s.archive(id,entry)) return false;
        }
    } else {
        auto hot=s.sectors.begin();
        auto cold=s.cold.begin();
        while(hot!=s.sectors.end() || cold!=s.cold.end()){
            bool resident=cold==s.cold.end() || (hot!=s.sectors.end() && hot->first<cold->first);
            int64_t id=resident ? hot->first : cold->first;
            if(!regionKeyValid(id,surface) || id==s.sector ||
               (!resident && hot!=s.sectors.end() && hot->first==id)) return false;
            a(id);
            if(resident){
                region(a,hot->second,version,surface);
                ++hot;
            } else {
                // A cold v19 record is already byte-compatible after the
                // empty exchange flag. Keep the page copy streaming.
                if(version>=suppliesVersion && !cold->second->carried){
                    bool present=false;
                    a(present);
                }
                if(!copyRecord(a,*cold->second)) return false;
                ++cold;
            }
            if(!a.good) return false;
        }
    }
    return true;
}

bool Checkpoint::archive(int64_t id,const Region& state){
    if(!regionKeyValid(id,surfaceChart(*this)) || id==sector) return false;
    if(!store){
        auto scratch=std::make_shared<region_storage::Store>();
        if(!scratch->file.create(std::filesystem::temp_directory_path(),true)) return false;
        store=std::move(scratch);
    }
    auto record=std::make_shared<region_storage::Record>(store);
    region_storage::Output buffer(*record);
    std::ostream out(&buffer);
    Archive<false> a{out,legacyLimit};
    record->carried=carried(state);
    region(a,state,record->carried ? suppliesVersion : regionVersion,surfaceChart(*this));
    if(!a.good || !out.flush()) return false;
    record->check=a.check;
    record->chemistry=!state.carbonate.cells.empty();
    return cold.emplace(id,std::move(record)).second;
}

bool Checkpoint::prepareRegion(int64_t destination) try {
    bool surface=surfaceChart(*this);
    if(!regionKeyValid(sector,surface) || !regionKeyValid(destination,surface) ||
       sectors.contains(sector) || cold.contains(sector)) return false;
    if(destination==sector) return true;
    auto page=cold.find(destination);
    Region restored;
    if(page!=cold.end()){
        if(sectors.contains(destination)) return false;
        const auto& record=*page->second;
        region_storage::Input buffer(record);
        std::istream in(&buffer);
        Archive<true> a{in,record.bytes};
        region(a,restored,record.carried ? suppliesVersion : regionVersion,surface);
        if(!a.good || a.remaining || a.check!=record.check) return false;
    }
    // Reserve space for the sector we are about to leave. A hot
    // destination trades places with it without requiring a disk write.
    const size_t limit=sectors.contains(destination) ? residentLimit : residentLimit-1;
    while(sectors.size()>limit){
        auto victim=sectors.end();
        auto oldest=recent.begin();
        for(auto it=sectors.begin();it!=sectors.end();++it){
            if(it->first==destination) continue;
            auto rank=std::find(recent.begin(),recent.end(),it->first);
            if(victim==sectors.end() || rank>oldest){ oldest=rank; victim=it; }
        }
        if(victim==sectors.end() || !archive(victim->first,victim->second)) return false;
        sectors.erase(victim);
    }
    if(page!=cold.end()){
        sectors.emplace(destination,std::move(restored));
        cold.erase(page);
    }
    return true;
} catch(const std::exception&){ return false; }

void Checkpoint::enterRegion(int64_t destination){
    if(destination==sector) return;
    auto end=std::find(recent.begin(),recent.end(),sector);
    if(end==recent.end()) --end;
    std::move_backward(recent.begin(),end,end+1);
    recent.front()=sector;
    swapRegion(sectors[sector]);
    sector=destination;
    auto it=sectors.find(destination);
    if(it!=sectors.end()){
        swapRegion(it->second);
        sectors.erase(it);
    }
}

void Checkpoint::captureSettings(){
    settings.clear();
    for(auto p:Params::I().list()) if(simulationSetting(p->path)){
        // The automatic default depends on the presentation mode. Persist
        // the actual choice so CLI replays of windowed games also evolve.
        double value=p->value;
        if(p->path=="weather.live" && value<0) value=atmosphere.empty()?0.:1.;
        settings.push_back({p->path,value});
    }
}

bool Checkpoint::applySettings() const {
    auto& parameters=Params::I();
    for(const auto& p:settings){
        const auto* spec=parameters.find(p.path);
        if(!spec || !std::isfinite(p.value) || !simulationSetting(p.path)) return false;
    }
    for(const auto& p:settings) parameters.set(p.path,p.value,true);
    return true;
}

bool Checkpoint::save(const std::string& path) const try {
    const std::filesystem::path target(path);
    region_storage::File staged;
    if(!staged.create(target.parent_path(),false)) return false;
    region_storage::Output buffer(staged.handle);
    std::ostream out(&buffer);
    Archive<false> a{out,(inactiveCount()<=residentLimit ? legacyLimit : uint64_t(INT64_MAX))-4};
    if(!CheckpointArchive::encode(a,*this)) return false;
    out.write(reinterpret_cast<const char*>(&a.check),4);
    return out.flush() && staged.publish(target);
} catch(const std::exception&){ return false; }

bool Checkpoint::load(const std::string& path) try {
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    const auto bytes=in.tellg();
    if(bytes<12) return false;
    in.seekg(0);
    Archive<true> a{in,uint64_t(bytes)-4};
    Checkpoint copy;
    if(!CheckpointArchive::encode(a,copy) || a.remaining) return false;
    uint32_t check=0;
    if(!in.read(reinterpret_cast<char*>(&check),4) || check!=a.check) return false;
    *this=std::move(copy);
    return true;
} catch(const std::exception&){ return false; }
} // namespace tl
