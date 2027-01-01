#pragma once
#include "physics/engine/foliage.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

namespace tl::phys::fol {
namespace plant_archive {

// Fixed-width little-endian fields. Repeat predictors are kept separately
// for each organ and cell kind. No padding, pointers or graphics buffers.
static_assert(std::endian::native==std::endian::little);
static_assert(sizeof(int)==4 && sizeof(double)==8 && sizeof(float)==4);
inline constexpr uint32_t signature=0x314c4f46; // FOL1
inline constexpr uint32_t withBranches=0x324c4f46; // FOL2, same plant rows plus free limbs
inline constexpr uint32_t withShorebirds=0x334c4f46; // FOL3, optional limbs and occupied bird territories
inline constexpr uint32_t withStand=0x344c4f46; // FOL4, optional limbs, birds and canopy competition
inline constexpr uint32_t withWetland=0x354c4f46; // FOL5, sedges and their local flood/salt history
inline constexpr size_t maxBytes=128u<<20;
inline constexpr size_t maxStorage=320u<<20;
inline constexpr size_t maxPlants=18432, maxItems=16384;

inline uint32_t checksum(std::span<const uint8_t> bytes){
    uint32_t value=2166136261u;
    for(auto b:bytes) value=(value^b)*16777619u;
    return value;
}

inline bool unit(double v){ return v>=0 && v<=1+1e-12; }
inline bool positive(double v){ return v>=1e-15 && v<=1e9; }
inline bool sameMass(double a,double b){ return std::abs(a-b)<1e-11+1e-9*std::max(a,b); }
template<class... T> bool bounded(double limit,T... v){
    return ((std::abs(v)<=limit) && ...);
}
template<class... T> bool nonnegative(double limit,T... v){
    return (((v>=0) && (v<=limit)) && ...);
}
inline bool rotation(const double q[4]){
    double norm=0;
    for(int j=0;j<4;++j) norm+=q[j]*q[j];
    return std::abs(norm-1)<1e-5;
}

struct History { std::array<uint64_t,64> last{}; };

template<bool reading>
struct Stream {
    std::span<const uint8_t> input;
    std::vector<uint8_t> output;
    size_t cursor=0, storage=0;
    bool good=true;
    History plants,work;
    History nodes[4],leaves[9],cells[11],tissues[4];

    template<class T> void raw(T& v){
        static_assert(std::is_trivially_copyable_v<T>);
        if(!good) return;
        if constexpr(reading){
            if(sizeof(v)>input.size()-cursor){ good=false; return; }
            std::memcpy(&v,input.data()+cursor,sizeof(v));
        }else{
            if(cursor+sizeof(v)>maxBytes){ good=false; return; }
            output.resize(cursor+sizeof(v));
            std::memcpy(output.data()+cursor,&v,sizeof(v));
        }
        cursor+=sizeof(v);
    }

    // A one-bit flag selects an exact scalar representation. All-zero
    // records consume only the mask. Unknown bits and redundant overrides
    // are errors, so the same state always has one canonical encoding.
    template<class Mask,class Predictor,class... Fields>
    void row(Predictor& history,Fields&... values){
        static_assert(sizeof...(values)<=sizeof(Mask)*8);
        const size_t mark=cursor;
        Mask mask=0;
        raw(mask);
        size_t k=0;
        auto one=[&](auto& value){
            using T=std::remove_cvref_t<decltype(value)>;
            static_assert(std::is_arithmetic_v<T> || std::is_enum_v<T>);
            using Bits=std::conditional_t<sizeof(T)==8,uint64_t,
                       std::conditional_t<sizeof(T)==4,uint32_t,uint8_t>>;
            static_assert(sizeof(T)==sizeof(Bits));
            if(!good) return;
            auto& previous=history.last[k];
            const Mask bit=Mask(1)<<k++;
            if constexpr(reading){
                Bits v=Bits(previous);
                if(mask&bit){
                    raw(v);
                    if(!good || v==previous){ good=false; return; }
                    previous=v;
                }
                if constexpr(std::is_same_v<T,bool>){
                    if(v>1){ good=false; return; }
                    value=v!=0;
                }else value=std::bit_cast<T>(v);
            }else{
                const auto v=std::bit_cast<Bits>(value);
                if(v!=previous){
                    mask|=bit;
                    raw(v);
                    previous=v;
                }
            }
            if constexpr(std::is_floating_point_v<T>)
                if(!std::isfinite(value) || std::abs(value)>1e14) good=false;
        };
        (one(values),...);
        if(!good) return;
        if constexpr(!reading) std::memcpy(output.data()+mark,&mask,sizeof(mask));
        else if constexpr(sizeof...(values)<sizeof(Mask)*8)
            if(mask>>sizeof...(values)) good=false;
    }

    template<class V> void allocate(V& v,size_t count){
        using Element=typename std::remove_cvref_t<V>::value_type;
        if(!good || count>(maxStorage-storage)/sizeof(Element)){ good=false; return; }
        storage+=count*sizeof(Element);
        if constexpr(reading) v.resize(count);
    }

    template<class W> void weather(W& w,bool sedge){
        auto& c=w.clock;
        auto& m=w.mean;
        auto& g=w.ground;
        row<uint64_t>(work,w.seed,c.pending,c.stride,c.ticks,w.growth,
            m.windSpeed,m.windDirRad,m.airTempC,m.humidity,m.rainRate,m.cloudCover,
            m.sunElevationRad,m.sunAzimuthRad,m.sunIntensity,m.soilMoisture,m.saltSpray,m.time,
            m.playerX,m.playerZ,m.playerRadius,m.playerPush,m.seaLevel,m.gravity,
            m.walkerFeet.x,m.walkerFeet.y,m.walkerFeet.z,
            m.walkerVelocity.x,m.walkerVelocity.y,m.walkerVelocity.z,m.walkerHeight,
            g.soilMoisture,g.burialDelta,g.saltMul,g.wetness,g.availableWaterKg);
        if(sedge){
            raw(g.floodM);
            raw(g.salinityGkg);
            good=good && nonnegative(1e5,g.floodM) && nonnegative(1000,g.salinityGkg);
        }
        good=good && std::has_single_bit(c.stride) && c.stride<=16 && c.ticks<c.stride &&
             (c.ticks==0)==(c.pending==0) && c.pending>=0 && c.pending<=0.051*c.ticks+1e-12 &&
             nonnegative(5000,w.growth,m.windSpeed,m.playerRadius,m.playerPush,m.gravity,m.walkerHeight) &&
             bounded(1e6,m.windDirRad,m.sunElevationRad,m.sunAzimuthRad,m.seaLevel,
                     m.playerX,m.playerZ,m.walkerFeet.x,m.walkerFeet.y,m.walkerFeet.z,
                     m.walkerVelocity.x,m.walkerVelocity.y,m.walkerVelocity.z) &&
             std::abs(m.airTempC)<=500 && unit(m.humidity) && unit(m.cloudCover) &&
             unit(m.soilMoisture) && nonnegative(1000,m.rainRate,m.sunIntensity,m.saltSpray) &&
             (g.soilMoisture==-1 || unit(g.soilMoisture)) &&
             g.wetness>=-1 && g.wetness<=1 && std::abs(g.burialDelta)<=100 &&
             nonnegative(100,g.saltMul) && g.availableWaterKg>=-1 && g.availableWaterKg<1e12;
    }

    template<class P> void summary(P& p){
        auto& x=p.exchange;
        row<uint64_t>(plants,p.species,p.seed,p.x,p.y,p.z,p.yaw,p.ageS,
            p.waterKg,p.waterCapKg,p.carbonKg,p.sugarKg,p.biomassKg,p.turgor,p.waterStress,
            p.saltBurn,p.saltLoad,p.temperatureStress,p.windStress,p.leafArea,p.rootArea,
            p.height,p.crownArea,p.carbonFixedKg,p.respiredKg,p.transpiredKg,p.waterUptakeKg,
            p.biomassGrowthKg,p.growthBudget,p.meristemDivisions,p.growthEvents,p.deadLeaves,
            p.burialDepth,p.soilMoistureLocal,p.health,p.dead,p.construction,p.looseOrgan,p.animal,
            p.fallAngle,p.fallYaw,p.ember,x.uptakeKg,x.transpiredKg,x.shedWaterKg,x.fixedCarbonKg,
            x.respiredCarbonKg,x.growthCarbonKg,x.shedCarbonKg,x.latentJ);
        good=good && p.species<=Species::RiverSedge && p.construction+p.looseOrgan+p.animal<=1 &&
             bounded(1e5,p.x,p.y,p.z,p.yaw,p.fallYaw,p.burialDepth) &&
             nonnegative(1e12,p.ageS,p.carbonFixedKg,p.respiredKg,p.transpiredKg,
                        p.waterUptakeKg,p.biomassGrowthKg) &&
             nonnegative(1e9,p.waterKg,p.waterCapKg,p.biomassKg,p.sugarKg,p.windStress,
                         p.leafArea,p.rootArea,p.height,p.crownArea) &&
             p.carbonKg==p.sugarKg && p.waterKg<=p.waterCapKg+1e-9 &&
             unit(p.turgor) && unit(p.waterStress) && unit(p.saltBurn) && unit(p.temperatureStress) &&
             unit(p.soilMoistureLocal) && unit(p.health) && unit(p.ember) &&
             nonnegative(2,p.saltLoad,p.fallAngle) && nonnegative(8,p.growthBudget) &&
             nonnegative(1e9,x.uptakeKg,x.transpiredKg,x.shedWaterKg,x.fixedCarbonKg,
                        x.respiredCarbonKg,x.growthCarbonKg,x.shedCarbonKg) &&
             x.latentJ>=0 && sameMass(x.latentJ,x.transpiredKg*2.45e6);
    }

    template<class N> void skeleton(N& n){
        raw(n.kind);
        if(!good || n.kind>NodeKind::Leaf){ good=false; return; }
        row<uint64_t>(nodes[unsigned(n.kind)],n.parent,n.leafIndex,n.length,n.radiusBase,n.radiusTip,
            n.attach[0],n.attach[1],n.attach[2],n.restQuat[0],n.restQuat[1],n.restQuat[2],n.restQuat[3],
            n.bendX,n.bendZ,n.bendVX,n.bendVZ,n.stiffness,n.damping,n.massKg,n.dragArea,n.effectiveDrag,
            n.stress,n.maxStress,n.woodFrac,n.turgor,n.health,n.leafArea,n.broken,n.firstCell,n.cellCount,
            n.worldPos[0],n.worldPos[1],n.worldPos[2],n.worldQuat[0],n.worldQuat[1],n.worldQuat[2],n.worldQuat[3]);
        good=good && n.length>0 && n.length<=64 && n.radiusBase>0 && n.radiusTip>0 &&
             bounded(10,n.radiusBase,n.radiusTip) && bounded(100,n.attach[0],n.attach[1],n.attach[2]) &&
             bounded(1.36,n.bendX,n.bendZ) && bounded(1e6,n.bendVX,n.bendVZ) &&
             bounded(1e6,n.worldPos[0],n.worldPos[1],n.worldPos[2]) &&
             rotation(n.worldQuat) && rotation(n.restQuat) &&
             nonnegative(1e10,n.damping,n.massKg,n.dragArea,n.effectiveDrag,n.stress,n.leafArea) &&
             positive(n.stiffness) && positive(n.maxStress) && unit(n.woodFrac) && unit(n.turgor) && unit(n.health);
    }

    template<class L> void blade(L& l){
        raw(l.shape);
        if(!good || l.shape>LeafShape::SedgeSpike){ good=false; return; }
        row<uint32_t>(leaves[unsigned(l.shape)],l.node,l.length,l.width,l.thickness,l.restPitch,
            l.restYaw,l.area,l.droop,l.turgor,l.chlorophyll,l.senescence,l.saltBurn,l.wetness,
            l.health,l.light,l.carbon,l.temperatureC,l.stomata,l.saltLoad,l.flutterPhase,l.damage,
            l.alive,l.abscised,l.firstCell,l.cellCount);
        good=good && l.alive!=l.abscised && positive(l.length) && positive(l.width) &&
             positive(l.thickness) && positive(l.area) && bounded(32,l.length,l.width,l.thickness) &&
             bounded(1e4,l.area,l.restPitch,l.restYaw,l.flutterPhase) && std::abs(l.temperatureC)<=500 &&
             unit(l.droop) && unit(l.turgor) && unit(l.chlorophyll) && unit(l.senescence) &&
             unit(l.saltBurn) && unit(l.wetness) && unit(l.health) && unit(l.stomata) && unit(l.damage) &&
             nonnegative(1e9,l.carbon) && nonnegative(2.000001,l.light,l.saltLoad);
    }

    template<class C> void cell(C& c,const Plant& p,uint32_t i){
        raw(c.type);
        if(!good || c.type>CellType::Fruit){ good=false; return; }
        row<uint8_t>(cells[unsigned(c.type)],c.volume,c.wall,c.waterCapKg,c.sugarShare,c.age,
                     c.divisions,c.alive);
        if(!good) return;
        // Predict the synchronized values from the compartment. Every bit
        // that differs is stored, including damage, delayed updates and -0.
        const auto& n=p.nodes[i];
        const auto& t=p.tissues[i];
        const Leaf* l=n.kind==NodeKind::Leaf?&p.leaves[n.leafIndex]:nullptr;
        double pigment=0;
        if(l && c.alive){
            if(c.type==CellType::Palisade || c.type==CellType::Spongy)
                pigment=std::clamp(l->chlorophyll*(c.type==CellType::Palisade?1.08:0.72),0.,1.);
            else if(c.type==CellType::Petal || c.type==CellType::Fruit) pigment=l->chlorophyll;
        }
        const double health=l?l->health:n.health*(0.65+0.35*n.turgor)*(1-0.3*p.temperatureStress);
        auto bits=[](double x){return std::bit_cast<uint64_t>(x);};
        struct Predicted { uint64_t last[8]; };
        Predicted expected{{i,n.leafIndex,bits(c.volume),bits(c.alive?5e5*n.turgor*(0.5+0.5*c.wall):0),
            bits(t.waterCapKg>0?t.waterKg/t.waterCapKg:0),bits(t.sugarKg*c.sugarShare),
            bits(pigment),bits(c.alive?health:0)}};
        row<uint8_t>(expected,c.node,c.leaf,c.targetVolume,c.turgorPa,c.water,c.carbon,c.chlorophyll,c.health);
        good=good && c.alive<=1 && positive(c.volume) && positive(c.targetVolume) &&
             bounded(10,c.volume,c.targetVolume) && unit(c.wall) && nonnegative(1e7,c.turgorPa) &&
             unit(c.water) && nonnegative(1e9,c.carbon) && positive(c.waterCapKg) && unit(c.sugarShare) &&
             unit(c.chlorophyll) && unit(c.health) && nonnegative(1e12,c.age);
    }

    template<class T> void tissue(T& t,NodeKind kind){
        row<uint8_t>(tissues[unsigned(kind)],t.waterKg,t.waterCapKg,t.sugarKg,t.biomassKg,
                     t.xylem,t.phloem,t.rootArea,t.head);
        good=good && nonnegative(1e9,t.waterKg,t.waterCapKg,t.sugarKg,t.biomassKg,t.xylem,
                                 t.phloem,t.rootArea) && t.head>=0.25 && t.head<=1 &&
             t.waterKg<=t.waterCapKg+1e-10;
    }

    // Node ranges are a strict partition. Verify type and ownership before
    // the simulation can follow a parent, organ index or meristem pointer.
    static bool graph(const Plant& p){
        const bool biological=!p.construction && !p.animal && !p.looseOrgan;
        if(!biological && p.species==Species::RiverSedge) return false;
        if(p.animal && p.nodes.size()!=32 && !p.isShorebird()) return false;
        if(p.looseOrgan && (!p.dead || p.nodes.size()!=1 || p.leaves.size()!=1)) return false;
        if(p.deadLeaves>p.leaves.size() || p.leaves.size()>p.nodes.size()) return false;
        size_t next=0,leaf=0,stems=0,roots=0;
        double water=0,capacity=0,mass=0,area=0;
        for(size_t i=0;i<p.nodes.size();++i){
            auto& n=p.nodes[i];
            if(n.parent< -1 || n.parent>=int(i) || n.firstCell!=next ||
               n.cellCount>p.cells.size()-next) return false;
            if(n.parent>=0){
                auto parent=p.nodes[n.parent].kind;
                if(parent!=NodeKind::Stem && parent!=NodeKind::Branch) return false;
            }
            if(n.kind==NodeKind::Leaf){
                if(n.leafIndex!=leaf || leaf>=p.leaves.size()) return false;
                auto& l=p.leaves[leaf++];
                if(l.node!=int(i) || l.firstCell!=next || l.cellCount!=n.cellCount) return false;
                if(p.looseOrgan && (!l.abscised || l.shape<LeafShape::FlowerCluster)) return false;
                if(l.shape==LeafShape::SedgeSpike && !p.looseOrgan && p.species!=Species::RiverSedge) return false;
                if(p.species==Species::RiverSedge && l.shape!=LeafShape::GrassBlade &&
                   l.shape!=LeafShape::SedgeSpike) return false;
            }else if(n.leafIndex!=UINT32_MAX) return false;
            if(!biological){
                if(n.parent!=-1 || n.cellCount || n.kind!=(p.looseOrgan?NodeKind::Leaf:NodeKind::Stem))
                    return false;
                continue;
            }
            using C=CellType;
            constexpr C root[]={C::Root,C::Root,C::RootHair,C::RootHair};
            constexpr C shoot[]={C::Xylem,C::Xylem,C::Xylem,C::Phloem,C::Bark,C::Bark,C::Meristem};
            constexpr C green[]={C::Palisade,C::Palisade,C::Spongy,C::Spongy,C::Epidermis};
            constexpr C fruit[]={C::Fruit,C::Fruit,C::Fruit,C::Epidermis};
            constexpr C flower[]={C::Petal,C::Petal,C::Petal,C::Epidermis};
            constexpr C nuts[]={C::Fruit,C::Fruit,C::Fruit,C::Fruit,C::Fruit,C::Epidermis};
            std::span<const C> pattern=shoot;
            bool shed=n.separated();
            if(shed && (n.kind==NodeKind::Root || n.health!=0 || n.turgor!=0)) return false;
            if(n.kind==NodeKind::Leaf){
                if(n.parent<0) return false;
                auto& l=p.leaves[n.leafIndex];
                if(shed && !l.abscised) return false;
                shed=l.abscised;
                switch(l.shape){
                    case LeafShape::FlowerCluster: pattern=flower; break;
                    case LeafShape::SeedHead: case LeafShape::SedgeSpike: case LeafShape::PineCone: pattern=fruit; break;
                    case LeafShape::CoconutCluster: pattern=nuts; break;
                    default: pattern=green; break;
                }
            }else if(n.kind==NodeKind::Root){
                if(n.parent!=-1) return false;
                ++roots;
                pattern=root;
            }else if(n.parent<0){
                if(n.kind!=NodeKind::Stem) return false;
                ++stems;
            }
            if(pattern.size()!=n.cellCount) return false;
            double cap=0,shares=0;
            for(C expected:pattern){
                auto& c=p.cells[next++];
                if(c.type!=expected || c.node!=i || c.leaf!=n.leafIndex || (shed && c.alive)) return false;
                cap+=c.waterCapKg;
                shares+=c.sugarShare;
            }
            auto& t=p.tissues[i];
            if(n.separated() && t.waterCapKg!=0) return false;
            if(n.parent>=0 && p.nodes[n.parent].separated() && t.waterCapKg!=0) return false;
            if(!sameMass(shares,1)) return false;
            if(t.waterCapKg==0){
                if(!shed || t.waterKg || t.biomassKg || t.sugarKg || t.xylem || t.phloem || t.rootArea)
                    return false;
            }else if(!positive(t.waterCapKg) || !positive(t.biomassKg) || !sameMass(cap,t.waterCapKg))
                return false;
            water+=t.waterKg;
            capacity+=t.waterCapKg;
            mass+=t.biomassKg;
            area+=t.rootArea;
        }
        if(leaf!=p.leaves.size() || next!=p.cells.size()) return false;
        if(!biological) return true;
        return stems==1 && roots>0 && leaf>0 && positive(p.biomassKg) && positive(p.waterCapKg) &&
               sameMass(water,p.waterKg) && sameMass(capacity,p.waterCapKg) && sameMass(mass,p.biomassKg) &&
               sameMass(area,p.rootArea);
    }

    template<class P> void plant(P& p){
        summary(p);
        if(!good || p.nodes.size()>1024 || p.leaves.size()>512 || p.cells.size()>7168 ||
           p.tissues.size()>1024){ good=false; return; }
        uint16_t count=uint16_t(p.nodes.size()), blades=uint16_t(p.leaves.size());
        uint16_t samples=uint16_t(p.cells.size()), stores=uint16_t(p.tissues.size());
        raw(count); raw(blades); raw(samples); raw(stores);
        const bool bio=!p.animal && !p.looseOrgan && !p.construction;
        if(!good || !count || count>1024 || blades>512 || blades>count || samples>7*count ||
           stores!=(bio?count:0) || (bio?samples<4*count:samples!=0)){
            good=false;
            return;
        }
        if constexpr(reading){
            size_t minimum=9*count+5*blades+3*samples+stores;
            if(minimum>input.size()-cursor){ good=false; return; }
        }
        allocate(p.nodes,count); allocate(p.leaves,blades);
        allocate(p.cells,samples); allocate(p.tissues,stores);
        if(!good) return;
        for(auto& n:p.nodes){ skeleton(n); if(!good) return; }
        for(auto& l:p.leaves){ blade(l); if(!good) return; }
        for(size_t i=0;i<stores;++i){
            tissue(p.tissues[i],p.nodes[i].kind);
            if(!good) return;
        }
        size_t next=0;
        for(uint32_t i=0;i<stores;++i){
            const auto& n=p.nodes[i];
            if(n.firstCell!=next || n.cellCount>samples-next ||
               (n.kind==NodeKind::Leaf && n.leafIndex>=blades)){ good=false; return; }
            for(uint32_t j=0;j<n.cellCount;++j){
                cell(p.cells[next++],p,i);
                if(!good) return;
            }
        }
        if(next!=samples){ good=false; return; }
        good=graph(p);
    }

    // A detached segment keeps its geometry in the source slot. Persist
    // the mass distribution, release momentum and current rigid state.
    // Derive support samples and the inertia tensor from those exact rows.
    template<class F> bool limbs(F& f,bool allowEmpty){
        uint32_t count=uint32_t(f.branches.size());
        double remainder=f.motion.elapsed();
        uint64_t ticks=f.motion.ticks, dropped=f.motion.dropped;
        raw(count); raw(remainder); raw(ticks); raw(dropped);
        if(!good || (!count && !allowEmpty) || count>maxItems || !(remainder>=0 && remainder<SceneMotion::interval) ||
           ticks==UINT64_MAX || dropped==UINT64_MAX) return false;
        if constexpr(reading){
            if(count>(input.size()-cursor)/30 || !f.motion.restoreClock(remainder,ticks,dropped)) return false;
        }
        allocate(f.branches,count);
        if(!good) return false;
        std::vector<size_t> first(f.plants.size()+1);
        for(size_t i=0;i<f.plants.size();++i) first[i+1]=first[i]+f.plants[i].nodes.size();
        std::vector<uint8_t> owner(first.back());
        History history;
        for(auto& b:f.branches){
            if(b.pieces.size()>1024) return false;
            uint16_t parts=uint16_t(b.pieces.size());
            raw(b.plant); raw(b.root); raw(parts);
            if(!good || b.plant>=f.plants.size() || !parts) return false;
            const auto& p=f.plants[b.plant];
            if(p.animal || p.construction || p.looseOrgan || parts>p.nodes.size() ||
               b.root>=p.nodes.size()) return false;
            row<uint64_t>(history,b.pos[0],b.pos[1],b.pos[2],b.vel[0],b.vel[1],b.vel[2],
                b.quat[0],b.quat[1],b.quat[2],b.quat[3],b.angVel[0],b.angVel[1],b.angVel[2],
                b.ageS,b.groundY,b.resting,b.stillTime,b.entryImpulse,b.inWater,b.contactMaterial,
                b.waterReaction.x,b.waterReaction.y,b.waterReaction.z,b.waterKg,b.biomassKg,b.sugarKg,
                b.carbonKg,b.impulse.x,b.impulse.y,b.impulse.z,
                b.angularImpulse.x,b.angularImpulse.y,b.angularImpulse.z);
            if(!good || !rotation(b.quat) || b.held || b.stowed || b.contactMaterial!=rd::RIGID_OAK ||
               !bounded(1e6,b.pos[0],b.pos[1],b.pos[2],b.groundY,b.vel[0],b.vel[1],b.vel[2],
                        b.angVel[0],b.angVel[1],b.angVel[2]) ||
               !bounded(1e12,b.waterReaction.x,b.waterReaction.y,b.waterReaction.z,
                        b.impulse.x,b.impulse.y,b.impulse.z,b.angularImpulse.x,b.angularImpulse.y,b.angularImpulse.z) ||
               !nonnegative(1e12,b.ageS,b.stillTime,b.entryImpulse) ||
               !nonnegative(1e9,b.waterKg,b.sugarKg,b.carbonKg) || !positive(b.biomassKg) ||
               !sameMass(b.carbonKg,b.sugarKg+0.45*b.biomassKg)) return false;
            if constexpr(reading) if(parts>(input.size()-cursor)/12) return false;
            allocate(b.pieces,parts);
            if(!good || parts>(maxStorage-storage)/(3*sizeof(SupportSphere))) return false;
            storage+=3*parts*sizeof(SupportSphere);
            for(auto& part:b.pieces){
                raw(part.node); raw(part.massKg);
                if(!good || part.node>=p.nodes.size() || !p.nodes[part.node].separated() ||
                   !positive(part.massKg) || owner[first[b.plant]+part.node]++) return false;
            }
            if constexpr(reading){
                if(!b.rebuildGeometry(p)) return false;
            }else{
                ShedBranch check;
                check.root=b.root;
                check.pieces=b.pieces;
                if(!check.rebuildGeometry(p) || b.massKg!=check.massKg ||
                   b.radius!=check.radius || b.dragArea!=check.dragArea) return false;
            }
            if(!sameMass(b.massKg,b.waterKg+b.biomassKg)) return false;
        }
        for(size_t i=0;i<f.plants.size();++i)
            for(size_t n=0;n<f.plants[i].nodes.size();++n)
                if(f.plants[i].nodes[n].separated()!=bool(owner[first[i]+n])) return false;
        return true;
    }

    template<class F> bool birds(F& f,size_t rigs,bool allowEmpty){
        uint32_t count=uint32_t(f.shorebirds.size());
        raw(count);
        if(!good || (!count && !allowEmpty) || count!=rigs || count>Shorebird::maxCount) return false;
        allocate(f.shorebirds,count);
        if(!good) return false;
        History history;
        size_t next=0;
        for(auto& b:f.shorebirds){
            row<uint32_t>(history,b.rig,b.captures,b.x,b.z,b.vx,b.vy,b.vz,b.yaw,b.age,
                          b.stride,b.beat,b.spread,b.alert,b.probe,b.cooldown,b.reserveKg,
                          b.ingestedKg,b.wasteKg);
            if(!good || b.rig<next || b.rig>=f.plants.size()) return false;
            next=b.rig+1;
            const auto& p=f.plants[b.rig];
            if(!p.isShorebird() || p.dead==b.alive() ||
               std::hypot(b.x-p.x,b.z-p.z)>Shorebird::range+1e-8 ||
               std::hypot(b.vx,b.vz)>7 || std::abs(b.vy)>4 || std::abs(b.yaw)>rd::kPi ||
               !nonnegative(2*rd::kPi,b.stride,b.beat) || !nonnegative(160,b.cooldown) ||
               !unit(b.spread) || !unit(b.alert) || !unit(b.probe) ||
               !nonnegative(1e12,b.age,b.wasteKg,b.ingestedKg) ||
               !nonnegative(Shorebird::capacityKg,b.reserveKg) ||
               b.captures==UINT32_MAX || b.captures>1+b.age/95. ||
               b.ingestedKg>b.captures*Crab::capacityKg+1e-12 ||
               (b.captures!=0)!=(b.ingestedKg>0) ||
               !sameMass(b.reserveKg+b.wasteKg,Shorebird::startKg+b.ingestedKg)) return false;
            for(const auto& n:p.nodes)
                if(!bounded(.6,n.worldPos[0]-b.x,n.worldPos[1]-p.y,n.worldPos[2]-b.z)) return false;
        }
        return true;
    }

    // The existing ordered biological slots own the stand rows. No
    // variable allocation or new references into the actor vectors.
    template<class F> bool stand(F& f,bool wetland){
        History history;
        bool populated=false;
        for(auto& p:f.plants){
            auto& s=p.stand;
            if(p.animal || p.construction || p.looseOrgan){
                if(s!=StandState{}) return false;
                continue;
            }
            row<uint16_t>(history,s.transmission,s.gradientX,s.gradientZ,s.suppression,
                          s.deadYears,s.litterCarbonKg,s.litterWaterKg,s.replacements,
                          s.originSeed,s.originSpecies,s.originX,s.originZ);
            if(!good || !unit(s.transmission) || !bounded(2.565,s.gradientX,s.gradientZ) ||
               !unit(s.suppression) || !nonnegative(5,s.deadYears) || (!p.dead && s.deadYears>0) ||
               !nonnegative(1e14,s.litterWaterKg,s.litterCarbonKg) ||
               !bounded(1e5,s.originX,s.originZ) || s.originSpecies>Species::RiverSedge) return false;
            if(!s.replacements && (s.originSeed || s.originSpecies!=Species::DuneGrass ||
               s.originX || s.originZ)) return false;
            if(s.replacements && (s.originSeed==p.seed || !(s.litterCarbonKg>0))) return false;
            populated|=s!=StandState{};
        }
        return populated || wetland;
    }

    template<class F> bool archive(F& f){
        if(f.plants.size()>maxPlants || f.work.size()>f.plants.size() ||
           f.branches.size()>maxItems || f.shorebirds.size()>Shorebird::maxCount) return false;
        uint32_t tag=!f.shorebirds.empty()?withShorebirds:(f.branches.empty()?signature:withBranches);
        auto wetland=[&]{
            return std::any_of(f.plants.begin(),f.plants.end(),[](const Plant& p){
                return p.species==Species::RiverSedge || p.stand.originSpecies==Species::RiverSedge ||
                       (p.looseOrgan && !p.leaves.empty() && p.leaves.front().shape==LeafShape::SedgeSpike);
            });
        };
        if constexpr(!reading){
            for(const auto& p:f.plants) if(p.stand!=StandState{}){tag=withStand;break;}
            if(wetland()) tag=withWetland;
        }
        uint32_t count=uint32_t(f.plants.size()), clocks=uint32_t(f.work.size());
        raw(tag); raw(count); raw(clocks);
        raw(f.structureVersion); raw(f.plantTick);
        raw(f.advancedPlants); raw(f.deferredPlants);
        const bool hasHistory=tag==withStand || tag==withWetland;
        if(!good || (tag!=signature && tag!=withBranches && tag!=withShorebirds && !hasHistory) ||
           count>maxPlants || clocks>count ||
           !f.structureVersion || f.structureVersion==UINT64_MAX || f.plantTick==UINT64_MAX ||
           f.advancedPlants>count || f.deferredPlants>count-f.advancedPlants) return false;
        if constexpr(reading){
            if(16*count+8*clocks>input.size()-cursor) return false;
        }
        allocate(f.plants,count); allocate(f.work,clocks);
        if(!good) return false;
        size_t animals=0,loose=0,birdRigs=0;
        for(auto& p:f.plants){
            plant(p);
            if(!good) return false;
            if(tag==signature)
                for(const auto& n:p.nodes) if(n.separated()) return false;
            animals+=p.animal;
            birdRigs+=p.isShorebird();
            loose+=p.looseOrgan;
        }
        if(animals>64 || loose>maxItems ||
           (!hasHistory && (birdRigs>0)!=(tag==withShorebirds)) ||
           (tag!=withWetland && wetland())) return false;
        for(size_t i=0;i<clocks;++i){
            auto& w=f.work[i];
            weather(w,f.plants[i].species==Species::RiverSedge);
            if(!good || (w.clock.pending>0 && w.seed!=f.plants[i].seed)) return false;
        }
        if(tag==signature) return good;
        if(!good || !limbs(f,tag!=withBranches)) return false;
        if(tag==withBranches) return true;
        return birds(f,birdRigs,hasHistory) && (!hasHistory || stand(f,tag==withWetland)) &&
               (tag==withWetland)==wetland();
    }
};

inline bool unpack(FoliageSystem& candidate,std::span<const uint8_t> bytes){
    if(bytes.size()<40 || bytes.size()>maxBytes) return false;
    uint32_t check=0;
    std::memcpy(&check,bytes.data()+bytes.size()-4,4);
    Stream<true> a;
    a.input=bytes.first(bytes.size()-4);
    if(checksum(a.input)!=check) return false;
    return a.archive(candidate) && a.cursor==a.input.size();
}

inline bool valid(const Crab& c,const Plant& rig){
    return c.validEncounter() && bounded(1e6,c.x,c.z,c.yaw,c.gait) && std::hypot(c.vx,c.vz)<=4 &&
           nonnegative(1e12,c.age,c.wasteKg,c.reserveKg) && c.trait>=0.65 && c.trait<=1.4 &&
           std::hypot(c.x-rig.x,c.z-rig.z)<=7.000001;
}
inline bool valid(const DetachedPart& d){
    return d.shape>=4 && d.shape<=uint8_t(LeafShape::SedgeSpike) && positive(d.massKg) && d.massKg<1e5 &&
           d.radius>=0.001 && d.radius<10 && d.length>0 && d.length<10 && d.width>0 && d.width<10 &&
           d.contactMaterial>=0 && d.contactMaterial<rd::RIGID_MATERIAL_COUNT &&
           nonnegative(1e12,d.ageS,d.stillTime,d.entryImpulse,d.dragArea,d.dryFoodKg,
                       d.waterKg,d.saltKg,d.originalMassKg) &&
           bounded(1e12,d.waterReaction.x,d.waterReaction.y,d.waterReaction.z) &&
           unit(d.spoilage) && unit(d.film) && d.saltKg<=d.waterKg && d.servingKg()<d.massKg && !(d.held && d.stowed) &&
           bounded(1e6,d.pos[0],d.pos[1],d.pos[2],d.groundY,d.vel[0],d.vel[1],d.vel[2],
                   d.angVel[0],d.angVel[1],d.angVel[2]) &&
           bounded(64,d.centerLocal[0],d.centerLocal[1],d.centerLocal[2]) && rotation(d.quat);
}

// Animal rigs stay in habitat order. Their archived joint poses already
// include the ground normal. Re-posing on a horizontal plane would lose it.
inline bool actors(FoliageSystem& f,std::span<const Crab> wildlife,
                   std::span<const DetachedPart> items){
    if(wildlife.size()>64 || items.size()>maxItems || f.plants.size()>maxPlants) return false;
    std::vector<Crab> crabs(wildlife.begin(),wildlife.end());
    std::vector<DetachedPart> detached(items.begin(),items.end());
    size_t next=0,imports=0,loose=0,held=0;
    for(size_t i=0;i<f.plants.size();++i){
        const auto& p=f.plants[i];
        loose+=p.looseOrgan;
        if(!p.animal || p.isShorebird()) continue;
        if(next>=crabs.size() || !valid(crabs[next],p) || p.nodes.size()!=32) return false;
        auto& c=crabs[next++];
        // A completed strike changes both records in one physics tick.
        // Reject a mismatched FOL3 pair before a depleted slot can breed.
        if(!f.shorebirds.empty() && (p.dead==c.alive || c.alive!=(c.reserveKg>0) ||
           c.reserveKg>Crab::capacityKg+1e-12)) return false;
        c.rig=uint32_t(i);
        c.homeX=p.x;
        c.homeZ=p.z;
    }
    if(next!=crabs.size()) return false;
    std::vector<uint64_t> used;
    std::vector<uint8_t> occupied(f.plants.size());
    for(const auto& d:detached){
        held+=d.held;
        if(held>1 || !valid(d)) return false;
        if(d.transported && d.plant==UINT32_MAX){ ++imports; continue; }
        if(d.plant>=f.plants.size()) return false;
        const auto& p=f.plants[d.plant];
        if(p.looseOrgan!=d.transported || d.leaf>=p.leaves.size() || d.node>=p.nodes.size()) return false;
        const auto& l=p.leaves[d.leaf];
        if(l.alive || !l.abscised || l.node!=int(d.node) || uint8_t(l.shape)!=d.shape ||
           p.nodes[d.node].separated()) return false;
        used.push_back((uint64_t(d.plant)<<32)|d.node);
        occupied[d.plant]=1;
    }
    std::sort(used.begin(),used.end());
    if(std::adjacent_find(used.begin(),used.end())!=used.end()) return false;
    // Empty transported rigs remain in the original sector after the player
    // departs. Reuse them so repeated crossings do not grow the archive.
    std::vector<size_t> free;
    for(size_t i=0;i<f.plants.size();++i)
        if(f.plants[i].looseOrgan && !occupied[i]) free.push_back(i);
    size_t extra=imports-std::min(imports,free.size());
    if(f.plants.size()+extra>maxPlants || loose+extra>maxItems ||
       (imports && f.structureVersion>=UINT64_MAX-1)) return false;
    if(imports){
        f.plants.reserve(f.plants.size()+extra);
        size_t slot=0;
        for(auto& d:detached) if(d.transported && d.plant==UINT32_MAX){
            if(slot<free.size()) d.plant=uint32_t(free[slot++]);
            else {
                d.plant=uint32_t(f.plants.size());
                f.plants.emplace_back();
            }
            d.node=d.leaf=0;
            auto& p=f.plants[d.plant];
            p=Plant{};
            p.dead=p.looseOrgan=true;
            if(d.surfaceSeed) p.seed=d.surfaceSeed;
            p.x=d.pos[0]; p.y=d.pos[1]; p.z=d.pos[2];
            auto& n=p.nodes.emplace_back();
            n.kind=NodeKind::Leaf;
            n.leafIndex=0;
            auto& l=p.leaves.emplace_back();
            l.node=0;
            l.shape=LeafShape(d.shape);
            l.length=d.length;
            l.width=d.width;
            l.alive=false;
            l.abscised=true;
        }
        ++f.structureVersion;
    }
    f.crabs=std::move(crabs);
    f.detached=std::move(detached);
    return true;
}

} // namespace plant_archive

// An empty result signals invalid state. A valid empty system has a header.
inline std::vector<uint8_t> encodePlants(const FoliageSystem& f){
    if(f.plants.size()>plant_archive::maxPlants) return {};
    plant_archive::Stream<false> a;
    a.output.reserve(std::min(size_t(16)<<20,size_t(256)+f.plants.size()*32768));
    if(!a.archive(f)) return {};
    uint32_t check=plant_archive::checksum(a.output);
    a.raw(check);
    return a.good?std::move(a.output):std::vector<uint8_t>{};
}

inline bool validPlantArchive(std::span<const uint8_t> bytes){
    FoliageSystem candidate;
    return plant_archive::unpack(candidate,bytes);
}
inline bool validPlantArchive(std::span<const uint8_t> bytes,std::span<const Crab> wildlife,
                              std::span<const DetachedPart> items){
    FoliageSystem candidate;
    return plant_archive::unpack(candidate,bytes) && plant_archive::actors(candidate,wildlife,items);
}

// Reset motion and external actors on success. A rejected archive never
// changes the current scene. Attach separately checkpointed actors below.
inline bool decodePlants(FoliageSystem& f,std::span<const uint8_t> bytes){
    FoliageSystem candidate;
    if(!plant_archive::unpack(candidate,bytes)) return false;
    candidate.updateSnapshot();
    f=std::move(candidate);
    return true;
}
inline bool bindPlantActors(FoliageSystem& f,std::span<const Crab> wildlife,
                            std::span<const DetachedPart> items){
    if(!plant_archive::actors(f,wildlife,items)) return false;
    f.updateSnapshot();
    return true;
}

} // namespace tl::phys::fol
