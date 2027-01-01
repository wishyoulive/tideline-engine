#pragma once
#include "physics/engine/player.h"
#include "physics/engine/fabric.h"
#include "physics/engine/camp_frame.h"
#include "physics/engine/mechanics.h"
#include <map>

namespace tl::phys {

// A patch stores edits, never a second copy of the procedural heightfield.
struct Fieldwork {
    static constexpr double stockLimit=24, packLimit=25, handlingKg=2;
    struct Cut { double fraction=0, yaw=0, angle=0, speed=0; };
    struct Camp {
        double x=0, y=0, z=0, fuel=0; // firewood in kg, held in reserve under a roof
        bool roof=false;
        Fabric membrane;
        double powerW=0; // burn rate for this tick, recomputed after loading
        CampFrame frame;
        Fabric::Mount mount() const {
            const auto origin=frame.anchor(0,0);
            return {rd::Vec3{x,y,z}+origin,frame.anchor(1,0)-origin,frame.anchor(0,1)-origin};
        }
        // Integrate both systems on the contact clock. Refresh the carried
        // water mass and attached area before the next structural solve.
        bool advanceRoof(double dt,const SceneQuery& scene,CampFrame::Loads q,int solve=8,double* impactJ=nullptr){
            if(impactJ) *impactJ=0;
            if(!roof || !(dt>0 && std::isfinite(dt))) return false;
            q.base={x,y,z};
            q.gravity=scene.gravity;
            for(unsigned i=0;i<4;++i){
                const auto foot=q.base+CampFrame::foot(i);
                const auto sample=scene.sample(foot.x,foot.z,y);
                q.bedY[i]=sample.bed;
                q.soilWet[i]=sample.depth>0.001 ? 1. : sample.wetness;
            }
            static_assert(Fabric::interval==CampFrame::interval);
            const int parts=dt>30*Fabric::interval ? 1 : std::max(1,int(std::ceil(dt/Fabric::interval)));
            bool fell=false;
            for(int i=0;i<parts;++i){
                const auto supported=membrane.supported();
                q.sheetKg=supported.massKg;
                q.coverage=supported.fraction;
                const auto before=mount();
                const auto report=frame.advance(dt/parts,q);
                if(!report.accepted) break;
                fell|=report.failedNow;
                if(impactJ) *impactJ+=report.impactJ;
                if(report.ticks) membrane.follow(before,mount());
                membrane.advance(dt/parts,scene,q.wind,q.rainKgM2s,solve);
            }
            return fell;
        }
    };
    struct Planting { double x,y,z; uint32_t seed; };
    std::map<uint32_t,float> elevation;
    std::map<uint32_t,Cut> cuts;
    std::vector<Camp> camps;
    std::vector<Planting> planted;
    double timber=0, sand=0, edge=1, exposure=0, warmth=0;
    bool sheltered=false;
    double load() const { return sand+timber; }
    double available(const Camp* stock) const {
        return timber+(stock && stock->roof ? stock->fuel : 0.);
    }
    // Consume carried timber first. Check all constraints before paying.
    bool spend(double kg,Camp* stock){
        if(!(kg>0 && kg<=available(stock))) return false;
        const double carried=std::min(timber,kg);
        timber-=carried;
        if(kg>carried) stock->fuel=std::max(0.,stock->fuel-(kg-carried));
        return true;
    }
    double transfer(Camp& c,bool store,double otherKg=0){
        if(!c.roof || !(otherKg>=0) || !(c.fuel>=0 && c.fuel<=stockLimit)) return 0;
        auto& source=store ? timber : c.fuel;
        auto& target=store ? c.fuel : timber;
        const double room=store ? stockLimit-c.fuel : packLimit-otherKg-load();
        const double kg=std::min({handlingKg,source,room});
        if(!(kg>0)) return 0;
        source-=kg;
        target+=kg;
        return kg;
    }
    bool craft(WaterVessel& vessel,bool creator,double airC,Camp* stock=nullptr,double otherKg=0){
        double wood=available(stock);
        const double cost=vessel.nextCost();
        if(!creator && load()+otherKg+vessel.mass()+std::max(0.,cost-timber)>packLimit) return false;
        if(!vessel.craft(wood,creator,airC)) return false;
        if(!creator) spend(cost,stock);
        return true;
    }
    bool repair(Camp* stock=nullptr,bool creator=false) {
        if(edge>=1 || (!creator && !spend(.25,stock))) return false;
        edge=1;
        return true;
    }
    bool mend(Camp& c,bool creator) {
        const double cost=c.frame.repairKg();
        if(!c.roof || !(cost>0) || (!creator && available(&c)<cost)) return false;
        const auto before=c.mount();
        if(!c.frame.repair()) return false;
        if(!creator) spend(cost,&c);
        c.membrane.follow(before,c.mount());
        return true;
    }
    // A single shovel stroke works on a square metre of the heightfield.
    // Limit cut depth by carrying capacity. Count the actual rounded change.
    // A geodetic caller can take the new sample directly to publish its
    // signed volume instead of recording a second, chart-local edit.
    bool earthwork(uint32_t index, float height, double density, double wet,
                   bool deposit, bool creator,bool surfaceChart=false,double otherKg=0,float* sample=nullptr) {
        if (!(density>0) || !std::isfinite(height)) return false;
        double capacity = creator ? 0.15 : std::max(0.0,packLimit-load()-otherKg)/density;
        double change;
        if (deposit) change = creator ? 0.15 : std::min(sand/density,0.02);
        else {
            if (edge<=0 && !creator) return false;
            SubstanceSpec soil;
            soil.solidDensity=density;
            soil.porosity=0;
            GranularBed2D patch;
            patch.init(1,1,0,0,1,soil,capacity);
            patch.cohesionPa=300+2200*wet;
            auto cut=patch.excavate(0.5,0.5,0.6,creator ? 500 : 180*edge,0.02,creator ? 0.25 : 0.018);
            change=-cut.removedVolumeM3;
        }
        float next=float(height+change);
        if(!creator && ((height-next)>capacity || (next-height)*density>sand))
            next=std::nextafter(next,height);
        if (next==height || std::abs(next)>(surfaceChart?16000:2000)) return false;
        if (!creator) {
            sand=std::max(0.0,sand+(height-next)*density);
            edge=std::max(0.0,edge-0.012);
        }
        if(sample) *sample=next;
        else elevation[index]=next;
        return true;
    }

    bool chop(const fol::Plant& p, double yaw, bool creator,double otherKg=0) {
        if (p.dead || p.species==fol::Species::DuneGrass || (!creator && edge<=0)) return false;
        double radius=0, wood=0;
        for (const auto& node:p.nodes) {
            if (node.separated()) continue;
            if (node.kind!=fol::NodeKind::Stem && node.kind!=fol::NodeKind::Branch) continue;
            radius=std::max(radius,node.radiusBase);
            wood+=rd::kPi*node.length*(node.radiusBase*node.radiusBase+
                node.radiusBase*node.radiusTip+node.radiusTip*node.radiusTip)/3;
        }
        if (radius<=0) return false;
        Cut& c=cuts[p.seed];
        if (c.fraction>=1) return false;
        // Effective cutting work per area increases with live wood moisture.
        double resistance=(3200+1800*p.turgor)*rd::kPi*radius*radius;
        c.fraction=std::min(1.0,c.fraction+(creator ? 1.0 : 55*edge/resistance));
        c.yaw=yaw;
        if (!creator) edge=std::max(0.0,edge-0.022);
        if (c.fraction>=1) {
            // Harvest usable branches. The trunk stays where it falls.
            timber+=std::min({8.0,wood*CampFrame::density*0.16,
                              creator ? 8. : std::max(0.,packLimit-load()-otherKg)});
            c.speed=0.18;
        }
        return true;
    }

    bool build(double x,double y,double z,bool roof,bool creator,Camp* stock=nullptr) {
        double cost=roof ? CampFrame::standardKg : 0.65;
        if (!creator && available(stock)<cost) return false;
        for (auto& c:camps) {
            const double d=std::hypot(c.x-x,c.z-z);
            if (!roof && !c.roof && d<0.8) {
                c.fuel+=cost;
                if(!creator) spend(cost,stock);
                return true;
            }
            if (d<(roof || c.roof ? 1.7 : 0.8)) return false;
        }
        if(camps.size()>=64) return false;
        Camp camp{x,y,z,roof ? 0.0 : cost,roof};
        if(roof && !camp.membrane.shelter({x,y,z})) return false;
        if (!creator) spend(cost,stock);
        camps.push_back(std::move(camp));
        return true;
    }

    WaterVessel::Transfer advance(double dt, double x, double z, PlayerEnvironment& env, Player& player,
                                  double bodyY=-1e6,Camp* cooking=nullptr) {
        if (!(dt>0 && dt<=86400 && std::isfinite(x+z+bodyY+env.airTempC+env.rain+env.windSpeed))) return {};
        sheltered=false;
        warmth=0;
        Camp* source=nullptr;
        for (auto& c:camps) {
            c.powerW=0;
            double range2=(c.x-x)*(c.x-x)+(c.z-z)*(c.z-z);
            if (c.roof) {
                // An opening can expose a player directly under the frame.
                if (!c.frame.failed() && range2<9 && c.membrane.covered(x,bodyY,z)) sheltered=true;
            } else if (c.fuel>0) {
                // Effective burn rate in kg/s. Rain consumes heat and extinguishes exposed fuel.
                const double rate=0.00032*(1+0.12*std::max(0.,env.windSpeed));
                const double loss=rate+0.008*std::clamp(env.rain,0.,1.);
                double burn=rate*std::min(1.,c.fuel/(loss*dt));
                c.fuel=std::max(0.0,c.fuel-dt*loss);
                c.powerW=burn*16e6;
                if(&c==cooking && range2<=2.25 && std::abs(bodyY-c.y)<=2.) source=&c;
            }
        }
        if(sheltered){ env.rain*=0.05; env.windSpeed*=0.22; }
        auto q=player.vessel.advance(dt,env.airTempC,env.windSpeed,source ? .15*source->powerW : 0.);
        if(source) source->powerW=std::max(0.,source->powerW-q.fireJ/dt);
        for(const auto& c:camps) if(c.powerW>0){
            const double dx=c.x-x,dz=c.z-z;
            const double dy=bodyY< -99999 ? 0. : bodyY-c.y-.85;
            warmth+=c.powerW*0.20/(4*rd::kPi*(0.24+dx*dx+dy*dy+dz*dz)*8);
        }
        env.airTempC+=std::min(warmth,25.0);
        const double cold=std::max(0.0,10-env.airTempC+player.wetness*8);
        exposure=std::clamp(exposure+dt*(cold/36000.0-(cold==0 ? 0.0006 : 0.0)),0.0,1.0);
        player.fatigue=std::max(player.fatigue,exposure);
        return q;
    }
};

} // namespace tl::phys
