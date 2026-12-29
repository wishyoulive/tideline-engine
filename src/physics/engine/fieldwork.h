#pragma once
#include "physics/engine/player.h"
#include "physics/engine/fabric.h"
#include "physics/engine/mechanics.h"
#include <map>

namespace tl::phys {

// A patch stores edits, never a second copy of the procedural heightfield.
struct Fieldwork {
    struct Cut { double fraction=0, yaw=0, angle=0, speed=0; };
    struct Camp {
        double x=0, y=0, z=0, fuel=0;
        bool roof=false;
        Fabric membrane;
        double powerW=0; // burn rate for this tick, recomputed after loading
    };
    struct Planting { double x,y,z; uint32_t seed; };
    std::map<uint32_t,float> elevation;
    std::map<uint32_t,Cut> cuts;
    std::vector<Camp> camps;
    std::vector<Planting> planted;
    double timber=0, sand=0, edge=1, exposure=0, warmth=0;
    bool sheltered=false;
    double load() const { return sand+timber; }
    bool repair() {
        if (timber<0.25 || edge>=1) return false;
        timber-=0.25;
        edge=1;
        return true;
    }
    // A single shovel stroke works on a square metre of the heightfield.
    // Limit cut depth by carrying capacity. Count the actual rounded change.
    bool earthwork(uint32_t index, float height, double density, double wet,
                   bool deposit, bool creator) {
        if (!(density>0) || !std::isfinite(height)) return false;
        double capacity = creator ? 0.15 : std::max(0.0,25.0-load())/density;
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
        const float next=float(height+change);
        if (next==height || std::abs(next)>2000) return false;
        if (!creator) {
            sand=std::max(0.0,sand+(height-next)*density);
            edge=std::max(0.0,edge-0.012);
        }
        elevation[index]=next;
        return true;
    }

    bool chop(const fol::Plant& p, double yaw, bool creator) {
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
            timber+=std::min(8.0,wood*520.0*0.16);
            c.speed=0.18;
        }
        return true;
    }

    bool build(double x,double y,double z,bool roof,bool creator) {
        double cost=roof ? 3.0 : 0.65;
        if (camps.size()>=64 || (!creator && timber<cost)) return false;
        for (auto& c:camps) {
            const double d=std::hypot(c.x-x,c.z-z);
            if (!roof && !c.roof && d<0.8) {
                c.fuel+=cost;
                if(!creator) timber-=cost;
                return true;
            }
            if (d<(roof || c.roof ? 1.7 : 0.8)) return false;
        }
        Camp camp{x,y,z,roof ? 0.0 : cost,roof};
        if(roof && !camp.membrane.shelter({x,y,z})) return false;
        if (!creator) timber-=cost;
        camps.push_back(std::move(camp));
        return true;
    }

    void advance(double dt, double x, double z, PlayerEnvironment& env, Player& player, double bodyY=-1e6) {
        if (!(dt>0)) return;
        sheltered=false;
        warmth=0;
        for (auto& c:camps) {
            c.powerW=0;
            double range2=(c.x-x)*(c.x-x)+(c.z-z)*(c.z-z);
            if (c.roof) {
                // An opening can expose a player directly under the frame.
                if (range2<9 && c.membrane.covered(x,bodyY,z)) sheltered=true;
            } else if (c.fuel>0) {
                // Effective burn rate in kg/s. Rain consumes heat and extinguishes exposed fuel.
                const double rate=0.00032*(1+0.12*env.windSpeed);
                double burn=std::min(rate,c.fuel/dt);
                c.fuel=std::max(0.0,c.fuel-dt*(burn+0.008*env.rain));
                c.powerW=burn*16e6;
                warmth+=c.powerW*0.20/(4*rd::kPi*(0.24+range2)*8);
            }
        }
        if(sheltered){ env.rain*=0.05; env.windSpeed*=0.22; }
        env.airTempC+=std::min(warmth,25.0);
        const double cold=std::max(0.0,10-env.airTempC+player.wetness*8);
        exposure=std::clamp(exposure+dt*(cold/36000.0-(cold==0 ? 0.0006 : 0.0)),0.0,1.0);
        player.fatigue=std::max(player.fatigue,exposure);
    }
};

} // namespace tl::phys
