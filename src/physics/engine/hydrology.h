#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

namespace tl::phys {

// Surface reservoirs on a regular 2 m grid. Water stores are kg/m² (mm
// water equivalent), salt stores g/m². No device or rendering dependencies.
struct Hydrology {
    static constexpr int nx=128, nz=80, count=nx*nz;
    static constexpr double dx=2, interval=0.1, soilCapacity=5.0;
    struct Cell {
        double snow=0, water=0, salt=0, soil=0, brine=0;
    };
    struct Snapshot {
        float snow, liquid, crust, runoff; // SWE, surface film, solid salt, transfer depth [m]
    };
    struct Forcing {
        double rain=0, snow=0, tempC=20, tide=0, salinity=35;
        double evaporation=0.00004, infiltration=0.0015, drainage=0.0005;
    };
    struct Budget {
        double precipitation=0, evaporation=0, drainage=0, marineSalt=0;
        double runoff=0, exportedSalt=0, leachedSalt=0;
    } budget;
    static_assert(sizeof(Snapshot)==4*sizeof(float));

    std::vector<Cell> cells;
    std::vector<double> terrain;
    std::vector<Snapshot> image;
    double elapsed=0;

    void reset() {
        cells.assign(count,{});
        terrain.assign(count,0);
        change.assign(count,{});
        image.assign(count,{});
        elapsed=0;
        budget={};
        active=false;
        dirty=true;
    }

    // Called after a checkpoint or an external edit.
    void refresh() {
        active=elapsed>0;
        pulse=false;
        dirty=true;
        for(int i=0;i<count;++i) {
            const auto& c=cells[i];
            active |= c.snow>0 || c.water>0 || c.soil>0 || c.salt>0 || c.brine>0;
            image[i]={float(c.snow),float(c.water),float(std::max(0.0,c.salt-solubility*c.water)),0};
        }
    }

    // True when a new snapshot needs uploading. A runoff pulse is applied
    // once, on the last coastal substep of the frame that produced it.
    bool advance(double dt, const Forcing& f) {
        pulse=false;
        bool changed=dirty;
        dirty=false;
        if(!(dt>0) || !std::isfinite(dt) || cells.size()!=count) return changed;
        if(f.rain>0 || f.snow>0) active=true;
        if(!active) return changed;
        elapsed+=std::min(1.0,dt);
        if(elapsed<interval-1e-9) return changed;
        for(auto& p:image) p.runoff=0;
        while(elapsed>=interval-1e-9) {
            tick(f);
            elapsed=std::max(0.0,elapsed-interval);
        }
        return true;
    }

    bool hasRunoff() const { return pulse; }
    bool activeWeather() const { return active; }

private:
    static constexpr double solubility=360.0; // g salt per kg liquid
    struct Change { double water=0, salt=0; };
    std::vector<Change> change;
    bool active=false, dirty=true, pulse=false;

    void tick(const Forcing& f) {
        constexpr double dt=interval;
        const double liquid=std::max(0.0,f.rain)*dt;
        const double frozen=std::max(0.0,f.snow)*dt;
        const double thaw=std::max(0.0,f.tempC)*0.00011*dt;
        const double evap=std::max(0.0,f.evaporation)*dt;
        const double soak=std::max(0.0,f.infiltration)*dt;
        const double drain=std::max(0.0,f.drainage)*dt;
        Budget step;
        budget.precipitation+=(liquid+frozen)*count*dx*dx;
        std::fill(change.begin(),change.end(),Change{});
        for(int i=0;i<count;++i) {
            auto& c=cells[i];
            c.snow+=frozen;
            const bool marine=terrain[i]<f.tide;
            const double melt=marine ? c.snow : std::min(c.snow,thaw);
            c.snow-=melt;
            c.water+=liquid+melt;
            if(marine) continue;
            // Aerosol deposition above the tide line. The dry crust can
            // dissolve again at the next rain or snowmelt event.
            double spray=dt*0.00005*std::max(0.0,f.salinity)
                         *std::max(0.0,1.0-(terrain[i]-f.tide)/0.85);
            c.salt+=spray;
            step.marineSalt+=spray*dx*dx;
            const double loss=std::min(c.water,evap);
            c.water-=loss;
            step.evaporation+=loss*dx*dx;
            const double infiltrated=std::min({c.water,soak,std::max(0.0,soilCapacity-c.soil)});
            const double dissolved=infiltrated*std::min(solubility,c.salt/std::max(c.water,1e-15));
            c.water-=infiltrated; c.soil+=infiltrated;
            c.salt-=dissolved; c.brine+=dissolved;
            const double percolated=std::min(c.soil,drain);
            const double leached=percolated*c.brine/std::max(c.soil,1e-15);
            c.soil-=percolated; c.brine-=leached;
            step.drainage+=percolated*dx*dx;
            step.leachedSalt+=leached*dx*dx;
        }

        // Manning sheet flow. Every pair shares one transfer. Each donor
        // spends at most a quarter of its mobile water per cardinal face.
        auto flow=[&](int a,int b) {
            double dh=std::max(f.tide,terrain[a]+cells[a].water*0.001)
                     -std::max(f.tide,terrain[b]+cells[b].water*0.001);
            if(dh<0) { std::swap(a,b); dh=-dh; }
            const auto& from=cells[a];
            if(terrain[a]<f.tide || from.water<=0.04 || dh<=0) return;
            const double mobile=from.water-0.04;
            const double velocity=std::pow(0.001*mobile,2.0/3.0)*std::sqrt(dh/dx)/0.035;
            const double water=std::min({mobile*0.25,mobile*velocity*dt/dx,dh*125});
            const double salt=water*std::min(solubility,from.salt/from.water);
            change[a].water-=water; change[b].water+=water;
            change[a].salt-=salt; change[b].salt+=salt;
        };
        for(int j=0;j<nz;++j) for(int i=0;i<nx;++i) {
            const int k=j*nx+i;
            if(i+1<nx) flow(k,k+1);
            if(j+1<nz) flow(k,k+nx);
        }
        for(int i=0;i<count;++i) {
            auto& c=cells[i];
            c.water+=change[i].water;
            c.salt+=change[i].salt;
            if(terrain[i]<f.tide) {
                image[i].runoff+=float(0.001*c.water);
                pulse|=c.water>0;
                step.runoff+=c.water*dx*dx;
                step.exportedSalt+=c.salt*dx*dx;
                c.water=c.salt=0;
            }
            image[i].snow=float(c.snow);
            image[i].liquid=float(c.water);
            image[i].crust=float(std::max(0.0,c.salt-solubility*c.water));
        }
        budget.evaporation+=step.evaporation;
        budget.drainage+=step.drainage;
        budget.leachedSalt+=step.leachedSalt;
        budget.marineSalt+=step.marineSalt;
        budget.exportedSalt+=step.exportedSalt;
        budget.runoff+=step.runoff;
    }
};

} // namespace tl::phys
