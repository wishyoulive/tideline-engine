#pragma once
#include "physics/engine/material_column.h"
#include "physics/engine/groundwater.h"
#include "physics/engine/carbonate_field.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <span>
#include <vector>

namespace tl::phys {

// Surface reservoirs on a regular 2 m grid. Water stores are kg/m² (mm
// water equivalent), salt stores g/m². No device or rendering dependencies.
struct Hydrology {
    static constexpr int nx=128, nz=80, count=nx*nz;
    static constexpr double dx=2, interval=0.1, soilCapacity=columnSoilCapacity;
    struct Cell {
        double snow=0, water=0, salt=0, soil=0, brine=0;
    };
    struct SurfaceState {
        float temperatureC=15, salinity=0, conductivity=0, potential=0;
    };
    static_assert(sizeof(SurfaceState)==4*sizeof(float));
    struct Snapshot {
        float snow, liquid, crust, runoff; // SWE, surface film, solid salt, transfer depth [m]
    };
    struct Fallout {
        double rain, snow; // kg water / m² / s
        double salt; // g marine salt / m² / s, dry and wet combined
    };
    struct Forcing {
        double rain=0, snow=0, tempC=20, tide=0, salinity=35;
        double evaporation=0.00004, infiltration=0.0015, drainage=0.0005;
        // Keep the degree-day model available to CPU callers without a
        // radiation boundary. Live worlds supply the boundary every tick.
        bool thermodynamic=false, reuse=true;
        ColumnForcing boundary{};
        double aerosol=0;
        bool coupled=false;
    };
    struct Budget {
        double precipitation=0, evaporation=0, drainage=0, marineSalt=0;
        double runoff=0, exportedSalt=0, leachedSalt=0;
        double externalJ=0, exportedJ=0, jouleJ=0, groundC=0, sensibleJ=0;
        double airSensibleJ=0; // positive into air, excludes seabed to seawater exchange
        double carriedKg=0, carriedSaltG=0; // net withdrawal by hand, excluded from runoff
        // Joule heat is an internal transfer. It is already represented in
        // the electrical work included in externalJ.
    } budget;
    static_assert(sizeof(Snapshot)==4*sizeof(float));

    std::vector<Cell> cells;
    Groundwater aquifer;
    CarbonateField carbonate;
    std::vector<double> terrain, heatWm2;
    std::vector<ColumnMaterial> substrate;
    std::vector<MaterialColumn> columns;
    std::vector<SurfaceState> surface;
    int solved=0, reused=0;
    std::vector<Snapshot> image;
    double elapsed=0;

    // Opt in after initializing water, substrate and any groundwater.
    bool enableCarbonate(double calciteKgM2=CarbonateField::beachKgM2,
                         double co2Pa=42,double grainDiameterM=0.00025,double labileCarbonGm2=0);
    bool restoreCarbonate(const CarbonateField::State& saved,
                          double legacyCarbonGm2=CarbonateField::beachCarbonGm2);
    void disableCarbonate() { carbonate={}; reactiveStep=nullptr; dirty=true; }

    void reset() {
        aquifer={};
        disableCarbonate();
        cells.assign(count,{});
        terrain.assign(count,0);
        heatWm2.assign(count,0);
        substrate.assign(count,ColumnMaterial::Sand);
        columns.assign(count,{});
        surface.assign(count,{});
        solved=reused=0;
        change.assign(count,{});
        image.assign(count,{});
        elapsed=0;
        budget={};
        active=false; pulse=false;
        dirty=true;
    }

    // Stored energy includes ice, dissolved salt and dielectric field energy.
    double energyJ() const {
        long double total=0;
        for(int i=0;i<int(cells.size());++i)
            total+=columnEnergyJm2(columns[i],substrate[i],cells[i]);
        return double(total*dx*dx);
    }

    void updateProperties(int i,const ColumnForcing& boundary) {
        const auto flux=inspectMaterialColumn(columns[i],substrate[i],cells[i],boundary);
        surface[i]={float(columns[i].surfaceC),float(flux.salinity),
                    float(flux.conductivitySm),float(flux.potentialV)};
    }

    // A hand transfer changes one cell and must preserve the pending
    // runoff pulse, including pulses on other parts of the coast.
    void editFilm(int i,const ColumnForcing& f) {
        const auto& c=cells[i];
        updateProperties(i,f);
        image[i]={float(c.snow),float(c.water),float(std::max(0.0,c.salt-solubility*c.water)),
                  image[i].runoff};
        dirty=active=true;
        if(carbonate.enabled()){
            auto& cell=carbonate.state.cells[i];
            cell.pH=cell.omega=0;
            cell.wetTicks=0;
            if(!c.water) carbonate.dry(i);
        }
    }

    // Called after a checkpoint or an external edit.
    void refresh(double tide=0, double seaSalinity=35) {
        active=elapsed>0;
        pulse=false;
        dirty=true;
        for(int i=0;i<count;++i) {
            const auto& c=cells[i];
            ColumnForcing f;
            f.seaSalinity=seaSalinity;
            f.marine=terrain[i]<tide;
            updateProperties(i,f);
            active |= c.snow>0 || c.water>0 || c.soil>0 || c.salt>0 || c.brine>0;
            image[i]={float(c.snow),float(c.water),float(std::max(0.0,c.salt-solubility*c.water)),0};
        }
    }

    // True when a new snapshot needs uploading. A runoff pulse is applied
    // once, on the last coastal substep of the frame that produced it.
    bool advance(double dt, Forcing f, std::span<const Fallout> fallout={}) {
        pulse=false;
        bool changed=dirty;
        dirty=false;
        if(!(dt>0) || !std::isfinite(dt) || cells.size()!=count) return changed;
        if(f.rain>0 || f.snow>0 || f.aerosol>0 || !fallout.empty() || f.coupled ||
           f.thermodynamic || aquifer.enabled() || carbonate.enabled()) active=true;
        if(!active) return changed;
        elapsed+=std::min(1.0,dt);
        if(elapsed<interval-1e-9) return changed;
        for(auto& p:image) p.runoff=0;
        const Forcing fallback=f;
        while(elapsed>=interval-1e-9) {
            if(!fallout.empty()){
                const auto& dose=fallout.front();
                f.rain=dose.rain;
                f.snow=dose.snow;
                f.aerosol=dose.salt;
                fallout=fallout.subspan(1);
            } else f=fallback;
            if(reactiveStep && carbonate.enabled()) reactiveStep(*this,f);
            else tick<false>(f);
            elapsed=std::max(0.0,elapsed-interval);
        }
        return true;
    }

    bool hasRunoff() const { return pulse; }
    bool activeWeather() const { return active; }

private:
    static constexpr double solubility=columnSolubility; // g salt per kg liquid
    struct Change { double water=0, salt=0, enthalpy=0; };
    std::vector<Change> change;
    bool active=false, dirty=true, pulse=false;
    // Only carbonate_field.cpp instantiates the reactive tick. Water-only
    // tools retain the header-only path and pay no per-face dispatch cost.
    void (*reactiveStep)(Hydrology&,const Forcing&)=nullptr;

    template<bool Chemistry>
    void tick(const Forcing& f) {
        constexpr double dt=interval;
        const double liquid=std::max(0.0,f.rain)*dt;
        const double frozen=std::max(0.0,f.snow)*dt;
        const double thaw=std::max(0.0,f.tempC)*0.00011*dt;
        const double evap=std::max(0.0,f.evaporation)*dt;
        const double soak=std::max(0.0,f.infiltration)*dt;
        const double drain=std::max(0.0,f.drainage)*dt;
        Budget step;
        constexpr double area=dx*dx;
        using namespace column_detail;
        ColumnForcing boundary=f.boundary;
        boundary.airC=f.tempC;
        boundary.seaSalinity=f.salinity;
        boundary.rainKgM2s=liquid/dt;
        boundary.snowKgM2s=frozen/dt;
        if constexpr(Chemistry)
            carbonate.begin(liquid,f.tempC,boundary.windMs,boundary.atmosphere);
        // Empty columns with identical inputs have the same exact solution.
        // Keep one result per material and immersion state, never sharing
        // mobile water, salt, incoming heat or spatial fluxes between cells.
        struct Cache {
            bool valid=false;
            MaterialColumn before, after;
            ColumnFlux flux;
        };
        std::array<Cache,8> cache{};
        solved=reused=0;
        budget.precipitation+=(liquid+frozen)*count*area;
        std::fill(change.begin(),change.end(),Change{});
        bool mobile=false;
        for(int i=0;i<count;++i) {
            auto& c=cells[i];
            auto& s=columns[i];
            const bool marine=terrain[i]<f.tide;
            // Short-range spume and fine atmospheric salt are distinct
            // sources. Both exchange sensible and dissolution heat with
            // land cells. Marine fallout returns directly to the ocean.
            double spray=marine ? 0 : dt*(std::max(0.0,f.aerosol)+0.00005*std::max(0.0,f.salinity)
                         *std::max(0.0,1.0-(terrain[i]-f.tide)/0.85));
            if constexpr(Chemistry) carbonate.deposit(i,spray);
            if(spray>0){
                const double dissolved=columnDissolvedGm2(c.water,c.salt);
                c.salt+=spray;
                step.marineSalt+=spray*area;
                if(f.thermodynamic){
                    const double cap=skinCapacity(medium(substrate[i]),c)+w3d::Cl*c.water+w3d::Ci*c.snow;
                    s.surfaceC+=(saltCp*spray*(f.tempC-s.surfaceC)-
                        dissolution*(columnDissolvedGm2(c.water,c.salt)-dissolved))/cap;
                    step.externalJ+=f.tempC*saltCp*spray*area;
                }
            }
            const double incoming=liquid*w3d::Cl*f.tempC+frozen*(w3d::Ci*std::min(0.,f.tempC)-w3d::Lf0);
            if(f.thermodynamic && marine){
                // A change in tide can inundate a film, crust or snowpack.
                // Route these stores and the new precipitation to the sea
                // with their own enthalpy, without warming the seabed.
                const double water=c.water+c.snow+liquid+frozen;
                const double exported=(w3d::Cl*c.water+w3d::Ci*c.snow+saltCp*c.salt)*s.surfaceC
                    -w3d::Lf0*c.snow+dissolution*columnDissolvedGm2(c.water,c.salt);
                step.externalJ+=incoming*area;
                step.exportedJ+=(exported+incoming)*area;
                step.runoff+=water*area;
                step.exportedSalt+=c.salt*area;
                image[i].runoff+=float(0.001*water);
                pulse|=water>0;
                c.water=c.snow=c.salt=0;
            } else {
                c.snow+=frozen;
                c.water+=liquid;
            }
            double reactionHeat=0;
            if constexpr(Chemistry)
                reactionHeat=carbonate.exchange(i,c.water,c.salt,f.thermodynamic ? s.surfaceC : f.tempC,
                                                 boundary.seaC,f.salinity,f.tide-terrain[i],f.thermodynamic);
            if(f.thermodynamic){
                boundary.marine=marine;
                boundary.heatWm2=f.boundary.heatWm2+heatWm2[i];
                if constexpr(Chemistry) boundary.heatWm2+=reactionHeat/dt;
                auto& memo=cache[2*int(substrate[i])+int(marine)];
                const bool shared=f.reuse && reactionHeat==0 && heatWm2[i]==0 && c.water==0 && c.snow==0 &&
                                  c.salt==0 && c.brine==0 && c.soil==0;
                ColumnFlux flux;
                if(shared && memo.valid && memo.before.surfaceC==s.surfaceC &&
                   memo.before.deepC==s.deepC && memo.before.chargeCm2==s.chargeCm2){
                    s=memo.after;
                    flux=memo.flux;
                    ++reused;
                } else {
                    const auto before=s;
                    flux=advanceMaterialColumn<false>(s,substrate[i],c,boundary,dt);
                    ++solved;
                    if(shared && c.water==0 && c.snow==0) memo={true,before,s,flux};
                }
                const double delivered=marine ? 0 : incoming-flux.precipitationJm2;
                step.externalJ+=(delivered+flux.netHeatJm2+flux.electricalWorkJm2)*area;
                step.sensibleJ+=flux.sensibleJm2*area;
                if(!marine) step.airSensibleJ-=flux.sensibleJm2*area;
                step.jouleJ+=flux.jouleJm2*area;
                step.groundC+=flux.groundChargeCm2*area;
                step.evaporation+=flux.evaporationKgM2*area;
                surface[i]={float(s.surfaceC),float(flux.salinity),
                            float(flux.conductivitySm),float(flux.potentialV)};
            } else {
                const double melt=marine ? c.snow : std::min(c.snow,thaw);
                c.snow-=melt;
                c.water+=melt;
                if(!marine){
                    const double loss=std::min(c.water,evap);
                    c.water-=loss;
                    step.evaporation+=loss*area;
                }
            }
            if(marine) continue;
            if constexpr(Chemistry) {
                if(c.water==0) carbonate.dry(i);
            }
            double capacity=soak;
            if constexpr(Chemistry) {
                if(c.water>0 && soak>0) capacity*=carbonate.infiltrationRatio(i,substrate[i]);
            }
            const double infiltrated=std::min({c.water,capacity,std::max(0.0,soilCapacity-c.soil)});
            const double dissolved=std::min(c.salt,infiltrated*std::min(solubility,c.salt/std::max(c.water,1e-15)));
            if constexpr(Chemistry) {
                if(infiltrated>0) carbonate.infiltrate(i,infiltrated/c.water);
            }
            c.water-=infiltrated; c.soil+=infiltrated;
            c.salt-=dissolved; c.brine+=dissolved;
            if(f.thermodynamic && infiltrated>0){
                const double carried=w3d::Cl*infiltrated+saltCp*dissolved;
                s.deepC+=carried*(s.surfaceC-s.deepC)/deepCapacity(medium(substrate[i]),c);
            }
            mobile|=c.water>0.04;
            const double percolated=std::min(c.soil,drain);
            const double leached=std::min(c.brine,percolated*c.brine/std::max(c.soil,1e-15));
            if constexpr(Chemistry) {
                if(percolated>0) carbonate.drain(i,percolated/c.soil,aquifer.enabled());
            }
            c.soil-=percolated; c.brine-=leached;
            if(percolated>0 && aquifer.enabled()) aquifer.drain(i,percolated,leached,s.deepC,area);
            step.drainage+=percolated*dx*dx;
            step.leachedSalt+=leached*dx*dx;
            if(f.thermodynamic){
                step.exportedJ+=((w3d::Cl*percolated+saltCp*leached)*s.deepC+dissolution*leached)*area;
                if(infiltrated>0 || percolated>0) updateProperties(i,boundary);
            }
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
            if constexpr(Chemistry) carbonate.face<false>(a,b,water/from.water);
            change[a].water-=water; change[b].water+=water;
            change[a].salt-=salt; change[b].salt+=salt;
            if(f.thermodynamic) {
                // The donor loses the sensible heat of the liquid and
                // dissolved salt, plus the salt's dissolution enthalpy.
                const auto parcel=Groundwater::Parcel::liquid(water,salt,columns[a].surfaceC);
                change[a].enthalpy-=parcel.heat;
                change[b].enthalpy+=parcel.heat;
            }
        };
        if(mobile) for(int j=0;j<nz;++j) for(int i=0;i<nx;++i) {
            const int k=j*nx+i;
            if(i+1<nx) flow(k,k+1);
            if(j+1<nz) flow(k,k+nx);
        }
        for(int i=0;i<count;++i) {
            auto& c=cells[i];
            auto& s=columns[i];
            if constexpr(Chemistry) {
                if(mobile) carbonate.apply<false>(i);
            }
            boundary.marine=terrain[i]<f.tide;
            if(f.thermodynamic && (change[i].water!=0 || change[i].salt!=0 || change[i].enthalpy!=0)){
                const auto m=medium(substrate[i]);
                const double h=skinEnergy(m,c,s.surfaceC)+change[i].enthalpy;
                c.water+=change[i].water;
                c.salt+=change[i].salt;
                const double capacity=skinCapacity(m,c)+w3d::Cl*c.water+w3d::Ci*c.snow;
                s.surfaceC=(h+w3d::Lf0*c.snow-dissolution*columnDissolvedGm2(c.water,c.salt))/capacity;
                updateProperties(i,boundary);
            } else {
                c.water+=change[i].water;
                c.salt+=change[i].salt;
            }
            if(terrain[i]<f.tide) {
                if constexpr(Chemistry) carbonate.runoff(i);
                image[i].runoff+=float(0.001*c.water);
                pulse|=c.water>0;
                step.runoff+=c.water*dx*dx;
                step.exportedSalt+=c.salt*dx*dx;
                if(f.thermodynamic){
                    step.exportedJ+=area*((w3d::Cl*c.water+saltCp*c.salt)*s.surfaceC+
                                         dissolution*columnDissolvedGm2(c.water,c.salt));
                }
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
        budget.externalJ+=step.externalJ;
        budget.exportedJ+=step.exportedJ;
        budget.jouleJ+=step.jouleJ;
        budget.groundC+=step.groundC;
        budget.sensibleJ+=step.sensibleJ;
        budget.airSensibleJ+=step.airSensibleJ;
        aquifer.advance<Hydrology,Chemistry>(*this,f,interval);
        if constexpr(Chemistry) carbonate.state.phase=(carbonate.state.phase+1)%CarbonateField::groups;
    }
};

} // namespace tl::phys
