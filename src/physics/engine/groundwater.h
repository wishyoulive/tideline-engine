#pragma once

#include "physics/engine/material_column.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace tl::phys {

// Vertically integrated, unconfined aquifer following a shallow rock floor.
// Stores are per horizontal square metre. Salt is dissolved mass in grams,
// water is solvent mass in kg. Enthalpy includes the heat of dissolution.
// Face fluxes are computed from one time level, then applied in pairs.
struct Groundwater {
    static constexpr double thickness=4, interval=0.5;
    struct Parcel {
        double water=0, salt=0, heat=0;
        double capacity() const { return water*w3d::Cl+salt*column_detail::saltCp; }
        double temperature(double fallback) const {
            return capacity()>1e-9 ? (heat-salt*column_detail::dissolution)/capacity() : fallback;
        }
        double salinity() const { return water>0 ? salt/(water+salt*0.001) : 0; }
        static Parcel liquid(double water,double salt,double temp){
            Parcel p{water,salt};
            p.heat=temp*p.capacity()+column_detail::dissolution*salt;
            return p;
        }
        Parcel fraction(double f) const { return {water*f,salt*f,heat*f}; }
        void add(const Parcel& p){water+=p.water; salt+=p.salt; heat+=p.heat;}
        void remove(const Parcel& p){water-=p.water; salt-=p.salt; heat-=p.heat;}
    };
    struct State {
        std::vector<Parcel> cells;
        double elapsed=0;
        // Domain integrals in kg, g, J. Sea exchange is positive inland.
        Parcel sea, springs, recharge, uptake;
        double transpiredKg=0,latentJ=0,sedimentHeatJ=0;
    } state;
    struct Medium { double porosity,conductivity; };
    static Medium medium(ColumnMaterial m){
        // Effective saturated horizontal permeability at this scale in m/s.
        switch(m){
            case ColumnMaterial::Rock: return {0.055,0.000006};
            case ColumnMaterial::Soil: return {0.37,0.000044};
            case ColumnMaterial::Water:
            case ColumnMaterial::Sand: return {0.32,0.00072};
        }
        return {0.32,0.00072};
    }
    static double solute(double water,double gramsPerKg){
        const double s=std::clamp(gramsPerKg,0.,200.);
        return water*s/(1-s*0.001);
    }
    static double waterDepth(const Parcel& p,ColumnMaterial m){
        return thickness-p.water/(1000*medium(m).porosity);
    }
    static bool valid(const Parcel& p){
        return p.water>=0 && p.water<1e5 && p.salt>=0 && p.salt<1e7 &&
               std::isfinite(p.heat) && (p.capacity()>1e-9 ?
               p.temperature(0)>-273.15 && p.temperature(0)<1500 : std::abs(p.heat)<1e-4);
    }
    bool enabled() const { return !state.cells.empty(); }
    template<class Grid>
    void initialize(const Grid& g,double tide,double salinity,double moisture){
        state={};
        state.cells.resize(Grid::count);
        for(int i=0;i<Grid::count;++i){
            auto m=medium(g.substrate[i]);
            double height=g.terrain[i]-tide;
            double depth=std::clamp(height*0.42+(1-std::clamp(moisture,0.,1.))*0.55,0.,thickness-0.20);
            double water=(thickness-depth)*1000*m.porosity;
            double brackish=salinity*std::exp(-std::max(0.,height)*3.6);
            state.cells[i]=Parcel::liquid(water,solute(water,brackish),g.columns[i].deepC);
        }
    }
    void drain(int k,double water,double salt,double temp,double area){
        const auto q=Parcel::liquid(water,salt,temp);
        state.cells[k].add(q);
        state.recharge.add(q.fraction(area));
    }
    // Remove solvent only. Salt rejection at roots concentrates the brine.
    template<class Grid>
    double withdraw(Grid& g,int k,double requestedKg){
        constexpr double area=Grid::dx*Grid::dx;
        auto& p=state.cells[k];
        auto& c=g.cells[k];
        double temp=g.columns[k].deepC;
        double soil=std::min(c.soil,std::max(0.,requestedKg)/area);
        double deep=std::min(p.water,std::max(0.,requestedKg/area-soil));
        c.soil-=soil;
        const auto fromGround=Parcel::liquid(deep,0,p.temperature(temp));
        p.remove(fromGround);
        state.uptake.add(fromGround.fraction(area));
        state.uptake.add(Parcel::liquid(soil*area,0,temp));
        return (soil+deep)*area;
    }

    template<class Grid,bool Chemistry=false>
    void advance(Grid& g,const typename Grid::Forcing& f,double dt){
        if(!enabled() || !(dt>0)) return;
        state.elapsed+=dt;
        while(state.elapsed+1e-10>=interval){
            state.elapsed=std::max(0.,state.elapsed-interval);
            step<Grid,Chemistry>(g,f);
        }
    }

private:
    struct Flow { double head, wet, k; Parcel delta; };
    std::vector<Flow> scratch;
    template<class Grid,bool Chemistry>
    void step(Grid& g,const typename Grid::Forcing& f){
        using namespace column_detail;
        constexpr double area=Grid::dx*Grid::dx;
        auto& store=state.cells;
        scratch.resize(Grid::count);
        for(int i=0;i<Grid::count;++i){
            auto m=medium(g.substrate[i]);
            double wet=store[i].water/(1000*m.porosity);
            scratch[i]={g.terrain[i]-thickness+wet,wet,m.conductivity,{}};
        }
        // Dupuit approximation. Use the common saturated thickness above
        // the higher bedrock floor and a harmonic interface conductivity.
        auto face=[&](int a,int b){
            const double diff=scratch[a].head-scratch[b].head;
            if(diff==0) return;
            if(diff<0) std::swap(a,b);
            auto& from=scratch[a];
            auto& to=scratch[b];
            double contact=std::min(from.wet,to.wet+std::abs(diff));
            if(contact<=0) return;
            double K=2*from.k*to.k/(from.k+to.k);
            double kg=1000*interval*K*contact*std::abs(diff)/area;
            // Each donor can be visited by at most four faces. Retain a
            // small positive volume even at a discontinuous excavation.
            const double fraction=std::min(0.24,kg/store[a].water);
            auto q=store[a].fraction(fraction);
            if constexpr(Chemistry) g.carbonate.template face<true>(a,b,fraction);
            from.delta.remove(q);
            to.delta.add(q);
        };
        for(int j=0;j<Grid::nz;++j) for(int i=0;i<Grid::nx;++i){
            int k=j*Grid::nx+i;
            if(i+1<Grid::nx) face(k,k+1);
            if(j+1<Grid::nz) face(k,k+Grid::nx);
        }
        for(int i=0;i<Grid::count;++i){
            auto& p=store[i];
            p.add(scratch[i].delta);
            if constexpr(Chemistry) g.carbonate.template apply<true>(i);
            auto& column=g.columns[i];
            auto& c=g.cells[i];
            const auto mat=g.substrate[i];
            const auto ground=column_detail::medium(mat);
            const auto m=medium(mat);
            const double depth=waterDepth(p,mat);
            if(g.terrain[i]<f.tide){
                const double pressure=f.tide-g.terrain[i]+depth;
                // A flooded bed exchanges with a fixed-head ocean. The
                // sea level sets the pressure gradient across the bed, but
                // the pore volume cannot exceed full saturation.
                const double head=std::clamp(pressure,-1.,1.);
                const double rate=1000*m.conductivity*interval*head;
                if(depth<0 && p.water>0){
                    const double excess=-depth*1000*m.porosity;
                    const double fraction=std::min(0.25,excess/p.water);
                    auto q=p.fraction(fraction);
                    if constexpr(Chemistry) g.carbonate.spring(i,fraction,true);
                    p.remove(q);
                    state.sea.remove(q.fraction(area));
                } else if(rate>0 && depth>0){
                    const double kg=std::min(rate,depth*1000*m.porosity);
                    const auto q=Parcel::liquid(kg,solute(kg,f.salinity),f.boundary.seaC);
                    if constexpr(Chemistry) g.carbonate.seaFill(i,q.water,q.salt,f.boundary.seaC);
                    p.add(q);
                    state.sea.add(q.fraction(area));
                }
            } else if(depth<0 && p.water>0){
                double kg=std::min(-depth*1000*m.porosity,1000*m.conductivity*interval);
                const double fraction=std::min(0.25,kg/p.water);
                auto q=p.fraction(fraction);
                if constexpr(Chemistry) g.carbonate.spring(i,fraction,false);
                p.remove(q);
                state.springs.add(q.fraction(area));
                const double h=skinEnergy(ground,c,column.surfaceC)+q.heat;
                c.water+=q.water;
                c.salt+=q.salt;
                column.surfaceC=(h+w3d::Lf0*c.snow-dissolution*columnDissolvedGm2(c.water,c.salt)) /
                                (skinCapacity(ground,c)+w3d::Cl*c.water+w3d::Ci*c.snow);
                g.image[i].liquid=float(c.water);
                g.image[i].crust=float(std::max(0.,c.salt-columnSolubility*c.water));
                auto b=f.boundary;
                b.marine=false;
                g.updateProperties(i,b);
            }
            if(f.thermodynamic && p.capacity()>1e-9){
                double deep=deepCapacity(ground,c);
                double delta=column.deepC-p.temperature(column.deepC);
                double heat=delta*std::min(interval*2.0,1/(1/deep+1/p.capacity()));
                column.deepC-=heat/deep;
                p.heat+=heat;
                state.sedimentHeatJ+=heat*area;
            }
        }
    }
};

} // namespace tl::phys
