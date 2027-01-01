#pragma once
#include "physics/engine/material_column.h"
#include "physics/engine/carbonate.h"
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace tl::phys {

// The ground uses kg solvent and grams of salt per square metre. Here
// each portion owns absolute masses in kg. Nutrition receives solution
// mass including salt. The four passive carbonate tracers are in moles.
struct WaterPortion {
    double waterKg=0, saltKg=0, tempC=20, untreated=0, iceKg=0;
    CarbonateState traces;
    double solvent() const { return waterKg+iceKg; }
    double mass() const { return solvent()+saltKg; }
    double dissolved() const { return std::min(saltKg,waterKg*(columnSolubility*.001)); }
    double salinity() const { return column_detail::salinity(waterKg,1000*dissolved()); }
    double capacityJperK() const {
        return w3d::Cl*waterKg+w3d::Ci*iceKg+1000*column_detail::saltCp*saltKg;
    }
    double heatJ() const {
        return capacityJperK()*tempC-w3d::Lf0*iceKg+1000*column_detail::dissolution*dissolved();
    }
    bool valid() const {
        return waterKg>=0 && iceKg>=0 && saltKg>=0 && std::isfinite(mass()) &&
               tempC>=-100 && tempC<=100 && untreated>=0 && untreated<=1 &&
               (solvent()>0 || untreated==0) && !traces.gas && !traces.calcite &&
               validCarbonate(traces);
    }
    static WaterPortion solution(double kg,double salinity,double c,double untreated){
        const double salt=kg*salinity*.001;
        return {kg-salt,salt,c,untreated};
    }
};

struct WaterVessel {
    // An open carved bowl can be enlarged with staves and a lid.
    uint8_t level=0;
    bool heating=false;
    WaterPortion contents;
    static constexpr double bowlKg=.35, upgradeKg=.60, woodCp=1700;
    double dryKg() const { return level==2 ? bowlKg+upgradeKg : level==1 ? bowlKg : 0.; }
    double nextCost() const { return level==0 ? bowlKg : level==1 ? upgradeKg : 0.; }
    double capacityKg() const { return level==2 ? 1.6 : level==1 ? .50 : 0.; }
    double mass() const { return dryKg()+contents.mass(); }
    double room() const { return std::max(0.,capacityKg()-contents.mass()); }
    double capacityJperK() const { return woodCp*dryKg()+contents.capacityJperK(); }
    double heatJ() const { return woodCp*dryKg()*contents.tempC+contents.heatJ(); }
    bool hasResidue() const {
        const auto& q=contents.traces;
        return contents.mass()>0 || q.dic || q.oxygen || q.calcium || q.alkalinity;
    }
    bool valid() const {
        if(level>2 || !contents.valid() || contents.mass()>capacityKg()+1.e-10 ||
           (heating && !contents.solvent())) return false;
        if(!level) return !hasResidue() && contents.tempC==20;
        if(!contents.solvent()) return true;
        const auto& q=contents;
        const double frost=column_detail::freezingC(columnDissolvedGm2(q.waterKg,1000*q.saltKg)/
                                                   std::max(1e-30,q.waterKg));
        return (!q.waterKg || q.tempC>=frost-1e-7) &&
               (!q.iceKg || q.tempC<=(q.waterKg ? frost : q.saltKg ? column_detail::eutecticC : 0.)+1e-7);
    }

private:
    // Use exactly the same saline liquidus, latent heats and salt rejection
    // as a surface column. The walls supply the fixed matrix heat capacity.
    void equilibrate(double heat){
        auto& q=contents;
        const double total=q.solvent();
        const double cap=woodCp*dryKg()+1000*column_detail::saltCp*q.saltKg+w3d::Ci*total;
        q.tempC=column_detail::equilibrate(heat,cap,total,1000*q.saltKg,q.waterKg);
        q.iceKg=total-q.waterKg;
    }
    // Cross the mixed interval in enthalpy space. Each step uses midpoint
    // heat flux, terminating exactly on the liquid or solid boundary.
    void phase(double& dt,double equilibrium,double k){
        auto& q=contents;
        const double mass=q.solvent(), salt=1000*q.saltKg;
        const double onset=column_detail::freezingC(columnDissolvedGm2(mass,salt)/mass);
        const double end=salt>0 ? column_detail::eutecticC : 0.;
        const double cap=woodCp*dryKg()+column_detail::saltCp*salt;
        const double ice=(cap+w3d::Ci*mass)*end-w3d::Lf0*mass;
        const double liquid=(cap+w3d::Cl*mass)*onset+column_detail::dissolution*columnDissolvedGm2(mass,salt);
        const bool warm=equilibrium>q.tempC;
        if((!q.iceKg && warm) || (!q.waterKg && !warm)) return;
        auto sensible=[&](double to){
            const double tau=capacityJperK()/k;
            const double t=((to-equilibrium)*(q.tempC-equilibrium)>0) ?
                tau*std::log1p((to-q.tempC)/(equilibrium-to)) : dt;
            if(dt<=t){
                q.tempC=std::lerp(q.tempC,equilibrium,-std::expm1(-dt/tau));
                dt=0;
            } else {
                q.tempC=to;
                dt-=t;
            }
        };
        if(!q.iceKg && !warm) sensible(onset);
        if(!q.waterKg && warm) sensible(end);
        const double target=warm ? liquid : ice;
        double heat=heatJ();
        while(dt>0 && (warm ? heat<target : heat>target)){
            const double power=k*(equilibrium-q.tempC);
            if(std::abs(power)<1.e-11){ dt=0; break; }
            double step=std::min(dt,0.04*(cap+w3d::Ci*mass)/k);
            double midpoint=q.waterKg;
            const double t=column_detail::equilibrate(heat+0.5*step*power,cap+w3d::Ci*mass,
                                                       mass,salt,midpoint);
            const double rate=k*(equilibrium-t);
            if(std::abs(rate*step)>=std::abs(target-heat)){
                dt=std::max(0.,dt-(target-heat)/rate);
                heat=target;
            } else {
                dt-=step;
                heat+=step*rate;
            }
            equilibrate(heat);
        }
        if(dt>0){
            q.waterKg=warm ? mass : 0.;
            q.iceKg=warm ? 0. : mass;
            q.tempC=warm ? onset : end;
            if(!warm) sensible(-110.);
        }
    }

public:
    bool craft(double& timber,bool sandbox,double airC){
        const double cost=nextCost();
        if(!valid() || !(cost>0) || !std::isfinite(airC) ||
           (!sandbox && !(timber>=cost && std::isfinite(timber)))) return false;
        const double heat=heatJ()+woodCp*cost*std::clamp(airC,-90.,90.);
        if(!sandbox) timber-=cost;
        ++level;
        equilibrate(heat);
        return true;
    }
    // All or nothing, so a failed collection leaves its source intact.
    bool add(WaterPortion q){
        if(!level || !valid() || !q.valid() || !(q.solvent()>0) || q.mass()>room()+1.e-12)
            return false;
        const double heat=heatJ()+q.heatJ();
        WaterVessel next=*this;
        auto& mix=next.contents;
        mix.untreated=std::lerp(mix.untreated,q.untreated,q.solvent()/(mix.solvent()+q.solvent()));
        mix.waterKg+=q.waterKg;
        mix.iceKg+=q.iceKg;
        mix.saltKg+=q.saltKg;
        mix.traces.addDissolved(q.traces);
        next.equilibrate(heat);
        if(!next.valid()) return false;
        *this=next;
        return true;
    }
    WaterPortion draw(double kg){
        if(!(kg>0 && std::isfinite(kg) && contents.waterKg>0) || !valid()) return {};
        const double heat=heatJ(), dissolved=contents.dissolved();
        const double f=std::min(1.,kg/(contents.waterKg+dissolved));
        WaterPortion q{contents.waterKg*f,dissolved*f,contents.tempC,contents.untreated};
        q.traces=contents.traces.takeDissolved(f);
        contents.waterKg-=q.waterKg;
        contents.saltKg=std::max(0.,contents.saltKg-q.saltKg);
        if(contents.iceKg) equilibrate(heat-q.heatJ());
        if(!contents.solvent()){ contents.untreated=0; heating=false; }
        return q;
    }
    WaterPortion empty(){
        const auto q=contents;
        contents={0,0,q.tempC,0};
        heating=false;
        return q;
    }
    struct Transfer {
        double fireJ=0, airJ=0, vapourKg=0, vapourJ=0;
    };
    // Newton cooling with constant forcing, integrated to boiling. Then
    // only solvent leaves. Precipitation returns heat to saturated liquid.
    Transfer advance(double dt,double airC,double wind,double availableW){
        Transfer out;
        if(!level || !(dt>0 && dt<=86400) ||
           !std::isfinite(dt+airC+wind+availableW) || !valid()) return out;
        if(availableW<=0 || !contents.solvent()) heating=false;
        const double fire=heating ? std::min(1400.,availableW) : 0.;
        const double ambient=std::clamp(airC,-90.,90.);
        const double k=(level==2 && !heating ? .72 : 1.06)*(1+.084*std::clamp(wind,0.,60.));
        const double limit=100., latent=2.257e6;
        const double equilibrium=ambient+fire/k;
        const double before=heatJ(), elapsed=dt;
        if(contents.solvent() && (contents.iceKg || equilibrium<0)) phase(dt,equilibrium,k);
        const double temp=contents.tempC, cap=capacityJperK();
        double next=std::lerp(temp,equilibrium,-std::expm1(-dt*k/cap));
        double boilingTime=0;
        out.fireJ=elapsed*fire;
        if(fire>0 && equilibrium>limit && next>=limit){
            const double warm=std::max(0.,cap/k*std::log1p((limit-temp)/(equilibrium-limit)));
            boilingTime=std::max(0.,dt-warm);
            const double power=fire-k*(limit-ambient);
            const double energy=boilingTime*power;
            const double free=std::max(0.,contents.waterKg-contents.saltKg*1000/columnSolubility);
            const double net=latent-column_detail::dissolution*columnSolubility;
            const double boiled=std::min(free,energy/latent);
            out.vapourKg=std::min(contents.waterKg,boiled+std::max(0.,energy-boiled*latent)/net);
            out.vapourJ=out.vapourKg*(latent+w3d::Cl*limit);
            contents.waterKg-=out.vapourKg;
            next=limit;
            if(!contents.waterKg){
                const double used=warm+(boiled*latent+std::max(0.,out.vapourKg-boiled)*net)/power;
                out.fireJ-=std::max(0.,dt-used)*fire;
                const double cooling=k*(level==2 ? .72/1.06 : 1.);
                next=std::lerp(limit,ambient,-std::expm1(-std::max(0.,dt-used)*cooling/capacityJperK()));
                heating=false;
            }
        }
        contents.tempC=next;
        out.airJ=before+out.fireJ-heatJ()-out.vapourJ;
        // A gameplay quality meter. Reheating never removes salt.
        if(!contents.solvent()) contents.untreated=0;
        else if(boilingTime>0) contents.untreated*=std::exp(-boilingTime/4.);
        return out;
    }
};

// Two-stage gameplay response to low-quality supplies. Integrate both
// stages analytically so a time skip cannot bypass the symptoms.
struct Illness {
    double onset=0, severity=0;
    bool valid() const { return onset>=0 && severity>=0 && onset+severity<=1+1.e-10; }
    void expose(double amount){
        if(amount>0 && std::isfinite(amount))
            onset+=std::max(0.,1-onset-severity)*(-std::expm1(-amount));
    }
    double advance(double dt){
        if(!(dt>0 && std::isfinite(dt))) return 0;
        constexpr double delay=75, recovery=820;
        const double a=-std::expm1(-dt/delay), b=-std::expm1(-dt/recovery);
        const double previous=severity;
        const double transit=onset*(a-b)*(recovery/(recovery-delay));
        const double passed=onset*a;
        onset-=passed;
        severity=previous*(1-b)+transit;
        return std::max(0.,(passed-transit+previous*b)*recovery);
    }
};
} // namespace tl::phys
