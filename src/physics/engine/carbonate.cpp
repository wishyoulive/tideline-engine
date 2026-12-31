#include "physics/engine/carbonate.h"
#include "physics/engine/oxygen.h"
#include "physics/universal.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace tl::phys {
namespace {
constexpr double R = Constants::kB*Constants::NA;
constexpr double atm = 101325;
constexpr double density = 1000; // kg/m³, Boussinesq convention used by the water grid
constexpr double calciteVolume = 36.9e-6; // m³/mol
constexpr double ln10 = 2.302585092994045684;
constexpr double minFilm = 1e-6; // kg/m², 1 nm at the grid density
constexpr double kcal = 4184;

bool valid(const CarbonateForcing& f) {
    return f.waterKgM2>=0 && f.waterKgM2<=1e6 && f.salinity>=0 && f.salinity<=300 &&
           f.tempC>-273.15 && f.tempC<=1500 && f.capacityJm2K>=0 && f.capacityJm2K<=1e15 &&
           (f.grainDiameterM==0 || (f.grainDiameterM>=1e-9 && f.grainDiameterM<=1e6)) &&
           f.gasTransferMs>=0 && f.gasTransferMs<=100 && f.co2Pa>=0 && f.co2Pa<=1e7 &&
           f.respired>=0 && f.respired<=1e8 &&
           (f.airDepthM==0 || (f.airDepthM>=1e-9 && f.airDepthM<=1e6));
}

double solutionMass(const CarbonateForcing& f) {
    return f.waterKgM2/(1-f.salinity*0.001);
}

double power10(double x) { return std::exp(ln10*x); }

// Equilibrium constants at surface pressure, mol/kg solution and total pH.
// Formula sources, validity intervals and concentrated-film policy are in
// docs/CARBONATE.md. The low-salinity limit includes pure water.
struct Equilibrium {
    double k1,k2,kw,kb,boron,ksp,henry,freeFraction,fluoride=0,kHF=1;
    bool limited;

    Equilibrium(double tempC,double salinity) {
        const double t=273.15+std::clamp(tempC,0.,40.);
        const double s=std::min(44.,salinity);
        limited = s!=salinity || tempC<0 || tempC>40;
        const double x=std::sqrt(s), inv=1/t, l=std::log(t), y=t/100;
        // Weiss (1974), Henry solubility converted from atm to Pa.
        henry=std::exp(-60.2409+93.4517/y+23.3585*std::log(y)
                       +s*(0.023517+y*(-0.023656+0.0047036*y)))/atm;
        // Waters, Millero & Woosley (2014), corrected total-scale fits.
        double p1=-126.34048+6320.813*inv+19.568224*l
                       +x*(13.568513-539.2304*inv-2.0901396*l)
                       +s*(0.031645-5.635*inv-5.3834e-5*s);
        double p2=-90.18333+5143.692*inv+14.613358*l
                       +x*(21.389248-787.3736*inv-3.3773006*l)
                       +s*(0.12452358-19.84233*inv-3.7447e-4*s);
        if(salinity>s) {
            // Continuous extension by measured changes in brine pK from
            // S=44 to S=100 (Papadimitriou et al., 2018). Hold the other
            // conditional ion constants at their last marine values.
            const double b=std::min(100.,salinity), ds=b-s, dx=std::sqrt(b)-x;
            const double tb=std::min(t,298.15), logb=std::log(tb);
            p1+=dx*(6.14528-622.886/tb-0.666812*logb)
                 +ds*(-0.127714+29.714/tb+7.396e-5*(b+s));
            p2+=dx*(27.557655-1014.819/tb-4.4630415*logb)
                 +ds*(0.154922-14.35223/tb-2.48396e-4*(b+s));
            // Additional NaCl salting-out relative to the Weiss endpoint.
            const double m=salinity/(1-0.001*salinity), m0=s/(1-0.001*s);
            henry*=power10(-(0.126-0.00115*(t-273.15))*(m-m0)/58.44277);
        }
        k1=power10(-p1);
        k2=power10(-p2);
        // Mucci (1983), including the pure calcite-water term.
        ksp=power10(-171.9065-0.077993*t+2839.319*inv+71.595*l/ln10
                     +x*(-0.77712+0.0028426*t+178.34*inv)+s*(-0.07711+0.0041249*x));

        boron=0.000416*salinity/35;
        kb=1;
        freeFraction=1;
        if(s>0) {
            // Dickson (1990), total-scale boric acid.
            kb=std::exp((-8966.9-2890.53*x+s*(-77.942+1.728*x-0.0996*s))*inv
                         +148.0248+137.1942*x+1.62142*s
                         -(24.4344+25.085*x+0.2474*s)*l+0.053105*x*t);
            // Convert the seawater scale to total H. The extra acid charge
            // includes HF, while the kinetic law uses free hydrogen.
            const double w=1-0.001005*s, i=0.019924*s/w, u=std::sqrt(i);
            const double ks=w*std::exp(-4276.1*inv+141.328-23.093*l
                           +u*(324.57-13856*inv-47.986*l)
                           +i*(35474*inv-771.54+114.723*l+inv*(1776*i-2698*u)));
            const double kf=w*std::exp(1590.2*inv-12.641+1.525*u);
            const double chlorinity=s/1.80655;
            freeFraction=1/(1+chlorinity*(0.14/96.062)/ks);
            kHF=kf/freeFraction;
            fluoride=chlorinity*(0.000067/18.998);
        }
        // Millero (1995), divided by [H]SWS/[H]total.
        kw=std::exp(148.9802-13847.26*inv-23.6521*l
                    +x*(-5.977+118.67*inv+1.0495*l)-0.01615*s)/(1+fluoride/kHF);
    }
};

// Solve total alkalinity in one positive variable. The derivative with
// respect to -ln(h) is the sum of the charge variances and water terms.
// Every term in this buffer capacity is non-negative.
struct Ions {
    double h=0,co2=0,bicarbonate=0,carbonate=0,oh=0,borate=0,hf=0;
    double alpha0=0,alpha2=0,mean=0,beta=0,residual=0;
};

double guess(const Equilibrium& k,double k1,double c,double a) {
    if(a<=std::sqrt(k.kw)) {
        const double b=k1-a;
        return std::max(std::sqrt(k.kw),0.5*(std::sqrt(b*b+4*(k1*c+k.kw))-k1-a));
    }
    // Carbonate-only quadratic. Use the conjugate when the radical and
    // linear terms would almost cancel. The water term bounds alkaline h.
    if(a<2*c) {
        const double b=k1*(a-c), d=k1*k.k2*(2*c-a);
        const double disc=std::sqrt(b*b+4*a*d);
        return std::max(k.kw/a,b>0 ? 2*d/(b+disc) : (disc-b)/(2*a));
    }
    const double excess=a-2*c;
    return 2*k.kw/(excess+std::sqrt(excess*excess+4*k.kw));
}

Ions balance(const Equilibrium& k,double k1,double c,double a,double h=0) {
    Ions z;
    double low=0,high=2*c+std::abs(a)+1;
    if(!(h>0 && h<high)) h=guess(k,k1,c,a);
    for(int step=0;step<60;++step) {
        const double denom=1/(h*h+k1*(h+k.k2));
        const double f0=h*h*denom, f1=k1*h*denom, f2=k1*k.k2*denom;
        const double b=k.kb/(k.kb+h);
        z.h=h;
        z.alpha0=f0; z.alpha2=f2; z.mean=f1+2*f2;
        z.co2=c*f0; z.bicarbonate=c*f1; z.carbonate=c*f2;
        z.borate=k.boron*b;
        z.oh=k.kw/h;
        const double hf=h/(k.kHF+h);
        z.hf=k.fluoride*hf;
        z.residual=z.bicarbonate+2*z.carbonate+z.borate+z.oh-h-z.hf-a;
        z.beta=c*(f1*(f0+f2)+4*f0*f2)+z.borate*(1-b)+z.oh+h+z.hf*(1-hf);
        if(std::abs(z.residual)<=2e-14*(z.beta+std::abs(a))+2e-20) return z;

        if(z.residual>0) low=h;
        else high=h;
        // Newton in h for increasing h and 1/h for decreasing h. The
        // reciprocal coordinate avoids crossing zero on an alkaline step.
        const double correction=z.residual/z.beta;
        const double trial=correction>0 ? h*(1+correction) : h/(1-correction);
        h=trial>low && trial<high ? trial : std::sqrt(low*high);
        if(h<=0) h=0.5*high;
    }
    return {}; // nonconvergence is never committed
}

CarbonateSpeciation speciation(const Equilibrium& k,const Ions& z,double calcium,double mass) {
    if(!(z.h>0)) return {};
    CarbonateSpeciation w;
    w.valid=w.wet=true;
    w.limited=k.limited;
    w.hydrogen=z.h; w.hydroxide=z.oh; w.borate=z.borate; w.hf=z.hf;
    w.pH=-std::log(z.h)/ln10;
    w.co2=z.co2; w.bicarbonate=z.bicarbonate; w.carbonate=z.carbonate;
    w.pCO2Pa=z.co2/k.henry;
    w.omega=calcium*z.carbonate/k.ksp;
    w.chargeError=z.residual*mass;
    return w;
}

// Unit conversions for the USGS PHREEQC calcite rate law (PWP form).
// A monodisperse, exposed grain inventory has area 6*volume/diameter.
// No homogeneous nucleation or reaction on an unexposed substrate.
struct Surface {
    double acid,carbonic,water;
    Surface(const CarbonateForcing& f,double solid,double dt,double mass,const Equilibrium& k) {
        const double area=6*calciteVolume*solid/f.grainDiameterM;
        const double t=273.15+std::clamp(f.tempC,0.,40.);
        const double scale=10*area*dt/mass; // mmol/(cm² s) -> mol/(m² s)
        acid=scale*power10(0.198-444/t)*k.freeFraction;
        carbonic=scale*power10(2.84-2177/t);
        // Same solvent activity approximation as the host material column.
        const double ratio=f.salinity/(1-f.salinity*0.001);
        const double aw=std::max(0.,1-ratio*(0.00050+0.000000515*ratio));
        water=scale*aw*power10(t<=298.15 ? -5.86-317/t : -1.1-1737/t);
    }
};

// Backward Euler gas balance can be eliminated analytically. Extra carbon
// carried by the gas film changes the effective K1, leaving a scalar mineral
// extent solve, including when the headspace is finite.
struct Transfer {
    double buffer=0,incoming=0,aqueous=1;

    Transfer(const CarbonateState& s,const CarbonateForcing& f,const Equilibrium& k,
             double dt,double mass) {
        if(f.gasTransferMs==0) return;
        const double flow=f.gasTransferMs*density*dt;
        if(f.airDepthM>0) {
            const double head=flow*k.henry*R*(f.tempC+273.15)/f.airDepthM;
            buffer=(flow/mass)/(1+head);
            incoming=(s.gas/mass)*(head/(1+head));
        } else {
            buffer=flow/mass;
            incoming=buffer*k.henry*f.co2Pa;
        }
        aqueous=1/(1+buffer);
    }
};

struct Extent {
    Ions ions{};
    double amount=0;
};

// Extents here are mol/kg of solution. At fixed gas forcing the charge
// constraint gives d(-ln h)/d(extent) = (2 - mean anion charge)/beta.
Extent exchange(const CarbonateState& s,const CarbonateForcing& f,double dt,
                const Equilibrium& k,const Transfer& gas,double mass,const Ions& start) {
    const double carbon=(s.dic+f.respired)/mass+gas.incoming, alk=s.alkalinity/mass, ca=s.calcium/mass;
    const double k1=k.k1*gas.aqueous;
    Extent e;
    e.ions=gas.buffer==0 && !f.respired ? start : balance(k,k1,carbon,alk,start.h);
    e.ions.co2*=gas.aqueous;
    if(s.calcite==0 || f.grainDiameterM==0) return e;
    Surface surface(f,s.calcite,dt,mass,k);
    double low=-std::min(carbon,ca), high=s.calcite/mass;
    for(int step=0;step<80;++step) {
        const Ions& z=e.ions;
        if(!(z.h>0)) return {};
        const double d=e.amount, calcium=ca+d;
        const double omega=calcium*z.carbonate/k.ksp;
        const double root=std::cbrt(omega);
        const double undersaturation=1-root*root;
        const double forward=surface.acid*z.h+surface.carbonic*z.co2+surface.water;
        const double residual=d-forward*undersaturation;
        // When omega is within solver precision of one, the error of
        // 1 - omega^(2/3) scales with the forward rate, not the net flux.
        if(std::abs(residual)<2e-18+2e-13*std::abs(d)+6e-14*forward ||
           (d==high && residual<=0) || (d==low && residual>=0)) return e;
        if(residual>0) high=d;
        else low=d;
        if(high-low<=4e-16*std::max(std::abs(high),std::abs(low))) return e;

        const double slope=(2-z.mean)/z.beta;
        const double dc=z.alpha2+z.carbonate*(2-z.mean)*slope;
        const double domega=(z.carbonate+calcium*dc)/k.ksp;
        const double dforward=surface.carbonic*(z.alpha0*gas.aqueous-z.co2*z.mean*slope)
                              -surface.acid*z.h*slope;
        const double deriv=1-dforward*undersaturation+(root>0 ? (2./3)*forward*domega/root : 0);
        double next=deriv>0 ? d-residual/deriv : 0.5*(low+high);
        if(next==d) return e;
        if(next<=low || next>=high) {
            if(next>=high && high==s.calcite/mass && d!=high) next=high;
            else next=0.5*(low+high);
        }
        if(next==d) return e;
        const double delta=(next-d)*slope;
        const double guessH=std::abs(delta)<0.5 ? z.h/(1+delta) : 0;
        e.amount=next;
        e.ions=balance(k,k1,carbon+next,alk+2*next,guessH);
        e.ions.co2*=gas.aqueous;
    }
    return {};
}

// Reference enthalpies relative to gaseous CO2, liquid water, free calcium,
// H+ and undissociated boric acid. Chemical potential offsets cancel by
// conservation of carbon and Ca. Bound sulfate and fluoride heat is omitted.
constexpr double solidH=(3.15+0.962)*kcal;
double solutionH(const Ions& z) {
    return kcal*(-4.776*z.co2+(0.962-3.561)*z.bicarbonate+0.962*z.carbonate
                 +3.224*z.borate)+56400*z.oh;
}

} // namespace

CarbonateState CarbonateState::takeDissolved(double fraction) noexcept {
    if(!(fraction>0) || !std::isfinite(fraction)) return {};
    const double f=std::min(1.,fraction);
    CarbonateState parcel{dic*f,alkalinity*f,calcium*f};
    parcel.oxygen=oxygen*f;
    dic-=parcel.dic;
    alkalinity-=parcel.alkalinity;
    calcium-=parcel.calcium;
    oxygen-=parcel.oxygen;
    return parcel;
}

void CarbonateState::addDissolved(const CarbonateState& p) noexcept {
    dic+=p.dic; alkalinity+=p.alkalinity; calcium+=p.calcium; oxygen+=p.oxygen;
}

bool validCarbonate(const CarbonateState& s) noexcept {
    return s.dic>=0 && s.dic<=1e8 && std::abs(s.alkalinity)<=2e8 &&
           s.calcium>=0 && s.calcium<=1e8 && s.calcite>=0 && s.calcite<=1e8 &&
           s.gas>=0 && s.gas<=1e8 && s.oxygen>=0 && s.oxygen<=1e8;
}

CarbonateSpeciation inspectCarbonate(const CarbonateState& s,const CarbonateForcing& f) noexcept {
    if(!validCarbonate(s) || !valid(f)) return {};
    if(f.waterKgM2<minFilm) return {.valid=true};
    const double mass=solutionMass(f);
    Equilibrium k(f.tempC,f.salinity);
    return speciation(k,balance(k,k.k1,s.dic/mass,s.alkalinity/mass),s.calcium/mass,mass);
}

double carbonateChemicalJm2(const CarbonateState& s,const CarbonateForcing& f) noexcept {
    if(!validCarbonate(s) || !valid(f)) return 0;
    const double stored=s.calcite*solidH+s.oxygen*DissolvedOxygen::dissolvedJ;
    if(f.waterKgM2<minFilm) return stored;
    const double mass=solutionMass(f);
    Equilibrium k(f.tempC,f.salinity);
    return stored+mass*solutionH(balance(k,k.k1,s.dic/mass,s.alkalinity/mass));
}

CarbonateFlux advanceCarbonate(CarbonateState& s,const CarbonateForcing& f,double dt) noexcept {
    if(!validCarbonate(s) || !valid(f) || !(dt>=0 && dt<=1e9) || f.respired>s.oxygen ||
       (f.respired && (!dt || f.waterKgM2<minFilm))) return {};
    CarbonateFlux out;
    out.tempC=f.tempC;
    if(f.waterKgM2<minFilm) {
        out.water.valid=true;
        return out;
    }
    const double mass=solutionMass(f);
    Equilibrium k(f.tempC,f.salinity);
    const Ions start=balance(k,k.k1,s.dic/mass,s.alkalinity/mass);
    if(!(start.h>0)) return {};
    if(!dt || (!f.respired && !f.gasTransferMs && (!s.calcite || !f.grainDiameterM))) {
        out.water=speciation(k,start,s.calcium/mass,mass);
        return out;
    }

    Transfer gas(s,f,k,dt,mass);
    Extent e=exchange(s,f,dt,k,gas,mass,start);
    if(!(e.ions.h>0)) return {};
    const double d=std::clamp(e.amount*mass,-s.calcium,s.calcite);
    const double old=s.dic+f.respired+d;
    // With very large transfer velocities use the final species sum to
    // avoid subtracting nearly identical influx and efflux terms.
    const double uptake=gas.buffer>1 ?
        mass*(e.ions.co2+e.ions.bicarbonate+e.ions.carbonate)-old :
        mass*(gas.incoming-gas.buffer*e.ions.co2);
    double q=std::max(-old,uptake);
    if(f.airDepthM>0) q=std::min(q,s.gas);
    CarbonateState next{std::max(0.,old+q),s.alkalinity+2*d,s.calcium+d,s.calcite-d,
                        f.airDepthM>0 ? s.gas-q : s.gas,s.oxygen-f.respired};
    if(!validCarbonate(next)) return {};
    out.absorbed=q; out.dissolved=d;

    // Re-equilibrate the endpoint at its final sensible temperature.
    // Exchange coefficients use the start temperature. Heat uses both
    // endpoints, including acid/base redistribution and water ionization.
    const double initial=solutionH(start);
    Ions end=e.ions;
    const double ca=next.calcium/mass;
    for(int step=0;;++step) {
        // The end state already includes hydration of the respired CO₂.
        // Debit both reactants using the same gas reference as solutionH.
        out.reactionJm2=(solutionH(end)-initial)*mass-solidH*d-
                        f.respired*(DissolvedOxygen::organicJ+DissolvedOxygen::dissolvedJ);
        out.heatJm2=-out.reactionJm2;
        out.sensibleJm2=f.capacityJm2K*(out.tempC-f.tempC);
        out.bathJm2=f.capacityJm2K==0 ? out.heatJm2 : 0;
        out.energyErrorJm2=out.sensibleJm2+out.bathJm2+out.reactionJm2;
        const double updated=f.capacityJm2K>0 ? f.tempC+out.heatJm2/f.capacityJm2K : f.tempC;
        // The equilibrium fits operate in kelvins. Below this resolution
        // a fixed-point iteration can alternate between adjacent doubles.
        constexpr double eps=std::numeric_limits<double>::epsilon();
        if(updated==out.tempC || std::abs(out.energyErrorJm2)<1e-10 ||
           (step>=2 && std::abs(updated-out.tempC)<2*eps*(273.15+f.tempC))) break;
        if(step>=12 || !(updated>-273.15 && updated<=1500)) return {};
        out.tempC=updated;
        k=Equilibrium(updated,f.salinity);
        end=balance(k,k.k1,next.dic/mass,next.alkalinity/mass,end.h);
        if(!(end.h>0)) return {};
    }

    out.water=speciation(k,end,ca,mass);
    out.carbonError=(next.dic-s.dic)+(next.calcite-s.calcite)+
                    (f.airDepthM>0 ? next.gas-s.gas : -q)-f.respired;
    out.calciumError=(next.calcium-s.calcium)+(next.calcite-s.calcite);
    out.alkalinityError=(next.alkalinity-s.alkalinity)-2*(next.calcium-s.calcium);
    s=next;
    return out;
}

CarbonateState carbonateRain(double water,double tempC,double pressure) noexcept {
    if(!(water>0 && water<=1e6 && tempC>-273.15 && tempC<=1500 &&
         pressure>=0 && pressure<=1e7)) return {};
    Equilibrium k(tempC,0);
    const double co2=k.henry*pressure, x=k.k1*co2;
    double h=std::sqrt(x+k.kw);
    for(int i=0;i<3;++i) h=std::sqrt(x+k.kw+2*k.k2*x/h);
    return {water*(co2+x/h*(1+k.k2/h)),0,0};
}

CarbonateState carbonateSeawater(double water,double salinity) noexcept {
    if(!(water>0 && water<=1e6 && salinity>0 && salinity<=300)) return {};
    const double scale=water/(1-0.001*salinity)*salinity/35;
    return {0.002*scale,0.0023*scale,(0.02128/40.087)*(35/1.80655)*scale};
}

double carbonateGasTransfer(double windMs,double tempC,double salinity) noexcept {
    if(!(windMs>0 && windMs<=200) || !std::isfinite(tempC+salinity)) return 0;
    const double t=std::clamp(tempC,0.,35.);
    const double fresh=1923.6+t*(-125.06+t*(4.3773+t*(-0.085681+0.00070284*t)));
    const double sea=2116.8+t*(-136.25+t*(4.7353+t*(-0.092307+0.0007555*t)));
    const double sc=fresh+(sea-fresh)*std::clamp(salinity/35,0.,1.);
    return 0.251*windMs*windMs*std::sqrt(660/sc)/360000; // cm/hour -> m/s
}

} // namespace tl::phys
