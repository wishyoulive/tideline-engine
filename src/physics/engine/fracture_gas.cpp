#include "physics/engine/fracture_gas.h"
#include "physics/engine/weather3d.h"
#include "world/rock_aggregate.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {
namespace {
using w3d::kPi, w3d::Rd, w3d::Cpd, w3d::Cvd, w3d::Cl, w3d::T0C;
constexpr double saltCp=860, stoneCp=800; // J/(kg K)
constexpr double saltVolume=0.00028;      // dilute, partial specific volume m³/kg
constexpr double muAir=1.82e-5, muWater=1.05e-3, tension=0.073;
constexpr double maxLiquid=0.9999; // residual gas prevents disappearance of a phase
constexpr double sq(double a){ return a*a; }
constexpr double cube(double a){ return a*a*a; }
constexpr double liquidM3(double water,double salt){
    return water/w3d::WaterDensity+salt*saltVolume;
}
constexpr double heatCapacity(double gas,double water,double salt){
    return gas*Cvd+water*Cl+salt*saltCp;
}
double sphere(double r){ return 4*kPi/3*cube(r); }
double overlap(double r,double s,double d){
    if(d>=r+s) return 0;
    if(d<=std::abs(r-s)) return sphere(std::min(r,s));
    return kPi*sq(r+s-d)*(d*d+2*d*(r+s)-3*sq(r-s))/(12*d);
}
double brineDensity(double salinity){
    double salt=std::clamp(0.001*salinity,0.,0.25);
    return 1/liquidM3(1-salt,salt);
}
// Isentropic discharge into the lower-pressure reservoir. The critical
// ratio caps the mass flux when the throat becomes sonic.
double apertureGas(double upstream,double downstream,double T,double area){
    constexpr double gamma=Cpd/Cvd;
    static const double critical=std::pow(2/(gamma+1),gamma/(gamma-1));
    double ratio=std::max(critical,downstream/upstream);
    double term=std::pow(ratio,2/gamma)*(1-std::pow(ratio,(gamma-1)/gamma));
    return area*upstream*std::sqrt((2*gamma/(gamma-1))*std::max(0.,term)/(Rd*T));
}
} // namespace

double FractureGas::Cell::liquid() const { return liquidM3(water,salt); }
double FractureGas::Cell::freeVolume() const { return volume-liquid(); }
double FractureGas::Cell::capacity() const { return wall+heatCapacity(air,water,salt); }
double FractureGas::Cell::pressure() const { return volume>0 ? air*Rd*kelvin/freeVolume() : 0; }
double FractureGas::Cell::wet() const { return volume>0 ? liquid()/volume : 0; }

void FractureGas::Cell::receive(double gas,double solvent,double brine,double energy){
    air+=gas;
    water+=solvent;
    salt+=brine;
    // Update a temperature increment to avoid subtracting two large solid
    // energies when a very small amount of gas crosses a joint.
    kelvin+=(energy-heatCapacity(gas,solvent,brine)*kelvin)/capacity();
}

void FractureGas::geometry(const RockRec& r,const MaterialRec& material){
    *this={};
    const auto& a=r.radiiRot;
    if(!(a.x>0 && a.y>0 && a.z>0 && r.mass.x>0 && r.mass.y>0)) return;
    const double jac=double(a.x)*a.y*a.z, radius=std::cbrt(jac);
    const double phi=std::clamp(double(r.mass.w),0.,0.75);
    const double ref=std::clamp(double(material.p[0].w),1e-6,0.75);
    // Scale the lithology permeability by the actual connected porosity.
    double perm=std::max(0.f,material.p[1].x)*cube(phi/ref)*sq((1-ref)/(1-phi));
    Cell& m=cells[0];
    m.volume=r.mass.x*phi;
    m.wall=stoneCp*r.mass.y;
    m.lower=m.portLow=std::clamp(double(r.pad[0].x),double(r.centerRad.y)-a.y,double(r.centerRad.y));
    m.upper=m.portHigh=double(r.centerRad.y)+a.y;
    exterior=4*kPi*radius*radius*(m.upper-m.lower)/(2*a.y);
    m.path=perm*exterior/(0.5*radius);
    // A capillary bundle of tortuosity two gives k = phi r² / 16.
    double throat=perm>0 ? std::sqrt(16*perm/phi) : 0;
    const int cuts=std::clamp(int(r.pad[0].z),0,15);
    for(int k=1;k<=cuts;++k){
        auto cut=r.pad[k];
        double width=radius*cut.w;
        // A residual grain-scale slit conducts in parallel with intact
        // rock. The cubic law is integrated over the width of the cut.
        double gap=std::min(0.01*width,0.08*r.clast.x*(1-r.clast.w));
        if(gap>0){
            m.path+=cube(gap)*width/(12*radius);
            throat=std::max(throat,0.5*gap);
        }
    }
    m.capillary=throat>0 ? 2*tension/throat : 0;

    auto c1=r.cavity,c2=r.cavity2;
    double separation=std::sqrt(sq(c1.x-c2.x)+sq(c1.y-c2.y)+sq(c1.z-c2.z));
    double common=overlap(c1.w,c2.w,separation);
    const int opened=int(r.pad[0].w);
    for(int i=1;i<=2;++i){
        auto p=i==1?c1:c2;
        if(p.w<=0 || (i==2 && common>0)) continue;
        auto& c=cells[i];
        c.volume=sphere(p.w)*jac;
        c.lower=r.centerRad.y+(double(p.y)-p.w)*a.y;
        c.upper=r.centerRad.y+(double(p.y)+p.w)*a.y;
        if(common>0){
            c.volume+=(sphere(c2.w)-common)*jac;
            c.lower=std::min(c.lower,r.centerRad.y+(double(c2.y)-c2.w)*a.y);
            c.upper=std::max(c.upper,r.centerRad.y+(double(c2.y)+c2.w)*a.y);
        }
        double cr=std::cbrt(c.volume*3/(4*kPi));
        double area=4*kPi*cr*cr;
        double shell=std::max(0.08*radius,radius*(1-std::sqrt(sq(p.x)+sq(p.y)+sq(p.z)))-cr);
        // Allocate heat capacity to the cavity lining without adding rock.
        double wallFraction=std::min(0.10,area*std::min(0.005,0.1*cr)/sphere(radius));
        c.wall=stoneCp*r.mass.y*wallFraction;
        m.wall-=c.wall;
        c.conduction=2.8*area/shell;
        // Sample the surrounding bed outside the cavity. Denser cement and
        // a low local pore fraction increase resistance through its lining.
        double layer=1;
        if(phi>0 && r.clast.x>0){
            auto face=rock::sample(r,{p.x,p.y+p.w+0.001f,p.z});
            layer=std::clamp(double(face.porosity)/phi,0.5,2.);
        }
        c.path=perm*area/shell*layer*layer;
        c.capillary=2*tension/cr;
        c.portLow=c.lower;
        c.portHigh=c.upper;
        if(opened&(common>0 ? 3 : 1<<(i-1))){
            // The recorded breach controls connectivity. Its hydraulic
            // radius is bounded by both the cut and the cavity dimensions.
            double width=0;
            for(int k=1;k<=cuts;++k){
                auto cut=r.pad[k];
                double along=cut.x*p.x+cut.y*p.y+cut.z*p.z;
                double miss=std::sqrt(std::max(0.,sq(p.x)+sq(p.y)+sq(p.z)-sq(along)));
                if(along>0 && miss<p.w+1.65*cut.w*along) width=std::max(width,radius*cut.w);
            }
            double opening=std::min(0.35*cr,std::max(0.05*cr,0.20*width));
            c.portArea=kPi*opening*opening;
            c.portLow=std::max(c.lower,0.5*(c.lower+c.upper)-opening);
            c.portHigh=std::min(c.upper,0.5*(c.lower+c.upper)+opening);
        }
    }
}

void FractureGas::reset(const RockRec& r,const MaterialRec& material,double tempC,double pressure){
    geometry(r,material);
    if(!std::isfinite(tempC)) tempC=15;
    if(!std::isfinite(pressure)) pressure=101325;
    for(auto& c:cells) if(c.wall>0){
        c.kelvin=std::clamp(tempC+T0C,1.,2000.);
        c.air=std::clamp(pressure,1.,1e8)*c.volume/(Rd*c.kelvin);
    }
}

GasInventory FractureGas::inventory(int index) const {
    GasInventory q;
    for(int i=0;i<3;++i) if(index<0 || i==index){
        const auto& c=cells[i];
        q.airKg+=c.air;
        q.waterKg+=c.water;
        q.saltKg+=c.salt;
        q.voidM3+=c.volume;
        q.liquidM3+=c.liquid();
        q.energyJ+=c.capacity()*c.kelvin;
    }
    return q;
}

double FractureGas::pressurePa(int i) const { return i>=0 && i<3 ? cells[i].pressure():0; }
double FractureGas::temperatureC(int i) const {
    return i>=0 && i<3 && cells[i].wall>0 ? cells[i].kelvin-T0C:0;
}
double FractureGas::saturation(int i) const { return i>=0 && i<3 ? cells[i].wet():0; }

FractureGas::Snapshot FractureGas::snapshot() const {
    Snapshot out;
    for(int i=0;i<3;++i){
        const auto& c=cells[i];
        out[4*i]=c.air;
        out[4*i+1]=c.water;
        out[4*i+2]=c.salt;
        out[4*i+3]=c.kelvin;
    }
    return out;
}

bool FractureGas::validSnapshot(std::span<const double> s){
    if(s.size()!=12) return false;
    for(int i=0;i<12;i+=4){
        if(!(s[i]>=0 && s[i]<=1e9 && s[i+1]>=0 && s[i+1]<=1e9 &&
             s[i+2]>=0 && s[i+2]<=0.36*s[i+1] && s[i+3]>=0 && s[i+3]<=2000)) return false;
        if(s[i+3]==0 && (s[i]!=0 || s[i+1]!=0 || s[i+2]!=0)) return false;
    }
    return true;
}

bool FractureGas::restore(std::span<const double> s){
    if(!validSnapshot(s)) return false;
    auto candidate=*this;
    for(int i=0;i<3;++i){
        auto& c=candidate.cells[i];
        c.air=s[4*i];
        c.water=s[4*i+1];
        c.salt=s[4*i+2];
        c.kelvin=s[4*i+3];
    }
    if(!candidate.admissible()) return false;
    *this=candidate;
    return true;
}

bool FractureGas::admissible() const {
    if(!validSnapshot(snapshot())) return false;
    for(const auto& c:cells){
        if(c.wall>0 ? c.kelvin<1 : c.kelvin!=0) return false;
        if(c.volume>0){
            if(c.wet()>maxLiquid+1e-12 || !(c.pressure()>0 && c.pressure()<=1.001e8)) return false;
        } else if(c.air!=0 || c.water!=0 || c.salt!=0) return false;
    }
    return true;
}

// Half-step exchange along one porous connection. Every internal transport
// carries exactly the same masses and enthalpy into and out of the two nodes.
void FractureGas::transfer(Cell& c,double dt,double g){
    Cell& m=cells[0];
    if(c.wall<=0) return;
    double conduct=dt*c.conduction;
    double q=conduct*(m.kelvin-c.kelvin)/(1+conduct*(1/m.capacity()+1/c.capacity()));
    m.kelvin-=q/m.capacity();
    c.kelvin+=q/c.capacity();
    if(!(m.volume>0 && c.path>0)) return;

    // Isothermal compressible Darcy flux is proportional to p1²-p2².
    // Solve the two-node backward Euler quadratic in the mass transfer,
    // using the cancellation-free root. Include the thermal tangent of
    // enthalpy transport in dP/dm for a finite heat capacity.
    bool fromMatrix=m.pressure()>c.pressure();
    Cell& a=fromMatrix?m:c;
    Cell& b=fromMatrix?c:m;
    double pa=a.pressure(), pb=b.pressure();
    if(pa>pb){
        double lambda=dt*c.path*cube(1-m.wet())/(2*muAir*Rd*a.kelvin);
        auto tangent=[](const Cell& x){
            return Rd*x.kelvin/x.freeVolume()*(1+Rd*x.air/x.capacity());
        };
        double u=tangent(a),v=tangent(b);
        double d=(pa-pb)*(pa+pb);
        double B=1+2*lambda*(pa*u+pb*v);
        double mass=2*lambda*d/(B+std::sqrt(std::max(0.,B*B+4*lambda*lambda*(v*v-u*u)*d)));
        double h=mass*Cpd*a.kelvin;
        a.receive(-mass,0,0,-h);
        b.receive(mass,0,0,h);
    }

    // Liquid hydraulic heads at a common datum, including capillary
    // suction. Salt follows the upwind water, never the dry air.
    if(m.water+c.water<=0) return;
    auto head=[&](const Cell& x){
        double s=x.wet(), y=x.lower+(x.upper-x.lower)*s;
        return x.pressure()-x.capillary*(1-s)+w3d::WaterDensity*g*(y-m.lower);
    };
    double diff=head(m)-head(c);
    Cell& source=diff>0?m:c;
    Cell& dest=diff>0?c:m;
    if(source.water<=0) return;
    double k=dt*c.path*sq(source.wet())/muWater;
    double maxVol=std::min(source.liquid(),std::max(0.,dest.volume*maxLiquid-dest.liquid()));
    double B=(m.capillary+w3d::WaterDensity*g*(m.upper-m.lower))/m.volume
            +(c.capillary+w3d::WaterDensity*g*(c.upper-c.lower))/c.volume;
    double p=source.pressure(),t=dest.pressure(),V=source.freeVolume(),W=dest.freeVolume();
    // Even if the receiver accounts for the entire available pressure
    // difference, its remaining gas cannot be compressed beyond t+drive.
    // This bound keeps Newton away from the singularity at v=W.
    double drive=std::abs(diff);
    double hi=std::min(maxVol,W*drive/(drive+t)),lo=0;
    double v=std::min(hi,k*drive/(1+k*(B+p/V+t/W)));
    if(v>1e-6*std::min(V,W)){
        for(int j=0;j<32;++j){
            double residual=v+k*(v*(B+p/(V+v)+t/(W-v))-drive);
            if(std::abs(residual)<=1e-12*k*drive || (residual<0 && v==hi)) break;
            if(residual<0) lo=v;
            else hi=v;
            double jac=1+k*(B+p*V/sq(V+v)+t*W/sq(W-v));
            v-=residual/jac;
            if(!(v>lo && v<hi)) v=(lo+hi)/2;
        }
    }
    double frac=v/source.liquid();
    double water=source.water*frac, salt=source.salt*frac;
    double h=heatCapacity(0,water,salt)*source.kelvin+v*p;
    source.receive(0,-water,-salt,-h);
    dest.receive(0,water,salt,h);
}

void FractureGas::heat(double dt,const GasBoundary& b,GasFlux& f){
    Cell& m=cells[0];
    double wet=std::clamp((b.waterLevel-m.lower)/(m.upper-m.lower),0.,1.);
    double area=b.insulated?0:exterior;
    double airH=area*(1-wet)*(5+4*std::sqrt(std::abs(b.windMs)));
    double waterH=area*wet*150;
    double power=b.heatW+airH*(b.airC+T0C-m.kelvin)+waterH*(b.waterC+T0C-m.kelvin);
    double q=dt*power/(1+dt*(airH+waterH)/m.capacity());
    m.kelvin+=q/m.capacity();
    f.wallHeatJ+=q;
    f.heatInJ+=q;
}

// Simultaneous boundary flow. Under a rising tide, exterior pressure can
// drive water IN through the low part of a breach while compressed gas
// leaves through its upper part. Staggering those updates permits large
// unphysical pressure spikes or traps an entire chamber of gas.
void FractureGas::boundary(Cell& c,double dt,const GasBoundary& b,double& remaining,GasFlux& f){
    const bool matrix=&c==&cells[0];
    if(c.volume<=0 || !(matrix ? c.path>0 : c.portArea>0)) return;
    double flooded=std::clamp((b.waterLevel-c.portLow)/(c.portHigh-c.portLow),0.,1.);
    double wet=matrix ? flooded+(1-flooded)*std::clamp(b.wetness,0.,1.) : flooded;
    double pa=b.pressurePa, p0=c.pressure();
    if(wet==0 && c.water==0 && std::abs(pa-p0)<1e-8) return;
    double rho=brineDensity(b.salinity), salt=std::clamp(0.001*b.salinity,0.,0.25);
    double start=c.liquid(), gas=c.freeVolume(), s=c.wet();
    double gravity=rho*b.gravity, area=0.62*c.portArea;
    double bubbleEntry=matrix ? c.capillary : 2*tension/std::sqrt(c.portArea/kPi);
    double pb=pa+gravity*std::max(0.,b.waterLevel-c.portHigh)+bubbleEntry;
    double portPressure=pa+gravity*std::max(0.,b.waterLevel-c.portLow);
    // Hydrostatic head is evaluated at the lower edge of the port. Account
    // for the rise of liquid and weakening capillary suction during filling.
    double head=c.capillary+gravity*(c.upper-c.lower);
    double target=portPressure+gravity*(c.portLow-c.lower)+c.capillary-head*s;
    double B=head/c.volume;
    double dry=1-wet, gasPath=dt*c.path*cube(1-s);
    double incoming=std::max(0.,std::min(c.volume*maxLiquid-start,remaining/(rho*(1-salt))));
    double outgoing=std::max(0.,start-c.volume*(c.portLow-c.lower)/(c.upper-c.lower));
    auto gasFlow=[&](double high,double low,double T){
        if(matrix) return gasPath*(high-low)*(high+low)/(2*muAir*Rd*T);
        return dt*apertureGas(high,low,T,area*(1-s));
    };

    struct Flow {
        double air=0,bubble=0,water=0,salt=0,energy=0,residual=0;
    };
    auto flux=[&](double p){
        Flow x;
        if(dry>0) x.air=dry*(p>pa?gasFlow(p,pa,c.kelvin):-gasFlow(pa,p,b.airC+T0C));
        if(wet>0 && p>pb) x.bubble=wet*gasFlow(p,pb,c.kelvin);
        if(x.air+x.bubble>c.air*(1-1e-12)){
            double scale=c.air*(1-1e-12)/(x.air+x.bubble);
            x.air*=scale;
            x.bubble*=scale;
        }
        double mass=-(x.air+x.bubble);
        double h=mass*Cpd*(mass>0 ? b.airC+T0C : c.kelvin);
        double delta=target-p;
        double mobility=delta>0 ? wet : (matrix?s*s:1.);
        double v=0;
        if(delta!=0 && mobility>0 && (delta>0?incoming:outgoing)>0){
            if(matrix){
                double k=dt*c.path*mobility/muWater;
                v=k*delta/(1+k*B);
            } else {
                // Solve the liquid orifice equation including the implicit head.
                double k=dt*area*mobility*std::sqrt(2/rho);
                v=2*delta*k/(B*k+std::sqrt(sq(B*k)+4*std::abs(delta)));
            }
            v=std::clamp(v,-outgoing,incoming);
            if(v>0){
                x.water=v*rho*(1-salt);
                x.salt=v*rho*salt;
            } else if(v<0){
                x.water=c.water*(v/start);
                x.salt=c.salt*(v/start);
            }
        }
        x.energy=h+heatCapacity(0,x.water,x.salt)*(v>0?b.waterC+T0C:c.kelvin)+portPressure*v;
        double dc=heatCapacity(mass,x.water,x.salt);
        double t=c.kelvin+(x.energy-dc*c.kelvin)/(c.capacity()+dc);
        x.residual=p*(gas-v)-(c.air+mass)*Rd*t;
        return x;
    };

    // Backward Euler mass balance, bracketed on the final absolute gas
    // pressure. Use the old point and secant steps when the system is mild.
    // Bisect for stiff orifices and at phase switches.
    Flow x=flux(p0);
    const double tolerance=1e-13*gas*p0;
    if(std::abs(x.residual)>tolerance){
        double lo=0,hi=2*std::max({pa,p0,target,pb});
        Flow left,right;
        if(x.residual<0){left=x; lo=p0; right=flux(hi);}
        else {right=x; hi=p0; left=flux(0);}
        for(int j=0;j<54;++j){
            double alpha=-left.residual/(right.residual-left.residual);
            if(j>3 && (alpha<0.10 || alpha>0.90)) alpha=0.5;
            double p=lo+(hi-lo)*alpha;
            if(p<=lo || p>=hi){
                x=std::abs(left.residual)<std::abs(right.residual) ? left : right;
                break;
            }
            x=flux(p);
            if(std::abs(x.residual)<=tolerance) break;
            if(x.residual<0){lo=p; left=x;}
            else {hi=p; right=x;}
        }
    }
    c.receive(-x.air-x.bubble,x.water,x.salt,x.energy);
    remaining=std::max(0.,remaining-std::max(0.,x.water));
    f.bubbleKg+=x.bubble;
    f.airOutKg+=x.air;
    f.waterInKg+=x.water;
    f.saltInKg+=x.salt;
    f.heatInJ+=x.energy;
}

void FractureGas::finish(GasFlux& f,GasInventory initial,const GasBoundary& b) const {
    auto current=inventory();
    f.temperatureC=temperatureC();
    f.saturation=current.voidM3>0 ? current.liquidM3/current.voidM3 : 0;
    double weight=brineDensity(b.salinity)*b.gravity;
    for(const auto& c:cells) if(c.volume>0){
        double pressure=c.pressure();
        f.pressurePa=std::max(f.pressurePa,pressure);
        double head=weight*std::max(0.,b.waterLevel-c.portHigh);
        f.excessPa=std::max(f.excessPa,pressure-b.pressurePa-head);
    }
    f.airErrorKg=current.airKg-initial.airKg+f.airOutKg+f.bubbleKg;
    f.waterErrorKg=current.waterKg-initial.waterKg-f.waterInKg;
    f.saltErrorKg=current.saltKg-initial.saltKg-f.saltInKg;
    f.energyErrorJ=current.energyJ-initial.energyJ-f.heatInJ+f.chipJ;
}

GasFlux FractureGas::advance(double dt,const GasBoundary& b){
    GasFlux f;
    auto initial=inventory();
    f.accepted=cells[0].wall>0 && dt>=0 && std::isfinite(dt) &&
        b.pressurePa>0 && b.pressurePa<=1e8 && b.airC+T0C>=1 && b.airC+T0C<=2000 &&
        b.waterC+T0C>=1 && b.waterC+T0C<=2000 && b.gravity>=0 &&
        std::isfinite(b.heatW+b.gravity+b.windMs+b.wetness+b.waterLevel+b.salinity+b.availableWaterKg);
    if(f.accepted && dt>0){
        auto previous=snapshot();
        double remaining=b.availableWaterKg<0 ? 1e100 : b.availableWaterKg;
        // Energy-carrying counterflow at an open mouth changes the wall
        // temperature appreciably faster than percolation through intact pores.
        double hz=cells[1].portArea>0 || cells[2].portArea>0 ? 40. : 10.;
        int steps=int(std::clamp(std::ceil(dt*hz-1e-10),1.,256.));
        double h=dt/steps;
        for(int step=0;step<steps;++step){
            heat(h/2,b,f);
            if(!(cells[0].kelvin>=1 && cells[0].kelvin<=2000)){
                f.accepted=false;
                break;
            }
            for(int k=1;k<=2;++k) transfer(cells[k],h/2,b.gravity);
            if(!b.sealed) for(auto& c:cells) boundary(c,h,b,remaining,f);
            for(int k=2;k>=1;--k) transfer(cells[k],h/2,b.gravity);
            heat(h/2,b,f);
            if(!admissible()){
                f.accepted=false;
                break;
            }
        }
        // Never export a flux from an invalid step or poison a later save.
        if(!f.accepted){
            restore(previous);
            f={};
            f.accepted=false;
        }
    }
    finish(f,initial,b);
    return f;
}

GasFlux FractureGas::recut(const RockRec& r,const MaterialRec& material,const GasBoundary& b){
    GasFlux f;
    auto initial=inventory();
    auto old=*this;
    geometry(r,material);
    // A recut only removes solid and connected matrix. A different rock
    // needs reset(), then its own checkpoint.
    if(cells[0].wall<=0 || cells[0].wall>old.cells[0].wall ||
       cells[0].volume>old.cells[0].volume || cells[1].volume!=old.cells[1].volume ||
       cells[2].volume!=old.cells[2].volume){
        *this=old;
        f.accepted=false;
        finish(f,initial,b);
        return f;
    }
    int cut=std::clamp(int(r.pad[0].z),0,15);
    double y=r.centerRad.y;
    if(cut) y+=r.radiiRot.y*r.pad[cut].y*(1-0.5*r.pad[cut].w);
    for(int i=0;i<3;++i){
        Cell& c=cells[i];
        const Cell& prior=old.cells[i];
        // A chip removes a proportional amount of residual matrix fluid.
        // The breach itself opens a *path* for the remaining gas, with no
        // second instantaneous release of the cavity's reference mass.
        double keep=prior.volume>0 ? std::min(1.,c.volume/prior.volume):0;
        c.air=prior.air*keep;
        c.water=prior.water*keep;
        c.salt=prior.salt*keep;
        c.kelvin=prior.kelvin;
        if(y<b.waterLevel) f.bubbleKg+=prior.air-c.air;
        else f.airOutKg+=prior.air-c.air;
        f.waterInKg+=c.water-prior.water;
        f.saltInKg+=c.salt-prior.salt;
        f.heatInJ+=heatCapacity(c.air-prior.air,c.water-prior.water,c.salt-prior.salt)*c.kelvin;
        f.chipJ+=(prior.wall-c.wall)*c.kelvin;
    }
    finish(f,initial,b);
    return f;
}

} // namespace tl::phys
