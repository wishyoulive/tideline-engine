#include "physics/engine/hydrology.h"
#include "physics/engine/oxygen.h"
#include <algorithm>
#include <cmath>
#include <utility>

namespace tl::phys {
namespace {
using Field=CarbonateField;
using Totals=Field::Totals;
using State=Field::State;
constexpr double area=Hydrology::dx*Hydrology::dx;
constexpr double molarVolume=36.9e-6;
constexpr double minFilm=1e-6;
constexpr auto count=Hydrology::count;
static_assert(count%Field::groups==0);

std::uint32_t group(int i) {
    // Rotate the sampled column in every row rather than sweeping a band.
    return unsigned(i+i/Hydrology::nx)%Field::groups;
}

void book(Totals& b,const CarbonateState& q,double scale=area) {
    b.carbon+=q.dic*scale;
    b.calcium+=q.calcium*scale;
    b.alkalinity+=q.alkalinity*scale;
    b.oxygen+=q.oxygen*scale;
}

double saturatedOxygen(double water,double salt,double tempC) {
    if(water<=0) return 0;
    const double dissolved=columnDissolvedGm2(water,salt);
    const double mass=water+0.001*dissolved;
    return mass*DissolvedOxygen::saturation(tempC,dissolved/mass);
}

// The host transports the weight of sea salts. Use the same end member
// for deposited spray, initial saline reservoirs and imported pore water.
CarbonateState seaSalt(double grams) {
    static const auto reference=carbonateSeawater(0.965,35);
    const double mass=grams/35;
    return {mass*reference.dic,mass*reference.alkalinity,mass*reference.calcium};
}
CarbonateState source(double water,double salt,double tempC,double co2Pa) {
    auto parcel=seaSalt(salt);
    const double fresh=water-salt*(0.965/35);
    if(fresh>0) parcel.addDissolved(carbonateRain(fresh,tempC,co2Pa));
    return parcel;
}

Totals inventory(const State& s) {
    long double c=0,ca=0,a=0,o=0,labile=0;
    for(const auto& cell:s.cells) {
        labile+=cell.labile;
        for(const auto* p:{&cell.film,&cell.soil,&cell.ground}) {
            c+=p->dic+p->calcite+p->gas;
            ca+=p->calcium+p->calcite;
            a+=p->alkalinity+2*p->calcite;
            o+=p->oxygen;
        }
    }
    return {double((c+labile)*area),double(ca*area),double(a*area),
            double(o*area),double(labile*area)};
}

Totals imbalance(const State& s) {
    auto t=inventory(s);
    const auto& b=s.budget;
    auto residual=[&](double Totals::*v) {
        return t.*v-b.initial.*v-b.rain.*v-b.spray.*v-b.sea.*v+b.runoff.*v+b.leached.*v+b.carried.*v;
    };
    return {residual(&Totals::carbon)-b.air,residual(&Totals::calcium),residual(&Totals::alkalinity),
            residual(&Totals::oxygen)-b.airOxygen+b.respired,residual(&Totals::labile)+b.respired};
}

bool validGrid(const Hydrology& h) {
    return h.cells.size()==count && h.substrate.size()==count && h.columns.size()==count &&
           (!h.aquifer.enabled() || h.aquifer.state.cells.size()==count);
}
} // namespace

CarbonateField::Totals CarbonateField::totals() const noexcept { return inventory(state); }
CarbonateField::Totals CarbonateField::residual() const noexcept { return imbalance(state); }

bool CarbonateField::valid(const State& s) noexcept {
    if((!s.cells.empty() && s.cells.size()!=count) || s.phase>=groups ||
       !(s.co2Pa>=0 && s.co2Pa<=1e7) ||
       !(s.grainDiameterM==0 || (s.grainDiameterM>=1e-9 && s.grainDiameterM<=1))) return false;
    const auto& b=s.budget;
    for(const auto* q:{&b.initial,&b.rain,&b.spray,&b.sea,&b.runoff,&b.leached,&b.carried}) {
        const double magnitude=std::abs(q->carbon)+std::abs(q->calcium)+std::abs(q->alkalinity)+
                               std::abs(q->oxygen)+std::abs(q->labile);
        if(!(magnitude<=1e15) || (s.cells.empty() && magnitude!=0)) return false;
        if(q!=&b.sea && q!=&b.carried && (q->carbon<0 || q->calcium<0 || q->oxygen<0)) return false;
        if((!s.oxygenReady && (q->oxygen || q->labile)) || (q!=&b.initial && q->labile) ||
           (q==&b.initial && (q->labile<0 || q->labile>q->carbon)) || (q==&b.spray && q->oxygen))
            return false;
    }
    if(!s.oxygenReady && (b.respired || b.airOxygen)) return false;
    if(!(b.respired>=0 && b.respired<=b.initial.labile+1e-7 && std::abs(b.airOxygen)<=1e15)) return false;
    if(!(std::abs(b.air)+std::abs(b.dissolved)<=1e15) ||
       !(std::abs(b.sensibleJ)+std::abs(b.reactionJ)+std::abs(b.bathJ)<=1e20)) return false;
    if(s.cells.empty()) return !s.oxygenReady && s.phase==0 && b.air==0 && b.dissolved==0 &&
                               b.sensibleJ==0 && b.reactionJ==0 && b.bathJ==0;
    for(int i=0;i<count;++i) {
        auto& c=s.cells[i];
        if(!validCarbonate(c.film) || !validCarbonate(c.soil) || !validCarbonate(c.ground) ||
           c.film.gas!=0 || c.soil.gas!=0 || c.ground.gas!=0 ||
           c.soil.calcite!=0 || c.ground.calcite!=0 ||
           !(c.labile>=0 && c.labile<=50/DissolvedOxygen::carbonG) ||
           (!s.oxygenReady && (c.labile || c.film.oxygen || c.soil.oxygen || c.ground.oxygen))) return false;
        const auto age=c.wetTicks&~marineFlag;
        const auto since=(s.phase+groups-1-group(i))%groups;
        if(age>since || !(c.pH>=-20 && c.pH<=40 && c.omega>=0 && std::isfinite(c.omega))) return false;
    }
    const auto diff=imbalance(s);
    for(auto v:{&Totals::carbon,&Totals::calcium,&Totals::alkalinity,&Totals::oxygen,&Totals::labile}) {
        double size=std::abs(b.initial.*v)+std::abs(b.rain.*v)+std::abs(b.spray.*v)+
                    std::abs(b.sea.*v)+std::abs(b.runoff.*v)+std::abs(b.leached.*v)+std::abs(b.carried.*v);
        if(v==&Totals::carbon) size+=std::abs(b.air);
        if(v==&Totals::oxygen) size+=std::abs(b.airOxygen)+b.respired;
        if(std::abs(diff.*v)>1e-7+1e-9*size) return false;
    }
    return std::abs(b.reactionJ+b.sensibleJ+b.bathJ)<=
           1e-6+1e-9*(std::abs(b.sensibleJ)+std::abs(b.bathJ));
}

bool Hydrology::enableCarbonate(double calciteKgM2,double co2Pa,double grainDiameterM,
                                double labileCarbonGm2) {
    if(!validGrid(*this) || !(calciteKgM2>=0 && calciteKgM2<=1e4)) return false;
    CarbonateField::State initial;
    initial.cells.resize(count);
    initial.co2Pa=co2Pa;
    initial.grainDiameterM=grainDiameterM;
    for(int i=0;i<count;++i) {
        const auto& c=cells[i];
        auto& cell=initial.cells[i];
        cell.film=source(c.water,c.salt,columns[i].surfaceC,co2Pa);
        if(substrate[i]==ColumnMaterial::Sand)
            cell.film.calcite=calciteKgM2/CarbonateField::molarKg;
        cell.soil=source(c.soil,c.brine,columns[i].deepC,co2Pa);
        if(aquifer.enabled()) {
            const auto& p=aquifer.state.cells[i];
            cell.ground=source(p.water,p.salt,p.temperature(columns[i].deepC),co2Pa);
        }
    }
    initial.budget.initial=inventory(initial);
    return restoreCarbonate(initial,labileCarbonGm2);
}

bool Hydrology::restoreCarbonate(const CarbonateField::State& saved,double legacyCarbonGm2) {
    if(!CarbonateField::valid(saved)) return false;
    if(saved.cells.empty()) { disableCarbonate(); return true; }
    if(!validGrid(*this)) return false;
    if(!aquifer.enabled()) for(const auto& c:saved.cells)
        if(c.ground.dic || c.ground.calcium || c.ground.alkalinity || c.ground.oxygen) return false;
    CarbonateField next;
    next.state=saved;
    if(!saved.oxygenReady) {
        // New regions and pre-oxygen checkpoints both arrive here after
        // water and temperature restoration. Preserve all previous fluxes.
        if(!(legacyCarbonGm2>=0 && legacyCarbonGm2<=50)) return false;
        long double oxygen=0,labile=0;
        for(int i=0;i<count;++i) {
            const auto& c=cells[i];
            auto& q=next.state.cells[i];
            if(substrate[i]==ColumnMaterial::Sand) q.labile=legacyCarbonGm2/DissolvedOxygen::carbonG;
            q.film.oxygen=saturatedOxygen(c.water,c.salt,columns[i].surfaceC);
            q.soil.oxygen=saturatedOxygen(c.soil,c.brine,columns[i].deepC);
            if(aquifer.enabled()) {
                const auto& p=aquifer.state.cells[i];
                q.ground.oxygen=saturatedOxygen(p.water,p.salt,p.temperature(columns[i].deepC));
            }
            oxygen+=q.film.oxygen+q.soil.oxygen+q.ground.oxygen;
            labile+=q.labile;
        }
        auto& initial=next.state.budget.initial;
        initial.oxygen=double(oxygen*area);
        initial.labile=double(labile*area);
        initial.carbon+=initial.labile;
        next.state.oxygenReady=true;
        if(!CarbonateField::valid(next.state)) return false;
    }
    next.changes.resize(count);
    carbonate=std::move(next);
    reactiveStep=[](Hydrology& h,const Forcing& f){
        h.carbonate.reuse=f.reuse;
        h.tick<true>(f);
    };
    dirty=true;
    return true;
}

// Kozeny-Carman permeability in the upper grain layer. Treat it and the
// remaining column skin as two hydraulic resistances in series.
double CarbonateField::infiltrationRatio(int i,ColumnMaterial substrate) const noexcept {
    if(!enabled() || substrate==ColumnMaterial::Water || state.grainDiameterM==0) return 1;
    const double mineral=state.cells[i].film.calcite;
    if(mineral==0) return 1;
    const double depth=std::min(state.grainDiameterM,column_detail::skinM);
    const double phi0=column_detail::medium(substrate).porosity;
    const double phi=phi0-molarVolume*mineral/depth;
    if(phi<=0) return 0;
    const double pores=phi/phi0, matrix=(1-phi0)/(1-phi);
    const double local=pores*pores*pores*matrix*matrix;
    return local/(local+(depth/column_detail::skinM)*(1-local));
}

void CarbonateField::begin(double rainKgM2,double tempC,double wind,bool atmosphere) {
    for(auto& sample:marineMemo) sample.mass=0;
    rain=carbonateRain(rainKgM2,tempC,state.co2Pa);
    rain.oxygen=saturatedOxygen(rainKgM2,0,tempC);
    book(state.budget.rain,rain,count*area);
    windMs=atmosphere ? wind : 0;
}

void CarbonateField::deposit(int i,double sprayGm2) {
    auto& q=state.cells[i].film;
    q.dic+=rain.dic;
    q.oxygen+=rain.oxygen;
    if(sprayGm2>0) {
        auto parcel=seaSalt(sprayGm2);
        q.addDissolved(parcel);
        book(state.budget.spray,parcel);
    }
}

double CarbonateField::exchange(int i,double water,double salt,double tempC,double seaC,
                                double salinity,double depth,bool thermal) {
    auto& cell=state.cells[i];
    const bool marine=depth>0;
    const auto flag=marine ? marineFlag : 0u;
    if((cell.wetTicks&marineFlag)!=flag || (!marine && water<minFilm)) {
        cell.wetTicks=flag;
        cell.pH=cell.omega=0;
    }
    if(!marine && water<minFilm) return 0;
    ++cell.wetTicks;
    if(group(i)!=state.phase) return 0;
    const double dt=(cell.wetTicks&~marineFlag)*Hydrology::interval;
    cell.wetTicks=flag;

    CarbonateForcing f;
    f.grainDiameterM=state.grainDiameterM;
    f.co2Pa=state.co2Pa;
    CarbonateState contact;
    CarbonateFlux x;
    double airOxygen=0;
    if(marine) {
        // A fixed ocean renews a grain-deep boundary layer. Equal water
        // masses enter and leave, and only dissolved differences are booked.
        f.salinity=std::clamp(salinity,0.,265.);
        f.tempC=seaC;
        const double layer=std::min(depth,state.grainDiameterM>0 ?
                                    state.grainDiameterM : column_detail::skinM);
        const double mass=1000*layer;
        f.waterKgM2=mass*(1-0.001*f.salinity);
        // The ocean end member, temperature, salinity and grain diameter
        // are uniform within this tick. Only bath mass, elapsed wet time
        // and the two exact sediment inventories can differ between cells.
        auto& sample=marineMemo[cell.film.calcite>0];
        if(reuse && sample.mass==mass && sample.dt==dt && sample.calcite==cell.film.calcite &&
           sample.labile==cell.labile){
            x=sample.flux;
            contact.calcite=sample.remaining;
            f.respired=sample.respired;
        } else {
            contact=source(f.waterKgM2,mass*f.salinity,seaC,state.co2Pa);
            contact.calcite=cell.film.calcite;
            if(cell.labile>0) {
                contact.oxygen=mass*DissolvedOxygen::saturation(seaC,f.salinity);
                f.respired=DissolvedOxygen::demand(contact.oxygen,cell.labile,mass,seaC,dt);
            }
            x=advanceCarbonate(contact,f,dt);
            if(reuse) sample={mass,dt,cell.film.calcite,contact.calcite,cell.labile,f.respired,x};
        }
    } else {
        f.tempC=tempC;
        f.waterKgM2=water;
        f.salinity=column_detail::salinity(water,columnDissolvedGm2(water,salt));
        f.gasTransferMs=carbonateGasTransfer(windMs,tempC,f.salinity);
        const double mass=water/(1-0.001*f.salinity);
        contact=cell.film;
        airOxygen=DissolvedOxygen::exchange(contact.oxygen,mass,tempC,f.salinity,windMs,dt);
        contact.oxygen+=airOxygen;
        f.respired=DissolvedOxygen::demand(contact.oxygen,cell.labile,mass,tempC,dt);
        x=advanceCarbonate(contact,f,dt);
    }
    if(!x.water.valid || !x.water.wet) return 0;
    cell.pH=float(x.water.pH);
    cell.omega=float(x.water.omega);
    auto& b=state.budget;
    if(marine) {
        cell.film.calcite=contact.calcite;
        // Respired CO₂ returns to the fixed ocean, which supplied the O₂.
        book(b.sea,{x.dissolved+f.respired,2*x.dissolved,x.dissolved},-area);
        b.sea.oxygen+=f.respired*area;
    } else cell.film=contact;
    cell.labile-=f.respired;
    b.respired+=f.respired*area;
    b.airOxygen+=airOxygen*area;
    b.air+=x.absorbed*area;
    b.dissolved+=x.dissolved*area;
    const double heat=x.heatJm2-airOxygen*DissolvedOxygen::dissolvedJ;
    b.reactionJ-=heat*area;
    if(thermal) b.sensibleJ+=heat*area;
    else b.bathJ+=heat*area;
    return heat;
}

void CarbonateField::infiltrate(int i,double fraction) {
    auto& c=state.cells[i];
    c.soil.addDissolved(c.film.takeDissolved(fraction));
}

void CarbonateField::drain(int i,double fraction,bool aquifer) {
    auto& c=state.cells[i];
    auto q=c.soil.takeDissolved(fraction);
    if(aquifer) c.ground.addDissolved(q);
    else book(state.budget.leached,q);
}

void CarbonateField::runoff(int i) {
    auto& q=state.cells[i].film;
    if(q.dic || q.alkalinity || q.calcium || q.oxygen) book(state.budget.runoff,q.takeDissolved(1));
}

void CarbonateField::dry(int i) {
    auto& oxygen=state.cells[i].film.oxygen;
    if(!oxygen) return;
    // No liquid remains after phase change. The expelled gas exchanges
    // its desorption heat with the air, outside the completed column solve.
    auto& b=state.budget;
    const double vented=oxygen*area;
    b.airOxygen-=vented;
    b.reactionJ-=vented*DissolvedOxygen::dissolvedJ;
    b.bathJ+=vented*DissolvedOxygen::dissolvedJ;
    oxygen=0;
}

void CarbonateField::seaFill(int i,double water,double salt,double tempC) {
    auto q=source(water,salt,tempC,state.co2Pa);
    q.oxygen=saturatedOxygen(water,salt,tempC);
    state.cells[i].ground.addDissolved(q);
    book(state.budget.sea,q);
}

void CarbonateField::spring(int i,double fraction,bool marine) {
    auto& c=state.cells[i];
    auto q=c.ground.takeDissolved(fraction);
    if(marine) book(state.budget.sea,q,-area);
    else c.film.addDissolved(q);
}
} // namespace tl::phys
