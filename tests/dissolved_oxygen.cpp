#include "physics/engine/oxygen.h"
#include "sim/checkpoint.h"
#include "sim/state_block.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>

namespace {
using namespace tl;
using namespace tl::phys;
using H=Hydrology;
using O=DissolvedOxygen;
using Field=CarbonateField;
constexpr double area=H::dx*H::dx;
constexpr double nanValue=std::numeric_limits<double>::quiet_NaN();

void near(double a,double b,double eps=1e-12){
    if(!(std::abs(a-b)<=eps)){
        std::fprintf(stderr,"oxygen expected %.17g, got %.17g, tolerance %.3g\n",b,a,eps);
        std::abort();
    }
}

void chemistry(){
    // TEOS-10 gsw_O2sol_SP_pt reference examples in µmol/kg.
    near(1e6*O::saturation(28.8099,34.7118),194.6825431692940,1e-9);
    near(1e6*O::saturation(10.2262,34.8472),273.5652832698713,1e-9);
    near(1e6*O::saturation(4.3236,34.7324),312.9598716631408,1e-9);
    const double sat=O::saturation(20,0);
    near(sat*31998.8,9.11,0.03); // mg/kg
    assert(sat>O::saturation(20,35) && sat>O::saturation(30,0));
    assert(O::saturation(90,265)==O::saturation(40,42));
    assert(!O::saturation(nanValue,0) && !O::transfer(nanValue,20,0));
    assert(!O::exchange(0,1,20,0,0,10) && !O::exchange(0,0,20,0,10,10));
    const double half=O::exchange(0,1,20,0,5,10);
    assert(half>0 && half<sat && O::exchange(0,1,20,0,8,10)>half);
    near(half+O::exchange(half,1,20,0,5,10),O::exchange(0,1,20,0,5,20),1e-18);
    near(O::exchange(2*sat,1,20,0,5,10),-half,1e-18);
    near(O::exchange(0,1e-6,20,0,20,1),sat*1e-6,1e-22);
    assert(!O::demand(0,1,1,20,60) && !O::demand(sat,0,1,20,60));
    assert(O::demand(sat,1,1,20,1e9)==sat);
    const double burn=O::demand(sat,0.02,1,20,60);
    assert(burn>0 && burn<sat && burn>O::demand(sat,0.02,1,10,60));

    CarbonateForcing f;
    f.waterKgM2=1;
    f.tempC=20;
    f.capacityJm2K=4184;
    auto q=carbonateRain(1,20);
    q.oxygen=sat;
    const auto initial=q;
    const double pH=inspectCarbonate(q,f).pH;
    const double energy=carbonateChemicalJm2(q,f)+O::organicJ*burn;
    f.respired=burn;
    auto x=advanceCarbonate(q,f,60);
    assert(x.water.valid && x.water.pH<pH && x.tempC>20);
    near(q.dic,initial.dic+burn);
    near(q.oxygen,sat-burn);
    near(q.alkalinity,0);
    near(x.carbonError,0);
    f.tempC=x.tempC;
    near(carbonateChemicalJm2(q,f)+x.sensibleJm2,energy,1e-8);
    const auto before=q;
    for(double bad:{-1.,2*sat,nanValue}){
        f.respired=bad;
        assert(!advanceCarbonate(q,f,1).water.valid);
        assert(!std::memcmp(&q,&before,sizeof(q)));
    }
}

H grid(){
    H h;
    h.reset();
    std::fill(h.terrain.begin(),h.terrain.end(),2.);
    return h;
}
H::Forcing closed(){
    H::Forcing f;
    f.infiltration=f.drainage=f.evaporation=f.salinity=0;
    f.boundary.atmosphere=false;
    return f;
}

void audit(const H& h){
    auto& s=h.carbonate.state;
    assert(s.oxygenReady && Field::valid(s));
    auto& b=s.budget;
    long double o=0,labile=0,carbon=0;
    for(auto& c:s.cells){
        o+=c.film.oxygen+c.soil.oxygen+c.ground.oxygen;
        labile+=c.labile;
        carbon+=c.film.dic+c.soil.dic+c.ground.dic+c.film.calcite+c.labile;
    }
    near(double(area*o),b.initial.oxygen+b.airOxygen+b.rain.oxygen+b.sea.oxygen-
         b.runoff.oxygen-b.leached.oxygen-b.respired,1e-8);
    near(double(area*labile),b.initial.labile-b.respired,1e-8);
    near(double(area*carbon),b.initial.carbon+b.air+b.rain.carbon+b.spray.carbon+
         b.sea.carbon-b.runoff.carbon-b.leached.carbon,1e-8);
    near(b.reactionJ+b.sensibleJ+b.bathJ,0,1e-6);
}

void transport(){
    auto h=grid();
    auto f=closed();
    h.cells[0].water=0.02;
    h.cells[0].salt=0.4;
    assert(h.enableCarbonate(0));
    auto& field=h.carbonate.state;
    auto o=field.cells[0].film.oxygen;
    f.infiltration=0.1;
    f.drainage=0.04;
    h.advance(0.1,f);
    near(field.cells[0].film.oxygen,o*0.5);
    near(field.cells[0].soil.oxygen,o*0.3);
    near(field.budget.leached.oxygen,o*0.2*area);
    audit(h);
    f=closed();
    f.evaporation=1;
    h.advance(0.1,f);
    near(field.cells[0].film.oxygen,0);
    near(field.budget.airOxygen,-o*0.5*area);
    f.evaporation=0;
    f.rain=0.1;
    h.advance(0.1,f);
    near(field.cells[0].film.oxygen,0.01*O::saturation(f.tempC,0));
    assert(field.budget.rain.oxygen>0);
    audit(h);

    h=grid();
    f=closed();
    constexpr int i=H::nx*4+8;
    h.terrain[i]=1.8;
    h.terrain[i+1]=1.7;
    h.terrain[i+2]=1.6;
    h.cells[i].water=5;
    h.cells[i+1].water=1;
    h.aquifer.state.cells.resize(H::count);
    h.aquifer.state.cells[i]=Groundwater::Parcel::liquid(100,3000,15);
    assert(h.enableCarbonate(0));
    auto& c=field.cells;
    o=c[i].film.oxygen;
    // An anoxic second cell can export pre-existing water but cannot
    // immediately re-export the oxygen just imported across the first face.
    field.budget.initial.oxygen-=c[i+1].film.oxygen*area;
    c[i+1].film.oxygen=0;
    h.advance(0.1,f);
    near(c[i+1].film.oxygen,o*(5-h.cells[i].water)/5);
    assert(c[i+1].film.oxygen>0 && c[i+2].film.oxygen==0);
    const auto ground=c[i].ground.oxygen;
    h.advance(0.4,f);
    assert(c[i+1].ground.oxygen>0 && c[i+2].ground.oxygen==0);
    near(c[i+1].ground.oxygen,ground*h.aquifer.state.cells[i+1].water/100);
    h.terrain[i]=-1;
    f.salinity=35;
    h.advance(0.5,f);
    assert(field.budget.sea.oxygen>0 && field.budget.runoff.oxygen>0 && c[i].film.oxygen==0);
    audit(h);
}

void coupling(){
    auto h=grid();
    h.cells[0].water=0.03;
    auto control=h;
    assert(control.enableCarbonate(0));
    assert(h.enableCarbonate(0,42,0,Field::beachCarbonGm2));
    auto& s=h.carbonate.state;
    auto& q=s.cells[0];
    const auto initial=q;
    auto f=closed();
    f.thermodynamic=true;
    const double start=h.energyJ();
    h.advance(0.1,f);
    control.advance(0.1,f);
    const double oxidized=s.budget.respired/area;
    assert(oxidized>0 && s.budget.sensibleJ>0 && !s.budget.airOxygen);
    near(initial.labile-q.labile,oxidized);
    near(initial.film.oxygen-q.film.oxygen,oxidized);
    near(q.film.dic-initial.film.dic,oxidized);
    assert(q.pH<control.carbonate.state.cells[0].pH);
    assert(h.columns[0].surfaceC>control.columns[0].surfaceC);
    near(h.budget.externalJ,s.budget.sensibleJ);
    near(h.energyJ()-start,s.budget.sensibleJ,1e-4);
    audit(h);
    // Colder, exposed water takes up gas. The thermal source now goes
    // to the prescribed bath when the host energy solver is disabled.
    f.thermodynamic=false;
    f.boundary.atmosphere=true;
    f.boundary.windMs=5;
    f.tempC=5;
    h.advance(1.,f);
    h.advance(.6,f);
    assert(s.budget.airOxygen>0 && s.budget.bathJ>0);
    audit(h);
    auto broken=s;
    broken.cells[0].film.oxygen+=0.01;
    assert(!h.restoreCarbonate(broken));
    broken=s;
    broken.cells[5].soil.oxygen=nanValue;
    assert(!h.restoreCarbonate(broken));
    broken=s;
    broken.budget.respired=-1;
    assert(!h.restoreCarbonate(broken));
    broken=s;
    broken.cells[0].labile-=0.001;
    broken.cells[0].film.dic+=0.001;
    assert(!h.restoreCarbonate(broken));
    broken=s;
    broken.oxygenReady=false;
    assert(!h.restoreCarbonate(broken));
    assert(!h.enableCarbonate(0,42,0,nanValue) && !h.enableCarbonate(0,42,0,-1));
    audit(h);
}

void capture(Checkpoint& out,const H& h){
    out.hydroTime=h.elapsed;
    out.hydroBudget=h.budget;
    out.groundwater=h.aquifer.state;
    out.columns=h.columns;
    out.carbonate=h.carbonate.state;
    out.reservoirs.clear();
    for(int i=0;i<H::count;++i) out.reservoirs[i]=h.cells[i];
}
void resume(H& h,const Checkpoint& in){
    h.elapsed=in.hydroTime;
    h.budget=in.hydroBudget;
    h.aquifer.state=in.groundwater;
    if(!in.columns.empty()) h.columns=in.columns;
    for(auto& [i,c]:in.reservoirs) h.cells[i]=c;
    assert(h.restoreCarbonate(in.carbonate));
    h.refresh();
}
void visit(Checkpoint& s,int id){
    assert(s.prepareRegion(id));
    s.enterRegion(id);
}
std::string read(const char* path){
    std::ifstream f(path,std::ios::binary);
    assert(f);
    return {std::istreambuf_iterator<char>(f),{}};
}
void saveBytes(std::string bytes){
    uint32_t sum=2166136261u;
    for(size_t i=0;i<bytes.size()-4;++i) sum=(sum^uint8_t(bytes[i]))*16777619u;
    std::memcpy(bytes.data()+bytes.size()-4,&sum,4);
    std::ofstream f("oxygen-altered.sav",std::ios::binary);
    assert(f.write(bytes.data(),bytes.size()));
}

void checkpoint(){
    auto h=grid();
    for(int i=0;i<H::count;++i){
        h.terrain[i]=(i%H::nx-30)*0.015;
        h.cells[i].water=(i%9)*0.02;
        h.cells[i].soil=0.5;
        if(i%3==0) h.substrate[i]=ColumnMaterial::Rock;
    }
    auto restart=h;
    h.aquifer.initialize(h,0,35,0.67);
    h.aquifer.state.cells[415].water+=800;
    // Zero calcite gives both rock and sand the same mineral cache key.
    // Sand alone has oxygen demand, so an erroneous cache hit is visible.
    assert(h.enableCarbonate(0,42,0.00025,Field::beachCarbonGm2));
    auto uncached=h;
    H::Forcing f;
    f.thermodynamic=true;
    f.rain=0.004;
    f.boundary.windMs=6;
    for(int t=0;t<11;++t){
        f.reuse=true;
        h.advance(0.1,f);
        f.reuse=false;
        uncached.advance(0.1,f);
    }
    audit(h);
    assert(h.aquifer.state.springs.water>0);
    Checkpoint live,ref;
    capture(live,h);
    capture(ref,uncached);
    assert(live.save("oxygen.sav") && ref.save("oxygen-ref.sav"));
    auto original=read("oxygen.sav");
    assert(original[4]==19 && original==read("oxygen-ref.sav"));
    live.carbonate.cells[0].ground.oxygen+=1;
    assert(!live.save("oxygen.sav") && read("oxygen.sav")==original);
    assert(live.load("oxygen.sav"));
    auto altered=original;
    altered.erase(altered.size()-15,2);
    saveBytes(altered);
    assert(!live.load("oxygen-altered.sav"));
    // The only chemistry block is evicted. Selection of the version and
    // the serialized bytes must be independent of the cache location.
    for(int id=1;id<=6;++id) visit(live,id);
    assert(!live.sectors.contains(0) && live.carbonate.cells.empty());
    assert(live.save("oxygen-cold.sav") && read("oxygen-cold.sav")[4]==19);
    Checkpoint loaded;
    assert(loaded.load("oxygen-cold.sav") && loaded.save("oxygen-ref.sav"));
    assert(read("oxygen-cold.sav")==read("oxygen-ref.sav"));
    visit(loaded,0);
    resume(restart,loaded);
    for(int t=0;t<25;++t){
        f.tide=0.13*std::sin(0.36*t);
        f.rain=t<5 ? 0.004 : 0;
        f.reuse=true;
        h.advance(0.1,f);
        restart.advance(0.1,f);
    }
    audit(h);
    audit(restart);
    live={};
    ref={};
    capture(live,h);
    capture(ref,restart);
    assert(live.save("oxygen.sav") && ref.save("oxygen-ref.sav"));
    assert(read("oxygen.sav")==read("oxygen-ref.sav"));
}

void legacy(){
    // The old carbonate record ended in ten double inventories, age and
    // two diagnostic floats per cell, with no oxygen readiness marker.
    Checkpoint legacy;
    legacy.carbonate.cells.resize(H::count);
    legacy.reservoirs[0].water=0.5;
    legacy.reservoirs[1].soil=0.125;
    assert(legacy.save("oxygen.sav"));
    auto bytes=read("oxygen.sav");
    const auto block=packState(std::vector<uint8_t>(H::count*(10*8+4+2*4)));
    const size_t marker=bytes.size()-4-8-block.size()-4-1;
    assert(bytes[marker]==0 && !std::memcmp(bytes.data()+marker+5,block.data(),block.size()));
    bytes.erase(marker,1);
    for(int version:{18,17}){
        bytes[4]=char(version);
        if(version==17) bytes.erase(bytes.size()-8,4);
        saveBytes(bytes);
        Checkpoint restored;
        assert(restored.load("oxygen-altered.sav") && !restored.carbonate.oxygenReady);
        auto h=grid();
        resume(h,restored);
        auto& s=h.carbonate.state;
        assert(s.oxygenReady && s.cells[0].labile>0 && s.cells[0].film.oxygen>0);
        near(s.cells[0].film.oxygen,0.5*O::saturation(h.columns[0].surfaceC,0));
        near(s.cells[1].soil.oxygen,0.125*O::saturation(h.columns[1].deepC,0));
        audit(h);
    }
}
} // namespace

int main(){
    chemistry();
    transport();
    coupling();
    checkpoint();
    legacy();
    std::puts("PASS dissolved oxygen, respiratory carbon, heat, transport, cache, migration and replay");
}
