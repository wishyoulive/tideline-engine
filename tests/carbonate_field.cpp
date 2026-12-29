#include "physics/engine/hydrology.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <limits>

namespace {
using namespace tl::phys;
using H=Hydrology;
using Field=CarbonateField;
constexpr double area=H::dx*H::dx;
#define CHECK(x) do { if(!(x)) { std::fprintf(stderr,"carbonate field line %d failed: %s\n",__LINE__,#x); std::abort(); } } while(false)

void near(double a,double b,double tol=1e-12) {
    if(!(std::abs(a-b)<=tol)) {
        std::fprintf(stderr,"expected %.17g, got %.17g, tolerance %.4g\n",b,a,tol);
        std::abort();
    }
}

H::Forcing closed() {
    H::Forcing f;
    f.infiltration=f.evaporation=f.drainage=f.salinity=0;
    f.boundary.atmosphere=false;
    return f;
}

void setup(H& h,double terrain=2) {
    h.reset();
    std::fill(h.terrain.begin(),h.terrain.end(),terrain);
    CHECK(!h.carbonate.enabled() && h.carbonate.state.cells.capacity()==0);
}

void conserved(const H& h) {
    const auto& field=h.carbonate;
    CHECK(Field::valid(field.state));
    auto r=field.residual();
    near(r.carbon,0,1e-7);
    near(r.calcium,0,1e-7);
    near(r.alkalinity,0,1e-7);
    auto& b=field.state.budget;
    near(b.reactionJ+b.sensibleJ+b.bathJ,0,1e-7);
}

// Independently account for the solvent, salt, sensible and latent heat of
// the surface and aquifer. The host already counts every reaction joule.
struct Ledger {
    long double water=0,salt=0,heat=0,carbon=0,calcium=0,alkalinity=0;
    explicit Ledger(const H& h) {
        for(int i=0;i<h.count;++i) {
            auto& c=h.cells[i];
            water+=c.water+c.snow+c.soil;
            salt+=c.salt+c.brine;
            heat+=columnEnergyJm2(h.columns[i],h.substrate[i],c);
            if(h.aquifer.enabled()) {
                auto& p=h.aquifer.state.cells[i];
                water+=p.water; salt+=p.salt; heat+=p.heat;
            }
            auto& q=h.carbonate.state.cells[i];
            carbon+=q.film.dic+q.soil.dic+q.ground.dic+q.film.calcite;
            calcium+=q.film.calcium+q.soil.calcium+q.ground.calcium+q.film.calcite;
            alkalinity+=q.film.alkalinity+q.soil.alkalinity+q.ground.alkalinity+2*q.film.calcite;
        }
        water*=area; salt*=area; heat*=area;
        carbon*=area; calcium*=area; alkalinity*=area;
    }

    void verify(const H& h) const {
        Ledger after(h);
        auto& b=h.budget;
        auto& a=h.aquifer.state;
        auto& q=h.carbonate.state.budget;
        const double dw=b.precipitation-b.evaporation-b.runoff+a.sea.water-a.uptake.water;
        const double ds=b.marineSalt-b.exportedSalt+a.sea.salt;
        const double de=b.externalJ-b.exportedJ+a.recharge.heat+a.sea.heat-a.uptake.heat;
        const double dc=q.rain.carbon+q.spray.carbon+q.sea.carbon-q.runoff.carbon+q.air;
        const double dca=q.spray.calcium+q.sea.calcium-q.runoff.calcium;
        const double da=q.spray.alkalinity+q.sea.alkalinity-q.runoff.alkalinity;
        near(double(after.water-water),dw,2e-6);
        near(double(after.salt-salt),ds,2e-5);
        near(double(after.heat-heat),de,0.2);
        near(double(after.carbon-carbon),dc,1e-7);
        near(double(after.calcium-calcium),dca,1e-7);
        near(double(after.alkalinity-alkalinity),da,1e-7);
        std::printf("Domain residuals water %.3g kg, salt %.3g g, heat %.3g J, C %.3g mol, Ca %.3g mol, alkalinity %.3g mol\n",
                    double(after.water-water)-dw,double(after.salt-salt)-ds,double(after.heat-heat)-de,
                    double(after.carbon-carbon)-dc,double(after.calcium-calcium)-dca,double(after.alkalinity-alkalinity)-da);
    }
};

void faceFlow() {
    H h;
    setup(h,5);
    constexpr int k=8*h.nx+8;
    h.terrain[k]=4; h.terrain[k+1]=3; h.terrain[k+2]=2;
    h.cells[k].water=5;
    h.cells[k].salt=150;
    h.cells[k+1].water=1;
    CHECK(h.enableCarbonate(0));
    auto& q=h.carbonate.state.cells;
    auto before=q[k].film;
    auto f=closed();
    h.advance(0.1,f);
    const double fraction=(5-h.cells[k].water)/5;
    CHECK(fraction>0 && h.cells[k+2].water>0);
    near(q[k+1].film.calcium,before.calcium*fraction);
    near(q[k+1].film.alkalinity,before.alkalinity*fraction);
    CHECK(q[k+2].film.calcium==0); // no same-step re-export
    conserved(h);

    setup(h,2);
    h.aquifer.state.cells.resize(h.count);
    h.aquifer.state.cells[k]=Groundwater::Parcel::liquid(100,3000,15);
    CHECK(h.enableCarbonate(0));
    const auto calcium=h.carbonate.state.cells[k].ground.calcium;
    h.advance(0.5,f);
    auto& g=h.aquifer.state.cells;
    auto& field=h.carbonate.state.cells;
    CHECK(g[k+1].water>0 && g[k+2].water==0);
    for(auto j:{k-1,k+1,k-h.nx,k+h.nx})
        near(field[j].ground.calcium,calcium*g[j].water/100);
    conserved(h);
}

void verticalTransport(bool groundwater) {
    H h;
    setup(h);
    if(groundwater) h.aquifer.state.cells.resize(h.count);
    h.cells[0].water=0.02;
    h.cells[0].salt=0.5;
    CHECK(h.enableCarbonate(0));
    auto& c=h.carbonate.state.cells[0];
    auto old=c.film;
    auto f=closed();
    f.infiltration=0.1;
    f.drainage=0.04;
    h.advance(0.1,f);
    near(c.film.dic,0.5*old.dic);
    near(c.soil.dic,0.3*old.dic);
    near(c.soil.calcium,0.3*old.calcium);
    auto& b=h.carbonate.state.budget;
    if(groundwater) {
        near(c.ground.alkalinity,old.alkalinity*0.2);
        near(c.ground.calcium,old.calcium*0.2);
        CHECK(!b.leached.carbon);
        // Roots take solvent only, rejecting both salt and carbonate.
        near(h.aquifer.withdraw(h,0,0.008*area),0.008*area);
        near(c.ground.calcium,old.calcium*0.2);
        near(c.soil.calcium,old.calcium*0.3);
    } else {
        near(b.leached.carbon,old.dic*0.2*area);
        near(b.leached.calcium,old.calcium*0.2*area);
    }
    conserved(h);
}

void boundaries() {
    H h;
    setup(h);
    h.terrain[0]=-1;
    h.cells[0].water=0.01; h.cells[0].salt=0.2;
    h.aquifer.state.cells.resize(h.count);
    constexpr int spring=20*h.nx;
    h.aquifer.state.cells[spring]=Groundwater::Parcel::liquid(1500,4500,15);
    CHECK(h.enableCarbonate(0));
    auto f=closed();
    f.salinity=35;
    h.advance(0.5,f);
    const auto& b=h.carbonate.state.budget;
    auto& a=h.aquifer.state;
    CHECK(a.sea.water>0 && a.springs.water>0 && b.sea.calcium>0);
    CHECK(b.runoff.calcium>0 && h.carbonate.state.cells[0].film.calcium==0);
    CHECK(h.carbonate.state.cells[0].ground.calcium>0);
    CHECK(h.carbonate.state.cells[spring].film.calcium>0);
    conserved(h);
    // Flood the spring with fresh water. A decrease in the signed sea
    // ledger can then only come from export of the existing pore solute.
    const double before=b.sea.calcium;
    h.terrain[spring]=-1;
    f.salinity=0;
    h.advance(0.5,f);
    CHECK(b.sea.calcium<before && h.carbonate.state.cells[spring].film.calcium==0);
    conserved(h);
}

void reactions() {
    H h;
    setup(h,-1);
    auto f=closed();
    f.salinity=35;
    CHECK(h.enableCarbonate());
    const auto initial=h.carbonate.state.cells[0].calciteGm2();
    for(unsigned tick=1;tick<=Field::groups;++tick) {
        h.advance(0.1,f);
        int sampled=0;
        for(auto& c:h.carbonate.state.cells) if(c.pH>0) {
            CHECK(c.pH>7 && c.omega>1 && c.calciteGm2()>initial);
            ++sampled;
        }
        CHECK(sampled==int(tick*h.count/Field::groups));
        conserved(h);
    }
    const auto& b=h.carbonate.state.budget;
    CHECK(b.dissolved<0 && b.sea.calcium>0 && b.bathJ!=0 && b.sensibleJ==0);
    near(b.sea.calcium,-b.dissolved);
    CHECK(h.budget.runoff==0 && h.budget.precipitation==0);

    // Paired isolated columns. Thermal energy changes only by reaction
    // heat, while the control has no mineral and no active gas interface.
    setup(h);
    for(auto& c:h.cells) c.water=0.03;
    auto control=h;
    CHECK(h.enableCarbonate());
    const double before=h.energyJ();
    const double sealed=h.carbonate.infiltrationRatio(0,h.substrate[0]);
    CHECK(sealed>0 && sealed<1);
    f=closed();
    f.thermodynamic=true;
    h.advance(0.1,f);
    control.advance(0.1,f);
    const auto& budget=h.carbonate.state.budget;
    CHECK(budget.dissolved>0 && budget.sensibleJ>0);
    CHECK(h.columns[0].surfaceC>control.columns[0].surfaceC);
    CHECK(h.carbonate.infiltrationRatio(0,h.substrate[0])>sealed);
    near(h.energyJ()-before,budget.sensibleJ,0.001);
    near(h.budget.externalJ,budget.sensibleJ,1e-10);
    f.infiltration=0.1;
    h.advance(0.1,f);
    control.advance(0.1,f);
    CHECK(h.cells[0].soil<control.cells[0].soil);
    near(h.cells[0].soil,0.01*h.carbonate.infiltrationRatio(0,h.substrate[0]));
    conserved(h);
    CHECK(h.enableCarbonate(1.0));
    CHECK(h.carbonate.infiltrationRatio(0,h.substrate[0])==0);
    auto old=h.cells[0].soil;
    h.advance(0.1,f);
    CHECK(h.cells[0].soil==old);
}

void match(const H& a,const H& b) {
    auto exact=[](const auto& x,const auto& y) {
        return x.size()==y.size() && std::memcmp(x.data(),y.data(),x.size()*sizeof(x[0]))==0;
    };
    CHECK(exact(a.cells,b.cells) && exact(a.columns,b.columns));
    CHECK(exact(a.aquifer.state.cells,b.aquifer.state.cells));
    CHECK(std::memcmp(&a.budget,&b.budget,sizeof(a.budget))==0);
    if(!a.carbonate.enabled() || !b.carbonate.enabled()) return;
    const auto& x=a.carbonate.state;
    const auto& y=b.carbonate.state;
    CHECK(x.phase==y.phase && std::memcmp(&x.budget,&y.budget,sizeof(x.budget))==0);
    for(int i=0;i<H::count;++i) {
        auto& u=x.cells[i];
        auto& v=y.cells[i];
        CHECK(u.wetTicks==v.wetTicks && u.pH==v.pH && u.omega==v.omega);
        CHECK(std::memcmp(&u.film,&v.film,sizeof(u.film))==0);
        CHECK(std::memcmp(&u.soil,&v.soil,sizeof(u.soil))==0);
        CHECK(std::memcmp(&u.ground,&v.ground,sizeof(u.ground))==0);
    }
}

void integrated() {
    H h;
    setup(h);
    for(int i=0;i<h.count;++i) {
        h.terrain[i]=(i%h.nx-16)*0.035;
        h.substrate[i]=ColumnMaterial(i%3);
        h.cells[i].water=(i%8)*0.02;
        h.cells[i].soil=0.65;
        h.cells[i].brine=1.5;
    }
    h.aquifer.initialize(h,0,35,0.67);
    h.aquifer.state.cells[415].water+=450;
    h.refresh();
    auto f=H::Forcing{};
    f.thermodynamic=true;
    f.rain=0.008;
    f.boundary.solarWm2=600;
    f.boundary.seaC=17;
    auto passive=h;
    auto bare=h;
    CHECK(passive.enableCarbonate(0));
    for(int i=0;i<6;++i) {
        bare.advance(0.1,f);
        passive.advance(0.1,f);
    }
    match(passive,bare);
    CHECK(passive.budget.airSensibleJ!=0);

    CHECK(h.enableCarbonate());
    Ledger before(h);
    f.boundary.windMs=5;
    for(int i=0;i<11;++i) h.advance(0.1,f);
    conserved(h);
    auto copy=h;
    copy.disableCarbonate();
    CHECK(copy.restoreCarbonate(h.carbonate.state));
    for(int i=0;i<23;++i) {
        f.rain=i<8 ? 0.004 : 0;
        f.tide=0.13*std::sin(0.36*i);
        h.advance(0.1,f);
        copy.advance(0.1,f);
    }
    match(h,copy);
    conserved(h);
    before.verify(h);
    auto& b=h.carbonate.state.budget;
    CHECK(b.rain.carbon>0 && b.spray.carbon>0 && b.air!=0 && b.sensibleJ!=0);
    auto reject=[&](auto damage) {
        auto broken=h.carbonate.state;
        damage(broken);
        CHECK(!Field::valid(broken));
        CHECK(!copy.restoreCarbonate(broken));
        match(h,copy);
    };
    reject([](auto& s){s.cells.pop_back();});
    reject([](auto& s){s.cells[6].film.calcium=-1;});
    reject([](auto& s){s.cells[20].soil.calcite=1;});
    reject([](auto& s){s.cells.back().ground.gas=1;});
    reject([](auto& s){s.phase=Field::groups;});
    reject([](auto& s){s.cells[1].wetTicks=Field::groups;});
    reject([](auto& s){s.cells[100].omega=std::numeric_limits<float>::infinity();});
    reject([](auto& s){s.budget.initial.calcium+=1;});
    reject([](auto& s){s.budget.bathJ+=1;});
    reject([](auto& s){s.co2Pa=std::numeric_limits<double>::quiet_NaN();});
    CHECK(h.restoreCarbonate({}) && !h.carbonate.enabled());
    CHECK(!h.enableCarbonate(-1));
    h.reset();
    CHECK(!h.carbonate.enabled() && !h.restoreCarbonate(copy.carbonate.state));
}

void benchmark() {
    H plain;
    setup(plain);
    for(int i=0;i<plain.count;++i) {
        plain.terrain[i]=(i%plain.nx-40)*0.04;
        plain.cells[i].water=(i%100)*0.0008;
        plain.cells[i].soil=1;
    }
    plain.aquifer.initialize(plain,0,35,0.7);
    auto active=plain;
    CHECK(active.enableCarbonate());
    H::Forcing f;
    f.thermodynamic=true;
    f.rain=0.002;
    f.boundary.windMs=5;
    std::array<double,48> water,reactive;
    auto measure=[&](H& h) {
        auto start=std::clock();
        h.advance(0.1,f);
        return 1000.*(std::clock()-start)/CLOCKS_PER_SEC;
    };
    for(size_t i=0;i<water.size();++i) {
        water[i]=measure(plain);
        reactive[i]=measure(active);
    }
    std::sort(water.begin(),water.end());
    std::sort(reactive.begin(),reactive.end());
    std::printf("Median CPU ms/tick for %d cells, water %.3f, reactive %.3f\n",
                H::count,water[water.size()/2],reactive[reactive.size()/2]);
    conserved(active);
}
} // namespace

int main(int argc,char**) {
    faceFlow();
    verticalTransport(false);
    verticalTransport(true);
    boundaries();
    reactions();
    integrated();
    if(argc>1) benchmark();
    std::puts("PASS carbonate field transport, mineral permeability, heat, replay and rejection");
}
