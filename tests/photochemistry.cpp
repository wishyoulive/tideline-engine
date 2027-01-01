#include "physics/engine/photochemistry.h"
#include "physics/engine/thermo_db.h"
#include "sim/atmosphere.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

using namespace tl;
namespace p=phys::photo;
namespace w=phys::w3d;

static void near(double x,double y,double eps=1e-11){
    if(std::abs(x-y)<=eps*std::max(1.,std::abs(y))) return;
    std::fprintf(stderr,"%.17g vs %.17g (relative tolerance %.3g)\n",x,y,eps);
    std::abort();
}
static void kinetics(){
    phys::thermo_db::ThermoDatabase db;
    auto h=[&](const char* name){
        int i=db.findSpecies(name);
        assert(i>=0);
        return db.enthalpyMolar(i,298.15);
    };
    auto heat=h("NO")+h("O3")-h("NO2")-h("O2");
    std::printf("Database reaction enthalpy %.3f J/mol, rate(298 K) %.6g /ppb/s\n",
                -heat,p::titrationRate(298.,1.2));
    near(heat,p::heatPerMole,1e-6);
    near(p::titrationRate(298.,1.2),.000468,1e-5);
    near(p::clearRate(1.,1361.),.008920,1e-5);
    assert(p::clearRate(-.5,1361.)==0 && p::clearRate(.8,0)==0);
    double worst=0;
    // Independent small-step RK4 integral from the reactants themselves.
    for(double day:{0.,.1,1.}) for(double temp:{208.,270.,309.})
    for(double no:{0.,.2,2.,55.}) for(double no2:{0.,1.,45.}) for(double o3:{0.,.2,55.}){
        p::Parcel start{no,no2,o3},q=start;
        const double j=p::clearRate(day,1361.), k=p::titrationRate(temp,1.18);
        p::react(q,k,j,75.);
        const auto f=[&](double extent){return k*(no-extent)*(o3-extent)-j*(no2+extent);};
        double x=0;
        const double dt=.0125;
        for(int i=0;i<6000;++i){
            double a=f(x), b=f(x+dt*.5*a), c=f(x+dt*.5*b), d=f(x+dt*c);
            x+=dt/6*(a+2*(b+c)+d);
        }
        worst=std::max(worst,std::abs(q.no2-no2-x));
        near(q.nitrogen(),start.nitrogen());
        near(q.oxidant(),start.oxidant());
        near(q.no2,no2+x,1e-10);
        auto whole=q;
        p::react(q,k,j,1.e12);
        assert(q.no>=0 && q.no2>=0 && q.o3>=0);
        near(k*q.no*q.o3,j*q.no2,1e-12);
        q=start;
        for(int i=0;i<3;++i) p::react(q,k,j,25.);
        near(q.no2,whole.no2);
    }
    std::printf("Maximum difference from RK4 %.3g ppb\n",worst);
}

static void column(){
    w::WeatherConfig cfg;
    cfg.nx=3; cfg.ny=1; cfg.nz=6;
    cfg.dx=cfg.dy=1000; cfg.dz=375;
    cfg.traceChemistry=cfg.radiation=true;
    w::WeatherModel3D m(cfg);
    m.initializeReferenceState(.5,false);
    std::fill(m.no2Ppb.begin(),m.no2Ppb.end(),20.);
    const auto a=m.cidx(0,0,0), b=m.cidx(1,0,0), c=m.cidx(2,0,0);
    m.computeRadiation();
    assert(m.photoLight[a]>0 && m.photoLight[b]==m.photoLight[a]);
    const double clear=m.swDownSurfCol[2];
    // A neighbouring cloudy column must not share the clear-column cache.
    m.qc[m.cidx(1,0,3)]=.001;
    m.o3Ppb[c]=180.;
    m.computeRadiation();
    assert(m.photoLight[b]<.6*m.photoLight[a] && m.swDownSurfCol[2]<clear);
    const double before=m.tempAt(0,0,0);
    m.reactTraceGases(15.);
    assert(m.noPpb[a]>m.noPpb[b] && m.noPpb[b]>0);
    near(w::Cpd*(m.tempAt(0,0,0)-before),-m.noPpb[a]*p::molesPerKg*p::heatPerMole,1.e-9);
    const auto lit=m.o3Ppb[a];
    m.setSolarForcing(0,1361.);
    m.computeRadiation();
    assert(m.photoLight[a]==0 && m.photoLight[b]==0);
    m.reactTraceGases(120.);
    assert(m.o3Ppb[a]<lit && m.noPpb[a]>0);
    const auto state=m.snapshot();
    w::WeatherModel3D again(cfg);
    assert(!again.restore(state)); // Header includes solar forcing.
    again.setSolarForcing(0,1361.);
    assert(again.restore(state) && again.snapshot()==state);
    // Optional droplet number precedes the gas fields in the exchange layout.
    // With it disabled, NO remains in slot eight.
    struct Flow: w::TracerBoundary{
        int hits=0;
        Mix crossing(bool,int,int,double,double,const Mix& q) override {
            assert(q[7]==0 && q[8]>=0 && q[9]>0 && q[10]>0);
            ++hits;
            return q;
        }
    } flow;
    m.step(.01,&flow);
    assert(flow.hits>0);
}

static void nested(int steps){
    Atmosphere a,copy;
    Atmosphere::Site site;
    site.regional=true;
    site.noxPpb=15;
    site.ozonePpb=32;
    site.cover=.65; site.wind=12; site.heading=.81;
    Atmosphere::Forcing f;
    f.rate=10;
    a.init(site,f);
    const auto initial=a.snapshot();
    assert(initial.front()==4 && initial.size()<=Atmosphere::maxState);
    const auto b0=a.region()->budget();
    const auto& m=a.model();
    auto inventory=[&]{
        double n=0,o=0;
        for(size_t i=0;i<m.o3Ppb.size();++i){
            double mol=Atmosphere::area*Atmosphere::dz*m.rho0Cell[i]*p::molesPerKg;
            p::Parcel q{m.noPpb[i],m.no2Ppb[i],m.o3Ppb[i]};
            assert(q.no>=0 && q.no2>=0 && q.o3>=0);
            n+=q.nitrogen()*mol; o+=q.oxidant()*mol;
        }
        return std::pair{n,o};
    };
    const auto [n0,o0]=inventory();
    double error=0,total=0;
    for(int t=0;t<steps;++t){
        f.cosine=std::max(0.,std::sin(6.28*t/steps));
        if(t==steps/2) a.setWind(17.,-2.2);
        assert(a.advance(.1,f));
        if(t==21) assert(copy.restore(a.snapshot()) && copy.snapshot()==a.snapshot());
        if(t>21 && t<40) assert(copy.advance(.1,f) && copy.snapshot()==a.snapshot());
        const auto b=a.region()->budget();
        const auto [n,o]=inventory();
        auto track=[&](double v,double ref){
            error=std::max(error,std::abs(v-ref)/ref);
            near(v,ref,1.e-9);
        };
        track(n-b.intoFineNitrogenMol,n0);
        track(o-b.intoFineOxidantMol,o0);
        track(b.nitrogenMol+b.intoFineNitrogenMol,b0.nitrogenMol);
        track(b.oxidantMol+b.intoFineOxidantMol,b0.oxidantMol);
        total=std::max(total,std::abs(b.intoFineNitrogenMol));
    }
    std::printf("Trace gases %d s, NOx exchanged %.7g mol, max relative imbalance %.4g, %zu values\n",
                steps,total,error,initial.size());
    assert(total>1 && error<1.e-10);
    auto frozen=a.snapshot(), invalid=frozen;
    invalid.back()=-1;
    assert(!a.restore(invalid) && a.snapshot()==frozen);
    invalid=frozen;
    invalid[0]=3;
    assert(!a.restore(invalid) && a.snapshot()==frozen);
    invalid=frozen;
    invalid[invalid.size()-2]=std::numeric_limits<double>::infinity();
    assert(!a.restore(invalid) && a.snapshot()==frozen);
    site.noxPpb=0;
    copy.init(site,f);
    assert(copy.snapshot().front()==3 && a.restore(copy.snapshot()) && a.snapshot()==copy.snapshot());
}

int main(int argc,char**){
    kinetics(); column(); nested(argc>1 ? 3600 : 120);
    std::puts("PASS NO2 photolysis, ozone titration, two-way exchange, light and thermal budgets");
}
