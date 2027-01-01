#include "sim/atmosphere.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>

using namespace tl;
namespace w=phys::w3d;

static void compare(double x,double y,double tolerance){
    if(std::abs(x-y)<=tolerance) return;
    std::fprintf(stderr,"%.17g vs %.17g (+/- %.9g)\n",x,y,tolerance);
    std::abort();
}

static void tracer(){
    // A uniform translating layer with two equal opposing streams. No
    // vapour initially inside. The regional air is allowed to import a
    // phase that the fast isolated-grid path would discard.
    w::WeatherConfig cfg;
    cfg.nx=cfg.ny=cfg.nz=8;
    cfg.dx=cfg.dy=1000;
    cfg.dz=375;
    cfg.spectrumRain=true;
    cfg.surfaceFluxes=cfg.radiation=false;
    cfg.turbulence=w::TurbulenceScheme::None;
    cfg.microphysics=w::MicrophysicsScheme::None;
    w::WeatherModel3D model(cfg);
    model.initializeReferenceState(0.,false);
    for(int k=0;k<8;++k) for(int j=0;j<8;++j) for(int i=0;i<=8;++i)
        model.u[model.uidx(i,j,k)]=(j%2==0 ? 6. : -6.);
    struct Flow final : w::TracerBoundary {
        double east=0,west=0;
        Mix crossing(bool x,int line,int,double speed,double weight,const Mix& outgoing) override {
            if(!x) return outgoing;
            assert((speed>0)==(line%2==0));
            Mix value=outgoing;
            value[1]=speed>0 ? .001 : .003;
            value[3]=.00002;
            (speed>0?east:west)+=weight*std::abs(speed);
            return value;
        }
    } flow;
    model.step(.2,&flow);
    assert(flow.east>0 && flow.west>0);
    for(int k=0;k<8;++k) for(int j=0;j<8;++j){
        double total=0,ice=0;
        for(int i=0;i<8;++i){
            int c=model.cidx(i,j,k);
            total+=model.qv[c]; ice+=model.qi[c];
            if(i>=2 && i<6) assert(model.qv[c]==0 && model.qi[c]==0);
        }
        const int inlet=model.cidx(j%2==0 ? 0 : 7,j,k);
        assert(model.qv[inlet]>.98*total);
        compare(total,.2*6./1000*(j%2==0 ? .001 : .003),1.e-12);
        compare(ice,.2*6./1000*.00002,1.e-12);
    }
}

static void checkOptics(const Atmosphere& a){
    auto field=a.region()->optics(a.volume);
    double rain=0;
    for(int k=0;k<8;++k) for(int j=0;j<8;++j) for(int i=0;i<8;++i){
        const auto p=field[a.model().cidx(i,j,k)];
        assert(p.x>=0 && p.y>=0 && p.z>=0 && std::isfinite(p.w+p.x+p.y+p.z));
        if(!RegionalWeather::covered(i,j)){
            const auto b=a.region()->grid().cellOptics(i,j,k);
            assert(p.x==float(b.liquid/Atmosphere::dz) && p.y==float(b.ice/Atmosphere::dz));
            rain+=p.z;
            continue;
        }
        double value[4]{};
        for(int y=0;y<4;++y) for(int x=0;x<4;++x){
            auto q=a.volume[a.model().cidx(4*(i-3)+x,4*(j-3)+y,k)];
            value[0]+=q.x; value[1]+=q.y; value[2]+=q.z; value[3]+=q.w;
        }
        compare(p.x,value[0]/16,1e-7);
        compare(p.y,value[1]/16,1e-7);
        compare(p.z,value[2]/16,1e-7);
        compare(p.w,value[3]/16,2e-6);
    }
    assert(std::isfinite(rain));
}

static void regional(double heading,double temp,double speed,int count){
    Atmosphere a,replay;
    Atmosphere::Site site;
    site.regional=true;
    site.cover=.78;
    site.airC=temp;
    site.humidity=.96;
    site.wind=speed;
    site.heading=heading;
    site.base=470;
    site.top=3000;
    site.nuclei=25e6;
    site.seaC=temp+2;
    Atmosphere::Forcing f;
    f.rate=10;
    f.seaC=site.seaC;
    a.init(site,f);
    assert(a.region());
    const auto start=a.region()->budget();
    const double fineStart=a.model().totalWaterKgInclPrecip(),outerStart=start.airKg+start.precipKg;
    assert(outerStart>fineStart*8);
    double bulk=0,maxInner=0,maxOuter=0;
    auto initial=a.snapshot();
    assert(initial.front()==3 && initial.size()<=Atmosphere::maxState);
    checkOptics(a);
    for(int step=0;step<count;++step){
        f.vapourKg=.1*std::cos(.002*step);
        f.sensibleJ=10*std::sin(.003*step);
        f.cosine=.51+.35*std::sin(.03*step);
        if(step==count/2) a.setWind(speed,heading+3.);
        const int steps=int(a.model().lastSteps);
        assert(a.advance(.1,f));
        assert(steps+1==a.model().lastSteps);
        auto b=a.region()->budget();
        auto& g=a.model();
        bulk+=std::accumulate(g.latHeatCol.begin(),g.latHeatCol.end(),0.)*Atmosphere::area/w::Lv0;
        const double fine=g.totalWaterKgInclPrecip();
        const double dFine=fine-fineStart-bulk-a.sum.localVapourKg-b.intoFineKg;
        const double dOuter=b.airKg+b.precipKg-outerStart-b.fromSurfaceKg+b.intoFineKg;
        maxInner=std::max(maxInner,std::abs(dFine)/fineStart);
        maxOuter=std::max(maxOuter,std::abs(dOuter)/outerStart);
        assert(a.sum.externalVapourKg==0 && a.sum.externalSensibleJ==0);
        assert(std::isfinite(b.intoFineJ+b.fromSurfaceJ+fine+dOuter));
        if(step==12){
            assert(replay.restore(a.snapshot()) && replay.snapshot()==a.snapshot());
        }
        if(step>12 && step<29){
            assert(replay.advance(.1,f));
            assert(replay.snapshot()==a.snapshot());
            auto u=replay.region()->optics(replay.volume),v=a.region()->optics(a.volume);
            assert(!std::memcmp(u.data(),v.data(),sizeof(u)));
        }
        if(step%100==0) checkOptics(a);
    }
    const auto b=a.region()->budget();
    std::printf("%.0f s at %.0f C, net import %.7g kg, exterior rain %.7g kg, water residual inner %.4g outer %.4g\n",
                a.elapsed(),temp,b.intoFineKg,b.precipKg,maxInner,maxOuter);
    std::fflush(stdout);
    assert(maxInner<1e-9 && maxOuter<1e-10);
    assert(std::abs(b.intoFineKg)>100 && std::abs(b.intoFineJ)>10000 && b.precipKg>0);
    auto bytes=a.snapshot();
    const size_t offset=bytes.size()-RegionalWeather::stateSize;
    auto reject=[&](size_t index,double value){
        auto bad=bytes;
        bad[index]=value;
        assert(!a.restore(bad) && a.snapshot()==bytes);
    };
    reject(offset,std::numeric_limits<double>::quiet_NaN());
    reject(offset+4,0.);
    reject(offset+6,bytes[offset+5]+1.);
    reject(offset+7,-1.);
    reject(bytes.size()-1,-1.);
    reject(0,2.);
    bytes.pop_back();
    assert(!a.restore(bytes));
}

static void clearEye(){
    Atmosphere eye,storm;
    Atmosphere::Site site;
    site.regional=true;
    site.cover=0;
    eye.init(site,{});
    assert(eye.now.sky.cloudFraction==0 && eye.now.extinction==0);
    site.cover=.6;
    storm.init(site,{});
    auto dry=eye.snapshot(),wet=storm.snapshot();
    std::copy(wet.end()-RegionalWeather::stateSize,wet.end(),dry.end()-RegionalWeather::stateSize);
    assert(eye.restore(dry));
    assert(eye.now.optics.cloudFraction==0 && eye.now.sky.cloudFraction>.4 && eye.now.extinction>0);
    const auto& m=eye.region()->grid();
    double tau=0,cloud=0;
    for(int j=0;j<8;++j) for(int i=0;i<8;++i) if(!RegionalWeather::covered(i,j)){
        auto column=m.cloudOptics(i,j);
        tau+=column.opticalDepth;
        cloud+=column.cloudFraction;
    }
    compare(eye.now.sky.opticalDepth,tau/60,1e-12);
    compare(eye.now.sky.cloudFraction,cloud/60,1e-12);
    std::array<bool,64> none{};
    assert(m.meanCloudOptics(none).opticalDepth==0);
    assert(m.meanCloudOptics(std::span(none).first(63)).opticalDepth==0);
}

int main(int argc,char**){
    tracer();
    clearEye();
    regional(.32,23,11,argc>1?3600:180);
    regional(-2.19,-6,19,120);
    regional(2.95,14,3.5,100);
    regional(.785,30,80,130);
    std::puts("PASS 32 km weather, two-way interfaces, restricted optics, conservation, restart and corruption");
}
