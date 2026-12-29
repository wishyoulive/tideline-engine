#include "sim/atmosphere.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>

using namespace tl;
namespace w=tl::phys::w3d;

double water(const Atmosphere& a){
    return a.model().totalWaterKg()+a.model().totalPrecipKg();
}
void validate(const Atmosphere& a){
    const auto& out=a.now;
    assert(out.optics.cloudFraction>=0 && out.optics.cloudFraction<=1);
    assert(out.humidity>=0 && out.humidity<=1);
    assert(out.pressure>90000 && out.pressure<120000);
    assert(out.liquid>=0 && out.snow>=0 && out.liquid+out.snow<=Precipitation::maxFlux+1e-12);
    double tau=0;
    for(auto v:a.volume){
        assert(v.x>=0 && v.y>=0 && v.z>=0 && std::isfinite(v.w));
        tau+=v.x+v.y;
    }
    tau*=Atmosphere::dz/64;
    assert(std::abs(tau-out.optics.opticalDepth)<2e-6*std::max(1.,tau));
    assert(a.sum.suppliedLiquid<=a.sum.liquidKgM2+1e-12);
    assert(a.sum.suppliedSnow<=a.sum.snowKgM2+1e-12);
}
int main(int argc,char** argv){
    Atmosphere::Site site;
    Atmosphere::Forcing forcing;
    Atmosphere clear,cloudy;
    site.cover=0;
    clear.init(site,forcing);
    site.cover=0.96;
    cloudy.init(site,forcing);
    validate(cloudy);
    validate(clear);
    assert(clear.now.solar>cloudy.now.solar && cloudy.now.optics.liquidRadiusM>0);
    auto corrupt=clear.snapshot();
    auto original=cloudy.snapshot();
    for(size_t i:{size_t(0),size_t(5),corrupt.size()-1}){
        auto invalid=corrupt;
        invalid[i]=std::numeric_limits<double>::quiet_NaN();
        assert(!cloudy.restore(invalid) && original==cloudy.snapshot());
    }
    corrupt.pop_back();
    assert(!cloudy.restore(corrupt));
    assert(!cloudy.advance(-1,forcing));
    forcing.vapourKg=-1e10;
    assert(!cloudy.advance(.1,forcing));
    assert(original==cloudy.snapshot());
    const double sw=clear.now.solar;
    forcing.cosine=0;
    forcing.resolvedM2=Atmosphere::area;
    forcing.vapourKg=2.3;
    forcing.sensibleJ=1468.;
    assert(clear.advance(.1,forcing));
    assert(clear.now.solar==0 && clear.sum.localVapourKg==forcing.vapourKg);
    assert(clear.sum.localSensibleJ==forcing.sensibleJ);
    assert(clear.sum.marineSensibleJ==0 && clear.sum.marineVapourKg==0);
    printf("Ground solar flux %.2f to %.2f W/m² at fixed sun angle\n",sw,cloudy.now.solar);
    // Warm, saturated marine feed. Recreate the sustained convection
    // regression with --long, including the former 6000 s instability.
    const bool stress=argc>1 && std::strcmp(argv[1],"--long")==0;
    forcing=Atmosphere::Forcing{};
    forcing.resolvedM2=20000;
    forcing.rate=60;
    site.base=325;
    site.nuclei=18e6;
    site.airC=24;
    site.seaC=29;
    forcing.seaC=site.seaC;
    site.humidity=1;
    site.cover=.95;
    Atmosphere a,b;
    a.init(site,forcing);
    double start=water(a),bulk=0,peak=0,worst=0;
    const int count=stress?1800:160;
    for(int k=0;k<count;++k){
        forcing.vapourKg=0.15*std::cos(0.10*k);
        forcing.sensibleJ=300*std::sin(0.081*k);
        assert(a.advance(0.1,forcing));
        validate(a);
        peak=std::max(peak,a.now.wind);
        const auto& g=a.model();
        bulk+=std::accumulate(g.latHeatCol.begin(),g.latHeatCol.end(),0.)*6*Atmosphere::area/w::Lv0;
        const double expected=start+bulk+a.sum.externalVapourKg+a.sum.localVapourKg;
        worst=std::max(worst,std::abs(water(a)-expected)/start);
        if(k==69) assert(b.restore(a.snapshot()));
        if(k>69 && k<85){
            assert(b.advance(.1,forcing));
            assert(a.snapshot()==b.snapshot());
            assert(std::memcmp(a.volume.data(),b.volume.data(),sizeof(a.volume))==0);
        }
        if(k%200==0){
            Atmosphere replay;
            assert(replay.restore(a.snapshot()) && replay.snapshot()==a.snapshot());
        }
    }
    printf("%.0f s, peak wind %.6f m/s, rain %.8f kg/m², relative water residual %.4g\n",
           a.elapsed(),peak,a.sum.liquidKgM2,worst);
    std::fflush(stdout);
    assert(peak<30 && a.sum.liquidKgM2>1e-6 && worst<1e-9);
    puts("PASS surface coupling, optics, restart, rainfall, advective water budget and stable marine winds");
}
