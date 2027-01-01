#include "sim/atmosphere.h"
#include <array>
#include <cmath>
#include <numeric>

namespace tl {
namespace w=phys::w3d;
namespace {
constexpr double tau=6.283185307179586;
double unit(double value){ return std::clamp(value,0.,1.); }
// Neutral log wind profile between a 10 m instrument and cell centre.
double windFactor(){ return std::log(0.5*Atmosphere::dz/0.01)/std::log(10/0.01); }
constexpr double tolerance=1.e-10;
}

void Atmosphere::setup(bool gases){
    w::WeatherConfig cfg;
    cfg.nx=cfg.ny=cfg.nz=side;
    cfg.dx=cfg.dy=dx;
    cfg.dz=dz;
    cfg.ref.surfacePressure=pressure;
    cfg.ref.surfaceTemp=surfaceK;
    cfg.coriolisF=coriolis;
    cfg.gravity=gravity;
    cfg.cloudNumberM3=nuclei;
    cfg.spectrumRain=true;
    cfg.traceChemistry=gases;
    cfg.microphysics=w::MicrophysicsScheme::Full;
    cfg.turbulence=w::TurbulenceScheme::Smagorinsky;
    cfg.radiation=cfg.surfaceFluxes=cfg.prognosticSkinTemp=true;
    cfg.solarConstant=solar;
    cfg.cosSolarZenith=cosine;
    cfg.surfaceType.resize(side*side);
    for(int j=0;j<=mid;++j) for(int i=0;i<side;++i)
        cfg.surfaceType[j*side+i]=1;
    grid=std::make_unique<Model>(cfg);
    spray=std::make_unique<MarineAerosol>();
    grid->setResolvedSurface(mid,mid,resolved);
}

void Atmosphere::setWind(double speed,double radians){
    targetX=windFactor()*std::clamp(speed,0.,80.)*std::sin(radians);
    targetZ=windFactor()*std::clamp(speed,0.,80.)*std::cos(radians);
}

void Atmosphere::init(const Site& site,const Forcing& f){
    *this=Atmosphere{};
    surfaceK=std::clamp(site.airC+273.15,220.,325.);
    pressure=std::clamp(site.pressure,50000.,150000.);
    gravity=std::clamp(site.gravity,0.1,25.);
    relativeHumidity=unit(site.humidity);
    nuclei=std::clamp(site.nuclei,1.e6,1.e10);
    coriolis=2*7.292115e-5*std::sin(site.latitude*tau/360);
    resolved=unit(f.resolvedM2/area);
    solar=std::clamp(f.solar,0.,10000.);
    cosine=unit(f.cosine);
    setup(site.regional && site.noxPpb>0);
    setWind(site.wind,site.heading);
    initializeAir(*grid,site);
    if(site.regional){
        surroundings.reset(new RegionalWeather(*grid));
        auto distant=site;
        distant.seed^=0x523cada5u;
        initializeAir(surroundings->coarse,distant);
    }
    spray->initialize(*grid,{f.seaSalinity,f.marineFraction,resolved,windFactor()});
    describe();
}

void Atmosphere::initializeAir(Model& a,const Site& site){
    a.initializeReferenceState(relativeHumidity,true);
    // The initial maritime profile is specified by water mixing ratios.
    // Only the initial condition uses the seeded horizontal wave spectrum.
    // Subsequent cloud and rain masses are prognostic.
    std::array<double,side*side> rank{};
    auto phase=[seed=site.seed](int k){
        uint32_t h=seed+uint32_t(k)*0x9e3779b9u;
        h=(h^(h>>16))*0x7feb352du;
        return tau*double(h^(h>>15))/4294967296.;
    };
    for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        double x=tau*i/side,z=tau*j/side;
        rank[a.colidx(i,j)]=std::cos(x+phase(1))+0.75*std::cos(z+x+phase(2))+
            0.5*std::sin(2*x-z+phase(3))+0.3*std::cos(2*z+x+phase(4));
    }
    auto sorted=rank;
    std::sort(sorted.begin(),sorted.end());
    const double base=std::clamp(site.base,0.,(side-1)*dz);
    const double top=std::clamp(site.top,base+dz,side*dz);
    const double cover=unit(site.cover);
    for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        const int col=a.colidx(i,j);
        double quantile=(0.5+(std::lower_bound(sorted.begin(),sorted.end(),rank[col])-sorted.begin()))/rank.size();
        double core=unit((quantile+cover-1)/std::max(cover,0.001));
        double patch=std::clamp(site.variability,0.,2.)*(quantile-0.5);
        a.surfaceT[col]=a.surfaceType[col] ? std::clamp(site.seaC+273.15,265.,323.) : surfaceK;
        for(int k=0;k<side;++k){
            const int c=a.cidx(i,j,k);
            double p=a.presRef[k],t=a.tempAt(i,j,k);
            double stage=(a.zCenter(k)-base)/(top-base);
            if(a.config().traceChemistry){
                // Start with more NO2 in surface air. Horizontal modulation
                // uses the same air masses that set the humidity profile.
                // This is an initial inventory. No source replenishes it.
                a.noPpb[c]=0;
                a.no2Ppb[c]=std::clamp(site.noxPpb,.0,500.)*(1+.4*patch)*std::exp(-a.zCenter(k)/1200.);
                a.o3Ppb[c]=std::clamp(site.ozonePpb,.0,500.);
            }
            double profile=stage>0 && stage<1 ? 4*stage*(1-stage) : 0;
            double sat=w::satMixingRatio(t,p,t<258.15);
            double rh=unit(relativeHumidity+0.12*patch+0.16*profile);
            a.qv[c]=sat*rh;
            if(core>0 && profile>0){
                double condensate=(0.00008+0.00065*core)*profile/a.rho0Cell[c];
                double ice=unit((268.15-t)/20);
                a.qv[c]=sat;
                a.qc[c]=condensate*(1-ice);
                a.qi[c]=condensate*ice;
                a.cloudDrops[c]=a.qc[c]>0 ? nuclei/a.rho0Cell[c] : 0.;
            }
        }
    }
    // A horizontally uniform velocity in each layer is divergence free.
    for(int k=0;k<side;++k){
        double shear=std::log(a.zCenter(k)/0.01)/std::log(0.5*dz/0.01);
        for(int j=0;j<side;++j) for(int i=0;i<=side;++i) a.u[a.uidx(i,j,k)]=targetX*shear;
        for(int j=0;j<=side;++j) for(int i=0;i<side;++i) a.v[a.vidx(i,j,k)]=targetZ*shear;
    }
    a.computeRadiation();
}

void Atmosphere::advectBoundary(double dt,double relaxation){
    auto& a=*grid;
    // Relax the plane mean without exciting a divergent point jet. Leave
    // local currents, convection and vertical velocities to the projection.
    double relax=-std::expm1(-dt/std::max(10.,relaxation));
    for(int k=0;k<side;++k){
        double u=0,v=0;
        for(int j=0;j<side;++j) for(int i=0;i<side;++i){
            u+=a.u[a.uidx(i,j,k)];
            v+=a.v[a.vidx(i,j,k)];
        }
        const double shear=std::log(a.zCenter(k)/0.01)/std::log(0.5*dz/0.01);
        double du=relax*(targetX*shear-u/(side*side));
        double dv=relax*(targetZ*shear-v/(side*side));
        for(int j=0;j<side;++j) for(int i=0;i<=side;++i) a.u[a.uidx(i,j,k)]+=du;
        for(int j=0;j<=side;++j) for(int i=0;i<side;++i) a.v[a.vidx(i,j,k)]+=dv;
    }
    // The enclosing grid already supplies upwind air on every layer.
    if(surroundings) return;
    // Open inflow at the upwind edge of the otherwise periodic patch.
    // Book the accepted external water and sensible enthalpy separately.
    auto inflow=[&](int i,int j,double speed){
        int c=a.cidx(i,j,0);
        double t=a.tempAt(i,j,0),mass=a.rho0Cell[c]*area*dz;
        double turnover=-std::expm1(-std::abs(speed)*dt/dx);
        double water=relativeHumidity*w::satMixingRatio(a.tempRef[0],a.presRef[0])-a.qv[c];
        auto exchange=a.addSurfaceExchange(i,j,mass*turnover*water,
            mass*turnover*w::Cpd*(a.tempRef[0]-t));
        sum.externalVapourKg+=exchange.vapourKg;
        sum.externalSensibleJ+=exchange.sensibleJ;
    };
    for(int j=0;j<side;++j) inflow(targetX>0?0:side-1,j,targetX);
    for(int i=0;i<side;++i) inflow(i,targetZ>0?0:side-1,targetZ);
}

bool Atmosphere::advance(double dt,const Forcing& f){
    if(!grid || !(dt>0 && dt<=1) || !std::isfinite(f.rate+f.solar+f.seaC+f.cosine+
       f.resolvedM2+f.vapourKg+f.sensibleJ+f.relaxation+f.seaSalinity+f.marineFraction)) return false;
    auto& a=*grid;
    const int cell=a.cidx(mid,mid,0);
    const double mass=a.rho0Cell[cell]*area*dz;
    if(f.vapourKg < -a.qv[cell]*mass) return false;
    auto accepted=a.addSurfaceExchange(mid,mid,f.vapourKg,f.sensibleJ);
    sum.localVapourKg+=accepted.vapourKg;
    sum.localSensibleJ+=accepted.sensibleJ;
    if(accepted.vapourKg!=f.vapourKg || accepted.sensibleJ!=f.sensibleJ) return false;
    resolved=unit(f.resolvedM2/area);
    a.setResolvedSurface(mid,mid,resolved);
    cosine=unit(f.cosine);
    solar=std::clamp(f.solar,0.,10000.);
    a.setSolarForcing(cosine,solar);
    const int col=a.colidx(mid,mid);
    const double before=a.surfacePrecip[col],beforeIce=a.surfacePrecipIce[col];
    double rate=f.rate>0 ? std::min(f.rate,3600.) : 1.;
    accumulated+=dt*rate;
    // Bound per-call work while retaining unadvanced time. Never increase
    // the physical timestep to catch up with a requested acceleration.
    double advanced=0,drySalt=0;
    MarineAerosol::Source source{f.seaSalinity,f.marineFraction,resolved,windFactor()};
    std::array<double,side*side> priorPrecip;
    for(int i=0;i<16 && accumulated>tolerance;++i){
        double h=std::min({accumulated,12.,a.stableTimeStep()*0.72});
        if(!(h>1.e-7)) return false;
        advectBoundary(h,f.relaxation);
        for(size_t k=0;k<a.surfaceT.size();++k)
            if(a.surfaceType[k]) a.surfaceT[k]=std::clamp(f.seaC+273.15,265.,323.);
        std::copy(a.surfacePrecip.begin(),a.surfacePrecip.end(),priorPrecip.begin());
        if(surroundings) surroundings->advance(a,h,f.seaC);
        else a.step(h);
        drySalt+=spray->step(a,source,h,priorPrecip);
        sum.marineVapourKg+=a.latHeatCol[col]*h*area/w::Lv0;
        sum.marineSensibleJ+=a.sensHeatCol[col]*h*area;
        accumulated=std::max(0.,accumulated-h);
        advanced+=h;
    }
    const double falling=std::max(0.,a.surfacePrecip[col]-before);
    const double ice=std::clamp(a.surfacePrecipIce[col]-beforeIce,0.,falling);
    liquidHold+=falling-ice;
    snowHold+=ice;
    // Acceleration can deliver a large column in one tick. Keep all excess
    // in transit. Expose the same bounded delivery rate to every consumer.
    const double delivery=liquidHold+snowHold;
    const double portion=delivery>0 ? std::min(1.,Precipitation::maxFlux*dt/delivery) : 0.;
    now.liquid=liquidHold*portion/dt;
    now.snow=snowHold*portion/dt;
    now.drySalt=drySalt/dt;
    now.wetSalt=spray->deliverWet(portion)/dt;
    liquidHold-=liquidHold*portion;
    snowHold-=snowHold*portion;
    sum.liquidKgM2+=falling-ice;
    sum.snowKgM2+=ice;
    sum.suppliedLiquid+=now.liquid*dt;
    sum.suppliedSnow+=now.snow*dt;
    describe();
    return advanced>0 && std::isfinite(a.simTime+now.pressure+now.wind+now.solar+now.extinction+
                                      now.drySalt+now.wetSalt+now.aerosolOpticalDepth);
}

void Atmosphere::describe(){
    const auto& a=*grid;
    const int c=a.cidx(mid,mid,0),col=a.colidx(mid,mid);
    now.airC=a.tempAt(mid,mid,0)-273.15+0.0065*a.zCenter(0);
    now.pressure=pressure+a.rho0Cell[c]*a.phi[c];
    now.humidity=unit(a.qv[c]/std::max(1.e-15,w::satMixingRatio(a.tempAt(mid,mid,0),a.presRef[0])));
    double u=a.velocityUAtCell(mid,mid,0),v=a.velocityVAtCell(mid,mid,0);
    now.wind=std::hypot(u,v)/windFactor();
    now.heading=std::atan2(u,v);
    now.solar=a.swDownSurfCol[col];
    now.longwave=a.lwDownSurfCol[col];
    now.optics=a.meanCloudOptics();
    // A clear local patch may still have cloud on its horizon. Keep
    // that deck separate from the local biological and solar forcing.
    now.sky=surroundings && now.optics.cloudFraction==0 ? surroundings->cloudOptics() : now.optics;
    double sumU=0,sumV=0,weight=0;
    for(int k=0;k<side;++k) for(int j=0;j<side;++j) for(int i=0;i<side;++i){
        auto p=a.cellOptics(i,j,k);
        volume[a.cidx(i,j,k)]={float(p.liquid/dz),float(p.ice/dz),float((p.rain+p.snow)/dz),
                               float(a.velocityWAtCell(i,j,k))};
        weight+=p.liquid+p.ice;
        sumU+=(p.liquid+p.ice)*a.velocityUAtCell(i,j,k);
        sumV+=(p.liquid+p.ice)*a.velocityVAtCell(i,j,k);
    }
    now.cloudX=weight>0 ? sumU/weight : u;
    now.cloudZ=weight>0 ? sumV/weight : v;
    const auto& cl=now.sky;
    double depth=(cl.cloudTopM-cl.cloudBaseM)*cl.cloudFraction;
    now.extinction=depth>0 ? cl.opticalDepth/depth : 0;
    const auto haze=spray->optics(a);
    now.aerosolExtinction=haze.extinction;
    now.aerosolOpticalDepth=haze.opticalDepth;
    now.saltUgM3=haze.saltUgM3;
}

template<class Self,class V> void Atmosphere::fields(Self& s,V&& visit){
    visit(s.surfaceK,220,325);
    visit(s.pressure,50000,150000);
    visit(s.gravity,0.1,25);
    visit(s.nuclei,1e6,1e10);
    visit(s.coriolis,-0.00015,0.00015);
    visit(s.cosine,0,1);
    visit(s.solar,0,10000);
    visit(s.resolved,0,1);
    visit(s.targetX,-150,150);
    visit(s.targetZ,-150,150);
    visit(s.relativeHumidity,0,1);
    visit(s.accumulated,0,1e12);
    visit(s.liquidHold,0,1e12);
    visit(s.snowHold,0,1e12);
    visit(s.now.liquid,0,Precipitation::maxFlux+1e-12);
    visit(s.now.snow,0,Precipitation::maxFlux+1e-12);
    for(auto* x:{&s.sum.localVapourKg,&s.sum.localSensibleJ,&s.sum.marineVapourKg,
                  &s.sum.marineSensibleJ,&s.sum.externalVapourKg,&s.sum.externalSensibleJ})
        visit(*x,-1e25,1e25);
    for(auto* x:{&s.sum.liquidKgM2,&s.sum.snowKgM2,&s.sum.suppliedLiquid,&s.sum.suppliedSnow})
        visit(*x,0,1e12);
}

std::vector<double> Atmosphere::snapshot() const {
    if(!grid) return {};
    auto data=grid->snapshot();
    std::vector<double> result;
    result.reserve(data.size()+32+MarineAerosol::stateSize+(surroundings ? surroundings->records() : 0));
    result.push_back(grid->config().traceChemistry ? 4. : surroundings ? 3. : 2.);
    fields(*this,[&](double v,double,double){ result.push_back(v); });
    result.insert(result.end(),data.begin(),data.end());
    result.push_back(now.drySalt);
    result.push_back(now.wetSalt);
    spray->save(result);
    if(surroundings) surroundings->save(result);
    return result;
}

bool Atmosphere::restore(std::span<const double> data){
    if(data.empty() || (data.front()!=1 && data.front()!=2 && data.front()!=3 && data.front()!=4)) return false;
    size_t n=1;
    bool ok=true;
    Atmosphere tmp;
    fields(tmp,[&](double& v,double lo,double hi){
        if(n>=data.size()){ ok=false; return; }
        v=data[n++];
        if(!(v>=lo && v<=hi)) ok=false;
    });
    if(!ok || tmp.now.liquid+tmp.now.snow>Precipitation::maxFlux+1e-12) return false;
    tmp.setup(data.front()==4);
    // Version 1 has no salt or salinity history. Preserve its complete
    // water and radiation state and start with a clean aerosol field.
    if(data.front()>=3){
        tmp.surroundings.reset(new RegionalWeather(*tmp.grid));
        const size_t extra=tmp.surroundings->records();
        if(data.size()-n<extra) return false;
        if(!tmp.surroundings->restore(data.last(extra))) return false;
        data=data.first(data.size()-extra);
    }
    if(data.front()>=2){
        constexpr size_t suffix=MarineAerosol::stateSize+2;
        if(data.size()-n<suffix) return false;
        const auto extra=data.last(suffix);
        tmp.now.drySalt=extra[0];
        tmp.now.wetSalt=extra[1];
        if(!(tmp.now.drySalt>=0 && tmp.now.drySalt<=1 && tmp.now.wetSalt>=0 &&
            tmp.now.wetSalt<=MarineAerosol::maxLoading*(tmp.now.liquid+tmp.now.snow)+1e-15) ||
            !tmp.spray->restore(extra.subspan(2))) return false;
        const auto salt=tmp.spray->budget();
        if((tmp.now.drySalt>0 && salt.dryKgM2==0) || (tmp.now.wetSalt>0 && salt.suppliedWetKgM2==0) ||
           salt.heldWetKgM2>MarineAerosol::maxLoading*(tmp.liquidHold+tmp.snowHold)+1e-12 ||
           salt.suppliedWetKgM2>MarineAerosol::maxLoading*(tmp.sum.suppliedLiquid+tmp.sum.suppliedSnow)+1e-12)
            return false;
        data=data.first(data.size()-suffix);
    }
    if(!tmp.grid->restore(data.subspan(n))) return false;
    if(tmp.surroundings) tmp.surroundings->coarse.simTime=tmp.grid->simTime;
    tmp.describe();
    *this=std::move(tmp);
    return true;
}

} // namespace tl
