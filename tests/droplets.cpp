#include "physics/engine/weather3d.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
#include <random>

using namespace tl::phys::w3d;
namespace {
void near(double a,double b,double rel=1e-11,double abs=1e-13) {
    if(!(std::abs(a-b)<=abs+rel*std::max(std::abs(a),std::abs(b)))) {
        std::fprintf(stderr,"mismatch %.17g vs %.17g, error %.4g\n",a,b,a-b);
        assert(false);
    }
}

WeatherConfig small() {
    WeatherConfig c;
    c.nx=c.ny=2; c.nz=5;
    c.dx=40; c.dy=50; c.dz=100;
    c.pressureMode=PressureMode::Boussinesq;
    c.microphysics=MicrophysicsScheme::Full;
    c.spectrumRain=true;
    return c;
}

void optics() {
    auto c=small();
    c.radiation=true;
    WeatherModel3D m(c);
    m.initializeReferenceState(0.8);
    auto clear=m.meanCloudOptics();
    assert(!clear.cloudFraction && !clear.opticalDepth && !clear.liquidRadiusM);
    const int a=m.cidx(1,0,1), b=m.cidx(0,0,1);
    m.qc[a]=m.qc[b]=0.001;
    m.cloudDrops[a]=c.cloudNumberM3/c.rho0;
    m.cloudDrops[b]=m.cloudDrops[a]*8;
    auto clean=m.cloudOptics(1,0), dusty=m.cloudOptics(0,0);
    double path=c.rho0*c.dz*0.001;
    double scale=std::cbrt((3*0.001*c.rho0)/(4*kPi*WaterDensity*c.cloudNumberM3*10*11*12));
    near(clean.liquidPathKgM2,path);
    near(clean.liquidRadiusM,12*scale);
    near(clean.opticalDepth,2*kPi*c.dz*c.cloudNumberM3*10*11*scale*scale);
    near(clean.opticalDepth,m.cloudOpticalDepthSW(1,0,1));
    near(m.cloudOptics(-1,0).opticalDepth,clean.opticalDepth);
    near(dusty.liquidRadiusM*2,clean.liquidRadiusM);
    near(dusty.opticalDepth,2*clean.opticalDepth);
    m.computeRadiation();
    assert(m.swDownSurfCol[0]<m.swDownSurfCol[1]);
    assert(m.swDownSurfCol[1]<m.swDownSurfCol[2]);
    for(int j=0;j<c.ny;++j) for(int i=0;i<c.nx;++i) {
        int col=m.colidx(i,j);
        double sum=m.swUpToaCol[col]+m.surfaceSWAbs[col];
        for(int k=0;k<c.nz;++k) sum+=Cpd*c.dz*c.rho0*m.swHeating[m.cidx(i,j,k)];
        near(sum,m.radiationIncomingSw);
    }
    m.qi[m.cidx(1,0,3)]=0.0002;
    m.qr[a]=0.0007;
    m.qs[b]=0.0005;
    auto all=m.meanCloudOptics();
    near(all.liquidPathKgM2,path*0.5);
    near(all.rainPathKgM2,path*0.7/4);
    near(all.snowPathKgM2,path*0.5/4);
    near(all.icePathKgM2,path*0.2/4);
    near(all.liquidRadiusM,clean.liquidRadiusM*2/3);
    near(all.rainRadiusM,1.5*std::pow(c.rho0*m.qr[a]/(kPi*WaterDensity*8e6),0.25));
    near(all.cloudBaseM,100); near(all.cloudTopM,300);
    near(all.cloudFraction,0.5);
    near(all.opticalDepth,1.5*(all.liquidPathKgM2/WaterDensity/all.liquidRadiusM+
                              all.icePathKgM2/IceDensity/all.iceRadiusM));
    assert(all.precipOpticalDepth>0);
    std::printf("Equal water paths, N and 8N: re %.3f, %.3f um, tau %.4f, %.4f, ground %.2f, %.2f W/m2\n",
                1e6*clean.liquidRadiusM,1e6*dusty.liquidRadiusM,clean.opticalDepth,dusty.opticalDepth,
                m.swDownSurfCol[1],m.swDownSurfCol[0]);
}

void conversion() {
    auto c=small();
    c.enableSedimentation=false;
    c.accretionRate=0;
    WeatherModel3D m(c);
    m.initializeReferenceState(0.7);
    const double cloud=0.0012;
    for(int i=0;i<2;++i) {
        m.qv[i]=satMixingRatio(m.tempAt(i,0,0),m.presRef[0]);
        m.qc[i]=cloud;
        m.cloudDrops[i]=(i?400.:50.)*1e6/c.rho0;
    }
    double h=m.totalMoistEnthalpyJ(), water=m.totalWaterKg();
    m.stepMicrophysics(100);
    auto expected=[&](double n) {
        double k=1350*std::pow(n,-1.79);
        return std::pow(std::pow(cloud,-1.47)+1.47*k*100,-1/1.47);
    };
    near(m.qc[0],expected(50)); near(m.qc[1],expected(400));
    assert(m.qr[0]>30*m.qr[1] && m.qr[1]>0);
    near(m.cloudDrops[0]*c.rho0/50e6,m.qc[0]/cloud);
    near(m.totalMoistEnthalpyJ(),h); near(m.totalWaterKg(),water);
    std::printf("100 s rain formation %.5f and %.5f mg/kg\n",m.qr[0]*1e6,m.qr[1]*1e6);
    // A melting snow load cannot consume more sensible energy than the
    // air has above freezing.
    m.theta[0]=thetaFromTemp(T0C+0.05,m.presRef[0]);
    m.qv[0]=satMixingRatio(T0C,m.presRef[0]);
    m.qc[0]=m.qr[0]=0; m.qs[0]=0.005;
    m.stepMicrophysics(1);
    assert(m.qs[0]>0.004 && m.qr[0]>0);
    near(m.tempAt(0,0,0),T0C,1e-10);
}

void transport() {
    auto c=small();
    c.nx=8; c.microphysics=MicrophysicsScheme::None;
    WeatherModel3D m(c);
    m.initializeReferenceState(0.8);
    std::fill(m.u.begin(),m.u.end(),3);
    std::fill(m.qc.begin(),m.qc.end(),0.0005);
    std::fill(m.cloudDrops.begin(),m.cloudDrops.end(),1.e8);
    m.cloudDrops[0]=2.e8;
    double count=0;
    for(double v:m.cloudDrops) count+=v;
    m.step(1);
    double after=0;
    for(double v:m.cloudDrops) after+=v;
    near(count,after);
    assert(m.cloudDrops[0]<2.e8 && m.cloudDrops[1]>1.e8);
}

void fallout() {
    auto c=small(); c.dz=10;
    WeatherModel3D m(c);
    // Independent quadrature of the Marshall-Palmer mass-weighted
    // fall speed, including both bounds of the empirical fit.
    for(double rain:{1.e-10,1.e-6,0.001,0.025}) {
        double lambda=std::pow(kPi*WaterDensity*8e6/(c.rho0*rain),0.25);
        double integral=0;
        constexpr double h=0.00025;
        for(int i=0;i<180000;++i){
            double x=(i+0.5)*h,mm=std::min(8.,1000*x/lambda);
            integral+=x*x*x*std::exp(-x)*std::max(0.1,9.65-10.3*std::exp(-0.6*mm))*h/6;
        }
        near(m.rainFallSpeedMps(c.rho0,rain),integral,1.e-8);
    }
    m.qr[m.cidx(1,0,4)]=0.003;
    double water=m.totalWaterKgInclPrecip();
    m.stepSedimentation(12);
    assert(m.surfacePrecip[1]>0);
    near(m.totalWaterKgInclPrecip(),water);
    m.qr[0]=0.002; m.qs[0]=m.qi[0]=0.001;
    m.qc[3]=0.003;
    water=m.totalWaterKgInclPrecip();
    double h=m.totalMoistEnthalpyJ();
    m.stepSedimentation(1.e6);
    near(m.totalWaterKgInclPrecip(),water);
    near(m.totalMoistEnthalpyJ(),h);
    near(m.surfacePrecipIce[0],0.002*c.rho0*c.dz);
    near(m.surfacePrecip[3],0.003*c.rho0*c.dz);
}

void exchangeAndReplay() {
    auto c=small();
    c.terrainHeight={150,0,0,900};
    c.turbulence=TurbulenceScheme::Smagorinsky;
    c.radiation=true;
    WeatherModel3D m(c);
    m.initializeReferenceState(0.995);
    double water=m.totalWaterKgInclPrecip(), enthalpy=m.totalMoistEnthalpyJ();
    double original=m.qv[0];
    auto x=m.addSurfaceExchange(0,0,320,2.5e7);
    near(x.vapourKg,320); near(x.sensibleJ,2.5e7);
    near(x.enthalpyJ,2.5e7+320*Lv0);
    near(m.qv[0],original);
    near(m.totalWaterKgInclPrecip()-water,x.vapourKg);
    near(m.totalMoistEnthalpyJ()-enthalpy,x.enthalpyJ,1e-10);
    assert(m.cloudOptics(0,0).liquidPathKgM2>0);
    double initial=m.qv[1];
    auto y=m.addSurfaceExchange(1,0,-1e11,0);
    near(y.vapourKg,-c.dx*c.dy*c.dz*c.rho0*initial);
    near(m.qv[1],0);
    near(m.totalWaterKgInclPrecip()-water,x.vapourKg+y.vapourKg);
    assert(!m.addSurfaceExchange(1,1,100,1.e5).vapourKg);
    assert(!m.addSurfaceExchange(0,0,std::numeric_limits<double>::infinity(),1).vapourKg);
    for(int i=0;i<5;++i) m.step(0.2);
    auto state=m.snapshot();
    WeatherModel3D resume(c);
    assert(resume.restore(state));
    assert(state==resume.snapshot());
    for(int i=0;i<10;++i){ m.step(0.25); resume.step(0.25); }
    assert(m.snapshot()==resume.snapshot());
    auto before=resume.snapshot();
    auto reject=[&](auto copy){ assert(!resume.restore(copy) && before==resume.snapshot()); };
    state.pop_back(); reject(state);
    state=before; state[0]+=1; reject(state);
    state=before; state.back()=std::numeric_limits<double>::quiet_NaN(); reject(state);
    m.qv[0]=-0.002; reject(m.snapshot());
    c.cloudNumberM3*=2;
    assert(!WeatherModel3D(c).restore(before));
}

void repeatedColumns() {
    auto c=small();
    c.nx=8; c.ny=8; c.nz=6;
    c.dx=250; c.dy=250; c.dz=300;
    c.pressureMode=PressureMode::Anelastic;
    c.turbulence=TurbulenceScheme::Smagorinsky;
    c.radiation=true;
    c.surfaceFluxes=true;
    c.prognosticSkinTemp=true;
    c.cosSolarZenith=0.75;
    WeatherModel3D m(c);
    m.initializeReferenceState(0.985);
    m.setSurfaceTemperature(296);
    for(int j=0;j<c.ny;++j) for(int i=0;i<c.nx;++i){
        int a=m.cidx(i,j,3);
        m.qc[a]=0.0007; m.qr[a]=0.00007;
    }
    for(int k=0;k<4;++k) {
        m.step(1);
        assert(m.maxAbsDivergence()<1e-12);
        assert(m.lastProjectionIters<30 && m.lastProjectionResidual<1e-8);
    }
    // The previous radiative column may be reused only while every input
    // matches. A change to the number alone must alter downstream energy.
    m.computeRadiation();
    for(size_t n=1;n<c.cols();++n) near(m.surfaceSWAbs[n],m.surfaceSWAbs[0]);
    m.cloudDrops[m.cidx(3,1,3)]*=3;
    m.computeRadiation();
    auto col=m.colidx(3,1);
    assert(m.surfaceSWAbs[col]<m.surfaceSWAbs[0]);
    near(m.surfaceSWAbs[col+1],m.surfaceSWAbs[0]);
    m.theta[m.cidx(5,1,1)]+=1;
    m.step(1);
    assert(m.maxVelocity()>1e-6 && m.maxAbsDivergence()<1e-8);
    assert(m.lastProjectionIters<100 && m.lastProjectionResidual<1.e-8);
    WeatherModel3D replay(c);
    auto state=m.snapshot();
    assert(replay.restore(state));
    for(int i=0;i<2;++i){m.step(0.5); replay.step(0.5);}
    assert(replay.snapshot()==m.snapshot());
    std::printf("Live-grid restart %zu doubles, peak divergence %.3g\n",
                state.size(),m.maxAbsDivergence());
}

void mixedWeather() {
    auto c=small();
    c.pressureMode=PressureMode::Anelastic;
    c.dz=35;
    std::mt19937 rng(20261230);
    std::uniform_real_distribution<double> u(0.,1.);
    double worstMass=0,worstHeat=0;
    for(int sample=0;sample<128;++sample){
        WeatherModel3D m(c);
        for(int k=0;k<c.nz;++k) for(int j=0;j<c.ny;++j) for(int i=0;i<c.nx;++i){
            int a=m.cidx(i,j,k);
            double T=230+78*u(rng);
            m.theta[a]=thetaFromTemp(T,m.presRef[k]);
            m.qv[a]=(0.4+u(rng))*satMixingRatio(T,m.presRef[k],T<T0C);
            m.qc[a]=0.002*u(rng); m.qi[a]=0.001*u(rng);
            m.qr[a]=0.003*u(rng); m.qs[a]=0.001*u(rng);
        }
        auto mass=m.totalWaterKgInclPrecip(), heat=m.totalMoistEnthalpyJ();
        for(int step=0;step<6;++step) m.stepMicrophysics(0.1+25*u(rng));
        for(auto field:{&m.qv,&m.qi,&m.qc,&m.qs,&m.qr,&m.cloudDrops})
            for(auto x:*field) assert(std::isfinite(x) && x>=0);
        worstMass=std::max(worstMass,std::abs(m.totalWaterKgInclPrecip()/mass-1));
        worstHeat=std::max(worstHeat,std::abs(m.totalMoistEnthalpyJ()/heat-1));
    }
    std::printf("Mixed-phase relative residuals, water %.3g and enthalpy %.3g\n",worstMass,worstHeat);
    assert(worstMass<1.e-12 && worstHeat<1.e-12);
}
} // namespace

int main(){
    optics();
    conversion();
    transport();
    fallout();
    exchangeAndReplay();
    mixedWeather();
    repeatedColumns();
    std::puts("PASS droplet moments, radiation, transport, conversion, exchange, fallout and exact restart");
}
