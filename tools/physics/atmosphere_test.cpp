#include "physics/engine/atmosphere.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-12; }
int main(){
    ck(rel(saturationVaporPressurePa(293.15),2339.0,0.01),"es_20C","~2339 Pa");
    ck(rel(saturationVaporPressurePa(273.15),611.2,0.01),"es_0C","~611 Pa");
    ck(saturationVaporPressurePa(253.15)<140.0 && saturationVaporPressurePa(253.15)>80.0,"es_ice_neg20","~103 Pa over ice");
    double qs293=saturationMixingRatio(293.15,101325.0);
    ck(qs293>0.014 && qs293<0.0155,"qsat_20C","~0.0147 kg/kg");
    double e=vaporPressureFromMixingRatio(0.5*qs293,101325.0);
    ck(rel(relativeHumidity(293.15,101325.0,0.5*qs293),0.5,0.02),"relative_humidity","~0.5");
    double Td=dewPointK(293.15,0.5);
    printf("[atm] dewpoint RH50%% @20C = %.2f C\n",Td-273.15);
    ck(Td>281.0 && Td<283.5,"dewpoint","~9.3 C");
    ck(rel(dryAdiabaticLapseRateKPerM(),0.009758,0.01),"dry_lapse","~9.76 K/km");
    double moist=moistAdiabaticLapseRateKPerM(293.15,101325.0,0.01);
    printf("[atm] moist lapse=%.5f K/m\n",moist);
    ck(moist>0.003 && moist<dryAdiabaticLapseRateKPerM(),"moist_lapse","0.003..dry");
    ck(rel(hydrostaticScaleHeightM(288.15),8434.0,0.01),"scale_height","~8.43 km");
    ck(rel(pressureAtAltitudeIsothermal(101325,288.15,5500),101325*std::exp(-5500.0/hydrostaticScaleHeightM(288.15)),1e-9),"hydrostatic_pressure","P=P0 exp(-z/H)");
    ck(rel(liftingCondensationLevelM(293.15,283.15),1250.0,1e-9),"lcl","1250 m");
    MoistAirDerived m=moistAirProperties(298.15,101325,0.01,0,288.15,0.005,101325,0.01);
    ck(m.buoyancyMps2>0 && m.densityKgM3>1.0 && m.densityKgM3<1.4,"moist_air_buoyancy","warm moist parcel rises");
    // saturation adjustment
    ColumnState c; c.tempK=293.15; c.pressurePa=101325; c.qv=0.02; c.qc=0;
    double qtot=c.qv+c.qc, T0=c.tempK;
    double cond=saturationAdjust(c,1.0,101325.0);
    printf("[atm] condense: T %.2f->%.2f qc=%.5f cond=%.5f\n",T0,c.tempK,c.qc,cond);
    ck(cond>0 && c.qc>0 && rel(c.qv+c.qc,qtot,1e-9),"condensation_mass_conservation","qv+qc conserved");
    ck(c.tempK>T0,"condensation_latent_heating","temperature rises");
    ColumnState c2; c2.tempK=293.15; c2.pressurePa=101325; c2.qv=0.002; c2.qc=0.004;
    double T20=c2.tempK; double qt2=c2.qv+c2.qc;
    saturationAdjust(c2,1.0,101325.0);
    printf("[atm] evaporate: T %.2f->%.2f qv=%.5f qc=%.5f\n",T20,c2.tempK,c2.qv,c2.qc);
    ck(c2.qc<0.004 && c2.tempK<T20 && rel(c2.qv+c2.qc,qt2,1e-9),"evaporation_cooling","cloud evaporates, cools");
    // Kessler autoconversion + rainout mass conservation
    ColumnState c3; c3.tempK=288.15; c3.pressurePa=101325; c3.qv=0.009; c3.qc=0.003; c3.qr=0;
    double rho=1.225; double H=1500; double w0=(c3.qv+c3.qc+c3.qr+c3.qi)*rho*H+c3.precipM;
    double fall=kesslerAutoconversion(c3,30.0,rho,0.001,0.001,5.0,H);
    double w1=(c3.qv+c3.qc+c3.qr+c3.qi)*rho*H+c3.precipM;
    printf("[atm] kessler: qc=%.5f qr=%.5f precip=%.4f kg/m2 cons drift=%.3e\n",c3.qc,c3.qr,c3.precipM,(w1-w0)/w0);
    ck(c3.qr>0 && c3.precipM>0 && rel(w1,w0,1e-9),"kessler_water_conservation","qc->qr->precip conserved");
    // cloud optics coupling: thicker cloud brighter, lower transmittance
    CloudColumnOptics thin=cloudColumnOptics(5e-5,1.2,1000,2e8);
    CloudColumnOptics thick=cloudColumnOptics(5e-4,1.2,1000,2e8);
    printf("[atm] cloud optics: LWP %.4f tau=%.2f R=%.3f T=%.3f | thick LWP %.4f tau=%.2f R=%.3f T=%.3f\n",thin.lwpKgM2,thin.opticalDepth,thin.albedo,thin.transmittance,thick.lwpKgM2,thick.opticalDepth,thick.albedo,thick.transmittance);
    ck(thick.opticalDepth>thin.opticalDepth && thick.albedo>thin.albedo && thin.albedo>0.2 && thick.transmittance<thin.transmittance,"cloud_optics_thickness","thicker cloud brighter/less transmissive");
    ck(thick.effectiveRadiusM>1e-6 && thick.effectiveRadiusM<2e-4,"cloud_droplet_radius","microphysical reff");
    // 2D atmosphere grid: advection + microphysics total water conserved (closed precip)
    AtmosphereGrid2D g; g.init(20,20,0,0,100.0,293.15,101325.0,0.012);
    g.setCloudBox(1000,1000,200,0.006,0.0015);
    double tot0=g.totalWaterKgPerM2();
    double wind[3]={5.0,0.0,2.0};
    for(int i=0;i<40;i++) g.step(0.5,wind,true);
    double tot1=g.totalWaterKgPerM2();
    double pop=0; for(double v:g.precipKgM2) pop+=v;
    printf("[atm] grid water: %.6f -> %.6f drift=%.3e precip=%.4f\n",tot0,tot1,(tot1-tot0)/tot0,pop);
    ck(std::fabs(tot1-tot0)/tot0 < 2e-2,"atmo_grid_water_conservation","closed domain incl precip <2%");
    ck(pop>0.0,"atmo_grid_rains","autoconversion produced surface precipitation");
    printf("[atm] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
