#include "physics/engine/optics.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-30; }
int main(){
    // particle nature
    ck(rel(photonEnergyEv(500e-9),2.478,0.005),"photon_energy_500nm","~2.478 eV");
    ck(rel(photonMomentumKgMs(500e-9),1.325e-27,0.01),"photon_momentum","h/lambda");
    ck(rel(photonFluxPerW(500e-9),1.0/photonEnergyJ(500e-9),1e-12),"photon_flux_per_watt","1/E");
    ck(rel(radiationPressurePaIntensity(1.0,0.0),1.0/Constants::c,1e-9),"rad_pressure_absorb","I/c");
    ck(rel(radiationPressurePaIntensity(1.0,1.0),2.0/Constants::c,1e-9),"rad_pressure_mirror","2I/c");
    ck(rel(photoelectricMaxKEJ(400e-9,2.28)/Constants::eV,3.099-2.28,0.01),"photoelectric_above" ,"3.10-2.28 eV");
    ck(photoelectricMaxKEJ(700e-9,2.28)==0.0,"photoelectric_below","0 below threshold");
    ComptonResult c=comptonScatter(100e-12,3.141592653589793/2);
    ck(rel(c.lambdaPrimeM,102.42631e-12,1e-6),"compton_wavelength_shift","100pm + 2.4263 pm = 102.4263pm");
    ck(c.electronKEJ>0 && std::fabs(c.electronRecoilAngleRad)<1.0,"compton_recoil","electron KE>0");
    ck(!pairProductionAllowed(photonEnergyJ(400e-9)) && pairProductionAllowed(1.5e6*Constants::eV),"pair_production_threshold","1.022 MeV");
    // wave optics/dispersion
    ck(rel(refractiveIndexWater(589e-9),1.333,0.002),"water_index_589nm","~1.333");
    ck(rel(refractiveIndexQuartz(589e-9),1.4585,0.002),"quartz_index_589nm","~1.4585");
    ck(rel(refractiveIndexAir(589e-9),1.000277,0.001),"air_index_589nm","~1.00028");
    ck(rel(fresnelReflectanceS(1.0,1.5,0.0),0.04,0.001),"fresnel_normal_s","R=0.04");
    ck(rel(fresnelReflectanceP(1.0,1.5,0.0),0.04,0.001),"fresnel_normal_p","R=0.04");
    double thB=brewsterAngleRad(1.0,1.5);
    ck(fresnelReflectanceP(1.0,1.5,thB)<1e-12,"brewster_p_zero","Rp~0 at Brewster");
    ck(rel(snellRefractionAngle(1.0,1.5,30.0*3.1415926535/180)*180/3.1415926535,19.47,0.005),"snell_30deg","19.47 deg");
    ck(std::isnan(snellRefractionAngle(1.5,1.0,criticalAngleRad(1.5,1.0)+0.01)),"tir_nan","NaN past critical angle");
    ck(rel(criticalAngleRad(1.5,1.0)*180/3.14159265,41.81,0.005),"critical_angle","41.81 deg");
    double nAR=std::sqrt(1.0*1.5), dAR=550e-9/(4.0*nAR);
    ck(thinFilmReflectanceNormal(1.0,nAR,1.5,dAR,550e-9)<1e-6,"quarter_wave_ar","R~0 anti-reflection");
    ck(rel(thinFilmReflectanceNormal(1.0,1.5,1.5,0.0,550e-9),0.04,0.01),"zero_thickness_film","interface Fresnel");
    ck(rel(doubleSlitIntensity(0.0,10*500e-9,500e-9,500e-9),1.0,1e-12),"double_slit_center","I=1");
    ck(doubleSlitIntensity(std::asin(500e-9/(2*10*500e-9)),10*500e-9,500e-9,500e-9)<1e-9,"double_slit_first_min","cos^2=0");
    double sigB=rayleighCrossSectionM2(450e-9,1.47), sigR=rayleighCrossSectionM2(650e-9,1.47);
    printf("[opt] Rayleigh sigma 450nm=%.3e 650nm=%.3e ratio=%.2f\n",sigB,sigR,sigB/sigR);
    ck(sigB>1e-32 && sigB<1e-29,"rayleigh_water_molecule","order 1e-30 m2");
    ck(rel(sigB/sigR,std::pow(650.0/450.0,4.0),1e-9),"rayleigh_lambda4","(650/450)^4");
    // Mie small-x matches Rayleigh
    double lam=550e-9, m=1.5, x=0.01, a=x*lam/(2*3.141592653589793);
    MieResult md=mieSphere(a,lam,std::complex<double>(m,0.0),1.0);
    double rayleighQ=(8.0/3.0)*std::pow(x,4.0)*std::pow((m*m-1)/(m*m+2),2);
    printf("[opt] Mie x=0.01: qext=%.4e qsca=%.4e rayleighQ=%.4e g=%.3e\n",md.qext,md.qsca,rayleighQ,md.g);
    ck(rel(md.qsca,rayleighQ,0.05),"mie_small_x_rayleigh_limit","within 5%");
    ck(rel(md.qext,md.qsca,0.05),"mie_small_x_conservative","Qext~Qsca");
    // Mie large x extinction paradox
    MieResult ml=mieSphere(100*lam/(2*3.141592653589793),lam,std::complex<double>(1.33,0.0),1.0);
    printf("[opt] Mie x=100: qext=%.3f qsca=%.3f g=%.3f\n",ml.qext,ml.qsca,ml.g);
    ck(ml.qext>1.2 && ml.qext<2.8,"mie_large_x_qext","extinction ~2");
    ck(ml.qsca<=ml.qext+1e-6,"mie_qsca_le_qext","energy conservation");
    MieResult ma=mieSphere(100*lam/(2*3.141592653589793),lam,std::complex<double>(1.33,0.01),1.0);
    ck(ma.qext>ma.qsca,"mie_absorbing_qabs","Qext>Qsca with absorption");
    // spectral water + bubbles
    ck(waterAbsorptionCoeff(650e-9) > waterAbsorptionCoeff(550e-9) && waterAbsorptionCoeff(550e-9)>waterAbsorptionCoeff(450e-9),"water_abs_red","red absorbs more");
    MediumOptics w0=waterMediumOptics(550e-9,0.0), wc=waterMediumOptics(550e-9,1.0);
    ck(wc.scatteringM_inv>w0.scatteringM_inv,"clarity_adds_scatter","clarity raises b");
    BubbleOptics bo=bubblePopulationOptics(2e-4,4.95e6,1.0,550e-9);
    printf("[opt] bubbles: r=%.2e ext=%.3f sca=%.3f g=%.3f\n",bo.radiusM,bo.extinctionM_inv,bo.scatteringM_inv,bo.g);
    ck(bo.radiusM>1.5e-4 && bo.radiusM<2.5e-4,"bubble_radius_from_state","~2.13e-4 m from Gb/Nb");
    ck(bo.extinctionM_inv>0.0 && bo.scatteringM_inv>=0.0,"bubble_optical_coeffs","positive extinction");
    MediumOptics wb=applyBubbleLayer(w0,bo);
    ck(wb.scatteringM_inv>w0.scatteringM_inv,"bubble_layer_adds_scatter","scattering increased");
    // two-stream RT
    MediumOptics absOnly{0.5,0.0,0.0};
    TwoStreamResult t1=twoStreamSlab(absOnly,1.0,0.0);
    ck(rel(t1.transmittance,std::exp(-1.0),0.001) && t1.reflectance<1e-9,"rt_beer_lambert","T=e^-1");
    MediumOptics scatOnly{0.0,1.0,0.0};
    TwoStreamResult t2=twoStreamSlab(scatOnly,2.0,0.0);
    printf("[opt] RT conservative: R=%.4f T=%.4f sum=%.6f\n",t2.reflectance,t2.transmittance,t2.reflectance+t2.transmittance);
    ck(rel(t2.reflectance+t2.transmittance,1.0,1e-9),"rt_conservative_energy","R+T=1");
    MediumOptics mixed{0.2,1.0,0.6};
    TwoStreamResult t3=twoStreamSlab(mixed,2.0,0.0);
    ck(t3.absorbed>0 && rel(t3.reflectance+t3.transmittance+t3.absorbed,1.0,1e-9),"rt_absorption_conserves","R+T+A=1");
    TwoStreamResult t4=twoStreamSlab(scatOnly,30.0,0.0);
    ck(t4.reflectance>0.9 && t4.transmittance<0.1,"rt_thick_reflects","thick scattering slab bright");
    printf("[opt] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
