#include "physics/engine/electromagnetism.h"
#include <cstdio>
#include <cmath>
#include <vector>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-18; }
int main(){
    ck(emRegionForWavelengthM(100.0)==EMRegion::Radio,"band_radio","100 m");
    ck(emRegionForWavelengthM(0.1)==EMRegion::Microwave,"band_microwave","10 cm");
    ck(emRegionForWavelengthM(1e-4)==EMRegion::Terahertz,"band_thz","100 um");
    ck(emRegionForWavelengthM(5e-6)==EMRegion::Infrared,"band_ir","5 um");
    ck(emRegionForWavelengthM(500e-9)==EMRegion::Visible,"band_visible","500 nm");
    ck(emRegionForWavelengthM(300e-9)==EMRegion::Ultraviolet,"band_uv","300 nm");
    ck(emRegionForWavelengthM(1e-9)==EMRegion::XRay,"band_xray","1 nm");
    ck(emRegionForWavelengthM(1e-12)==EMRegion::Gamma,"band_gamma","1 pm");
    // Lorentz dispersion: resonance absorption, low-freq index > 1
    double w0=3e15;
    std::vector<LorentzOscillator> osc={{1e31,w0,1e14}};
    auto epsLow=complexPermittivity(1e15,1.0,osc);
    auto epsRes=complexPermittivity(w0,1.0,osc);
    auto nIdx=complexRefractiveIndex(1e15,1.0,osc);
    printf("[em] Lorentz: epsLow=(%.3f,%.3f) epsRes=(%.2f,%.3f) n=(%.4f,%.6f)\n",epsLow.real(),epsLow.imag(),epsRes.real(),epsRes.imag(),nIdx.real(),nIdx.imag());
    ck(epsLow.real()>1.0 && epsRes.imag()>0.0,"lorentz_dispersion_absorption","below resonance n>1, resonance absorbs");
    ck(rel(speedOfLightInMaterial(2.25),Constants::c/1.5,1e-12),"light_speed_glass","c/1.5");
    double wp=1.4e16; // aluminium-like plasma frequency
    double Rlow=metalNormalReflectivity(1e13,wp,1e13), Rhigh=metalNormalReflectivity(1e16,wp,1e13);
    printf("[em] metal reflectivity: low=%.4f high=%.4f\n",Rlow,Rhigh);
    ck(Rlow>0.95 && Rhigh<Rlow,"metal_plasma_reflection","reflects below plasma freq, transmits above");
    double delta=skinDepthM(2*3.141592653589793*1e9,5.96e7);
    printf("[em] copper skin depth @1GHz = %.3e m\n",delta);
    ck(delta>1e-6 && delta<3e-6,"skin_depth_copper","~2.06 um");
    // FDTD wave speed in vacuum vs dielectric eps=4
    auto measure=[&](double epsR){
        FDTDGrid2D g; g.init(100,100,1e-3,0.5); g.setUniformMaterial(epsR,0.0,1.0);
        g.addGaussianPulseEz(0.05,0.05,1.0,20e-3,4e-3);
        double best=0; int tPeak=0;
        for(int s=1;s<400;s++){
            g.step();
            double a=std::fabs(g.Hz[(size_t)50*100+70]);
            if(a>best){best=a;tPeak=s;}
        }
        return tPeak;
    };
    int tVac=measure(1.0), tDiel=measure(4.0);
    printf("[em] FDTD arrival: vacuum=%d steps dielectric(eps=4)=%d speed ratio=%.3f\n",tVac,tDiel,(double)tVac/(double)tDiel);
    ck(tVac>0 && tDiel>tVac,"fdtd_propagates","pulse arrives");
    ck((double)tDiel/(double)tVac > 1.5 && (double)tDiel/(double)tVac < 2.6,"fdtd_dielectric_slows","~2x delay for eps=4");
    // FDTD stability with PEC
    FDTDGrid2D g2; g2.init(60,60,1e-3,0.5); g2.addGaussianPulseEz(0.03,0.03,1.0,20e-3,3e-3);
    double e0=g2.totalEnergyJPerM();
    for(int s=0;s<400;s++) g2.step();
    double e1=g2.totalEnergyJPerM();
    ck(std::isfinite(e1) && e1 < e0*5.0,"fdtd_stable_pec","energy bounded");
    // Einstein A/B
    double freq=Constants::c/532e-9;
    auto coeff=einsteinAB(freq,2.0);
    double ratioAB=coeff.A21/coeff.B21;
    double expected=Constants::hbar*std::pow(2*Constants::pi*freq,3)/(Constants::pi*Constants::pi*std::pow(Constants::c,3));
    ck(rel(ratioAB,expected,1e-9),"einstein_AB_ratio","A/B = hbar w^3/(pi^2 c^3)");
    ck(rel(coeff.B12*2.0,coeff.B21,1e-9),"einstein_degeneracy","g1 B12 = g2 B21");
    // cavity threshold/lifetime
    LaserCavity cav; cav.lengthM=1.0; cav.mirrorReflectivityR1=1.0; cav.mirrorReflectivityR2=1.0; cav.internalLossPerM=0.1;
    ck(rel(cavityThresholdGainPerM(cav),0.1,1e-12),"cavity_threshold_loss","= internal loss");
    LaserCavity cav2; cav2.lengthM=1.0; cav2.mirrorReflectivityR1=0.99; cav2.mirrorReflectivityR2=0.95; cav2.internalLossPerM=0.1;
    double gth=cavityThresholdGainPerM(cav2);
    double gexp=0.1 + (-std::log(0.99)-std::log(0.95))/(2.0);
    printf("[em] cavity threshold gain=%.4f /m photon lifetime=%.3e s\n",gth,cavityPhotonLifetimeS(cav2));
    ck(rel(gth,gexp,1e-9) && cavityPhotonLifetimeS(cav2)>0,"laser_cavity_threshold","mirror+internal loss");
    LaserMedium lm; lm.sigmaEmissionM2=1e-20; lm.upperLifetimeS=1e-8;
    double pumpTh=laserThresholdPumpDensity(lm,cav2);
    ck(pumpTh>0 && rel(laserGainPerM(lm,1e22),100.0,1e-9),"laser_gain_threshold","gain=sigma*inv");
    // rate equations: pump populates upper level (no photons), stimulated emission depletes faster
    TwoLevelRateState st; st.N1=1e24; st.N2=0; st.photonDensityM3=0;
    for(int i=0;i<200;i++) stepTwoLevelRates(st,lm,cav2,1e33,1e-11,false);
    ck(st.N2>0 && rel(st.N1+st.N2,1e24,1e-9),"rate_equations_population_conservation","N1+N2 conserved under pumping");
    TwoLevelRateState dark; dark.N1=0; dark.N2=1e24; dark.photonDensityM3=0;
    TwoLevelRateState bright=dark; bright.photonDensityM3=1e21;
    for(int i=0;i<200;i++){ stepTwoLevelRates(dark,lm,cav2,0.0,1e-14,false); stepTwoLevelRates(bright,lm,cav2,0.0,1e-14,true); }
    printf("[em] laser rates: spontaneous N2=%.3e stimulated N2=%.3e photons=%.3e\n",dark.N2,bright.N2,bright.photonDensityM3);
    ck(bright.N2 < dark.N2 && rel(bright.N1+bright.N2,1e24,1e-9),"stimulated_emission_depletes_upper","photons deplete N2, population conserved");
    // Gaussian beam
    GaussianBeam gb; gb.wavelengthM=532e-9; gb.waistRadiusM=1e-3; gb.powerW=0.01;
    double zR=gaussianRayleighRangeM(gb);
    double Iw=gaussianBeamIntensityWm2(gb,0.0,0.0), Iedge=gaussianBeamIntensityWm2(gb,0.0,gb.waistRadiusM);
    ck(rel(zR,3.141592653589793*1e-6/532e-9,1e-9),"gaussian_rayleigh_range","pi w0^2/lambda");
    ck(rel(Iw,gaussianPeakIntensityAtWaistWm2(gb),1e-12) && rel(Iedge/Iw,std::exp(-2.0),1e-9),"gaussian_intensity_profile","TEM00 1/e^2 radius");
    ck(rel(gaussianBeamRadiusM(gb,zR),gb.waistRadiusM*std::sqrt(2.0),1e-9),"gaussian_w_at_zR","sqrt2*w0");
    ck(rel(gaussianFarFieldDivergenceRad(gb),532e-9/(3.141592653589793*1e-3),1e-9),"gaussian_divergence","lambda/(pi w0)");
    double lw1=schawlowTownesLinewidthHz(532e-9,1e-8,0.01), lw2=schawlowTownesLinewidthHz(532e-9,1e-8,1.0);
    ck(lw1>lw2 && lw2>0,"schawlow_townes_scaling","linewidth drops with power");
    printf("[em] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
