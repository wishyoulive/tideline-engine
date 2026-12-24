#include "physics/advanced.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-30; }
int main(){
    // relativity
    ck(rel(lorentzGamma(0.6),1.25,1e-12),"lorentz_gamma_beta0.6","gamma=1.25");
    Vec4 v{1.0,0.0,0.0,0.0};
    Vec4 b=lorentzBoostX(v,0.6);
    ck(rel(b.t,1.25,1e-12) && rel(b.x,-0.75,1e-12),"lorentz_boost","ct'=1.25, x'=-0.75");
    ck(rel(invariantInterval2(lorentzBoostX({2.0,1.0,0.3,0.2},0.5)),4.0-1.0-0.09-0.04,1e-12),"interval_invariant","SR interval preserved");
    ck(rel(properTimeRate(0.6),0.8,1e-12),"time_dilation","dτ/dt=0.8 at beta=.6");
    ck(rel(relDopplerFactor(0.6,1.0),2.0,1e-12),"doppler_approaching","factor 2 at beta=.6 head-on");
    double E=relativisticEnergyJ(1.0,0.0);
    ck(rel(E,Constants::c*Constants::c,1e-12),"emc2","E=mc2");
    double rs=schwarzschildRadiusM(Constants::sunMass);
    ck(rs>2900 && rs<3000,"schwarzschild_sun","~2953 m");
    double rsE=schwarzschildRadiusM(Constants::earthMass);
    ck(rsE>0.0088 && rsE<0.00895,"schwarzschild_earth","~8.87 mm");
    double td=gravTimeDilationFactor(schwarzschildRadiusM(Constants::earthMass)+6.371e6 - 8.87e-3,Constants::earthMass);
    ck(td>0.9 && td<1.0,"grav_time_dilation_surface","redshift small at Earth surface");
    double M=Constants::sunMass, r0=1.0*Constants::au;
    double Eorb=grCircularOrbitEnergyPerMass(M,r0);
    ck(std::fabs(Eorb-1.0)<1e-7,"gr_orbit_energy_weak","E/mc2 ~1 at 1 AU");
    GeodesicState gs{r0,0.0,0.0,std::sqrt(Constants::G*M*r0)};
    double rprev=gs.r; GeodesicState g2=grOrbitStepRK4(gs,M,100.0);
    ck(std::fabs(g2.r-rprev)<1.0,"gr_geodesic_step","circular orbit stays ~radius over 100s");
    // quantum/stat
    ck(rel(planckLengthM(),1.616255e-35,0.01),"planck_length","~1.616e-35 m");
    ck(rel(planckTimeS(),5.391247e-44,0.01),"planck_time","~5.391e-44 s");
    ck(rel(planckMassKg(),2.176434e-8,0.01),"planck_mass","~2.176e-8 kg");
    ck(rel(planckTemperatureK(),1.416784e32,0.01),"planck_temperature","~1.417e32 K");
    ck(rel(blackbodyExitanceWm2(5778.0),Constants::sigmaSB*std::pow(5778.0,4),1e-12),"stefan_boltzmann","sigma T4");
    ck(std::fabs(wienPeakWavelengthM(5778.0)-5.015e-7)/5.015e-7<0.01,"wien_peak_sun","~501.5 nm");
    double bb1=blackbodyRadianceWm2SrNm(500e-9,5778), bb2=blackbodyRadianceWm2SrNm(500e-9,300);
    ck(bb1>bb2*1e10,"planck_radiance_temp","5778K >> 300K at 500nm");
    double lamH=hydrogenTransitionWavelengthM(2,1);
    ck(rel(lamH,121.6e-9,0.02),"hydrogen_lyman_alpha","~121.6 nm");
    double Ebox=particleInBoxEnergyJ(1,1e-9,Constants::me);
    ck(rel(Ebox,6.025e-20,0.02),"particle_in_box_1nm","~6.025e-20 J");
    ck(rel(shoEnergyLevelJ(0,1.0),Constants::hbar*0.5,1e-12),"sho_zero_point","hbar omega/2");
    ck(rel(uncertaintyMinProduct(),Constants::hbar/2,1e-12),"uncertainty","hbar/2");
    ck(fermiDirac(0,0,300)>0.49 && fermiDirac(0,0,300)<0.51,"fermi_at_mu","f=0.5 at E=mu");
    ck(std::fabs(maxwellBoltzmannSpeedPdf(mostProbableSpeed(Constants::me,300),Constants::me,300))>0,"maxwell_pdf","positive at v_mode");
    ck(wkbTunnelingProbability(1e-20,2e-20,1e-10,Constants::me)>0 && wkbTunnelingProbability(1e-20,2e-20,1e-10,Constants::me)<1,"wkb_tunneling","in (0,1)");
    // thermo/EM
    ck(rel(idealGasPressure(1.0,273.15,0.022414),101325.0,0.005),"ideal_gas_STP","~101325 Pa");
    ck(rel(carnotEfficiency(500,300),0.4,1e-12),"carnot","0.4");
    ck(rel(capillaryLengthM(0.072,1000,9.81),2.709e-3,0.02),"capillary_length_water","~2.7 mm");
    ck(rel(dielectricVacuumWaveSpeed(),Constants::c,1e-7),"em_wave_speed","c=1/sqrt(eps0 mu0)");
    Vec3 Ef{1000,0,0}, B{0,0,1e-3}, vel{100,0,0};
    Vec3 F=lorentzForceLaw(1e-6,Ef,vel,B);
    ck(rel(F.x,1e-3,1e-9) && rel(F.y,-1e-7,1e-9),"lorentz_force","q(E+vxB)");
    double P=larmorRadiationPowerW(Constants::eCharge,9.81);
    ck(P>1e-53 && P<1e-50,"larmor_power","electron 1g acceleration ~5.5e-52 W");
    // orbits/cosmology
    double T=keplerOrbitalPeriodS(Constants::earthMass,6.771e6);
    ck(T>5000 && T<6000,"leo_period","~92.5 min");
    ck(rel(escapeVelocity(Constants::earthMass,6.371e6),11186.0,0.01),"earth_escape_velocity","~11.19 km/s");
    ck(rel(visVivaSpeed(Constants::sunMass,Constants::au,Constants::au),29780.0,0.01),"earth_orbital_speed","~29.78 km/s");
    double H0=hubbleParameterS(70.0);
    ck(rel(hubbleLawVelocity(Constants::c/H0,70.0),Constants::c,1e-9),"hubble_distance","v=c at c/H0");
    ck(rel(cmbTemperatureRedshift(0.0),2.72548,1e-9),"cmb_today","2.72548 K");
    ck(rel(cmbTemperatureRedshift(1.0),5.45096,1e-6),"cmb_z1","5.451 K");
    ck(rel(hawkingTemperatureK(Constants::sunMass),6.17e-8,0.03),"hawking_sun","~6.2e-8 K");
    ck(blackHoleEvaporationTimeS(Constants::sunMass)>1e60,"bh_evap_sun","huge");
    // particles/nuclear
    int pc; const ParticleRec* sm=standardModelTable(pc);
    ck(pc>=17,"standard_model_table","quarks/leptons/bosons");
    ck(rel(sm[14].massEv/1e9,80.377,1e-6),"W_mass","80.377 GeV");
    double qDT=fusionDTEnergyJ()/Constants::eCharge/1e6;
    ck(qDT>17.4 && qDT<17.8,"D_T_fusion_Q","~17.6 MeV");
    double qF=fissionU235EnergyJ()/Constants::eCharge/1e6;
    ck(qF>160 && qF<200,"U235_fission_Q","~173-200 MeV");
    FundamentalCouplings fc=fundamentalCouplings();
    ck(rel(fc.alphaEM,1.0/137.036,0.001),"alpha_fs","1/137");
    ck(fc.alphaStrong>0.1 && fc.alphaStrong<0.13,"alpha_s","~0.118");
    ck(fc.gNewtonDimlessAtProtonScale>1e-40 && fc.gNewtonDimlessAtProtonScale<1e-37,"gravity_weakness","~5.9e-39");
    printf("[phys-adv] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
