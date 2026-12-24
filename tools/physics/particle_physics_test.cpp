#include "physics/advanced.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
int main(){
    // relativistic charged particle gyrates in pure B with constant speed
    double pos[3]={0,0,0}, vel[3]={1.0e6,0,0};
    Vec3 E{0,0,0}, B{0,0,1.0};
    double speed0=std::sqrt(vel[0]*vel[0]+vel[1]*vel[1]+vel[2]*vel[2]);
    double q=Constants::eCharge, m=Constants::mp;
    double dt=1e-9;
    for(int i=0;i<2000;i++) relParticlePush(pos,vel,q,m,E,B,dt);
    double speed1=std::sqrt(vel[0]*vel[0]+vel[1]*vel[1]+vel[2]*vel[2]);
    printf("[part] B gyro: speed %.6e -> %.6e pos=(%.3e,%.3e,%.3e)\n",speed0,speed1,pos[0],pos[1],pos[2]);
    ck(std::fabs(speed1-speed0)/speed0 < 1e-9,"boris_B_energy_conservation","speed preserved in magnetic field");
    // E field accelerates
    double p2[3]={0,0,0}, v2[3]={0,0,0}; Vec3 E2{10.0,0,0}; Vec3 B0{0,0,0};
    for(int i=0;i<1000;i++) relParticlePush(p2,v2,q,m,E2,B0,1e-9);
    ck(v2[0]>0.0 && p2[0]>0.0,"boris_E_acceleration","positive charge accelerated along E");
    // E x B drift for electron/ion? check v drift approx ExB/B2 nonrel
    Vec3 Ed{0,100.0,0}, Bd{0,0,0.01};
    double vdrift=std::fabs(Ed.y/Bd.z);
    double pe[3]={0,0,0}, ve[3]={Ed.y/Bd.z,0,0};
    double mass=Constants::mp;
    for(int i=0;i<20000;i++) relParticlePush(pe,ve,Constants::eCharge,mass,Ed,Bd,1e-8);
    printf("[part] ExB drift: v=(%.4f,%.4f,%.4f) expected z? drift ~ ExB/B2 = %.3f\n",ve[0],ve[1],ve[2],vdrift);
    ck(std::fabs(ve[0]-vdrift)/vdrift < 1e-3 && std::fabs(ve[1])<1.0,"exb_drift","pure ExB drift preserved ~ E/B");
    // two-body decay kinematics energy-momentum
    double M=Constants::earthMass*0 + 1.0; // use arbitrary kg masses
    double m1=0.3, m2=0.2;
    double p=twoBodyDecayMomentumKgMs(M,m1,m2);
    double e1=std::sqrt(std::pow(p*Constants::c,2) + std::pow(m1*Constants::c*Constants::c,2)), e2=std::sqrt(std::pow(p*Constants::c,2) + std::pow(m2*Constants::c*Constants::c,2));
    ck(std::fabs((e1+e2)/(M*Constants::c*Constants::c)-1.0) < 1e-12,"two_body_decay_energy","E1+E2=M c2");
    ck(twoBodyDecayMomentumKgMs(1.0,0.6,0.6)==0.0,"two_body_threshold","below threshold -> 0");
    ck(std::fabs(relativisticBetaFromMomentum(3.0e8*Constants::mp,Constants::mp)-0.7071)<0.01,"beta_from_p","p=mc -> beta=0.707");
    printf("[part] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
