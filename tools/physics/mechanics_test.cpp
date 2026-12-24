#include "physics/engine/mechanics.h"
#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-15; }
int main(){
    int iSi=elementIndexBySymbol("Si"), iO=elementIndexBySymbol("O");
    int ec; const ElementRec* els=elementTable(ec);
    double wO=2*els[iO].molarMassKg/(els[iSi].molarMassKg+2*els[iO].molarMassKg);
    SubstanceSpec sand=makeSubstance("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
    SubstanceSpec rock=makeSubstance("rock",{{iSi,0.7},{iO,0.3}},2700,0.02);
    printf("[mech] sand: E=%.3e Pa strength=%.3e Pa strain=%.3e\n",youngsModulusPa(sand),tensileStrengthPa(sand),fractureStrain(sand));
    ck(rel(youngsModulusPa(sand),70e9,0.01),"sand_modulus","70 GPa");
    ck(tensileStrengthPa(rock)>0 && fractureStrain(rock)>0 && fractureStrain(rock)<0.05,"rock_brittle_strain","small fracture strain");
    // rod spring force
    SoftBody rod=SoftBody::createRod(sand,1.0,0.01,1,0.01);
    rod.nodes[0].fixed=true;
    rod.nodes[1].pos[0]=1.000001;
    rod.computeForces();
    double F=rod.nodes[1].force[0];
    double kexp=youngsModulusPa(sand)*3.141592653589793*0.01*0.01/1.0;
    printf("[mech] rod spring F=%.3f expected %.3f\n",F,-kexp*1e-6);
    ck(rel(F,-kexp*1e-6,0.01),"hooke_law_bond","F=k*dx");
    // fracture beyond break strain
    SoftBody rod2=SoftBody::createRod(sand,1.0,0.01,4,0.01);
    for(size_t i=0;i<rod2.nodes.size();i++) rod2.nodes[i].pos[0]=(double)i*0.251;
    rod2.computeForces();
    printf("[mech] fracture: intact=%d/%zu events=%d Erel=%.3e\n",rod2.intactBondCount(),rod2.bonds.size(),rod2.fractureEventCount,rod2.lastReleasedEnergyJ);
    ck(rod2.intactBondCount()==0 && rod2.fractureEventCount==(int)rod2.bonds.size(),"bonds_break_over_strain","all bonds fractured");
    ck(rod2.lastReleasedEnergyJ>0,"fracture_release_energy","elastic energy recorded");
    // plate intact/mass
    SoftBody plate=SoftBody::createPlate(rock,1.0,1.0,0.01,4,4,0.01);
    ck(plate.nodes.size()==16 && plate.bonds.size()>0 && plate.totalMassKg()>0,"plate_created","nodes/bonds/mass");
    // granular excavation
    GranularBed2D bed; bed.init(24,24,0,0,0.25,sand,1.0,0.58);
    double m0=bed.totalMassKg(), h0=bed.sampleHeight(3.0,3.0);
    ExcavationResult failRes=bed.excavate(3.0,3.0,0.75,10.0,0.01); // 1000 Pa < ~2350 Pa cohesion
    ck(failRes.toolFailed && failRes.removedMassKg==0,"excavation_tool_fails_soft","insufficient stress");
    ExcavationResult ex=bed.excavate(3.0,3.0,0.75,5000.0,0.01,0.8); // 500 kPa stress
    double m1=bed.totalMassKg(), h1=bed.sampleHeight(3.0,3.0);
    printf("[mech] excavate: removed=%.3f kg bed delta=%.3f kg h %.3f->%.3f\n",ex.removedMassKg,m0-m1,h0,h1);
    ck(ex.removedMassKg>0 && rel(ex.removedMassKg,m0-m1,1e-9),"excavation_mass_conservation","removed = bed mass loss");
    ck(h1<h0,"excavation_lowers_bed","hole created");
    // avalanche relaxation conserves mass and lowers slope
    GranularBed2D pile; pile.init(17,17,0,0,0.25,sand,0.0,0.58);
    pile.heightM[8*17+8]=3.0;
    double pileM0=pile.totalMassKg();
    double slopeBefore=0.0;
    for(int j=0;j<17;j++) for(int i=0;i<16;i++) slopeBefore=std::max(slopeBefore,std::fabs(pile.heightM[(size_t)j*17+i]-pile.heightM[(size_t)j*17+i+1])/0.25);
    double slopeAfter=pile.relaxAvalanches(4000);
    double pileM1=pile.totalMassKg();
    double tanT=std::tan(0.58);
    printf("[mech] avalanche: slope %.2f -> %.2f (tan=%.3f) mass drift=%.3e\n",slopeBefore,slopeAfter,tanT,(pileM1-pileM0)/pileM0);
    ck(std::fabs(pileM1-pileM0)/pileM0 < 1e-12,"avalanche_conserves_mass","mass conserved");
    ck(slopeAfter <= tanT + 0.02 && slopeAfter < slopeBefore*0.6,"avalanche_relaxes_slope","slope approaches repose angle");
    // engine body fracture conserves mass & momentum
    PhysicsConfig cfg; cfg.enableExternalGravity=false; cfg.enableMutualGravity=false; cfg.enableShortRange=false; cfg.enableDrag=false; cfg.enableBuoyancy=false; cfg.enableBrownian=false;
    PhysicsEngine e(cfg);
    int mid=e.addMaterial("rock",{{iSi,0.7},{iO,0.3}},2700,0.02);
    uint64_t bid=e.spawnSphere(mid,0,0,0,0.1);
    Entity* b=e.findBody(bid); b->vel[0]=2.0; b->vel[1]=-1.0;
    double mass0=b->massKg; double px0=mass0*2.0, py0=mass0*-1.0;
    int nf=e.fractureBody(bid,4,0.5);
    double mt=0, px=0, py=0;
    for(auto& fr : e.bodies()){ mt+=fr.massKg; px+=fr.massKg*fr.vel[0]; py+=fr.massKg*fr.vel[1]; }
    printf("[mech] fracture body: frags=%d mass %.6f->%.6f momentum (%.5f,%.5f)->(%.5f,%.5f) events=%zu\n",nf,mass0,mt,px0,py0,px,py,e.fractureEvents().size());
    ck(nf==4 && e.bodies().size()==4 && e.fractureEvents().size()==1,"body_fracture_count","4 fragments + event");
    ck(rel(mt,mass0,1e-9),"body_fracture_mass","mass conserved");
    ck(rel(px,px0,1e-9) && rel(py,py0,1e-9),"body_fracture_momentum","momentum conserved");
    printf("[mech] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
