#include "physics/engine/quantum_chem.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-12; }
int main(){
    ck(rel(hydrogenRadialNormalization(1,0),1.0,0.002),"h1s_norm","integral=1");
    ck(rel(hydrogenRadialNormalization(2,0),1.0,0.002),"h2s_norm","integral=1");
    ck(rel(hydrogenRadialNormalization(2,1),1.0,0.002),"h2p_norm","integral=1");
    ck(rel(hydrogenRadialNormalization(3,1),1.0,0.003),"h3p_norm","integral=1");
    double r1s=hydrogenMostProbableRadiusBohr(1,0), r2p=hydrogenMostProbableRadiusBohr(2,1);
    printf("[qc] H radii: 1s max=%.4f bohr, 2p max=%.4f bohr, <r>1s=%.4f\n",r1s,r2p,hydrogenMeanRadiusBohr(1,0));
    ck(rel(r1s,1.0,0.01),"h1s_most_probable","1 bohr");
    ck(rel(r2p,4.0,0.02),"h2p_most_probable","4 bohr");
    ck(rel(hydrogenMeanRadiusBohr(1,0),1.5,0.01),"h1s_mean_radius","1.5 bohr");
    ck(rel(hydrogenOrbitalEnergyHartree(1),-0.5,1e-12) && rel(hydrogenOrbitalEnergyHartree(2),-0.125,1e-12),"hydrogen_energies","-0.5, -0.125 Hartree");
    ck(rel(boysF0(0.0),1.0,1e-12) && rel(boysF0(1.0),0.746824,0.002),"boys_F0","F0(1)~0.746824");
    ContractedSBasis b=hydrogenSTO3G(0,0,0);
    ck(rel(contractedOverlapS(b,b),1.0,1e-9),"sto3g_normalized","self overlap=1");
    STO3GBasisSet bs=buildH2STO3G(1.4);
    double ov=bs.overlapS[1];
    printf("[qc] H2 R=1.4: S=%.5f H00=%.5f H01=%.5f ERI(AA|AA)=%.5f\n",ov,bs.hCore[0],bs.hCore[1],bs.eri[0]);
    ck(ov>0.55 && ov<0.8,"h2_overlap","~0.65");
    HartreeFockResult hf=hartreeFockH2(1.4);
    printf("[qc] H2 RHF R=1.4: conv=%d it=%d Eelec=%.6f Enuc=%.6f Etot=%.6f HOMO=%.4f LUMO=%.4f\n",hf.converged,hf.iterations,hf.electronicEnergyHartree,hf.nuclearRepulsionHartree,hf.totalEnergyHartree,hf.homoHartree,hf.lumoHartree);
    ck(hf.converged && hf.iterations>0,"h2_scf_converged","SCF converged");
    ck(hf.totalEnergyHartree > -1.25 && hf.totalEnergyHartree < -1.05,"h2_total_energy","~-1.12 Hartree STO-3G");
    ck(hf.homoHartree < 0.0 && hf.lumoHartree > 0.0,"h2_homo_lumo_gap","occupied bonding <0, antibonding >0");
    double rNuc[3]={0.0,0.0,0.0}; double rho0=hf.electronDensityAtPoint(rNuc);
    double rFar[3]={10.0,0.0,0.0}; double rhoFar=hf.electronDensityAtPoint(rFar);
    ck(rho0>0.1 && rhoFar<rho0*0.01,"h2_electron_density","density concentrated at nuclei");
    HartreeFockResult eq=h2Equilibrium(0.8,3.0,45);
    // Compare against two isolated H atoms in the same STO-3G basis (H2+ at R=20 gives one H atom).
    HartreeFockResult hAtom=hartreeFockH2Plus(20.0);
    double eHAtom=hAtom.totalEnergyHartree;
    double binding=2.0*eHAtom - eq.totalEnergyHartree;
    printf("[qc] H2 equilibrium: R=%.3f bohr (%.4f A) Etot=%.6f 2*E_H=%.6f binding=%.4f Hartree (%.2f eV)\n",eq.bondLengthBohr,eq.bondLengthBohr*BOHR_M/ANGSTROM_M,eq.totalEnergyHartree,2*eHAtom,binding,binding*HARTREE_J/Constants::eV);

    ck(eq.bondLengthBohr>1.1 && eq.bondLengthBohr<1.8,"h2_bond_length","~1.4 bohr / 0.74 A");
    ck(binding>0.1 && binding<0.3,"h2_binding_energy_positive","bound vs 2 isolated STO-3G H atoms");
    HartreeFockResult hp=hartreeFockH2Plus(2.0);
    printf("[qc] H2+ R=2.0: Etot=%.6f Hartree HOMO=%.4f\n",hp.totalEnergyHartree,hp.homoHartree);
    ck(hp.totalEnergyHartree > -0.75 && hp.totalEnergyHartree < -0.45,"h2plus_energy","~-0.6 Hartree");
    printf("[qc] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
