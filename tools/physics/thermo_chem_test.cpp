#include "physics/engine/thermo_chem.h"
#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
#include <vector>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
static bool rel(double a,double b,double tol){ return std::fabs(a-b) <= std::fabs(b)*tol + 1e-18; }
int main(){
    int iH=elementIndexBySymbol("H"), iO=elementIndexBySymbol("O");
    int ec; const ElementRec* els=elementTable(ec);
    double mH=els[iH].molarMassKg, mO=els[iO].molarMassKg;
    SubstanceSpec water=makeSubstance("water",{{iH,2*mH/(2*mH+mO)},{iO,mO/(2*mH+mO)}},1000,0.0,0.072);
    int iSi=elementIndexBySymbol("Si");
    SubstanceSpec sand=makeSubstance("sand",{{iSi,0.467},{iO,0.533}},2650,0.35);
    ThermoMaterial wm=deriveThermoMaterial(water,0.1);
    ThermoMaterial sm=deriveThermoMaterial(sand,0.1);
    printf("[tc] water mat: rho=%.0f cp=%.0f k=%.2f Lf=%.0f Lv=%.0f\n",wm.densityKgM3,wm.cpJPerKgK,wm.thermalConductivityWmK,wm.latentFusionJPerKg,wm.latentVaporJPerKg);
    ck(wm.densityKgM3==1000 && rel(wm.cpJPerKgK,4184,1e-9) && rel(wm.latentFusionJPerKg,333500,1e-9),"water_thermo_props","measured water");
    ck(sm.meltingK>1500,"quartz_melting","material-specific melting");
    // enthalpy / phase change pinning
    ThermoChemGrid2D g; g.init(1,1,0,0,1.0,wm,nullptr,0,273.15);
    double mass=g.massKgPerM2[0];
    double E0=g.energyJPerM2[0];
    double T,l,v;
    g.enthalpyToState(E0 + 0.5*mass*wm.latentFusionJPerKg, mass, T,l,v);
    ck(rel(T,273.15,1e-9) && rel(l,0.5,1e-6) && v==0,"melt_latent_half","T pinned 273.15K, liquid=0.5");
    g.enthalpyToState(E0 + mass*wm.latentFusionJPerKg + mass*wm.cpJPerKgK*10.0, mass, T,l,v);
    ck(rel(T,283.15,1e-9) && rel(l,1.0,1e-9),"liquid_heats","283.15K liquid");
    double Eboil=g.energyForTemp(mass,373.15) + 0.5*mass*wm.latentVaporJPerKg;
    g.enthalpyToState(Eboil, mass, T,l,v);
    ck(rel(T,373.15,1e-9) && rel(v,0.5,1e-6),"boil_latent_half","T pinned 373.15K, vapor=0.5");
    // 1D conduction conservation
    ThermoChemGrid2D c; c.init(16,1,0,0,1.0,sm,nullptr,0,300.0);
    c.setTemp(0,0,400.0);
    double Et0=c.totalEnergyJ();
    for(int i=0;i<200;i++) c.step(1.0,nullptr,0,300,nullptr,true,false);
    double Et1=c.totalEnergyJ();
    double T1=c.tempK[1], T7=c.tempK[7];
    printf("[tc] conduction: Et drift=%.3e T1=%.2f T7=%.2f\n",(Et1-Et0)/Et0,T1,T7);
    ck(std::fabs(Et1-Et0)/Et0 < 1e-9,"conduction_conserves_energy","insulated total conserved");
    ck(T1>300.005 && T7<400.0,"conduction_spreads","heat diffuses into neighbor");
    // radiation exchange
    ThermoChemGrid2D r; r.init(1,1,0,0,1.0,wm,nullptr,0,350.0);
    double E0r=r.totalEnergyJ(); r.step(10.0,nullptr,0,300,nullptr,false,true);
    ck(r.tempK[0] < 350.0 && r.tempK[0] > 300.0,"radiative_cooling","cools toward ambient");
    ThermoChemGrid2D r2; r2.init(1,1,0,0,1.0,wm,nullptr,0,350.0);
    r2.step(10.0,nullptr,1000.0,300,nullptr,false,true);
    ck(r2.tempK[0] > r.tempK[0],"sun_warms_surface","solar irradiance adds heat");
    // chemistry: A -> B first order Arrhenius
    ChemistryRegistry chem;
    int A=chem.addSpecies("A",{{iO,1.0}},0.1,0,1000);
    int B=chem.addSpecies("B",{{iO,1.0}},0.1,0,1000);
    chem.addReaction("A_to_B",{{"A",1.0}},{{"B",1.0}},50000.0,1e5,-100000.0,false);
    auto runRxn=[&](double T,double& Bm,double& dE){
        ThermoChemGrid2D cg; cg.init(1,1,0,0,1.0,wm,&chem,2,T);
        cg.setSpecies(A,0,0,10.0);
        double E0=cg.totalEnergyJ();
        cg.step(0.1,&chem,0,T,nullptr,false,false);
        Bm=cg.totalSpeciesMol(B); dE=cg.totalEnergyJ()-E0;
    };
    double B300,E300,B350,E350;
    runRxn(300,B300,E300); runRxn(350,B350,E350);
    printf("[tc] rxn: B(300)=%.4f B(350)=%.4f dE350=%.1f J/m2\n",B300,B350,E350);
    ck(B300>0 && B350>B300*5.0,"arrhenius_temp_dependence","hotter much faster");
    double ratio=B350/B300, arr=std::exp(-50000.0/8.314462618*(1.0/350.0-1.0/300.0));
    ck(rel(ratio,arr,0.05),"arrhenius_ratio","matches exp(-Ea/R(1/T2-1/T1))");
    ck(E350>0.0,"exothermic_heats","negative reaction enthalpy raises energy");
    // balanced H2 + 0.5 O2 -> H2O reaction, derived enthalpy
    ChemistryRegistry c2;
    c2.addSpecies("H2",{{iH,1.0}},2*mH,-0.0,14300);
    c2.addSpecies("O2",{{iO,1.0}},2*mO,0.0,918);
    c2.addSpecies("H2O",{{iH,2*mH/(2*mH+mO)},{iO,mO/(2*mH+mO)}},2*mH+mO,-285830.0,4184);
    int h2oReaction=c2.addReaction("combustion",{{"H2",1.0},{"O2",0.5}},{{"H2O",1.0}},1.0e5,1e9,0.0,true);
    bool ok=true; try{ c2.validate(); }catch(...){ ok=false; }
    ck(ok,"reaction_element_mass_balance","H2+0.5O2->H2O balanced");
    ck(rel(c2.reactions[h2oReaction].enthalpyJPerMol,-285830.0,0.02),"reaction_enthalpy_derived","formation enthalpy diff");
    // fluid advection conserves total species
    PhysicsEngine e;
    int gi=e.addFluidGrid(16,8,0,0,0.5,9.81);
    FluidGrid2D* fg=e.fluidGrid(gi);
    std::fill(fg->h.begin(),fg->h.end(),1.0);
    std::fill(fg->qx.begin(),fg->qx.end(),0.5);
    int A2=e.chemistry.addSpecies("A",{{iO,1.0}},0.1,0,1000);
    e.chemistry.addSpecies("B",{{iO,1.0}},0.1,0,1000);
    int ti=e.addThermoGrid(16,8,0,0,0.5,wm,300.0);
    ThermoChemGrid2D* tg=e.thermoGrid(ti);
    tg->setSpecies(A2,3,4,10.0);
    // note: engine resized species arrays at grid creation; species count was 2 here
    double before=tg->totalSpeciesMol(A2);
    for(int s=0;s<30;s++) tg->step(0.02,&e.chemistry,0,300,fg,false,false);
    double after=tg->totalSpeciesMol(A2);
    printf("[tc] advection species: %.6f -> %.6f drift=%.3e\n",before,after,(after-before)/before);
    ck(std::fabs(after-before)/before < 1e-9,"species_advection_conserves","closed domain mass conserved");
    printf("[tc] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
