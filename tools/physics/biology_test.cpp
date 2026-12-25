#include "physics/engine/biology.h"
#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
int main(){
    CellGenome het=CellGenome::defaultHeterotroph();
    CellGenome pho=CellGenome::defaultPhototroph();
    double r=cellRadiusM(1e-12);
    printf("[bio] cell mass 1e-12 kg -> radius %.3e m (%.2f um)\n",r,r*1e6);
    ck(r>5e-6 && r<7e-6,"cell_radius","~6.2 um for 1 pg (1000 um3)");
    ck(std::fabs(metabolicTempFactor(293.15,293.15,15,2)-1.0)<1e-9,"temp_optimum","factor 1 at optimum");
    ck(metabolicTempFactor(253.15,293.15,10,2)<0.2,"temp_cold_stress","low at -20C");
    double umax=monodUptakeRate(2.0,0.01,0.01,1e-12), uhalf=monodUptakeRate(2.0,0.01,0.01,1e-12);
    double u0=monodUptakeRate(2.0,0.01,0.01,1e-12), uLow=monodUptakeRate(2.0,0.01,0.005,1e-12);
    printf("[bio] Monod uptake at K: %.3e kg/s half-max expected %.3e\n",u0,1e-12*1.0);
    ck(std::fabs(u0/(1e-12*1.0)-1.0)<1e-9,"monod_half_sat","rate half of max at K");
    ck(uLow < u0,"monod_increases_with_nutrient","more nutrient -> faster");
    // growth + division + mass conservation
    EcosystemParams ep; ep.tempK=293.15; ep.enableMutation=false; ep.rngSeed=42; ep.maintenanceRateWPerKg=1e-4; ep.oxygenSupplyRate=1e-3;
    Ecosystem2D eco; eco.init(16,16,0,0,1.0,ep,0.05,0.05);
    double m0=eco.totalConservedMassKgM2();
    uint64_t cid=eco.addCell(8,8,het,1e-12,1e5);
    for(int i=0;i<200;i++) eco.step(0.05,nullptr);
    double m1=eco.totalConservedMassKgM2();
    printf("[bio] growth: cells=%d biomass=%.3e kg/m2 mass drift=%.3e\n",eco.aliveCellCount(),eco.totalBiomassKgM2(),(m1-m0)/m0);
    ck(eco.aliveCellCount()>1,"cell_divides","population grows");
    ck(std::fabs(m1-m0)/std::max(m0,1e-12)<1e-3,"growth_mass_conservation","nutrient+detritus+biomass conserved");
    (void)cid;
    // mutation on vs off
    auto runLineage=[&](bool mut, double rate, int steps){
        EcosystemParams p=ep; p.enableMutation=mut; p.rngSeed=7;
        Ecosystem2D e; e.init(12,12,0,0,1.0,p,0.05,0.05);
        CellGenome g=het; g.g[7]=rate;
        e.addCell(6,6,g,1.9e-12,1e5); // near division
        for(int i=0;i<steps;i++) e.step(0.02,nullptr);
        double maxDiff=0;
        for(auto& c:e.cells) for(int j=0;j<GENOME_GENES;j++) maxDiff=std::max(maxDiff,std::fabs(c.genome.g[(size_t)j]-g.g[(size_t)j]));
        return maxDiff;
    };
    double dNoMut=runLineage(false,0.5,300);
    double dMut=runLineage(true,0.5,300);
    printf("[bio] genome drift: no-mut=%.3e mut=%.3e\n",dNoMut,dMut);
    ck(dNoMut==0.0,"no_mutation_clone_genomes","identical genomes");
    ck(dMut>1e-9,"mutation_changes_genome","offspring mutated");
    // selection: fast uptake lineage dominates
    EcosystemParams sp=ep; sp.enableMutation=false; sp.rngSeed=9; sp.maintenanceRateWPerKg=1e-3;
    Ecosystem2D sel; sel.init(20,20,0,0,1.0,sp,0.08,0.08);
    CellGenome fast=het; fast.g[0]=3.0; fast.g[7]=0.0;
    CellGenome slow=het; slow.g[0]=0.4; slow.g[7]=0.0;
    sel.addCell(10,10,fast,1.5e-12,1e4,1);
    sel.addCell(10,10,slow,1.5e-12,1e4,2);
    for(int i=0;i<1500;i++) sel.step(0.03,nullptr);
    int nf=0, ns=0; for(auto& c:sel.cells) if(c.alive){ if(c.lineage==1) nf++; else if(c.lineage==2) ns++; }
    printf("[bio] selection: fast lineage=%d slow lineage=%d total=%zu\n",nf,ns,sel.cells.size());
    ck(nf>ns && nf>2,"selection_fast_grower_dominates","faster uptake lineage wins");
    // starvation + death -> detritus, mass conserved
    EcosystemParams star=ep; star.enableMutation=false; star.maintenanceRateWPerKg=1.0e7; star.oxygenSupplyRate=1e-3;
    Ecosystem2D dead; dead.init(8,8,0,0,1.0,star,0.0,0.05);
    dead.addCell(4,4,het,1e-12,0.0);
    double dm0=dead.totalConservedMassKgM2();
    for(int i=0;i<400;i++) dead.step(0.05,nullptr);
    double dm1=dead.totalConservedMassKgM2();
    printf("[bio] starvation: alive=%d detritus=%.3e conserved drift=%.3e\n",dead.aliveCellCount(),dead.totalDetritusKgM2(),(dm1-dm0)/std::max(dm0,1e-30));
    ck(dead.aliveCellCount()==0,"starvation_kills","no nutrient -> death");
    ck(std::fabs(dm1-dm0)/std::max(dm0,1e-30)<1e-3,"death_mass_conservation","dead biomass -> detritus");
    // diffusion + advection field conservation
    EcosystemParams np=ep; np.enableMutation=false; np.oxygenSupplyRate=0; np.nutrientDecayRate=0;
    Ecosystem2D env; env.init(16,16,0,0,1.0,np,0.0,0.0);
    env.addNutrientBox(4,4,2.0,0.5);
    double n0=env.totalNutrientKgM2();
    PhysicsEngine pe; pe.config.enableExternalGravity=false; pe.config.enableThermo=false; pe.config.enableAtmosphere=false; pe.config.enableBrownian=false;
    int gi=pe.addFluidGrid(16,16,0,0,1.0,9.81);
    FluidGrid2D* fg=pe.fluidGrid(gi);
    std::fill(fg->h.begin(),fg->h.end(),1.0);
    std::fill(fg->qx.begin(),fg->qx.end(),0.4);
    for(int i=0;i<40;i++) env.step(0.05,fg);
    double n1=env.totalNutrientKgM2();
    printf("[bio] env transport: nutrient %.6f -> %.6f drift=%.3e\n",n0,n1,(n1-n0)/n0);
    ck(std::fabs(n1-n0)/n0<1e-9,"field_advection_diffusion_conserves","closed domain nutrient conserved");
    // toxin kill
    EcosystemParams tp=ep; tp.enableMutation=false; tp.enableDeathDecay=true;
    Ecosystem2D tox; tox.init(6,6,0,0,1.0,tp,0.0,0.05);
    tox.addCell(3,3,het,1e-12,0.0);
    std::fill(tox.toxinKgM2.begin(),tox.toxinKgM2.end(),5000.0);
    tox.step(1.0,nullptr);
    ck(tox.aliveCellCount()==0,"toxin_kills","high toxin lethal");
    printf("[bio] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
