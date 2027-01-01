#include "physics/engine/coastal.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }

// Sources and rise must evolve gas and count together, even when only
// part of a parcel fits. Disable the genuine sinks to audit the budget.
static void capacity(const PhysicsConfig& cfg) {
    PhysicsEngine e(cfg);
    int id=e.addFluidGrid(1,1,0,0,0.5,9.81);
    auto& g=*e.fluidGrid(id);
    g.h[0]=0.1;
    g.foamKThick=g.foamKRaft=g.foamKEp=0;
    g.foamSources=false;
    g.foamFTMax=0.003;
    g.foamGBMax=0.0002;
    const double vs=4.18879020478639*std::pow(g.foamAInjSurf,3);
    const double vb=4.18879020478639*std::pow(g.foamAInjSub,3);
    double dx[]={0.6},dz[]={-0.8};
    auto close=[](double x,double y){ return std::abs(x-y)<1e-11*std::max(1e-5,std::abs(y)); };
    g.injectFoam(0,0,0.002,0);
    g.foamAge[0]=3;
    for (int i=0;i<50;++i) g.injectFoam(0,0,0.006,0.5);
    ck(close(g.Ft[0],g.foamFTMax) && close(g.Gb[0],g.foamGBMax)
       && close(g.Ns[0]*vs,g.Ft[0]) && close(g.Nb[0]*vb,g.Gb[0])
       && close(g.foamAge[0],2),"repeated_injection","only the accepted parcel changes count and age");
    const double total=g.foamAirVolumeM3(), count=g.Ns[0]+g.Nb[0];
    for(int i=0;i<100;++i) g.stepFoam(.01,dx,dz);
    ck(close(g.foamAirVolumeM3(),total) && close(g.Ns[0]+g.Nb[0],count)
       && close(g.Gb[0],g.foamGBMax) && close(g.foamAge[0],3)
       && close(dx[0],.6) && close(dz[0],-.8),"blocked_rise","submerged gas stays below a full layer");
    g.foamFTMax+=1e-8;
    g.stepFoam(.01,dx,dz);
    ck(close(g.Ft[0],g.foamFTMax) && close(g.foamAirVolumeM3(),total)
       && close(g.Ns[0]+g.Nb[0],count) && close(g.Nb[0]*vb,g.Gb[0])
       && close(dx[0],.6*.003/g.Ft[0]),"partial_rise","both moments and labels follow the admitted fraction");
    g.Ft[0]=g.Gb[0]=g.Ns[0]=g.Nb[0]=0;
    g.foamNSMax=1e6;
    g.injectFoam(0,0,.002,.5);
    ck(close(g.Ft[0],vs*g.foamNSMax) && close(g.Gb[0],vb*g.foamNSMax)
       && close(g.Ns[0],g.foamNSMax) && close(g.Nb[0],g.foamNSMax),
       "count_capacity","number headroom also limits gas");
    g.foamSources=true;
    g.foamCBrk=1.1;
    g.qx[0]=.25;
    dx[0]=.6; dz[0]=-.8;
    for(int i=0;i<30;++i) g.stepFoam(.01,dx,dz);
    ck(close(g.Ft[0],vs*g.foamNSMax) && close(g.Gb[0],vb*g.foamNSMax)
       && close(dx[0],.6) && close(dz[0],-.8) && close(g.foamAge[0],.3),
       "repeated_breaking","rejected new gas leaves material labels intact");
    g.foamSources=false;
    g.qx[0]=0;
    g.foamFTMax=0;
    g.foamGBMax=0;
    g.stepFoam(.01);
    ck(g.Gb[0]==0 && g.Nb[0]==0 && g.Ft[0]==0 && g.Ns[0]==0,
       "zero_capacity","lowering caps vents contents and count in proportion");
}

static void rewet() {
    CoastalSim c;
    auto& p=c.params;
    p.windSpeed=p.friction=p.foamGen=p.infiltration=p.evaporation=p.drainage=0;
    p.foamKThick0=p.foamKRaft=p.foamKEp=0;
    p.foamStrand=1;
    p.foamInitFt=p.foamFTMax;
    p.foamInitFr=p.foamFRMax;
    p.foamInitAge=2;
    c.init(8,8,0,0,.5,9.81,std::vector<double>(64,-.25),std::vector<CoastalMaterial>(64),0);
    c.setInitialState(0,0,.2);
    std::fill(c.stranded.begin(),c.stranded.end(),.06);
    auto& g=*c.grid;
    const int k=g.idx(4,4);
    const double start=g.Ns[k];
    c.step(.02,.02);
    ck(c.stranded[k]==.06 && g.Ns[k]==start && std::abs(g.foamAge[k]-2.02)<1e-10,
       "blocked_rewetting","full surface leaves bed inventory unchanged");
    const double total=g.Ft[k]+g.Fr[k]+p.foamStrandScale*c.stranded[k];
    p.foamFRMax+=1e-6;
    c.step(.02,.04);
    const double spent=(.06-c.stranded[k])*p.foamStrandScale;
    ck(std::abs(spent-1e-6)<1e-12 && g.Ns[k]>start
       && std::abs(total-g.Ft[k]-g.Fr[k]-p.foamStrandScale*c.stranded[k])<1e-12,
       "partial_rewetting","only gas accepted by the raft leaves the bed");
}

int main(){
    PhysicsConfig cfg; cfg.enableExternalGravity=false; cfg.enableMutualGravity=false; cfg.enableShortRange=false; cfg.enableDrag=false; cfg.enableBuoyancy=false; cfg.windVelocity[0]=0;
    PhysicsEngine e(cfg);
    int gi=e.addFluidGrid(16,8,0,0,0.5,9.81);
    FluidGrid2D* g=e.fluidGrid(gi);
    std::fill(g->h.begin(), g->h.end(), 0.5);
    // 1) breaking-wave entrainment produces bounded foam with positive radii
    for(double& q : g->qx) q = g->h[0] * 1.6 * std::sqrt(9.81 * 0.5);
    g->foamSources=true;
    for(int s=0;s<60;s++) g->stepFoam(0.02);
    double air1=g->foamAirVolumeM3();
    double rs=g->foamMeanRadiusSurface(), rb=g->foamMeanRadiusSubmerged();
    printf("[foam] entrainment: air=%.3e m3  a_s=%.3e m a_b=%.3e m\n",air1,rs,rb);
    ck(air1>0.0,"breaking_entrains_foam","foam air volume > 0");
    ck(rs>1e-4 && rs<4e-3,"surface_radius_range","0.1..4 mm");
    ck(g->foamAirVolumeM3() <= (g->foamFTMax+g->foamFRMax+g->foamGBMax)*g->nx*g->ny*g->area()+1e-12,"foam_bounded","below caps");
    // 2) decay after sources removed
    g->foamSources=false;
    double air0=g->foamAirVolumeM3();
    for(int s=0;s<120;s++) g->stepFoam(0.02);
    double air2=g->foamAirVolumeM3();
    printf("[foam] decay: air(t0)=%.3e -> air(t+2.4s)=%.3e\n",air0,air2);
    ck(air2<air0 && air2>0.0,"foam_decays","air volume decreases");
    // 3) buoyant rise transfers Gb -> Ft and bubbles dissolve
    PhysicsEngine e2(cfg);
    int gi2=e2.addFluidGrid(8,8,0,0,0.5,9.81);
    FluidGrid2D* g2=e2.fluidGrid(gi2);
    std::fill(g2->h.begin(), g2->h.end(), 1.0);
    g2->foamSources=false;
    g2->injectFoam(4,4,0.0002,1.0); // all submerged bubbles
    double gb0=g2->Gb[4*8+4], ft0=g2->Ft[4*8+4];
    double airStart=g2->foamAirVolumeM3();
    for(int s=0;s<50;s++) g2->stepFoam(0.02);
    double gb1=g2->Gb[4*8+4], ft1=g2->Ft[4*8+4];
    printf("[foam] rise: Gb %.3e -> %.3e  Ft %.3e -> %.3e\n",gb0,gb1,ft0,ft1);
    ck(ft1>ft0,"bubbles_buoy_rise_to_surface","Ft increases from Gb");
    ck(gb1<gb0,"gb_decreases","submerged air drops");
    // 4) pure advection conservation with all sinks disabled
    PhysicsEngine e3(cfg);
    int gi3=e3.addFluidGrid(20,4,0,0,0.5,9.81);
    FluidGrid2D* g3=e3.fluidGrid(gi3);
    std::fill(g3->h.begin(), g3->h.end(), 1.0);
    std::fill(g3->qx.begin(), g3->qx.end(), 0.4);
    g3->foamSources=false; g3->foamKThick=0; g3->foamKRaft=0; g3->foamKEp=0; g3->foamRaftYield=0;
    g3->injectFoam(5,2,0.001,0.0);
    double fv0=g3->foamAirVolumeM3();
    for(int s=0;s<20;s++) g3->stepFoam(0.02);
    double fv1=g3->foamAirVolumeM3();
    printf("[foam] advection conservation: %.6e -> %.6e drift=%.3e\n",fv0,fv1,(fv1-fv0)/fv0);
    ck(std::fabs(fv1-fv0)/fv0 < 1e-9,"foam_advection_conservative","closed domain volume conserved");
    capacity(cfg);
    rewet();
    printf("[foam] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
