#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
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
    printf("[foam] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
