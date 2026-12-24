#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
int main(){
    int iSi=elementIndexBySymbol("Si"), iO=elementIndexBySymbol("O");
    int ec; const ElementRec* els=elementTable(ec);
    double wO=2*els[iO].molarMassKg/(els[iSi].molarMassKg+2*els[iO].molarMassKg);
    // lake at rest
    {
        PhysicsConfig cfg; cfg.enableDrag=false; cfg.enableBuoyancy=false; cfg.enableMutualGravity=false; cfg.enableShortRange=false; cfg.enableExternalGravity=false; cfg.windVelocity[0]=0;
        PhysicsEngine e(cfg);
        int gi=e.addFluidGrid(24,24,0,0,1.0,9.81);
        FluidGrid2D* g=e.fluidGrid(gi);
        std::fill(g->h.begin(), g->h.end(), 1.0);
        double v0=g->volume();
        e.step(1.0);
        double v1=g->volume(), maxq=0, maxdh=0;
        for(size_t i=0;i<g->h.size();i++){ maxq=std::max(maxq,std::max(std::fabs(g->qx[i]),std::fabs(g->qy[i]))); maxdh=std::max(maxdh,std::fabs(g->h[i]-1.0)); }
        printf("[fluid] lake rest: vol0=%.6f vol1=%.6f maxq=%.3e maxdh=%.3e\n",v0,v1,maxq,maxdh);
        ck(std::fabs(v1-v0)/v0<1e-10,"lake_volume","conserved");
        ck(maxq<1e-9 && maxdh<1e-10,"lake_at_rest","no spurious currents");
    }
    // dam break
    {
        PhysicsConfig cfg; cfg.enableDrag=false; cfg.enableBuoyancy=false; cfg.enableMutualGravity=false; cfg.enableShortRange=false; cfg.enableExternalGravity=false; cfg.windVelocity[0]=0;
        PhysicsEngine e(cfg);
        int gi=e.addFluidGrid(40,10,0,0,0.25,9.81);
        FluidGrid2D* g=e.fluidGrid(gi);
        for(int j=0;j<g->ny;j++) for(int i=0;i<g->nx;i++) g->h[(size_t)j*g->nx+i]=(i<20)?1.0:0.0;
        double v0=g->volume();
        e.step(1.0);
        double v1=g->volume();
        double rightMax=0,hmax=0,hmin=1e9;
        for(int j=0;j<g->ny;j++) for(int i=0;i<g->nx;i++){ double d=g->h[(size_t)j*g->nx+i]; hmax=std::max(hmax,d); hmin=std::min(hmin,d); if(i>=20) rightMax=std::max(rightMax,d); }
        printf("[fluid] dam break: vol0=%.8f vol1=%.8f drift=%.3e hmax=%.3f hmin=%.3f rightMax=%.3f\n",v0,v1,(v1-v0)/v0,hmax,hmin,rightMax);
        ck(std::fabs(v1-v0)/v0<1e-6,"dam_volume","conserved <1e-6");
        ck(rightMax>0.05,"dam_spread","water reached right section");
        ck(hmax<=1.25 && hmin>=0.0,"dam_bounded","no blowup");
    }
    // wind stress
    {
        PhysicsConfig cfg; cfg.enableDrag=false; cfg.enableBuoyancy=false; cfg.enableMutualGravity=false; cfg.enableShortRange=false; cfg.enableExternalGravity=false; cfg.windVelocity[0]=8.0;
        PhysicsEngine e(cfg);
        int gi=e.addFluidGrid(32,8,0,0,1.0,9.81);
        FluidGrid2D* g=e.fluidGrid(gi);
        std::fill(g->h.begin(),g->h.end(),0.5);
        e.step(0.5);
        double sumqx=0; for(double q:g->qx) sumqx+=q;
        printf("[fluid] wind stress sum qx=%.4f\n",sumqx);
        ck(sumqx>0.0,"wind_drives_circulation","positive mean momentum");
    }
    // floating body buoyancy coupling
    {
        PhysicsConfig cfg; cfg.enableExternalGravity=true; cfg.enableShortRange=false; cfg.enableMutualGravity=false; cfg.enableDrag=true; cfg.enableBuoyancy=true; cfg.windVelocity[0]=0;
        PhysicsEngine e(cfg);
        e.addGravitySource("Earth",0,-6.371e6,0,Constants::earthMass);
        int gi=e.addFluidGrid(16,16,0,0,0.25,9.81);
        FluidGrid2D* g=e.fluidGrid(gi);
        std::fill(g->h.begin(),g->h.end(),1.0);
        int wood=e.addMaterial("cork",{{iSi,1-wO},{iO,wO}},600,0.0);
        uint64_t b=e.spawnSphere(wood,2.0,0.3,2.0,0.05);
        e.stepOnce(1.0/60.0);
        const Entity* be=e.findBody(b);
        double fb=e.accumulators()[0].magnitudeOf(e.accumulators()[0].buoyancy);
        double fg=e.accumulators()[0].magnitudeOf(e.accumulators()[0].gravity);
        printf("[fluid] floating body: buoyancy=%.3e N gravity=%.3e N vy=%.4f\n",fb,fg,be?be->vel[1]:0);
        ck(fb>fg,"buoyancy_exceeds_weight","cork density 600 < water 1000");
        ck(be && be->vel[1]>0.0,"body_rises","upward velocity in water");
    }
    printf("[fluid] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
