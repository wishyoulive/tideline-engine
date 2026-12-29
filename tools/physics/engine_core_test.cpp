#include "physics/engine/physics_engine.h"
#include <cstdio>
#include <cmath>
#include <vector>
#include <chrono>
using namespace tl::phys;
static int fails=0;
static void ck(bool ok,const char* name,const char* d){ printf("[%s] %s | %s\n", ok?"PASS":"FAIL", name, d); if(!ok) fails++; }
int main(){
    PhysicsConfig cfg;
    cfg.fixedDt=1.0/120.0; cfg.maxSubsteps=240; cfg.maxFrameDt=2.0; cfg.enableDrag=false; cfg.enableBuoyancy=false;
    PhysicsEngine eng(cfg);
    int iSi=elementIndexBySymbol("Si"), iO=elementIndexBySymbol("O"), iH=elementIndexBySymbol("H");
    int ec; const ElementRec* els=elementTable(ec);
    double wO=2*els[iO].molarMassKg/(els[iSi].molarMassKg+2*els[iO].molarMassKg);
    int sand=eng.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
    int water=eng.addMaterial("water",{{iH,0.1119},{iO,0.8881}},1000,0.0,0.072);
    int rock=eng.addMaterial("rock",{{iSi,0.7},{iO,0.3}},2700,0.02);
    eng.addGravitySource("Earth",0,-6.371e6,0,Constants::earthMass);
    uint64_t g=eng.spawnSphere(sand,0,1,0,0.000125);
    const Entity* ge=eng.findBody(g);
    ck(ge && ge->massKg>1.3e-8 && ge->massKg<1.5e-8, "spawn_material_derives_mass", "~1.41e-8 kg grain (bulk density incl porosity)");
    eng.step(1.0);
    const Entity* gf=eng.findBody(g);
    double y=gf?gf->pos[1]:999, vy=gf?gf->vel[1]:0;
    printf("[eng] after 1s fall: y=%.4f vy=%.3f (expected y~-3.9 vy~-9.8)\n",y,vy);
    ck(y < -3.0 && y > -5.0, "free_fall_position", "~ -3.9 m");
    ck(vy < -9.0 && vy > -10.5, "free_fall_velocity", "~ -9.8 m/s");
    ck(eng.stats().tick==120, "fixed_step_accumulator", "1s @120Hz = 120 ticks");
    ck(std::fabs(eng.interpolationAlpha())<1e-9, "interpolation_alpha", "0 after exact steps");

    // two grains cohesion vs gravity comparison
    PhysicsConfig c2; c2.enableExternalGravity=false; c2.enableMutualGravity=true; c2.enableDrag=false; c2.enableBuoyancy=false;
    PhysicsEngine e2(c2);
    int s2=e2.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
    double r=0.000125;
    uint64_t a=e2.spawnSphere(s2,0,0,0,r);
    uint64_t b=e2.spawnSphere(s2,2*r+1e-9,0,0,r);
    (void)a;(void)b;
    e2.stepOnce(1.0/120.0);
    double mag; ForceType dom=e2.accumulators()[0].dominant(&mag);
    printf("[eng] grain pair: disp=%.3e grav=%.3e dom=%d mag=%.3e\n", e2.accumulators()[0].magnitudeOf(e2.accumulators()[0].dispersion), e2.accumulators()[0].magnitudeOf(e2.accumulators()[0].gravity), (int)dom, mag);
    ck(dom==ForceType::Dispersion, "dominant_force_cohesion", "vdW dominates mutual gravity");
    ck(e2.accumulators()[0].magnitudeOf(e2.accumulators()[0].dispersion)>1e-8, "cohesion_force_present", ">0");

    // wind drag
    PhysicsConfig c3; c3.enableExternalGravity=false; c3.enableMutualGravity=false; c3.enableShortRange=false; c3.enableBuoyancy=false;
    c3.windVelocity[0]=10.0; c3.fluidDensityKgM3=1.225;
    PhysicsEngine e3(c3); int s3=e3.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
    uint64_t w=e3.spawnSphere(s3,0,0,0,0.002);
    e3.stepOnce(1.0/60.0);
    const Entity* we=e3.findBody(w);
    ck(we && we->vel[0]>0.0, "wind_accelerates_body", "vx>0");
    ck(e3.accumulators()[0].dominant()==ForceType::Drag, "wind_force_dominant", "fluid drag term");
    printf("[eng] wind: vx=%.4f accel=%.3e\n", we?we->vel[0]:0, e3.accumulators()[0].magnitudeOf(e3.accumulators()[0].fluidDrag));

    // determinism
    auto run=[&](){ PhysicsEngine x(c2); int sm=x.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35); x.spawnSphere(sm,0,0,0,r); x.spawnSphere(sm,2*r+1e-9,0,0,r); x.step(0.1); auto s=x.snapshot(); return std::vector<double>{s[0].pos[0],s[0].pos[1],s[0].pos[2],s[1].pos[0],s[1].pos[1],s[1].pos[2]}; };
    auto r1=run(), r2=run();
    bool same=r1.size()==r2.size(); for(size_t i=0;i<r1.size();i++) if(r1[i]!=r2[i]) same=false;
    ck(same,"deterministic_step","bit-identical snapshots");

    // scalar field diffusion conserves total (Neumann)
    PhysicsEngine e4;
    int fi=e4.addField("temperature",16,16,0,0,1.0,300.0);
    ScalarField2D* f=e4.field("temperature");
    f->values[8*16+8]=2000.0;
    double sum0=0; for(double v:f->values) sum0+=v;
    e4.stepFieldDiffusion(*f,0.01,1.0e-3);
    double sum1=0; for(double v:f->values) sum1+=v;
    ck(std::fabs(sum1-sum0)<1e-6 && f->sample(8,8)<2000.0, "field_diffusion_conservative", "total conserved, spreads");

    // A horizontal interface through the centre displaces half a sphere.
    PhysicsConfig cfgWater;
    cfgWater.enableBrownian = false;
    cfgWater.fluidDensityKgM3 = 0;
    PhysicsEngine wet(cfgWater);
    int stone = wet.addMaterial("stone",{{iSi,1-wO},{iO,wO}},2000,0);
    wet.addGravitySource("Earth",0,-6.371e6,0,Constants::earthMass);
    wet.addFluidGrid(8,8,-4,-4,1);
    auto* lake = wet.fluidGrid();
    for(double& h : lake->h) h=1;
    auto id = wet.spawnSphere(stone,0,1,0,0.1);
    wet.stepOnce(1e-4);
    auto buoyancyRatio = [&](){
        const auto& f=wet.accumulators()[0];
        return -f.buoyancy[1]/f.gravity[1];
    };
    ck(std::abs(buoyancyRatio()-0.25)<1e-7,"partial_immersion","half volume at half density");
    for(double& h : lake->h) h=0;
    wet.setBodyPosition(id,0,0,0);
    wet.stepOnce(1e-4);
    ck(buoyancyRatio()==0,"dry_grid","no buoyancy under dry ground");
    wet.resetClock();
    wet.step(-1);
    ck(wet.stats().tick==0 && wet.stats().simTime==0 && wet.interpolationAlpha()==0,
       "clock_reset","no stale statistics or motion");
    // 100 grains real-time step benchmark
    PhysicsEngine e5(cfg);
    int s5=e5.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
    e5.addGravitySource("Earth",0,-6.371e6,0,Constants::earthMass);
    for(int i=0;i<100;i++) e5.spawnSphere(s5,(i%10)*0.001,0.01+i*0.001,(i/10)*0.001,r);
    auto t0=std::chrono::high_resolution_clock::now();
    e5.step(0.1);
    double ms=std::chrono::duration<double,std::milli>(std::chrono::high_resolution_clock::now()-t0).count();
    printf("[eng] 100 grains, 12 substeps: %.2f ms (%.2f ms/substep)\n",ms,ms/12.0);
    ck(ms < 2000.0, "realtime_small_n", "<2s for 100 grains x12 steps");
    auto snap=e5.snapshot();
    ck(snap.size()==100 && snap[0].massKg>0, "snapshot_export", "100 bodies");
    printf("[eng] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
