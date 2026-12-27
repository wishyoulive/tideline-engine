#include "physics/engine/foliage.h"
#include <cmath>
#include <cstdio>
#include <vector>
using namespace tl::phys::fol;
static int fails = 0, passes = 0;
static void chk(bool c, const char* name, const char* detail=""){
    if(c){ passes++; } else { fails++; }
    printf("[%s] %s %s\n", c ? "PASS" : "FAIL", name, detail);
}
static bool finitePlant(const Plant& p){
    auto fin=[](double v){ return std::isfinite(v); };
    for(const auto& n:p.nodes){
        for(int k=0;k<3;k++) if(!fin(n.worldPos[k])) return false;
        for(int k=0;k<4;k++) if(!fin(n.worldQuat[k])) return false;
    }
    for(const auto& lf:p.leaves) if(!fin(lf.turgor)||!fin(lf.chlorophyll)||!fin(lf.health)) return false;
    for(const auto& c:p.cells) if(!fin(c.turgorPa)||!fin(c.volume)||!fin(c.water)) return false;
    return fin(p.turgor)&&fin(p.biomassKg)&&fin(p.carbonKg)&&fin(p.waterKg)&&fin(p.saltBurn);
}
static void rotY(const double q[4], double x, double y, double z, double out[3]){
    // quaternion rotate vector (q = x,y,z,w)
    double qx=q[0], qy=q[1], qz=q[2], qw=q[3];
    double tx = 2.0*(qy*z - qz*y), ty = 2.0*(qz*x - qx*z), tz = 2.0*(qx*y - qy*x);
    out[0] = x + qw*tx + (qy*tz - qz*ty);
    out[1] = y + qw*ty + (qz*tx - qx*tz);
    out[2] = z + qw*tz + (qx*ty - qy*tx);
}
int main(){
    FoliageWeather env;
    env.airTempC = 23.0; env.humidity = 0.65; env.soilMoisture = 0.65;
    env.sunIntensity = 1.0; env.sunElevationRad = 0.75; env.sunAzimuthRad = 0.4;
    env.windSpeed = 4.0; env.windDirRad = 0.2; env.cloudCover = 0.2;
    for(int si=0; si<4; ++si){
        PlantPlacement pl; pl.species=(Species)si; pl.x=0; pl.y=0; pl.z=0; pl.seed=17+si; pl.yaw=0.3;
        Plant p; bool ok=initPlant(p, pl, env);
        char n[192];
        int xylem=0, pal=0, root=0, mer=0, bark=0;
        for(const auto& c:p.cells){
            switch(c.type){
                case CellType::Xylem: xylem++; break;
                case CellType::Palisade: pal++; break;
                case CellType::Root: case CellType::RootHair: root++; break;
                case CellType::Meristem: mer++; break;
                case CellType::Bark: bark++; break;
                default: break;
            }
        }
        snprintf(n,sizeof(n),"species%d nodes=%zu leaves=%zu cells=%zu xylem=%d palisade=%d root=%d mer=%d bark=%d h=%.2f",
                 si,p.nodes.size(),p.leaves.size(),p.cells.size(),xylem,pal,root,mer,bark,p.height);
        chk(ok && p.cells.size()>30 && xylem>5 && pal>5 && root>3 && p.leaves.size()>5, "cellular_tissue_build", n);
        chk(finitePlant(p), "init_finite", n);
        chk(p.meristemDivisions>5, "meristem_divisions", n);
        int nflower=0, nseed=0, nnut=0, ncone=0;
        for(const auto& lf:p.leaves){
            if(lf.shape==LeafShape::FlowerCluster) nflower++;
            else if(lf.shape==LeafShape::SeedHead) nseed++;
            else if(lf.shape==LeafShape::CoconutCluster) nnut++;
            else if(lf.shape==LeafShape::PineCone) ncone++;
        }
        char d[160]; snprintf(d,sizeof(d),"si=%d flower=%d seedhead=%d coconut=%d cone=%d", si, nflower, nseed, nnut, ncone);
        bool reproOk = (si==0 ? nseed>0 : (si==1 ? nflower>0 : (si==2 ? nnut>0 : ncone>0)));
        chk(reproOk, "reproductive_tissue_built", d);
        double expected = speciesDefaultHeight((Species)si);
        chk(p.height > expected*0.35 && p.height < expected*2.2, "species_height_range", n);
        Plant p2; initPlant(p2, pl, env);
        bool same = p2.nodes.size()==p.nodes.size() && p2.leaves.size()==p.leaves.size() && p2.cells.size()==p.cells.size();
        chk(same, "deterministic_growth", "");
    }
    auto fresh=[&](Species sp){ PlantPlacement pl; pl.species=sp; pl.seed=99; pl.y=0.6; Plant p; initPlant(p, pl, env); return p; };
    {
        Plant wet = fresh(Species::BeachShrub); Plant dry = fresh(Species::BeachShrub);
        FoliageWeather ew = env; ew.soilMoisture = 0.85; ew.humidity = 0.75; ew.rainRate = 0.008;
        FoliageWeather ed = env; ed.soilMoisture = 0.10; ed.humidity = 0.20; ed.rainRate = 0.0; ed.windSpeed = 6.0;
        for(int i=0;i<300;i++){ stepPlant(dry, 120.0, ed); stepPlant(wet, 120.0, ew); }
        double dryT = dry.turgor, wetT = wet.turgor;
        double dryDroop = dry.leaves.empty()?1:dry.leaves[0].droop;
        double wetDroop = wet.leaves.empty()?0:wet.leaves[0].droop;
        double dryW = dry.waterKg, wetW = wet.waterKg;
        char d[300]; snprintf(d,sizeof(d),"dry turgor=%.3f droop=%.2f water=%.4f/%.4f tr=%.4f | wet turgor=%.3f droop=%.2f water=%.4f/%.4f tr=%.4f", dryT, dryDroop, dryW, dry.waterCapKg, dry.transpiredKg, wetT, wetDroop, wetW, wet.waterCapKg, wet.transpiredKg);
        chk(dryT < wetT - 0.12, "drought_lowers_turgor", d);
        chk(dryDroop > wetDroop + 0.05, "drought_droop_wilt", d);
        chk(dryW < wetW, "water_budget_drought", d);
        double wetBefore = wet.leaves.empty()?0:wet.leaves[0].wetness;
        FoliageWeather er = env; er.rainRate = 0.02; er.soilMoisture = 0.9; er.humidity=0.9;
        for(int i=0;i<180;i++) stepPlant(wet, 30.0, er);
        double wetAfter = wet.leaves.empty()?0:wet.leaves[0].wetness;
        char d2[160]; snprintf(d2,sizeof(d2),"wetness=%.3f turgor=%.3f", wetAfter, wet.turgor);
        chk(wetAfter > wetBefore + 0.05, "rain_wets_leaves", d2);
        chk(wet.turgor > 0.65, "rain_rehydrates", d2);
    }
    {
        Plant sun = fresh(Species::DuneGrass), dark = fresh(Species::DuneGrass);
        FoliageWeather es = env; FoliageWeather ed = env; ed.sunIntensity = 0.0; ed.sunElevationRad = -0.05; ed.cloudCover = 1.0;
        double c0s = sun.carbonFixedKg, c0d = dark.carbonFixedKg;
        for(int i=0;i<120;i++){ stepPlant(sun, 30.0, es); stepPlant(dark, 30.0, ed); }
        char d[192]; snprintf(d,sizeof(d),"sun fixed=%.3g dark fixed=%.3g", sun.carbonFixedKg - c0s, dark.carbonFixedKg - c0d);
        chk(sun.carbonFixedKg - c0s > dark.carbonFixedKg - c0d + 1e-9, "photosynthesis_light_positive", d);
        double senSun=0, senDark=0;
        for(const auto& l:sun.leaves) senSun+=l.senescence;
        for(const auto& l:dark.leaves) senDark+=l.senescence;
        chk(senDark > senSun, "darkness_senescence", d);
    }
    {
        env.sunElevationRad = 1.0; env.sunAzimuthRad = 1.6; env.windSpeed = 0.2; env.rainRate = 0.0;
        Plant p = fresh(Species::BeachShrub);
        double sx = sin(env.sunAzimuthRad)*cos(env.sunElevationRad), sy = sin(env.sunElevationRad), sz = cos(env.sunAzimuthRad)*cos(env.sunElevationRad);
        double sl = sqrt(sx*sx+sy*sy+sz*sz); sx/=sl; sy/=sl; sz/=sl;
        auto avgDot=[&](){
            double s=0; int n=0;
            for(const auto& lf : p.leaves){
                if(!lf.alive || lf.abscised) continue;
                const auto& nd = p.nodes[(size_t)lf.node];
                double v[3]; rotY(nd.worldQuat, 0,0,1, v);
                s += std::fabs(v[0]*sx + v[1]*sy + v[2]*sz); n++;
            }
            return n ? s/n : 0.0;
        };
        double d0 = avgDot();
        FoliageWeather ep = env;
        for(int i=0;i<400;i++) stepPlant(p, 60.0, ep);
        computeTransforms(p);
        double d1 = avgDot();
        char d[128]; snprintf(d,sizeof(d),"mean|ndl| before=%.3f after=%.3f", d0, d1);
        chk(d1 >= d0 - 0.01, "phototropism_tracks_sun", d);
    }
    {
        Plant p = fresh(Species::CoconutPalm);
        FoliageWeather calm = env; calm.windSpeed = 0.3;
        for(int i=0;i<120;i++) stepPlant(p, 0.05, calm);
        double maxCalm=0; for(const auto& n:p.nodes) if(n.kind==NodeKind::Stem) maxCalm=std::max(maxCalm, std::hypot(n.bendX,n.bendZ));
        FoliageWeather storm = env; storm.windSpeed = 28.0; storm.windDirRad = 1.2; storm.rainRate=0.01;
        double maxStorm=0; bool broke=false;
        for(int i=0;i<160;i++){
            stepPlant(p, 0.05, storm);
            for(const auto& n:p.nodes){
                if(n.kind==NodeKind::Stem||n.kind==NodeKind::Branch) maxStorm=std::max(maxStorm,std::hypot(n.bendX,n.bendZ));
                if(n.broken) broke=true;
            }
        }
        char d[192]; snprintf(d,sizeof(d),"calmBend=%.3f stormBend=%.3f palmBroke=%d stress=%.2f", maxCalm, maxStorm, (int)broke, p.windStress);
        chk(maxStorm > maxCalm + 0.05, "wind_bends_branches", d);
        Plant pine = fresh(Species::CoastalPine);
        FoliageWeather hurricane = env; hurricane.windSpeed = 44.0; hurricane.windDirRad = 1.2; hurricane.rainRate = 0.01;
        bool pineBroke = false;
        for(int i=0;i<160;i++){
            stepPlant(pine, 0.05, hurricane);
            for(const auto& n:pine.nodes) if(n.broken) pineBroke = true;
        }
        char d2[128]; snprintf(d2,sizeof(d2),"pineBroke=%d windStress=%.2f", (int)pineBroke, pine.windStress);
        chk(pineBroke, "storm_breaks_wood", d2);
        for(int i=0;i<300;i++) stepPlant(p, 0.05, calm);
        double maxAfter=0; for(const auto& n:p.nodes) if(n.kind==NodeKind::Stem) maxAfter=std::max(maxAfter, std::hypot(n.bendX,n.bendZ));
        chk(maxAfter < maxStorm, "wind_spring_returns", d);
    }
    {
        Plant palm = fresh(Species::CoconutPalm);
        double chl0=0; for(const auto& l:palm.leaves) chl0+=l.chlorophyll; chl0/=std::max<size_t>(1,palm.leaves.size());
        FoliageWeather es = env; es.saltSpray = 1.0; es.windSpeed = 12.0; es.rainRate = 0.0; es.humidity = 0.4;
        for(int i=0;i<240;i++) stepPlant(palm, 60.0, es);
        double chl1=0; for(const auto& l:palm.leaves) chl1+=l.chlorophyll; chl1/=std::max<size_t>(1,palm.leaves.size());
        char d[160]; snprintf(d,sizeof(d),"saltBurn=%.3f chl %.3f -> %.3f", palm.saltBurn, chl0, chl1);
        chk(palm.saltBurn > 0.05, "salt_spray_accumulates", d);
        chk(chl1 < chl0, "salt_chlorosis", d);
        Plant cold = fresh(Species::CoconutPalm);
        FoliageWeather ef = env; ef.airTempC = -2.0; ef.sunIntensity = 0.2;
        for(int i=0;i<120;i++) stepPlant(cold, 60.0, ef);
        char d2[128]; snprintf(d2,sizeof(d2),"cold stress=%.3f health=%.3f", cold.temperatureStress, cold.health);
        chk(cold.temperatureStress > 0.3, "frost_stress", d2);
    }
    // 7) local coastal-solver tile coupling: wetness -> root-zone soil, dz -> burial stress,
    // local salt multiplier -> salt burn.
    {
        Plant wetL = fresh(Species::DuneGrass), dryL = fresh(Species::DuneGrass);
        FoliageWeather e = env; e.soilMoisture = 0.55; e.rainRate = 0.0; e.humidity = 0.35; e.windSpeed = 5.0;
        FoliageLocalEnv lw; lw.soilMoisture = 0.95; lw.saltMul = 0.5;
        FoliageLocalEnv ld; ld.soilMoisture = 0.05; ld.saltMul = 0.5;
        for(int i=0;i<200;i++){ stepPlant(wetL, 120.0, e, 1.0, &lw); stepPlant(dryL, 120.0, e, 1.0, &ld); }
        char d[160]; snprintf(d,sizeof(d),"solverWet turgor=%.3f vs solverDry turgor=%.3f", wetL.turgor, dryL.turgor);
        chk(dryL.turgor < wetL.turgor - 0.10, "local_solver_wetness_turgor", d);
        Plant bury = fresh(Species::DuneGrass), ctrl = fresh(Species::DuneGrass);
        FoliageLocalEnv lb; lb.soilMoisture = 0.55; lb.burialDelta = 0.75; lb.saltMul = 1.0;
        FoliageLocalEnv lc; lc.soilMoisture = 0.55; lc.burialDelta = 0.0; lc.saltMul = 1.0;
        for(int i=0;i<300;i++){ stepPlant(bury, 120.0, e, 1.0, &lb); stepPlant(ctrl, 120.0, e, 1.0, &lc); }
        double sb=0, sc=0;
        for(const auto& l:bury.leaves) sb += l.senescence;
        for(const auto& l:ctrl.leaves) sc += l.senescence;
        char d3[160]; snprintf(d3,sizeof(d3),"burial sen=%.2f vs control=%.2f depth=%.2f", sb, sc, bury.burialDepth);
        chk(sb > sc + 0.05, "solver_burial_stress_senescence", d3);
    }
    {
        std::vector<PlantPlacement> pls;
        for(int i=0;i<6;i++){ PlantPlacement p; p.species=(Species)(i%4); p.x=i*1.5; p.z=-i; p.y=0.2; p.seed=100+i; pls.push_back(p); }
        FoliageSystem sys; sys.initialize(pls, env);
        uint32_t cells=sys.totalCells(), leaves=sys.totalLeaves(), nodes=sys.totalNodes();
        char d[160]; snprintf(d,sizeof(d),"plants=%zu cells=%u leaves=%u nodes=%u snapNodes=%zu", sys.plants.size(),cells,leaves,nodes,sys.snapshot.nodes.size());
        chk(sys.plants.size()==6 && cells>200 && leaves>40 && sys.snapshot.nodes.size()==nodes, "system_initialize_snapshot", d);
        for(int i=0;i<20;i++) sys.step(0.05, env, 1.0);
        bool fin = !sys.snapshot.nodes.empty() && std::isfinite(sys.snapshot.nodes[0].pos[0]);
        chk(fin && sys.snapshot.plants.size()==6, "system_step_finite", d);
        Plant g = fresh(Species::DuneGrass);
        FoliageWeather severe = env; severe.soilMoisture = 0.02; severe.humidity = 0.05; severe.rainRate = 0.0; severe.windSpeed = 8.0; severe.airTempC = 40.0; severe.saltSpray = 0.5;
        for(int i=0;i<500;i++) stepPlant(g, 120.0, severe);
        int alive=0; for(const auto& l:g.leaves) if(l.alive && !l.abscised) alive++;
        char d2[160]; snprintf(d2,sizeof(d2),"alive leaves=%d/%zu turgor=%.2f sen=%.2f dead=%d", alive, g.leaves.size(), g.turgor, g.leaves.empty()?1:g.leaves[0].senescence, (int)g.dead);
        chk((size_t)alive < g.leaves.size() || g.dead, "severe_drought_abscission_or_death", d2);
        chk(finitePlant(g), "stressed_finite", "");
    }
    // 8) harvesting: flower/coconut detach becomes free rigid ballistic debris with ground contact
    {
        auto groundZero = +[](void*, double, double) -> double { return 0.0; };
        std::vector<PlantPlacement> pls;
        PlantPlacement sh; sh.species = Species::BeachShrub; sh.x = 0.0; sh.y = 0.0; sh.z = 0.0; sh.seed = 4242; pls.push_back(sh);
        PlantPlacement pa; pa.species = Species::CoconutPalm; pa.x = 6.0; pa.y = 0.0; pa.z = 0.0; pa.seed = 5151; pls.push_back(pa);
        FoliageSystem sys; sys.initialize(pls, env);
        int shape = sys.harvestNearest(0.0, 0.0, 0.0, 0.0);
        if(shape < 0) shape = sys.harvestNearest(6.0, 0.0, 0.0, 0.0);
        char d[192]; snprintf(d,sizeof(d),"shape=%d detached=%zu", shape, sys.detached.size());
        chk(shape >= 4 && shape <= 7 && sys.detached.size() == 1, "harvest_detaches_reproductive_part", d);
        if(!sys.detached.empty()){
            double y0 = sys.detached[0].pos[1];
            FoliageWeather eg = env; eg.groundAt = groundZero; eg.groundUser = nullptr;
            for(int i=0;i<240;i++) sys.stepDetached(0.05, eg);
            auto& dp = sys.detached[0];
            char d2[192]; snprintf(d2,sizeof(d2),"y %.3f -> %.3f rest=%d vel=(%.2f,%.2f,%.2f)", y0, dp.pos[1], (int)dp.resting, dp.vel[0], dp.vel[1], dp.vel[2]);
            chk(dp.pos[1] < y0 + 1.0 && std::isfinite(dp.pos[1]) && dp.pos[1] >= dp.radius * 0.8, "detached_falls_and_lands", d2);
            chk(dp.resting || (std::fabs(dp.vel[1]) < 0.5 && std::fabs(dp.vel[0]) < 0.5), "detached_settles_rigid_body", d2);
            chk(sys.snapshot.nodes.size() == sys.totalNodes(), "detached_kept_in_snapshot", d2);
        }
    }
    printf("FOLIAGE TEST: %d PASS, %d FAIL\n", passes, fails);
    return fails ? 1 : 0;
}
