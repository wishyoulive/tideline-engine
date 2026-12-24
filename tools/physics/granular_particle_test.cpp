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
    auto makeCfg=[](){ PhysicsConfig c; c.enableExternalGravity=false; c.enableMutualGravity=false; c.enableDrag=false; c.enableBuoyancy=false; c.enableShortRange=true; c.enableBrownian=false; c.enableRotation=true; c.fixedDt=1.0/240.0; return c; };
    double r=0.01;
    // contact sign: overlapping grains must separate
    {
        PhysicsConfig c=makeCfg(); c.enableElectrostatics=false; PhysicsEngine e(c);
        int mat=e.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.35);
        uint64_t a=e.spawnSphere(mat,0,0,0,r), b=e.spawnSphere(mat,2*r - 1e-8,0,0,r);
        e.stepOnce(1.0/240.0);
        const Entity* ea=e.findBody(a); const Entity* eb=e.findBody(b);
        printf("[gran] contact: va.x=%.3e vb.x=%.3e\n", ea->vel[0], eb->vel[0]);
        ck(ea->vel[0] < 0.0 && eb->vel[0] > 0.0, "contact_repulsive", "bodies separate");
    }
    // Coulomb friction transfers slip into rotation
    {
        PhysicsConfig c=makeCfg(); c.enableElectrostatics=false; PhysicsEngine e(c);
        int mat=e.addMaterial("sand",{{iSi,1-wO},{iO,wO}},2650,0.20);
        uint64_t a=e.spawnSphere(mat,0,0,0,r), b=e.spawnSphere(mat,2*r - 1e-6,0,0,r);
        Entity* eb=e.findBody(b); eb->vel[1]=1.0; // tangential slip +y
        e.stepOnce(1.0/240.0);
        const Entity* ea=e.findBody(a); eb=e.findBody(b);
        double wb=e.accumulators()[1].torque[2];
        printf("[gran] friction: vb.y=%.4f wa.z=%.4f wb.z=%.4f torqueB.z=%.3e\n", eb->vel[1], ea->angularVel[2], eb->angularVel[2], wb);
        ck(eb->vel[1] < 1.0, "friction_reduces_slip", "vb.y < 1");
        ck(std::fabs(ea->angularVel[2]) + std::fabs(eb->angularVel[2]) > 1e-4, "friction_induces_rotation", "non-zero spin");
        ck(std::fabs(wb) > 0.0, "contact_torque_accumulated", "torque term recorded");
    }
    // impulse at offset -> angular velocity, quaternion normalized
    {
        PhysicsConfig c=makeCfg(); c.enableShortRange=false; c.angularDamping=0.0; PhysicsEngine e(c);
        int mat=e.addMaterial("rock",{{iSi,1-wO},{iO,wO}},2700,0.02);
        uint64_t id=e.spawnSphere(mat,0,0,0,0.1);
        e.applyImpulseAtPoint(id, 0.0, 1.0, 0.0, 0.1, 0.0, 0.0);
        const Entity* b=e.findBody(id);
        double wz0=b->angularVel[2], q0=b->orientation[3];
        for(int i=0;i<20;i++) e.stepOnce(1.0/240.0);
        b=e.findBody(id);
        double qn=std::sqrt(b->orientation[0]*b->orientation[0]+b->orientation[1]*b->orientation[1]+b->orientation[2]*b->orientation[2]+b->orientation[3]*b->orientation[3]);
        printf("[gran] rotation: wz=%.3f qz %.4f->%.4f |q|=%.9f\n", wz0, q0, b->orientation[3], qn);
        ck(std::fabs(wz0) > 0.1, "offset_impulse_spin", "torque impulse gives omega");
        ck(std::fabs(qn-1.0) < 1e-9, "quaternion_normalized", "|q|=1");
        ck(std::fabs(b->orientation[3]-q0) > 1e-5, "orientation_integrated", "body rotates");
    }
    // Brownian fluctuation-dissipation deterministic per seed
    {
        PhysicsConfig c=makeCfg(); c.enableShortRange=false; c.enableDrag=true; c.enableBrownian=true; c.rngSeed=12345;
        PhysicsEngine a(c), b(c);
        int mat=a.addMaterial("dust",{{iSi,1-wO},{iO,wO}},2650,0.0); b.addMaterial("dust",{{iSi,1-wO},{iO,wO}},2650,0.0);
        uint64_t ia=a.spawnSphere(mat,0,0,0,2e-6), ib=b.spawnSphere(mat,0,0,0,2e-6);
        (void)ia;(void)ib;
        a.stepOnce(1.0/240.0); b.stepOnce(1.0/240.0);
        const Entity* ea=a.findBody(ia), *eb=b.findBody(ib);
        double th=a.accumulators()[0].magnitudeOf(a.accumulators()[0].thermal);
        ck(ea->vel[0]==eb->vel[0] && ea->vel[1]==eb->vel[1] && ea->vel[2]==eb->vel[2], "brownian_seeded_determinism", "same seed -> identical");
        ck(th>0.0 && (std::fabs(ea->vel[0])+std::fabs(ea->vel[1])+std::fabs(ea->vel[2]))>0.0, "brownian_force_nonzero", "thermal kicks applied");
        PhysicsConfig c2=c; c2.rngSeed=999; PhysicsEngine d(c2);
        d.addMaterial("dust",{{iSi,1-wO},{iO,wO}},2650,0.0);
        uint64_t id2=d.spawnSphere(0,0,0,0,2e-6); d.stepOnce(1.0/240.0);
        const Entity* ed=d.findBody(id2);
        ck(ed->vel[0]!=ea->vel[0] || ed->vel[1]!=ea->vel[1] || ed->vel[2]!=ea->vel[2], "brownian_seed_changes", "different seed -> different kick");
    }
    printf("[gran] SUMMARY %d FAIL\n",fails);
    return fails?1:0;
}
