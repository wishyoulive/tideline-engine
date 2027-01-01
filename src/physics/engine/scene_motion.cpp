#include "physics/engine/scene_motion.h"
#include "physics/engine/timestep.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {
using namespace rd;

Surface SceneQuery::sample(double x, double z, double ground) const {
    if (surface) return surface(user,x,z);
    Surface s;
    s.bed = ground;
    if (groundAt) {
        const double h = groundAt(groundUser,x,z);
        if (std::isfinite(h)) s.bed = h;
        const double dx = groundAt(groundUser,x-0.05,z) - groundAt(groundUser,x+0.05,z);
        const double dz = groundAt(groundUser,x,z-0.05) - groundAt(groundUser,x,z+0.05);
        if (std::isfinite(dx+dz)) s.normal = normalized({dx,0.1,dz});
    }
    s.depth = std::max(0.0,seaLevel-s.bed);
    return s;
}

namespace {
enum Boundary { Sand, WetSand, Rock, Wood, Person, Count };
// Keep multiple supports engaged while the solver redistributes their
// load. The contact skin spans one 120 Hz gravity step (0.68 mm).
constexpr double supportSkin=0.0008;
Vec3 load(const double v[3]) { return {v[0],v[1],v[2]}; }
void store(double v[3], Vec3 value) { for(int i=0;i<3;++i) v[i] = value[i]; }

// A branch can lose support under one end while still touching the bed
// at the opposite tip. Project the applied load onto each contact patch.
// Static balance requires those directions to span at least a half-turn
// about the load axis (the axis intersects their convex hull).
bool stableOnBed(const RoundBody& p,const SceneQuery& scene,Vec3 wind,
                 std::span<const SupportSphere> supports,Vec3 pos,Quat q) {
    if(p.inWater || !(scene.gravity>0)) return false;
    const Surface s=scene.sample(pos.x,pos.z,p.groundY);
    if(s.depth>0 || s.normal.y<0.98) return false;
    const Vec3 force=wind*(0.5*1.225*1.1*p.dragArea*length(wind))
                       + Vec3{0,-scene.gravity*p.massKg,0};
    const double normal=-dot(force,s.normal);
    const double rolling=s.hard ? 0.024 : (s.wetness>0.55 ? 0.075 : 0.135);
    if(!(normal>0) || length(force+s.normal*normal)>0.8*rolling*normal) return false;
    if(supports.empty()){
        if(std::abs((pos.y-s.bed)*s.normal.y-p.radius)>0.00011) return false;
    } else {
        if(!(force.y<0)) return false;
        Vec3 reference{};
        bool stable=false;
        double low=0,high=0;
        for(const auto& sample:supports){
            Vec3 point=pos+q.rotate(sample.center);
            auto ground=scene.sample(point.x,point.z,p.groundY);
            double gap=(point.y-ground.bed)*ground.normal.y-sample.radius;
            if(gap < -0.00011 || ground.depth>0) return false;
            if(gap<=supportSkin){
                if(ground.normal.y<0.98) return false;
                Vec3 offset=point-ground.normal*sample.radius-pos;
                Vec3 arm=offset-force*(offset.y/force.y);
                double distance=std::hypot(arm.x,arm.z);
                double patch=std::sqrt(2*sample.radius*supportSkin);
                if(distance<=patch) stable=true;
                if(!stable){
                    if(lengthSq(reference)==0) reference=arm;
                    double angle=std::atan2(reference.x*arm.z-reference.z*arm.x,dot(reference,arm));
                    double spread=std::asin(patch/distance);
                    low=std::min(low,angle-spread);
                    high=std::max(high,angle+spread);
                    stable=high-low>=kPi;
                }
            }
            Obstacle hit;
            if(scene.overlap && scene.overlap(scene.user,point,sample.radius,hit)) return false;
        }
        if(!stable) return false;
    }
    Obstacle hit;
    return !supports.empty() || !scene.overlap || !scene.overlap(scene.user,pos,p.radius,hit);
}

bool bedSupported(const RoundBody& p, const SceneQuery& scene, Vec3 wind,
                  std::span<const SupportSphere> supports) {
    if(!p.resting || p.stillTime<0.25 ||
       lengthSq(load(p.vel))!=0 || lengthSq(load(p.angVel))!=0) return false;
    return stableOnBed(p,scene,wind,supports,load(p.pos),
                       {p.quat[3],p.quat[0],p.quat[1],p.quat[2]});
}
}

void SceneMotion::record(Impact event) {
    if (event.speed > 0.45 && event.energy() > strongest.energy()) strongest = event;
}

void SceneMotion::advance(double elapsed, std::span<RoundBody*> objects, const SceneQuery& scene,
                          Vec3 wind, std::span<const BodyGeometry> geometry) {
    strongest = {};
    const int steps = consumeTicks(remainder,elapsed,interval,30,&dropped);
    for (RoundBody* p : objects) { p->waterReaction = {}; p->entryImpulse = 0; }
    if(objects.empty()){
        sleeping=0;
        world.clear();
        return;
    }
    if(!steps) return;
    // Keep the same solver indices while an object is held. Its convex shape
    // is disabled, so moving a hand cannot inject unbounded collision impulses.
    if (world.bodies.empty()) {
        for (int i = 0; i < Count; ++i) {
            auto ground = makeStaticBody(Shape::sphere(0.01), i==Rock ? RIGID_GRANITE :
                                         i==Wood ? RIGID_OAK : RIGID_SAND);
            ground.externalShape = true;
            ground.restitution = i==Rock ? 0.48 : (i==WetSand ? 0.025 : 0.08);
            ground.staticFriction = i==WetSand ? 0.5 : 0.78;
            if(i==Wood){
                ground.restitution=0.35;
                ground.staticFriction=0.59;
            }
            ground.dynamicFriction = ground.staticFriction*0.8;
            world.addBody(ground);
        }
        world.solver.baumgarte = 0; // positional correction must not launch embedded bodies
        world.solver.penetrationSlop = 0.0001;
        world.solver.velocityIterations = 8;
        world.solver.positionIterations = 4;
        world.solver.positionCorrection = 0.85;
        world.solver.restitutionVelocityThreshold = 0.32;
    }
    world.gravity = {0,-scene.gravity,0};
    auto& person = world.bodies[Person];
    person.externalShape = scene.walkerHeight<=0;
    if (!person.externalShape) {
        const double radius = std::min(0.28,scene.walkerHeight*0.45);
        const double half = (scene.walkerHeight+0.10)*0.5;
        person.shape = Shape::capsule(radius,half);
        person.linVel = scene.walkerVelocity;
        person.pos = scene.walkerFeet+Vec3{0,half,0}-person.linVel*(steps*interval);
        person.restitution = 0.05;
    }
    bool invalidate=world.bodies.size()!=Count+objects.size();
    world.bodies.resize(Count+objects.size());
    extended.resize(objects.size());
    surfaces.resize(objects.size());
    awake.clear();
    sleepers.clear();
    maxSleeper=0;
    for (size_t i=0; i<objects.size(); ++i) {
        RoundBody& p = *objects[i];
        auto& b = world.bodies[Count+i];
        const BodyGeometry shape=i<geometry.size() ? geometry[i] : BodyGeometry{};
        const double radius = std::max(p.radius,0.001);
        const bool restored=shape.inertia && b.id<0;
        const bool changed=b.id<0 || p.massKg!=b.mass || radius!=b.shape.radius ||
                           b.materialId!=p.contactMaterial || extended[i]!=bool(shape.inertia);
        extended[i]=bool(shape.inertia);
        const bool moved=lengthSq(b.pos-load(p.pos))>0;
        invalidate |= changed || moved;
        if (changed) {
            b = makeDynamicBody(Shape::sphere(radius), p.contactMaterial, std::max(p.massKg,1e-6));
            b.id = int(Count+i);
            if(p.contactMaterial==RIGID_OAK) b.restitution = 0.42;
        }
        if(shape.inertia) b.setInertiaTensor(*shape.inertia);
        const bool held=p.held || p.stowed;
        const bool asleep=allowSleep && !held && (restored || (!moved && !changed)) &&
                          bedSupported(p,scene,wind,shape.supports);
        b.externalShape=b.isStatic=held || asleep;
        if(asleep){
            sleepers.push_back(i);
            maxSleeper=std::max(maxSleeper,radius);
        } else if(!held) {
            awake.push_back(i);
        }
        b.pos = load(p.pos);
        b.linVel = load(p.vel);
        b.orient = Quat(p.quat[3],p.quat[0],p.quat[1],p.quat[2]).normalized();
        b.setAngularVelocity(load(p.angVel));
    }
    sleeping=sleepers.size();
    // Extended shapes reconstruct the same contacts after a checkpoint.
    // Warm starts remain local to substeps within this advance.
    if(invalidate || awake.empty() || !geometry.empty()) world.clearContactCache();
    if(sleeping && (!awake.empty() || !world.bodies[Person].externalShape)){
        std::sort(sleepers.begin(),sleepers.end(),[&](size_t a,size_t b){
            return world.bodies[Count+a].pos.x<world.bodies[Count+b].pos.x;
        });
    }
    for (int step=0; step<steps; ++step) {
        if(awake.empty() && world.bodies[Person].externalShape){
            ticks+=steps-step;
            break;
        }
        // Bound motion relative to collider thickness even for fast throws.
        double ratio = 1;
        for (const auto& b : world.bodies) if (!b.isStatic)
            ratio = std::max(ratio, length(b.linVel)*interval/(0.45*b.shape.radius));
        const int slices = int(std::ceil(std::min(16.0,ratio)));
        world.solver.dt = interval/slices;
        for (int j=0; j<slices; ++j) {
            auto& kinematic = world.bodies[Person];
            if (!kinematic.externalShape) kinematic.pos += kinematic.linVel*world.solver.dt;
            if(sleeping) wakeContacts(objects);
            if(!awake.empty()) substep(objects,scene,wind,geometry);
        }
        ++ticks;
    }
    for (size_t i=0; i<objects.size(); ++i) {
        RoundBody& p = *objects[i];
        p.ageS += steps*interval;
        if (p.held || p.stowed) { p.stillTime = 0; p.resting=false; p.inWater = false; continue; }
        const auto& b = world.bodies[Count+i];
        if(b.isStatic){ p.stillTime+=steps*interval; continue; }
        store(p.pos,b.pos);
        store(p.vel,b.linVel);
        store(p.angVel,b.angularVelocity());
        p.quat[0]=b.orient.x; p.quat[1]=b.orient.y; p.quat[2]=b.orient.z; p.quat[3]=b.orient.w;
    }
}

// Test the swept extent of each active body and the walker before solving.
// Newly reached spheres join the same queue so impulses propagate through
// a touching chain in the very first slice. Order in the solver stays fixed.
void SceneMotion::wakeContacts(std::span<RoundBody*> objects) {
    auto visit=[&](const RigidBody& source){
        const double reach=source.shape.radius+length(source.linVel)*world.solver.dt+0.0002;
        const double left=source.pos.x-reach-maxSleeper;
        auto it=std::lower_bound(sleepers.begin(),sleepers.end(),left,[&](size_t id,double x){
            return world.bodies[Count+id].pos.x<x;
        });
        for(;it!=sleepers.end();++it){
            auto& other=world.bodies[Count+*it];
            if(other.pos.x>source.pos.x+reach+maxSleeper) break;
            if(!other.isStatic) continue;
            Vec3 d=other.pos-source.pos;
            d.y-=std::clamp(d.y,-source.shape.halfHeight,source.shape.halfHeight);
            const double r=reach+other.shape.radius;
            if(lengthSq(d)>r*r) continue;
            other.externalShape=other.isStatic=false;
            objects[*it]->stillTime=0;
            objects[*it]->resting=false;
            awake.push_back(*it);
            --sleeping;
        }
    };
    if(!world.bodies[Person].externalShape) visit(world.bodies[Person]);
    for(size_t i=0;sleeping && i<awake.size();++i) visit(world.bodies[Count+awake[i]]);
    if(sleeping!=sleepers.size()){
        // Woken positions are about to change and cannot remain sort keys.
        std::erase_if(sleepers,[&](size_t id){ return !world.bodies[Count+id].isStatic; });
    }
}

void SceneMotion::substep(std::span<RoundBody*> objects, const SceneQuery& scene, Vec3 wind,
                          std::span<const BodyGeometry> geometry) {
    const double dt = world.solver.dt;
    contacts.clear();
    for (size_t i:awake) {
        auto& b = world.bodies[Count+i];
        RoundBody& p = *objects[i];
        if (b.isStatic) continue;
        const double r = b.shape.radius;
        Surface& s = surfaces[i];
        s = scene.sample(b.pos.x,b.pos.z,p.groundY);
        const double fraction = s.depth > 0 ? submergedFraction(s.elevation(),b.pos.y,r)
                                           - submergedFraction(s.bed,b.pos.y,r) : 0;
        // Archimedes plus quadratic drag relative to each medium. Integrate
        // drag implicitly so low mass and high flow cannot reverse relative speed.
        constexpr double rho = 1025.0;
        const double displaced = rho*(4*kPi/3)*r*r*r*fraction;
        Vec3 v = b.linVel + Vec3{0,scene.gravity*(displaced*b.invMass-1)*dt,0};
        const double airK = 0.5*1.225*1.1*(1-fraction)*p.dragArea*length(wind-v);
        const double wetK = 0.5*rho*0.85*fraction*kPi*r*r*length(s.current-v);
        Vec3 next = (v*b.mass + (wind*airK + s.current*wetK)*dt)/(b.mass+(airK+wetK)*dt);
        // Approximate heave radiation damping from the local waterplane
        // stiffness dF/dy = rho*g*A. This term vanishes when fully submerged.
        if (fraction>0 && fraction<1) {
            const double offset = s.elevation()-b.pos.y;
            const double area = kPi*std::max(0.0,r*r-offset*offset);
            const double heave = 0.48*std::sqrt(b.mass*rho*scene.gravity*area);
            next.y /= 1+dt*heave*b.invMass;
        }
        p.waterReaction += (next-s.current)*(dt*wetK);
        b.applyForce((next-b.linVel)*(b.mass/dt) - world.gravity*b.mass);
        b.angularDamping = 0.35 + 4*fraction;
        if (!p.inWater && fraction > 0 && b.linVel.y < -0.45) {
            // Couple a fraction of incident vertical momentum into a radial pulse.
            p.entryImpulse += 0.35*b.mass*(-b.linVel.y);
            record({b.pos,-b.linVel.y,b.mass,r,s.material,true});
        }
        p.inWater = fraction > 0;
        uint32_t feature=0;
        auto contact = [&](Boundary boundary, Vec3 normal, double pen, Vec3 point) {
            auto& m = contacts.emplace_back();
            m.bodyA = boundary;
            m.bodyB = int(Count+i);
            m.normal = normal;
            m.count = 1;
            auto& cp = m.points[0];
            cp.featureId=feature;
            cp.pointB = point;
            cp.pointA = cp.pointB+normal*pen;
        };
        // An extended body's endpoints share its true centre of mass and
        // angular momentum. The solver therefore resolves the full lever arm.
        auto sample=[&](Vec3 center,double radius,const Surface& bed){
            const double pen=radius-(center.y-bed.bed)*bed.normal.y;
            if(pen>=(extended[i] ? -supportSkin : 0.0)){
                contact(bed.hard ? Rock : (bed.depth>0 || bed.wetness>0.55 ? WetSand : Sand),
                        bed.normal,std::max(0.,pen),center-bed.normal*radius);
                s.material=bed.material;
            }
            Obstacle hit;
            if(scene.overlap && scene.overlap(scene.user,center,radius,hit)){
                bool timber=hit.material==Obstacle::timber;
                contact(timber ? Wood : Rock,hit.normal,hit.penetration,center-hit.normal*radius);
                if(!timber) s.material=hit.material;
            }
        };
        if(i<geometry.size() && !geometry[i].supports.empty()){
            for(const auto& support:geometry[i].supports){
                ++feature;
                Vec3 center=b.pos+b.orient.rotate(support.center);
                sample(center,support.radius,scene.sample(center.x,center.z,p.groundY));
            }
        } else sample(b.pos,r,s);
        p.resting = false;
    }
    world.step(contacts);
    // New contacts can form during integration, after the velocity solve.
    // Place a crossing sphere on the support at its new horizontal position.
    // Leave its incident velocity for the next impulse solve. The micron of
    // overlap is below solver slop and keeps the normal contact persistent.
    for(size_t i:awake){
        auto& b=world.bodies[Count+i];
        if(b.isStatic) continue;
        if(i<geometry.size() && !geometry[i].supports.empty()){
            for(const auto& support:geometry[i].supports){
                Vec3 center=b.pos+b.orient.rotate(support.center);
                const auto end=scene.sample(center.x,center.z,objects[i]->groundY);
                const double depth=support.radius-(center.y-end.bed)*end.normal.y;
                if(depth>1e-6) b.pos+=end.normal*(depth-1e-6);
            }
            continue;
        }
        const double r=b.shape.radius;
        if((b.pos.y-surfaces[i].bed)*surfaces[i].normal.y > r+2*length(b.linVel)*dt) continue;
        const auto end=scene.sample(b.pos.x,b.pos.z,objects[i]->groundY);
        const double depth=r-(b.pos.y-end.bed)*end.normal.y;
        if(depth>1e-6) b.pos+=end.normal*(depth-1e-6);
    }
    for (const auto& m : world.manifolds) {
        const auto& cp = m.points[0];
        auto& b = world.bodies[m.bodyB];
        const size_t index = m.bodyB-Count;
        auto& p = *objects[index];
        int material=m.bodyA==Wood ? Obstacle::timber : surfaces[index].material;
        record({cp.point,-cp.initialVn,cp.normalMass,b.shape.radius,material,false});
        if (m.bodyA >= Person || m.normal.y < 0.35 || cp.normalImpulse <= 0) continue;
        // Rolling resistance torque, limited to the momentum needed to stop.
        double rolling = m.bodyA==Rock ? 0.024 : m.bodyA==Wood ? 0.045 : (m.bodyA==WetSand ? 0.075 : 0.135);
        const double loss = rolling * cp.normalImpulse * b.shape.radius;
        b.angMom *= std::max(0.0,1.0-loss/std::max(1e-16,length(b.angMom)));
        if (lengthSq(b.linVel) < 0.018*0.018 && lengthSq(b.angularVelocity()) < 0.16*0.16)
            p.resting = true;
    }
    for (size_t i:awake) {
        auto& p = *objects[i];
        p.stillTime = p.resting ? p.stillTime+dt : 0;
        p.resting = p.stillTime >= 0.12;
        if (p.resting) {
            auto& b = world.bodies[Count+i];
            if(extended[i] && !stableOnBed(p,scene,wind,geometry[i].supports,b.pos,b.orient)){
                p.resting=false;
                p.stillTime=0;
                continue;
            }
            b.linVel = b.angMom = {};
        }
    }
}

void Walker::advance(double dt, const SceneQuery& scene, Vec3 desired, bool jump, double height) {
    // Initialize once even when a high-refresh frame is shorter than a tick.
    // Camera code uses initialized to decide whether to reset after teleport.
    if (!initialized) {
        const Surface before = scene.sample(feet.x,feet.z);
        feet.y = std::max(before.bed, before.elevation()-height*0.77);
        grounded = feet.y <= before.bed;
        initialized = true;
    }
    landingSpeed = 0;
    if (jump && dt>0) jumpBuffer = 0.12;
    const int steps = consumeTicks(remainder,dt,SceneMotion::interval,30);
    for (int i=0;i<steps;++i) tick(SceneMotion::interval,scene,desired,height);
}

void Walker::tick(double dt, const SceneQuery& scene, Vec3 desired, double height) {
    const double radius = std::min(0.28,height*0.45);
    const Surface before = scene.sample(feet.x,feet.z);
    const double immersed = std::max(0.0,before.elevation()-feet.y);
    const double draft = height*0.77;
    swimming = before.depth > draft && immersed > draft*0.65;
    const double wet = std::clamp(immersed/draft,0.0,1.0);
    const double traction = swimming ? 3 : grounded ? (onRock ? 11 : 15) : 1.6;
    Vec3 target = desired + before.current*(wet*wet*(swimming ? 0.85 : 0.35));
    const double blend = -std::expm1(-traction*dt);
    velocity.x += (target.x-velocity.x)*blend;
    velocity.z += (target.z-velocity.z)*blend;
    if (jumpBuffer > 0 && grounded && !swimming) {
        velocity.y = std::sqrt(2*scene.gravity*0.44);
        jumpBuffer = 0;
        grounded = false;
    }
    jumpBuffer = std::max(0.0,jumpBuffer-dt);
    if (swimming) {
        const double a = scene.gravity * std::clamp((immersed-draft)*4.0,-1.0,1.0);
        velocity.y = (velocity.y + a*dt)/(1+dt*6.5);
    } else velocity.y -= scene.gravity*dt;

    // A stack of overlapping spheres approximates the upright capsule. Sweep
    // in short slices, projecting inward velocity away from each contacted face.
    int slices = int(std::ceil(std::clamp(length(velocity)*dt/(0.4*radius),1.0,32.0)));
    const bool wasGrounded = grounded;
    for (int sub=0;sub<slices;++sub) {
        Vec3 previous = feet;
        feet += velocity*(dt/slices);
        grounded = onRock = false;
        auto support = [&](bool rock) {
            if (!wasGrounded) landingSpeed = std::max(landingSpeed,-velocity.y);
            velocity.y = std::max(velocity.y,0.0);
            grounded = true;
            onRock = rock;
        };
        Surface s = scene.sample(feet.x,feet.z);
        // Follow a walkable downslope over one stride slice. Bound the drop
        // by the maximum walkable grade so a step off a ledge stays ballistic.
        const double stride = std::hypot(feet.x-previous.x,feet.z-previous.z);
        const double drop = wasGrounded && !swimming && velocity.y<=0 && s.normal.y>=0.64
                          ? std::min(0.12,1.2*stride) : 0.0;
        if (feet.y <= s.bed+drop) {
            if (s.normal.y < 0.64 && s.bed > previous.y && !swimming) {
                feet.x = previous.x;
                feet.z = previous.z;
                const Vec3 wall = normalized({s.normal.x,0,s.normal.z});
                velocity -= wall*std::min(0.0,dot(wall,velocity));
                s = scene.sample(feet.x,feet.z);
            }
            feet.y = s.bed;
            support(s.hard);
        }
        if (!scene.overlap) continue;
        const int count = int(std::ceil((height-radius)/radius));
        for (int pass=0;pass<3;++pass) {
            bool clear = true;
            for (int k=0;k<=count;++k) {
                Vec3 center = feet+Vec3{0,radius+(height-radius)*k/count,0};
                Obstacle hit;
                if (!scene.overlap(scene.user,center,radius,hit)) continue;
                clear = false;
                feet += hit.normal*(hit.penetration+1e-6);
                if (k==0 && hit.normal.y >= 0.64 && velocity.y <= 0) support(true);
                else {
                    Vec3 n = hit.normal;
                    if (n.y>0 && n.y<0.64) n = normalized({n.x,0,n.z});
                    velocity -= n*std::min(0.0,dot(velocity,n));
                }
            }
            if (clear) break;
        }
    }
}

} // namespace tl::phys
