#pragma once
#include "physics/engine/rigid_dem.h"
#include <span>
#include <vector>

namespace tl::phys {

// World coordinates in metres, Y up. A dry cell has depth == 0 regardless of tide.
struct Surface {
    double bed = 0, depth = 0, wetness = 0;
    rd::Vec3 current{};
    rd::Vec3 normal{0,1,0};
    int material = 0;
    bool hard = false;
    double surfaceC=20, salinity=0, conductivitySm=0, potentialV=0;
    bool river=false; // includes brackish reaches resolved by the flow chart
    double elevation() const { return bed + depth; }
};
struct Obstacle {
    static constexpr int timber=-1; // shore material indices are nonnegative
    rd::Vec3 normal{};  // points from the closest feature towards the sphere
    double penetration = 0;
    int material = 0;
};
struct SceneQuery {
    void* user = nullptr;
    Surface (*surface)(void*, double x, double z) = nullptr;
    bool (*overlap)(void*, rd::Vec3 center, double radius, Obstacle&) = nullptr;
    double (*groundAt)(void*, double x, double z) = nullptr;
    void* groundUser = nullptr;
    double seaLevel = 0;
    double gravity = 9.81;
    // Optional moving kinematic collider, defined at the end of the frame.
    rd::Vec3 walkerFeet{}, walkerVelocity{};
    double walkerHeight = 0;
    Surface sample(double x, double z, double ground = 0) const;
};

struct RoundBody {
    double pos[3]{}, vel[3]{}, quat[4]{0,0,0,1}, angVel[3]{};
    double massKg = 0.05, radius = 0.08, dragArea = 0.01;
    double ageS = 0, groundY = 0;
    bool resting = false, held = false, stowed = false;
    double stillTime = 0;
    double entryImpulse = 0;
    bool inWater = false;
    int contactMaterial=rd::RIGID_OAK;
    rd::Vec3 waterReaction{}; // integrated impulse delivered to water this frame [N s]
};

// Optional aggregate support in body coordinates. The ordinary sphere
// remains the volume proxy for buoyancy and object-to-object collisions.
struct SupportSphere {
    rd::Vec3 center;
    double radius;
};
struct BodyGeometry {
    std::span<const SupportSphere> supports;
    const rd::Mat3* inertia = nullptr;
};
struct Impact {
    rd::Vec3 point{};
    double speed = 0, effectiveMass = 0, radius = 0;
    int material = 0;
    bool water = false;
    double stoneDiameter = 0; // resonating body, independent of the contact patch
    double energy() const { return 0.5 * effectiveMass * speed * speed; }
};

// Fixed-rate contact island for loose objects. The owner's body state is read
// and written on every advance, including grip, teleport and mass changes.
class SceneMotion {
public:
    static constexpr double interval = 1.0 / 120;
    void advance(double elapsed, std::span<RoundBody*> objects, const SceneQuery& scene,
                 rd::Vec3 wind, std::span<const BodyGeometry> geometry={});
    Impact strongest;
    uint64_t ticks = 0, dropped = 0;
    size_t sleeping = 0; // diagnostic for the most recent completed tick
    bool allowSleep = true;
    double elapsed() const { return remainder; }
    bool restoreClock(double t,uint64_t count,uint64_t skipped){
        if(!(t>=0 && t<interval)) return false;
        remainder=t;
        ticks=count;
        dropped=skipped;
        return true;
    }
private:
    double remainder = 0;
    rd::RigidWorld world;
    std::vector<rd::ContactManifold> contacts;
    std::vector<Surface> surfaces;
    std::vector<uint8_t> extended;
    std::vector<size_t> sleepers, awake;
    double maxSleeper = 0;
    void wakeContacts(std::span<RoundBody*> objects);
    void substep(std::span<RoundBody*> objects, const SceneQuery& scene, rd::Vec3 wind,
                 std::span<const BodyGeometry> geometry);
    void record(Impact event);
};

struct Walker {
    rd::Vec3 feet{}, velocity{};
    bool initialized = false, grounded = false, swimming = false, onRock = false;
    double landingSpeed = 0;
    void advance(double dt, const SceneQuery& scene, rd::Vec3 desired, bool jump, double height);
private:
    double remainder = 0, jumpBuffer = 0;
    void tick(double dt, const SceneQuery& scene, rd::Vec3 desired, double height);
};

} // namespace tl::phys
