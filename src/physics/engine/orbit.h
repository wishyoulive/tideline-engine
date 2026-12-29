#pragma once
// SI units. The massive bodies use an inertial frame. Flight states use
// inertial axes with an origin translating with the observer's primary.
#include "physics/engine/planet.h"
#include "physics/universal.h"
#include <array>
#include <cstdint>

namespace tl::phys::orbit {

struct Body {
    double kg=0, radius=0;
    Vec3 position, velocity;
};

struct System {
    enum Index { Star, Home, Moon, Inner, Outer, Minor, Count };
    std::array<Body,Count> bodies{};
    double luminosityW=0, ageYr=0, starTemperatureK=0;
    static System generate(uint32_t seed);
    void advance(double dt);  // one velocity Verlet step
    double energyJ() const;
    Vec3 momentum() const;
    Vec3 angularMomentum() const;
    Vec3 relativeGravity(Vec3 local) const;
    double irradiance(Vec3 local) const;
};

struct Stage {
    double structureKg=0, propellantKg=0, thrustN=0, exhaustSpeed=0;
};

struct Surveyor {
    // Start at an equatorial research platform. The first stage is released
    // empty, the second remains attached to the instrument after the burn.
    double payloadKg=320, arrayM2=2;
    std::array<Stage,2> stages{{{45,14,750,2800},{28,9,300,3100}}};
    unsigned active=0;
    Vec3 position, velocity;
    double burnStart=40, secondDelay=120, secondStart=0;
    double pitch=0;   // radians, outward from the prograde direction
    double fuelUsedKg=0, releasedKg=0, deltaV=0, elapsed=0;
    double temperatureK=292, batteryJ=600000, blackoutSeconds=0;
    double dragWorkJ=0;
    bool surfaceContact=false;

    void deploy(const System& system, double altitudeM);
    double mass() const;
    double altitude(const System& s) const;
    // Limits each internal step to 1 s, also splitting at burn and stage events.
    void advance(System& system, double seconds);
private:
    void step(System& system, double dt, bool thrust);
};
} // namespace tl::phys::orbit
