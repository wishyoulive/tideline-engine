#pragma once
// Walking, handling and metabolism. No device input, camera or rendering state.
// SI units throughout. Coefficients are gameplay approximations.
#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

struct PlayerEnvironment {
    double airTempC = 22, humidity = 0.6, windSpeed = 0;
    double rain = 0;    // liquid precipitation, normalized
    double depth = 0;   // water above local bed, m
    double gravity = 9.81;
    double waterC=18, groundC=22;
};

struct Player {
    using Part = fol::DetachedPart;
    static constexpr double waterCapacity = 2.0;       // usable fluid reserve above baseline, kg
    static constexpr double fuelCapacity = 6.0e6;      // usable metabolic reserve, J
    static constexpr double fuelPerKg = 16.7e6;        // carbohydrate energy, J/kg
    static constexpr double bodyKg = 72.0;
    double waterKg = 1.65, energyJ = 4.5e6;
    double stomachWaterKg = 0, stomachFoodKg = 0, stomachSaltKg = 0;
    double fatigue = 0, wetness = 0, chill = 0;
    double biteCooldown = 0;

    // The same body is held, consumed and released. Never cache a pointer
    // across harvestNearest(), which can grow the detached vector.
    static Part* held(std::vector<Part>& parts){
        for(auto& p : parts) if(p.held) return &p;
        return nullptr;
    }

    static Part* reachable(std::vector<Part>& parts, double x, double y, double z){
        Part* best = nullptr;
        double bestDistance = 1.45;
        for(auto& p : parts){
            if(p.held || p.stowed) continue;
            double speed2 = p.vel[0]*p.vel[0] + p.vel[1]*p.vel[1] + p.vel[2]*p.vel[2];
            if(speed2 > 4.0) continue; // wait for a falling object to settle
            double dx = p.pos[0]-x, dy = p.pos[1]-y, dz = p.pos[2]-z;
            double d = std::sqrt(dx*dx + dy*dy + dz*dz) - p.radius;
            if(d < bestDistance){ best = &p; bestDistance = d; }
        }
        return best;
    }

    static void grip(Part& p, double x, double y, double z){
        p.held = true;
        p.resting = false;
        p.pos[0] = x; p.pos[1] = y; p.pos[2] = z;
        for(int i=0; i<3; ++i) p.vel[i] = p.angVel[i] = 0;
    }

    static void release(Part& p, double vx, double vz){
        p.held = p.resting = false;
        p.vel[0] = vx; p.vel[1] = 0; p.vel[2] = vz;
        p.angVel[0] = 1.5;
    }

    enum class Bite { Empty, Chewing, Full, Salty, Ate, Spoiled };
    Bite eat(Part& p){
        if(!p.held || p.servingKg() < 1e-8) return Bite::Empty;
        if(p.spoilage >= 1) return Bite::Spoiled;
        if(biteCooldown > 0) return Bite::Chewing;
        double room = 0.70 - stomachFoodKg - stomachWaterKg;
        if(room < 0.01) return Bite::Full;
        double portion = std::min({0.085, room, p.servingKg()});
        double fraction = portion / p.servingKg();
        double oldMass = p.massKg;
        stomachWaterKg += fraction * p.waterKg;
        stomachFoodKg += fraction * p.dryFoodKg;
        stomachSaltKg += fraction * p.saltKg;
        bool salty = p.saltKg > 0.015 * p.waterKg;
        p.waterKg *= 1-fraction;
        p.dryFoodKg *= 1-fraction;
        p.saltKg *= 1-fraction;
        p.massKg -= portion;
        double scale = std::cbrt(p.massKg / oldMass);
        p.radius *= scale;
        p.dragArea *= scale*scale;
        biteCooldown = 1.0;
        return salty ? Bite::Salty : Bite::Ate;
    }

    // Speed recovers with rest. The load matters at every speed, and the
    // additional drag from wading saturates as the water reaches the thighs.
    double speedFactor(double carriedKg, double depth) const {
        double strain = 0.48*fatigue + 0.15*chill +
            0.2*std::max(0.0,1-waterKg/0.7) + 0.2*std::max(0.0,1-energyJ/1.2e6);
        double load = bodyKg / (bodyKg + carriedKg*1.8);
        return std::max(0.25, (1-strain)*load/(1 + std::clamp(depth,0.0,0.85)));
    }

    void advance(double dt, double distance, double rise, double carriedKg, const PlayerEnvironment& env){
        if(!(dt > 0)) return;
        auto unit = [](double x){ return std::clamp(x,0.0,1.0); };
        biteCooldown = std::max(0.0,biteCooldown-dt);
        double soak = 0.08*unit(env.rain) + 0.45*unit(env.depth/0.85);
        double dry = 0.004*(1-unit(env.humidity))*(1+0.22*env.windSpeed);
        double rate = soak + dry;
        if(rate > 0) wetness += (soak/rate-wetness)*(-std::expm1(-dt*rate));
        // A cold shoreline can draw heat through the feet on a warm day.
        // Immersion increases conductive loss and shields against wind.
        double immersion=unit(env.depth/1.3);
        double skinAir=env.airTempC+0.05*(env.groundC-env.airTempC);
        double airLoss=13-skinAir+10*wetness+0.65*env.windSpeed;
        double cold=unit(((1-immersion)*airLoss+immersion*1.5*(26-env.waterC))/20);
        chill += (cold-chill)*(-std::expm1(-dt/40));
        double mass = bodyKg + carriedKg + stomachFoodKg + stomachWaterKg;
        double speed = distance/dt;
        double travel = mass*distance*(2.0 + 0.38*std::min(speed,7.0) + 3*unit(env.depth));
        double climb = mass*std::max(0.0,rise)*env.gravity/0.25;
        double effort = (travel + climb)/dt;
        double spent = (78 + 95*chill + effort)*dt;
        double heat = std::max(0.0,env.airTempC-22);
        double sweat = (0.00002 + heat*0.000008 + effort*0.00000013)*dt;
        // Slow absorption keeps a bite from turning into an instant speed boost.
        double liquid = -std::expm1(-dt/75), solid = -std::expm1(-dt/540);
        waterKg = std::clamp(waterKg + liquid*(stomachWaterKg - 40*stomachSaltKg) - sweat, 0.0, waterCapacity);
        energyJ = std::clamp(energyJ + solid*stomachFoodKg*fuelPerKg - spent,0.0,fuelCapacity);
        stomachWaterKg *= 1-liquid;
        stomachSaltKg *= 1-liquid;
        stomachFoodKg *= 1-solid;
        double enduranceW = 840 * (0.5 + 0.5*unit(waterKg/0.9)) * (0.6 + 0.4*unit(energyJ/1.5e6));
        double excess = effort-enduranceW;
        fatigue = unit(fatigue + dt*excess/(excess > 0 ? 45000.0 : 20000.0));
    }
};

} // namespace tl::phys
