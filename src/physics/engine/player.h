#pragma once
// Walking, handling and metabolism. No device input, camera or rendering state.
// SI units throughout. Coefficients are gameplay approximations.
#include "physics/engine/ingestion.h"
#include "physics/engine/provisions.h"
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
    static constexpr double fuelPerKg = NutritionFlux::starchJkg;
    static constexpr double stomachCapacity = 0.70, biteKg = 0.085;
    static constexpr double bodyKg = 72.0;
    double waterKg = 1.65, energyJ = 4.5e6;
    double stomachWaterKg = 0, stomachFoodKg = 0, stomachSaltKg = 0;
    double fatigue = 0, wetness = 0, chill = 0;
    double biteCooldown = 0;
    Digestion digestion;
    WaterVessel vessel;
    Illness illness;

    double pendingEnergyJ() const { return digestion.pendingJ(stomachFoodKg); }
    double usableWaterKg() const {
        return std::max(0.,waterKg-Digestion::clearanceRatio*digestion.saltLoadKg);
    }
    bool validNutrition() const {
        auto within=[](double x,double limit){return x>=0 && x<=limit;};
        return vessel.valid() && illness.valid()
            && within(energyJ,fuelCapacity) && within(waterKg,waterCapacity)
            && within(stomachFoodKg,stomachCapacity+1e-12)
            && within(stomachWaterKg,stomachCapacity+1e-12-stomachFoodKg)
            && within(stomachSaltKg,stomachWaterKg)
            && digestion.lipidKg>=0 && digestion.proteinKg>=0 && digestion.residueKg>=0
            && within(digestion.labelledKg(),stomachFoodKg+1e-12)
            && digestion.saltLoadKg>=0 && std::isfinite(digestion.saltLoadKg)
            && within(biteCooldown,1) && within(fatigue,1) && within(wetness,1) && within(chill,1);
    }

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
    enum class Sip { Empty, Frozen, Hot, Chewing, Full, Salty, Stale, Drank };
    Sip drink(){
        if(!vessel.contents.waterKg) return vessel.contents.iceKg ? Sip::Frozen : Sip::Empty;
        if(vessel.contents.tempC>52) return Sip::Hot;
        if(biteCooldown>0) return Sip::Chewing;
        const double room=stomachCapacity-stomachFoodKg-stomachWaterKg;
        if(room<.01) return Sip::Full;
        const auto q=vessel.draw(std::min(room,.22));
        if(!q.waterKg) return Sip::Empty;
        stomachWaterKg+=q.mass();
        stomachSaltKg+=q.saltKg;
        biteCooldown=.8;
        illness.expose(q.waterKg*q.untreated*3.);
        if(q.salinity()>15) return Sip::Salty;
        return q.untreated>.2 ? Sip::Stale : Sip::Drank;
    }
    Bite eat(Part& p){
        if(!p.held || p.stowed || !(p.servingKg()>=1e-8 && p.servingKg()<p.massKg) ||
           !(p.dryFoodKg>=0 && p.waterKg>=p.saltKg && p.saltKg>=0 && std::isfinite(p.massKg)))
            return Bite::Empty;
        if(!(p.spoilage>=0 && p.spoilage<1)) return Bite::Spoiled;
        if(biteCooldown > 0) return Bite::Chewing;
        double room = stomachCapacity - stomachFoodKg - stomachWaterKg;
        if(room < 0.01) return Bite::Full;
        double portion = std::min({biteKg, room, p.servingKg()});
        double fraction = portion / p.servingKg();
        double oldMass = p.massKg;
        stomachWaterKg += fraction * p.waterKg;
        stomachFoodKg += fraction * p.dryFoodKg;
        stomachSaltKg += fraction * p.saltKg;
        digestion.ingest(fol::LeafShape(p.shape),fraction*p.dryFoodKg,p.spoilage);
        illness.expose(std::max(0.,p.spoilage-.55)*portion*17.);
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
        double strain = 0.48*fatigue + 0.15*chill + 0.28*illness.severity +
            0.2*std::max(0.0,1-usableWaterKg()/0.7) + 0.2*std::max(0.0,1-energyJ/1.2e6);
        double load = bodyKg / (bodyKg + std::max(0.,carriedKg)*1.8);
        return std::max(0.25, (1-strain)*load/(1 + std::clamp(depth,0.0,0.85)));
    }

    NutritionFlux advance(double dt, double distance, double rise, double carriedKg, const PlayerEnvironment& env){
        if(!(dt>0 && distance>=0 && carriedKg>=0) ||
           !std::isfinite(dt+distance+std::abs(rise)+carriedKg) ||
           !std::isfinite(env.airTempC+env.humidity+env.windSpeed+env.rain+env.depth+
                          env.gravity+env.waterC+env.groundC)) return {};
        if(dt<=1) return advanceSegment(dt,distance,rise,carriedKg,env);
        // During a time skip, supplies can overflow long before the next
        // demand. Resolve those losses in order, with bounded work per call.
        const int segments=int(std::min(16384.,std::ceil(dt)));
        NutritionFlux total;
        for(int i=0;i<segments;++i)
            total+=advanceSegment(dt/segments,distance/segments,rise/segments,carriedKg,env);
        return total;
    }

private:
    NutritionFlux advanceSegment(double dt,double distance,double rise,double carriedKg,
                                 const PlayerEnvironment& env){
        auto unit = [](double x){ return std::clamp(x,0.0,1.0); };
        biteCooldown = dt+1e-12>=biteCooldown ? 0 : biteCooldown-dt;
        const double oldWetness=wetness, oldChill=chill;
        const double oldWater=usableWaterKg(), oldFuel=energyJ;
        const double oldLoad=stomachFoodKg+stomachWaterKg+digestion.saltLoadKg;
        auto flux=digestion.release(dt,stomachFoodKg,stomachWaterKg,stomachSaltKg);
        const double wind=std::max(0.,env.windSpeed);
        double soak = 0.08*unit(env.rain) + 0.45*unit(env.depth/0.85);
        double dry = 0.004*(1-unit(env.humidity))*(1+0.22*wind);
        double rate = soak + dry;
        if(rate > 0) wetness += (soak/rate-wetness)*(-std::expm1(-dt*rate));
        // A cold shoreline can draw heat through the feet on a warm day.
        // Immersion increases conductive loss and shields against wind.
        double immersion=unit(env.depth/1.3);
        double skinAir=env.airTempC+0.05*(env.groundC-env.airTempC);
        double airLoss=13-skinAir+5*(oldWetness+wetness)+0.65*wind;
        double cold=unit(((1-immersion)*airLoss+immersion*1.5*(26-env.waterC))/20);
        chill += (cold-chill)*(-std::expm1(-dt/40));
        double mass = bodyKg + carriedKg + 0.5*(oldLoad+stomachFoodKg+stomachWaterKg+digestion.saltLoadKg);
        double travel = mass*distance*(2.0 + 0.38*std::min(distance/dt,7.0) + 3*unit(env.depth));
        double climb = mass*std::max(0.0,rise)*std::max(0.,env.gravity)/0.25;
        double effortJ = travel+climb;
        const double symptoms=illness.advance(dt);
        flux.demandJ=(78+95*0.5*(oldChill+chill))*dt+effortJ+65*symptoms;
        double heat = std::max(0.0,env.airTempC-22);
        double sweat = (0.00002 + heat*0.000008)*dt + effortJ*0.00000013 + .00042*symptoms;
        waterKg+=flux.solventKg;
        flux.sweatKg=std::min(waterKg,sweat);
        waterKg-=flux.sweatKg;
        digestion.clearSalt(waterKg,flux);
        flux.spillWaterKg=std::max(0.,waterKg-waterCapacity);
        waterKg=std::min(waterKg,waterCapacity);
        energyJ+=flux.absorbedJ();
        flux.spentJ=std::min(energyJ,flux.demandJ);
        energyJ-=flux.spentJ;
        flux.spillJ=std::max(0.,energyJ-fuelCapacity);
        energyJ=std::min(energyJ,fuelCapacity);
        double enduranceW = 840*(0.5+0.5*unit((oldWater+usableWaterKg())/1.8))
                            *(0.6+0.4*unit((oldFuel+energyJ)/3.0e6));
        double excess = effortJ-enduranceW*dt;
        fatigue = unit(fatigue + excess/(excess > 0 ? 45000.0 : 20000.0));
        return flux;
    }
};

} // namespace tl::phys
