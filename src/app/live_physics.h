#pragma once
// Interactive acoustic and local physical field solvers. The renderer owns
// the shared coastal atmosphere and supplies measurements from its grid.
#include "core/math.h"
#include <memory>
#include <string>

namespace tl {

class LivePhysicsRuntime {
public:
    LivePhysicsRuntime();
    ~LivePhysicsRuntime();
    LivePhysicsRuntime(const LivePhysicsRuntime&) = delete;
    LivePhysicsRuntime& operator=(const LivePhysicsRuntime&) = delete;

    bool init();
    void step(double dt, double impactJ = 0, double surf = 0);

    // Live coupled outputs.
    float airTempC=20,humidity=0.60f,pressurePa=101325;
    float acousticFoamCoupling = 0.0f; // normalized acoustic field RMS at listener
    float sunR = 1.0f, sunG = 1.0f, sunB = 1.0f;
    double waterAbsorptionM = 0.0;
    std::string status;

private:
    void tick(double dt, double surf);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace tl
