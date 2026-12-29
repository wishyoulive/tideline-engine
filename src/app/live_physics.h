#pragma once
// Live physics runtime: owns and steps every remaining engine module and exposes
// physics-derived values to live consumers (sky/clouds, wind/waves, audio/acoustics,
// water optics, material/thermal properties, rigid/FEM/EM/quantum telemetry).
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
    void step(double dt, double simTime, const V3& camPos, double impactJ = 0, double surf = 0);

    // Live coupled outputs.
    float cloudCover = 0.16f;
    float cloudBaseM = 1250.0f;
    float cloudTopM = 2900.0f;
    float cloudWindX = 5.0f, cloudWindZ = 1.8f;
    float windSpeed = 4.5f;
    float windAngle = 0.0f;
    float airTempC = 20.0f;
    float humidity = 0.60f;
    float rainIntensity = 0.0f;         // 0..1 surface rain rate from weather3d precipitation
    float cloudWaterPath = 0.0f;       // kg/m^2 column condensate+rain mean
    float acousticFoamCoupling = 0.0f; // normalized acoustic field RMS at listener
    float sunR = 1.0f, sunG = 1.0f, sunB = 1.0f;
    double waterAbsorptionM = 0.0;
    std::string status;

private:
    void tick(double dt, double simTime, const V3& camPos, double surf);
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace tl
