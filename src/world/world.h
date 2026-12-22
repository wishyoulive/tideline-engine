#pragma once
#include "core/math.h"
#include <vector>
#include <string>

namespace tl {

struct Boulder {
    float x, z;
    float rx, ry, rz;
    float rot;
    uint32_t seed;
    int subdiv;
};

struct CameraPreset {
    std::string name;
    float x, z;
    float eyeHeight;   // above terrain
    float yawDeg;      // 0 = looking toward -Z (ocean)
    float pitchDeg;
    float fovDeg;
    double sunElDeg;
    double sunAzDeg;
    double time;       // wave time snapshot
};

struct World {
    static constexpr int HM = 1024;
    static constexpr float HM_MIN = -512.0f;
    static constexpr float HM_SPAN = 1024.0f;
    std::vector<float> heights; // HM*HM
    std::vector<Boulder> boulders;
    std::vector<CameraPreset> presets;
    uint32_t seed = 1337;

    void generate(uint32_t s);
    float heightAt(float x, float z) const;
    float heightAtRaw(float x, float z) const; // procedural function
    float shoreZ(float x) const;
    V3 normalAt(float x, float z) const;
    float slope(float x, float z) const;

    // sunlight direction pointing toward the sun, from degrees above horizon / azimuth (0 = -Z, positive = +X)
    static V3 sunDirection(double elDeg, double azDeg);
    // camera basis from yaw/pitch; yaw 0 looks toward -Z, positive turns toward +X
    static void cameraBasis(float yawDeg, float pitchDeg, V3& fwd, V3& right, V3& up);
};

} // namespace tl
