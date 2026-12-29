#pragma once
// Interactive camera controller: free-fly (WASD + Space/Ctrl + Shift boost, mouse look)
// and walk mode (F toggles; follows terrain, never sinks under the sea surface).
// Platform-neutral header; key codes are Win32 VK_* values from InputState.
#include "core/math.h"
#include "platform/window.h"
#include "render/renderer.h"   // CameraState
#include "world/world.h"

namespace tl {

class Params;

struct CameraCtl {
    V3  vel{};             // smoothed velocity (fly) / horizontal velocity (walk)
    bool walkMode = false;
    float lookSens = 0.10f;     // deg per raw mouse count (read from camera.lookSens)
    float walkSpeed = 3.2f, runSpeed = 7.0f, flySpeed = 9.0f, flyBoost = 3.0f;
    float eyeHeight = 1.70f;
    float groundRate = 12.0f;   // walk eye-follow smoothing (1/s)

    void resetFromParams(Params& P);
    void update(const InputState& in, float dt, const World& world, CameraState& cam, Params& P, float walkingFactor = 1.0f);
};

} // namespace tl
