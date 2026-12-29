#pragma once
// Interactive desktop mode: real Win32 window + Vulkan swapchain real-time loop,
// free-fly/walk camera, console overlay (uiTex), F12 screenshots, resize/minimize,
// and a scripted --selftest that drives the real window through injected messages.
#include <string>
#include <array>
#include <vector>
#include "core/math.h"

namespace tl {

struct World;
struct Checkpoint;

struct AppOptions {
    int width = 1600, height = 900, preset = 1, warmup = 100;
    std::string simInit = "beach", execCmds, gpuFilter;
    int maxFrames = 0;              // 0 = unlimited
    double fixedDt = 0.0;           // >0: force sim dt (seconds) every frame
    bool noVsync = false;
    bool validate = false;
    bool captureOnClick = true;
    std::string selftestDir;        // non-empty -> scripted selftest, writes files there
    std::string shotDir = "shots";  // F12 output directory
    Checkpoint* session = nullptr;
    std::vector<std::array<double,2>> route;
    bool loaded = false;
    std::string savePath;
    bool camOverride = false;
    V3 camPos{};
    float camYaw = 0.0f, camPitch = 0.0f;
};

int runInteractive(World& world, int presetIdx, const AppOptions& opt);

} // namespace tl
