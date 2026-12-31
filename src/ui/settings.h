#pragma once
// Mouse-driven in-engine settings GUI drawn into the existing RGBA8 UiImage (post-pass uiTex).
// Edits live Params (sliders/toggles) with immediate effect; tabs group graphics/water/sim/camera.
#include <cstdint>
#include <string>

namespace tl {

struct UiImage;
struct InputState;

struct SettingsGui {
    bool open = false;
    int tab = 0;                 // 0 Graphics, 1 Water & Sky, 2 Simulation, 3 Camera
    float scroll = 0.0f;         // content scroll offset in pixels
    int dragIndex = -1;          // slider currently being dragged (-1 none)
    int hoverRow = -1;
    bool dirty = true;
    bool raySupported=false,rayActive=false;
    int requestedPreset = -1;     // client-size change, consumed by the window loop
    bool requestScreenshot = false;
    bool requestQuit = false;
    bool changed = false;
    int mouseX = 0, mouseY = 0;
    bool mouseHasPos = false;
};

void settingsOpen(SettingsGui& g, bool open, InputState& in);
// Process mouse input for the open panel. Returns true if any parameter/state changed.
bool settingsUpdate(SettingsGui& g, InputState& in, const UiImage& ui, double dt);
// Draw the panel + mouse cursor over `ui` (does not clear; call after UiCanvas::begin / console / HUD).
void settingsDraw(UiImage& ui, SettingsGui& g);

} // namespace tl
