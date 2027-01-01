#pragma once
// Tideline UI software layer: 5x7 bitmap font + RGBA8 straight-alpha canvas -> UiImage -> post-pass uiTex.
// Platform-neutral (no <windows.h>). Row 0 of UiImage is the TOP of the screen (matches post.slang).
// Only depends on render/renderer.h (UiImage) and core/math.h (V3).
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>
#include "render/renderer.h"   // UiImage
#include "core/math.h"         // V3

namespace tl {

// 5x7 bitmap glyphs, ASCII 32..126. rows[7]: bit4 = leftmost column (col 0), bit0 = col 4; row 0 = top.
// Returns pointer to 7 bytes; nullptr for unsupported (drawn as space by UiCanvas::text).
const uint8_t* uiFontGlyph(char c);

// Number of glyphs in the embedded table (95: ' ' .. '~').
constexpr int UI_FONT_FIRST = 32;
constexpr int UI_FONT_LAST  = 126;
constexpr int UI_FONT_COUNT = UI_FONT_LAST - UI_FONT_FIRST + 1;

// Debug helper (not called in production): ASCII-dumps the 5x7 glyph table to `out` (for font verification).
void uiFontSelfTest(FILE* out);

// Software RGBA8 canvas over a UiImage. Straight (non-premultiplied) alpha, "over" compositing.
// Pixels are row-major RGBA8 starting at row 0 = top of the image.
struct UiCanvas {
    UiImage* img = nullptr;

    // Bind `im`, ensure its pixel buffer is sized w*h*4 and clear it to fully transparent (0,0,0,0).
    // Set hudTextOnly when just the HUD text changed and the crosshair can be preserved.
    void begin(UiImage& im, bool hudTextOnly = false);

    // Blend one pixel (straight alpha "over") within the image bounds; out-of-range coordinates are ignored.
    void blend(int x, int y, uint8_t r, uint8_t g, uint8_t b, uint8_t a);

    // Filled rectangle (alpha-blended, clipped to the image).
    void rect(int x, int y, int w, int h, uint8_t r, uint8_t g, uint8_t b, uint8_t a);

    // Draw text with integer pixel scale (glyph cell = 6*scale wide incl. 1*scale spacing, 7*scale tall).
    void text(int x, int y, int scale, const std::string& s, uint8_t r, uint8_t g, uint8_t b, uint8_t a = 255);

    // Same as text() with a 1*scale-pixel dark drop shadow for readability over the scene.
    void textShadow(int x, int y, int scale, const std::string& s, uint8_t r, uint8_t g, uint8_t b, uint8_t a = 255);

    // Width of `s` in pixels: s.size()*6*scale - scale (0 for empty). Height = 7*scale.
    int textW(int scale, const std::string& s) const;
    int textH(int scale) const { return 7 * scale; }
};

// Minimal top-left status block + crosshair (when mouse is captured) + optional transient status line.
struct HudInfo {
    float fps = 0; double frameMs = 0; double simTime = 0;
    V3 camPos{}; float yawDeg = 0, pitchDeg = 0, fovDeg = 56; bool walkMode = false; bool captured = false;
    int W = 0, H = 0; const char* presetName = ""; const char* status = nullptr;
};
// Use a shorter control guide and smaller glyphs in narrow windows.
//   line 1: "60.1 fps | 1600x900 | Golden shore | fly | ~ console  F12 png  F walk  Esc release"
//   line 2: "x 12.34  y 2.10  z 15.00  yaw -3.0  pitch -7.5  fov 56.0" (dim)
//   + crosshair dot when hud.captured, + hud.status line when non-empty.
void drawHud(UiImage& ui, const HudInfo& hud);

} // namespace tl
