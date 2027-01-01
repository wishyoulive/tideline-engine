#include "ui/settings.h"
#include "core/resolutions.h"
#include "ui/ui.h"
#include "core/params.h"
#include "platform/window.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace tl {

namespace {

constexpr int VK_LBUTTON_C = 0x01;

struct Item { const char* path; const char* label; };

const Item kGraphics[] = {
    {"render.quality", "Render quality tier"},
    {"window.resolution", "Window size"},
    {"render.scale", "Render scale (upscaled output)"},
    {"render.upscale", "Upscale (full / linear / cubic / auto)"},
    {"render.sharpness", "Upscale sharpness"},
    {"render.fov", "Field of view"},
    {"window.vsync", "VSync (0/1, next resize)"},
    {"post.exposure", "Exposure"},
    {"post.bloom", "Bloom"},
    {"post.bloomThreshold", "Bloom threshold"},
    {"post.bloomKnee", "Bloom knee"},
    {"post.saturation", "Saturation (ACES post)"},
    {"post.flare", "Lens flare"},
    {"post.godrays", "Sun shafts / godrays"},
    {"post.grain", "Film grain"},
    {"post.vignette", "Vignette"},
    {"refl.enabled", "Planar reflections (0/1)"},
    {"render.rayTracing", "Ray-traced terrain lighting"},
    {"render.rayMiB", "Ray tracing budget (MiB)"},
    {"shadow.strength", "Shadow strength"},
    {"shadow.size", "Near shadow density (px)"},
    {"render.indirect", "Bounce (off / short / fine / auto)"},
    {"shadow.atlasMax", "Shadow atlas limit (px)"},
    {"shadow.rate", "Moving shadows (Hz)"},
    {"shadow.sunRadius", "Solar radius (degrees)"},
    {"shadow.terrain", "Terrain shadows"},
    {"render.textureMiB", "Texture budget (0 auto)"},
    {"render.hands", "Hands while carrying"},
    {"render.targetFps", "Adaptive FPS (0 off)"},
    {"render.cloudScale", "Sky render scale (0 auto)"},
    {"sim.workers", "Plant CPU threads (0 auto)"},
    {"lod.enabled", "Adaptive detail"},
    {"lod.errorPixels", "Geometry tolerance (px)"},
    {"lod.near", "Full detail radius (m)"},
    {"lod.maxLevel", "Slow state level limit"},
    {"lod.waveCfl", "Wave speed stepping"},
    {"lod.dryCoast", "Suspend dry ocean grids"},
    {"render.waterPrepass", "Water depth prepass"},
    {"refl.scale", "Reflection scale"},
    {"post.bloomScale", "Bloom scale"},
    {"sky.clouds", "Cloud cover"},
    {"sky.cloud.steps", "Cloud ray steps (0=auto)"},
    {"sky.cloud.shadowSteps", "Cloud shadow steps (0=auto)"},
    {"sky.cloud.scale", "Cloud scale"},
    {"sky.cloud.base", "Cloud base altitude (m)"},
    {"sky.cloud.top", "Cloud top altitude (m)"},
    {"sky.cloud.density", "Cloud density (1/m)"},
    {"sky.cloud.phase", "Cloud phase g"},
    {"sky.cloud.ambient", "Cloud ambient fill"},
    {"sky.cloud.windX", "Cloud wind X (m/s)"},
    {"sky.cloud.windZ", "Cloud wind Z (m/s)"},
    {"sky.haze", "Sky haze"},
    {"sun.elevation", "Sun elevation"},
    {"sun.azimuth", "Sun azimuth"},
    {"sun.intensity", "Sun intensity"},
    {"sun.temperatureK", "Sun colour temperature (K)"},
    {"ocean.lod", "Ocean LOD"},
    {"terrain.detail", "Terrain detail"},
};
const Item kWater[] = {
    {"ocean.tide", "Sea level (m)"},
    {"ocean.swell", "Swell amplitude"},
    {"ocean.choppiness", "Choppiness"},
    {"ocean.foam", "Ocean foam"},
    {"ocean.roughness", "Water roughness"},
    {"ocean.absorption550", "Particle absorption (/m)"},
    {"ocean.backscatter550", "Particle backscatter (/m)"},
    {"sand.wetness", "Sand wetness"},
    {"sand.ripples", "Sand ripples"},
    {"wind.speed", "Wind speed (m/s)"},
    {"wind.angle", "Wind angle (rad)"},
    {"swash.enabled", "Swash sim on/off"},
    {"swash.initialWaves", "Incident waves (world start)"},
    {"swash.inflow.mean", "Swash mean level"},
    {"wind.fetch", "Wind fetch"},
    {"ocean.salinity", "Sea spray salinity"},
    {"weather.precipitation", "Precipitation (-1 live)"},
    {"weather.airTempC", "Temperature (-100 live)"},
    {"weather.humidity", "Humidity (-1 live)"},
    {"weather.live", "3D weather (-1 auto)"},
    {"weather.regional", "32 km weather (new regions)"},
    {"weather.volume", "Cloud volume blend"},
    {"weather.lightSweeps", "Cloud light sweeps"},
    {"weather.dropletPhase", "Droplet scattering"},
    {"weather.nuclei", "Droplets per cubic cm"},
    {"weather.timeScale", "Atmospheric time scale"},
    {"weather.variability", "Humidity contrast"},
    {"weather.frontPeriod", "Wind response (s)"},
    {"weather.noxPpb", "New region NOx (ppb)"},
    {"weather.ozonePpb", "New region ozone (ppb)"},
    {"ocean.temperatureC", "Sea temperature (C)"},
    {"weather.lightning", "Lightning and thunder"},
    {"swash.friction", "Manning friction n"},
    {"swash.runoff", "Upstream river flow (x mean)"},
};
const Item kSim[] = {
    {"swash.infiltration", "Infiltration"},
    {"swash.evaporation", "Evaporation"},
    {"swash.drainage", "Drainage"},
    {"swash.foamGen", "Foam generation"},
    {"swash.foam.population", "Layered foam"},
    {"swash.foam.kThick0", "Thick foam decay"},
    {"swash.foam.kRaft", "Raft decay"},
    {"swash.foamDecay", "Scalar foam decay"},
    {"swash.foamStrand", "Foam stranding"},
    {"swash.foamMinDepth", "Foam strand depth"},
    {"shore.exner.erode", "Sediment erosion"},
    {"shore.exner.deposit", "Sediment deposit"},
    {"swash.turb.cs", "Turbulence (Smagorinsky)"},
    {"swash.turb.damp", "TKE damping"},
    {"swash.maxSpeed", "Max flow speed"},
    {"swash.substeps", "Min substeps"},
    {"foliage.enabled", "Foliage / vegetation on/off"},
    {"foliage.growth", "Foliage live growth rate"},
    {"foliage.windResponse", "Foliage wind response"},
    {"foliage.density", "Foliage density (world start)"},
    {"foliage.forestRange", "Forest range (m)"},
    {"foliage.groundRange", "Ground vegetation range (m)"},
    {"foliage.groundCover", "Ground vegetation density"},
    {"ecology.treeRadius", "Living tree radius (m)"},
    {"ecology.succession", "Natural regeneration"},
    {"ecology.seedInterval", "Seed dispersal interval (s)"},
    {"ecology.plantLimit", "Recruitment limit"},
    {"ecology.youngLimit", "Young plant limit"},
    {"fabric.substeps", "Cloth solver substeps"},
    {"rock.pores", "Rock pore flow"},
    {"weather.pressure", "Surface pressure (Pa)"},
    {"surface.energy", "Ground heat and brine"},
    {"surface.groundwater", "Groundwater (world start)"},
    {"surface.chemistry", "Carbonates and oxygen (world start)"},
    {"surface.calcite", "Initial calcite (g/m2)"},
    {"surface.labileCarbon", "Sediment carbon (g C/m2)"},
    {"surface.co2Pa", "Carbon dioxide pressure (Pa)"},
    {"surface.grainMicrons", "Reactive grain size (microns)"},
    {"surface.current", "Ground current (nA/m2)"},
    {"surface.heat", "Extra heat (W/m2)"},
    {"debug.surface", "Ground diagnostic (0-7)"},
    {"sim.timeScale", "Time scale"},
    {"sim.maxDt", "Max frame dt"},
    {"core.gravity", "Gravity (m/s^2)"},
};
const Item kCamera[] = {
    {"camera.walkMode", "Walk mode (0/1)"},
    {"camera.walkSpeed", "Walk speed"},
    {"camera.runSpeed", "Run speed"},
    {"camera.flySpeed", "Fly speed"},
    {"camera.lookSens", "Mouse sensitivity"},
    {"camera.eyeHeight", "Eye height"},
    {"particles.dustDensity", "Particle density"},
};

const char* kTabNames[4] = { "Graphics", "Water & Sky", "Simulation", "Camera" };

const Item* tabItems(int tab, int& count){
    switch(tab){
        case 0: count = (int)(sizeof(kGraphics)/sizeof(kGraphics[0])); return kGraphics;
        case 1: count = (int)(sizeof(kWater)/sizeof(kWater[0])); return kWater;
        case 2: count = (int)(sizeof(kSim)/sizeof(kSim[0])); return kSim;
        default: count = (int)(sizeof(kCamera)/sizeof(kCamera[0])); return kCamera;
    }
}

struct Layout {
    int W = 0, H = 0;
    int px = 0, py = 0, pw = 0, ph = 0;
    int pad = 0, ts = 2, lineH = 16;
    int headerY = 0, tabsY = 0, tabH = 0, contentY = 0, contentBottom = 0;
    int footerY = 0, footerH = 0;
    int labelX = 0, labelW = 0, trackX = 0, trackW = 0, valueX = 0, valueW = 0;
    int rowH = 34;
    int scrollBarX = 0;
};

Layout computeLayout(const UiImage& ui){
    Layout L;
    L.W = ui.w; L.H = ui.h;
    L.ts = std::max(2, ui.h / 450);
    L.lineH = 8 * L.ts;
    L.px = std::max(16, (int)(ui.w * 0.075f));
    L.py = std::max(14, (int)(ui.h * 0.055f));
    L.pw = ui.w - 2 * L.px;
    L.ph = ui.h - 2 * L.py;
    L.pad = std::max(8, (int)(ui.h * 0.014f));
    L.headerY = L.py + L.pad;
    L.tabsY = L.headerY + L.lineH + L.pad;
    L.tabH = L.lineH + L.pad;
    L.contentY = L.tabsY + L.tabH + L.pad;
    L.footerH = L.lineH + 2 * L.pad;
    L.footerY = L.py + L.ph - L.footerH;
    L.contentBottom = L.footerY - L.pad;
    int inner = L.pw - 3 * L.pad - 10;
    L.labelX = L.px + 2 * L.pad;
    L.labelW = (int)(inner * 0.40f);
    L.trackX = L.labelX + L.labelW;
    L.trackW = (int)(inner * 0.34f);
    L.valueX = L.trackX + L.trackW + L.pad;
    L.valueW = std::max(40, L.px + L.pw - 2 * L.pad - L.valueX);
    L.rowH = std::max(L.lineH + L.pad, 28);
    L.scrollBarX = L.px + L.pw - L.pad - 6;
    return L;
}

bool hasSlider(const Param* p){
    if(!p) return false;
    double r = p->softMax - p->softMin;
    return r > 1e-9 && r < 1e12;
}
bool isToggle(const Param* p){
    // Several continuous physical parameters also happen to span [0, 1].
    if(!p) return false;
    const auto& key = p->path;
    return key == "render.rayTracing" || key == "render.hands" || key == "rock.pores" || key == "shadow.terrain" || key == "render.waterPrepass" || key == "window.vsync" || key == "refl.enabled" || key == "weather.lightning" ||
           key == "weather.regional" || key == "weather.dropletPhase" || key == "swash.enabled" || key == "swash.initialWaves" ||
           key == "swash.foam.population" || key == "foliage.enabled" ||
           key == "camera.walkMode" || key == "lod.enabled" || key == "lod.waveCfl" || key == "lod.dryCoast" || key == "surface.energy" ||
           key == "surface.groundwater" || key == "surface.chemistry" || key=="ecology.succession";
}
bool inRect(int x, int y, int rx, int ry, int rw, int rh){
    return x >= rx && x < rx + rw && y >= ry && y < ry + rh;
}
void fmtVal(char* buf, size_t n, double v){
    double a = std::fabs(v);
    if(a != 0.0 && (a >= 1e5 || a < 1e-3)) snprintf(buf, n, "%.3g", v);
    else if(a >= 100.0) snprintf(buf, n, "%.1f", v);
    else if(a >= 1.0) snprintf(buf, n, "%.3f", v);
    else snprintf(buf, n, "%.4f", v);
}

} // namespace

void settingsOpen(SettingsGui& g, bool open, InputState& in){
    g.open = open;
    g.dirty = true;
    if(open){
        g.dragIndex = -1;
        g.hoverRow = -1;
        in.textCount = 0;
        for(int i = 0; i < 256; ++i) in.keyPressed[i] = false;
    }
}

bool settingsUpdate(SettingsGui& g, InputState& in, const UiImage& ui, double dt){
    (void)dt;
    bool changed = false;
    g.dirty = false;
    if(!g.open) return false;
    Layout L = computeLayout(ui);
    g.mouseX = in.mouseX; g.mouseY = in.mouseY; g.mouseHasPos = in.mouseHasPos;
    int mx = in.mouseX, my = in.mouseY;
    bool clickEdge = in.keyPressed[VK_LBUTTON_C];
    bool down = in.lButton;
    auto& P = Params::I();

    // tabs
    if(clickEdge && inRect(mx, my, L.px, L.tabsY, L.pw, L.tabH)){
        int tx = L.px + L.pad;
        for(int t = 0; t < 4; ++t){
            int tw = (int)std::strlen(kTabNames[t]) * 6 * L.ts + L.pad;
            if(mx >= tx && mx < tx + tw){
                if(g.tab != t){ g.tab = t; g.scroll = 0.0f; g.dragIndex = -1; changed = true; }
                break;
            }
            tx += tw + L.pad / 2;
        }
    }

    // content rows
    int count = 0;
    const Item* items = tabItems(g.tab, count);
    int contentH = L.contentBottom - L.contentY;
    float maxScroll = std::max(0.0f, (float)(count * L.rowH - contentH + L.pad));
    if(inRect(mx, my, L.px, L.contentY, L.pw, contentH) && in.wheel != 0.0f){
        g.scroll = clampf(g.scroll - in.wheel * L.rowH * 2.0f, 0.0f, maxScroll);
        g.dirty = true;
    }
    if(g.scroll > maxScroll) g.scroll = maxScroll;
    g.hoverRow = -1;
    if(inRect(mx, my, L.px, L.contentY, L.pw, contentH)){
        int idx = (int)((my - L.contentY + g.scroll) / L.rowH);
        if(idx >= 0 && idx < count) g.hoverRow = idx;
    }

    for(int i = 0; i < count; ++i){
        const Param* p = P.find(items[i].path);
        const bool sizeRow = !std::strcmp(items[i].path, "window.resolution");
        if(!p && !sizeRow) continue;
        int y = L.contentY + i * L.rowH - (int)g.scroll;
        if(y + L.rowH < L.contentY || y > L.contentBottom) continue;
        bool rowHover = inRect(mx, my, L.px, L.contentY, L.pw, contentH) && g.hoverRow == i;

        if(sizeRow){
            if(clickEdge && rowHover && inRect(mx, my, L.trackX, y, L.trackW, L.rowH)){
                g.requestedPreset = (mx - L.trackX) * (int)resolutions.size() / L.trackW;
                g.dirty = changed = true;
            }
        } else if(isToggle(p)){
            int bx = L.trackX, by = y + (L.rowH - L.lineH) / 2;
            int bs = L.lineH;
            if(clickEdge && rowHover && inRect(mx, my, bx - 4, y, bs + 24, L.rowH)){
                double nv = p->value > 0.5 ? 0.0 : 1.0;
                P.set(p->path, nv, true);
                changed = true; g.dirty = true;
            }
        } else if(hasSlider(p)){
            bool inTrack = inRect(mx, my, L.trackX - 6, y, L.trackW + 12, L.rowH);
            if(clickEdge && rowHover && inTrack) g.dragIndex = i;
            if(g.dragIndex == i && down){
                float frac = clampf((float)(mx - L.trackX) / (float)std::max(1, L.trackW), 0.0f, 1.0f);
                double nv = p->softMin + (double)frac * (p->softMax - p->softMin);
                if(p->path == "fabric.substeps" || p->path == "render.quality" || p->path == "swash.substeps" ||
                   p->path == "render.upscale" || p->path == "render.indirect" ||
                   p->path == "ecology.plantLimit" || p->path == "ecology.youngLimit" ||
                   p->path == "lod.maxLevel" || p->path == "weather.lightSweeps" || p->path == "debug.surface") nv = std::round(nv);
                if(p->path == "render.textureMiB"){
                    int index = (int)std::round(frac * 6.0f);
                    nv = index ? (128 << index) : 0;
                }
                if(p->path == "render.targetFps" || p->path == "sim.workers") nv = std::round(nv);
                if(p->path == "shadow.size" || p->path == "shadow.atlasMax") nv = 512 << (int)std::round(frac * std::log2(p->softMax/512.0));
                if(std::fabs(nv - p->value) > 1e-9){
                    P.set(p->path, nv, true);
                    changed = true; g.dirty = true;
                }
            }
        }
    }
    if(!down) g.dragIndex = -1;
    if(g.dragIndex >= 0) g.dirty = true;

    // footer buttons
    if(clickEdge && inRect(mx, my, L.px, L.footerY, L.pw, L.footerH)){
        const char* names[4] = { "Reset defaults", "Screenshot (F12)", "Close (F1)", "Quit" };
        int bx = L.px + L.pad;
        int bh = L.lineH + L.pad;
        int by = L.footerY + (L.footerH - bh) / 2;
        for(int b = 0; b < 4; ++b){
            int bw = (int)std::strlen(names[b]) * 6 * L.ts + 2 * L.pad;
            if(inRect(mx, my, bx, by, bw, bh)){
                if(b == 0){ P.resetAll(); changed = true; g.dirty = true; }
                else if(b == 1){ g.requestScreenshot = true; g.dirty = true; }
                else if(b == 2){ g.open = false; g.dirty = true; }
                else { g.requestQuit = true; g.dirty = true; }
                break;
            }
            bx += bw + L.pad;
        }
    }
    return changed;
}

void settingsDraw(UiImage& ui, SettingsGui& g){
    if(!g.open || ui.w <= 0 || ui.h <= 0) return;
    UiCanvas cv;
    cv.img = &ui;
    Layout L = computeLayout(ui);
    auto& P = Params::I();

    // dim backdrop
    cv.rect(0, 0, ui.w, ui.h, 0, 0, 0, 138);
    // panel
    cv.rect(L.px, L.py, L.pw, L.ph, 12, 15, 20, 240);
    cv.rect(L.px, L.py, 4, L.ph, 90, 190, 210, 240);
    // header
    cv.text(L.px + 2 * L.pad, L.headerY, L.ts, "TIDELINE SETTINGS", 236, 240, 244, 255);
    {
        char hint[96]; snprintf(hint, sizeof(hint), "F1 / Esc to close   mouse drag sliders   wheel scroll");
        int hw = cv.textW(L.ts, hint);
        cv.text(std::max(L.px + 2 * L.pad, L.px + L.pw - L.pad - hw), L.headerY, L.ts, hint, 150, 162, 174, 230);
    }

    // tabs
    {
        int tx = L.px + L.pad;
        int th = L.lineH + L.pad;
        for(int t = 0; t < 4; ++t){
            int tw = (int)std::strlen(kTabNames[t]) * 6 * L.ts + L.pad;
            bool active = (g.tab == t);
            bool hover = inRect(g.mouseX, g.mouseY, tx, L.tabsY, tw, th);
            cv.rect(tx, L.tabsY, tw, th, active ? 32 : 24, active ? 84 : 30, active ? 104 : 38, active ? 245 : 210);
            if(active) cv.rect(tx, L.tabsY + th - 3, tw, 3, 90, 200, 220, 240);
            cv.text(tx + L.pad / 2, L.tabsY + (th - L.lineH) / 2, L.ts, kTabNames[t],
                    active ? 240 : (hover ? 215 : 175), active ? 247 : (hover ? 225 : 188), active ? 250 : (hover ? 232 : 198), 245);
            tx += tw + L.pad / 2;
        }
    }

    // content rows
    int count = 0;
    const Item* items = tabItems(g.tab, count);
    int contentH = L.contentBottom - L.contentY;
    float maxScroll = std::max(0.0f, (float)(count * L.rowH - contentH + L.pad));
    for(int i = 0; i < count; ++i){
        const Param* p = P.find(items[i].path);
        const bool sizeRow = !std::strcmp(items[i].path, "window.resolution");
        if(!p && !sizeRow) continue;
        int y = L.contentY + i * L.rowH - (int)g.scroll;
        if(y < L.contentY || y + L.rowH > L.contentBottom) continue;
        bool hover = (g.hoverRow == i) || (g.dragIndex == i);
        if(hover) cv.rect(L.px + L.pad / 2, y, L.pw - L.pad, L.rowH - 2, 26, 34, 42, 190);
        int ty = y + (L.rowH - L.lineH) / 2;
        cv.text(L.labelX, ty, L.ts, items[i].label, hover ? 238 : 200, hover ? 242 : 208, hover ? 246 : 216, 245);

        if(sizeRow){
            for(int k = 0; k < (int)resolutions.size(); ++k){
                const auto& size = resolutions[k];
                bool active = ui.w == size.width && ui.h == size.height;
                int x = L.trackX + k * L.trackW / (int)resolutions.size();
                int w = L.trackW / (int)resolutions.size();
                cv.rect(x, y + 2, w - 2, L.rowH - 5, active ? 40 : 32, active ? 129 : 44, active ? 154 : 56, 240);
                int ts = std::max(1, std::min(L.ts, (w-2)/30));
                cv.text(x + (w - cv.textW(ts, size.name))/2, y + (L.rowH-7*ts)/2, ts, size.name, 235, 240, 245, 245);
            }
            char dims[32]; std::snprintf(dims, sizeof(dims), "%dx%d", ui.w, ui.h);
            cv.text(L.valueX, ty, L.ts, dims, 232, 236, 240, 240);
        } else if(isToggle(p)){
            int bx = L.trackX, by = y + (L.rowH - L.lineH) / 2;
            int bs = L.lineH;
            cv.rect(bx, by, bs, bs, 22, 26, 32, 240);
            cv.rect(bx, by, bs, 2, 80, 92, 104, 230);
            cv.rect(bx, by + bs - 2, bs, 2, 80, 92, 104, 230);
            cv.rect(bx, by, 2, bs, 80, 92, 104, 230);
            cv.rect(bx + bs - 2, by, 2, bs, 80, 92, 104, 230);
            bool on = p->value > 0.5;
            if(on) cv.rect(bx + 3, by + 3, bs - 6, bs - 6, 70, 188, 208, 245);
            const char* value=on ? "ON" : "OFF";
            if(p->path=="render.rayTracing"){
                if(!g.raySupported) value=on ? "RASTER (NO RT)" : "OFF (NO RT)";
                else if(on && !g.rayActive) value="ON (RASTER)";
            }
            cv.text(bx + bs + L.pad, ty, L.ts, value, on ? 130 : 150, on ? 225 : 160, on ? 235 : 170, 235);
        } else if(hasSlider(p)){
            int tty = y + L.rowH / 2 - 3;
            float frac = (float)((p->value - p->softMin) / std::max(1e-9, p->softMax - p->softMin));
            if(p->path == "render.textureMiB") frac = (float)std::log2(std::max(128.0, p->value) / 128.0) / 6.0f;
            if(p->path == "shadow.size" || p->path == "shadow.atlasMax") frac = (float)(std::log2(std::max(512.0, p->value) / 512.0) / std::log2(p->softMax/512.0));
            frac = clampf(frac, 0.0f, 1.0f);
            cv.rect(L.trackX, tty, L.trackW, 6, 36, 43, 51, 245);
            int fw = (int)(L.trackW * frac);
            if(fw > 0) cv.rect(L.trackX, tty, fw, 6, 62, 158, 182, 245);
            int hx = L.trackX + fw - 4;
            hx = std::max(L.trackX - 4, std::min(L.trackX + L.trackW - 4, hx));
            cv.rect(hx, tty - 5, 8, 16, hover ? 240 : 210, hover ? 246 : 224, hover ? 250 : 236, 255);
            char vb[48]; fmtVal(vb, sizeof(vb), p->value);
            if(p->path == "shadow.atlasMax"){
                std::snprintf(vb, sizeof(vb), "%.0f / %.0f MiB", p->value, p->value * p->value / 262144.0);
                cv.text(L.valueX, ty, L.ts, vb, 255, 183, 75, 255);
                continue;
            }
            cv.text(L.valueX, ty, L.ts, vb, 232, 236, 240, 240);
            if(!p->unit.empty() && std::strcmp(p->unit.c_str(), "1") != 0){
                int vw = cv.textW(L.ts, vb);
                cv.text(L.valueX + vw + L.ts * 3, ty, L.ts, p->unit, 140, 150, 160, 220);
            }
        } else {
            char vb[48]; fmtVal(vb, sizeof(vb), p->value);
            cv.text(L.trackX, ty, L.ts, vb, 232, 236, 240, 240);
        }
    }

    // scrollbar
    if(maxScroll > 0.5f){
        int barX = L.px + L.pw - L.pad - 4;
        int barW = 5;
        int barY = L.contentY;
        int barH = contentH;
        cv.rect(barX, barY, barW, barH, 32, 38, 44, 200);
        int thumbH = std::max(20, (int)(barH * (float)contentH / (float)(count * L.rowH)));
        int thumbY = barY + (int)((barH - thumbH) * (g.scroll / maxScroll));
        cv.rect(barX, thumbY, barW, thumbH, 90, 170, 195, 230);
    }

    // footer description / buttons
    {
        cv.rect(L.px + L.pad, L.footerY - L.pad / 2, L.pw - 2 * L.pad, 1, 44, 52, 60, 220);
        if(g.hoverRow >= 0 && g.hoverRow < count){
            const Param* p = P.find(items[g.hoverRow].path);
            if(p){
                int dy = L.footerY + L.pad / 2;
                cv.text(L.px + 2 * L.pad, dy, L.ts, p->desc, 150, 162, 174, 220);
            }
        }
        const char* names[4] = { "Reset defaults", "Screenshot (F12)", "Close (F1)", "Quit" };
        int bx = L.px + L.pad;
        int bh = L.lineH + L.pad;
        int by = L.footerY + (L.footerH - bh) / 2;
        for(int b = 0; b < 4; ++b){
            int bw = (int)std::strlen(names[b]) * 6 * L.ts + 2 * L.pad;
            bool hover = inRect(g.mouseX, g.mouseY, bx, by, bw, bh);
            if(b == 3) cv.rect(bx, by, bw, bh, hover ? 110 : 72, hover ? 44 : 34, hover ? 40 : 34, 235);
            else cv.rect(bx, by, bw, bh, hover ? 40 : 28, hover ? 86 : 38, hover ? 104 : 46, 235);
            cv.text(bx + L.pad, by + (bh - L.lineH) / 2, L.ts, names[b], hover ? 245 : 215, hover ? 248 : 222, hover ? 252 : 230, 245);
            bx += bw + L.pad;
        }
    }

    // mouse pointer (drawn last)
    if(g.mouseHasPos){
        int mx = g.mouseX, my = g.mouseY;
        for(int k = 0; k < 14; ++k){
            int w = std::max(1, 10 - k * 2 / 3);
            cv.rect(mx + k * 2 / 3, my + k, w, 1, 245, 248, 250, 240);
        }
        cv.rect(mx + 5, my + 10, 2, 7, 245, 248, 250, 230);
    }
}

} // namespace tl
