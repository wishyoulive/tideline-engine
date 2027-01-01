// Interactive desktop mode: Win32 window + Vulkan swapchain real-time loop.
#include <windows.h>

#include "app/interactive.h"
#include "app/camera.h"
#include "sim/checkpoint.h"
#include "core/pack.h"
#include "physics/engine/player.h"
#include "core/params.h"
#include "core/precipitation.h"
#include "platform/window.h"
#include "render/renderer.h"
#include "ui/ui.h"
#include "ui/console.h"
#include "ui/settings.h"
#include "ui/supplies.h"
#include "core/resolutions.h"
#include "world/world.h"
#include "audio/audio.h"
#include "audio/shore_events.h"
#include "app/live_physics.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <string_view>
#include <fstream>
#include <string>
#include <thread>
#include <vector>
#include <cstdlib>

namespace tl {

namespace {

void splitCmds(const std::string& s, std::vector<std::string>& out){
    std::string cur;
    for(char c : s){
        if(c == ';' || c == '\n'){ if(!cur.empty()){ out.push_back(cur); cur.clear(); } }
        else cur.push_back(c);
    }
    if(!cur.empty()) out.push_back(cur);
}

void ensureDirRec(const std::string& path){
    if(path.empty()) return;
    std::string cur;
    for(size_t i=0;i<path.size();++i){
        char c = path[i];
        cur.push_back(c);
        if(c == '/' || c == '\\'){
            if(cur.size() > 1) CreateDirectoryA(cur.c_str(), nullptr);
        }
    }
    if(!cur.empty()) CreateDirectoryA(cur.c_str(), nullptr);
}

bool fileOk(const std::string& path, long minBytes){
    FILE* f = fopen(path.c_str(), "rb");
    if(!f) return false;
    unsigned char sig[8] = {0};
    size_t n = fread(sig, 1, 8, f);
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    fclose(f);
    if(n < 8 || sz < minBytes) return false;
    static const unsigned char png[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    return memcmp(sig, png, 8) == 0;
}

std::string timestampName(){
    std::time_t t = std::time(nullptr);
    std::tm tmv{};
#if defined(_WIN32)
    localtime_s(&tmv, &t);
#else
    localtime_r(&t, &tmv);
#endif
    char buf[64];
    std::strftime(buf, sizeof(buf), "tideline_%Y%m%d_%H%M%S.png", &tmv);
    return std::string(buf);
}

bool logContains(const Console& c, const std::string& needle, int fromLine = 0){
    for(int i = std::max(0, fromLine); i < (int)c.log.size(); ++i){
        if(c.log[(size_t)i].find(needle) != std::string::npos) return true;
    }
    return false;
}

// Labels are UI only. The physics uses mass, cell composition and contact state.
static const char* organName(int shape){
    using Shape = phys::fol::LeafShape;
    switch(Shape(shape)){
        case Shape::FlowerCluster: return "flowers";
        case Shape::SeedHead: return "seed head";
        case Shape::SedgeSpike: return "sedge spike";
        case Shape::CoconutCluster: return "coconuts";
        case Shape::PineCone: return "pine cone";
        default: return "plant matter";
    }
}

static uint8_t acousticSurfaceKindCb(void* user, float x, float z) {
    World* w = (World*)user;
    if(!w) return 0;
    float tide = Params::I().getf("ocean.tide", 0.0f);
    float h = w->heightAt(x, z);
    if(tide - h > 0.015f) return 4; // water
    int mi = w->materialIndexAt(x, z);
    if(mi == MAT_CLIFF || mi == MAT_GRANITE || mi == MAT_SANDSTONE ||
       mi == MAT_BASALT || mi == MAT_GNEISS) return 2;
    if(mi == MAT_DUNE_SAND || w->slope(x, z) > 0.55f) return 3;
    if(mi == MAT_GRAVEL) return 2;
    // damp/wet foreshore band just above the still water line
    return (h - tide < 0.22f) ? 1 : 0;
}

static float acousticHeightCb(void* user, float x, float z) {
    return ((World*)user)->heightAt(x, z);
}

struct AppCtx {
    CameraState* cam = nullptr;
    float fps = 0.0f;
    double frameMs = 0.0;
    int W = 0, H = 0;
    const char* presetName = "";
    double simTime = 0.0;
    bool walkMode = false;
};

std::string camInfoHook(void* u){
    auto* c = (AppCtx*)u;
    if(!c || !c->cam) return "cam: unavailable";
    char b[192];
    snprintf(b, sizeof(b), "pos %.2f %.2f %.2f  yaw %.2f  pitch %.2f  fov %.1f  %s",
             (double)c->cam->pos.x, (double)c->cam->pos.y, (double)c->cam->pos.z,
             (double)c->cam->yawDeg, (double)c->cam->pitchDeg, (double)c->cam->fovDeg,
             c->walkMode ? "walk" : "fly");
    return std::string(b);
}

std::string fpsInfoHook(void* u){
    auto* c = (AppCtx*)u;
    if(!c) return "fps: unavailable";
    char b[160];
    snprintf(b, sizeof(b), "fps %.1f  frame %.2f ms  %dx%d  preset %s  simT %.2f s",
             (double)c->fps, c->frameMs, c->W, c->H, c->presetName ? c->presetName : "?", c->simTime);
    return std::string(b);
}

struct Selftest {
    bool active = false;
    std::string dir;
    int pass = 0, fail = 0;
    std::vector<std::string> lines;
    std::vector<std::string> shots;

    // scripted state
    V3 pos0{}; bool havePos0 = false;
    float yaw0 = 0.0f; bool haveYaw0 = false;
    int logStart = 0;
    size_t presentedBeforeMin = 0;
    bool minSeen = false;
    float yawCap0 = 0.0f; bool haveYawCap0 = false;
    bool quitViaConsole = false;
    int quitFrame = -1;
    bool resizedChecked = false;

    void check(bool cond, const char* name, const std::string& detail){
        if(cond){ ++pass; } else { ++fail; }
        char head[256];
        snprintf(head, sizeof(head), "[selftest] %s %s", cond ? "PASS" : "FAIL", name);
        printf("%s%s%s\n", head, detail.empty() ? "" : " | ", detail.c_str());
        fflush(stdout);
        lines.push_back(std::string(head) + (detail.empty() ? "" : " | " + detail));
    }

    bool writeReport(const std::string& extra) const {
        if(dir.empty()) return false;
        std::string path = dir + "/selftest_report.txt";
        std::ofstream f(path.c_str(), std::ios::out | std::ios::trunc);
        if(!f) return false;
        f << "Tideline Engine selftest report\n";
        f << extra << "\n";
        for(const auto& l : lines) f << l << "\n";
        f << "SUMMARY: " << pass << " PASS, " << fail << " FAIL\n";
        for(const auto& s : shots) f << "shot: " << s << "\n";
        return true;
    }
};

} // namespace

int runInteractive(World& world, int presetIdx, const AppOptions& optIn){
    AppOptions opt = optIn;
    Checkpoint local;
    Checkpoint& session = opt.session ? *opt.session : local;
    auto& P = Params::I();
    if(world.presets.empty()){ fprintf(stderr, "[tideline] no camera presets\n"); return 2; }
    if(presetIdx < 1 || presetIdx > (int)world.presets.size()) presetIdx = 1;

    Selftest st;
    st.active = !opt.selftestDir.empty();
    st.dir = opt.selftestDir;
    if(st.active){
        ensureDirRec(st.dir);
        if(opt.maxFrames == 0) opt.maxFrames = 420;
        if(opt.fixedDt <= 0.0) opt.fixedDt = 1.0 / 60.0;
    }
    if(!opt.shotDir.empty()) ensureDirRec(opt.shotDir);
    if(opt.validate){
#if defined(_WIN32)
        SetEnvironmentVariableA("TIDELINE_VALIDATION", "1");
#endif
    }

    CameraState cam;
    auto applyPreset = [&](int idx){
        if(idx < 1) idx = 1;
        if(idx > (int)world.presets.size()) idx = (int)world.presets.size();
        presetIdx = idx;
        const auto& pre = world.presets[(size_t)idx - 1];
        cam.pos = V3{ pre.x, world.heightAt(pre.x, pre.z) + pre.eyeHeight, pre.z };
        cam.yawDeg = pre.yawDeg; cam.pitchDeg = pre.pitchDeg; cam.fovDeg = pre.fovDeg;
        P.set("sun.elevation", pre.sunElDeg, false);
        P.set("sun.azimuth", pre.sunAzDeg, false);
        P.set("render.fov", pre.fovDeg, false);
    };
    double initialElevation=P.get("sun.elevation");
    double initialAzimuth=P.get("sun.azimuth");
    applyPreset(presetIdx);
    P.set("sun.elevation",initialElevation);
    P.set("sun.azimuth",initialAzimuth);
    if(opt.camOverride){
        cam.pos = opt.camPos; cam.yawDeg = opt.camYaw; cam.pitchDeg = opt.camPitch;
        if(session.coast.active()) cam.fovDeg=session.fov;
    }

    // Apply the pack and command overrides before the first allocation, plant
    // generation and present-mode selection, just as in the capture path.
    if(!opt.execCmds.empty()){
        std::vector<std::string> cmds;
        splitCmds(opt.execCmds,cmds);
        for(auto& c : cmds){
            std::string out=P.exec(c);
            fprintf(stderr,"> %s\n%s\n",c.c_str(),out.c_str());
        }
    }

    InputState in;
    WindowDesc wd;
    wd.width = opt.width; wd.height = opt.height;
    wd.title = L"Tideline Engine";
    Window* win = windowCreate(wd, &in);
    if(!win){ fprintf(stderr, "[tideline] failed to create window\n"); return 2; }

    // Resolve initial client size (physical pixels). windowCreate clamps huge requests to the
    // desktop work area; if the user explicitly asked for a large canvas (e.g. --width 3840
    // --height 2160) force the real client size so the swapchain and shaders run at 4K.
    int initW = opt.width, initH = opt.height;
    {
        int cw = 0, ch = 0;
        windowClientSize(win, cw, ch);
        bool wantLarge = (opt.width >= 2560 || opt.height >= 1440) && opt.width <= 7680 && opt.height <= 4320;
        if(wantLarge && (cw != opt.width || ch != opt.height)){
            windowResizeClient(win, opt.width, opt.height);
            windowPumpMessages(win);
            in.resized = false;
            windowClientSize(win, cw, ch);
            SetWindowPos((HWND)windowNativeHandle(win), nullptr, 0, 0, 0, 0, SWP_NOSIZE | SWP_NOZORDER | SWP_NOACTIVATE);
            fprintf(stderr, "[tideline] forced client size %dx%d for requested %dx%d\n", cw, ch, opt.width, opt.height);
        }
        if(cw >= 32 && ch >= 32){ initW = cw; initH = ch; }
        in.clientW = initW; in.clientH = initH;
    }

    Gpu gpu;
    // Negotiate the optional device features once. Geometry and pipelines
    // stay unallocated until the viewer requests ray queries.
    if(!gpu.init(true, windowNativeHandle(win), opt.gpuFilter.empty() ? nullptr : opt.gpuFilter.c_str(), opt.validate,true)){
        fprintf(stderr, "[tideline] GPU init failed (surface/window)\n");
        windowDestroy(win);
        return 2;
    }

    Renderer renderer;
    if(!renderer.init(gpu, world, initW, initH, "", false)){
        fprintf(stderr, "[tideline] renderer init failed\n");
        gpu.shutdown();
        windowDestroy(win);
        return 3;
    }
    P.onSet([&](const std::string& path, double){
        if(path.rfind("sun.", 0) == 0 || path.rfind("sky.", 0) == 0) renderer.skyDirty = true;
        // Shadow targets are checked once per frame after slider release.
    });
    renderer.preferNoVsync = opt.noVsync || P.getf("window.vsync", 1.0f) < 0.5f;
    if(!renderer.initSwapchain(gpu.surface, initW, initH)){
        fprintf(stderr, "[tideline] swapchain init failed\n");
        renderer.shutdown(); gpu.shutdown(); windowDestroy(win);
        return 3;
    }
    in.clientW = renderer.W; in.clientH = renderer.H;

    UiImage ui;
    auto uiAlloc = [&](int w, int h){
        if(w < 1) w = 1;
        if(h < 1) h = 1;
        ui.w = w; ui.h = h;
        ui.pixels.assign((size_t)w * (size_t)h * 4u, 0);
        ui.dirty = true;
    };
    uiAlloc(renderer.W, renderer.H);
    renderer.uiImage = &ui;

    Console console;
    CameraCtl ctl;
    ctl.resetFromParams(P);
    SettingsGui gui;
    gui.raySupported=gpu.hasRayQuery;
    double stepAccum = 0.0;
    double stepCooldown = 0.0;
    bool stepFoot = false;
    consoleAppend(console, "Tideline Engine ready.  F1 settings   ~ console   F12 screenshot   F walk   Esc release/quit",
                  consoleCols(ui));

    if(opt.loaded && !renderer.restoreTerrain(session)){
        fprintf(stderr,"Could not restore terrain edits.\n");
        renderer.shutdown(); gpu.shutdown(); windowDestroy(win);
        return 4;
    }
    const double startTime = opt.loaded ? session.time : world.presets[(size_t)presetIdx - 1].time - 3.0;
    renderer.initSwash(opt.simInit, P.getf("ocean.tide", 0.0), startTime);
    {
        for(int i = 0; i < opt.warmup; ++i){
            double tw = startTime + i * (1.0 / 30.0);
            renderer.simParticles(cam, tw, 1.0f / 30.0f);
            renderer.stepSwash(tw, 1.0f / 30.0f);
        }
    }
    double tSim = startTime + opt.warmup / 30.0 + 0.016;
    if(opt.loaded){
        if(!renderer.restoreSession(session)){
            renderer.shutdown(); gpu.shutdown(); windowDestroy(win);
            return 4;
        }
        tSim=session.time;
    }
    for(auto stop:opt.route) if(!renderer.travelTo(cam,session,stop[0],stop[1])){
        fprintf(stderr,"Could not visit %.9f %.9f. No save written.\n",stop[0],stop[1]);
        renderer.shutdown(); gpu.shutdown(); windowDestroy(win);
        return 4;
    }
    windowSetTitle(win, "Tideline Engine");
    consoleAppend(console, "physics: PhysicsEngine/CoastalSim (384x240, engine-owned) drives live scene snapshots", consoleCols(ui));

    // Procedural audio pillar: math-synthesized runtime sound fed by wind/camera/swash stats.
    AudioEngine audio;
    double lastThunderTime = -1e30;
    bool audioOk = audio.init(48000u);
    if(audioOk){
        audio.start();
        fprintf(stderr, "[audio] %s (device=%d running=%d)", audio.statusMessage(),
                (int)audio.isDeviceActive(), (int)audio.isRunning());
        fputc(10, stderr);
        std::string msg = std::string("audio: ") + audio.statusMessage();
        consoleAppend(console, msg, consoleCols(ui));
    } else {
        fprintf(stderr, "[audio] init failed - running silent");
        fputc(10, stderr);
    }
    // The BVH uses the same triangles and material IDs as the uploaded rocks.
    AcousticScene acScene;
    acScene.waterUser = &renderer;
    acScene.waterAt = [](void* p,float x,float z){ return static_cast<Renderer*>(p)->surfWaterAt(x,z); };
    acScene.heightUser = &world;
    acScene.heightAt = acousticHeightCb;
    acScene.rockMesh = &renderer.rockAudioMesh;
    acScene.surfaceKindAt = acousticSurfaceKindCb;
    acScene.surfaceUser = &world;
    double acousticTimer = 0.0;
    float acousticFoamProxy = 0.15f;
    float acousticWindProxy = P.getf("wind.speed", 4.5f);
    {
        float swell0 = std::max(0.0f, P.getf("ocean.swell", 1.0f));
        float amp0 = std::max(0.0f, P.getf("swash.inflow.amp", 0.235f));
        float wE0 = clampf(0.45f * swell0 * (amp0 / 0.235f) + 0.12f * (acousticWindProxy / 4.5f), 0.05f, 1.5f);
        acousticFoamProxy = clampf(0.22f * wE0, 0.0f, 1.0f);
    }
    LivePhysicsRuntime livePhysics;
    bool liveOk = livePhysics.init();
    auto localHumidity=[&](){
        const float setting=P.getf("weather.humidity",-1);
        if(setting>=0) return setting;
        return renderer.weatherCoupled() ? float(renderer.atmosphere().now.humidity) : 0.62f;
    };
    if(liveOk) consoleAppend(console, "physics live: " + livePhysics.status, consoleCols(ui));
    auto refreshAcousticScene = [&](){
        if(!audioOk) return;
        if(!acScene.moving) acScene.moving=renderer.acousticMotion(float(tSim));
        const float tide = P.getf("ocean.tide", 0.0f);
        acScene.seaLevel = tide;
        acScene.airTempC = renderer.precipitationNow().airTempC;
        acScene.humidity = 100.0f*localHumidity();
        float swell = std::max(0.0f, P.getf("ocean.swell", 1.0f));
        float amp = std::max(0.0f, P.getf("swash.inflow.amp", 0.235f));
        float windSpeed = acousticWindProxy;
        // Sea-state inputs for rough-water coherent reflection and underwater bubble loss.
        acScene.waveRmsHeight = clampf(0.018f + 0.035f * std::max(0.25f, swell) * (0.55f + 0.45f * amp / 0.235f)
                                       + 0.0045f * windSpeed, 0.008f, 0.45f);
        acScene.windSpeed = windSpeed;
        acScene.foam = clampf(acousticFoamProxy, 0.0f, 1.5f);
        float strength = clampf((0.55f + 0.45f * amp / 0.235f) * std::max(0.25f, swell), 0.25f, 2.2f);
        acScene.listenerDepthM = renderer.cameraUnderwater() ? renderer.cameraUnderDepth() : 0.0f;
        acScene.listenerWater = renderer.surfWaterAt(cam.pos.x,cam.pos.z);
        acScene.surfSourceCount = 0;
        // find shoreline crossings (terrain height == tide) for x samples near the listener
        static const float xOffs[9] = { -72.0f, -50.0f, -32.0f, -16.0f, 0.0f, 16.0f, 32.0f, 50.0f, 72.0f };
        struct Cand { float d2; SurfSource s; };
        Cand cands[9]; int nc = 0;
        for(float xo : xOffs){
            float x = cam.pos.x + xo;
            // scan z range around camera for first sea->land crossing
            float z0 = cam.pos.z - 80.0f, z1 = cam.pos.z + 80.0f;
            float prevZ = z0, prevH = world.heightAt(x, z0);
            for(float z = z0 + 2.0f; z <= z1; z += 2.0f){
                float h = world.heightAt(x, z);
                if((prevH - tide) * (h - tide) <= 0.0f){
                    // bisect 6 steps
                    float a = prevZ, b = z;
                    for(int k=0;k<6;k++){ float m = 0.5f*(a+b); if((world.heightAt(x,a)-tide)*(world.heightAt(x,m)-tide)<=0.0f) b=m; else a=m; }
                    float zs = 0.5f*(a+b);
                    float dx = x - cam.pos.x, dz = zs - cam.pos.z;
                    float d2 = dx*dx + dz*dz;
                    if(d2 < 170.0f*170.0f && nc < 9){
                        SurfSource ss; ss.x = x; ss.y = tide; ss.z = zs;
                        // nearer breakers slightly stronger; outer sources weight down
                        ss.strength = strength * (0.65f + 0.35f / (1.0f + std::sqrt(d2) * 0.02f));
                        ss.water = renderer.surfWaterAt(x,zs);
                        ss.activity = sampleShoreAudio(renderer.shoreAudioTiles(), x, zs).activity;
                        cands[nc].d2 = d2; cands[nc].s = ss; ++nc;
                    }
                    break;
                }
                prevZ = z; prevH = h;
            }
        }
        // sort by distance and keep at most 6
        for(int i=0;i<nc;i++) for(int j=i+1;j<nc;j++) if(cands[j].d2 < cands[i].d2){ Cand t = cands[i]; cands[i] = cands[j]; cands[j] = t; }
        for(int i=0;i<nc && acScene.surfSourceCount < 6;i++) acScene.surfSources[acScene.surfSourceCount++] = cands[i].s;
        tl::blendOffshoreSurf(acScene,cam.pos.x,cam.pos.z,radians(cam.yawDeg),strength);
        float lp[3] = { cam.pos.x, cam.pos.y, cam.pos.z };
        audio.updateAcousticScene(acScene, lp, radians(cam.yawDeg));
    };
    refreshAcousticScene();

    // Shot naming.
    int shotCounter = 0;
    auto nextShotPath = [&]() -> std::string {
        if(st.active){
            ++shotCounter;
            return st.dir + "/selftest_shot_" + std::to_string(shotCounter) + ".png";
        }
        return opt.shotDir.empty() ? timestampName() : (opt.shotDir + "/" + timestampName());
    };

    AppCtx ctx;
    ctx.cam = &cam;
    ctx.W = renderer.W; ctx.H = renderer.H;
    ctx.presetName = world.presets[(size_t)presetIdx - 1].name.c_str();
    ctx.walkMode = ctl.walkMode;
    ConsoleHooks hooks;
    hooks.camInfo = camInfoHook;
    hooks.fpsInfo = fpsInfoHook;
    hooks.user = &ctx;

    windowSetTitle(win, "Tideline Engine");

    using Clock = std::chrono::steady_clock;
    auto tPrev = Clock::now();
    auto frameStart = tPrev;
    uint64_t frame = 0, framesPresented = 0;
    int presentErrors = 0, outOfDateEvents = 0, resizeFails = 0;
    int screenshotCount = 0;
    double fpsDisplay = 60.0, msDisplay = 16.7;
    double titleT = 0.0, statT = 0.0, frameTimeSumMs = 0.0;
    std::string pendingShot;
    std::string lastHudLine, lastConsoleSig, lastConsoleInput;
    bool lastHudOnly = false, lastCaptured = false;
    bool fatal = false;
    bool audioStatusLogged = false;
    double lastEscTime = -10.0;

    auto& player=session.player;
    auto saveSession=[&](){
        const std::string path=opt.savePath.empty() ? "tideline.sav" : opt.savePath;
        bool ok=renderer.captureSession(session,cam,tSim) && session.save(path);
        consoleSetStatus(console,ok ? "Saved "+path : "Cannot save "+path);
        fprintf(stderr,"[save] %s %s\n",ok ? "saved" : "failed",path.c_str());
        return ok;
    };
    bool selftestJump = false;
    bool packOpen=false;
    Supplies supplies;
    double packRefresh=0;
    int packPreset=0;
    std::string walkHint;
    auto hudStatus = [&]() {
        return console.status.empty() && ctl.walkMode && !gui.open && !console.open
            ? walkHint.c_str() : console.status.c_str();
    };
    auto redrawUi = [&](bool hudOnly){
        UiCanvas cv;
        cv.begin(ui, !session.survival && !ui.dirty && hudOnly && lastHudOnly && lastCaptured == in.mouseCaptured);
        lastHudOnly = hudOnly;
        lastCaptured = in.mouseCaptured;
        if(console.open) consoleDraw(ui, console);
        HudInfo hud;
        hud.fps = (float)fpsDisplay;
        hud.frameMs = msDisplay;
        hud.simTime = tSim;
        hud.camPos = cam.pos;
        hud.yawDeg = cam.yawDeg; hud.pitchDeg = cam.pitchDeg; hud.fovDeg = cam.fovDeg;
        hud.walkMode = ctl.walkMode; hud.captured = in.mouseCaptured;
        hud.W = ui.w; hud.H = ui.h;
        hud.presetName = world.presets[(size_t)presetIdx - 1].name.c_str();
        hud.status = hudStatus();
        if(gui.open) settingsDraw(ui, gui);
        else if(!session.survival) drawHud(ui,hud);
        else if(!console.open && hud.status && *hud.status)
            cv.textShadow(16,std::max(0,ui.h-32),ui.w>=1000 ? 2 : 1,hud.status,247,237,204);
        if(packOpen && !console.open && !gui.open) drawSupplies(cv,supplies);
        ui.dirty = true;
    };

    bool settingsShown = false;
    auto lastPresent = tPrev;
    uint64_t statFrames = 0;
    while(true){
        auto now = Clock::now();
        double dtReal = std::chrono::duration<double>(now - tPrev).count();
        tPrev = now;
        if(dtReal < 0.0) dtReal = 0.0;
        if(dtReal > 0.25) dtReal = 0.25;
        if(dtReal <= 1e-6) dtReal = 1.0 / 60.0;

        windowPumpMessages(win);

        // ---------------- selftest injection (before processing) ----------------
        if(st.active){
            const int f = (int)frame;
            auto key = [&](int vk, bool down){ windowInjectKey(win, vk, down); };
            auto chars = [&](const char* s){ for(const char* p = s; *p; ++p) windowInjectChar(win, (unsigned char)*p); };
            if(f == 1) key('W', true);
            if(f >= 2 && f <= 39) windowInjectMouseDelta(win, +6, 0);
            if(f == 40) key('W', false);
            if(f == 45) key(0xC0, true);            // backtick down (open console)
            if(f == 46) key(0xC0, false);
            if(f == 50) chars("set swash.inflow.amp 0.1");
            if(f == 52) windowInjectChar(win, 13);
            if(f == 55) chars("get swash.inflow.amp");
            if(f == 57) windowInjectChar(win, 13);
            if(f == 60) chars("cam");
            if(f == 62) windowInjectChar(win, 13);
            if(f == 65) chars("set swash.inflow.amp 0.32");
            if(f == 67) windowInjectChar(win, 13);
            if(f == 70) key(VK_F12, true);
            if(f == 71) key(VK_F12, false);
            if(f == 78) key(0xC0, true);            // close console
            if(f == 79) key(0xC0, false);
            if(f == 84){ windowSetMouseCaptured(win, true); in.mouseDX = in.mouseDY = 0; }
            if(f == 86 || f == 87) in.mouseDX = in.mouseDY = 0;   // discard WM_INPUT warp event from cursor centring
            if(f >= 88 && f <= 104) windowInjectMouseDelta(win, +10, 0);
            if(f == 106) windowSetMouseCaptured(win, false);
            if(f == 112) key(VK_F12, true);         // clean scene screenshot
            if(f == 113) key(VK_F12, false);
            if(f == 120) windowResizeClient(win, 1024, 600);
            if(f == 132){ st.presentedBeforeMin = framesPresented; windowMinimize(win, true); }
            if(f == 144) windowMinimize(win, false);
            if(f > 144 && f <= 158 && in.minimized) windowMinimize(win, false);
            if(f == 161) key(VK_F1, true);
            if(f >= 163 && f <= 168) windowInjectMouseMove(win, 250, 77);
            if(f == 163){ key(VK_F1, false); windowInjectMouseButton(win, true); }
            if(f == 164) windowInjectMouseButton(win, false);
            if(f == 165) key(VK_F12, true);
            if(f == 166) key(VK_F12, false);
            if(f == 170) key(VK_F1, true);
            if(f == 172) key(VK_F1, false);
            if(f == 176) key('F', true);
            if(f == 177) key('F', false);
            if(f == 178) key('W', true);
            if(f == 190) key(VK_SPACE, true);
            if(f == 191) key(VK_SPACE, false);
            if(f == 238) key('W', false);
            if(f == 212){ packPreset=presetIdx; key('I',true); }
            if(f == 213) key('I',false);
            if(f == 215) key('1',true);
            if(f == 216) key('1',false);
            if(f == 219) pendingShot=st.dir+"/selftest_pack.png";
            if(f == 222) key(VK_ESCAPE,true);
            if(f == 223) key(VK_ESCAPE,false);
            if(f == 240) key(VK_F12, true);         // scene with footprints after walking
            if(f == 241) key(VK_F12, false);
            if(f == 246) key(0xC0, true);           // reopen console for fps + quit
            if(f == 248) key(0xC0, false);
            if(f == 252) chars("fps");
            if(f == 254) windowInjectChar(win, 13);
            if(f == 258) chars("quit");
            if(f == 260) windowInjectChar(win, 13);
            // Safety: if a late/duplicate WM_SIZE leaves minimized latched after the restore test,
            // clear it so later scripted frames still execute (selftest only).
            if(f >= 160 && in.minimized){ windowMinimize(win, false); in.minimized = false; }
        }

        if(in.quitRequested) break;
        if(audioOk && !audioStatusLogged && frame >= 60){
            audioStatusLogged = true;
            fprintf(stderr, "[audio] live: %s (device=%d running=%d) surfSrc=%d taps=%d rt60=%.2fs", audio.statusMessage(), (int)audio.isDeviceActive(), (int)audio.isRunning(), audio.acousticSurfCount(), audio.acousticTapCount(), (double)audio.acousticRt60());
            fputc(10, stderr);
        }

        // Apply the F1 request here so endFrame cannot discard the WM_SIZE edge.
        if(gui.requestedPreset >= 0){
            const auto& size = resolutions[gui.requestedPreset];
            gui.requestedPreset = -1;
            windowResizeClient(win, size.width, size.height);
        }
        // Resize / out-of-date swapchain handling
        if(in.resized || renderer.swapchainOutOfDate()){
            in.resized = false;
            if(!in.minimized && in.clientW >= 32 && in.clientH >= 32){
                renderer.preferNoVsync = opt.noVsync || P.getf("window.vsync", 1.0f) < 0.5f;
                if(!renderer.resizeSwapchain(in.clientW, in.clientH)){
                    ++resizeFails; ++outOfDateEvents;
                    fprintf(stderr, "[tideline] resizeSwapchain(%d,%d) failed (%d)\n", in.clientW, in.clientH, resizeFails);
                    if(resizeFails >= 4){ fatal = true; break; }
                    std::this_thread::sleep_for(std::chrono::milliseconds(30));
                } else {
                    resizeFails = 0;
                    if(ui.w != renderer.W || ui.h != renderer.H) uiAlloc(renderer.W, renderer.H);
                }
            }
        }
        if(in.minimized || in.clientW < 32 || in.clientH < 32){
            if(st.active){
                st.minSeen = true;
                // Selftest: Windows may defer the restore animation under GPU load; keep retrying
                // restore until WM_SIZE clears minimized so later scripted frames still run.
                if(frame >= 144 && frame <= 160) windowMinimize(win, false);
                if(frame >= 150 && frame <= 160 && in.clientW >= 32) windowResizeClient(win, 1024, 600);
            }
            consoleTick(console, dtReal);
            in.endFrame();
            ++frame;
            if(opt.maxFrames && (int)frame >= opt.maxFrames) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(8));
            lastPresent = Clock::now();
            continue;
        }

        float dtSim = (float)(opt.fixedDt > 0.0
            ? opt.fixedDt
            : std::min(std::max(dtReal, 1.0 / 240.0), (double)P.getf("sim.maxDt", 0.0333333)) * P.getf("sim.timeScale", 1.0));
        if(dtSim < 0.0f) dtSim = 0.0f;

        // ---------------- input: settings GUI / console / camera ----------------
        if(in.keyPressed[VK_F1]){
            packOpen=false;
            if(gui.open){
                settingsOpen(gui, false, in);
                in.clearAll();
            } else {
                if(console.open) consoleOpen(console, false, in);
                windowSetMouseCaptured(win, false);
                settingsOpen(gui, true, in);
                in.clearAll();
            }
        }
        if(!gui.open && in.keyPressed[0xC0]){   // `~`
            packOpen=false;
            bool opening = !console.open;
            consoleOpen(console, opening, in);
            if(opening){
                windowSetMouseCaptured(win, false);
                in.clearAll();
            }
        }

        if(in.keyPressed[VK_F5] && !console.open && !gui.open) saveSession();
        if(in.keyPressed[VK_F6] && !console.open && !gui.open)
            consoleSetStatus(console,exportPack("tideline.pack",P) ? "Exported tideline.pack" : "Cannot export pack");
        if(in.keyPressed[VK_F12]) pendingShot = nextShotPath();

        const auto precip=renderer.precipitationNow();
        bool campStepped=false;
        float footImp = 0.0f;
        if(gui.open){
            if(in.keyPressed[VK_ESCAPE]){ settingsOpen(gui, false, in); in.clearAll(); }
            else {
                const auto prev = gui;
                const bool changed = settingsUpdate(gui, in, ui, dtReal);
                // The panel includes the pointer. A stationary drag has no
                // visual changes. Parameter callbacks invalidate the sky.
                gui.dirty = changed || gui.dragIndex != prev.dragIndex || gui.scroll != prev.scroll ||
                            gui.mouseHasPos != prev.mouseHasPos || gui.mouseX != prev.mouseX ||
                            gui.mouseY != prev.mouseY || gui.hoverRow != prev.hoverRow;
                if(gui.requestScreenshot){ pendingShot = nextShotPath(); gui.requestScreenshot = false; }
                if(gui.requestQuit){ in.quitRequested = true; gui.requestQuit = false; }
            }
            consoleTick(console, dtReal);
        } else if(console.open){
            std::string submitted;
            ConsoleAction act;
            if(consoleEdit(console, in, dtReal, consoleCols(ui), submitted)){
                act = consoleExec(console, submitted, consoleCols(ui), &hooks);
            }
            if(act.quit){
                if(st.active) st.check(logContains(console, "quitting", st.logStart), "console_quit", "quit command accepted");
                st.quitViaConsole = true; st.quitFrame = (int)frame; in.quitRequested = true;
            }
            if(act.screenshot){ pendingShot = nextShotPath(); }
        } else {
            consoleTick(console, dtReal);
            if(in.keyPressed['I'] && ctl.walkMode){
                packOpen=!packOpen;
                packRefresh=0;
            }
            if(in.keyPressed[VK_ESCAPE] && packOpen){
                packOpen=false;
                in.keyPressed[VK_ESCAPE]=false;
            } else if(in.keyPressed[VK_ESCAPE]){
                if(in.mouseCaptured){ windowSetMouseCaptured(win, false); in.clearAll(); }
                else {
                    const double nowT = std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
                    if(nowT - lastEscTime < 0.75){ in.quitRequested = true; }
                    else {
                        lastEscTime = nowT;
                        consoleSetStatus(console, "Esc: mouse released (press Esc again to quit)");
                        in.clearAll();
                    }
                }
            }
            if(in.keyPressed[0x45]){ // E: harvest nearby flower / seed head / coconut / pine cone
                int hv = renderer.harvestNear(cam.pos.x, cam.pos.z, ctl.vel.x, ctl.vel.z);
                if(hv >= 0) consoleSetStatus(console, std::string("Detached ") + organName(hv) +
                    (ctl.walkMode ? "  |  G to lift after landing" : "  |  F walk, then G to lift"));
                else consoleSetStatus(console, "nothing ripe within reach");
            }
            for(int k = 0; !packOpen && k < 4; ++k){
                if(!session.survival && in.keyPressed['1' + k] && k < (int)world.presets.size()){
                    applyPreset(k + 1);
                    ctx.presetName = world.presets[(size_t)presetIdx - 1].name.c_str();
                    consoleSetStatus(console, std::string("preset: ") + ctx.presetName);
                }
            }
            // Use actual displacement after camera clamping. Preset changes and
            // free flight do not spend reserves or advance the walk simulation.
            if(session.survival){
                in.keyPressed['F']=false;
                P.set("camera.walkMode",1);
            }
            const float oldYaw=cam.yawDeg;
            session.time=tSim;
            if(renderer.streamPlanet(cam,&session)){
                // Transport both fly and walk momentum through the basis
                // change. Keep jump buffering and the vertical contact clock.
                const double delta=radians(cam.yawDeg-oldYaw);
                auto rotate=[&](auto& v){
                    const double x=v.x,z=v.z;
                    v.x=x*std::cos(delta)-z*std::sin(delta);
                    v.z=x*std::sin(delta)+z*std::cos(delta);
                };
                rotate(ctl.vel);
                rotate(ctl.walker.velocity);
                ctl.walker.feet.x=cam.pos.x;
                ctl.walker.feet.z=cam.pos.z;
                ctx.presetName=world.presets[size_t(presetIdx)-1].name.c_str();
                consoleSetStatus(console,world.surfaceMode() ? world.site.biome : "Entered a new coastal sector");
            }
            if(packOpen){
                for(int key=1;key<=8;++key) if(in.keyPressed['0'+key]){
                    consoleSetStatus(console,renderer.useProvision(session,cam,key));
                    packRefresh=0;
                    break;
                }
            }
            if(ctl.walkMode || !session.survival){
                for(char key:std::string_view("QBHLJKNVM")) if(in.keyPressed[int(key)]){
                    consoleSetStatus(console,key=='M' ? renderer.strikeRock(session,cam) :
                                     renderer.useTool(session,cam,key=='V' ? 'R' : key));
                    packRefresh=0;
                    break;
                }
            }
            using Player = phys::Player;
            auto& parts = renderer.harvestedParts();
            auto* held = Player::held(parts);
            V3 start = cam.pos;
            auto startSurface = renderer.surfaceAt(start.x,start.z);
            const double payload=session.work.load()+renderer.carriedOrgans()+player.vessel.mass();
            float factor = float(player.speedFactor(payload,startSurface.depth));
            ctl.update(in, dtSim, renderer, cam, P, factor);
            if(!ctl.walkMode) packOpen=false;
            if(!ctl.walkMode && held){
                Player::release(*held,0,0);
                held=nullptr;
                renderer.shadowDirty = true;
            }
            if(ctl.walkMode){
                auto surface = renderer.surfaceAt(cam.pos.x,cam.pos.z);
                phys::PlayerEnvironment env;
                env.airTempC = precip.airTempC;
                env.groundC=surface.surfaceC;
                env.waterC=P.get("ocean.temperatureC",18);
                env.humidity = P.get("weather.humidity",-1);
                if(env.humidity<0) env.humidity=localHumidity();
                env.windSpeed = P.getf("wind.speed",4.5f);
                env.rain = precip.liquid();
                env.depth = std::max(0.0,surface.elevation()-ctl.walker.feet.y);
                env.gravity = P.getf("core.gravity",9.81f);
                renderer.advanceCamp(session,cam,dtSim,env,ctl.walker.feet.y+0.85);
                campStepped=true;
                player.advance(dtSim, std::hypot(cam.pos.x-start.x,cam.pos.z-start.z),
                    surface.bed-startSurface.bed, payload, env);

                V3 forward,right,up;
                World::cameraBasis(cam.yawDeg,cam.pitchDeg,forward,right,up);
                if(in.keyPressed['U']){
                    if(held){
                        held->held=false;
                        held->stowed=true;
                        held=nullptr;
                        consoleSetStatus(console,"Stowed");
                    } else {
                        for(auto it=parts.rbegin();it!=parts.rend();++it) if(it->stowed){
                            it->stowed=false;
                            held=&*it;
                            break;
                        }
                        if(!held) consoleSetStatus(console,"Your pack is empty");
                    }
                }
                auto* nearPart = held ? nullptr : Player::reachable(parts, cam.pos.x, cam.pos.y-ctl.eyeHeight*0.58f,cam.pos.z);
                if(nearPart){
                    V3 toPart{float(nearPart->pos[0])-cam.pos.x,float(nearPart->pos[1])-cam.pos.y,
                              float(nearPart->pos[2])-cam.pos.z};
                    RockMesh::Hit hit;
                    if(renderer.rockAudioMesh.intersect(cam.pos,normalize(toPart),length(toPart)-float(nearPart->radius),hit))
                        nearPart = nullptr;
                }
                if(in.keyPressed['G'] || (held && in.keyPressed['T'])){
                    if(held){
                        const float speed = in.keyPressed['T'] ? float(std::min(12.0,std::sqrt(90.0/held->massKg))) : 1.0f;
                        Player::release(*held, ctl.vel.x + speed*forward.x, ctl.vel.z + speed*forward.z);
                        held->vel[1] = ctl.vel.y + speed*forward.y;
                        held = nullptr;
                    } else if(nearPart){
                        held = nearPart;
                    } else consoleSetStatus(console, "Step closer to a loose object");
                    renderer.shadowDirty = true;
                }
                if(held && !renderer.carry(*held,cam,ctl.vel,player,dtSim)){
                    held=nullptr;
                    consoleSetStatus(console,"Lost my grip");
                }
                if(in.keyPressed['X']){
                    if(!held) consoleSetStatus(console, "G to lift a fallen fruit first");
                    else switch(player.eat(*held)){
                        case Player::Bite::Spoiled: consoleSetStatus(console,"Spoiled food"); break;
                        case Player::Bite::Empty: consoleSetStatus(console, "Only fibre remains  |  G drop"); break;
                        case Player::Bite::Full: consoleSetStatus(console, "Too full to eat"); break;
                        case Player::Bite::Chewing: consoleSetStatus(console, "Still chewing"); break;
                        case Player::Bite::Salty: consoleSetStatus(console, "A salty mouthful"); break;
                        case Player::Bite::Ate: consoleSetStatus(console, "Ate a mouthful"); break;
                    }
                }
                walkHint.clear();
                if(player.illness.severity>.035) walkHint += "Unwell  |  ";
                if(player.chill > 0.55) walkHint += "Shivering  |  ";
                else if(player.wetness > 0.55) walkHint += "Soaked  |  ";
                if(player.fatigue > 0.46) walkHint += "Out of breath  |  ";
                if(player.usableWaterKg() < 0.7) walkHint += "Thirsty  |  ";
                if(player.energyJ < 1.2e6)
                    walkHint += player.pendingEnergyJ()>1.2e6-player.energyJ ? "Digesting  |  " : "Hungry  |  ";
                if(held){
                    walkHint += organName(held->shape);
                    walkHint += held->servingKg() > 1e-8 ? "  |  X eat  G drop" : "  |  G drop";
                } else if(nearPart) {
                    walkHint += "G lift ";
                    walkHint += organName(nearPart->shape);
                } else walkHint += "E harvest  G lift  Shift run";
                float hs = std::sqrt(ctl.vel.x * ctl.vel.x + ctl.vel.z * ctl.vel.z);
                if(held) walkHint += "  T throw  U stow";
                if(!packOpen) walkHint += "  I pack";
                if(session.work.sheltered) walkHint += "  Sheltered";
                if(session.work.warmth>1) walkHint += "  Warm by the fire";
                if(ctl.walker.swimming) walkHint += "  Swimming";
                if(ctl.walker.landingSpeed>1.5 && ctl.walker.grounded){
                    footImp = clampf(float(ctl.walker.landingSpeed/2.0),1.0f,2.0f);
                    stepCooldown = 0.28;
                } else if(ctl.walker.grounded && hs > 0.35f && dtSim > 0.0f){
                    // Human step cadence: stride length grows with speed; cap at ~3.3 steps/s.
                    stepCooldown -= (double)dtSim;
                    if(stepCooldown <= 0.0){
                        double interval = (double)(1.25f / std::max(hs, 0.5f));
                        if(interval < 0.30) interval = 0.30;
                        if(interval > 0.62) interval = 0.62;
                        stepCooldown = interval;
                        stepFoot = !stepFoot; footImp = 1.0f;
                    }
                } else { stepAccum = 0.0; stepCooldown = 0.0; }
            }
            if(!held) renderer.clearGrip();
            if(opt.captureOnClick && !in.mouseCaptured && in.lButton && in.focused){
                windowSetMouseCaptured(win, true);
                in.clearAll();
            }
        }
        if(in.quitRequested) break;

        // Player interaction state (feet world position/velocity/footstep impulse) for pickups,
        // wading wakes, splash particles and sand footprints. Zero while UI panels are open.
        {
            V3 feet = cam.pos;
            V3 pvel{0.0f, 0.0f, 0.0f};
            feet.y = ctl.walkMode ? float(ctl.walker.feet.y) : world.heightAt(cam.pos.x,cam.pos.z);
            float fi = 0.0f;
            if(ctl.walkMode && !gui.open && !console.open){
                float yawR = radians(cam.yawDeg);
                float lat = stepFoot ? 0.15f : -0.15f;
                feet.x += std::cos(yawR) * lat; feet.z += std::sin(yawR) * lat;
                if(ctl.walker.grounded || ctl.walker.swimming) pvel = V3{ctl.vel.x, 0.0f, ctl.vel.z};
                fi = footImp;
            }
            renderer.setPlayerInteraction(feet, pvel, fi);
            if(fi > 0.0f && ctl.walkMode){
                const auto surface = renderer.surfaceAt(feet.x,feet.z);
                float ground = float(surface.bed);
                float sea = float(surface.elevation());
                if(!ctl.walker.onRock && !surface.hard && surface.depth<0.30){
                    renderer.stampFootprint(feet.x, feet.z, radians(cam.yawDeg),
                        std::min(1.0f,0.95f*fi), float(surface.depth>0 ? 0.95 : surface.wetness));
                }
                if(audioOk && audio.isRunning()){
                    // Build the physical substrate contact state at the foot strike:
                    // capillary saturation from tide height, free-water depth from ponding,
                    // gravity-derived impact speed from the step drop and walking cadence.
                    FootstepContact fc;
                    float grav = std::max(P.getf("core.gravity", 9.81f), 0.1f);
                    float hs = std::sqrt(ctl.vel.x * ctl.vel.x + ctl.vel.z * ctl.vel.z);
                    float cadence = std::min(std::max(hs / 5.0f, 0.0f), 1.0f);
                    fc.impactSpeed = std::sqrt(2.0f * grav * 0.085f) * (0.55f + 0.45f * cadence);
                    fc.impactSpeed = std::max(fc.impactSpeed,float(ctl.walker.landingSpeed));
                    fc.effectiveMassKg = 1.1f;
                    fc.contactAreaM2 = 0.009f;
                    fc.pan = stepFoot ? 0.22f : -0.22f;
                    int material = world.materialIndexAt(feet.x, feet.z);
                    AcousticRockMesh::Hit rock;
                    float top = renderer.rockAudioMesh.top() + 0.1f;
                    if(renderer.rockAudioMesh.intersect({feet.x,top,feet.z}, {0,-1,0}, top-ground, rock)){
                        material = rock.material;
                        ground = top - rock.t;
                    }
                    applyShoreContact(fc, world.materialRec(material), {}, ground, sea);
                    fc.moisture = float(surface.depth>0 ? 1 : surface.wetness);
                    fc.compaction = 0.15f+0.55f*fc.moisture;
                    audio.triggerFootstep(fc, 0.72f);
                }
            }
        }

        // ---------------- foliage weather coupling (live physics -> botany engine) ----------------
        {
            phys::fol::FoliageWeather fw;
            auto& FP = Params::I();
            fw.windSpeed = FP.get("wind.speed", 4.5);
            fw.windDirRad = FP.get("wind.angle", 0.0);
            fw.airTempC = precip.airTempC;
            fw.humidity=P.get("weather.humidity",-1);
            if(fw.humidity<0) fw.humidity=localHumidity();
            fw.rainRate = precip.intensity * Precipitation::maxFlux;
            fw.cloudCover = FP.get("sky.clouds", 0.16);
            fw.sunElevationRad = FP.get("sun.elevation", 12.0) * 3.14159265358979323846 / 180.0;
            fw.sunAzimuthRad = FP.get("sun.azimuth", 0.0) * 3.14159265358979323846 / 180.0;
            fw.sunIntensity = FP.get("sun.intensity", 1.0);
            fw.seaLevel = FP.get("ocean.tide", 0.0);
            double hum = fw.humidity;
            fw.soilMoisture = clampf(0.42 + 0.30 * precip.liquid() + 0.18 * hum, 0.06, 1.0);
            fw.saltSpray = clampf(0.035 + 0.010 * fw.windSpeed + 0.05 * std::max(0.0, fw.seaLevel), 0.0, 0.8);
            fw.playerX = cam.pos.x; fw.playerZ = cam.pos.z;
            fw.playerRadius = ctl.walkMode ? 0.60 : 0.0;
            if (ctl.walkMode && ctl.walker.initialized) {
                fw.walkerFeet = ctl.walker.feet;
                fw.walkerHeight = ctl.eyeHeight;
                if (!gui.open && !console.open) fw.walkerVelocity = ctl.walker.velocity;
            }
            float pspd = std::sqrt(ctl.vel.x * ctl.vel.x + ctl.vel.z * ctl.vel.z);
            fw.playerPush = clampf((double)pspd / 2.2, 0.0, 1.8);
            renderer.setFoliageWeather(fw);
            static int folLogCounter = 0;
            ++folLogCounter;
            if(folLogCounter % 120 == 0 && FP.get("perf.log", 1.0) > 0.5){
                fprintf(stderr, "[foliage-live] wind=%.2f temp=%.1fC hum=%.2f rain=%.3f soil=%.2f salt=%.3f",
                        (double)fw.windSpeed, (double)fw.airTempC, (double)fw.humidity, (double)fw.rainRate,
                        (double)fw.soilMoisture, (double)fw.saltSpray);
                fputc(10, stderr);
            }
        }

        // The previous physics step supplies the most energetic collision.
        // Keep water entry on the splash path and localize solid contacts
        // alongside tool and frame events in the same acoustic scene.
        // Batch contacts and propagation against one pose before simulation resumes.
        acScene.moving=nullptr;
        const auto& hit = renderer.lastImpact();
        V3 delta = V3{float(hit.point.x),float(hit.point.y),float(hit.point.z)}-cam.pos;
        const float distance = length(delta);
        double incident = hit.energy()/(1+distance*distance);
        if(audioOk && audio.isRunning() && (incident>0.00025 || !renderer.contacts.pending().empty())){
            V3 f,r,u;
            World::cameraBasis(cam.yawDeg,cam.pitchDeg,f,r,u);
            if(incident>0.00025){
                const auto surface = renderer.surfaceAt(hit.point.x,hit.point.z);
                if(hit.water){
                    FootstepContact c;
                    c.impactSpeed = float(hit.speed);
                    c.effectiveMassKg = float(hit.effectiveMass);
                    c.contactAreaM2 = float(0.15*PI*hit.radius*hit.radius);
                    c.pan = clampf(dot(normalize(delta),r),-1,1);
                    applyShoreContact(c,world.materialRec(hit.material),{},float(surface.bed),float(surface.elevation()));
                    c.moisture=1;
                    audio.triggerFootstep(c,0.7f/(1+distance));
                }else{
                    const bool timber=hit.material==phys::Obstacle::timber;
                    const bool stone=hit.stoneDiameter>0 || (!timber && (uint32_t(world.materialRec(hit.material).p[5].x)&MF_ROCK));
                    renderer.contacts.emit({cam.pos+delta,timber?ContactMaterial::Timber:stone?ContactMaterial::Rock:ContactMaterial::Sand,
                        float(hit.energy()),float(hit.stoneDiameter>0 ? hit.stoneDiameter : 2*hit.radius),
                        surface.depth>0.001 ? 1.0f : float(surface.wetness)});
                }
            }
            if(!renderer.contacts.pending().empty()) acScene.moving=renderer.acousticMotion(float(tSim));
            for(const auto& source:renderer.contacts.pending())
                audio.triggerContact(localContact(acScene,source,cam.pos,r,precip.airTempC));
        }
        renderer.contacts.clear();
        // ---------------- live physics modules (all engine domains) ----------------
        if(liveOk && P.get("physics.live", 1.0) > 0.5){
            const auto& swash = renderer.swashAudioStats();
            livePhysics.humidity=localHumidity();
            livePhysics.airTempC=precip.airTempC;
            livePhysics.pressurePa=renderer.weatherCoupled() ? float(renderer.atmosphere().now.pressure) :
                                   P.getf("weather.pressure",101325);
            livePhysics.step(dtSim,incident,swash.valid ? swash.foam + 0.2*swash.shoreFlow : 0);
        }
        // ---------------- audio physical state feed (per frame)
        if(audioOk){
            float yawR = radians(cam.yawDeg);
            float fwdX = std::sin(yawR), fwdZ = -std::cos(yawR);
            float rgtX = std::cos(yawR), rgtZ = std::sin(yawR);
            float windSpeed = P.getf("wind.speed", 4.5f);
            float wa = P.getf("wind.angle", 0.0f);
            float wX = std::sin(wa) * windSpeed, wZ = std::cos(wa) * windSpeed;
            float wRight = wX * rgtX + wZ * rgtZ;
            float wFwd = wX * fwdX + wZ * fwdZ;
            const SwashAudioStats& ss = renderer.swashAudioStats();
            AudioParams ap;
            ap.windSpeed = windSpeed;
            ap.windDirRel = std::atan2(wRight, wFwd);
            float swell = P.getf("ocean.swell", 1.0f);
            float amp = P.getf("swash.inflow.amp", 0.235f);
            if(ss.valid){
                ap.waveEnergy = ss.waveEnergy;
                ap.shoreFlow = ss.shoreFlow;
                ap.foam = ss.foam;
            } else {
                float wE = std::min(std::max(0.45f * swell * (amp / 0.235f) + 0.12f * (windSpeed / 4.5f), 0.05f), 1.5f);
                ap.waveEnergy = wE;
                ap.shoreFlow = 0.25f * wE;
                ap.foam = std::min(0.9f, 0.22f * wE);
            }
            ap.underwater = renderer.cameraUnderwater() ? 1.0f : 0.0f;
            ap.underwaterDepth = renderer.cameraUnderDepth();
            ap.camVelX = ctl.vel.x * rgtX + ctl.vel.z * rgtZ;
            ap.camVelY = ctl.vel.y;
            ap.camVelZ = ctl.vel.x * fwdX + ctl.vel.z * fwdZ;
            float mv = P.getf("audio.master", 0.8f) * (P.getf("audio.enabled", 1.0f) >= 0.5f ? 1.0f : 0.0f);
            ap.masterVolume = clampf(mv, 0.0f, 1.0f);
            ap.rainIntensity = precip.liquid();
            const auto strike = lightningAt(P, precip, tSim + dtSim);
            if(strike.strength > 0 && strike.time != lastThunderTime){
                lastThunderTime = strike.time;
                const float dx = strike.x - cam.pos.x, dz = strike.z - cam.pos.z;
                const float range = std::max(1.0f, std::hypot(dx, dz));
                const float soundSpeed = 331.3f + 0.606f * precip.airTempC;
                const float delay = range / soundSpeed - float(tSim + dtSim - strike.time);
                audio.triggerThunder(delay, strike.strength * std::min(1.0f, 850.0f / range),
                                     (dx * rgtX + dz * rgtZ) / range);
            }
            audio.updateParams(ap);
            acousticFoamProxy = liveOk ? clampf(0.5f * (ap.foam + livePhysics.acousticFoamCoupling), 0.0f, 1.5f) : ap.foam;
            acousticWindProxy = windSpeed;
            acousticTimer += (double)dtReal;
            if(acousticTimer >= 0.25){
                acousticTimer = 0.0;
                refreshAcousticScene();
            }
        }

        // ---------------- UI overlay redraw ----------------
        ctx.fps = (float)fpsDisplay; ctx.frameMs = msDisplay; ctx.W = renderer.W; ctx.H = renderer.H;
        ctx.simTime = tSim; ctx.walkMode = ctl.walkMode;
        // Keep the full-resolution panel resident until its contents change.
        // The HUD clock and console caret are hidden while settings are open.
        if(gui.open && gui.rayActive!=renderer.rayLightingActive()){
            gui.rayActive=renderer.rayLightingActive();
            gui.dirty=true;
        }
        const bool redrawSettings = gui.open && (ui.dirty || !settingsShown || gui.dirty);
        if(gui.open){
            if(redrawSettings) redrawUi(false);
        } else {
            char hudLine[256];
            snprintf(hudLine, sizeof(hudLine), "%.1f|%dx%d|%d|%s|%d|%d|%.2f|%.2f|%.2f|%.1f|%.1f|%.1f|%s|%s",
                     fpsDisplay, renderer.W, renderer.H, presetIdx, world.presets[(size_t)presetIdx - 1].name.c_str(),
                     (int)ctl.walkMode, (int)in.mouseCaptured,
                     (double)cam.pos.x, (double)cam.pos.y, (double)cam.pos.z,
                     (double)cam.yawDeg, (double)cam.pitchDeg, (double)cam.fovDeg,
                     hudStatus(), console.open ? "C" : "N");
            char sig[256];
            snprintf(sig, sizeof(sig), "%d|%zu|%zu|%d|%zu|%s", (int)console.open, console.input.size(), console.cursor,
                     (int)(console.open && console.blinkOn), console.log.size(), console.status.c_str());
            bool hudOnly = !console.open && !packOpen;
            bool packChanged=false;
            if(packOpen && (packRefresh-=dtReal)<=0){
                const auto next=describeSupplies(session,renderer.campAccess(session,cam,true),renderer.carriedOrgans());
                packChanged=next!=supplies;
                supplies=next;
                packRefresh=.2;
            }
            if(session.survival && !console.open){
                // Survival only draws contextual prompts. Camera movement and
                // console caret blinking must not trigger a full UI upload.
                snprintf(hudLine,sizeof(hudLine),"%s",hudStatus());
                sig[0]=0;
            }
            if(ui.dirty || settingsShown || packChanged || lastHudOnly != hudOnly ||
               lastHudLine != hudLine || lastConsoleSig != sig || lastConsoleInput != console.input){
                redrawUi(hudOnly);
                lastHudLine = hudLine;
                lastConsoleSig = sig;
                lastConsoleInput = console.input;
            }
        }
        settingsShown = gui.open;
        renderer.deferTargetResize = gui.open && gui.dragIndex >= 0;

        if(!campStepped){
            phys::PlayerEnvironment ambient;
            ambient.airTempC=precip.airTempC;
            ambient.rain=precip.liquid();
            ambient.windSpeed=P.get("wind.speed",4.5);
            renderer.advanceCamp(session,cam,dtSim,ambient,ctl.walkMode ? ctl.walker.feet.y+.85 : cam.pos.y);
        }
        renderer.updateFieldwork(session,dtSim);
        // ---------------- present ----------------
        tSim += dtSim;
        renderer.pendingShotPath = pendingShot;
        bool ok = renderer.presentFrame(cam, tSim, dtSim, true);
        renderer.pendingShotPath.clear();
        if(ok){
            // Measure successful presentations on the wall clock. The input
            // delta is clamped to 250 ms, which used to hide slower frames.
            const auto presented = Clock::now();
            const double elapsed = std::chrono::duration<double>(presented - lastPresent).count();
            lastPresent = presented;
            ++framesPresented;
            frameTimeSumMs += elapsed * 1000.0;
            statT += elapsed;
            titleT += elapsed;
            ++statFrames;
            if(!pendingShot.empty()){
                if(renderer.saveScreenshot(pendingShot)){
                    ++screenshotCount;
                    st.shots.push_back(pendingShot);
                    consoleSetStatus(console, "saved " + pendingShot);
                } else {
                    consoleSetStatus(console, "screenshot failed: " + pendingShot);
                }
                pendingShot.clear();
            }
        } else {
            if(renderer.swapchainOutOfDate()){
                ++outOfDateEvents;
                in.resized = true;
            } else {
                ++presentErrors;
                if(presentErrors > 10){ fatal = true; break; }
            }
        }
        if(statT >= 0.2){
            fpsDisplay = statFrames / statT;
            msDisplay = 1000.0 * statT / statFrames;
            statT = 0.0;
            statFrames = 0;
        }
        if(titleT >= 0.25){
            titleT = 0.0;
            char title[160];
            snprintf(title, sizeof(title), "Tideline Engine | %.1f fps | %dx%d output | %dx%d scene | %s",
                     fpsDisplay, renderer.W, renderer.H, renderer.VW, renderer.VH,
                     world.presets[(size_t)presetIdx - 1].name.c_str());
            windowSetTitle(win, title);
        }

        // ---------------- selftest checks after processing ----------------
        if(st.active){
            const int f = (int)frame;
            if(f == 0){
                char d[256];
                snprintf(d, sizeof(d), "device=%s extent=%ux%u format=%d presentMode=%d",
                         gpu.props.deviceName, renderer.swapchainExtent().width, renderer.swapchainExtent().height,
                         (int)renderer.swapchainFormat(), (int)renderer.preferNoVsync);
                bool fmtOk = renderer.swapchainFormat() == VK_FORMAT_B8G8R8A8_UNORM ||
                             renderer.swapchainFormat() == VK_FORMAT_R8G8B8A8_UNORM ||
                             renderer.swapchainFormat() == VK_FORMAT_B8G8R8A8_SRGB ||
                             renderer.swapchainFormat() == VK_FORMAT_R8G8B8A8_SRGB;
                st.check(renderer.hasSwapchain() && renderer.swapchainExtent().width >= 32 &&
                         renderer.swapchainExtent().height >= 32 && fmtOk, "swapchain_ready", d);
                st.check(std::strlen(gpu.props.deviceName) > 0, "gpu_device", std::string(gpu.props.deviceName));
            }
            if(f == 1){ st.pos0 = cam.pos; st.havePos0 = true; }
            if(f == 2){ st.yaw0 = cam.yawDeg; st.haveYaw0 = true; }
            if(f == 42 && st.havePos0 && st.haveYaw0){
                float dist = length(cam.pos - st.pos0);
                float dyaw = cam.yawDeg - st.yaw0;
                char d[192];
                snprintf(d, sizeof(d), "moved=%.2f m yawDelta=%.2f deg framesPresented=%llu",
                         (double)dist, (double)dyaw, (unsigned long long)framesPresented);
                st.check(dist >= 1.0f, "fly_move_wasd", d);
                st.check(std::fabs(dyaw) >= 5.0f, "mouse_look_fly", d);
                st.check(framesPresented >= 30, "present_frames", d);
            }
            if(f == 46){
                st.check(console.open && !in.mouseCaptured, "console_open", "backtick toggled console, mouse released");
                st.logStart = (int)console.log.size();
            }
            if(f == 53){
                double v = P.get("swash.inflow.amp", -1.0);
                char d[128]; snprintf(d, sizeof(d), "swash.inflow.amp=%.4f", v);
                st.check(std::fabs(v - 0.1) < 1e-4 && logContains(console, "swash.inflow.amp", st.logStart), "console_set_param", d);
            }
            if(f == 54) st.logStart = (int)console.log.size();
            if(f == 58){
                bool ok2 = logContains(console, "0.1", st.logStart);
                st.check(ok2, "console_get_param", "get swash.inflow.amp echoed value");
            }
            if(f == 63){
                st.check(logContains(console, "yaw", st.logStart), "console_cam", "cam command printed camera info");
            }
            if(f == 68){
                double v = P.get("swash.inflow.amp", -1.0);
                char d[128]; snprintf(d, sizeof(d), "swash.inflow.amp=%.4f", v);
                st.check(std::fabs(v - 0.32) < 1e-4, "console_restore_param", d);
            }
            if(f == 74){
                std::string p = st.dir + "/selftest_shot_1.png";
                bool ok3 = fileOk(p, 50000);
                st.check(ok3, "screenshot_console_png", p);
            }
            if(f == 81){
                st.check(!console.open, "console_close", "backtick closed console");
            }
            if(f == 88){
                st.check(in.mouseCaptured, "mouse_capture_active", "windowSetMouseCaptured(true) captured raw mouse");
                st.yawCap0 = cam.yawDeg; st.haveYawCap0 = true;
            }
            if(f == 108 && st.haveYawCap0){
                float dyaw = cam.yawDeg - st.yawCap0;
                char d[160];
                snprintf(d, sizeof(d), "captured_delta_yaw=%.2f deg", (double)dyaw);
                st.check(std::fabs(dyaw) >= 6.0f && !in.mouseCaptured, "mouse_capture_look", d);
            }
            if(f == 116){
                std::string p = st.dir + "/selftest_shot_2.png";
                bool ok4 = fileOk(p, 50000);
                st.check(ok4, "screenshot_scene_png", p);
            }
            if(f == 124){
                char d[160];
                snprintf(d, sizeof(d), "renderer=%dx%d extent=%ux%u ui=%dx%d",
                         renderer.W, renderer.H, renderer.swapchainExtent().width, renderer.swapchainExtent().height, ui.w, ui.h);
                st.check(renderer.W == 1024 && renderer.H == 600 &&
                         renderer.swapchainExtent().width == 1024 && renderer.swapchainExtent().height == 600 &&
                         ui.w == 1024 && ui.h == 600, "resize_swapchain", d);
                st.resizedChecked = true;
            }
            if(f == 132) st.presentedBeforeMin = framesPresented;
            if(f >= 133 && f <= 150 && in.minimized) st.minSeen = true;
            if(f == 160){
                char d[160];
                snprintf(d, sizeof(d), "minimized_seen=%d presented_before=%llu after=%llu",
                         (int)st.minSeen, (unsigned long long)st.presentedBeforeMin, (unsigned long long)framesPresented);
                st.check(st.minSeen && framesPresented > st.presentedBeforeMin, "minimize_restore_present", d);
            }
            if(f == 162){
                st.check(gui.open && !in.mouseCaptured, "settings_gui_open", "F1 opened settings panel, mouse released");
            }
            if(f == 164){
                st.check(gui.tab == 1, "settings_tab_click", "mouse click switched settings tab to Water & Sky");
            }
            if(f == 168){
                std::string p = st.dir + "/selftest_shot_3.png";
                st.check(gui.open && fileOk(p, 50000), "screenshot_settings_png", p);
                st.check(gui.open && !redrawSettings, "settings_idle_cache", "stationary settings reused the uploaded panel");
            }
            if(f == 173){
                st.check(!gui.open, "settings_gui_close", "F1 closed settings panel");
            }
            if(f == 177){
                st.check(ctl.walkMode, "walk_mode_toggle", "F toggled walk mode");
            }
            if(f>=190 && f<210 && ctl.walker.velocity.y>0.5) selftestJump = true;
            if(f==213) st.check(packOpen,"pack_open","I opened the walking inventory");
            if(f==220){
                st.check(packOpen && ctl.walkMode && player.vessel.level==1 && presetIdx==packPreset,
                         "pack_craft","1 crafted the bowl and preserved the camera preset");
                st.check(fileOk(st.dir+"/selftest_pack.png",50000),"screenshot_pack","inventory screenshot saved");
            }
            if(f==224) st.check(!packOpen && ctl.walkMode,"pack_close","Escape returned to walking");
            if(f == 239){
                st.check(selftestJump,"physics_jump","grounded Space press produced upward motion");
                st.check(renderer.waterProbeCount()>0 || P.get("physics.gpu",1.0)<0.5,
                         "physics_water","walking consumes the local water field");
                char d[96]; snprintf(d, sizeof(d), "footprint_stamps=%d", renderer.footprintStampCount());
                st.check(renderer.footprintStampCount() > 0, "sand_footprints_stamped", d);
            }
            if(f == 244){
                std::string p = st.dir + "/selftest_shot_4.png";
                st.check(fileOk(p, 50000), "screenshot_after_walk_png", p);
            }
            if(f == 249){
                st.check(console.open, "console_reopen", "backtick reopened console");
                st.logStart = (int)console.log.size();
            }
            if(f == 255){
                st.check(logContains(console, "simT", st.logStart), "console_fps", "fps command output logged");
            }
        }

        in.endFrame();
        ++frame;
        if(opt.maxFrames && (int)frame >= opt.maxFrames) break;
    }

    auto frameEnd = Clock::now();
    double wallS = std::chrono::duration<double>(frameEnd - frameStart).count();
    double avgMs = framesPresented ? (frameTimeSumMs / (double)framesPresented) : 0.0;
    fprintf(stderr, "[tideline] interactive: %llu frames, %llu presented, %d present errors, %d out-of-date, avg %.2f ms, %.1f fps, shots %d\n",
            (unsigned long long)frame, (unsigned long long)framesPresented, presentErrors, outOfDateEvents,
            avgMs, avgMs > 0.0 ? 1000.0 / avgMs : 0.0, screenshotCount);
    fflush(stderr);

    if(st.active){
        char sum[256];
        snprintf(sum, sizeof(sum), "frames=%llu presented=%llu present_errors=%d out_of_date=%d avg_ms=%.2f fps=%.1f shots=%d wall_s=%.2f fatal=%d",
                 (unsigned long long)frame, (unsigned long long)framesPresented, presentErrors, outOfDateEvents,
                 avgMs, avgMs > 0.0 ? 1000.0 / avgMs : 0.0, screenshotCount, wallS, (int)fatal);
        st.check(!fatal, "no_present_errors", std::string("presentErrors=") + std::to_string(presentErrors));
        st.check(st.resizedChecked, "resize_ran", "resize check frame reached");
        st.check(st.quitViaConsole && st.quitFrame > 0 && st.quitFrame < opt.maxFrames - 5, "clean_console_shutdown",
                 std::string("quitFrame=") + std::to_string(st.quitFrame) + " maxFrames=" + std::to_string(opt.maxFrames));
        int finalPass = st.pass + ((st.fail == 0) ? 1 : 0);
        int finalFail = st.fail + ((st.fail == 0) ? 0 : 1);
        if(st.fail == 0){
            ++st.pass;
            printf("[selftest] PASS selftest_overall | all checks passed\n");
            st.lines.push_back("[selftest] PASS selftest_overall | all checks passed");
        } else {
            ++st.fail;
            printf("[selftest] FAIL selftest_overall | FAILED\n");
            st.lines.push_back("[selftest] FAIL selftest_overall | FAILED");
        }
        (void)finalPass; (void)finalFail;
        st.writeReport(std::string(sum) + "\ndevice=" + gpu.props.deviceName + " avgMs=" + std::to_string(avgMs));
        printf("[selftest] SUMMARY %d PASS, %d FAIL (%s)\n", st.pass, st.fail, (st.fail == 0) ? "OK" : "FAILED");
        fflush(stdout);
    }

    if(!fatal && !opt.savePath.empty() && !saveSession()) fatal=true;
    if(audioOk){ audio.stop(); audio.shutdown(); }
    renderer.shutdown();
    gpu.shutdown();
    windowDestroy(win);

    if(fatal) return 4;
    if(st.active && st.fail > 0) return 1;
    return 0;
}

} // namespace tl
