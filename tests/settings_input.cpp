// The 960 x 540 client has a usable settings strip even at the smallest preset.
#include "ui/settings.h"
#include "ui/ui.h"
#include "core/params.h"
#include "core/resolutions.h"
#include "platform/window.h"
#include <cassert>
#include <cstdio>

int main(){
    using namespace tl;
    SettingsGui gui;
    InputState input{};
    UiImage ui;
    ui.w = 960;
    ui.h = 540;
    ui.pixels.resize(ui.w * ui.h * 4);
    auto& params = Params::I();
    params.define("render.upscale", 3, "1", "", 0, 3);
    params.define("render.sharpness", 0, "1", "", 0, 1);
    params.define("render.rayTracing", 0, "1", "", 0, 1);
    params.define("render.rayMiB", 64, "MiB", "", 0, 256);
    params.define("shadow.size", 2048, "px", "", 512, 32768);
    params.define("render.indirect", 3, "1", "", 0, 3);
    params.define("swash.initialWaves", 1, "1", "", 0, 1);
    params.define("weather.regional", 0, "1", "", 0, 1);
    params.define("weather.lightSweeps", 16, "1", "", 0, 64);
    params.define("weather.dropletPhase", 1, "1", "", 0, 1);
    settingsOpen(gui, true, input);
    auto click = [&](int x, int y){
        input.mouseX = x;
        input.mouseY = y;
        input.mouseHasPos = input.keyPressed[1] = input.lButton = true;
        settingsUpdate(gui, input, ui, 0.016);
        input.keyPressed[1] = input.lButton = false;
        settingsUpdate(gui, input, ui, 0.016);
        settingsDraw(ui, gui);
    };
    for(int i = 0; i < (int)resolutions.size(); ++i){
        click(414 + (2*i+1)*265/(2*int(resolutions.size())), 143);
        assert(gui.requestedPreset == i);
        gui.requestedPreset = -1;
    }
    click(497, 199);
    assert(params.get("render.upscale") == 1);
    click(530, 227);
    double sharpness = params.get("render.sharpness");
    assert(sharpness > 0.4 && sharpness < 0.6);
    gui.scroll = 14 * 28;
    click(418, 199);
    assert(params.get("render.rayTracing")==1);
    click(418, 199);
    assert(params.get("render.rayTracing")==0);
    click(533, 227);
    assert(std::abs(params.get("render.rayMiB")-128)<2);
    click(530, 283);
    assert(params.get("shadow.size") == 4096);
    click(497,311);
    assert(params.get("render.indirect")==1);
    click(580,311);
    assert(params.get("render.indirect")==2);
    gui.tab=1;
    gui.scroll=12*28;
    // The first fully visible row is 12 with its centre at y=107.
    click(418,107);
    assert(params.get("swash.initialWaves")==0);
    click(418,107+8*28);
    assert(params.get("weather.regional")==1);
    click(528,107+10*28);
    assert(params.get("weather.lightSweeps")==31);
    click(418,107+11*28);
    assert(params.get("weather.dropletPhase")==0);
    std::puts("Window presets, sharpness, ray toggle, budget, shadow, swell and cloud controls passed.");
}
