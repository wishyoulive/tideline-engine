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
    params.define("shadow.size", 2048, "px", "", 512, 32768);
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
    gui.scroll = 15 * 28;
    click(530, 199);
    assert(params.get("shadow.size") == 4096);
    std::puts("Window presets, continuous sharpness and discrete shadow size passed.");
}
