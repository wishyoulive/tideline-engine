// Verify partial HUD updates against a full redraw without a window or GPU.
#include "ui/ui.h"
#include <cassert>
#include <cstring>
#include <utility>

using namespace tl;

int main(){
    constexpr std::pair<int, int> sizes[] = {
        {32,32}, {100,138}, {200,139}, {260,180},
        {500,450}, {1200,720}, {1920,1080}, {3840,2160}
    };
    const std::string status(500, '*');
    for(auto [w, h] : sizes){
        UiImage partial{w,h}, full{w,h};
        std::vector<uint8_t> displayed((size_t)w*h*4);
        bool lastHudOnly = false, lastCaptured = false;
        for(int step=0; step<16; ++step){
            bool panel = step == 7 || step == 11;
            HudInfo hud{};
            hud.captured = step < 6 || step == 10 || step >= 12;
            hud.status = step % 3 ? nullptr : status.c_str();
            hud.camPos.x = step * 3.145f;
            auto draw = [&](UiImage& image, bool textOnly){
                UiCanvas canvas;
                canvas.begin(image, textOnly);
                if(panel) canvas.rect(-10, -10, w+10, h+10, 20, 30, 40, 240);
                drawHud(image, hud);
                if(panel) canvas.text(0, h-20, 2, "Menu", 255, 255, 255);
            };
            if(step == 14){
                // Texture recreation at unchanged dimensions also needs a full upload.
                partial.dirty = true;
                memset(displayed.data(), 0, displayed.size());
            }
            draw(full, false);
            draw(partial, !partial.dirty && !panel && lastHudOnly && lastCaptured == hud.captured);
            lastCaptured = hud.captured;
            lastHudOnly = !panel;
            assert(partial.pixels == full.pixels);

            int rows = partial.dirtyRows ? partial.dirtyRows : h;
            if(step == 4 && h >= 140) assert(rows < h);
            assert(rows > 0 && rows <= h);
            memcpy(displayed.data(), partial.pixels.data(), (size_t)rows*w*4);
            partial.dirty = false;
            partial.dirtyRows = 0;
            assert(displayed == full.pixels);
        }
    }
    puts("All 128 HUD updates matched a full redraw");
}
