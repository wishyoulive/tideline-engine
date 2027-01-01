// Tideline UI software renderer: embedded 5x7 ASCII bitmap font + RGBA8 straight-alpha canvas + minimal HUD.
#include "ui/ui.h"
#include <algorithm>
#include <cstring>

namespace tl {

// ---------------------------------------------------------------------------------------------------------------
// 5x7 bitmap font, ASCII 32..126 (' ' .. '~').
// Each glyph is 7 rows x 5 columns of art; '#' = lit pixel, '.' = unlit.
// Stored row-major (row 0 = top); uiFontGlyph() returns 7 bytes with bit4 = column 0 (leftmost) .. bit0 = column 4.
// ---------------------------------------------------------------------------------------------------------------
static const char* const kGlyphArt[UI_FONT_COUNT] = {
    /* 32 ' '  */ "....." "....." "....." "....." "....." "....." ".....",
    /* 33 '!'  */ "..#.." "..#.." "..#.." "..#.." "..#.." "....." "..#..",
    /* 34 '"'  */ ".#.#." ".#.#." "....." "....." "....." "....." ".....",
    /* 35 '#'  */ ".#.#." ".#.#." "#####" ".#.#." "#####" ".#.#." ".#.#.",
    /* 36 '$'  */ "..#.." ".####" "#.#.." ".###." "..#.#" "####." "..#..",
    /* 37 '%'  */ "##..." "##..#" "...#." "..#.." ".#..." "#..##" "...##",
    /* 38 '&'  */ ".##.." "#..#." "#.#.." ".#..." "#.#.#" "#..#." ".##.#",
    /* 39 '\'' */ "..#.." "..#.." "....." "....." "....." "....." ".....",
    /* 40 '('  */ "...#." "..#.." ".#..." ".#..." ".#..." "..#.." "...#.",
    /* 41 ')'  */ ".#..." "..#.." "...#." "...#." "...#." "..#.." ".#...",
    /* 42 '*'  */ "....." "..#.." "#.#.#" ".###." "#.#.#" "..#.." ".....",
    /* 43 '+'  */ "....." "..#.." "..#.." "#####" "..#.." "..#.." ".....",
    /* 44 ','  */ "....." "....." "....." "....." ".##.." "..#.." ".#...",
    /* 45 '-'  */ "....." "....." "....." "#####" "....." "....." ".....",
    /* 46 '.'  */ "....." "....." "....." "....." "....." ".##.." ".##..",
    /* 47 '/'  */ "....#" "...#." "...#." "..#.." ".#..." ".#..." "#....",
    /* 48 '0'  */ ".###." "#...#" "#..##" "#.#.#" "##..#" "#...#" ".###.",
    /* 49 '1'  */ "..#.." ".##.." "..#.." "..#.." "..#.." "..#.." ".###.",
    /* 50 '2'  */ ".###." "#...#" "....#" "...#." "..#.." ".#..." "#####",
    /* 51 '3'  */ "#####" "...#." "..#.." "...#." "....#" "#...#" ".###.",
    /* 52 '4'  */ "...#." "..##." ".#.#." "#..#." "#####" "...#." "...#.",
    /* 53 '5'  */ "#####" "#...." "####." "....#" "....#" "#...#" ".###.",
    /* 54 '6'  */ "..##." ".#..." "#...." "####." "#...#" "#...#" ".###.",
    /* 55 '7'  */ "#####" "....#" "...#." "..#.." ".#..." ".#..." ".#...",
    /* 56 '8'  */ ".###." "#...#" "#...#" ".###." "#...#" "#...#" ".###.",
    /* 57 '9'  */ ".###." "#...#" "#...#" ".####" "....#" "...#." ".##..",
    /* 58 ':'  */ "....." ".##.." ".##.." "....." ".##.." ".##.." ".....",
    /* 59 ';'  */ "....." ".##.." ".##.." "....." ".##.." "..#.." ".#...",
    /* 60 '<'  */ "...#." "..#.." ".#..." "#...." ".#..." "..#.." "...#.",
    /* 61 '='  */ "....." "....." "#####" "....." "#####" "....." ".....",
    /* 62 '>'  */ ".#..." "..#.." "...#." "....#" "...#." "..#.." ".#...",
    /* 63 '?'  */ ".###." "#...#" "....#" "...#." "..#.." "....." "..#..",
    /* 64 '@'  */ ".###." "#...#" "#.###" "#.#.#" "#.###" "#...." ".###.",
    /* 65 'A'  */ ".###." "#...#" "#...#" "#####" "#...#" "#...#" "#...#",
    /* 66 'B'  */ "####." "#...#" "#...#" "####." "#...#" "#...#" "####.",
    /* 67 'C'  */ ".###." "#...#" "#...." "#...." "#...." "#...#" ".###.",
    /* 68 'D'  */ "###.." "#..#." "#...#" "#...#" "#...#" "#..#." "###..",
    /* 69 'E'  */ "#####" "#...." "#...." "####." "#...." "#...." "#####",
    /* 70 'F'  */ "#####" "#...." "#...." "####." "#...." "#...." "#....",
    /* 71 'G'  */ ".###." "#...#" "#...." "#.###" "#...#" "#...#" ".###.",
    /* 72 'H'  */ "#...#" "#...#" "#...#" "#####" "#...#" "#...#" "#...#",
    /* 73 'I'  */ ".###." "..#.." "..#.." "..#.." "..#.." "..#.." ".###.",
    /* 74 'J'  */ "..###" "...#." "...#." "...#." "...#." "#..#." ".##..",
    /* 75 'K'  */ "#...#" "#..#." "#.#.." "##..." "#.#.." "#..#." "#...#",
    /* 76 'L'  */ "#...." "#...." "#...." "#...." "#...." "#...." "#####",
    /* 77 'M'  */ "#...#" "##.##" "#.#.#" "#.#.#" "#...#" "#...#" "#...#",
    /* 78 'N'  */ "#...#" "#...#" "##..#" "#.#.#" "#..##" "#...#" "#...#",
    /* 79 'O'  */ ".###." "#...#" "#...#" "#...#" "#...#" "#...#" ".###.",
    /* 80 'P'  */ "####." "#...#" "#...#" "####." "#...." "#...." "#....",
    /* 81 'Q'  */ ".###." "#...#" "#...#" "#...#" "#.#.#" "#..#." ".##.#",
    /* 82 'R'  */ "####." "#...#" "#...#" "####." "#.#.." "#..#." "#...#",
    /* 83 'S'  */ ".####" "#...." "#...." ".###." "....#" "....#" "####.",
    /* 84 'T'  */ "#####" "..#.." "..#.." "..#.." "..#.." "..#.." "..#..",
    /* 85 'U'  */ "#...#" "#...#" "#...#" "#...#" "#...#" "#...#" ".###.",
    /* 86 'V'  */ "#...#" "#...#" "#...#" "#...#" "#...#" ".#.#." "..#..",
    /* 87 'W'  */ "#...#" "#...#" "#...#" "#.#.#" "#.#.#" "#.#.#" ".#.#.",
    /* 88 'X'  */ "#...#" "#...#" ".#.#." "..#.." ".#.#." "#...#" "#...#",
    /* 89 'Y'  */ "#...#" "#...#" ".#.#." "..#.." "..#.." "..#.." "..#..",
    /* 90 'Z'  */ "#####" "....#" "...#." "..#.." ".#..." "#...." "#####",
    /* 91 '['  */ ".###." ".#..." ".#..." ".#..." ".#..." ".#..." ".###.",
    /* 92 '\\' */ "#...." ".#..." ".#..." "..#.." "...#." "...#." "....#",
    /* 93 ']'  */ ".###." "...#." "...#." "...#." "...#." "...#." ".###.",
    /* 94 '^'  */ "..#.." ".#.#." "#...#" "....." "....." "....." ".....",
    /* 95 '_'  */ "....." "....." "....." "....." "....." "....." "#####",
    /* 96 '`'  */ ".#..." "..#.." "....." "....." "....." "....." ".....",
    /* 97 'a'  */ "....." "....." ".###." "....#" ".####" "#...#" ".####",
    /* 98 'b'  */ "#...." "#...." "####." "#...#" "#...#" "#...#" "####.",
    /* 99 'c'  */ "....." "....." ".###." "#...." "#...." "#...." ".###.",
    /*100 'd'  */ "....#" "....#" ".####" "#...#" "#...#" "#...#" ".####",
    /*101 'e'  */ "....." "....." ".###." "#...#" "#####" "#...." ".###.",
    /*102 'f'  */ "..##." ".#..." ".#..." "###.." ".#..." ".#..." ".#...",
    /*103 'g'  */ "....." ".####" "#...#" "#...#" ".####" "....#" ".###.",
    /*104 'h'  */ "#...." "#...." "####." "#...#" "#...#" "#...#" "#...#",
    /*105 'i'  */ "..#.." "....." ".##.." "..#.." "..#.." "..#.." ".###.",
    /*106 'j'  */ "...#." "....." "..##." "...#." "...#." "#..#." ".##..",
    /*107 'k'  */ "#...." "#...." "#..#." "#.#.." "##..." "#.#.." "#..#.",
    /*108 'l'  */ ".##.." "..#.." "..#.." "..#.." "..#.." "..#.." ".###.",
    /*109 'm'  */ "....." "....." "##.#." "#.#.#" "#.#.#" "#...#" "#...#",
    /*110 'n'  */ "....." "....." "####." "#...#" "#...#" "#...#" "#...#",
    /*111 'o'  */ "....." "....." ".###." "#...#" "#...#" "#...#" ".###.",
    /*112 'p'  */ "....." "####." "#...#" "#...#" "####." "#...." "#....",
    /*113 'q'  */ "....." ".####" "#...#" "#...#" ".####" "....#" "....#",
    /*114 'r'  */ "....." "....." "#.##." "##..." "#...." "#...." "#....",
    /*115 's'  */ "....." "....." ".####" "#...." ".###." "....#" "####.",
    /*116 't'  */ ".#..." ".#..." "###.." ".#..." ".#..." ".#..." "..##.",
    /*117 'u'  */ "....." "....." "#...#" "#...#" "#...#" "#...#" ".####",
    /*118 'v'  */ "....." "....." "#...#" "#...#" "#...#" ".#.#." "..#..",
    /*119 'w'  */ "....." "....." "#...#" "#.#.#" "#.#.#" "#.#.#" ".#.#.",
    /*120 'x'  */ "....." "....." "#...#" ".#.#." "..#.." ".#.#." "#...#",
    /*121 'y'  */ "....." "#...#" "#...#" "#...#" ".####" "....#" ".###.",
    /*122 'z'  */ "....." "....." "#####" "...#." "..#.." ".#..." "#####",
    /*123 '{'  */ "..##." ".#..." ".#..." "#...." ".#..." ".#..." "..##.",
    /*124 '|'  */ "..#.." "..#.." "..#.." "..#.." "..#.." "..#.." "..#..",
    /*125 '}'  */ ".##.." "...#." "...#." "....#" "...#." "...#." ".##..",
    /*126 '~'  */ "....." "....." ".#..#" "#.#.#" "#..#." "....." ".....",
};

namespace {

struct FontTable {
    uint8_t rows[UI_FONT_COUNT][7]{};
    FontTable() {
        for (int g = 0; g < UI_FONT_COUNT; ++g) {
            const char* a = kGlyphArt[g];
            for (int r = 0; r < 7; ++r) {
                uint8_t bits = 0;
                for (int c = 0; c < 5; ++c)
                    if (a[r * 5 + c] == '#') bits |= (uint8_t)(1u << (4 - c));
                rows[g][r] = bits;
            }
        }
    }
};

const FontTable& fontTable() {
    static const FontTable t;
    return t;
}

} // namespace

const uint8_t* uiFontGlyph(char c) {
    unsigned u = (unsigned char)c;
    if (u < (unsigned)UI_FONT_FIRST || u > (unsigned)UI_FONT_LAST) return nullptr;
    return fontTable().rows[u - UI_FONT_FIRST];
}

void uiFontSelfTest(FILE* out) {
    if (!out) return;
    for (int g = 0; g < UI_FONT_COUNT; ++g) {
        const char* a = kGlyphArt[g];
        size_t n = a ? strlen(a) : 0;
        fprintf(out, "glyph %3d '%c' artLen=%zu\n", UI_FONT_FIRST + g,
                (UI_FONT_FIRST + g >= 32 && UI_FONT_FIRST + g < 127) ? (char)(UI_FONT_FIRST + g) : '?', n);
        const uint8_t* gl = uiFontGlyph((char)(UI_FONT_FIRST + g));
        for (int r = 0; r < 7; ++r) {
            char line[8];
            for (int c = 0; c < 5; ++c) line[c] = (gl[r] & (1u << (4 - c))) ? '#' : '.';
            line[5] = 0;
            fprintf(out, "  %s\n", line);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// UiCanvas
// ---------------------------------------------------------------------------------------------------------------

static int hudScale(const UiImage& im) {
    return std::min(std::max(2,im.h/450),std::max(1,im.w/428));
}
static int hudBlockHeight(int lines, int scale) { return (lines * 8 + 2 * 5 - 2) * scale; }

void UiCanvas::begin(UiImage& im, bool hudTextOnly) {
    im.dirtyRows = 0;
    img = &im;
    if (im.w <= 0 || im.h <= 0) { img = nullptr; return; }
    size_t need = (size_t)im.w * (size_t)im.h * 4u;
    if (im.pixels.size() != need) im.pixels.assign(need, 0);
    else {
        // Cover the full three-line plate even when a status line just disappeared.
        // If it overlaps the crosshair in a short window, redraw both together.
        int scale = hudScale(im);
        int rows = hudBlockHeight(3, scale);
        if (hudTextOnly && rows <= im.h / 2 - 2 * scale - 1) im.dirtyRows = rows;
        memset(im.pixels.data(), 0, im.dirtyRows ? (size_t)im.dirtyRows * im.w * 4 : need);
    }
}

void UiCanvas::blend(int x, int y, uint8_t r, uint8_t g, uint8_t b, uint8_t a) {
    if (!img || a == 0) return;
    int w = img->w, h = img->h;
    if (x < 0 || y < 0 || x >= w || y >= h) return;
    size_t i = ((size_t)y * (size_t)w + (size_t)x) * 4u;
    if (i + 3 >= img->pixels.size()) return;
    uint8_t* p = img->pixels.data() + i;
    if (a == 255) { p[0] = r; p[1] = g; p[2] = b; p[3] = 255; return; }
    int da = p[3];
    if (da == 0) { p[0] = r; p[1] = g; p[2] = b; p[3] = a; return; }
    int ia = 255 - a;
    int oa = a + (da * ia + 127) / 255;          // straight-alpha "over"
    if (oa <= 0) { p[0] = p[1] = p[2] = p[3] = 0; return; }
    int den = oa * 255;
    int numR = (int)r * a * 255 + (int)p[0] * da * ia;
    int numG = (int)g * a * 255 + (int)p[1] * da * ia;
    int numB = (int)b * a * 255 + (int)p[2] * da * ia;
    p[0] = (uint8_t)std::min(255, (numR + den / 2) / den);
    p[1] = (uint8_t)std::min(255, (numG + den / 2) / den);
    p[2] = (uint8_t)std::min(255, (numB + den / 2) / den);
    p[3] = (uint8_t)std::min(255, oa);
}

void UiCanvas::rect(int x, int y, int w, int h, uint8_t r, uint8_t g, uint8_t b, uint8_t a) {
    if (!img || w <= 0 || h <= 0 || a == 0) return;
    int W = img->w, H = img->h;
    int x0 = std::max(0, x), y0 = std::max(0, y);
    int x1 = std::min(W, x + w), y1 = std::min(H, y + h);
    if (x0 >= x1 || y0 >= y1) return;
    if (a == 255) {
        for (int yy = y0; yy < y1; ++yy) {
            size_t row = (size_t)yy * (size_t)W;
            for (int xx = x0; xx < x1; ++xx) {
                size_t i = (row + (size_t)xx) * 4u;
                if (i + 3 >= img->pixels.size()) continue;
                uint8_t* p = img->pixels.data() + i;
                p[0] = r; p[1] = g; p[2] = b; p[3] = 255;
            }
        }
        return;
    }
    for (int yy = y0; yy < y1; ++yy)
        for (int xx = x0; xx < x1; ++xx) blend(xx, yy, r, g, b, a);
}

int UiCanvas::textW(int scale, const std::string& s) const {
    if (scale < 1) scale = 1;
    if (s.empty()) return 0;
    return (int)s.size() * 6 * scale - scale;
}

void UiCanvas::text(int x, int y, int scale, const std::string& s, uint8_t r, uint8_t g, uint8_t b, uint8_t a) {
    if (!img || scale < 1 || s.empty() || a == 0) return;
    int cx = x;
    for (size_t k = 0; k < s.size(); ++k) {
        const uint8_t* gl = uiFontGlyph(s[k]);
        if (gl) {
            for (int row = 0; row < 7; ++row) {
                uint8_t bits = gl[row];
                if (!bits) continue;
                for (int col = 0; col < 5; ++col) {
                    if (!(bits & (1u << (4 - col)))) continue;
                    int px = cx + col * scale, py = y + row * scale;
                    if (scale == 1) { blend(px, py, r, g, b, a); continue; }
                    for (int dy = 0; dy < scale; ++dy)
                        for (int dx = 0; dx < scale; ++dx) blend(px + dx, py + dy, r, g, b, a);
                }
            }
        }
        cx += 6 * scale;
    }
}

void UiCanvas::textShadow(int x, int y, int scale, const std::string& s, uint8_t r, uint8_t g, uint8_t b, uint8_t a) {
    if (scale < 1) scale = 1;
    int off = std::max(1, scale);
    text(x + off, y + off, scale, s, 0, 0, 0, 170);
    text(x, y, scale, s, r, g, b, a);
}

// ---------------------------------------------------------------------------------------------------------------
// Minimal HUD
// ---------------------------------------------------------------------------------------------------------------

void drawHud(UiImage& ui, const HudInfo& hud) {
    if (ui.w <= 0 || ui.h <= 0 || ui.pixels.size() < (size_t)ui.w * (size_t)ui.h * 4u) return;
    UiCanvas cv;
    cv.img = &ui;   // draw OVER existing content (console panel) - never clears

    int scale = hudScale(ui);
    int pad = 5 * scale;
    int lineH = 8 * scale;

    const char* preset = (hud.presetName && hud.presetName[0]) ? hud.presetName : "Beach";
    const char* mode = hud.walkMode ? "walk" : "fly";
    const char* other = hud.walkMode ? "fly" : "walk";
    const char* esc = hud.captured ? "release" : "quit";
    char l1[256];
    snprintf(l1, sizeof l1, "%.1f fps | %dx%d | %s | %s | F1 settings  ~ console  F12 png  F %s  Esc %s",
             (double)hud.fps, hud.W, hud.H, preset, mode, other, esc);
    std::string s1 = l1;
    const int columns=std::max(0,(ui.w-2*pad)/(6*scale));
    if(int(s1.size())>columns){
        snprintf(l1,sizeof l1,"%.1f fps  %dx%d  %s  |  %s  |  F1 settings   ~ console   F %s",
                 double(hud.fps),hud.W,hud.H,preset,mode,other);
        s1=l1;
    }
    if(int(s1.size())>columns){
        snprintf(l1,sizeof l1,"%.1f fps  %s  |  F1 settings   F %s",double(hud.fps),mode,other);
        s1=l1;
    }

    char l2[192];
    snprintf(l2, sizeof l2, "x %.2f  y %.2f  z %.2f  yaw %.1f  pitch %.1f  fov %.1f",
             (double)hud.camPos.x, (double)hud.camPos.y, (double)hud.camPos.z,
             (double)hud.yawDeg, (double)hud.pitchDeg, (double)hud.fovDeg);
    std::string s2 = l2;

    std::string s3;
    if (hud.status && hud.status[0]) s3 = hud.status;
    for(auto* line:{&s1,&s2,&s3}) if(int(line->size())>columns){
        line->resize(size_t(columns));
        if(columns>=4) line->replace(columns-3,3,"...");
    }

    int w1 = cv.textW(scale, s1), w2 = cv.textW(scale, s2), w3 = s3.empty() ? 0 : cv.textW(scale, s3);
    int lines = 2 + (s3.empty() ? 0 : 1);
    int blockW = std::max(std::max(w1, w2), w3) + 2 * pad;
    int blockH = hudBlockHeight(lines, scale);
    blockW = std::min(blockW, ui.w);
    blockH = std::min(blockH, ui.h);

    // translucent backing plate + left accent bar
    cv.rect(0, 0, blockW, blockH, 8, 24, 29, 167);
    cv.rect(0, 0, scale, blockH, 130, 221, 197, 230);

    int ty = pad;
    cv.textShadow(pad, ty, scale, s1, 232, 236, 240, 240);
    ty += lineH;
    cv.textShadow(pad, ty, scale, s2, 170, 180, 190, 215);
    if (!s3.empty()) {
        ty += lineH;
        cv.textShadow(pad, ty, scale, s3, 250, 214, 110, 245);
    }

    // Crosshair: tiny diegetic plus at the centre while the mouse is captured (no numbers).
    if (hud.captured && !ui.dirtyRows) {
        int cx = ui.w / 2, cy = ui.h / 2;
        int r = std::max(2, 2 * scale);
        cv.rect(cx - r - 1, cy, 2 * r + 3, 1, 0, 0, 0, 120);
        cv.rect(cx, cy - r - 1, 1, 2 * r + 3, 0, 0, 0, 120);
        cv.rect(cx - r, cy, 2 * r + 1, 1, 235, 240, 245, 200);
        cv.rect(cx, cy - r, 1, 2 * r + 1, 235, 240, 245, 200);
        cv.rect(cx - 1, cy - 1, 3, 3, 255, 255, 255, 235);
    }
}

} // namespace tl
