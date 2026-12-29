// Tideline in-engine console: line editor, history, scrollback, command dispatch (Params::I()) and overlay drawing.
#include "ui/console.h"
#include "ui/ui.h"
#include "core/params.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <string>

namespace tl {

namespace {

constexpr size_t kMaxLogLines = 400;
constexpr size_t kMaxHistory  = 200;
constexpr size_t kMaxInput    = 512;
constexpr double kStatusSeconds = 3.0;
constexpr double kBlinkSeconds  = 0.5;

std::string trimCopy(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && std::isspace((unsigned char)s[a])) ++a;
    while (b > a && std::isspace((unsigned char)s[b - 1])) --b;
    return s.substr(a, b - a);
}

std::string fmtNum(double v) {
    char buf[64];
    if (v != 0 && (std::fabs(v) >= 1e7 || std::fabs(v) < 1e-4)) snprintf(buf, sizeof buf, "%.6g", v);
    else snprintf(buf, sizeof buf, "%.6f", v);
    std::string s = buf;
    if (s.find('.') != std::string::npos && s.find('e') == std::string::npos) {
        while (!s.empty() && s.back() == '0') s.pop_back();
        if (!s.empty() && s.back() == '.') s.pop_back();
    }
    return s;
}

void capLog(Console& c) {
    if (c.log.size() > kMaxLogLines)
        c.log.erase(c.log.begin(), c.log.begin() + (std::ptrdiff_t)(c.log.size() - kMaxLogLines));
}

void appendWrappedLine(Console& c, const std::string& raw, int wrapCols) {
    std::string line;
    line.reserve(raw.size());
    for (char ch : raw) {
        if (ch == '\r') continue;
        if (ch == '\t') { line += "  "; continue; }
        line += ch;
    }
    if (wrapCols <= 0 || (int)line.size() <= wrapCols) {
        c.log.push_back(std::move(line));
        return;
    }
    size_t cols = (size_t)wrapCols;
    for (size_t i = 0; i < line.size(); i += cols) c.log.push_back(line.substr(i, cols));
}

void insertText(std::string& s, size_t& cur, const char* ins, size_t n) {
    if (cur > s.size()) cur = s.size();
    s.insert(cur, ins, n);
    cur += n;
    if (s.size() > kMaxInput) {
        s.resize(kMaxInput);
        if (cur > kMaxInput) cur = kMaxInput;
    }
}

void eraseBefore(std::string& s, size_t& cur) {
    if (cur == 0 || s.empty()) return;
    if (cur > s.size()) cur = s.size();
    s.erase(cur - 1, 1);
    --cur;
}

void setStatusTimed(Console& c, const std::string& s) {
    c.status = s;
    c.prevStatus = s;
    c.statusT = 0;
}

} // namespace

// ---------------------------------------------------------------------------------------------------------------
// Layout
// ---------------------------------------------------------------------------------------------------------------

int consoleScaleFor(int uiH) { return std::max(2, uiH / 450); }

int consoleColsFor(int W, int H) {
    int scale = consoleScaleFor(H);
    int pad = 6 * scale;
    int charW = 6 * scale;
    return std::max(8, (W - 2 * pad) / charW);
}

int consoleCols(const UiImage& ui) { return consoleColsFor(ui.w, ui.h); }

// ---------------------------------------------------------------------------------------------------------------
// State
// ---------------------------------------------------------------------------------------------------------------

void consoleOpen(Console& c, bool open, InputState& in) {
    c.open = open;
    c.blinkT = 0;
    c.blinkOn = true;
    if (open) {
        if (c.cursor > c.input.size()) c.cursor = c.input.size();
        c.histIdx = -1;
        c.draft.clear();
        in.textCount = 0;
        for (int i = 0; i < 256; ++i) { in.keyPressed[i] = false; in.keyRepeat[i] = false; }
    } else {
        c.cursor = c.input.size();
        c.histIdx = -1;
        in.textCount = 0;   // drop pending chars (e.g. the '`' produced by the toggle key)
    }
}

void consoleSetStatus(Console& c, const std::string& s) { setStatusTimed(c, s); }

void consoleAppend(Console& c, const std::string& text, int wrapCols) {
    if (text.empty()) return;
    size_t start = 0;
    for (;;) {
        size_t nl = text.find('\n', start);
        if (nl == std::string::npos) {
            if (start < text.size()) appendWrappedLine(c, text.substr(start), wrapCols);
            break;
        }
        appendWrappedLine(c, text.substr(start, nl - start), wrapCols);
        start = nl + 1;
    }
    capLog(c);
}

// ---------------------------------------------------------------------------------------------------------------
// Timers
// ---------------------------------------------------------------------------------------------------------------

void consoleTick(Console& c, double dt) {
    if (dt < 0) dt = 0;
    if (dt > 1.0) dt = 1.0;

    // caret blink
    c.blinkT += dt;
    while (c.blinkT >= kBlinkSeconds) { c.blinkT -= kBlinkSeconds; c.blinkOn = !c.blinkOn; }

    // transient status timeout (also restarts if the app assigned c.status directly)
    if (c.status != c.prevStatus) { c.prevStatus = c.status; c.statusT = 0; }
    if (!c.status.empty()) {
        c.statusT += dt;
        if (c.statusT > kStatusSeconds) { c.status.clear(); c.prevStatus.clear(); c.statusT = 0; }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Line editor
// ---------------------------------------------------------------------------------------------------------------

bool consoleEdit(Console& c, const InputState& in, double dt, int wrapCols, std::string& submitted) {
    (void)wrapCols;
    if (!c.open) return false;
    consoleTick(c, dt);

    if (c.cursor > c.input.size()) c.cursor = c.input.size();

    auto submit = [&]() {
        c.input = trimCopy(c.input);
        // keep interior text as typed except surrounding whitespace; normalized above for the history entry
        if (c.input.empty()) {
            c.input.clear();
            c.cursor = 0;
            c.histIdx = -1;
            c.draft.clear();
            return false;
        }
        if (c.history.empty() || c.history.back() != c.input) {
            c.history.push_back(c.input);
            if (c.history.size() > kMaxHistory)
                c.history.erase(c.history.begin(), c.history.begin() + (std::ptrdiff_t)(c.history.size() - kMaxHistory));
        }
        submitted = c.input;
        c.input.clear();
        c.cursor = 0;
        c.histIdx = -1;
        c.draft.clear();
        c.blinkT = 0;
        c.blinkOn = true;
        return true;
    };

    // ---- WM_CHAR text: backspace(8), tab(9), enter(13), printable 32..126 ----
    bool sawEnterInText = false;
    bool sawBackspaceInText = false;
    for (int i = 0; i < in.textCount && i < 64; ++i) {
        unsigned char ch = (unsigned char)in.text[i];
        if (ch == 13) { sawEnterInText = true; if (submit()) return true; continue; }
        if (ch == 8) { sawBackspaceInText = true; eraseBefore(c.input, c.cursor); continue; }
        if (ch == 9) { static const char two[] = "  "; insertText(c.input, c.cursor, two, 2); continue; }
        if (ch >= 32 && ch <= 126) { char cc = (char)ch; insertText(c.input, c.cursor, &cc, 1); continue; }
    }

    // ---- key edges ----
    auto pressed = [&](int vk) { return in.keyPressed[vk] != false; };
    auto edge    = [&](int vk) { return in.keyPressed[vk] || in.keyRepeat[vk]; };

    // Enter fallback when no WM_CHAR(13) arrived (e.g. synthetic WM_KEYDOWN-only injection)
    if (!sawEnterInText && pressed(CK_RETURN)) { if (submit()) return true; }

    // history (one step per physical press)
    if (pressed(CK_UP) && !c.history.empty()) {
        if (c.histIdx == -1) {
            c.draft = c.input;
            c.histIdx = (int)c.history.size() - 1;
        } else if (c.histIdx > 0) {
            c.histIdx--;
        }
        if (c.histIdx >= 0 && c.histIdx < (int)c.history.size()) c.input = c.history[(size_t)c.histIdx];
        c.cursor = c.input.size();
        c.blinkT = 0; c.blinkOn = true;
    }
    if (pressed(CK_DOWN) && c.histIdx != -1) {
        if (c.histIdx < (int)c.history.size() - 1) {
            c.histIdx++;
            c.input = c.history[(size_t)c.histIdx];
        } else {
            c.histIdx = -1;
            c.input = c.draft;
        }
        c.cursor = c.input.size();
        c.blinkT = 0; c.blinkOn = true;
    }

    // cursor movement / delete (repeat aware)
    if (edge(CK_LEFT))  { if (c.cursor > 0) c.cursor--; c.blinkT = 0; c.blinkOn = true; }
    if (edge(CK_RIGHT)) { if (c.cursor < c.input.size()) c.cursor++; c.blinkT = 0; c.blinkOn = true; }
    if (edge(CK_HOME))  { c.cursor = 0; c.blinkT = 0; c.blinkOn = true; }
    if (edge(CK_END))   { c.cursor = c.input.size(); c.blinkT = 0; c.blinkOn = true; }
    if (edge(CK_DELETE)) { if (c.cursor < c.input.size()) c.input.erase(c.cursor, 1); c.blinkT = 0; c.blinkOn = true; }

    // Backspace/delete via key edges only when text[] carried nothing this frame (avoid double erase).
    if (in.textCount == 0) {
        if (pressed(CK_BACK) || (in.keyRepeat[CK_BACK] && !sawBackspaceInText)) {
            eraseBefore(c.input, c.cursor);
            c.blinkT = 0; c.blinkOn = true;
        }
    }

    if (c.cursor > c.input.size()) c.cursor = c.input.size();
    return false;
}

// ---------------------------------------------------------------------------------------------------------------
// Command execution
// ---------------------------------------------------------------------------------------------------------------

ConsoleAction consoleExec(Console& c, const std::string& line, int wrapCols, const ConsoleHooks* hooks) {
    ConsoleAction act;
    std::string l = trimCopy(line);
    if (l.empty()) return act;

    consoleAppend(c, "> " + l, wrapCols);

    // split first token / rest
    size_t sp = 0;
    while (sp < l.size() && !std::isspace((unsigned char)l[sp])) ++sp;
    std::string cmd = l.substr(0, sp);
    std::string rest = trimCopy(l.substr(sp < l.size() ? sp + 1 : l.size()));
    std::string cmdL = cmd;
    for (char& ch : cmdL) ch = (char)std::tolower((unsigned char)ch);

    auto& P = Params::I();
    std::string out;

    if (cmdL == "clear" || cmdL == "cls") {
        c.log.clear();
        setStatusTimed(c, "console cleared");
        return act;
    }
    if (cmdL == "quit" || cmdL == "exit") {
        act.quit = true;
        consoleAppend(c, "quitting...", wrapCols);
        setStatusTimed(c, "quit requested");
        return act;
    }
    if (cmdL == "screenshot" || cmdL == "shot") {
        act.screenshot = true;
        consoleAppend(c, "saving screenshot...", wrapCols);
        setStatusTimed(c, "screenshot requested");
        return act;
    }
    if (cmdL == "cam" || cmdL == "camera") {
        if (hooks && hooks->camInfo) out = hooks->camInfo(hooks->user);
        if (out.empty()) out = "cam: camera info unavailable";
        consoleAppend(c, out, wrapCols);
        return act;
    }
    if (cmdL == "fps" || cmdL == "perf") {
        if (hooks && hooks->fpsInfo) out = hooks->fpsInfo(hooks->user);
        if (out.empty()) out = "fps: frame stats unavailable";
        consoleAppend(c, out, wrapCols);
        return act;
    }
    if (cmdL == "help" || cmdL == "?") {
        consoleAppend(c,
            "console  : help | clear | quit | screenshot | cam | fps\n"
            "params   : list [prefix] | get <path> | set <path> <expr> | describe <path> | reset <path>|all | eval <expr>\n"
            "walking    F walk/fly | E harvest | G lift/drop loose objects | X eat a portion | Shift run | stop to rest\n"
            "keys     : Enter run | Up/Down history | Left/Right/Home/End/Del edit | Tab indent | ~ close\n"
            "examples : set swash.inflow.amp 0.1 | get swash.inflow.period | list swash. | describe ocean.tide",
            wrapCols);
        out = P.exec("help");
        if (!out.empty()) consoleAppend(c, out, wrapCols);
        return act;
    }
    if (cmdL == "set") {
        if (rest.empty()) {
            out = "usage: set <path> <expr>";
        } else {
            size_t isp = rest.find_first_of(" \t");
            if (isp == std::string::npos) {
                out = "usage: set <path> <expr>";
            } else {
                std::string path = rest.substr(0, isp);
                std::string val = trimCopy(rest.substr(isp + 1));
                const Param* p = P.find(path);
                if (!p) {
                    out = "error: unknown param '" + path + "' (try list)";
                } else if (val.empty()) {
                    out = "usage: set <path> <expr>";
                } else {
                    double v = 0.0;
                    bool ok = Params::evalExpr(val, v);
                    if (!ok || !std::isfinite(v)) {
                        out = "error: invalid value '" + val + "'";
                    } else {
                        double vc = v;
                        bool clamped = false;
                        if (p->softMin > -1e299 && vc < p->softMin) { vc = p->softMin; clamped = true; }
                        if (p->softMax <  1e299 && vc > p->softMax) { vc = p->softMax; clamped = true; }
                        std::string unit = p->unit;
                        P.set(path, vc, false);   // value already clamped to nominal range above
                        const Param* p2 = P.find(path);
                        if (p2 && !p2->unit.empty()) unit = p2->unit;
                        out = path + " = " + fmtNum(p2 ? P.get(path, vc) : vc) + (unit.empty() ? "" : " " + unit);
                        if (clamped)
                            out += "  (clamped to nominal range " + fmtNum(p->softMin) + " .. " + fmtNum(p->softMax) + ")";
                    }
                }
            }
        }
        consoleAppend(c, out, wrapCols);
        return act;
    }

    // list/params/get/describe/reset/eval and unknown commands: delegated to the parameter registry.
    out = P.exec(l);
    if (!out.empty()) consoleAppend(c, out, wrapCols);
    return act;
}

// ---------------------------------------------------------------------------------------------------------------
// Drawing (over the caller's cleared UiImage; never clears)
// ---------------------------------------------------------------------------------------------------------------

void consoleDraw(UiImage& ui, const Console& c) {
    if (ui.w <= 0 || ui.h <= 0) return;
    if (ui.pixels.size() < (size_t)ui.w * (size_t)ui.h * 4u) return;

    UiCanvas cv;
    cv.img = &ui;

    int W = ui.w, H = ui.h;
    int scale = consoleScaleFor(H);
    int charW = 6 * scale, charH = 8 * scale;
    int pad = 6 * scale;
    int cols = consoleColsFor(W, H);

    int y0 = H * 42 / 100;
    int panelH = H - y0;
    if (panelH < 2 * charH + 2 * pad) y0 = std::max(0, H - (2 * charH + 2 * pad));

    // translucent panel + top accent rule
    cv.rect(0, y0, W, H - y0, 10, 12, 14, 205);
    cv.rect(0, y0, W, std::max(1, scale), 70, 140, 160, 210);

    // log lines (last `visible` lines), colored by kind
    int visible = (H - y0 - 2 * pad) / charH - 1;
    if (visible < 1) visible = 1;
    int n = (int)c.log.size();
    int first = std::max(0, n - visible);
    int y = y0 + pad;
    for (int i = first; i < n; ++i, y += charH) {
        const std::string& ln = c.log[(size_t)i];
        uint8_t r = 215, g = 220, b = 226, a = 235;
        bool isErr = (ln.rfind("error", 0) == 0) || (ln.find("error:") != std::string::npos);
        bool isWarn = !isErr && ((ln.rfind("warning", 0) == 0) || (ln.find("(warning:") != std::string::npos) ||
                                 (ln.rfind("unknown command", 0) == 0));
        if (ln.rfind("> ", 0) == 0) { r = 130; g = 210; b = 230; a = 235; }
        if (isErr) { r = 255; g = 120; b = 105; a = 245; }
        else if (isWarn) { r = 250; g = 205; b = 100; a = 245; }
        std::string seg = ln.size() > (size_t)cols ? ln.substr(0, (size_t)cols) : ln;
        cv.text(pad, y, scale, seg, r, g, b, a);
    }

    // prompt line at the bottom: "> " + horizontally windowed input + caret block + optional status
    int promptY = H - pad - charH;
    int inputCols = std::max(1, cols - 2);
    size_t cur = std::min(c.cursor, c.input.size());
    size_t start = 0;
    if ((int)cur >= inputCols) start = cur - (size_t)inputCols + 1;
    if (start > c.input.size()) start = c.input.size();
    std::string shown = c.input.substr(start, (size_t)inputCols);

    int textX = pad + 2 * charW;
    int caretCol = (int)(cur - start);
    if (caretCol > inputCols - 1) caretCol = inputCols - 1;
    int caretX = pad + (2 + caretCol) * charW;

    // caret block (semi-transparent highlight behind the glyph) + underline, only while blink is on
    if (c.blinkOn) cv.rect(caretX, promptY - scale, charW, charH, 170, 210, 225, 110);

    cv.textShadow(pad, promptY, scale, "> ", 110, 220, 180, 255);
    if (!shown.empty()) cv.textShadow(textX, promptY, scale, shown, 240, 244, 248, 250);

    // caret underline on top of the glyph/shadow so it stays crisp
    if (c.blinkOn) cv.rect(caretX, promptY + 7 * scale, charW, std::max(1, scale), 190, 235, 245, 255);

    // small scroll indicator when earlier lines are hidden above
    if (first > 0) {
        char ind[48];
        snprintf(ind, sizeof ind, "^ %d more", first);
        int iw = cv.textW(scale, ind);
        if (iw + 2 * pad < W) cv.textShadow(W - pad - iw, y0 + pad, scale, ind, 130, 145, 160, 200);
    }

    // transient status, right-aligned on the prompt line if it fits after the input
    if (!c.status.empty()) {
        int sw = cv.textW(scale, c.status);
        int inputEnd = textX + (int)shown.size() * charW;
        int sx = W - pad - sw;
        if (sx >= pad && sx > inputEnd + 2 * scale && sx > pad + 4 * charW) {
            cv.textShadow(sx, promptY, scale, c.status, 250, 214, 110, 245);
        }
    }
}

} // namespace tl
