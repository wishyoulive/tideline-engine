#pragma once
// Tideline in-engine console: toggle state, line editing, history, scrollback, command execution,
// overlay drawing (into the same UiImage the HUD uses).
// Platform-neutral: public header includes only platform/window.h (+ std). Key codes consumed from
// InputState::keyPressed/keyRepeat are the fixed Win32 VK_* numeric values (see ConsoleKey); alternate
// platform backends must emit the same numeric codes.
// draw target is `UiImage` (forward-declared here; include ui/ui.h in the .cpp that draws).
#include <cstddef>
#include <string>
#include <vector>
#include "platform/window.h"

namespace tl {

struct UiImage; // render/renderer.h (ui/ui.h)

// Win32 virtual-key codes used by the console editor.
enum ConsoleKey : int {
    CK_BACK    = 0x08,
    CK_TAB     = 0x09,
    CK_RETURN  = 0x0D,
    CK_ESCAPE  = 0x1B,
    CK_END     = 0x23,
    CK_HOME    = 0x24,
    CK_LEFT    = 0x25,
    CK_UP      = 0x26,
    CK_RIGHT   = 0x27,
    CK_DOWN    = 0x28,
    CK_DELETE  = 0x2E,
    CK_OEM_3   = 0xC0,   // `~ key (toggle handled by the app via in.keyPressed[CK_OEM_3])
};

// Console state. `log` holds already-wrapped display lines (newest last, capped at 400; oldest dropped).
struct Console {
    bool open = false;
    std::string input; size_t cursor = 0;
    std::vector<std::string> history; int histIdx = -1; std::string draft;
    std::vector<std::string> log;
    double blinkT = 0; bool blinkOn = true;
    std::string status;               // e.g. "saved build/shot.png", cleared after 3 s
    double statusT = 0;
    std::string prevStatus;           // internal: detects external `.status = ...` assignments to restart the timer
};

// ---- layout helpers (so the app can wrap output exactly like consoleDraw lays it out) ----
int consoleScaleFor(int uiH);      // max(1, uiH/450)
int consoleColsFor(int W, int H);  // usable text columns inside the panel: (W - 2*pad)/(6*scale), min 8
int consoleCols(const UiImage& ui);

// ---- state / editing ----
// open=true: clears InputState text[] and key edges (so the toggle key/char doesn't leak into the editor) and
// keeps the current input/cursor. open=false: cursor jumps to end, pending chars are dropped.
void consoleOpen(Console& c, bool open, InputState& in);
void consoleSetStatus(Console& c, const std::string& s); // sets status and restarts the 3 s timer

// Ticks caret blink (0.5 s toggle) and the transient status timer (clears status after 3 s; also restarts the
// timer when c.status was assigned directly). consoleEdit() calls this itself; call it every frame when the
// console is closed so the blink/status of the HUD stay correct (e.g. after an F12 screenshot status).
void consoleTick(Console& c, double dt);

// Splits on '\n' and hard-wraps every line to wrapCols chars (wrapCols<=0: no wrap); appends to c.log,
// caps at 400 lines dropping the oldest. Tabs become two spaces; '\r' is dropped.
void consoleAppend(Console& c, const std::string& text, int wrapCols);

// Line editor tick. Call once per frame while c.open (also ticks blink + status expiry).
// - iterates in.text[0..textCount): 8 = backspace, 9 = insert two spaces, 13 = submit, 32..126 = insert at cursor
// - Enter on non-empty input: pushes history (skips consecutive duplicate), sets `submitted`, clears input,
//   resets histIdx/draft, returns true. Enter on empty input is ignored (returns false).
// - VK_UP/VK_DOWN (keyPressed): history navigation (current input saved as draft on first Up)
// - VK_LEFT/VK_RIGHT/VK_HOME/VK_END/VK_DELETE (keyPressed||keyRepeat): cursor movement / delete at cursor
// - backspace/delete also work via key edges when text[] carried no characters this frame
// Returns true when a line was submitted.
bool consoleEdit(Console& c, const InputState& in, double dt, int wrapCols, std::string& submitted);

// ---- command execution ----
// Optional app hooks for the `cam` / `fps` builtins (return one line of text each).
struct ConsoleHooks {
    std::string (*camInfo)(void* user) = nullptr;
    std::string (*fpsInfo)(void* user) = nullptr;
    void* user = nullptr;
};
struct ConsoleAction {
    bool quit = false;        // `quit` / `exit`
    bool screenshot = false;  // `screenshot` / `shot`
};

// Echoes "> line" into c.log, then executes:
//   console builtins: help | clear (cls) | quit (exit) | screenshot (shot) | cam | fps
//   Params::I() commands: list (params) [prefix] | get <path> | set <path> <expr> | describe <path> |
//                         reset <path>|all | eval <expr>
// `set` evaluates <expr> with Params::evalExpr, clamps to the parameter's nominal [softMin,softMax] range
// (reporting "clamped to nominal range a .. b"), writes live via Params::I().set, and prints "path = value unit".
// Unknown params / invalid expressions / unknown commands produce "error: ..." lines.
// Output is wrapped to wrapCols via consoleAppend. The app should act on ConsoleAction::quit / screenshot.
ConsoleAction consoleExec(Console& c, const std::string& line, int wrapCols, const ConsoleHooks* hooks = nullptr);

// ---- drawing ----
// Draws the bottom panel (translucent 10,12,14 @ 205 alpha), the last visible log lines, the "> " prompt
// with the input windowed so the cursor stays visible, a blinking caret block, and the status line.
// Draws OVER the existing image content (does NOT clear): the app calls UiCanvas::begin(ui) once per redraw
// and then consoleDraw()/drawHud().
void consoleDraw(UiImage& ui, const Console& c);

} // namespace tl
