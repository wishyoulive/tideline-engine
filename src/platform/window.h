#pragma once
// Tideline platform window abstraction (opaque).
// Public header: MUST NOT include <windows.h> (Win32 types stay in window_win32.cpp).
// Linux X11/Wayland backends can be added later as window_x11.cpp / window_wayland.cpp
// implementing this same interface (and windowSurfaceExtensionName/windowCreateVkSurface).
#include <cstdint>
#include <cstddef>
#include <cstring>

namespace tl {

struct Window; // opaque; defined in window_win32.cpp

struct InputState {
    bool  keyDown[256]{};       // physical down (VK_ codes)
    bool  keyPressed[256]{};    // went down this frame (non-repeat WM_KEYDOWN); cleared in endFrame()
    bool  keyRepeat[256]{};     // auto-repeat WM_KEYDOWN this frame
    int   mouseDX = 0, mouseDY = 0;   // raw movement counts accumulated since endFrame()
    float wheel = 0.0f;               // accumulated notches (WM_MOUSEWHEEL / RI_MOUSE_WHEEL)
    char  text[64]{}; int textCount = 0; // WM_CHAR printable ASCII (32..126, 8=backspace, 13=enter) drained by console
    bool  mouseCaptured = false;
    bool  lButton = false, rButton = false;
    int   mouseX = 0, mouseY = 0;     // client pixel position (physical pixels, top-left origin)
    bool  mouseHasPos = false;        // true after the first WM_MOUSEMOVE
    bool  quitRequested = false;     // WM_CLOSE / WM_DESTROY / injected shutdown
    bool  minimized = false;         // WM_SIZE wParam==SIZE_MINIMIZED
    bool  resized = false;           // WM_SIZE non-minimised (edge)
    bool  focused = true;            // WM_ACTIVATE / WM_KILLFOCUS
    int   clientW = 0, clientH = 0;  // physical pixels (from WM_SIZE lParam)

    void endFrame(){
        for(int i=0;i<256;i++){ keyPressed[i]=false; keyRepeat[i]=false; }
        mouseDX = mouseDY = 0;
        wheel = 0.0f;
        textCount = 0;
        resized = false;
    }
    void clearAll(){
        memset(keyDown, 0, sizeof keyDown);
        memset(keyPressed, 0, sizeof keyPressed);
        memset(keyRepeat, 0, sizeof keyRepeat);
        mouseDX = mouseDY = 0;
        wheel = 0.0f;
        textCount = 0;
        lButton = rButton = false;
    }
};

struct WindowDesc {
    int width = 1600, height = 900, minW = 480, minH = 300;
    const wchar_t* title = L"Tideline Engine";
};

// Creates the native window (enables DPI awareness, registers class, shows window,
// registers raw mouse input). `sink` must outlive the window.
Window* windowCreate(const WindowDesc& desc, InputState* sink);
void    windowDestroy(Window* w);

// Drains the Win32 message queue into the InputState. WM_QUIT -> quitRequested.
void    windowPumpMessages(Window* w);

void    windowSetTitle(Window* w, const char* asciiUtf8);
void    windowSetMouseCaptured(Window* w, bool captured); // SetCapture+ShowCursor(FALSE)+ClipCursor+centre / reverse
void    windowResizeClient(Window* w, int cw, int ch);    // AdjustWindowRectEx + SetWindowPos -> real WM_SIZE
void    windowMinimize(Window* w, bool minimize);         // ShowWindow SW_MINIMIZE / SW_RESTORE (selftest)
float   windowDpiScale(Window* w);
int     windowClientSize(Window* w, int& w_, int& h_);    // returns 1 if non-empty client area

void*   windowNativeHandle(Window* w);                    // HWND as void* (for windowCreateVkSurface)

// Injection for --selftest (goes through the real WndProc where possible).
void    windowInjectKey(Window* w, int vk, bool down);    // SendMessage WM_KEYDOWN/UP (repeat bit clear)
void    windowInjectChar(Window* w, unsigned int ch);     // SendMessage WM_CHAR
void    windowInjectMouseDelta(Window* w, int dx, int dy);// adds to sink->mouseDX/DY (WM_INPUT cannot be synthesised)
void    windowInjectMouseMove(Window* w, int x, int y);    // SendMessage WM_MOUSEMOVE (client pixels)
void    windowInjectMouseButton(Window* w, bool down);     // SendMessage WM_LBUTTONDOWN/UP

// Vulkan surface bridge (Win32 impl calls vkCreateWin32SurfaceKHR; Linux impl added later)
const char* windowSurfaceExtensionName();                 // "VK_KHR_win32_surface"
bool    windowCreateVkSurface(void* nativeWindow, void* vkInstance, void** outSurface);

} // namespace tl
