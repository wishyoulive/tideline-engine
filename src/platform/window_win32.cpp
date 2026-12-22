// Tideline Engine — Win32 platform window / input layer.
// This is the only file that includes <windows.h> for windowing; public headers stay clean.
#include "platform/window.h"

#include <windows.h>
#include "gpu/vk.h" // volk + vkResultStr (windows.h must come first for vulkan_win32.h)

#include <cstdio>
#include <cstring>

namespace tl {

struct Window {
    HWND      hwnd = nullptr;
    HINSTANCE hinst = nullptr;
    InputState* in = nullptr;
    bool      captured = false;
    bool      cursorHidden = false;
    bool      inSizeMove = false;
    int       minW = 480, minH = 300;
    UINT      dpi = 96;
};

typedef BOOL (WINAPI *SetDpiCtxFn)(HANDLE);
typedef BOOL (WINAPI *SetDpiAwareFn)(void);
typedef BOOL (WINAPI *AdjustForDpiFn)(LPRECT, DWORD, BOOL, DWORD, UINT);
typedef UINT (WINAPI *GetDpiForSystemFn)(void);
typedef UINT (WINAPI *GetDpiForWindowFn)(HWND);

static HMODULE user32Module(){
    static HMODULE m = GetModuleHandleW(L"user32.dll");
    return m;
}

static void enableDpiAwareness(){
    static bool done = false;
    if(done) return;
    done = true;
    HMODULE u32 = user32Module();
    if(!u32) return;
    auto setCtx = (SetDpiCtxFn)(void*)GetProcAddress(u32, "SetProcessDpiAwarenessContext");
    if(setCtx){
        // DPI_AWARENESS_CONTEXT_PER_MONITOR_AWARE_V2 == (HANDLE)-4
        if(setCtx((HANDLE)(INT_PTR)-4)) return;
    }
    auto setAware = (SetDpiAwareFn)(void*)GetProcAddress(u32, "SetProcessDPIAware");
    if(setAware) setAware();
}

static UINT systemDpi(){
    static GetDpiForSystemFn fn = nullptr;
    static bool probed = false;
    if(!probed){
        probed = true;
        HMODULE u32 = user32Module();
        if(u32) fn = (GetDpiForSystemFn)(void*)GetProcAddress(u32, "GetDpiForSystem");
    }
    if(fn){ UINT d = fn(); if(d >= 48) return d; }
    return 96;
}

static void adjustWindowRectExDpi(RECT* rc, DWORD style, DWORD exStyle, UINT dpi){
    static AdjustForDpiFn fn = nullptr;
    static bool probed = false;
    if(!probed){
        probed = true;
        HMODULE u32 = user32Module();
        if(u32) fn = (AdjustForDpiFn)(void*)GetProcAddress(u32, "AdjustWindowRectExForDpi");
    }
    if(fn && dpi) fn(rc, style, FALSE, exStyle, dpi);
    else AdjustWindowRectEx(rc, style, FALSE, exStyle);
}

static LRESULT CALLBACK tlWndProc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp){
    Window* w = nullptr;
    if(msg == WM_NCCREATE){
        CREATESTRUCTW* cs = (CREATESTRUCTW*)lp;
        w = (Window*)cs->lpCreateParams;
        if(w){
            w->hwnd = hwnd;
            SetWindowLongPtrW(hwnd, GWLP_USERDATA, (LONG_PTR)w);
        }
    } else {
        w = (Window*)GetWindowLongPtrW(hwnd, GWLP_USERDATA);
    }
    if(!w) return DefWindowProcW(hwnd, msg, wp, lp);
    InputState* in = w->in;

    switch(msg){
    case WM_ERASEBKGND:
        return 1;

    case WM_PAINT: {
        PAINTSTRUCT ps;
        BeginPaint(hwnd, &ps);
        EndPaint(hwnd, &ps);
        return 0;
    }

    case WM_SIZE: {
        if(wp == SIZE_MINIMIZED){
            if(in) in->minimized = true;
            return 0;
        }
        int cw = (int)LOWORD(lp), ch = (int)HIWORD(lp);
        if(in){
            in->minimized = false;
            if(cw > 0 && ch > 0){ in->clientW = cw; in->clientH = ch; }
            in->resized = true;
        }
        return 0;
    }

    case WM_GETMINMAXINFO: {
        MINMAXINFO* mm = (MINMAXINFO*)lp;
        RECT rc{0, 0, w->minW, w->minH};
        adjustWindowRectExDpi(&rc, WS_OVERLAPPEDWINDOW, 0, w->dpi);
        mm->ptMinTrackSize.x = rc.right - rc.left;
        mm->ptMinTrackSize.y = rc.bottom - rc.top;
        return 0;
    }

    case WM_ENTERSIZEMOVE:
        w->inSizeMove = true;
        return 0;

    case WM_EXITSIZEMOVE:
        w->inSizeMove = false;
        if(in) in->resized = true;
        return 0;

    case WM_KEYDOWN:
    case WM_SYSKEYDOWN: {
        int vk = (int)wp;
        bool sys = (msg == WM_SYSKEYDOWN);
        if(in && vk >= 0 && vk < 256){
            bool rep = ((lp >> 30) & 1) != 0;
            in->keyDown[vk] = true;
            if(rep) in->keyRepeat[vk] = true;
            else if(!in->keyPressed[vk]) in->keyPressed[vk] = true;
        }
        // Let Alt+F4 / Alt+Space / Alt taps reach DefWindowProc so the system menu & close work.
        if(sys && (vk == VK_F4 || vk == VK_SPACE || vk == VK_MENU))
            return DefWindowProcW(hwnd, msg, wp, lp);
        return 0;
    }

    case WM_KEYUP:
    case WM_SYSKEYUP: {
        int vk = (int)wp;
        bool sys = (msg == WM_SYSKEYUP);
        if(in && vk >= 0 && vk < 256){
            in->keyDown[vk] = false;
            in->keyPressed[vk] = false;
            in->keyRepeat[vk] = false;
        }
        if(sys && (vk == VK_F4 || vk == VK_SPACE || vk == VK_MENU))
            return DefWindowProcW(hwnd, msg, wp, lp);
        return 0;
    }

    case WM_SYSCOMMAND:
        // Swallow SC_KEYMENU (bare Alt tap) so the app never enters the modal menu loop.
        if((wp & 0xFFF0) == SC_KEYMENU) return 0;
        return DefWindowProcW(hwnd, msg, wp, lp);

    case WM_CHAR: {
        unsigned ch = (unsigned)wp;
        if(in && (ch == 8 || ch == 9 || ch == 13 || (ch >= 32 && ch <= 126))){
            if(in->textCount < (int)sizeof(in->text)) in->text[in->textCount++] = (char)ch;
        }
        return 0;
    }

    case WM_INPUT: {
        if(in){
            RAWINPUT raw;
            UINT size = sizeof(raw);
            UINT got = GetRawInputData((HRAWINPUT)lp, RID_INPUT, &raw, &size, sizeof(RAWINPUTHEADER));
            if(got != (UINT)-1 && raw.header.dwType == RIM_TYPEMOUSE){
                const RAWMOUSE& m = raw.data.mouse;
                if((m.usFlags & MOUSE_MOVE_ABSOLUTE) == 0 && w->captured){
                    in->mouseDX += (int)m.lLastX;
                    in->mouseDY += (int)m.lLastY;
                }
                // Wheel is taken from legacy WM_MOUSEWHEEL only; counting RI_MOUSE_WHEEL too
                // would double-count every notch because raw + legacy are both delivered.
            }
        }
        return DefWindowProcW(hwnd, msg, wp, lp);
    }

    case WM_MOUSEWHEEL:
        if(in && in->focused) in->wheel += (float)GET_WHEEL_DELTA_WPARAM(wp) / (float)WHEEL_DELTA;
        return 0;

    case WM_MOUSEMOVE:
        if(in){
            int mx = (int)(short)LOWORD(lp);
            int my = (int)(short)HIWORD(lp);
            if(mx < 0) mx = 0;
            if(my < 0) my = 0;
            in->mouseX = mx; in->mouseY = my;
            in->mouseHasPos = true;
        }
        return 0;

    case WM_LBUTTONDOWN:
        if(in){ if(!in->lButton) in->keyPressed[VK_LBUTTON] = true; in->lButton = true; }
        return 0;
    case WM_LBUTTONUP:
        if(in) in->lButton = false;
        return 0;
    case WM_RBUTTONDOWN:
        if(in){ if(!in->rButton) in->keyPressed[VK_RBUTTON] = true; in->rButton = true; }
        return 0;
    case WM_RBUTTONUP:
        if(in) in->rButton = false;
        return 0;

    case WM_ACTIVATE: {
        bool active = (LOWORD(wp) != WA_INACTIVE);
        if(in){
            in->focused = active;
            if(!active){
                windowSetMouseCaptured(w, false);
                in->clearAll();
            }
        }
        return 0;
    }
    case WM_SETFOCUS:
        if(in){ in->focused = true; in->lButton = false; in->rButton = false; }
        return 0;
    case WM_KILLFOCUS:
        if(in){
            in->focused = false;
            windowSetMouseCaptured(w, false);
            in->clearAll();
        }
        return 0;

    case WM_DPICHANGED: {
        w->dpi = (UINT)HIWORD(wp);
        const RECT* sug = (const RECT*)lp;
        if(sug){
            SetWindowPos(hwnd, nullptr, sug->left, sug->top, sug->right - sug->left, sug->bottom - sug->top,
                         SWP_NOZORDER | SWP_NOACTIVATE);
        }
        if(in) in->resized = true;
        return 0;
    }
    case WM_DISPLAYCHANGE:
        if(in) in->resized = true;
        return 0;

    case WM_CLOSE:
        if(in) in->quitRequested = true;
        return 0;

    case WM_DESTROY:
        if(in) in->quitRequested = true;
        PostQuitMessage(0);
        return 0;

    default:
        break;
    }
    return DefWindowProcW(hwnd, msg, wp, lp);
}

Window* windowCreate(const WindowDesc& desc, InputState* sink){
    enableDpiAwareness();

    Window* w = new Window();
    w->in = sink;
    w->minW = desc.minW > 0 ? desc.minW : 160;
    w->minH = desc.minH > 0 ? desc.minH : 120;
    w->hinst = GetModuleHandleW(nullptr);
    w->dpi = systemDpi();

    if(sink){
        sink->focused = true;
        sink->minimized = false;
        sink->resized = false;
        sink->quitRequested = false;
        sink->clientW = desc.width > 0 ? desc.width : 1600;
        sink->clientH = desc.height > 0 ? desc.height : 900;
    }

    static bool classRegistered = false;
    if(!classRegistered){
        WNDCLASSEXW wc{};
        wc.cbSize = sizeof(wc);
        wc.style = CS_HREDRAW | CS_VREDRAW;
        wc.lpfnWndProc = tlWndProc;
        wc.hInstance = w->hinst;
        wc.hIcon = LoadIconW(nullptr, (LPCWSTR)(ULONG_PTR)IDI_APPLICATION);
        wc.hCursor = LoadCursorW(nullptr, (LPCWSTR)(ULONG_PTR)IDC_ARROW);
        wc.hbrBackground = (HBRUSH)GetStockObject(BLACK_BRUSH);
        wc.lpszClassName = L"TidelineWndClass";
        if(!RegisterClassExW(&wc)){
            DWORD err = GetLastError();
            if(err != ERROR_CLASS_ALREADY_EXISTS){
                fprintf(stderr, "[platform] RegisterClassExW failed (err %lu)\n", (unsigned long)err);
            }
        }
        classRegistered = true;
    }

    int cw = desc.width > 0 ? desc.width : 1600;
    int ch = desc.height > 0 ? desc.height : 900;
    RECT rc{0, 0, cw, ch};
    DWORD style = WS_OVERLAPPEDWINDOW;
    adjustWindowRectExDpi(&rc, style, 0, w->dpi);
    int ow = rc.right - rc.left, oh = rc.bottom - rc.top;
    RECT work{};
    if(SystemParametersInfoW(SPI_GETWORKAREA, 0, &work, 0)){
        int maxW = work.right - work.left;
        int maxH = work.bottom - work.top;
        if(maxW > 0 && ow > maxW) ow = maxW;
        if(maxH > 0 && oh > maxH) oh = maxH;
    }

    w->hwnd = CreateWindowExW(0, L"TidelineWndClass", desc.title ? desc.title : L"Tideline Engine", style,
                              CW_USEDEFAULT, CW_USEDEFAULT, ow, oh, nullptr, nullptr, w->hinst, w);
    if(!w->hwnd){
        fprintf(stderr, "[platform] CreateWindowExW failed (err %lu)\n", (unsigned long)GetLastError());
        delete w;
        return nullptr;
    }

    ShowWindow(w->hwnd, SW_SHOW);
    UpdateWindow(w->hwnd);

    RECT cr;
    if(GetClientRect(w->hwnd, &cr) && sink){
        int a = cr.right - cr.left, b = cr.bottom - cr.top;
        if(a > 0 && b > 0){ sink->clientW = a; sink->clientH = b; }
    }
    if(sink){
        // swallow the synthetic startup WM_SIZE/WM_ACTIVATE edges
        sink->resized = false;
        sink->minimized = false;
        sink->quitRequested = false;
        // Contract default is focused=true; real WM_ACTIVATE/WM_KILLFOCUS messages update it
        // (a background launch may not be granted foreground focus at creation time).
        sink->focused = true;
        for(int i = 0; i < 256; i++){ sink->keyDown[i] = false; sink->keyPressed[i] = false; sink->keyRepeat[i] = false; }
        sink->lButton = sink->rButton = false;
        sink->textCount = 0;
        sink->mouseDX = sink->mouseDY = 0;
        sink->wheel = 0.0f;
    }

    // Raw relative mouse input (used for FPS mouse-look while captured).
    RAWINPUTDEVICE rid{};
    rid.usUsagePage = 0x01; // HID_USAGE_PAGE_GENERIC
    rid.usUsage = 0x02;     // HID_USAGE_GENERIC_MOUSE
    rid.dwFlags = 0;
    rid.hwndTarget = w->hwnd;
    if(!RegisterRawInputDevices(&rid, 1, sizeof(rid))){
        fprintf(stderr, "[platform] RegisterRawInputDevices failed (err %lu)\n", (unsigned long)GetLastError());
    }

    return w;
}

void windowDestroy(Window* w){
    if(!w) return;
    if(w->hwnd){
        windowSetMouseCaptured(w, false);
        ClipCursor(nullptr);
        DestroyWindow(w->hwnd);
        w->hwnd = nullptr;
    }
    delete w;
}

void windowPumpMessages(Window* w){
    if(!w) return;
    MSG msg;
    while(PeekMessageW(&msg, nullptr, 0, 0, PM_REMOVE)){
        if(msg.message == WM_QUIT){
            if(w->in) w->in->quitRequested = true;
            break;
        }
        TranslateMessage(&msg);
        DispatchMessageW(&msg);
    }
}

void windowSetTitle(Window* w, const char* asciiUtf8){
    if(!w || !w->hwnd || !asciiUtf8) return;
    wchar_t buf[512];
    buf[0] = 0;
    int n = MultiByteToWideChar(CP_UTF8, 0, asciiUtf8, -1, buf, (int)(sizeof(buf) / sizeof(buf[0])) - 1);
    if(n <= 0){
        n = MultiByteToWideChar(CP_ACP, 0, asciiUtf8, -1, buf, (int)(sizeof(buf) / sizeof(buf[0])) - 1);
        if(n <= 0) buf[0] = 0;
    }
    buf[511] = 0;
    SetWindowTextW(w->hwnd, buf);
}

void windowSetMouseCaptured(Window* w, bool captured){
    if(!w || !w->hwnd) return;
    if(captured == w->captured){
        if(w->in) w->in->mouseCaptured = captured;
        return;
    }
    if(captured){
        w->captured = true;
        if(w->in) w->in->mouseCaptured = true;
        if(!w->cursorHidden){
            int guard = 0;
            while(ShowCursor(FALSE) >= 0 && ++guard < 32){}
            w->cursorHidden = true;
        }
        SetCapture(w->hwnd);
        RECT cr;
        GetClientRect(w->hwnd, &cr);
        POINT a{cr.left, cr.top}, b{cr.right, cr.bottom};
        ClientToScreen(w->hwnd, &a);
        ClientToScreen(w->hwnd, &b);
        RECT clip{a.x, a.y, b.x, b.y};
        ClipCursor(&clip);
        POINT c{(a.x + b.x) / 2, (a.y + b.y) / 2};
        SetCursorPos(c.x, c.y);
    } else {
        w->captured = false;
        if(w->in) w->in->mouseCaptured = false;
        ClipCursor(nullptr);
        if(w->cursorHidden){
            int guard = 0;
            while(ShowCursor(TRUE) < 0 && ++guard < 32){}
            w->cursorHidden = false;
        }
        if(GetCapture() == w->hwnd) ReleaseCapture();
    }
}

void windowResizeClient(Window* w, int cw, int ch){
    if(!w || !w->hwnd) return;
    if(cw < 1) cw = 1;
    if(ch < 1) ch = 1;
    if(IsZoomed(w->hwnd) || IsIconic(w->hwnd)) ShowWindow(w->hwnd, SW_RESTORE);
    DWORD style = (DWORD)GetWindowLongPtrW(w->hwnd, GWL_STYLE);
    DWORD exStyle = (DWORD)GetWindowLongPtrW(w->hwnd, GWL_EXSTYLE);
    RECT rc{0, 0, cw, ch};
    adjustWindowRectExDpi(&rc, style, exStyle, w->dpi);
    SetWindowPos(w->hwnd, nullptr, 0, 0, rc.right - rc.left, rc.bottom - rc.top,
                 SWP_NOMOVE | SWP_NOZORDER | SWP_NOACTIVATE);
    RECT cr;
    if(GetClientRect(w->hwnd, &cr)){
        int a = cr.right - cr.left, b = cr.bottom - cr.top;
        if(w->in){
            if(a > 0 && b > 0){ w->in->clientW = a; w->in->clientH = b; }
            w->in->resized = true;
        }
    }
}

void windowMinimize(Window* w, bool minimize){
    if(!w || !w->hwnd) return;
    ShowWindow(w->hwnd, minimize ? SW_MINIMIZE : SW_RESTORE);
}

float windowDpiScale(Window* w){
    if(!w || !w->hwnd) return 1.0f;
    static GetDpiForWindowFn fn = nullptr;
    static bool probed = false;
    if(!probed){
        probed = true;
        HMODULE u32 = user32Module();
        if(u32) fn = (GetDpiForWindowFn)(void*)GetProcAddress(u32, "GetDpiForWindow");
    }
    UINT d = fn ? fn(w->hwnd) : (w->dpi ? w->dpi : 96);
    if(!d) d = 96;
    return (float)d / 96.0f;
}

int windowClientSize(Window* w, int& w_, int& h_){
    w_ = 0;
    h_ = 0;
    if(!w || !w->hwnd) return 0;
    RECT rc;
    if(!GetClientRect(w->hwnd, &rc)) return 0;
    w_ = rc.right - rc.left;
    h_ = rc.bottom - rc.top;
    return (w_ > 0 && h_ > 0) ? 1 : 0;
}

void* windowNativeHandle(Window* w){
    return w ? (void*)w->hwnd : nullptr;
}

void windowInjectKey(Window* w, int vk, bool down){
    if(!w || !w->hwnd) return;
    UINT scan = MapVirtualKeyW((UINT)vk, MAPVK_VK_TO_VSC) & 0xFF;
    LPARAM lp = (LPARAM)1 | ((LPARAM)scan << 16);
    if(!down) lp |= (LPARAM)(1u << 30) | (LPARAM)(1u << 31);
    SendMessageW(w->hwnd, down ? WM_KEYDOWN : WM_KEYUP, (WPARAM)(UINT)vk, lp);
}

void windowInjectChar(Window* w, unsigned int ch){
    if(!w || !w->hwnd) return;
    SendMessageW(w->hwnd, WM_CHAR, (WPARAM)ch, (LPARAM)1);
}

void windowInjectMouseDelta(Window* w, int dx, int dy){
    if(!w || !w->in) return;
    w->in->mouseDX += dx;
    w->in->mouseDY += dy;
}

void windowInjectMouseMove(Window* w, int x, int y){
    if(!w || !w->hwnd) return;
    if(x < 0) x = 0;
    if(y < 0) y = 0;
    SendMessageW(w->hwnd, WM_MOUSEMOVE, 0, MAKELPARAM((short)x, (short)y));
}

void windowInjectMouseButton(Window* w, bool down){
    if(!w || !w->hwnd) return;
    SendMessageW(w->hwnd, down ? WM_LBUTTONDOWN : WM_LBUTTONUP, MK_LBUTTON, MAKELPARAM(0, 0));
}

const char* windowSurfaceExtensionName(){
    return VK_KHR_WIN32_SURFACE_EXTENSION_NAME;
}

bool windowCreateVkSurface(void* nativeWindow, void* vkInstance, void** outSurface){
    if(!nativeWindow || !vkInstance || !outSurface) return false;
    *outSurface = nullptr;
    if(!vkCreateWin32SurfaceKHR){
        fprintf(stderr, "[platform] vkCreateWin32SurfaceKHR not loaded\n");
        return false;
    }
    VkWin32SurfaceCreateInfoKHR ci{};
    ci.sType = VK_STRUCTURE_TYPE_WIN32_SURFACE_CREATE_INFO_KHR;
    ci.pNext = nullptr;
    ci.flags = 0;
    ci.hinstance = GetModuleHandleW(nullptr);
    ci.hwnd = (HWND)nativeWindow;
    VkSurfaceKHR s = VK_NULL_HANDLE;
    VkResult r = vkCreateWin32SurfaceKHR((VkInstance)vkInstance, &ci, nullptr, &s);
    if(r != VK_SUCCESS){
        fprintf(stderr, "[platform] vkCreateWin32SurfaceKHR failed: %s (%d)\n", vkResultStr(r), (int)r);
        return false;
    }
    *outSurface = (void*)s;
    return true;
}

} // namespace tl
