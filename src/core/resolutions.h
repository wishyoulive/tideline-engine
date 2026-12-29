#pragma once
#include <array>

namespace tl {
struct Resolution { int width, height; const char* name; };
inline constexpr std::array<Resolution, 6> resolutions{{
    {960, 540, "540p"}, {1280, 720, "720p"}, {1920, 1080, "1080p"},
    {2560, 1440, "1440p"}, {3840, 2160, "2160p"}, {7680, 4320, "4320p"}
}};
}
