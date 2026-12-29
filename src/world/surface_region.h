#pragma once
#include <cstdint>

namespace tl {

// A separate range from signed 128 m coastal strips in the same save file.
inline constexpr int surfaceRegionLevel=17;
inline constexpr int64_t surfaceRegionTag=int64_t(1)<<40;
inline constexpr int64_t surfaceFaceSize=int64_t(1)<<(2*surfaceRegionLevel);
constexpr bool surfaceRegionValid(int64_t id){
    return id>=surfaceRegionTag && id<surfaceRegionTag+6*surfaceFaceSize;
}
constexpr bool regionKeyValid(int64_t id,bool surface){
    return surface ? surfaceRegionValid(id) : id>=-150000 && id<=150000;
}

} // namespace tl
