#pragma once
#include <cstdint>
#include <string>

namespace tl {
void defineMissionParams();
int runMission(uint32_t seed, const std::string& path, double seconds=6000);
}
