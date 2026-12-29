// g++ -O2 -std=c++17 -Isrc tools/audio/weather_test.cpp src/core/params.cpp src/audio/{audio,acoustics}.cpp -pthread -o weather_test
#include "audio/audio.h"
#include "core/precipitation.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static void check(bool passed, const char* name){
    if(!passed){
        std::fprintf(stderr, "FAIL %s\n", name);
        std::exit(1);
    }
}

int main(){
    tl::Params p;
    p.define("weather.precipitation", -1, "", "");
    p.define("weather.airTempC", -100, "", "");
    p.define("debug.view", 0, "", "");
    p.define("sky.clouds", 0.93, "", "");
    check(tl::precipitation(p).intensity == 0, "dry fallback");
    check(tl::precipitation(p, 0.75f, 3).liquid() == 0.75f, "live rain");
    p.set("weather.precipitation", 2);
    auto rain = tl::precipitation(p);
    check(rain.liquid() == 1, "clamped manual rain");
    check(tl::lightningAt(p, rain, 2.04).flash == 0, "flashes require opt-in");
    p.define("weather.lightning", 1, "", "");
    const auto storm = tl::lightningAt(p, rain, 2.04);
    check(storm.flash > 0 && storm.flash <= 1 && storm.time == 2, "storm discharge");
    check(tl::lightningAt(p, rain, 3).flash == 0, "flash decay");
    p.set("debug.view", 7);
    check(tl::lightningAt(p, rain, 2.04).flash == 0, "diagnostic views");
    p.set("debug.view", 0);
    p.set("sky.clouds", 0.1);
    check(tl::lightningAt(p, rain, 2.04).flash == 0, "no clear sky lightning");
    p.set("sky.clouds", 0.95);
    p.set("weather.airTempC", 0.5);
    check(tl::precipitation(p).liquid() == 0.5f, "mixed phase");
    p.set("weather.airTempC", -3);
    auto snow = tl::precipitation(p);
    check(snow.intensity == 1 && snow.liquid() == 0, "dry snow");
    check(tl::lightningAt(p, snow, 2.04).flash == 0, "no snow lightning");

    // Subtract an identically seeded soundscape so any early sample is a failure.
    tl::AudioEngine baseline, stormAudio;
    check(baseline.init() && stormAudio.init(), "offline engine init");
    constexpr int sr = 48000;
    std::vector<float> ref(sr * 4), out(sr * 4);
    stormAudio.triggerThunder(0.5f, 1, 0.9f);
    baseline.renderOffline(ref.data(), sr * 2);
    stormAudio.renderOffline(out.data(), sr * 2);
    double power[2]{};
    for(size_t i = 0; i < out.size(); ++i){
        check(std::isfinite(out[i]) && std::abs(out[i]) <= 1, "bounded thunder");
        if(i < sr) check(out[i] == ref[i], "propagation delay");
        double d = out[i] - ref[i];
        power[i % 2] += d * d;
    }
    check(power[1] > 1 && power[1] > power[0], "audible spatial thunder");
    std::puts("Weather and thunder checks passed");
}
