// Tideline Engine — standalone procedural audio test/renderer.
// Deterministically renders offline scenarios to 48 kHz stereo 16-bit WAVs and
// verifies numeric properties (finite, peak, DC, RMS, band balance, determinism).
// Optional --live runs a short WASAPI smoke test (skips gracefully if unavailable).
#include "audio/audio.h"
#include "audio/acoustics.h"
#include "audio/shore_events.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

using namespace tl;

namespace {

constexpr uint32_t kSr = 48000;
constexpr uint32_t kBlock = 480; // 10 ms callback blocks

struct StepEvent {
    double time = 0.0;
    FootstepSurface surface = FootstepSurface::DrySand;
    float strength = 1.0f;
    float pan = 0.0f;
};

struct Scenario {
    std::string name;
    double duration = 10.0;
    AudioParams p0;
    AudioParams p1;
    double switchTime = 1e9;
    std::vector<StepEvent> steps;
    double analysisStart = 0.0;
};

struct Stats {
    uint32_t frames = 0;
    uint64_t nonFinite = 0;
    float peak = 0.0f;
    float rms = 0.0f;
    float dcL = 0.0f, dcR = 0.0f;
    float crest = 0.0f;
    float bandLow = 0.0f, bandMid = 0.0f, bandHigh = 0.0f; // fractions of 20..12k energy
    float totalEnergy = 0.0f;
};

void writeWav16(const std::filesystem::path& path, const std::vector<float>& interleaved, uint32_t sr) {
    std::ofstream f(path, std::ios::binary);
    if (!f) { std::printf("  ERROR: cannot open %s\n", path.string().c_str()); return; }
    uint32_t frames = (uint32_t)(interleaved.size() / 2);
    uint32_t dataBytes = frames * 4;
    uint32_t riffSize = 36 + dataBytes;
    uint16_t fmtTag = 1, channels = 2, bits = 16, blockAlign = 4;
    uint32_t byteRate = sr * 4;
    uint32_t fmtSize = 16;
    uint32_t dataSize = dataBytes;
    f.write("RIFF", 4); f.write((const char*)&riffSize, 4); f.write("WAVE", 4);
    f.write("fmt ", 4); f.write((const char*)&fmtSize, 4); f.write((const char*)&fmtTag, 2);
    f.write((const char*)&channels, 2); f.write((const char*)&sr, 4);
    f.write((const char*)&byteRate, 4); f.write((const char*)&blockAlign, 2);
    f.write((const char*)&bits, 2);
    f.write("data", 4); f.write((const char*)&dataSize, 4);
    std::vector<int16_t> pcm(frames * 2);
    for (size_t i = 0; i < pcm.size(); ++i) {
        float v = interleaved[i];
        if (!std::isfinite(v)) v = 0.0f;
        v = std::max(-1.0f, std::min(1.0f, v));
        long r = std::lrintf(v * 32767.0f);
        pcm[i] = (int16_t)std::max(-32768L, std::min(32767L, r));
    }
    f.write((const char*)pcm.data(), (std::streamsize)pcm.size() * 2);
}

void fft(std::vector<std::complex<double>>& a) {
    size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * 3.14159265358979323846 / (double)len;
        std::complex<double> wlen(std::cos(ang), std::sin(ang));
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w(1.0, 0.0);
            for (size_t k = 0; k < len / 2; ++k) {
                std::complex<double> u = a[i + k];
                std::complex<double> v = a[i + k + len / 2] * w;
                a[i + k] = u + v;
                a[i + k + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

Stats analyze(const std::vector<float>& buf, double analysisStartSec) {
    Stats s;
    uint32_t totalFrames = (uint32_t)(buf.size() / 2);
    uint32_t startFrame = (uint32_t)std::min<double>(totalFrames, std::max(0.0, analysisStartSec) * kSr);
    s.frames = totalFrames;
    double sumL = 0.0, sumR = 0.0, sumSq = 0.0;
    float peak = 0.0f;
    uint64_t count = 0;
    for (uint32_t i = 0; i < totalFrames; ++i) {
        float l = buf[2 * i], r = buf[2 * i + 1];
        if (!std::isfinite(l)) { s.nonFinite++; l = 0.0f; }
        if (!std::isfinite(r)) { s.nonFinite++; r = 0.0f; }
        if (i >= startFrame) {
            peak = std::max(peak, std::max(std::fabs(l), std::fabs(r)));
            sumL += l; sumR += r;
            sumSq += (double)l * l + (double)r * r;
            ++count;
        }
    }
    if (count == 0) count = 1;
    s.peak = peak;
    s.rms = (float)std::sqrt(sumSq / (2.0 * count));
    s.dcL = (float)(sumL / count);
    s.dcR = (float)(sumR / count);
    s.crest = s.rms > 1e-9f ? s.peak / s.rms : 0.0f;

    // Band balance via Hann-windowed radix-2 FFT over the analysis region.
    const size_t N = 4096;
    const size_t hop = N / 2;
    std::vector<std::complex<double>> x(N);
    double low = 0.0, mid = 0.0, high = 0.0;
    const uint32_t endFrame = totalFrames;
    if (endFrame > startFrame + N) {
        for (uint32_t pos = startFrame; pos + N <= endFrame; pos += hop) {
            for (size_t i = 0; i < N; ++i) {
                uint32_t idx = pos + (uint32_t)i;
                double m = 0.5 * ((double)buf[2 * idx] + (double)buf[2 * idx + 1]);
                double w = 0.5 - 0.5 * std::cos(2.0 * 3.14159265358979323846 * (double)i / (double)(N - 1));
                x[i] = std::complex<double>(m * w, 0.0);
            }
            fft(x);
            for (size_t k = 1; k < N / 2; ++k) {
                double freq = (double)k * (double)kSr / (double)N;
                double p = std::norm(x[k]);
                if (freq >= 20.0 && freq < 200.0) low += p;
                else if (freq >= 200.0 && freq < 2000.0) mid += p;
                else if (freq >= 2000.0 && freq < 12000.0) high += p;
            }
        }
    }
    double tot = low + mid + high;
    s.totalEnergy = (float)tot;
    if (tot > 0.0) {
        s.bandLow = (float)(low / tot);
        s.bandMid = (float)(mid / tot);
        s.bandHigh = (float)(high / tot);
    }
    return s;
}

std::vector<float> renderScenario(const Scenario& sc) {
    AudioEngine eng;
    eng.init(kSr, 0x71D31AE5u);
    eng.updateParams(sc.p0);
    uint32_t totalFrames = (uint32_t)std::llround(sc.duration * kSr);
    std::vector<float> out((size_t)totalFrames * 2u, 0.0f);
    size_t nextStep = 0;
    uint32_t pos = 0;
    while (pos < totalFrames) {
        double t = (double)pos / kSr;
        if (t >= sc.switchTime) eng.updateParams(sc.p1);
        while (nextStep < sc.steps.size() && sc.steps[nextStep].time <= t + 1e-9) {
            const StepEvent& e = sc.steps[nextStep++];
            eng.triggerFootstep(e.surface, e.strength, e.pan);
        }
        uint32_t chunk = std::min<uint32_t>(kBlock, totalFrames - pos);
        eng.renderOffline(out.data() + (size_t)pos * 2u, chunk);
        pos += chunk;
    }
    eng.shutdown();
    return out;
}

std::vector<float> renderQuickDeterministic(double seconds) {
    AudioEngine eng;
    eng.init(kSr, 0x1234ABCDu);
    AudioParams p;
    p.windSpeed = 8.0f; p.windDirRel = 0.4f; p.waveEnergy = 0.7f; p.shoreFlow = 0.8f;
    p.foam = 0.4f; p.masterVolume = 0.8f;
    eng.updateParams(p);
    uint32_t frames = (uint32_t)std::llround(seconds * kSr);
    std::vector<float> out((size_t)frames * 2u, 0.0f);
    uint32_t pos = 0;
    while (pos < frames) {
        uint32_t chunk = std::min<uint32_t>(kBlock, frames - pos);
        eng.renderOffline(out.data() + (size_t)pos * 2u, chunk);
        pos += chunk;
    }
    eng.shutdown();
    return out;
}

bool check(bool cond, const char* what) {
    std::printf("  [%s] %s\n", cond ? "PASS" : "FAIL", what);
    return cond;
}

static float testGroundFlat(void*, float, float) { return 0.0f; }
static float testGroundRidge(void*, float x, float z) {
    (void)x;
    float d = (z - 5.0f) / 0.6f;
    return 4.0f * std::exp(-d * d);
}
static float testWaterBed(void*, float, float) { return -2.0f; }

int runLiveSmoke() {
    std::printf("\n--- live WASAPI smoke ---\n");
    AudioEngine eng;
    if (!eng.init(kSr)) {
        std::printf("  live: init failed (skip)\n");
        return 0;
    }
    bool started = eng.start();
    std::printf("  live: start=%d status='%s'\n", (int)started, eng.statusMessage());
    auto t0 = std::chrono::steady_clock::now();
    AudioParams p;
    p.windSpeed = 9.0f; p.windDirRel = -0.6f; p.waveEnergy = 0.8f;
    p.shoreFlow = 0.9f; p.foam = 0.4f; p.underwater = 0.0f; p.masterVolume = 0.75f;
    int ticks = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < 1.5) {
        p.windDirRel = -0.6f + 0.4f * (float)std::sin(ticks * 0.03f);
        eng.updateParams(p);
        if (ticks == 30) eng.triggerFootstep(FootstepSurface::WetSand, 0.8f, 0.2f);
        ++ticks;
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    std::printf("  live: deviceActive=%d status='%s' running=%d\n",
                (int)eng.isDeviceActive(), eng.statusMessage(), (int)eng.isRunning());
    if (!eng.isDeviceActive()) {
        std::printf("  live: no usable WASAPI endpoint -> silent fallback verified (skip, not a failure)\n");
    }
    eng.stop();
    eng.shutdown();
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    bool doLive = false;
    bool liveOnly = false;
    std::filesystem::path outDir = "tools/audio/out";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--live") doLive = true;
        else if (a == "--live-only") { doLive = true; liveOnly = true; }
        else if (a == "--out" && i + 1 < argc) outDir = argv[++i];
    }
    if (liveOnly) return runLiveSmoke();

    std::filesystem::create_directories(outDir);

    std::vector<Scenario> scenarios;

    // 1) Calm beach: light breeze, tiny shore flow, gentle foam.
    {
        Scenario sc;
        sc.name = "calm_beach";
        sc.duration = 10.0;
        sc.p0.windSpeed = 3.0f;
        sc.p0.windDirRel = 0.35f;
        sc.p0.waveEnergy = 0.22f;
        sc.p0.shoreFlow = 0.12f;
        sc.p0.foam = 0.10f;
        sc.p0.masterVolume = 0.8f;
        scenarios.push_back(sc);
    }

    // 2) Strong surf + wind: energetic swash, fast shore flow, heavy foam.
    {
        Scenario sc;
        sc.name = "storm_surf_wind";
        sc.duration = 10.0;
        sc.p0.windSpeed = 18.0f;
        sc.p0.windDirRel = -0.8f;
        sc.p0.waveEnergy = 1.45f;
        sc.p0.shoreFlow = 1.8f;
        sc.p0.foam = 0.90f;
        sc.p0.masterVolume = 0.8f;
        scenarios.push_back(sc);
    }

    // 3) Footsteps sequence over a quiet beach: dry sand, wet sand, wading.
    {
        Scenario sc;
        sc.name = "footsteps";
        sc.duration = 10.0;
        sc.p0.windSpeed = 2.0f;
        sc.p0.windDirRel = 0.2f;
        sc.p0.waveEnergy = 0.12f;
        sc.p0.shoreFlow = 0.05f;
        sc.p0.foam = 0.06f;
        sc.p0.masterVolume = 0.8f;
        FootstepSurface surf[3] = { FootstepSurface::DrySand, FootstepSurface::WetSand, FootstepSurface::Wading };
        float pans[3] = { -0.35f, 0.15f, 0.45f };
        for (int i = 0; i < 12; ++i) {
            StepEvent e;
            e.time = 0.8 + 0.72 * i;
            e.surface = surf[i % 3];
            e.strength = 0.75f + 0.08f * (i % 4);
            e.pan = pans[(i / 3) % 3];
            sc.steps.push_back(e);
        }
        scenarios.push_back(sc);
    }

    // 4) Underwater: same moderate surf above water for 0.8 s, then submerged.
    {
        Scenario sc;
        sc.name = "underwater";
        sc.duration = 10.0;
        sc.switchTime = 0.8;
        sc.p0.windSpeed = 10.0f;
        sc.p0.windDirRel = -0.3f;
        sc.p0.waveEnergy = 1.0f;
        sc.p0.shoreFlow = 1.0f;
        sc.p0.foam = 0.5f;
        sc.p0.underwater = 0.0f;
        sc.p0.underwaterDepth = 0.0f;
        sc.p0.masterVolume = 0.8f;
        sc.p1 = sc.p0;
        sc.p1.underwater = 1.0f;
        sc.p1.underwaterDepth = 1.6f;
        sc.analysisStart = 2.5; // skip transition
        sc.steps.push_back({ 4.2, FootstepSurface::Wading, 0.7f, 0.1f });
        scenarios.push_back(sc);
    }

    bool allOk = true;
    Stats stats[4];
    for (size_t si = 0; si < scenarios.size(); ++si) {
        const Scenario& sc = scenarios[si];
        auto rt0 = std::chrono::steady_clock::now();
        auto buf = renderScenario(sc);
        double renderSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - rt0).count();
        auto path = outDir / (sc.name + ".wav");
        writeWav16(path, buf, kSr);
        Stats st = analyze(buf, sc.analysisStart);
        stats[si] = st;

        std::printf("\n=== %s ===\n", sc.name.c_str());
        std::printf("  file: %s (%zu bytes)\n", path.string().c_str(),
                    (size_t)std::filesystem::file_size(path));
        std::printf("  render: %.2fs audio in %.3fs -> %.2f%% of one core at realtime\n",
                    sc.duration, renderSec, 100.0 * renderSec / sc.duration);
        std::printf("  frames=%u nonFinite=%llu peak=%.4f rms=%.4f crest=%.2f dcL=%.5f dcR=%.5f\n",
                    st.frames, (unsigned long long)st.nonFinite, st.peak, st.rms, st.crest, st.dcL, st.dcR);
        std::printf("  bands: low(20-200)=%.3f mid(200-2k)=%.3f high(2k-12k)=%.3f (energy=%.3e)\n",
                    st.bandLow, st.bandMid, st.bandHigh, st.totalEnergy);

        allOk &= check(st.nonFinite == 0, "no NaN/Inf");
        allOk &= check(st.peak <= 0.9501f, "peak <= 0.95");
        allOk &= check(std::fabs(st.dcL) < 0.003f && std::fabs(st.dcR) < 0.003f, "|DC| < 0.003");
        allOk &= check(st.rms > 0.004f && st.rms < 0.45f, "RMS in sensible range 0.004..0.45");
        allOk &= check(st.totalEnergy > 0.0f, "band analysis has energy");

        if (sc.name == "calm_beach") {
            allOk &= check(st.rms > 0.012f && st.rms < 0.12f, "calm RMS 0.012..0.12");
            allOk &= check(st.bandMid > 0.10f, "calm has mid-band surf body");
            allOk &= check(st.bandHigh < 0.60f, "calm not dominated by hiss");
        } else if (sc.name == "storm_surf_wind") {
            allOk &= check(st.rms > 0.08f && st.rms < 0.40f, "storm RMS 0.08..0.40");
            allOk &= check(st.bandLow > 0.04f, "storm has low rumble");
            allOk &= check(st.bandMid > 0.15f, "storm has mid surf body");
            allOk &= check(st.bandHigh > 0.01f, "storm has high hiss/foam");
        } else if (sc.name == "footsteps") {
            allOk &= check(st.crest > 2.5f, "footstep transients give crest factor > 2.5");
            allOk &= check(st.rms > 0.006f, "footstep scene non-silent");
            allOk &= check(st.bandMid > 0.10f, "footstep granular energy present in mid band");
        } else if (sc.name == "underwater") {
            allOk &= check(st.rms > 0.03f && st.rms < 0.40f, "underwater RMS 0.03..0.40");
            allOk &= check(st.bandHigh < 0.05f, "underwater high band strongly reduced (<5%)");
            allOk &= check(st.bandLow + st.bandMid > 0.90f, "underwater energy is low/mid dominated");
        }
    }

    // Cross-scenario checks
    std::printf("\n=== cross-scenario ===\n");
    allOk &= check(stats[1].rms > stats[0].rms * 2.0f, "storm RMS > 2x calm RMS");
    allOk &= check(stats[3].bandHigh < stats[1].bandHigh * 0.35f,
                   "underwater high-band fraction < 0.35x storm");

    // Exercise the actual runtime BVH and tile mapping without Vulkan or a device.
    {
        std::printf("\n=== rock mesh and solver-driven events ===\n");
        std::vector<float> verts;
        std::vector<uint32_t> indices;
        // Nine thin triangles force a BVH split. Only the last blocks this ray.
        for (int i=8; i>=0; --i) {
            float x = float(i);
            for (V3 p : {V3{x,0,-1}, V3{x,0,1}, V3{x,2,0}}) {
                indices.push_back(uint32_t(verts.size()/12));
                verts.insert(verts.end(), {p.x,p.y,p.z, 0,0,0, 0,0,0, 1,0,0});
            }
        }
        std::vector<RockRec> rocks(1);
        std::vector<MaterialRec> mats(2);
        rocks[0].ident.y = 1;
        mats[1].p[5].w = 250000;
        AcousticRockMesh mesh;
        mesh.build(verts, indices, rocks, mats);
        AcousticRockMesh::Hit hit;
        allOk &= check(mesh.intersect({-2,1,0},{1,0,0},10,hit) && hit.t == 2 &&
                       hit.material == 1 && hit.normal.x < -0.99f, "nearest triangle and material ID");
        allOk &= check(!mesh.intersect({-2,1,0},{1,0,0},2,hit) &&
                       !mesh.intersect({-2,1,0.9f},{1,0,0},10,hit), "endpoint and empty part of bounding box stay clear");
        AcousticScene sc;
        sc.surfSources[0] = {0.8f,1,0,1,0.9f};
        sc.surfSourceCount = 1;
        float listener[3] = {-2,1,0};
        acoustics::PropSnapshot clear, blocked, porous;
        acoustics::buildPropagationSnapshot(sc,listener,0,clear);
        sc.rockMesh = &mesh;
        acoustics::buildPropagationSnapshot(sc,listener,0,blocked);
        mats[1].p[0].w = 0.18f;
        mesh.build(verts, indices, rocks, mats);
        acoustics::buildPropagationSnapshot(sc,listener,0,porous);
        allOk &= check(clear.surf[0].gain[1][3] > blocked.surf[0].gain[1][3] &&
                       blocked.surf[0].gain[1][3] > porous.surf[0].gain[1][3],
                       "rock silhouette and porosity attenuate direct sound");
        allOk &= check(clear.eventPan > 0.9f && clear.eventActivity > blocked.eventActivity,
                       "breaker and bubble events follow audible source direction and screening");
        std::vector<float> tiles(32*20*4,0);
        tiles[0] = 1; tiles[1] = -0.04f; tiles[2] = 0.5f; tiles[3] = 1024;
        auto sample = sampleShoreAudio(tiles.data(),SHORE_X0+8,SHORE_Z0+4);
        FootstepContact fc;
        mats[0].p[1].y = 0.018f; mats[0].p[4].w = 2650; mats[0].p[5].x = MF_GRAVEL;
        applyShoreContact(fc, mats[0], sample, 0.3f, 0);
        allOk &= check(sample.activity == 1 && fc.moisture == 0.5f && fc.rockiness > 0 &&
                       fc.grainDiameterM == 0.018f && fc.waterDepthM == 0, "wet gravel contact between tiles");
        applyShoreContact(fc, mats[0], sample, 0, 0);
        tiles[3] = -1;
        allOk &= check(fc.waterDepthM == 0.02f && sampleShoreAudio(nullptr,0,0).activity < 0 &&
                       sampleShoreAudio(tiles.data(),SHORE_X0,SHORE_Z0).activity < 0 &&
                       sampleShoreAudio(tiles.data(),SHORE_X0-1,0).activity < 0,
                       "bed change affects splashes, invalid and out-of-grid tiles use fallback");
    }

    // ---- synthetic propagation / acoustics physics unit tests
    {
        std::printf("\n=== acoustics physics ===\n");
        using namespace tl::acoustics;
        float a4 = isoAirAbsorptionDbPerM(4000.0f, 20.0f, 60.0f);
        float a8 = isoAirAbsorptionDbPerM(8000.0f, 20.0f, 60.0f);
        float a025 = isoAirAbsorptionDbPerM(250.0f, 20.0f, 60.0f);
        float a6 = isoAirAbsorptionDbPerM(6000.0f, 20.0f, 60.0f);
        allOk &= check(std::fabs(a4 - 0.0256f) < 0.003f, "ISO 9613-1 4kHz ~0.0256 dB/m @20C/60%RH");
        allOk &= check(std::fabs(a8 - 0.0890f) < 0.009f, "ISO 9613-1 8kHz ~0.089 dB/m @20C/60%RH");
        allOk &= check(a6 > a025 * 20.0f && a8 > a4 * 2.5f, "ISO absorption rises strongly with frequency");
        allOk &= check(std::isfinite(a4) && std::isfinite(a8), "ISO absorption finite");

        float rSand[kBands], rWet[kBands], rGrass[kBands], rWaterCalm[kBands], rWaterRough[kBands], rRock[kBands];
        surfaceReflectionBands(SurfaceKind::Sand, kBandCenterHz, 0.5f, 0.10f, 0.0f, rSand);
        surfaceReflectionBands(SurfaceKind::WetSand, kBandCenterHz, 0.5f, 0.90f, 0.0f, rWet);
        surfaceReflectionBands(SurfaceKind::Grass, kBandCenterHz, 0.5f, 0.25f, 0.0f, rGrass);
        surfaceReflectionBands(SurfaceKind::Water, kBandCenterHz, 0.5f, 1.0f, 0.0f, rWaterCalm);
        surfaceReflectionBands(SurfaceKind::Water, kBandCenterHz, 0.5f, 1.0f, 0.15f, rWaterRough);
        surfaceReflectionBands(SurfaceKind::Rock, kBandCenterHz, 0.5f, 0.4f, 0.0f, rRock);
        bool reflOk = true;
        for (int b = 0; b < kBands; ++b) {
            reflOk &= std::isfinite(rSand[b]) && rSand[b] >= 0.0f && rSand[b] <= 1.0f;
            reflOk &= std::isfinite(rWet[b]) && rWet[b] >= 0.0f && rWet[b] <= 1.0f;
            reflOk &= std::isfinite(rGrass[b]) && rGrass[b] >= 0.0f && rGrass[b] <= 1.0f;
            reflOk &= std::isfinite(rRock[b]) && rRock[b] >= 0.0f && rRock[b] <= 1.0f;
        }
        allOk &= check(reflOk, "Delany-Bazley surface reflection finite 0..1");
        allOk &= check(rSand[3] < rSand[0], "porous sand high-frequency reflection roll-off");
        allOk &= check(rWet[2] >= rSand[2], "wet sand more reflective than dry sand");
        allOk &= check(rRock[2] > rGrass[2], "rock more reflective than grass");
        allOk &= check(rWaterCalm[2] > 0.90f, "calm water coherent reflection near total");
        allOk &= check(rWaterRough[3] < rWaterCalm[3] * 0.25f && rWaterRough[3] < rWaterRough[0],
                       "rough-water coherent reflection loses HF");

        allOk &= check(std::fabs(maekawaDiffractionDb(0.0f) - 4.77f) < 0.15f, "Maekawa N=0 ~4.77 dB");
        allOk &= check(std::fabs(maekawaDiffractionDb(1.0f) - 13.42f) < 0.35f, "Maekawa N=1 ~13.4 dB");
        allOk &= check(maekawaDiffractionDb(-1.0f) == 0.0f, "Maekawa illuminated side 0 dB");
        float dg[kBands];
        diffractionBandGains(0.5f, 343.0f, dg);
        allOk &= check(dg[3] < dg[0] && dg[0] > 0.0f && dg[3] <= 1.0f, "diffraction is frequency-dependent");

        float itd90 = hrtfItdSeconds(3.14159265f * 0.5f);
        allOk &= check(std::fabs(itd90 * 1000.0f - 0.656f) < 0.06f, "HRTF ITD 90deg ~0.656 ms (Woodworth)");
        allOk &= check(std::fabs(hrtfItdSeconds(0.0f)) < 1e-6f &&
                       std::fabs(hrtfItdSeconds(3.14159265f)) < 1e-5f &&
                       hrtfItdSeconds(-3.14159265f * 0.5f) < 0.0f, "HRTF ITD front/back zero, sign flips");
        float hl[kBands], hr[kBands];
        hrtfEarBandGains(3.14159265f * 0.5f, 0.0f, 343.0f, hl, hr);
        float ild2k = 20.0f * std::log10(hr[2] / hl[2]);
        float ild6k = 20.0f * std::log10(hr[3] / hl[3]);
        allOk &= check(ild2k > 2.0f && ild2k < 4.5f, "HRTF head shadow ILD @2kHz ~3 dB");
        allOk &= check(ild6k > 4.5f && ild6k < 8.0f, "HRTF head shadow ILD @6kHz ~6 dB");

        float f10 = minnaertFreq(1.0e-3f, 0.0f);
        float f1d = minnaertFreq(1.0e-3f, 10.33f);
        float q1 = minnaertQ(1.0e-3f);
        allOk &= check(std::fabs(f10 - 3283.0f) < 8.0f, "Minnaert f0(1mm)=3.283/a Hz");
        allOk &= check(std::fabs(f1d / f10 - std::sqrt(2.0f)) < 0.02f, "Minnaert depth factor sqrt(1+d/10.33)");
        allOk &= check(q1 > 8.0f && q1 < 80.0f && std::isfinite(minnaertDecayTau(1e-3f, 2.0f)),
                       "Minnaert Q and decay finite");

        float cw = underwaterSoundSpeed(20.0f, 35.0f, 0.0f);
        allOk &= check(std::fabs(cw - 1521.5f) < 1.0f, "Mackenzie underwater c ~1521.5 m/s @20C/35PSU");
        allOk &= check(underwaterSurfaceReflection() == -1.0f, "pressure-release surface R=-1");
        float rb = underwaterBottomReflection();
        allOk &= check(rb > 0.15f && rb < 0.5f, "sediment bottom impedance reflection ~0.3");
        float f0b = minnaertFreq(1.0e-3f, 1.0f);
        float eRes = bubbleExtinctionNpPerM(f0b, 1.0e-3f, 1000.0f, 1.0f);
        float eOff = bubbleExtinctionNpPerM(f0b * 0.4f, 1.0e-3f, 1000.0f, 1.0f);
        allOk &= check(eRes > eOff * 3.0f, "bubble extinction peaks at Minnaert resonance");

        ImageSourceHit is = imageSourcePlane(0, 2, 0, 0, 2, 10, 0, 343.0f);
        float expLen = std::sqrt(10.0f * 10.0f + 4.0f * 4.0f);
        allOk &= check(is.valid && std::fabs(is.pathLen - expLen) < 1e-3f &&
                       std::fabs(is.delay - expLen / 343.0f) < 1e-4f &&
                       std::fabs(is.bounceZ - 5.0f) < 1e-3f, "image-source plane path/delay/bounce");

        // Synthetic flat-ground scene: direct emitter + deterministic ground image tap
        AcousticScene sc;
        sc.heightUser = nullptr; sc.heightAt = testGroundFlat;
        sc.seaLevel = -5.0f; sc.airTempC = 20.0f; sc.humidity = 60.0f;
        sc.waveRmsHeight = 0.05f; sc.windSpeed = 5.0f; sc.foam = 0.2f;
        sc.surfSourceCount = 1;
        sc.surfSources[0] = { 0.0f, 2.0f, 10.0f, 1.0f };
        float lp[3] = { 0.0f, 2.0f, 0.0f };
        PropSnapshot snap;
        buildPropagationSnapshot(sc, lp, 0.0f, snap);
        allOk &= check(snap.surfCount == 1 && snap.tapCount > 0 && snap.tapCount <= kMaxTaps,
                       "synthetic scene produces direct source + reflection taps");
        bool rtOk = true;
        for (int b = 0; b < kBands; ++b)
            rtOk &= std::isfinite(snap.rt60Bands[b]) && snap.rt60Bands[b] >= 0.15f && snap.rt60Bands[b] <= 2.6f;
        allOk &= check(rtOk, "per-band RT60 finite and bounded");
        allOk &= check(snap.airAbsDbPerM[3] > snap.airAbsDbPerM[0], "snapshot carries ISO band absorption");
        float directG = snap.surf[0].gain[0][0] + snap.surf[0].gain[1][0];
        allOk &= check(directG > 0.01f && std::isfinite(directG), "direct surf emitter propagation gain present");
        float expGroundDelay = std::sqrt(10.0f * 10.0f + 4.0f * 4.0f) / 343.0f;
        bool foundGround = false; float groundGain = 0.0f;
        for (int ti = 0; ti < snap.tapCount; ++ti) {
            float d = 0.5f * (snap.taps[ti].delayL + snap.taps[ti].delayR);
            if (std::fabs(d - expGroundDelay) < 0.004f) {
                groundGain = snap.taps[ti].gain[0][1] + snap.taps[ti].gain[1][1];
                if (groundGain > 1e-5f) foundGround = true;
            }
        }
        allOk &= check(foundGround, "image-source ground bounce tap at expected delay/gain");

        // Occlusion: terrain ridge blocks the direct path -> Maekawa frequency-dependent loss
        AcousticScene scOcc = sc;
        scOcc.heightAt = testGroundRidge;
        PropSnapshot snapOcc;
        buildPropagationSnapshot(scOcc, lp, 0.0f, snapOcc);
        float occSum = 0.0f, freeSum = 0.0f;
        if (snapOcc.surfCount == 1 && snap.surfCount == 1) {
            for (int b = 0; b < kBands; ++b) {
                occSum += snapOcc.surf[0].gain[0][b] + snapOcc.surf[0].gain[1][b];
                freeSum += snap.surf[0].gain[0][b] + snap.surf[0].gain[1][b];
            }
        }
        allOk &= check(occSum > 0.0f && occSum < freeSum * 0.65f, "terrain ridge occludes/diffracts direct surf");
        if (snapOcc.surfCount == 1) {
            float hi = snapOcc.surf[0].gain[0][3] + snapOcc.surf[0].gain[1][3];
            float lo = snapOcc.surf[0].gain[0][0] + snapOcc.surf[0].gain[1][0];
            allOk &= check(hi < lo, "occlusion diffraction is frequency-dependent (HF more attenuated)");
        }

        // Water image-source tap on a synthetic flat-bottomed water scene
        AcousticScene scW = sc;
        scW.heightAt = testWaterBed; scW.seaLevel = 0.0f; scW.waveRmsHeight = 0.05f;
        scW.surfSources[0] = { 0.0f, 1.0f, 10.0f, 1.0f };
        float lpW[3] = { 0.0f, 2.0f, 0.0f };
        PropSnapshot snapW;
        buildPropagationSnapshot(scW, lpW, 0.0f, snapW);
        float expWaterDelay = std::sqrt(10.0f * 10.0f + (2.0f * 0.0f - 1.0f - 2.0f) * (2.0f * 0.0f - 1.0f - 2.0f)) / 343.0f;
        bool foundWater = false;
        for (int ti = 0; ti < snapW.tapCount; ++ti) {
            float d = 0.5f * (snapW.taps[ti].delayL + snapW.taps[ti].delayR);
            float g = 0.0f;
            for (int b = 0; b < kBands; ++b) g += snapW.taps[ti].gain[0][b] + snapW.taps[ti].gain[1][b];
            if (std::fabs(d - expWaterDelay) < 0.004f && g > 1e-5f) foundWater = true;
        }
        allOk &= check(foundWater, "image-source water bounce tap at expected delay/gain");

        // Underwater propagation snapshot: c_w, pressure doubling, bubble extinction, finite RT60
        AcousticScene scU = scW;
        float lpU[3] = { 0.0f, -2.0f, 0.0f };
        PropSnapshot snapU;
        buildPropagationSnapshot(scU, lpU, 0.0f, snapU);
        allOk &= check(snapU.underwater && std::fabs(snapU.speedOfSound - 1521.5f) < 2.0f,
                       "underwater snapshot uses ~1521.5 m/s");
        allOk &= check(snapU.pressureGain > 1.9f, "air->water pressure doubling +6 dB");
        allOk &= check(snapU.bubbleExtinction[2] > snapU.bubbleExtinction[0],
                       "underwater bubble extinction stronger at high band");
        bool uwFinite = snapU.surfCount == 1;
        for (int b = 0; b < kBands; ++b)
            uwFinite &= std::isfinite(snapU.rt60Bands[b]) && snapU.rt60Bands[b] > 0.15f;
        allOk &= check(uwFinite, "underwater snapshot finite");
    }

    // ---- live engine spatial surf scene smoke (decorrelated emitters + acoustic taps)
    {
        std::printf("\n=== spatial surf scene ===\n");
        AudioEngine eng;
        eng.init(kSr, 0x13572468u);
        AudioParams p;
        p.windSpeed = 9.0f; p.windDirRel = -0.4f; p.waveEnergy = 0.9f;
        p.shoreFlow = 1.0f; p.foam = 0.55f; p.masterVolume = 0.8f;
        eng.updateParams(p);
        AcousticScene sc;
        sc.heightUser = nullptr; sc.heightAt = testWaterBed;
        sc.seaLevel = 0.0f; sc.airTempC = 20.0f; sc.humidity = 60.0f;
        sc.waveRmsHeight = 0.12f; sc.windSpeed = 9.0f; sc.foam = 0.55f;
        sc.surfSourceCount = 3;
        sc.surfSources[0] = { -30.0f, 1.0f, -40.0f, 1.0f };
        sc.surfSources[1] = { 0.0f, 1.0f, -45.0f, 1.0f };
        sc.surfSources[2] = { 35.0f, 1.0f, -35.0f, 1.0f };
        float lp[3] = { 0.0f, 2.0f, 0.0f };
        eng.updateAcousticScene(sc, lp, 0.0f);
        uint32_t frames = (uint32_t)(3.0 * kSr);
        std::vector<float> buf((size_t)frames * 2u, 0.0f);
        uint32_t pos = 0;
        while (pos < frames) {
            uint32_t chunk = std::min<uint32_t>(kBlock, frames - pos);
            eng.renderOffline(buf.data() + (size_t)pos * 2u, chunk);
            pos += chunk;
        }
        Stats st = analyze(buf, 0.0);
        std::printf("  surfSrc=%d taps=%d rt60=%.2fs peak=%.4f rms=%.4f\n",
                    eng.acousticSurfCount(), eng.acousticTapCount(), (double)eng.acousticRt60(),
                    st.peak, st.rms);
        allOk &= check(eng.acousticSurfCount() == 3 && eng.acousticTapCount() > 0,
                       "acoustic scene exposes 3 emitters + reflection taps");
        allOk &= check(std::isfinite(eng.acousticRt60()) && eng.acousticRt60() > 0.1f,
                       "multi-band RT60 valid");
        allOk &= check(st.nonFinite == 0 && st.peak <= 0.9501f, "spatial surf no NaN / peak <= 0.95");
        allOk &= check(st.rms > 0.004f && st.rms < 0.45f, "spatial surf RMS sensible");
        eng.shutdown();
    }

    // ---- rock/stone modal footstep impact smoke
    {
        std::printf("\n=== rock impact ===\n");
        AudioEngine eng;
        eng.init(kSr, 0x2468ACE1u);
        AudioParams p;
        p.windSpeed = 0.0f; p.waveEnergy = 0.0f; p.shoreFlow = 0.0f;
        p.foam = 0.0f; p.masterVolume = 0.8f;
        eng.updateParams(p);
        FootstepContact c;
        c.impactSpeed = 0.95f; c.moisture = 0.35f; c.compaction = 0.6f; c.rockiness = 0.9f; c.pan = -0.15f;
        eng.triggerFootstep(c, 0.8f);
        uint32_t frames = (uint32_t)(0.8 * kSr);
        std::vector<float> buf((size_t)frames * 2u, 0.0f);
        uint32_t pos = 0;
        while (pos < frames) {
            uint32_t chunk = std::min<uint32_t>(kBlock, frames - pos);
            eng.renderOffline(buf.data() + (size_t)pos * 2u, chunk);
            pos += chunk;
        }
        Stats st = analyze(buf, 0.0);
        allOk &= check(st.nonFinite == 0 && st.peak <= 0.9501f, "rock impact finite / peak <= 0.95");
        allOk &= check(st.peak > 0.002f && st.rms > 0.0005f, "rock impact audible");
        allOk &= check(st.bandMid + st.bandHigh > 0.15f, "rock modal energy present in mid/high bands");
        eng.shutdown();
    }

    // Determinism check: two independent init/render passes must match bit-exact.
    std::printf("\n=== determinism ===\n");
    auto a = renderQuickDeterministic(3.0);
    auto b = renderQuickDeterministic(3.0);
    bool same = (a.size() == b.size()) && std::memcmp(a.data(), b.data(), a.size() * sizeof(float)) == 0;
    allOk &= check(same, "two seeded offline renders are bit-identical");

    std::printf("\n%s\n", allOk ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    int rc = allOk ? 0 : 1;

    if (doLive) {
        int lrc = runLiveSmoke();
        if (lrc != 0) rc = lrc;
    }
    return rc;
}
