// Tideline Engine — procedural audio pillar (phase 1).
// All synthesis is runtime math / filtered noise / modal grains. No external assets or libs.
// Windows output: WASAPI shared-mode 48 kHz stereo float (PCM16 fallback), silent fallback on failure.
// Linux: compiled silent stub with the same DSP state (ALSA-ready structure).
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef _WIN32_WINNT
#define _WIN32_WINNT 0x0A00
#endif
#ifndef WINVER
#define WINVER 0x0A00
#endif
#include <windows.h>
#include <objbase.h>
#include <mmdeviceapi.h>
#include <audioclient.h>
#ifndef AUDCLNT_STREAMFLAGS_AUTOCONVERTPCM
#define AUDCLNT_STREAMFLAGS_AUTOCONVERTPCM 0x80000000
#endif
#ifndef AUDCLNT_STREAMFLAGS_SRC_DEFAULT_QUALITY
#define AUDCLNT_STREAMFLAGS_SRC_DEFAULT_QUALITY 0x08000000
#endif
#endif

#include "audio/audio.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <new>
#include <thread>

namespace tl {
namespace {

constexpr float kPi    = 3.14159265358979323846f;
constexpr float kTwoPi = 6.28318530717958647692f;

inline float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}
inline float saturate01(float x) { return clampf(x, 0.0f, 1.0f); }

struct Rng {
    uint32_t s = 0x71D31AE5u;
    Rng() = default;
    explicit Rng(uint32_t seed) { s = seed ? seed : 0x9E3779B9u; }
    inline uint32_t nextU32() {
        uint32_t x = s;
        x ^= x << 13; x ^= x >> 17; x ^= x << 5;
        s = x;
        return x;
    }
    inline float nextFloat() { return (nextU32() >> 8) * (1.0f / 16777216.0f); }
    inline float nextBipolar() { return nextFloat() * 2.0f - 1.0f; }
};

struct OnePole {
    float y = 0.0f;
    inline float lp(float x, float a) { y += a * (x - y); return y; }
    inline float hp(float x, float a) { y += a * (x - y); return x - y; }
};

// TPT state-variable filter (stable under modulation).
struct Svf {
    float ic1 = 0.0f, ic2 = 0.0f;
    float a1 = 1.0f, a2 = 0.0f, a3 = 0.0f, k = 1.0f;
    inline void reset() { ic1 = ic2 = 0.0f; }
    inline void set(float fc, float q, float sr) {
        fc = clampf(fc, 10.0f, 0.45f * sr);
        float g = std::tan(kPi * fc / sr);
        k = 1.0f / std::max(q, 0.05f);
        a1 = 1.0f / (1.0f + g * (g + k));
        a2 = g * a1;
        a3 = g * a2;
    }
    inline void tick(float v0, float& lp, float& bp, float& hp) {
        float v3 = v0 - ic2;
        float v1 = a1 * ic1 + a2 * v3;
        float v2 = ic2 + a2 * ic1 + a3 * v3;
        ic1 = 2.0f * v1 - ic1;
        ic2 = 2.0f * v2 - ic2;
        lp = v2;
        bp = v1;
        hp = v0 - k * v1 - v2;
    }
};

// Short damped sine grain (bubbles / fizz pings).
struct Bubble {
    bool active = false;
    float phase = 0.0f, inc = 0.0f, incAdd = 0.0f;
    float env = 0.0f, decay = 0.0f, amp = 0.0f;
    float panL = 0.707f, panR = 0.707f;

    void trigger(uint32_t seedRng, float sr, float freq, float tau, float amp_, float pan, float sweepHzPerSec) {
        (void)seedRng;
        active = true;
        phase = 0.0f;
        inc = kTwoPi * freq / sr;
        incAdd = kTwoPi * sweepHzPerSec / (sr * sr);
        env = 1.0f;
        decay = std::exp(-1.0f / (tau * sr));
        amp = amp_;
        float ang = (clampf(pan, -1.0f, 1.0f) + 1.0f) * (kPi * 0.25f);
        panL = std::cos(ang);
        panR = std::sin(ang);
    }
    inline float process() {
        if (!active) return 0.0f;
        float s = std::sin(phase) * env * amp;
        phase += inc;
        inc += incAdd;
        if (phase > kTwoPi) phase -= kTwoPi;
        env *= decay;
        if (env < 0.0008f) active = false;
        return s;
    }
};

struct StepVoice {
    bool active = false;
    float strength = 1.0f;
    float panL = 0.707f, panR = 0.707f;
    Rng rng;
    float t = 0.0f, dur = 0.1f, attack = 0.005f;
    float env = 0.0f, decayMul = 0.99f;
    float amp = 0.5f;
    Svf bandSvf, lowSvf;     // broadband granular band + soft low noise body
    float fc0 = 1000.0f, fc1 = 1000.0f, q = 0.8f;
    float lowFc = 110.0f;
    float grainAmp = 0.0f, grainDecay = 0.999f;
    float grainTimer = 0.0f, grainRate = 900.0f;   // grains/s
    float grainTau = 0.0015f;                      // grain decay seconds
    float grainVar = 0.65f;
    float airMix = 0.25f, lowMix = 0.35f;
    // fluid/splash component (displaced water layer): broad low-Q band + long granular decay
    float splashAmp = 0.0f, splashDur = 0.2f;
    float splashEnv = 0.0f, splashDecay = 0.999f, splashAttack = 0.012f;
    float splashFc0 = 1400.0f, splashFc1 = 450.0f;
    Svf splashSvf;
    float splashGrain = 0.0f, splashGrainDecay = 0.999f, splashGrainTimer = 0.0f;
    float splashGrainRate = 180.0f, splashGrainTau = 0.015f, splashGrainVar = 0.6f;
    uint32_t ctrl = 0;

    inline void render(float sr, float& outL, float& outR) {
        const float dt = 1.0f / sr;
        t += dt;
        if (t >= dur) { active = false; return; }

        if (t < attack) {
            float u = t / attack;
            env = u * u * (3.0f - 2.0f * u);
        } else {
            env *= decayMul;
        }

        // granular particles: bursts of band-limited noise (no sine/modal components)
        grainTimer -= dt;
        if (grainTimer <= 0.0f) {
            float r1 = rng.nextFloat();
            float r2 = rng.nextFloat();
            grainTimer = -std::log(std::max(1e-4f, 1.0f - 0.85f * r1)) / std::max(1.0f, grainRate);
            grainAmp = 0.35f + grainVar * rng.nextFloat();
            grainDecay = std::exp(-dt / std::max(0.00025f, grainTau * (0.55f + 0.9f * r2)));
        }
        grainAmp *= grainDecay;

        if ((ctrl++ & 15u) == 0u) {
            float u = t / dur;
            bandSvf.set(fc0 * std::pow(fc1 / fc0, u), q, sr);
            if (splashAmp > 0.0f) splashSvf.set(splashFc0 * std::pow(splashFc1 / splashFc0, u), 0.62f, sr);
        }

        float n = rng.nextBipolar();
        float lp, bp, hp;
        bandSvf.tick(n, lp, bp, hp);
        float nl = rng.nextBipolar();
        float llp, lbp, lhp;
        lowSvf.tick(nl, llp, lbp, lhp);

        float sig = (bp * (0.55f + 0.65f * grainAmp) + hp * airMix * grainAmp
                   + llp * lowMix * (0.45f + 0.55f * grainAmp)) * env * amp * strength;

        if (splashAmp > 0.0f) {
            if (t < splashAttack) {
                float u = t / splashAttack;
                splashEnv = u * u * (3.0f - 2.0f * u);
            } else {
                splashEnv *= splashDecay;
            }
            splashGrainTimer -= dt;
            if (splashGrainTimer <= 0.0f) {
                float r1 = rng.nextFloat();
                splashGrainTimer = -std::log(std::max(1e-4f, 1.0f - 0.85f * r1)) / std::max(1.0f, splashGrainRate);
                splashGrain = 0.30f + splashGrainVar * rng.nextFloat();
                splashGrainDecay = std::exp(-dt / std::max(0.0005f, splashGrainTau * (0.55f + 0.9f * rng.nextFloat())));
            }
            splashGrain *= splashGrainDecay;
            float nS = rng.nextBipolar();
            float sLp, sBp, sHp;
            splashSvf.tick(nS, sLp, sBp, sHp);
            float sEnv = splashEnv * (1.0f - 0.35f * saturate01((t - dur * 0.72f) / (dur * 0.28f)));
            sig += (sBp * (0.55f + 0.60f * splashGrain) + sHp * 0.22f + sLp * 0.15f) * sEnv * splashAmp * strength;
        }

        float fade = (dur - t) * (1.0f / 0.018f);
        if (fade > 1.0f) fade = 1.0f;
        if (fade < 0.0f) fade = 0.0f;

        outL += sig * fade * panL;
        outR += sig * fade * panR;
    }
};

inline float softLimit(float x) {
    // C1 soft knee: linear up to 0.72, asymptote 0.95, hard safety at 0.95.
    const float th = 0.72f;
    const float span = 0.23f;
    float ax = std::fabs(x);
    if (ax <= th) return x;
    float e = (ax - th) / span;
    float y = th + span * (e / (1.0f + e));
    if (y > 0.95f) y = 0.95f;
    return x < 0.0f ? -y : y;
}

enum StatusCode : int {
    ST_UNINIT = 0,
    ST_IDLE,
    ST_OK_FLOAT,
    ST_OK_PCM16,
    ST_FALLBACK,
    ST_LINUX_STUB,
};

} // namespace

// ------------------------------------------------------------------ acoustic runtime
namespace {
constexpr int kMaxAcTaps = 10;
constexpr int kMaxSurfSrc = 6;
constexpr int kSurfRingLen = 32768;   // ~0.68 s @48k
constexpr int kReflRingLen = 65536;   // ~1.36 s @48k
constexpr float kSpeedOfSound = 343.0f;
constexpr float kTwoPiF = 6.28318530717958647692f;

struct AcousticTapRT {
    float delayL = 0.0f, delayR = 0.0f; // seconds (includes ITD)
    float gainL = 0.0f, gainR = 0.0f;
    float lpf = 0.45f;                  // one-pole coefficient at 48k
};
struct SurfSrcRT {
    float delayL = 0.0f, delayR = 0.0f;
    float gainL = 0.0f, gainR = 0.0f;
    float lpf = 0.80f;
};
struct AcousticSnapshot {
    int tapCount = 0;
    AcousticTapRT taps[kMaxAcTaps];
    int surfCount = 0;
    SurfSrcRT surf[kMaxSurfSrc];
    float wetGain = 0.0f;       // late diffuse reverb send
    float rt60 = 0.45f;         // late reverb decay [s]
    float lateDamp = 0.55f;     // FDN loop low-pass coefficient
    float airCutHz = 12000.0f;
};
} // namespace

// ------------------------------------------------------------------ implementation
struct AudioEngine::Impl {
    // ---- configuration / lifecycle
    uint32_t sr = 48000u;
    std::atomic<bool> stopFlag{false};
    std::atomic<bool> running{false};
    std::atomic<bool> deviceActive{false};
    std::atomic<int> status{ST_UNINIT};
    std::thread thread;

    // ---- game-thread -> audio-thread parameter snapshot (lock-free atomics)
    std::atomic<float> pWindSpeed{4.0f};
    std::atomic<float> pWindDirRel{0.0f};
    std::atomic<float> pWaveEnergy{0.25f};
    std::atomic<float> pShoreFlow{0.0f};
    std::atomic<float> pFoam{0.0f};
    std::atomic<float> pUnderwater{0.0f};
    std::atomic<float> pUnderwaterDepth{0.0f};
    std::atomic<float> pCamVelX{0.0f};
    std::atomic<float> pCamVelY{0.0f};
    std::atomic<float> pCamVelZ{0.0f};
    std::atomic<float> pMasterVolume{0.8f};

    // ---- footstep SPSC ring
    struct Event {
        FootstepContact contact;
        float strength = 1.0f;
    };
    static constexpr uint32_t kEventCap = 64; // power of two
    Event events[kEventCap];
    std::atomic<uint32_t> evWrite{0};
    std::atomic<uint32_t> evRead{0};
    std::atomic<uint32_t> evDropped{0};

    // ---- smoothed physical state
    Rng rng;           // control/events
    Rng rngSurfL, rngSurfR;
    Rng rngWindL, rngWindR;

    float windS = 4.0f, panS = 0.0f, waveS = 0.25f, flowS = 0.0f, foamS = 0.0f;
    float uwS = 0.0f, depthS = 0.0f;
    float camSx = 0.0f, camSy = 0.0f, camSz = 0.0f;
    float masterS = 0.8f;

    // smoothing coefficients (per sample)
    float cWind = 0, cPan = 0, cWave = 0, cFlow = 0, cFoam = 0;
    float cUw = 0, cDepth = 0, cCam = 0, cMaster = 0;

    // control-rate constants
    float cLfo = 0, cWash = 0, cGust = 0, cTurb = 0, cFizz = 0;
    float ctrlDt = 0;

    // ---- slow natural modulation state
    float swellPhase = 0.0f;
    float swellAmp = 1.0f;
    float swellLfo = 1.0f, swellLfoTarget = 1.0f, swellLfoTimer = 0.0f;
    float surge = 1.0f, surgeWash = 1.0f;
    float gust = 1.0f, gustTarget = 1.0f, gustTimer = 0.0f;
    float turb = 1.0f, turbTarget = 1.0f, turbTimer = 0.0f;
    float fizzGrain = 0.8f, fizzTarget = 0.8f, fizzTimer = 0.0f;

    // ---- coefficients / amplitudes (updated every ctrl block)
    uint32_t ctrlCount = 0;
    float aRumble = 0.0117f, aHiss = 0.21f, aHissLp = 0.60f;
    float aFoamHp = 0.288f, aUwRumble = 0.0111f, aCamLp = 0.111f;

    float ampRumble = 0, ampMid = 0, ampHiss = 0;
    float ampWindLow = 0, ampWindMid = 0, ampWindHigh = 0;
    float ampCam = 0, ampFoam = 0, ampUwRumble = 0;
    float windGainL = 1.0f, windGainR = 1.0f;
    float camGainL = 1.0f, camGainR = 1.0f;
    float uwCut = 520.0f;

    // ---- persistent filters
    OnePole rumL1, rumL2, rumR1, rumR2;
    Svf surfMidL, surfMidR;
    OnePole hissL1, hissL2, hissLp, hissR1, hissR2, hissRp;
    Svf windLowL, windLowR, windMidL, windMidR, windHighL, windHighR;
    OnePole camLpL, camLpR;
    OnePole foamL1, foamL2, foamR1, foamR2;
    Svf uwLp1L, uwLp2L, uwLp1R, uwLp2R;
    OnePole uwRumL1, uwRumL2, uwRumR1, uwRumR2;

    // ---- generators
    static constexpr int kBubbles = 6;
    static constexpr int kUwBubbles = 5;
    static constexpr int kSteps = 8;
    Bubble foamBubbles[kBubbles];
    Bubble uwBubbles[kUwBubbles];
    StepVoice steps[kSteps];

    // ---- master state
    float dcXL = 0.0f, dcYL = 0.0f, dcXR = 0.0f, dcYR = 0.0f;

    // ---- spatial acoustic engine state (owned by audio thread)
    AcousticSnapshot acSlot[2];
    std::atomic<int> acActive{0};
    AcousticSnapshot acCur;          // snapshot used for current block
    float surfRing[kSurfRingLen]{};
    int surfRingPos = 0;
    float reflRing[kReflRingLen]{};
    int reflRingPos = 0;
    float reflLpState[kMaxAcTaps][2]{};
    float srcLpState[kMaxSurfSrc][2]{};
    float tapAlpha[kMaxAcTaps]{};
    float srcAlpha[kMaxSurfSrc]{};
    // 8-line feedback delay network for late diffuse reflections
    static constexpr int kFdnLines = 8;
    float fdnBuf[kFdnLines][4096]{};
    int fdnLen[kFdnLines]{};
    int fdnPos[kFdnLines]{};
    float fdnLp[kFdnLines]{};
    float fdnG[kFdnLines]{};
    uint32_t acCalls = 0;


    // ---- methods
    void initDsp(uint32_t sampleRate, uint32_t seed);
    void controlUpdate();
    void spawnFootstep(const Event& e);
    void spawnFoamBubble();
    void spawnUwBubble();
    void consumeEvents();
    void loadParams(AudioParams& out) const;
    void renderDSP(float* out, uint32_t frames);
    void fillDeviceBuffer(uint8_t* data, uint32_t frames, bool isFloat);
    void threadMain();
};

void AudioEngine::Impl::initDsp(uint32_t sampleRate, uint32_t seed) {
    sr = sampleRate ? sampleRate : 48000u;
    rng = Rng(seed ^ 0x9E3779B9u);
    rngSurfL = Rng(seed ^ 0x51ED270Bu);
    rngSurfR = Rng(seed ^ 0xA341316Cu);
    rngWindL = Rng(seed ^ 0xC8013EA4u);
    rngWindR = Rng(seed ^ 0xAD90777Du);

    auto smoothCoeff = [&](float tau) {
        return 1.0f - std::exp(-1.0f / (tau * (float)sr));
    };
    cWind   = smoothCoeff(0.25f);
    cPan    = smoothCoeff(0.20f);
    cWave   = smoothCoeff(0.35f);
    cFlow   = smoothCoeff(0.40f);
    cFoam   = smoothCoeff(0.35f);
    cUw     = smoothCoeff(0.16f);
    cDepth  = smoothCoeff(0.30f);
    cCam    = smoothCoeff(0.15f);
    cMaster = smoothCoeff(0.05f);

    ctrlDt = 32.0f / (float)sr;
    cLfo  = 1.0f - std::exp(-ctrlDt / 0.80f);
    cWash = 1.0f - std::exp(-ctrlDt / 0.45f);
    cGust = 1.0f - std::exp(-ctrlDt / 0.35f);
    cTurb = 1.0f - std::exp(-ctrlDt / 0.030f);
    cFizz = 1.0f - std::exp(-ctrlDt / 0.0012f);

    auto onePoleA = [&](float fc) {
        return 1.0f - std::exp(-kTwoPi * fc / (float)sr);
    };
    aRumble   = onePoleA(90.0f);
    aHiss     = onePoleA(1800.0f);
    aHissLp   = onePoleA(7000.0f);
    aFoamHp   = onePoleA(2600.0f);
    aUwRumble = onePoleA(85.0f);
    aCamLp    = onePoleA(900.0f);

    // Initial filter tuning (updated at control rate afterwards).
    surfMidL.set(300.0f, 0.8f, (float)sr);
    surfMidR.set(300.0f, 0.8f, (float)sr);
    windLowL.set(140.0f, 0.7f, (float)sr);
    windLowR.set(140.0f, 0.7f, (float)sr);
    windMidL.set(300.0f, 0.9f, (float)sr);
    windMidR.set(300.0f, 0.9f, (float)sr);
    windHighL.set(800.0f, 2.2f, (float)sr);
    windHighR.set(800.0f, 2.2f, (float)sr);
    uwLp1L.set(uwCut, 0.7f, (float)sr);
    uwLp1R.set(uwCut, 0.7f, (float)sr);
    uwLp2L.set(uwCut * 0.9f, 0.7f, (float)sr);
    uwLp2R.set(uwCut * 0.9f, 0.7f, (float)sr);

    // Acoustic engine initialisation: prime FDN line lengths & clear delay buffers.
    {
        static const float fdnMs[8] = { 23.7f, 29.3f, 34.1f, 37.9f, 41.3f, 47.9f, 53.3f, 61.7f };
        for (int i = 0; i < kFdnLines; ++i) {
            int len = (int)(fdnMs[i] * 0.001f * (float)sr);
            fdnLen[i] = len < 16 ? 16 : (len > 4095 ? 4095 : len);
            fdnPos[i] = 0;
            fdnLp[i] = 0.0f;
            fdnG[i] = 0.80f;
        }
        std::memset(surfRing, 0, sizeof(surfRing));
        std::memset(reflRing, 0, sizeof(reflRing));
        surfRingPos = 0; reflRingPos = 0;
        std::memset(reflLpState, 0, sizeof(reflLpState));
        std::memset(srcLpState, 0, sizeof(srcLpState));
        std::memset(tapAlpha, 0, sizeof(tapAlpha));
        std::memset(srcAlpha, 0, sizeof(srcAlpha));
        acActive.store(0, std::memory_order_relaxed);
        acCur = AcousticSnapshot{};
    }

    swellPhase = 0.0f;
    swellAmp = 1.0f;
    swellLfo = swellLfoTarget = 1.0f;
    swellLfoTimer = (float)sr * 1.1f;
    surge = 1.0f;
    surgeWash = 1.0f;
    gust = gustTarget = 1.0f;
    gustTimer = (float)sr * 0.5f;
    turb = turbTarget = 1.0f;
    turbTimer = (float)sr * 0.03f;
    fizzGrain = fizzTarget = 0.8f;
    fizzTimer = (float)sr * 0.003f;

    status.store(ST_IDLE, std::memory_order_release);
}

void AudioEngine::Impl::loadParams(AudioParams& out) const {
    out.windSpeed       = pWindSpeed.load(std::memory_order_relaxed);
    out.windDirRel      = pWindDirRel.load(std::memory_order_relaxed);
    out.waveEnergy      = pWaveEnergy.load(std::memory_order_relaxed);
    out.shoreFlow       = pShoreFlow.load(std::memory_order_relaxed);
    out.foam            = pFoam.load(std::memory_order_relaxed);
    out.underwater      = pUnderwater.load(std::memory_order_relaxed);
    out.underwaterDepth = pUnderwaterDepth.load(std::memory_order_relaxed);
    out.camVelX         = pCamVelX.load(std::memory_order_relaxed);
    out.camVelY         = pCamVelY.load(std::memory_order_relaxed);
    out.camVelZ         = pCamVelZ.load(std::memory_order_relaxed);
    out.masterVolume    = pMasterVolume.load(std::memory_order_relaxed);
}

void AudioEngine::Impl::spawnFoamBubble() {
    for (auto& b : foamBubbles) {
        if (b.active) continue;
        float freq = 900.0f + 2500.0f * rng.nextFloat();
        float tau = 0.010f + 0.018f * rng.nextFloat();
        float amp = 0.22f + 0.30f * rng.nextFloat();
        float pan = rng.nextBipolar() * 0.85f;
        float sweep = (rng.nextFloat() - 0.5f) * 500.0f;
        b.trigger(0, (float)sr, freq, tau, amp, pan, sweep);
        return;
    }
}

void AudioEngine::Impl::spawnUwBubble() {
    for (auto& b : uwBubbles) {
        if (b.active) continue;
        float freq = 280.0f + 620.0f * rng.nextFloat();
        float tau = 0.045f + 0.070f * rng.nextFloat();
        float amp = (0.10f + 0.14f * rng.nextFloat()) * clampf(uwS, 0.0f, 1.0f);
        float pan = rng.nextBipolar() * 0.7f;
        float sweep = 120.0f + 320.0f * rng.nextFloat();
        b.trigger(0, (float)sr, freq, tau, amp, pan, sweep);
        return;
    }
}

void AudioEngine::Impl::controlUpdate() {
    const float srd = (float)sr;
    {
        int idx = acActive.load(std::memory_order_acquire);
        acCur = acSlot[idx];
        float srF = srd > 1.0f ? srd : 48000.0f;
        for (int i = 0; i < acCur.tapCount && i < kMaxAcTaps; ++i) {
            float fc = clampf(acCur.taps[i].lpf, 280.0f, 20000.0f);
            tapAlpha[i] = clampf(1.0f - std::exp(-kTwoPiF * fc / srF), 0.0008f, 1.0f);
        }
        for (int i = 0; i < acCur.surfCount && i < kMaxSurfSrc; ++i) {
            float fc = clampf(acCur.surf[i].lpf, 280.0f, 20000.0f);
            srcAlpha[i] = clampf(1.0f - std::exp(-kTwoPiF * fc / srF), 0.0008f, 1.0f);
        }
        float rt = clampf(acCur.rt60, 0.18f, 3.0f);
        for (int i = 0; i < kFdnLines; ++i) {
            float lenSec = (float)fdnLen[i] / srF;
            fdnG[i] = std::exp(-6.907755f * lenSec / rt);
            if (fdnG[i] > 0.985f) fdnG[i] = 0.985f;
        }
        acCur.wetGain = clampf(acCur.wetGain, 0.0f, 0.4f);
    }
    const float waveE = clampf(waveS, 0.0f, 3.0f);
    const float flow = clampf(flowS, 0.0f, 8.0f);
    const float foam = clampf(foamS, 0.0f, 2.5f);
    const float wind = clampf(windS, 0.0f, 45.0f);
    const float depth = clampf(depthS, 0.0f, 80.0f);
    const float uw = clampf(uwS, 0.0f, 1.0f);
    const float camSpeed = std::sqrt(camSx * camSx + camSy * camSy + camSz * camSz);

    // --- swell / surge envelope (irregular wave sets)
    float swellRate = 0.085f + 0.035f * std::min(waveE, 2.0f);
    swellPhase += swellRate * ctrlDt;
    if (swellPhase >= 1.0f) {
        swellPhase -= 1.0f;
        swellAmp = 0.75f + 0.5f * rng.nextFloat();
    }
    swellLfoTimer -= 32.0f;
    if (swellLfoTimer <= 0.0f) {
        swellLfoTimer = srd * (0.9f + 1.8f * rng.nextFloat());
        swellLfoTarget = 0.80f + 0.40f * rng.nextFloat();
    }
    swellLfo += cLfo * (swellLfoTarget - swellLfo);
    float s = 0.5f - 0.5f * std::cos(kTwoPi * swellPhase);
    float crest = s * s;
    surge = 0.55f + 0.75f * crest * swellAmp * swellLfo;
    if (surge > 1.85f) surge = 1.85f;
    surgeWash += cWash * (surge - surgeWash);

    // --- wind gusts + fast turbulence
    gustTimer -= 32.0f;
    if (gustTimer <= 0.0f) {
        gustTimer = srd * (0.35f + 0.90f * rng.nextFloat());
        gustTarget = 0.65f + 0.70f * rng.nextFloat();
    }
    gust += cGust * (gustTarget - gust);
    turbTimer -= 32.0f;
    if (turbTimer <= 0.0f) {
        turbTimer = srd * (0.020f + 0.050f * rng.nextFloat());
        turbTarget = 0.85f + 0.30f * rng.nextFloat();
    }
    turb += cTurb * (turbTarget - turb);

    // --- foam fizz granularity
    fizzTimer -= 32.0f;
    if (fizzTimer <= 0.0f) {
        fizzTimer = srd * (0.0015f + 0.0040f * rng.nextFloat());
        fizzTarget = 0.25f + 0.75f * rng.nextFloat();
    }
    fizzGrain += cFizz * (fizzTarget - fizzGrain);

    // --- foam is rendered purely as granular filtered-noise fizz (no tonal sine pings)
    if (uw > 0.02f && rng.nextFloat() < uw * (2.0f + 0.22f * std::min(depth, 20.0f)) * ctrlDt) {
        spawnUwBubble();
    }

    // --- filter coefficient updates
    float midFc = clampf(260.0f + 70.0f * waveE + 70.0f * flow, 180.0f, 900.0f);
    surfMidL.set(midFc, 0.80f, srd);
    surfMidR.set(midFc, 0.80f, srd);

    float windTone = wind + 0.45f * camSpeed;
    float windLowFc  = clampf(110.0f + 8.0f * windTone, 100.0f, 380.0f);
    float windMidFc  = clampf(200.0f + 26.0f * windTone, 160.0f, 1500.0f);
    float windHighFc = clampf(600.0f + 55.0f * windTone, 550.0f, 3200.0f);
    windLowL.set(windLowFc, 0.70f, srd);
    windLowR.set(windLowFc, 0.70f, srd);
    windMidL.set(windMidFc, 0.90f, srd);
    windMidR.set(windMidFc, 0.90f, srd);
    windHighL.set(windHighFc, 2.20f, srd);
    windHighR.set(windHighFc, 2.20f, srd);

    uwCut = clampf(560.0f * std::exp(-0.11f * depth), 140.0f, 560.0f);
    uwLp1L.set(uwCut * 1.10f, 0.70f, srd);
    uwLp2L.set(uwCut * 0.90f, 0.70f, srd);
    uwLp1R.set(uwCut * 1.10f, 0.70f, srd);
    uwLp2R.set(uwCut * 0.90f, 0.70f, srd);

    // --- physical amplitude mapping
    float surfBase = std::min(waveE + flow * 0.15f, 2.6f);
    float surfMod = 0.60f + 0.40f * surge;
    float washMod = 0.35f + 0.65f * surgeWash;

    ampRumble = surfBase * surfMod * (2.0f + 0.6f * std::min(flow, 3.0f));
    ampMid    = surfBase * surfMod * 0.85f;
    ampHiss   = surfBase * washMod * 0.16f + foam * 0.045f;

    float wn = std::min(wind / 20.0f, 2.0f);
    float windAmp = std::min(1.20f * std::pow(wn, 1.25f), 1.8f) * gust * turb;
    ampWindLow  = windAmp * 0.65f;
    ampWindMid  = windAmp * 0.75f;
    ampWindHigh = windAmp * 0.35f * (0.4f + 0.6f * std::min(wind / 15.0f, 1.4f));

    ampCam = std::min(0.010f * camSpeed + 0.0015f * camSpeed * camSpeed, 0.6f);
    ampFoam = std::min(foam, 2.0f) * 0.16f * (0.45f + 0.55f * fizzGrain);
    ampUwRumble = (1.2f + 0.6f * std::min(surfBase, 2.0f)) * (0.7f + 0.3f * surge);

    // --- spatial panning (wind direction relative to camera + lateral camera motion)
    float windPan = clampf(std::sin(panS), -1.0f, 1.0f) * 0.85f;
    float camPan = clampf(camSx / 8.0f, -0.5f, 0.5f);
    float pan = clampf(windPan + camPan, -1.0f, 1.0f);
    windGainL = pan > 0.0f ? (1.0f - 0.75f * pan) : 1.0f;
    windGainR = pan < 0.0f ? (1.0f + 0.75f * pan) : 1.0f;
    float cpan = clampf(camSx / 6.0f, -1.0f, 1.0f);
    camGainL = cpan > 0.0f ? (1.0f - 0.7f * cpan) : 1.0f;
    camGainR = cpan < 0.0f ? (1.0f + 0.7f * cpan) : 1.0f;
}

void AudioEngine::Impl::spawnFootstep(const Event& e) {
    StepVoice* v = nullptr;
    for (auto& vv : steps) {
        if (!vv.active) { v = &vv; break; }
    }
    if (!v) {
        float best = 1e9f;
        for (auto& vv : steps) {
            if (vv.env < best) { best = vv.env; v = &vv; }
        }
    }
    if (!v) return;

    const FootstepContact& c = e.contact;
    const float vImp   = clampf(c.impactSpeed, 0.10f, 3.0f);
    const float mEff   = clampf(c.effectiveMassKg, 0.15f, 6.0f);
    const float area   = clampf(c.contactAreaM2, 0.001f, 0.06f);
    const float d50    = clampf(c.grainDiameterM, 40e-6f, 0.05f);
    const float rhoG   = clampf(c.grainDensityKgM3, 900.0f, 8000.0f);
    const float moist  = saturate01(c.moisture);
    const float hWater = std::max(0.0f, c.waterDepthM);
    const float compact = saturate01(c.compaction);
    const float dRef   = 0.00035f;   // reference medium-sand median diameter
    const float Ekin   = 0.5f * mEff * vImp * vImp;   // impact kinetic energy [J]
    const float Eref   = 0.5f * 1.1f * 0.75f * 0.75f; // ~0.31 J reference footstep

    // --- granular-contact acoustics ---
    // Characteristic grain-collision rate scales with v/d; capillary liquid bridges at
    // higher saturation suppress high-frequency grain chatter and lengthen contact damping.
    float saturationDamp = std::pow(moist, 1.15f);
    float fGran0 = 0.95f * (vImp / dRef) * (dRef / d50) * (1.0f - 0.78f * saturationDamp);
    fGran0 = clampf(fGran0 + 130.0f, 140.0f, 5200.0f);
    float fGran1 = clampf(fGran0 * (0.78f - 0.22f * moist), 120.0f, 4200.0f);
    float grainRate = clampf(0.48f * (vImp / 0.75f) * (dRef / d50) * (1.0f - 0.62f * moist) * (1.0f - 0.25f * compact) * 860.0f, 45.0f, 3200.0f);
    float grainTau  = clampf(0.0010f + 0.0085f * moist * moist + 0.0010f * (d50 / dRef - 0.5f), 0.0004f, 0.030f);
    float lowFc     = clampf(72.0f + 38.0f * (1.0f - moist) + 20.0f * (vImp / 0.75f) + 14.0f * (dRef / d50 - 0.7f), 55.0f, 190.0f);

    float grDur = clampf(0.055f + 0.085f * moist + 0.035f * (1.0f - vImp / 1.2f), 0.045f, 0.22f);
    float grDecayTau = clampf(0.026f + 0.050f * moist, 0.018f, 0.11f);

    // Acoustic radiation scales with sqrt(impulse energy) per unit area; more saturated or
    // compacted sand is quieter/duller in the grain band (pore fluid damps grain motion).
    float ampScale = std::sqrt(std::max(Ekin / Eref, 0.02f));
    float ampGran = 0.26f * ampScale * (1.0f - 0.42f * moist) * (1.0f - 0.22f * compact)
                  * std::pow(dRef / d50, 0.12f) / (1.0f + 5.0f * hWater);
    float ampLow  = 0.17f * ampScale * (0.72f + 0.28f * moist) * (1.0f - 0.15f * compact) / (1.0f + 2.0f * hWater);

    // --- free-water layer / splash acoustics (mass displacement + Froude scaling) ---
    float waterMass = 1000.0f * area * std::min(hWater, 0.45f); // displaced water mass [kg]
    float Froude = vImp / std::sqrt(std::max(9.81f * std::max(hWater, 0.002f), 1e-4f));
    float splashStrength = saturate01(hWater / (0.015f + 0.10f * d50 / dRef));
    float splashAmp = 0.0f;
    float splashDur = 0.25f, splashFc0 = 1400.0f, splashFc1 = 420.0f;
    float splashRate = 160.0f, splashTau = 0.014f;
    if (splashStrength > 0.01f) {
        float splashE = 0.5f * waterMass * vImp * vImp;
        float splashEref = 0.5f * 0.25f * 0.75f * 0.75f;
        float splashRatio = std::min(splashE / splashEref, 9.0f);
        splashAmp = 0.30f * std::sqrt(std::max(splashRatio, 0.005f))
                  * (0.55f + 0.45f * saturate01(Froude / 2.5f)) * splashStrength;
        if (splashAmp > 0.28f) splashAmp = 0.28f;
        splashDur = clampf(0.09f + 0.85f * std::sqrt(hWater / 9.81f) * 2.2f + 0.12f * splashStrength, 0.11f, 0.55f);
        // shallow film -> high hiss/pat; deeper water -> lower broad sploosh
        splashFc0 = clampf(520.0f + 2600.0f * std::exp(-hWater / 0.075f), 420.0f, 3400.0f);
        splashFc1 = clampf(190.0f + 520.0f * std::exp(-hWater / 0.22f), 170.0f, 820.0f);
        splashRate = clampf(95.0f + 520.0f * std::exp(-hWater / 0.10f), 70.0f, 700.0f);
        splashTau = clampf(0.009f + 0.040f * std::min(hWater / 0.25f, 1.0f), 0.008f, 0.055f);
    }

    *v = StepVoice{};
    v->active = true;
    v->strength = clampf(e.strength, 0.05f, 2.0f);
    float pan = clampf(c.pan, -1.0f, 1.0f);
    float ang = (pan + 1.0f) * (kPi * 0.25f);
    v->panL = std::cos(ang);
    v->panR = std::sin(ang);
    v->rng = Rng(rng.nextU32() | 1u);
    v->dur = std::max(grDur, splashAmp > 0.01f ? splashDur : 0.0f);
    v->attack = 0.0045f + 0.0045f * moist;
    v->decayMul = std::exp(-1.0f / (grDecayTau * (float)sr));
    v->amp = std::max(ampGran, 0.02f);
    v->fc0 = fGran0; v->fc1 = fGran1;
    v->q = clampf(0.70f + 0.35f * moist, 0.65f, 1.15f);
    v->lowFc = lowFc;
    v->grainRate = grainRate;
    v->grainTau = grainTau;
    v->grainVar = 0.65f + 0.1f * (1.0f - moist);
    v->airMix = 0.12f + 0.18f * (1.0f - moist);
    v->lowMix = 0.30f + 0.32f * moist;
    v->lowSvf.reset();
    v->lowSvf.set(lowFc, 0.55f, (float)sr);
    v->bandSvf.reset();
    v->splashAmp = splashAmp;
    v->splashDur = splashDur;
    v->splashEnv = 1.0f;
    v->splashDecay = std::exp(-1.0f / (splashDur * 0.42f * (float)sr));
    v->splashAttack = 0.008f + 0.006f * saturate01(hWater / 0.15f);
    v->splashFc0 = splashFc0;
    v->splashFc1 = splashFc1;
    v->splashGrainRate = splashRate;
    v->splashGrainTau = splashTau;
    v->splashGrainVar = 0.62f;
    v->splashSvf.reset();
    v->splashSvf.set(splashFc0, 0.62f, (float)sr);
    // splash amplitude is mixed separately inside the voice; keep total level controlled
    v->amp = std::max(ampGran, 0.02f);
    // store low-body contribution by scaling mix; ampLow folded into lowMix relative to amp
    if (v->amp > 1e-4f) v->lowMix *= (ampLow / v->amp) * 2.2f;
}

void AudioEngine::Impl::consumeEvents() {
    uint32_t r = evRead.load(std::memory_order_relaxed);
    uint32_t w = evWrite.load(std::memory_order_acquire);
    while (r != w) {
        const Event& e = events[r & (kEventCap - 1u)];
        spawnFootstep(e);
        ++r;
    }
    evRead.store(r, std::memory_order_release);
}

void AudioEngine::Impl::renderDSP(float* out, uint32_t frames) {
    AudioParams t;
    loadParams(t);
    consumeEvents();

    float& masterRef = masterS;
    const float aR = aRumble, aH = aHiss, aHL = aHissLp;
    const float aFH = aFoamHp, aUR = aUwRumble, aCL = aCamLp;
    const float fsr = (float)sr;
    const float dcR = 0.9985f;

    for (uint32_t i = 0; i < frames; ++i) {
        // ---- parameter smoothing (per sample)
        windS   += cWind   * (clampf(t.windSpeed, 0.0f, 45.0f) - windS);
        panS    += cPan    * (clampf(std::sin(t.windDirRel), -1.0f, 1.0f) - panS);
        waveS   += cWave   * (clampf(t.waveEnergy, 0.0f, 3.0f) - waveS);
        flowS   += cFlow   * (clampf(t.shoreFlow, 0.0f, 8.0f) - flowS);
        foamS   += cFoam   * (clampf(t.foam, 0.0f, 2.5f) - foamS);
        uwS     += cUw     * (clampf(t.underwater, 0.0f, 1.0f) - uwS);
        depthS  += cDepth  * (clampf(t.underwaterDepth, 0.0f, 80.0f) - depthS);
        camSx   += cCam    * (clampf(t.camVelX, -30.0f, 30.0f) - camSx);
        camSy   += cCam    * (clampf(t.camVelY, -30.0f, 30.0f) - camSy);
        camSz   += cCam    * (clampf(t.camVelZ, -30.0f, 30.0f) - camSz);
        masterRef += cMaster * (clampf(t.masterVolume, 0.0f, 1.5f) - masterRef);

        if ((ctrlCount++ & 31u) == 0u) controlUpdate();

        // ---- noise sources (stereo decorrelated for surf; separate for wind/foam)
        float nSurfL = rngSurfL.nextBipolar();
        float nSurfR = rngSurfR.nextBipolar();
        float nWindL = rngWindL.nextBipolar();
        float nWindR = rngWindR.nextBipolar();
        float nCamL  = rngWindL.nextBipolar();
        float nCamR  = rngWindR.nextBipolar();
        float nFoamL = rngWindL.nextBipolar();
        float nFoamR = rngWindR.nextBipolar();
        float nUwL   = rngWindL.nextBipolar();
        float nUwR   = rngWindR.nextBipolar();

        // ---- ocean surf: low rumble + mid body + wash hiss
        float common = 0.5f * (nSurfL + nSurfR);
        float rumInL = 0.72f * common + 0.28f * nSurfL;
        float rumInR = 0.72f * common + 0.28f * nSurfR;
        float rumL = rumL2.lp(rumL1.lp(rumInL, aR), aR);
        float rumR = rumR2.lp(rumR1.lp(rumInR, aR), aR);

        float smLp, smBpL, smHp;
        float smLpR, smBpR, smHpR;
        surfMidL.tick(nSurfL, smLp, smBpL, smHp);
        surfMidR.tick(nSurfR, smLpR, smBpR, smHpR);

        float hL = hissLp.lp(hissL2.hp(hissL1.hp(nSurfL, aH), aH), aHL);
        float hR = hissRp.lp(hissR2.hp(hissR1.hp(nSurfR, aH), aH), aHL);

        float surfL = rumL * ampRumble + smBpL * ampMid + hL * ampHiss;
        float surfR = rumR * ampRumble + smBpR * ampMid + hR * ampHiss;

        // ---- spatial surf emitters along the actual shoreline (delayed, panned, air-damped)
        {
            float surfMono = 0.5f * (surfL + surfR);
            surfRing[surfRingPos] = surfMono;
            if (acCur.surfCount > 0) {
                float spL = 0.0f, spR = 0.0f;
                for (int si = 0; si < acCur.surfCount && si < kMaxSurfSrc; ++si) {
                    const SurfSrcRT& sc = acCur.surf[si];
                    float dl = clampf(sc.delayL, 0.0f, (float)(kSurfRingLen - 2) / fsr) * fsr;
                    float dr = clampf(sc.delayR, 0.0f, (float)(kSurfRingLen - 2) / fsr) * fsr;
                    int il = (int)dl; float fl = dl - (float)il;
                    int ir = (int)dr; float fr = dr - (float)ir;
                    int p0 = surfRingPos - il; if (p0 < 0) p0 += kSurfRingLen;
                    int p1 = p0 - 1; if (p1 < 0) p1 += kSurfRingLen;
                    float sl = surfRing[p0] * (1.0f - fl) + surfRing[p1] * fl;
                    int q0 = surfRingPos - ir; if (q0 < 0) q0 += kSurfRingLen;
                    int q1 = q0 - 1; if (q1 < 0) q1 += kSurfRingLen;
                    float sr2 = surfRing[q0] * (1.0f - fr) + surfRing[q1] * fr;
                    srcLpState[si][0] += srcAlpha[si] * (sl - srcLpState[si][0]);
                    srcLpState[si][1] += srcAlpha[si] * (sr2 - srcLpState[si][1]);
                    spL += srcLpState[si][0] * sc.gainL;
                    spR += srcLpState[si][1] * sc.gainR;
                }
                surfL = spL;
                surfR = spR;
            }
            surfRingPos++; if (surfRingPos >= kSurfRingLen) surfRingPos = 0;
        }

        // ---- wind: low whoosh + mid body + high whistle, panned/gusting
        float wlLp, wlBp, wlHp, wmLp, wmBp, wmHp, whLp, whBp, whHp;
        float wlLpR, wlBpR, wlHpR, wmLpR, wmBpR, wmHpR, whLpR, whBpR, whHpR;
        windLowL.tick(nWindL, wlLp, wlBp, wlHp);
        windMidL.tick(nWindL, wmLp, wmBp, wmHp);
        windHighL.tick(nWindL, whLp, whBp, whHp);
        windLowR.tick(nWindR, wlLpR, wlBpR, wlHpR);
        windMidR.tick(nWindR, wmLpR, wmBpR, wmHpR);
        windHighR.tick(nWindR, whLpR, whBpR, whHpR);

        float windL = (wlBp * ampWindLow + wmBp * ampWindMid + whBp * ampWindHigh) * windGainL;
        float windR = (wlBpR * ampWindLow + wmBpR * ampWindMid + whBpR * ampWindHigh) * windGainR;

        // ---- camera self-motion air rush
        float camL = camLpL.lp(nCamL, aCL) * ampCam * camGainL;
        float camR = camLpR.lp(nCamR, aCL) * ampCam * camGainR;

        // ---- foam fizz: granular high-pass hiss + bubble pings
        float fizzHpL = foamL2.hp(foamL1.hp(nFoamL, aFH), aFH);
        float fizzHpR = foamR2.hp(foamR1.hp(nFoamR, aFH), aFH);
        float fizzL = fizzHpL * ampFoam * (0.55f + 0.65f * fizzGrain);
        float fizzR = fizzHpR * ampFoam * (0.55f + 0.65f * fizzGrain);

        float bubbleL = 0.0f, bubbleR = 0.0f;
        for (auto& b : foamBubbles) {
            float s = b.process();
            if (s != 0.0f) { bubbleL += s * b.panL; bubbleR += s * b.panR; }
        }

        // ---- footsteps
        float stepL = 0.0f, stepR = 0.0f;
        for (auto& v : steps) {
            if (v.active) v.render(fsr, stepL, stepR);
        }

        // ---- early reflections + late diffuse reverb from the ray-traced scene
        float reflWetL = 0.0f, reflWetR = 0.0f;
        if (acCur.tapCount > 0 || acCur.wetGain > 0.0001f) {
            float sendMono = 0.62f * 0.5f * (surfL + surfR)
                           + 0.55f * 0.5f * (stepL + stepR)
                           + 0.12f * 0.5f * (windL + windR)
                           + 0.30f * 0.5f * (fizzL + fizzR);
            reflRing[reflRingPos] = sendMono;
            for (int ti = 0; ti < acCur.tapCount && ti < kMaxAcTaps; ++ti) {
                const AcousticTapRT& tp = acCur.taps[ti];
                float dl = clampf(tp.delayL, 0.0f, (float)(kReflRingLen - 2) / fsr) * fsr;
                float dr = clampf(tp.delayR, 0.0f, (float)(kReflRingLen - 2) / fsr) * fsr;
                int il = (int)dl; float fl = dl - (float)il;
                int ir = (int)dr; float fr = dr - (float)ir;
                int p0 = reflRingPos - il; if (p0 < 0) p0 += kReflRingLen;
                int p1 = p0 - 1; if (p1 < 0) p1 += kReflRingLen;
                float sl = reflRing[p0] * (1.0f - fl) + reflRing[p1] * fl;
                int q0 = reflRingPos - ir; if (q0 < 0) q0 += kReflRingLen;
                int q1 = q0 - 1; if (q1 < 0) q1 += kReflRingLen;
                float sr2 = reflRing[q0] * (1.0f - fr) + reflRing[q1] * fr;
                reflLpState[ti][0] += tapAlpha[ti] * (sl - reflLpState[ti][0]);
                reflLpState[ti][1] += tapAlpha[ti] * (sr2 - reflLpState[ti][1]);
                reflWetL += reflLpState[ti][0] * tp.gainL;
                reflWetR += reflLpState[ti][1] * tp.gainR;
            }
            // late diffuse tail: 8-line feedback delay network (Hadamard mixing)
            if (acCur.wetGain > 0.0001f) {
                float fd[8];
                for (int k = 0; k < 8; ++k) {
                    float x = fdnBuf[k][fdnPos[k]];
                    // damping low-pass in feedback path (lateDamp is Hz cutoff)
                    float a = clampf(1.0f - std::exp(-kTwoPiF * acCur.lateDamp / fsr), 0.001f, 1.0f);
                    fdnLp[k] += a * (x - fdnLp[k]);
                    fd[k] = fdnLp[k];
                }
                // 8-point fast Walsh-Hadamard mixing, normalized
                for (int step = 1; step < 8; step <<= 1) {
                    for (int i = 0; i < 8; i += step << 1) {
                        for (int j = 0; j < step; ++j) {
                            float u = fd[i + j], v = fd[i + j + step];
                            fd[i + j] = u + v;
                            fd[i + j + step] = u - v;
                        }
                    }
                }
                const float hNorm = 0.35355339f;
                float inFdn = sendMono * 0.32f;
                float revL = 0.0f, revR = 0.0f;
                static const float outL[8] = { 1, -1, 1, 0, 1, -1, 0, 1 };
                static const float outR[8] = { 0, 1, -1, 1, 1, 0, -1, -1 };
                for (int k = 0; k < 8; ++k) {
                    float y = fd[k] * hNorm * fdnG[k];
                    fdnBuf[k][fdnPos[k]] = inFdn + y;
                    fdnPos[k]++; if (fdnPos[k] >= fdnLen[k]) fdnPos[k] = 0;
                    revL += y * outL[k];
                    revR += y * outR[k];
                }
                reflWetL += revL * acCur.wetGain;
                reflWetR += revR * acCur.wetGain;
            }
            reflRingPos++; if (reflRingPos >= kReflRingLen) reflRingPos = 0;
        }

        // ---- dry (air) stereo mix
        float dryL = surfL + windL + camL + fizzL + bubbleL + stepL + reflWetL;
        float dryR = surfR + windR + camR + fizzR + bubbleR + stepR + reflWetR;

        // ---- underwater: 4-pole low-pass, low rumble, bubbles, smooth crossfade
        float u1L, u2L, u3L, u1Lp, u1Lb, u1Lh;
        uwLp1L.tick(dryL, u1L, u1Lb, u1Lh);
        uwLp2L.tick(u1L, u2L, u3L, u1Lp);
        float u1R, u2R, u3R, u1Rp, u1Rb, u1Rh;
        uwLp1R.tick(dryR, u1R, u1Rb, u1Rh);
        uwLp2R.tick(u1R, u2R, u3R, u1Rp);

        float uwCommon = 0.5f * (nUwL + nUwR);
        float uwRumL = uwRumL2.lp(uwRumL1.lp(0.72f * uwCommon + 0.28f * nUwL, aUR), aUR);
        float uwRumR = uwRumR2.lp(uwRumR1.lp(0.72f * uwCommon + 0.28f * nUwR, aUR), aUR);

        float uwBubbleL = 0.0f, uwBubbleR = 0.0f;
        for (auto& b : uwBubbles) {
            float s = b.process();
            if (s != 0.0f) { uwBubbleL += s * b.panL; uwBubbleR += s * b.panR; }
        }

        float uw = clampf(uwS, 0.0f, 1.0f);
        float mixL = dryL * (1.0f - uw) + u2L * uw + uwRumL * ampUwRumble * uw + uwBubbleL;
        float mixR = dryR * (1.0f - uw) + u2R * uw + uwRumR * ampUwRumble * uw + uwBubbleR;

        // ---- DC blocker
        float yL = mixL - dcXL + dcR * dcYL;
        dcXL = mixL; dcYL = yL;
        float yR = mixR - dcXR + dcR * dcYR;
        dcXR = mixR; dcYR = yR;

        // ---- master volume + soft limiter (ceiling 0.95) + finite guard
        float oL = softLimit(yL * masterRef);
        float oR = softLimit(yR * masterRef);
        if (!std::isfinite(oL)) oL = 0.0f;
        if (!std::isfinite(oR)) oR = 0.0f;
        out[2 * i] = oL;
        out[2 * i + 1] = oR;
    }
}

void AudioEngine::Impl::fillDeviceBuffer(uint8_t* data, uint32_t frames, bool isFloat) {
    if (isFloat) {
        renderDSP(reinterpret_cast<float*>(data), frames);
    } else {
        int16_t* dst = reinterpret_cast<int16_t*>(data);
        float tmp[2048]; // 1024 stereo frames
        uint32_t done = 0;
        while (done < frames) {
            uint32_t chunk = frames - done;
            if (chunk > 1024u) chunk = 1024u;
            renderDSP(tmp, chunk);
            for (uint32_t i = 0; i < chunk * 2u; ++i) {
                float v = clampf(tmp[i], -1.0f, 1.0f);
                long r = std::lrintf(v * 32767.0f);
                if (r > 32767) r = 32767;
                if (r < -32768) r = -32768;
                dst[done * 2u + i] = (int16_t)r;
            }
            done += chunk;
        }
    }
}

#if defined(_WIN32)
namespace {

struct WasapiStream {
    IMMDeviceEnumerator* enumerator = nullptr;
    IMMDevice* device = nullptr;
    IAudioClient* client = nullptr;
    IAudioRenderClient* render = nullptr;
    HANDLE event = nullptr;
    UINT32 bufferFrames = 0;
    bool isFloat = true;
    bool ok = false;

    void close() {
        if (client) client->Stop();
        if (render) { render->Release(); render = nullptr; }
        if (client) { client->Release(); client = nullptr; }
        if (device) { device->Release(); device = nullptr; }
        if (enumerator) { enumerator->Release(); enumerator = nullptr; }
        if (event) { CloseHandle(event); event = nullptr; }
        ok = false;
    }
};

bool tryOpenFormat(WasapiStream& s, uint32_t sr, bool wantFloat) {
    if (s.client) { s.client->Release(); s.client = nullptr; }
    if (s.render) { s.render->Release(); s.render = nullptr; }
    if (s.event) { CloseHandle(s.event); s.event = nullptr; }

    HRESULT hr = s.device->Activate(__uuidof(IAudioClient), CLSCTX_ALL, nullptr,
                                    reinterpret_cast<void**>(&s.client));
    if (FAILED(hr) || !s.client) return false;

    WAVEFORMATEX wf;
    std::memset(&wf, 0, sizeof(wf));
    wf.nChannels = 2;
    wf.nSamplesPerSec = sr;
    if (wantFloat) {
        wf.wFormatTag = WAVE_FORMAT_IEEE_FLOAT;
        wf.wBitsPerSample = 32;
        wf.nBlockAlign = 8;
    } else {
        wf.wFormatTag = WAVE_FORMAT_PCM;
        wf.wBitsPerSample = 16;
        wf.nBlockAlign = 4;
    }
    wf.nAvgBytesPerSec = sr * wf.nBlockAlign;
    wf.cbSize = 0;

    REFERENCE_TIME dur = 200000; // 20 ms shared-mode buffer
    DWORD flags = AUDCLNT_STREAMFLAGS_EVENTCALLBACK |
                  AUDCLNT_STREAMFLAGS_AUTOCONVERTPCM |
                  AUDCLNT_STREAMFLAGS_SRC_DEFAULT_QUALITY;
    hr = s.client->Initialize(AUDCLNT_SHAREMODE_SHARED, flags, dur, 0, &wf, nullptr);
    if (FAILED(hr)) {
        // Some drivers reject AUTOCONVERTPCM when the mix format already matches.
        hr = s.client->Initialize(AUDCLNT_SHAREMODE_SHARED,
                                  AUDCLNT_STREAMFLAGS_EVENTCALLBACK, dur, 0, &wf, nullptr);
        if (FAILED(hr)) return false;
    }

    if (FAILED(s.client->GetBufferSize(&s.bufferFrames)) || s.bufferFrames == 0) return false;
    s.event = CreateEventW(nullptr, FALSE, FALSE, nullptr);
    if (!s.event) return false;
    if (FAILED(s.client->SetEventHandle(s.event))) return false;
    if (FAILED(s.client->GetService(__uuidof(IAudioRenderClient),
                                    reinterpret_cast<void**>(&s.render))) || !s.render) {
        return false;
    }
    s.isFloat = wantFloat;
    return true;
}

} // namespace
#endif // _WIN32

void AudioEngine::Impl::threadMain() {
#if defined(_WIN32)
    HRESULT coHr = CoInitializeEx(nullptr, COINIT_MULTITHREADED);
    bool coInit = SUCCEEDED(coHr);
    WasapiStream s;
    bool opened = false;

    if (coInit || coHr == RPC_E_CHANGED_MODE) {
        HRESULT hr = CoCreateInstance(__uuidof(MMDeviceEnumerator), nullptr, CLSCTX_ALL,
                                      __uuidof(IMMDeviceEnumerator),
                                      reinterpret_cast<void**>(&s.enumerator));
        if (SUCCEEDED(hr) && s.enumerator) {
            hr = s.enumerator->GetDefaultAudioEndpoint(eRender, eConsole, &s.device);
            if (SUCCEEDED(hr) && s.device) {
                if (tryOpenFormat(s, sr, true)) {
                    opened = true;
                    s.isFloat = true;
                } else if (tryOpenFormat(s, sr, false)) {
                    opened = true;
                    s.isFloat = false;
                }
            }
        }
    }

    if (opened && s.client && s.render) {
        SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_TIME_CRITICAL);
        status.store(s.isFloat ? ST_OK_FLOAT : ST_OK_PCM16, std::memory_order_release);
        deviceActive.store(true, std::memory_order_release);

        // Prime the shared buffer before starting the stream.
        UINT32 padding = 0;
        if (SUCCEEDED(s.client->GetCurrentPadding(&padding))) {
            UINT32 avail = s.bufferFrames > padding ? (s.bufferFrames - padding) : 0;
            if (avail > 0) {
                BYTE* data = nullptr;
                if (SUCCEEDED(s.render->GetBuffer(avail, &data)) && data) {
                    fillDeviceBuffer(data, avail, s.isFloat);
                    s.render->ReleaseBuffer(avail, 0);
                }
            }
        }
        bool started = SUCCEEDED(s.client->Start());

        while (!stopFlag.load(std::memory_order_acquire) && started) {
            DWORD w = WaitForSingleObject(s.event, 50);
            if (stopFlag.load(std::memory_order_acquire)) break;
            if (w != WAIT_OBJECT_0 && w != WAIT_TIMEOUT) { started = false; break; }
            if (w == WAIT_TIMEOUT) {
                // Still top up if somehow idle; normally no-op.
            }
            UINT32 pad = 0;
            if (FAILED(s.client->GetCurrentPadding(&pad))) { started = false; break; }
            UINT32 avail = s.bufferFrames > pad ? (s.bufferFrames - pad) : 0;
            if (avail == 0) continue;
            BYTE* data = nullptr;
            HRESULT hr = s.render->GetBuffer(avail, &data);
            if (FAILED(hr) || !data) { started = false; break; }
            fillDeviceBuffer(data, avail, s.isFloat);
            hr = s.render->ReleaseBuffer(avail, 0);
            if (FAILED(hr)) { started = false; break; }
        }

        deviceActive.store(false, std::memory_order_release);
        s.close();
        if (!started) status.store(ST_FALLBACK, std::memory_order_release);
    } else {
        if (s.enumerator || s.device || s.client) s.close();
        status.store(ST_FALLBACK, std::memory_order_release);
        deviceActive.store(false, std::memory_order_release);
    }

    // Silent-but-running fallback loop (also used after device loss).
    while (!stopFlag.load(std::memory_order_acquire)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    if (coInit) CoUninitialize();
#else
    // Linux: silent stub. The DSP state and thread structure are identical; an ALSA
    // backend (snd_pcm_open / snd_pcm_writei with SND_PCM_FORMAT_FLOAT_LE, 48 kHz stereo)
    // plugs into the same fill/render path where the Windows loop calls renderDSP().
    status.store(ST_LINUX_STUB, std::memory_order_release);
    deviceActive.store(false, std::memory_order_release);
    while (!stopFlag.load(std::memory_order_acquire)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
#endif
}

// ------------------------------------------------------------------ public API
AudioEngine::AudioEngine() noexcept = default;
AudioEngine::~AudioEngine() { shutdown(); }

bool AudioEngine::init(uint32_t sampleRate, uint32_t seed) noexcept {
    stop();
    if (impl_) { delete impl_; impl_ = nullptr; }
    impl_ = new (std::nothrow) Impl();
    if (!impl_) return false;
    impl_->initDsp(sampleRate, seed);
    return true;
}

bool AudioEngine::start() noexcept {
    if (!impl_) return false;
    if (impl_->running.load(std::memory_order_acquire)) return true;
    impl_->stopFlag.store(false, std::memory_order_release);
    try {
        Impl* im = impl_;
        impl_->thread = std::thread([im]() { im->threadMain(); });
    } catch (...) {
        impl_->status.store(ST_FALLBACK, std::memory_order_release);
        return false;
    }
    impl_->running.store(true, std::memory_order_release);
    return true;
}

void AudioEngine::stop() noexcept {
    if (!impl_) return;
    impl_->stopFlag.store(true, std::memory_order_release);
    if (impl_->thread.joinable()) impl_->thread.join();
    impl_->running.store(false, std::memory_order_release);
    impl_->deviceActive.store(false, std::memory_order_release);
    if (impl_->status.load(std::memory_order_acquire) == ST_OK_FLOAT ||
        impl_->status.load(std::memory_order_acquire) == ST_OK_PCM16) {
        impl_->status.store(ST_IDLE, std::memory_order_release);
    }
}

void AudioEngine::shutdown() noexcept {
    if (!impl_) return;
    stop();
    delete impl_;
    impl_ = nullptr;
}

void AudioEngine::updateParams(const AudioParams& p) noexcept {
    if (!impl_) return;
    impl_->pWindSpeed.store(p.windSpeed, std::memory_order_relaxed);
    impl_->pWindDirRel.store(p.windDirRel, std::memory_order_relaxed);
    impl_->pWaveEnergy.store(p.waveEnergy, std::memory_order_relaxed);
    impl_->pShoreFlow.store(p.shoreFlow, std::memory_order_relaxed);
    impl_->pFoam.store(p.foam, std::memory_order_relaxed);
    impl_->pUnderwater.store(p.underwater, std::memory_order_relaxed);
    impl_->pUnderwaterDepth.store(p.underwaterDepth, std::memory_order_relaxed);
    impl_->pCamVelX.store(p.camVelX, std::memory_order_relaxed);
    impl_->pCamVelY.store(p.camVelY, std::memory_order_relaxed);
    impl_->pCamVelZ.store(p.camVelZ, std::memory_order_relaxed);
    impl_->pMasterVolume.store(p.masterVolume, std::memory_order_relaxed);
}

void AudioEngine::triggerFootstep(const FootstepContact& contact, float strength) noexcept {
    if (!impl_) return;
    uint32_t w = impl_->evWrite.load(std::memory_order_relaxed);
    uint32_t r = impl_->evRead.load(std::memory_order_acquire);
    if (w - r >= Impl::kEventCap) {
        impl_->evDropped.fetch_add(1, std::memory_order_relaxed);
        return;
    }
    Impl::Event& e = impl_->events[w & (Impl::kEventCap - 1u)];
    e.contact = contact;
    e.strength = clampf(strength, 0.05f, 2.0f);
    impl_->evWrite.store(w + 1, std::memory_order_release);
}

void AudioEngine::triggerFootstep(FootstepSurface surface, float strength, float pan) noexcept {
    // Convenience adapter for tests/tools: expresses the named case as physical substrate
    // state (saturation / free-water depth); the same physics model synthesizes all cases.
    FootstepContact c;
    c.pan = pan;
    switch (surface) {
        case FootstepSurface::DrySand: c.moisture = 0.05f; c.waterDepthM = 0.0f; c.compaction = 0.15f; break;
        case FootstepSurface::WetSand: c.moisture = 0.72f; c.waterDepthM = 0.0f; c.compaction = 0.55f; break;
        case FootstepSurface::Wading:
        default:                      c.moisture = 1.00f; c.waterDepthM = 0.085f; c.compaction = 0.35f; break;
    }
    triggerFootstep(c, strength);
}

void AudioEngine::renderOffline(float* interleavedStereo, uint32_t frames) noexcept {
    if (!impl_ || !interleavedStereo) return;
    impl_->renderDSP(interleavedStereo, frames);
}

int AudioEngine::acousticTapCount() const noexcept {
    return impl_ ? impl_->acSlot[impl_->acActive.load(std::memory_order_acquire)].tapCount : 0;
}
int AudioEngine::acousticSurfCount() const noexcept {
    return impl_ ? impl_->acSlot[impl_->acActive.load(std::memory_order_acquire)].surfCount : 0;
}
float AudioEngine::acousticRt60() const noexcept {
    return impl_ ? impl_->acSlot[impl_->acActive.load(std::memory_order_acquire)].rt60 : 0.0f;
}
bool AudioEngine::isRunning() const noexcept {
    return impl_ && impl_->running.load(std::memory_order_acquire);
}

bool AudioEngine::isDeviceActive() const noexcept {
    return impl_ && impl_->deviceActive.load(std::memory_order_acquire);
}

uint32_t AudioEngine::sampleRate() const noexcept {
    return impl_ ? impl_->sr : 0u;
}

const char* AudioEngine::statusMessage() const noexcept {
    if (!impl_) return "uninitialized";
    switch (impl_->status.load(std::memory_order_acquire)) {
        case ST_IDLE:       return "idle (initialized, not started)";
        case ST_OK_FLOAT:   return "WASAPI shared 48k stereo float32";
        case ST_OK_PCM16:   return "WASAPI shared 48k stereo PCM16";
        case ST_FALLBACK:   return "silent fallback (no audio device or WASAPI failure)";
        case ST_LINUX_STUB: return "Linux stub (silent; ALSA-ready structure)";
        default:            return "uninitialized";
    }
}

// ------------------------------------------------------------------ spatial acoustics
namespace {

inline void hadamard_unused();

struct AcRayHit {
    bool hit = false;
    float t = 0.0f;
    float px = 0, py = 0, pz = 0;
    float nx = 0, ny = 1, nz = 0;
    float reflect = 0.12f; // broadband reflection coefficient (porous sand low, rock/water high)
    bool isWater = false;
};

// Ray-march against terrain heightfield, rock ellipsoids and the sea plane. Returns the first hit.
static AcRayHit traceRay(const AcousticScene& sc, float ox, float oy, float oz,
                         float dx, float dy, float dz, float maxDist) {
    AcRayHit hres;
    float prevT = 0.0f;
    float t = 0.35f;
    float hPrev = oy - (sc.heightAt ? sc.heightAt(sc.heightUser, ox, oz) : -5.0f);
    for (int i = 0; i < 160 && t < maxDist; ++i) {
        float step = 0.7f + t * 0.055f;
        if (step > 5.0f) step = 5.0f;
        float qx = ox + dx * t, qy = oy + dy * t, qz = oz + dz * t;
        float ground = sc.heightAt ? sc.heightAt(sc.heightUser, qx, qz) : -5.0f;
        float hcur = qy - ground;
        // rock ellipsoids
        for (int b = 0; b < sc.obstacleCount; ++b) {
            const AcousticObstacle& ob = sc.obstacles[b];
            float ex = (qx - ob.x) / ob.rx, ey = (qy - ob.y) / ob.ry, ez = (qz - ob.z) / ob.rz;
            if (ex * ex + ey * ey + ez * ez < 1.0f) {
                // sphere-like normal for an ellipsoid
                float nx = ex / ob.rx, ny = ey / ob.ry, nz = ez / ob.rz;
                float nl = std::sqrt(nx * nx + ny * ny + nz * nz);
                if (nl < 1e-6f) { nx = 0; ny = 1; nz = 0; nl = 1; }
                hres.hit = true; hres.t = t;
                hres.px = qx; hres.py = qy; hres.pz = qz;
                hres.nx = nx / nl; hres.ny = ny / nl; hres.nz = nz / nl;
                hres.reflect = 0.42f + 0.30f * (1.0f - std::fabs(dx * hres.nx + dy * hres.ny + dz * hres.nz));
                return hres;
            }
        }
        // sea / water plane where terrain is submerged
        if (dy < 0.0f && qy <= sc.seaLevel && sc.seaLevel > ground && hPrev > (sc.seaLevel - ground)) {
            float d0 = (oy - sc.seaLevel), d1 = (qy - sc.seaLevel);
            float frac = (d0 - d1) != 0.0f ? d0 / (d0 - d1) : 1.0f;
            float hitT = prevT + (t - prevT) * clampf(frac, 0.0f, 1.0f);
            float tx = ox + dx * hitT, tz = oz + dz * hitT;
            hres.hit = true; hres.t = hitT; hres.px = tx; hres.py = sc.seaLevel; hres.pz = tz;
            hres.nx = 0.0f; hres.ny = 1.0f; hres.nz = 0.0f;
            hres.reflect = 0.72f + 0.22f * std::fabs(dy); // near-total at grazing incidence
            hres.isWater = true;
            return hres;
        }
        // terrain crossing (from above to below)
        if (hcur <= 0.02f && hPrev > -0.2f && dy < 0.3f) {
            float frac = (hPrev - hcur) != 0.0f ? hPrev / (hPrev - hcur) : 1.0f;
            float hitT = prevT + (t - prevT) * clampf(frac, 0.0f, 1.0f);
            float tx = ox + dx * hitT, tz = oz + dz * hitT;
            float gy = sc.heightAt ? sc.heightAt(sc.heightUser, tx, tz) : -5.0f;
            // terrain normal from height gradient
            const float e = 0.6f;
            float hx = (sc.heightAt ? sc.heightAt(sc.heightUser, tx + e, tz) : gy)
                     - (sc.heightAt ? sc.heightAt(sc.heightUser, tx - e, tz) : gy);
            float hz = (sc.heightAt ? sc.heightAt(sc.heightUser, tx, tz + e) : gy)
                     - (sc.heightAt ? sc.heightAt(sc.heightUser, tx, tz - e) : gy);
            float nx = -hx / (2.0f * e), nz = -hz / (2.0f * e), ny = 1.0f;
            float nl = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (nl < 1e-6f) { nl = 1.0f; }
            hres.hit = true; hres.t = hitT;
            hres.px = tx; hres.py = gy; hres.pz = tz;
            hres.nx = nx / nl; hres.ny = ny / nl; hres.nz = nz / nl;
            float slope = std::sqrt(nx * nx + nz * nz) / std::max(0.2f, ny);
            // rock/headland slopes reflect more than porous dry sand; saturated sand lower
            float porous = clampf(1.0f - slope * 1.2f, 0.05f, 1.0f);
            hres.reflect = 0.10f + 0.32f * slope + 0.20f * clampf((gy - sc.seaLevel + 0.1f) * 0.4f, 0.0f, 1.0f);
            if (gy < sc.seaLevel + 0.05f) hres.reflect = 0.16f; // wet sand
            (void)porous;
            return hres;
        }
        prevT = t;
        hPrev = hcur;
        t += step;
    }
    return hres;
}

static bool lineOfSight(const AcousticScene& sc, float ax, float ay, float az,
                        float bx, float by, float bz) {
    float dx = bx - ax, dy = by - ay, dz = bz - az;
    float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (dist < 1e-3f) return true;
    int steps = (int)std::min(80.0f, std::max(6.0f, dist / 1.2f));
    for (int i = 1; i < steps; ++i) {
        float t = (float)i / (float)steps;
        float qx = ax + dx * t, qy = ay + dy * t, qz = az + dz * t;
        float ground = sc.heightAt ? sc.heightAt(sc.heightUser, qx, qz) : -5.0f;
        if (qy < ground - 0.05f) return false;
        for (int b = 0; b < sc.obstacleCount; ++b) {
            const AcousticObstacle& ob = sc.obstacles[b];
            float ex = (qx - ob.x) / ob.rx, ey = (qy - ob.y) / ob.ry, ez = (qz - ob.z) / ob.rz;
            if (ex * ex + ey * ey + ez * ez < 0.92f) return false;
        }
    }
    return true;
}

static inline float airCutoffHz(float dist, float tempC, float humidity) {
    // Approximate ISO 9613-1 high-frequency air absorption: hotter/drier/higher distance
    // lower the effective low-pass cutoff. Base ~20 kHz at 1 m, falling with distance.
    float t = clampf((tempC - 20.0f) * 0.006f + (0.55f - humidity) * 0.25f, -0.15f, 0.25f);
    return clampf(20000.0f / (1.0f + dist * (0.018f + 0.012f * t)), 900.0f, 20000.0f);
}

static inline void equalPowerPan(float pan, float& gl, float& gr) {
    float ang = (clampf(pan, -1.0f, 1.0f) + 1.0f) * 0.7853981634f;
    gl = std::cos(ang);
    gr = std::sin(ang);
}

} // namespace

void AudioEngine::updateAcousticScene(const AcousticScene& scene, const float listenerPos[3], float yawRad) noexcept {
    if (!impl_) return;
    const float lx = listenerPos[0], ly = listenerPos[1], lz = listenerPos[2];
    // camera horizontal basis (yaw 0 = -Z)
    const float sx = std::sin(yawRad), cz = std::cos(yawRad);
    const float fwdX = sx, fwdZ = -cz;
    const float rgtX = cz, rgtZ = sx;

    AcousticSnapshot snap; // default zero: no reflections unless geometry produces them
    float energySum = 0.0f; int energyCount = 0; float pathSum = 0.0f; float reflSum = 0.0f;

    // ---- direct shoreline surf emitters (delay, occlusion, air absorption, ITD + head shadow)
    auto addSurfSource = [&](const SurfSource& src) {
        if (snap.surfCount >= kMaxSurfSrc) return;
        float dx = src.x - lx, dy = src.y - ly, dz = src.z - lz;
        float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (dist > 400.0f) return;
        float sxr = dx * rgtX + dz * rgtZ;
        float sxf = dx * fwdX + dz * fwdZ;
        float az = std::atan2(sxr, sxf);
        float pan = clampf(std::sin(az), -1.0f, 1.0f);
        float gl, gr; equalPowerPan(pan, gl, gr);
        // head shadowing: far ear gets attenuated highs
        bool vis = lineOfSight(scene, lx, ly, lz, src.x, src.y, src.z);
        float occ = vis ? 1.0f : 0.28f;
        float gain = src.strength * occ * (12.0f / (12.0f + dist)) * (vis ? 1.0f : 0.8f);
        float delay = dist / kSpeedOfSound;
        float itd = 0.00062f * pan; // max ~0.62 ms interaural time difference
        SurfSrcRT s;
        s.delayL = std::max(0.0f, delay - 0.5f * itd);
        s.delayR = std::max(0.0f, delay + 0.5f * itd);
        s.gainL = gl * gain; s.gainR = gr * gain;
        s.lpf = airCutoffHz(dist, scene.airTempC, scene.humidity) * (pan > 0.15f ? 0.72f : (pan < -0.15f ? 1.0f : 0.9f));
        snap.surf[snap.surfCount++] = s;
    };
    for (int i = 0; i < scene.surfSourceCount && i < 6; ++i) addSurfSource(scene.surfSources[i]);

    // ---- Monte-Carlo acoustic ray tracing from listener out into the real scene.
    // 84 quasi-uniform Fibonacci directions, one reflection bounce each, matched against the
    // shoreline emitters to form early reflection taps + diffuse late-tail energy.
    const int nRays = 128;
    float tempTapsDelayL[kMaxAcTaps]{}, tempTapsDelayR[kMaxAcTaps]{};
    float tempTapsGainL[kMaxAcTaps]{}, tempTapsGainR[kMaxAcTaps]{};
    float tempTapsLpf[kMaxAcTaps]{};
    int tapCount = 0;
    auto pushTap = [&](float delay, float gl, float gr, float lpfHz) {
        // merge taps closer than 2.5 ms by summing their gains
        for (int i = 0; i < tapCount; ++i) {
            if (std::fabs(tempTapsDelayL[i] - delay) < 0.0025f) {
                tempTapsGainL[i] += gl; tempTapsGainR[i] += gr;
                return;
            }
        }
        if (tapCount < kMaxAcTaps) {
            int i = tapCount++;
            tempTapsDelayL[i] = delay; tempTapsDelayR[i] = delay;
            tempTapsGainL[i] = gl; tempTapsGainR[i] = gr;
            tempTapsLpf[i] = lpfHz;
        } else {
            // replace weakest tap if this one is stronger
            int weakest = 0; float wg = 1e9f;
            for (int i = 0; i < kMaxAcTaps; ++i) {
                float g = std::fabs(tempTapsGainL[i]) + std::fabs(tempTapsGainR[i]);
                if (g < wg) { wg = g; weakest = i; }
            }
            if (gl * gl + gr * gr > wg * wg) {
                tempTapsDelayL[weakest] = delay; tempTapsDelayR[weakest] = delay;
                tempTapsGainL[weakest] = gl; tempTapsGainR[weakest] = gr;
                tempTapsLpf[weakest] = lpfHz;
            }
        }
    };

    for (int ri = 0; ri < nRays; ++ri) {
        // Fibonacci sphere, biased toward upper hemisphere + some ground/water bounce (all dirs)
        float u = (float)ri + 0.5f;
        float phi = std::acos(1.0f - 2.0f * u / (float)nRays);
        float theta = 2.39996323f * (float)ri;
        float dx = std::sin(phi) * std::cos(theta);
        float dy = std::cos(phi);
        float dz = std::sin(phi) * std::sin(theta);
        if (dy < -0.35f) dy = -0.35f; // don't waste rays straight down
        float dl = std::sqrt(dx * dx + dy * dy + dz * dz);
        dx /= dl; dy /= dl; dz /= dl;
        AcRayHit h = traceRay(scene, lx, ly, lz, dx, dy, dz, 110.0f);
        if (!h.hit) continue;
        // reflection direction
        float dn = dx * h.nx + dy * h.ny + dz * h.nz;
        float rx = dx - 2.0f * dn * h.nx;
        float ry = dy - 2.0f * dn * h.ny;
        float rz = dz - 2.0f * dn * h.nz;
        // arrival direction at listener is -dir; pan from that
        float arrX = -dx, arrZ = -dz;
        float pan = clampf((arrX * rgtX + arrZ * rgtZ) / std::max(0.2f, std::sqrt(arrX * arrX + arrZ * arrZ)), -1.0f, 1.0f);
        float tgl, tgr; equalPowerPan(pan, tgl, tgr);
        bool matched = false;
        float surfBound = std::max(1, scene.surfSourceCount);
        for (int si = 0; si < scene.surfSourceCount && si < 6; ++si) {
            const SurfSource& src = scene.surfSources[si];
            float psx = src.x - h.px, psy = src.y - h.py, psz = src.z - h.pz;
            float psd = std::sqrt(psx * psx + psy * psy + psz * psz);
            if (psd < 1.0f || psd > 180.0f) continue;
            float cosA = (rx * psx + ry * psy + rz * psz) / psd;
            if (cosA < 0.38f) continue; // not aligned with reflected ray toward source
            if (!lineOfSight(scene, h.px, h.py + 0.15f, h.pz, src.x, src.y, src.z)) continue;
            float pathLen = h.t + psd;
            float delay = pathLen / kSpeedOfSound;
            float geom = 1.0f / (1.0f + pathLen * 0.055f);
            float gain = src.strength * h.reflect * geom * (0.35f + 0.65f * cosA) * 0.85f;
            if (delay > 0.85f) continue;
            float itd = 0.00052f * pan;
            pushTap(delay, tgl * gain, tgr * gain, airCutoffHz(pathLen * 0.85f, scene.airTempC, scene.humidity));
            energySum += gain * gain; ++energyCount; pathSum += pathLen; reflSum += h.reflect;
            matched = true;
        }
        // diffuse/unmatched reflections contribute to the late reverberant field
        if (!matched) {
            float geom = 1.0f / (1.0f + h.t * 0.05f);
            float gr = h.reflect * geom * (surfBound > 0 ? 0.33f : 0.0f);
            energySum += gr * gr; ++energyCount; pathSum += h.t; reflSum += h.reflect;
        }
    }

    // assemble snapshot
    for (int i = 0; i < tapCount; ++i) {
        AcousticTapRT t;
        t.delayL = tempTapsDelayL[i];
        t.delayR = tempTapsDelayR[i] + 0.00045f * clampf((tempTapsGainR[i] - tempTapsGainL[i]), -1.0f, 1.0f);
        t.gainL = tempTapsGainL[i]; t.gainR = tempTapsGainR[i];
        t.lpf = clampf(tempTapsLpf[i], 350.0f, 16000.0f);
        snap.taps[snap.tapCount++] = t;
    }
    if (scene.surfSourceCount > 0) {
        float avgDist = energyCount > 0 ? pathSum / (float)energyCount : 12.0f;
        float avgRefl = energyCount > 0 ? reflSum / (float)energyCount : 0.2f;
        // open porous beach decays fast; water/rock/cliffs extend the diffuse tail
        snap.rt60 = clampf(0.22f + 0.95f * avgRefl + 0.010f * avgDist, 0.22f, 2.2f);
        snap.lateDamp = clampf(2600.0f + 5200.0f * avgRefl, 1800.0f, 8000.0f);
        snap.wetGain = clampf(0.018f + 0.20f * energySum / std::max(1.0f, (float)energyCount) * 8.0f, 0.0f, 0.22f);
        snap.airCutHz = airCutoffHz(avgDist, scene.airTempC, scene.humidity);
    }

    int writeSlot = 1 - impl_->acActive.load(std::memory_order_relaxed);
    impl_->acSlot[writeSlot] = snap;
    impl_->acActive.store(writeSlot, std::memory_order_release);
}

} // namespace tl
