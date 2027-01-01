// Tideline Engine — procedural audio pillar (phase 2 max-realism upgrade).
// All synthesis is runtime math / physical acoustics / modal grains. No external assets.
// Windows output: WASAPI shared-mode 48 kHz stereo float (PCM16 fallback), silent fallback.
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
#include "audio/acoustics.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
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
    inline void reset() { y = 0.0f; }
    inline float lp(float x, float a) { y += a * (x - y); return y; }
    inline float hp(float x, float a) { y += a * (x - y); return x - y; }
};

// Lightning is scheduled once on the game thread. The audio clock handles
// propagation delay and the much slower decay of low-frequency thunder.
struct ThunderVoice {
    Rng noise;
    OnePole low, high, crack;
    uint32_t delay = 0;
    float gain = 0, pan = 0, onset = 0, tail = 0, snap = 0;
    float rise = 0, decay = 0, crackDecay = 0, bass = 0, cut = 0, air = 0;

    void trigger(float sr, float seconds, float strength, float direction) {
        delay = uint32_t(seconds * sr);
        gain = strength;
        pan = 0.62f * direction;
        low.reset(); high.reset(); crack.reset();
        onset = 0; tail = snap = 1;
        rise = 1.0f - std::exp(-1.0f / (0.015f * sr));
        decay = std::exp(-1.0f / (0.92f * sr));
        crackDecay = std::exp(-1.0f / (0.15f * sr));
        bass = 1.0f - std::exp(-kTwoPi * 104.0f / sr);
        cut = 1.0f - std::exp(-kTwoPi * 29.0f / sr);
        air = 1.0f - std::exp(-kTwoPi * (1350.0f / (1.0f + 0.5f * seconds)) / sr);
    }
    void render(float& left, float& right) {
        if(delay) { --delay; return; }
        onset += (1.0f - onset) * rise;
        float n = noise.nextBipolar();
        float roll = high.hp(low.lp(n, bass), cut);
        float y = gain * onset * (3.6f * tail * roll + 0.92f * snap * crack.lp(n, air));
        left += y * (1.0f - pan);
        right += y * (1.0f + pan);
        snap *= crackDecay;
        tail *= decay;
        if(tail < 0.002f) gain = 0;
    }
};

// Direct mechanical sound. All transcendental work is per event. Each
// resonator advances a sampled damped impulse response with two multiplies.
struct ContactVoice {
    struct Mode {
        float a=0,b=0,x=0,previous=0;
        uint32_t remaining=0;
        void excite(float sr,float hz,float quality,float amplitude) {
            // Taper unresolved modes out before Nyquist. In particular, tiny
            // stone chips can have no audible bulk resonance.
            if(hz<=12 || hz>=0.46f*sr) return;
            amplitude*=saturate01((0.46f-hz/sr)*10)*saturate01((hz-12)/15);
            const float tau=std::min(0.095f,quality/(kPi*hz));
            const float r=std::exp(-1/(sr*tau)), w=kTwoPi*hz/sr;
            a=2*r*std::cos(w);
            b=-r*r;
            x=amplitude*r*std::sin(w);
            remaining=uint32_t(std::ceil(8*sr*tau));
        }
        float sample() {
            if(!remaining) return 0;
            --remaining;
            const float out=x;
            x=a*x+b*previous;
            previous=out;
            return out;
        }
    };
    Mode bed, modes[3];
    Rng noise;
    OnePole grain, path;
    float grainCut=0, pathCut=0, burst=0, burstDecay=0;
    float left=0,right=0,level=0;
    uint64_t delay=0;
    uint32_t remaining=0;
    bool started=false;

    void start(float sr,const ContactSound& c,uint32_t seed) {
        *this=ContactVoice{};
        noise=Rng(seed);
        const float size=clampf(c.sizeM,0.01f,24), wet=saturate01(c.wetness);
        const float screen=saturate01(c.occlusion), pan=clampf(c.pan,-1,1);
        const float speed=clampf(c.soundSpeedMps,250,1700);
        delay=uint64_t(double(sr)*c.distanceM/speed+0.5);
        // Square-root work to pressure, with a soft knee for large collapses.
        level=0.72f*std::sqrt(c.workJ/(c.workJ+6))*(1-0.82f*screen)/std::max(1.f,c.distanceM);
        left=level*std::sqrt(0.5f*(1-pan));
        right=level*std::sqrt(0.5f*(1+pan));
        const float cutoff=18000/(1+0.01f*c.distanceM+3*wet+16*screen*screen);
        pathCut=1-std::exp(-kTwoPi*cutoff/sr);

        // Broadband compression of the underlying soil, followed by either
        // loose grain collisions or an inharmonic solid response.
        bed.excite(sr,clampf(65/(size+0.1f),36,255),2.2f,0.54f);
        float burstTime, highpass;
        if(c.material==ContactMaterial::Timber) {
            // Free-ended circular beam. I/A = radius^2/4. Use the same dry
            // density, nominal pole radius and stiffness loss as CampFrame.
            const float radius=std::min(0.02227f,0.07f*size);
            const float speedE=std::sqrt(12e9f*(1-0.28f*wet)/(520*(1+0.18f*wet)));
            const float scale=radius*speedE/(2*kTwoPi*size*size);
            constexpr float root[]{4.730f,7.853f,10.996f};
            for(int i=0;i<3;++i)
                modes[i].excite(sr,root[i]*root[i]*scale,16-8*wet,0.46f/(1+0.55f*i));
            burst=0.59f;
            burstTime=0.009f;
            highpass=950;
        } else if(c.material==ContactMaterial::Rock) {
            // First transverse half wavelength across the stone. Fractured,
            // non-spherical aggregates have shape-dependent higher modes.
            const float fundamental=0.5f*std::sqrt(26e9f/2650)/size;
            constexpr float ratios[]{1,1.63f,2.34f};
            for(int i=0;i<3;++i)
                modes[i].excite(sr,ratios[i]*fundamental,105-74*wet,0.54f/(1+i));
            burst=0.68f;
            burstTime=0.0028f;
            highpass=2300;
        } else {
            burst=0.62f*(1-0.6f*wet);
            burstTime=clampf(0.024f+0.035f*size,0.025f,0.084f);
            highpass=420;
        }
        grainCut=1-std::exp(-kTwoPi*highpass/sr);
        burstDecay=std::exp(-1/(sr*burstTime));
        remaining=std::max(bed.remaining,uint32_t(std::ceil(8*sr*burstTime)));
        for(const auto& m:modes) remaining=std::max(remaining,m.remaining);
    }

    bool render(float& l,float& r) {
        if(delay) { --delay; return true; }
        started=true;
        float x=bed.sample();
        for(auto& m:modes) x+=m.sample();
        if(burst>0.0001f) {
            x+=burst*grain.hp(noise.nextBipolar(),grainCut);
            burst*=burstDecay;
        }
        const float y=path.lp(x,pathCut)*std::min(1.f,remaining/48.f);
        l+=left*y;
        r+=right*y;
        return --remaining!=0;
    }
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

// Damped sinusoidal resonator for underwater Minnaert bubble voices.
struct MinnaertVoice {
    bool active = false;
    float phase = 0.0f, inc = 0.0f, incAdd = 0.0f;
    float env = 0.0f, decay = 0.0f, amp = 0.0f;
    float panL = 0.707f, panR = 0.707f;

    uint32_t wait = 0;
    int lagL = 0, lagR = 0, head = 0;
    float history[32]{};
    bool measured = false;

    void trigger(float sr, float freq, float tau, float amp_, float pan, float riseHzPerSec,
                 const acoustics::BubbleArrival* path) {
        active = true;
        phase = 0.0f;
        inc = kTwoPi * std::max(freq, 20.0f) / sr;
        incAdd = kTwoPi * riseHzPerSec / (sr * sr);
        env = 1.0f;
        decay = std::exp(-1.0f / (std::max(tau, 0.0005f) * sr));
        amp = amp_;
        float ang = (clampf(pan, -1.0f, 1.0f) + 1.0f) * (kPi * 0.25f);
        panL = path ? path->gainL : std::cos(ang);
        panR = path ? path->gainR : std::sin(ang);
        measured = path!=nullptr;
        const int l = path ? int(path->delayL*sr+0.5f) : 0;
        const int r = path ? int(path->delayR*sr+0.5f) : 0;
        wait = std::min(l,r);
        lagL = std::clamp(l-r,0,31);
        lagR = std::clamp(r-l,0,31);
        head = 0;
        std::memset(history,0,sizeof(history));
    }
    inline void render(float& left, float& right) {
        if (wait) { --wait; return; }
        float s = std::sin(phase) * env * amp;
        phase += inc;
        inc += incAdd;
        if (phase > kTwoPi) phase -= kTwoPi;
        env *= decay;
        if (env < 0.0006f) active = false;
        history[head] = s;
        left += history[(head+32-lagL)&31]*panL;
        right += history[(head+32-lagR)&31]*panR;
        head = (head+1)&31;
    }
};

// Noise-based air foam pop / rain drop burst (no tonal sine in air).
struct NoisePop {
    int emitter = -1;
    bool active = false;
    Rng rng;
    float env = 0.0f, decay = 0.999f, t = 0.0f, attack = 0.0006f, dur = 0.03f;
    float amp = 0.0f, panL = 0.707f, panR = 0.707f;
    Svf filt;

    void trigger(float sr, float fc, float q, float tau, float amp_, float pan, uint32_t seed) {
        active = true;
        rng = Rng(seed | 1u);
        env = 0.0f; t = 0.0f;
        attack = 0.0005f + 0.0004f * rng.nextFloat();
        decay = std::exp(-1.0f / (std::max(tau, 0.0005f) * sr));
        dur = std::max(0.008f, tau * 5.5f);
        amp = amp_;
        filt.reset();
        filt.set(fc, q, sr);
        float ang = (clampf(pan, -1.0f, 1.0f) + 1.0f) * (kPi * 0.25f);
        panL = std::cos(ang);
        panR = std::sin(ang);
    }
    inline void render(float sr, float& outL, float& outR) {
        if (!active) return;
        float dt = 1.0f / sr;
        t += dt;
        if (t > dur) { active = false; return; }
        if (t < attack) env = t / attack; else env *= decay;
        if (env < 0.0007f) { active = false; return; }
        float n = rng.nextBipolar();
        float lp, bp, hp;
        filt.tick(n, lp, bp, hp);
        float s = (bp * 0.95f + hp * 0.35f + lp * 0.10f) * env * amp;
        outL += s * panL;
        outR += s * panR;
    }
};

// Discrete breaking wave / wave-set voice: short attack body sweep + whitewater hiss
// and granular foam crackle. Gives the surf distinct wave sets instead of a static LFO.
struct BreakerVoice {
    int emitter = -1;
    bool active = false;
    Rng rng;
    float t = 0.0f, dur = 1.4f, attack = 0.11f, amp = 0.15f;
    float env = 0.0f, decay = 0.995f, fadeStart = 0.82f;
    float panL = 0.707f, panR = 0.707f;
    float fc0 = 720.0f, fc1 = 240.0f, hissFc = 2800.0f, hissGain = 0.32f;
    Svf bodySvf, hissSvf;
    float grainAmp = 0.0f, grainDecay = 0.995f, grainTimer = 0.0f, grainRate = 140.0f;

    void trigger(float sr, float amp_, float pan_, float dur_, float strength, uint32_t seed) {
        active = true;
        rng = Rng(seed | 1u);
        t = 0.0f;
        dur = clampf(dur_, 0.55f, 2.4f);
        attack = clampf(0.06f + 0.05f / std::max(strength, 0.2f), 0.05f, 0.24f);
        env = 0.0f;
        decay = std::exp(-2.2f / (dur * sr));
        fadeStart = 0.78f;
        amp = amp_;
        fc0 = 520.0f + 380.0f * rng.nextFloat() + 180.0f * strength;
        fc1 = 150.0f + 130.0f * rng.nextFloat();
        hissFc = 1700.0f + 1800.0f * rng.nextFloat() + 400.0f * strength;
        hissGain = 0.22f + 0.26f * rng.nextFloat();
        float ang = (clampf(pan_, -1.0f, 1.0f) + 1.0f) * (kPi * 0.25f);
        panL = std::cos(ang); panR = std::sin(ang);
        bodySvf.reset(); bodySvf.set(fc0, 0.75f, sr);
        hissSvf.reset(); hissSvf.set(hissFc, 0.55f, sr);
        grainAmp = 0.5f;
        grainTimer = 0.0f;
        grainRate = 110.0f + 180.0f * rng.nextFloat();
        grainDecay = std::exp(-1.0f / (0.010f * sr));
    }
    inline void render(float sr, float& outL, float& outR) {
        if (!active) return;
        float dt = 1.0f / sr;
        t += dt;
        if (t >= dur) { active = false; return; }
        float u = t / dur;
        if (t < attack) {
            float a = t / attack;
            env = a * a * (3.0f - 2.0f * a);
        } else {
            env *= decay;
        }
        if ((int)(t * sr) % 32 == 0) {
            bodySvf.set(fc0 * std::pow(fc1 / fc0, u), 0.75f, sr);
            hissSvf.set(hissFc * (1.0f - 0.35f * u), 0.55f, sr);
        }
        grainTimer -= dt;
        if (grainTimer <= 0.0f) {
            float r = rng.nextFloat();
            grainTimer = -std::log(std::max(1e-4f, 1.0f - 0.85f * r)) / std::max(1.0f, grainRate);
            grainAmp = 0.35f + 0.65f * rng.nextFloat();
        }
        grainAmp *= grainDecay;
        float n = rng.nextBipolar();
        float lp, bp, hp;
        bodySvf.tick(n, lp, bp, hp);
        float sBody = bp;
        float n2 = rng.nextBipolar();
        float hlp, hbp, hhp;
        hissSvf.tick(n2, hlp, hbp, hhp);
        float sHiss = (hbp * 0.7f + hhp * 0.4f) * (0.45f + 0.75f * grainAmp);
        float fade = 1.0f - saturate01((u - fadeStart) / (1.0f - fadeStart));
        float sig = (sBody * 0.9f + sHiss * hissGain) * env * amp * fade;
        outL += sig * panL;
        outR += sig * panR;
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
    // rock / stone modal impact (Hertzian contact + inharmonic stone modes)
    float rockAmp = 0.0f, clickAmp = 0.0f, clickEnv = 0.0f, clickDecay = 0.999f;
    Svf clickSvf;
    float modeFreq[3] = { 0, 0, 0 };
    float modeAmp[3] = { 0, 0, 0 };
    float modeEnv[3] = { 0, 0, 0 };
    float modeDecay[3] = { 0.99f, 0.99f, 0.99f };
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

        float rockBody = 0.0f;
        if (rockAmp > 0.0f) {
            // contact click noise
            clickEnv *= clickDecay;
            float cn = rng.nextBipolar();
            float clp, cbp, chp;
            clickSvf.tick(cn, clp, cbp, chp);
            rockBody += chp * clickEnv * clickAmp;
            float msum = 0.0f;
            for (int m = 0; m < 3; ++m) {
                msum += std::sin(kTwoPi * modeFreq[m] * t) * modeAmp[m] * modeEnv[m];
                modeEnv[m] *= modeDecay[m];
            }
            rockBody += msum * rockAmp;
        }

        float sig = (bp * (0.55f + 0.65f * grainAmp) + hp * airMix * grainAmp
                   + llp * lowMix * (0.45f + 0.55f * grainAmp)) * env * amp * strength
                   + rockBody * strength;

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

inline float stereoGain(float left,float right) {
    // Shared gain keeps the interaural level difference of a loud contact.
    // Leave headroom for peaks between samples during hardware resampling.
    constexpr float knee=0.58f, span=0.22f;
    const float peak=std::max(std::abs(left),std::abs(right));
    if (peak<=knee) return 1;
    const float excess=peak-knee;
    return (knee+span*(excess/(excess+span)))/peak;
}

enum StatusCode : int {
    ST_UNINIT = 0,
    ST_IDLE,
    ST_OK_FLOAT,
    ST_OK_PCM16,
    ST_FALLBACK,
    ST_LINUX_STUB,
};

constexpr int kMaxSurfSrc = acoustics::kMaxSurfSrc;
constexpr int kBands = acoustics::kBands;
constexpr int kMaxTaps = acoustics::kMaxTaps;
constexpr int kSurfRingLen = 32768;   // ~0.68 s @48k (covers ~230 m)
constexpr int kReflRingLen = 65536;   // ~1.36 s @48k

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
    std::atomic<float> pRainIntensity{0.0f};

    // ---- one-shot SPSC ring
    struct Event {
        FootstepContact contact;
        float strength = 1.0f;
        float thunderDelay = 0;
        ContactSound impact{};
        enum Kind { Footstep, Thunder, Contact } kind=Footstep;
    };
    void enqueue(const Event& event);
    static constexpr uint32_t kEventCap = 64; // power of two
    Event events[kEventCap];
    std::atomic<uint32_t> evWrite{0};
    std::atomic<uint32_t> evRead{0};
    std::atomic<uint32_t> evDropped{0};

    // ---- smoothed physical state
    Rng rng;           // control/events
    Rng rngRumL, rngRumR;
    Rng rngMidL, rngMidR;
    Rng rngHissL, rngHissR;
    Rng rngWindL, rngWindR;
    Rng rngCamL, rngCamR;
    Rng rngFoamL, rngFoamR;
    Rng rngRainL, rngRainR;
    Rng rngUwL, rngUwR;
    Rng rngBreaker;
    Rng rngPop;
    Rng rngUwBubble, rngLocal;
    Rng srcRng[kMaxSurfSrc];

    float windS = 4.0f, windDirS = 0.0f, windDirC = 1.0f;
    float waveS = 0.25f, flowS = 0.0f, foamS = 0.0f;
    float uwS = 0.0f, depthS = 0.0f;
    float camSx = 0.0f, camSy = 0.0f, camSz = 0.0f;
    float masterS = 0.8f, rainS = 0.0f;

    // smoothing coefficients (per sample)
    float cWind = 0, cPan = 0, cWave = 0, cFlow = 0, cFoam = 0;
    float cUw = 0, cDepth = 0, cCam = 0, cMaster = 0, cRain = 0;

    // control-rate constants
    float cLfo = 0, cWash = 0, cGust = 0, cTurb = 0, cFizz = 0;
    float ctrlDt = 0, ctrlCoeffWet = 0, ctrlCoeffRt = 0, ctrlCoeffSpatial = 0;

    // ---- slow natural modulation state
    float swellPhase = 0.0f;
    float swellAmp = 1.0f;
    float swellLfo = 1.0f, swellLfoTarget = 1.0f, swellLfoTimer = 0.0f;
    float surge = 1.0f, surgeWash = 1.0f;
    float gust = 1.0f, gustTarget = 1.0f, gustTimer = 0.0f;
    float turb = 1.0f, turbTarget = 1.0f, turbTimer = 0.0f;
    float fizzGrain = 0.8f, fizzTarget = 0.8f, fizzTimer = 0.0f;
    float rainGrain = 0.5f, rainTarget = 0.5f, rainTimer = 0.0f;
    float breakerTimer = 0.0f;
    float foamPopTimer = 0.0f;
    float srcMod[kMaxSurfSrc];
    float srcModTarget[kMaxSurfSrc];
    float srcModTimer[kMaxSurfSrc];

    // ---- coefficients / amplitudes (updated every ctrl block)
    uint32_t ctrlCount = 0;
    float aRumble = 0.0117f, aHiss = 0.21f, aHissLp = 0.60f;
    float aFoamHp = 0.288f, aUwRumble = 0.0111f, aCamLp = 0.111f;
    float aUwBubbleLp = 0.12f, aRainHp = 0.12f, aRainLp = 0.55f;

    float ampRumble = 0, ampMid = 0, ampHiss = 0;
    float ampWindLow = 0, ampWindMid = 0, ampWindHigh = 0;
    float ampCam = 0, ampFoam = 0, ampUwRumble = 0, ampRain = 0;
    float windGainL = 1.0f, windGainR = 1.0f;
    float camGainL = 1.0f, camGainR = 1.0f;
    float uwCut = 520.0f;
    float srcAmps[4] = { 0, 0, 0, 0 };

    // ---- persistent filters (layered surf / wind / cam / foam / rain / underwater)
    OnePole rumL1, rumL2, rumR1, rumR2;
    Svf surfMidL, surfMidR;
    OnePole hissL1, hissL2, hissLp, hissR1, hissR2, hissRp;
    Svf windLowL, windLowR, windMidL, windMidR, windHighL, windHighR;
    OnePole camLpL, camLpR;
    OnePole foamL1, foamL2, foamR1, foamR2;
    Svf rainSvfL, rainSvfR;
    Svf uwLp1L, uwLp2L, uwLp1R, uwLp2R;
    OnePole uwRumL1, uwRumL2, uwRumR1, uwRumR2;
    OnePole uwBubbleLpL, uwBubbleLpR;
    // send band split for reflections
    Svf sendSplit[3];

    // ---- generators
    static constexpr int kFoamPops = 16;
    static constexpr int kRainPops = 8;
    static constexpr int kBreakers = 6;
    static constexpr int kUwBubbles = 16;
    static constexpr int kSteps = 8;
    NoisePop foamPops[kFoamPops];
    NoisePop rainPops[kRainPops];
    BreakerVoice breakers[kBreakers];
    MinnaertVoice uwBubbles[kUwBubbles];
    StepVoice steps[kSteps];
    ThunderVoice thunder;
    ContactVoice contacts[8];
    unsigned contactCount=0;
    Rng contactSeeds;

    // ---- spatial surf emitters (decorrelated per-source synthesis + band delay rings)
    Svf sourceBand[kMaxSurfSrc][kBands];
    OnePole srcTransient[kMaxSurfSrc];
    float surfRing[kMaxSurfSrc][kBands][kSurfRingLen];
    int surfRingPos = 0;

    // ---- master state
    float dcXL = 0.0f, dcYL = 0.0f, dcXR = 0.0f, dcYR = 0.0f;

    // ---- spatial acoustic engine state (owned by audio thread)
    // SPSC triple buffer. A producer can publish repeatedly while the audio
    // thread is reading its own slot. Only the middle slot changes ownership
    // at an exchange, and its dirty bit survives any number of updates.
    static constexpr int dirty = 4;
    acoustics::PropSnapshot acSlot[3];
    std::atomic<int> acMiddle{1};
    int acWrite = 0, acRead = 2;
    std::atomic<int> reportedTaps{0}, reportedSurf{0};
    std::atomic<bool> reportedUnderwater{false};
    std::atomic<float> reportedRt[kBands]{}, reportedMeanRt{0.45f};
    acoustics::PropSnapshot acCur;
    acoustics::PropSnapshot acPrev;
    bool acFading = false;
    float acWeight = 1.0f;
    float acFadeInc = 1.0f;
    float spatialMix = 0.0f;
    float dolOffset[kMaxSurfSrc]{}, previousOffset[kMaxSurfSrc]{};
    float previousRatio[kMaxSurfSrc]{}, decorrelation[kMaxSurfSrc]{};
    float srcDopplerRatio[kMaxSurfSrc]{};

    // send + reflection delay rings, per-band
    float reflRing[kBands][kReflRingLen];
    int reflRingPos = 0;
    // 8-line multiband feedback delay network for late diffuse reflections
    static constexpr int kFdnLines = 8;
    float fdnBuf[kBands][kFdnLines][4096];
    int fdnLen[kFdnLines]{};
    int fdnPos[kBands][kFdnLines]{};
    float fdnG[kBands][kFdnLines]{};
    float wetS[kBands]{};
    float rt60S[kBands]{ 0.45f, 0.45f, 0.45f, 0.45f };
    uint32_t acCalls = 0;

    // ---- methods
    void initDsp(uint32_t sampleRate, uint32_t seed);
    void controlUpdate();
    void spawnFootstep(const Event& e);
    void spawnFoamPop(float ampScale, float pan, int emitter=-1);
    void spawnRainDrop(float ampScale);
    void spawnBreaker(float strength, float pan, int emitter=-1, float gain=1);
    void spawnUwBubble(float depth, const acoustics::BubbleArrival* source = nullptr);
    void consumeEvents();
    void loadParams(AudioParams& out) const;
    void renderDSP(float* out, uint32_t frames);
    void fillDeviceBuffer(uint8_t* data, uint32_t frames, bool isFloat);
    void threadMain();
};

void AudioEngine::Impl::initDsp(uint32_t sampleRate, uint32_t seed) {
    sr = sampleRate ? sampleRate : 48000u;
    rng = Rng(seed ^ 0x9E3779B9u);
    rngRumL = Rng(seed ^ 0x51ED270Bu);
    rngRumR = Rng(seed ^ 0x51ED270Cu);
    rngMidL = Rng(seed ^ 0xA341316Cu);
    rngMidR = Rng(seed ^ 0xA341316Du);
    rngHissL = Rng(seed ^ 0x7F4A7C15u);
    rngHissR = Rng(seed ^ 0x7F4A7C16u);
    rngWindL = Rng(seed ^ 0xC8013EA4u);
    rngWindR = Rng(seed ^ 0xAD90777Du);
    rngCamL = Rng(seed ^ 0x3C6EF372u);
    rngCamR = Rng(seed ^ 0x4B7A70E9u);
    rngFoamL = Rng(seed ^ 0x9E3779B1u);
    rngFoamR = Rng(seed ^ 0x9E3779B2u);
    rngRainL = Rng(seed ^ 0x85EBCA6Bu);
    rngRainR = Rng(seed ^ 0xC2B2AE35u);
    rngUwL = Rng(seed ^ 0x27D4EB2Fu);
    rngUwR = Rng(seed ^ 0x165667B1u);
    rngBreaker = Rng(seed ^ 0xD3A2646Cu);
    rngPop = Rng(seed ^ 0xFD7046C5u);
    rngUwBubble = Rng(seed ^ 0xB55A4F09u);
    rngLocal = Rng(seed ^ 0x24A17CB1u);
    contactSeeds = Rng(seed ^ 0x94877C31u);
    for (int i = 0; i < kMaxSurfSrc; ++i)
        srcRng[i] = Rng(seed ^ (0x9E3779B9u * (uint32_t)(i + 1)));

    auto smoothCoeff = [&](float tau) {
        return 1.0f - std::exp(-1.0f / (tau * (float)sr));
    };
    cWind   = smoothCoeff(0.25f);
    cPan    = smoothCoeff(0.20f);
    cWave   = smoothCoeff(0.35f);
    cFlow   = smoothCoeff(0.40f);
    cFoam   = smoothCoeff(0.35f);
    cUw     = smoothCoeff(0.085f); // ~80 ms air<->water crossfade
    cDepth  = smoothCoeff(0.30f);
    cCam    = smoothCoeff(0.15f);
    cMaster = smoothCoeff(0.05f);
    cRain   = smoothCoeff(0.35f);

    ctrlDt = 32.0f / (float)sr;
    cLfo  = 1.0f - std::exp(-ctrlDt / 0.80f);
    cWash = 1.0f - std::exp(-ctrlDt / 0.45f);
    cGust = 1.0f - std::exp(-ctrlDt / 0.35f);
    cTurb = 1.0f - std::exp(-ctrlDt / 0.030f);
    cFizz = 1.0f - std::exp(-ctrlDt / 0.0012f);
    ctrlCoeffWet = 1.0f - std::exp(-ctrlDt / 0.22f);
    ctrlCoeffRt = 1.0f - std::exp(-ctrlDt / 0.30f);
    ctrlCoeffSpatial = 1.0f - std::exp(-ctrlDt / 0.18f);
    acFadeInc = 1.0f / (0.085f * (float)sr);

    auto onePoleA = [&](float fc) {
        return 1.0f - std::exp(-kTwoPi * fc / (float)sr);
    };
    aRumble   = onePoleA(90.0f);
    aHiss     = onePoleA(1800.0f);
    aHissLp   = onePoleA(7000.0f);
    aFoamHp   = onePoleA(2600.0f);
    aUwRumble = onePoleA(85.0f);
    aCamLp    = onePoleA(900.0f);
    aUwBubbleLp = onePoleA(950.0f);
    aRainHp   = onePoleA(1400.0f);
    aRainLp   = onePoleA(7500.0f);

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
    rainSvfL.set(2600.0f, 0.55f, (float)sr);
    rainSvfR.set(2600.0f, 0.55f, (float)sr);

    for (int i = 0; i < kMaxSurfSrc; ++i) {
        for (int j = 0; j < kBands; ++j) {
            sourceBand[i][j].reset();
            sourceBand[i][j].set(acoustics::kBandCenterHz[j], j==0 ? 0.707f : 0.85f, (float)sr);
        }
        srcMod[i] = srcModTarget[i] = 1.0f;
        srcModTimer[i] = (float)sr * (0.3f + 0.7f * (float)(i + 1) / (float)kMaxSurfSrc);
        dolOffset[i] = 0.0f;
        srcDopplerRatio[i] = 1.0f;
    }
    std::memset(surfRing, 0, sizeof(surfRing));
    surfRingPos = 0;

    // Acoustic engine initialisation: prime FDN line lengths & clear delay buffers.
    {
        static const float fdnMs[8] = { 23.7f, 29.3f, 34.1f, 37.9f, 41.3f, 47.9f, 53.3f, 61.7f };
        for (int i = 0; i < kFdnLines; ++i) {
            int len = (int)(fdnMs[i] * 0.001f * (float)sr);
            fdnLen[i] = len < 16 ? 16 : (len > 4095 ? 4095 : len);
        }
        for (int b = 0; b < kBands; ++b) {
            for (int i = 0; i < kFdnLines; ++i) {
                fdnPos[b][i] = 0;
                fdnG[b][i] = 0.80f;
            }
            wetS[b] = 0.0f;
            rt60S[b] = 0.45f;
        }
        std::memset(reflRing, 0, sizeof(reflRing));
        std::memset(fdnBuf, 0, sizeof(fdnBuf));
        reflRingPos = 0;
        for (int j = 0; j < 3; ++j) {
            sendSplit[j].reset();
            float fc = (j == 0) ? 450.0f : (j == 1 ? 1300.0f : 3800.0f);
            sendSplit[j].set(fc, 0.707f, (float)sr);
        }
        acMiddle.store(1,std::memory_order_relaxed);
        acWrite = 0;
        acRead = 2;
        for (auto& band : reportedRt) band.store(0.45f,std::memory_order_relaxed);
        acCur = acoustics::PropSnapshot{};
        acPrev = acoustics::PropSnapshot{};
        acFading = false;
        acWeight = 1.0f;
        spatialMix = 0.0f;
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
    rainGrain = rainTarget = 0.5f;
    rainTimer = (float)sr * 0.004f;
    breakerTimer = (float)sr * 0.8f;
    foamPopTimer = (float)sr * 0.02f;

    // reset filter states
    rumL1.reset(); rumL2.reset(); rumR1.reset(); rumR2.reset();
    surfMidL.reset(); surfMidR.reset();
    hissL1.reset(); hissL2.reset(); hissLp.reset();
    hissR1.reset(); hissR2.reset(); hissRp.reset();
    windLowL.reset(); windLowR.reset(); windMidL.reset(); windMidR.reset();
    windHighL.reset(); windHighR.reset();
    camLpL.reset(); camLpR.reset();
    foamL1.reset(); foamL2.reset(); foamR1.reset(); foamR2.reset();
    rainSvfL.reset(); rainSvfR.reset();
    uwLp1L.reset(); uwLp2L.reset(); uwLp1R.reset(); uwLp2R.reset();
    uwRumL1.reset(); uwRumL2.reset(); uwRumR1.reset(); uwRumR2.reset();
    uwBubbleLpL.reset(); uwBubbleLpR.reset();
    dcXL = dcYL = dcXR = dcYR = 0.0f;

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
    out.rainIntensity   = pRainIntensity.load(std::memory_order_relaxed);
}

void AudioEngine::Impl::spawnFoamPop(float ampScale, float pan, int emitter) {
    for (auto& p : foamPops) {
        if (p.active) continue;
        float fc = 1300.0f + 3300.0f * rngPop.nextFloat();
        float q = 2.2f + 2.4f * rngPop.nextFloat();
        float tau = 0.006f + 0.014f * rngPop.nextFloat();
        float amp = (0.05f + 0.09f * rngPop.nextFloat()) * ampScale;
        float pn = clampf(pan + 0.35f * rngPop.nextBipolar(), -1.0f, 1.0f);
        p.emitter = emitter;
        p.trigger((float)sr, fc, q, tau, amp, pn, rngPop.nextU32());
        return;
    }
}

void AudioEngine::Impl::spawnRainDrop(float ampScale) {
    for (auto& p : rainPops) {
        if (p.active) continue;
        float fc = 2200.0f + 4200.0f * rngPop.nextFloat();
        float q = 1.8f + 1.8f * rngPop.nextFloat();
        float tau = 0.0025f + 0.006f * rngPop.nextFloat();
        float amp = (0.035f + 0.05f * rngPop.nextFloat()) * ampScale;
        float pn = rngPop.nextBipolar() * 0.9f;
        p.trigger((float)sr, fc, q, tau, amp, pn, rngPop.nextU32());
        return;
    }
}

void AudioEngine::Impl::spawnBreaker(float strength, float pan, int emitter, float gain) {
    if (gain<=0) return;
    for (auto& b : breakers) {
        if (b.active) continue;
        float st = clampf(strength, 0.1f, 2.0f);
        float dur = 0.55f + 0.55f * st + 0.35f * rngBreaker.nextFloat();
        float amp = (0.055f + 0.055f * st) * (0.75f + 0.35f * rngBreaker.nextFloat());
        float pn = clampf(pan + 0.45f * rngBreaker.nextBipolar(), -1.0f, 1.0f);
        b.emitter = emitter;
        b.trigger((float)sr, gain*amp, pn, dur, st, rngBreaker.nextU32());
        // a burst of air-foam pops accompanies the breaking crest
        int np = 1 + (int)(rngBreaker.nextFloat() * 2.0f * saturate01(st));
        for (int i = 0; i < np; ++i) spawnFoamPop(gain*(0.7f + 0.8f * st), pn, emitter);
        return;
    }
}

void AudioEngine::Impl::spawnUwBubble(float depth, const acoustics::BubbleArrival* source) {
    // Sample bubble radius from the dN/da ~ a^-3.5 size distribution.
    float u = rngUwBubble.nextFloat();
    float radius;
    if (source) {
        radius = source->radiusM*(0.85f+0.30f*u);
        depth = source->depthM;
    } else {
        float aMin = 5.0e-4f, aMax = 5.0e-3f;
        float cMin = std::pow(aMin, -2.5f);
        float cMax = std::pow(aMax, -2.5f);
        float val = cMin - u * (cMin - cMax);
        radius = clampf(std::pow(std::max(val, 1.0f), -0.4f),aMin,aMax);
    }
    float f0 = acoustics::minnaertFreq(radius, depth);
    if (f0>0.45f*sr) return; // unresolved resonances must not alias into the audible band
    float tau = acoustics::minnaertDecayTau(radius, depth);
    float sizeScale = std::sqrt(radius / 1.0e-3f);
    float amp = (0.030f + 0.035f * rngUwBubble.nextFloat()) *
                (0.55f + 0.75f * sizeScale) * (0.55f + 0.45f * saturate01(foamS));
    float pan = rngUwBubble.nextBipolar() * 0.8f;
    if (!source) pan += acCur.eventActivity * (acCur.eventPan - pan);
    float rise = f0 * (0.010f + 0.020f * rngUwBubble.nextFloat());
    for (auto& b : uwBubbles) {
        if (b.active) continue;
        b.trigger((float)sr, f0, tau, amp, pan, rise, source);
        return;
    }
}

void AudioEngine::Impl::controlUpdate() {
    const float srd = (float)sr;

    // ---- acoustic snapshot intake + smooth propagation parameter targets
    {
        // Finish the current blend before taking the newest available scene.
        // Keep the old fractional delay and drift alive for the entire fade.
        if (!acFading && (acMiddle.load(std::memory_order_acquire)&dirty)) {
            acRead = acMiddle.exchange(acRead,std::memory_order_acq_rel)&~dirty;
            acPrev = acCur;
            acCur = acSlot[acRead];
            acWeight = 0;
            acFading = true;
            for (int s=0; s<kMaxSurfSrc; ++s) {
                previousOffset[s] = dolOffset[s];
                previousRatio[s] = srcDopplerRatio[s];
                // Equal-power for decorrelated delay taps. Coincident taps
                // share a waveform and require unit-sum gains instead.
                const auto& oldSrc = acPrev.surf[s];
                const auto& newSrc = acCur.surf[s];
                const float drift = 2*dolOffset[s];
                const float delta = oldSrc.delayL+oldSrc.delayR-newSrc.delayL-newSrc.delayR;
                decorrelation[s] = saturate01(std::abs(delta*srd+drift)/(0.008f*srd));
                dolOffset[s] = 0;
            }
        }
        float wC = acFading ? acWeight : 1.0f;
        float wP = acFading ? (1.0f - acWeight) : 0.0f;
        for (int b = 0; b < kBands; ++b) {
            float tw = wC * acCur.wetGainBands[b] + wP * acPrev.wetGainBands[b];
            wetS[b] += ctrlCoeffWet * (tw - wetS[b]);
            float tr = wC * acCur.rt60Bands[b] + wP * acPrev.rt60Bands[b];
            rt60S[b] += ctrlCoeffRt * (clampf(tr, 0.15f, 3.0f) - rt60S[b]);
            for (int i = 0; i < kFdnLines; ++i) {
                float lenSec = (float)fdnLen[i] / srd;
                float g = std::exp(-6.907755f * lenSec / std::max(rt60S[b], 0.12f));
                fdnG[b][i] = clampf(g, 0.0f, 0.992f);
            }
        }
        bool spatialTarget = (acCur.surfCount > 0) ||
                             (acFading && acPrev.surfCount > 0);
        spatialMix += ctrlCoeffSpatial * ((spatialTarget ? 1.0f : 0.0f) - spatialMix);
        if (spatialMix < 0.0f) spatialMix = 0.0f;
        if (spatialMix > 1.0f) spatialMix = 1.0f;
        // Doppler ratios from listener velocity vs each current source direction.
        for (int s = 0; s < kMaxSurfSrc; ++s) {
            if (s < acCur.surfCount) {
                const auto& ps = acCur.surf[s];
                float closing = camSx * ps.dirRight + camSy * ps.dirUp + camSz * ps.dirFwd;
                srcDopplerRatio[s] = acoustics::dopplerFrequencyRatio(closing, acCur.speedOfSound);
            } else {
                srcDopplerRatio[s] = 1.0f;
            }
        }
    }

    const float waveE = clampf(waveS, 0.0f, 3.0f);
    const float flow = clampf(flowS, 0.0f, 8.0f);
    const float foam = clampf(foamS, 0.0f, 2.5f);
    const float wind = clampf(windS, 0.0f, 45.0f);
    const float depth = clampf(depthS, 0.0f, 80.0f);
    const float uw = clampf(uwS, 0.0f, 1.0f);
    const float rain = saturate01(rainS);
    const float camSpeed = std::sqrt(camSx * camSx + camSy * camSy + camSz * camSz);

    // --- swell / surge envelope (irregular wave sets)
    float swellRate = 0.085f + 0.035f * std::min(waveE, 2.0f);
    swellPhase += swellRate * ctrlDt;
    bool newWave = false;
    if (swellPhase >= 1.0f) {
        swellPhase -= 1.0f;
        swellAmp = 0.75f + 0.5f * rng.nextFloat();
        newWave = true;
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

    // --- discrete breakers (wave-set crests + secondary breaking)
    // Let active nearby swash pull transients toward the audible breaker.
    // With no tile coverage these reduce to the original open-ocean generators.
    const float blend = acFading ? acWeight : 1.0f;
    const float offshore = blend*acCur.offshoreMix+(1-blend)*acPrev.offshoreMix;
    const float activity = blend*acCur.eventActivity+(1-blend)*acPrev.eventActivity;
    auto eventPan = [&](float pan) {
        return pan*(1-activity) + blend*acCur.eventActivity*acCur.eventPan
                               + (1-blend)*acPrev.eventActivity*acPrev.eventPan;
    };
    float windPan = clampf(windDirS, -1.0f, 1.0f);
    if (newWave && waveE > 0.08f) {
        float bs = 0.55f + 0.85f * std::min(waveE, 1.8f) + 0.25f * swellAmp;
        spawnBreaker(bs, eventPan(clampf(windPan * 0.5f + 0.35f * rng.nextBipolar(), -0.9f, 0.9f)), -1, std::sqrt(offshore));
    }
    breakerTimer -= 32.0f;
    if (breakerTimer <= 0.0f) {
        float rate = 0.045f + 0.4f*activity + 0.18f * std::min(waveE, 2.0f) + 0.035f * std::min(flow, 4.0f);
        breakerTimer = srd / std::max(0.02f, rate) * (0.55f + 0.9f * rng.nextFloat());
        if (waveE > 0.10f) {
            float bs = 0.35f + 0.55f * std::min(waveE, 1.8f) + 0.15f * rng.nextFloat();
            spawnBreaker(bs, eventPan(clampf(windPan * 0.4f + 0.6f * rng.nextBipolar(), -0.9f, 0.9f)), -1, std::sqrt(offshore));
        }
    }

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

    // --- foam fizz granularity / foam pop Poisson events
    fizzTimer -= 32.0f;
    if (fizzTimer <= 0.0f) {
        fizzTimer = srd * (0.0015f + 0.0040f * rng.nextFloat());
        fizzTarget = 0.25f + 0.75f * rng.nextFloat();
    }
    fizzGrain += cFizz * (fizzTarget - fizzGrain);
    foamPopTimer -= 32.0f*offshore;
    if (foamPopTimer <= 0.0f && offshore>0) {
        float popRate = 1.5f + 12.0f*activity + 14.0f * std::min(foam, 1.5f) + 3.0f * std::min(waveE, 2.0f) + 2.0f * std::min(flow, 4.0f);
        foamPopTimer = srd / std::max(0.3f, popRate) * (0.55f + 0.9f * rng.nextFloat());
        if (foam > 0.015f || waveE > 0.25f || activity > 0.15f) {
            spawnFoamPop(0.55f + 0.8f * std::min(foam + 0.25f * waveE, 1.6f), eventPan(rng.nextBipolar() * 0.85f));
        }
    }

    // --- rain grain + droplet events
    rainTimer -= 32.0f;
    if (rainTimer <= 0.0f) {
        rainTimer = srd * (0.002f + 0.004f * rng.nextFloat());
        rainTarget = 0.35f + 0.65f * rng.nextFloat();
    }
    rainGrain += cRain * (rainTarget - rainGrain);
    if (rain > 0.05f && rng.nextFloat() < rain * 35.0f * ctrlDt) {
        spawnRainDrop(0.5f + 0.7f * rain);
    }

    // --- per-source decorrelated modulators for spatial surf emitters
    for (int i = 0; i < kMaxSurfSrc; ++i) {
        srcModTimer[i] -= 32.0f;
        if (srcModTimer[i] <= 0.0f) {
            srcModTimer[i] = srd * (0.4f + 1.1f * rng.nextFloat());
            srcModTarget[i] = 0.72f + 0.56f * rng.nextFloat();
        }
        srcMod[i] += cGust * (srcModTarget[i] - srcMod[i]);
    }

    // Measured pops and breakers enter the same delay lines as the local
    // surf bed. Smooth the two sets of event rates across listener updates.
    auto emit = [&](const acoustics::PropSnapshot& scene, float weight) {
        if (weight<=0) return;
        for (int i=0; i<scene.surfCount; ++i) {
            const auto& source = scene.surf[i];
            if (source.eventGain<=0) continue;
            if (rngLocal.nextFloat()<source.popRateHz*ctrlDt*weight)
                spawnFoamPop(1,0,i);
            if (rngLocal.nextFloat()<source.breakerRateHz*ctrlDt*weight)
                spawnBreaker(source.breakerStrength,0,i);
        }
        if (uw<=0.02f || !scene.plumeCount) return;
        const auto* p = scene.plumes;
        const float draw = rngLocal.nextFloat()/(uw*ctrlDt*weight);
        if (draw>=p[scene.plumeCount-1].cumulativeHz) return;
        while (draw>=p->cumulativeHz) ++p;
        spawnUwBubble(depth,p);
    };
    emit(acCur,blend);
    if (acFading) emit(acPrev,1-blend);
    if (uw>0.02f && offshore>0) {
        float rate = offshore*uw*(1.2f + 5.0f*activity + 0.30f*std::min(depth,20.0f) +
                                 3.0f*std::min(foam,2.0f) + 0.5f*std::min(flow,4.0f));
        if (rngUwBubble.nextFloat()<rate*ctrlDt) spawnUwBubble(depth);
    }

    // --- filter coefficient updates
    float midFc = clampf(260.0f + 70.0f * waveE + 70.0f * flow, 180.0f, 900.0f);
    surfMidL.set(midFc, 0.80f, srd);
    surfMidR.set(midFc, 0.80f, srd);

    // relative wind includes camera motion (adds Doppler-ish spectral shift)
    float relRight = windS * windDirS - camSx;
    float relFwd = windS * windDirC - camSz;
    float relUp = -camSy;
    float windTone = std::sqrt(relRight * relRight + relFwd * relFwd + relUp * relUp);
    float windLowFc  = clampf(110.0f + 8.0f * windTone, 100.0f, 380.0f);
    float windMidFc  = clampf(200.0f + 26.0f * windTone, 160.0f, 1500.0f);
    float windHighFc = clampf(600.0f + 55.0f * windTone, 550.0f, 3200.0f);
    windLowL.set(windLowFc, 0.70f, srd);
    windLowR.set(windLowFc, 0.70f, srd);
    windMidL.set(windMidFc, 0.90f, srd);
    windMidR.set(windMidFc, 0.90f, srd);
    windHighL.set(windHighFc, 2.20f, srd);
    windHighR.set(windHighFc, 2.20f, srd);

    // underwater muffle: depth + bubble concentration
    uwCut = clampf(600.0f * std::exp(-0.11f * depth) / (1.0f + 0.75f * std::min(foam, 1.5f)), 120.0f, 620.0f);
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

    // At fixed Q the bandwidth rises with centre frequency, so a wider
    // band needs less white-noise drive. Airborne foam brightens the wash.
    srcAmps[0] = 2.05f * surfBase * surfMod;
    srcAmps[1] = 0.98f * surfBase * surfMod;
    srcAmps[2] = 0.42f * surfBase * washMod + foam * 0.06f;
    srcAmps[3] = 0.14f * surfBase * washMod + foam * 0.08f;

    // physically parameterised wind noise amplitude: U_rel^1.5, gusts + turbulence
    float wn = std::min(windTone / 20.0f, 2.0f);
    float windAmp = std::min(2.4f * std::pow(wn, 1.5f), 2.2f) * gust * turb;
    ampWindLow  = windAmp * 0.55f;
    ampWindMid  = windAmp * 0.68f;
    ampWindHigh = windAmp * 0.32f * (0.35f + 0.65f * std::min(windTone / 15.0f, 1.5f));

    ampCam = std::min(0.010f * camSpeed + 0.0015f * camSpeed * camSpeed, 0.6f);
    ampFoam = std::min(foam + 0.22f * waveE, 2.0f) * 0.14f * (0.45f + 0.55f * fizzGrain);
    ampUwRumble = (0.95f + 0.5f * std::min(surfBase, 2.0f)) * (0.7f + 0.3f * surge);
    ampRain = rain * (0.055f + 0.06f * rainGrain);

    // --- spatial panning (relative wind direction + lateral camera motion)
    float relMag = std::max(windTone, 0.25f);
    float panRel = clampf(relRight / relMag, -1.0f, 1.0f) * 0.85f;
    float camPan = clampf(camSx / 8.0f, -0.5f, 0.5f);
    float pan = clampf(panRel + camPan, -1.0f, 1.0f);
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
    // subtle deterministic grain-size / compaction variation per strike
    float jitterD = 0.90f + 0.20f * rng.nextFloat();
    float d50    = clampf(c.grainDiameterM * jitterD, 40e-6f, 0.05f);
    const float rhoG   = clampf(c.grainDensityKgM3, 900.0f, 8000.0f);
    const float moist  = saturate01(c.moisture);
    const float hWater = std::max(0.0f, c.waterDepthM);
    const float compact = saturate01(c.compaction + (rng.nextFloat() - 0.5f) * 0.08f);
    const float rock = saturate01(c.rockiness);
    const float dRef   = 0.00035f;   // reference medium-sand median diameter
    const float Ekin   = 0.5f * mEff * vImp * vImp;   // impact kinetic energy [J]
    const float Eref   = 0.5f * 1.1f * 0.75f * 0.75f; // ~0.31 J reference footstep

    // --- granular-contact acoustics ---
    float saturationDamp = std::pow(moist, 1.15f);
    float fGran0 = 0.95f * (vImp / dRef) * (dRef / d50) * (1.0f - 0.78f * saturationDamp);
    fGran0 = clampf(fGran0 + 130.0f, 140.0f, 5200.0f);
    float fGran1 = clampf(fGran0 * (0.78f - 0.22f * moist), 120.0f, 4200.0f);
    float grainRate = clampf(0.48f * (vImp / 0.75f) * (dRef / d50) * (1.0f - 0.62f * moist) * (1.0f - 0.25f * compact) * 860.0f, 45.0f, 3200.0f);
    float grainTau  = clampf(0.0010f + 0.0085f * moist * moist + 0.0010f * (d50 / dRef - 0.5f), 0.0004f, 0.030f);
    float lowFc     = clampf(72.0f + 38.0f * (1.0f - moist) + 20.0f * (vImp / 0.75f) + 14.0f * (dRef / d50 - 0.7f), 55.0f, 190.0f);

    float grDur = clampf(0.055f + 0.085f * moist + 0.035f * (1.0f - vImp / 1.2f), 0.045f, 0.22f);
    float grDecayTau = clampf(0.026f + 0.050f * moist, 0.018f, 0.11f);

    float ampScale = std::sqrt(std::max(Ekin / Eref, 0.02f));
    float sandMix = 1.0f - 0.72f * rock;
    float ampGran = 0.26f * ampScale * (1.0f - 0.42f * moist) * (1.0f - 0.22f * compact)
                  * std::pow(dRef / d50, 0.12f) / (1.0f + 5.0f * hWater) * sandMix;
    float ampLow  = 0.17f * ampScale * (0.72f + 0.28f * moist) * (1.0f - 0.15f * compact) / (1.0f + 2.0f * hWater)
                  * (1.0f - 0.45f * rock);

    // --- free-water layer / splash acoustics (mass displacement + Froude scaling) ---
    float waterMass = 1000.0f * area * std::min(hWater, 0.45f);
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
    v->amp = std::max(ampGran, 0.02f * sandMix + 0.002f);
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
    v->splashAmp = splashAmp * (1.0f - 0.5f * rock);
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
    if (v->amp > 1e-4f) v->lowMix *= (ampLow / v->amp) * 2.2f;

    // --- rock / stone modal impact component
    if (rock > 0.04f) {
        float stoneAmp = 0.30f * ampScale * rock;
        float f1 = clampf(420.0f + 260.0f * (vImp / 0.75f) + 220.0f * (1.0f - moist) + 120.0f * (d50 / dRef), 360.0f, 2400.0f);
        static const float ratios[3] = { 1.0f, 1.73f, 2.61f };
        static const float gains[3] = { 0.52f, 0.27f, 0.14f };
        static const float taus[3] = { 0.030f, 0.018f, 0.011f };
        for (int m = 0; m < 3; ++m) {
            v->modeFreq[m] = f1 * ratios[m] * (0.97f + 0.06f * v->rng.nextFloat());
            v->modeAmp[m] = stoneAmp * gains[m];
            v->modeEnv[m] = 1.0f;
            v->modeDecay[m] = std::exp(-1.0f / (taus[m] * (0.8f + 0.5f * v->rng.nextFloat()) * (float)sr));
        }
        v->rockAmp = 1.0f;
        v->clickAmp = 0.22f * ampScale * rock;
        v->clickEnv = 1.0f;
        v->clickDecay = std::exp(-1.0f / (0.0030f * (float)sr));
        v->clickSvf.reset();
        v->clickSvf.set(3200.0f, 0.7f, (float)sr);
        v->dur = std::max(v->dur, 0.14f);
    }
}

void AudioEngine::Impl::consumeEvents() {
    uint32_t r = evRead.load(std::memory_order_relaxed);
    uint32_t w = evWrite.load(std::memory_order_acquire);
    while (r != w) {
        const Event& e = events[r & (kEventCap - 1u)];
        if(e.kind==Event::Thunder) thunder.trigger(float(sr), e.thunderDelay, e.strength, e.contact.pan);
        else if(e.kind==Event::Contact) {
            ContactVoice next;
            next.start(float(sr),e.impact,contactSeeds.nextU32());
            if(contactCount<std::size(contacts)) contacts[contactCount++]=next;
            else {
                // Keep the strongest pending contacts in a burst. Never
                // truncate an audible tail to admit a new voice.
                ContactVoice* slot=nullptr;
                for(auto& v:contacts)
                    if(!v.started && v.level<(slot?slot->level:next.level)) slot=&v;
                if(slot) *slot=next;
            }
        } else spawnFootstep(e);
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
    const float aUB = aUwBubbleLp, aRH = aRainHp, aRL = aRainLp;
    const float fsr = (float)sr;
    const float dcR = 0.9985f;
    const float maxRingSec = (float)(kSurfRingLen - 2) / fsr;
    const float maxReflSec = (float)(kReflRingLen - 2) / fsr;

    for (uint32_t i = 0; i < frames; ++i) {
        // ---- parameter smoothing (per sample)
        float wDir = clampf(t.windDirRel, -kPi, kPi);
        windS   += cWind   * (clampf(t.windSpeed, 0.0f, 45.0f) - windS);
        windDirS += cPan   * (std::sin(wDir) - windDirS);
        windDirC += cPan   * (std::cos(wDir) - windDirC);
        waveS   += cWave   * (clampf(t.waveEnergy, 0.0f, 3.0f) - waveS);
        flowS   += cFlow   * (clampf(t.shoreFlow, 0.0f, 8.0f) - flowS);
        foamS   += cFoam   * (clampf(t.foam, 0.0f, 2.5f) - foamS);
        uwS     += cUw     * (clampf(t.underwater, 0.0f, 1.0f) - uwS);
        depthS  += cDepth  * (clampf(t.underwaterDepth, 0.0f, 80.0f) - depthS);
        camSx   += cCam    * (clampf(t.camVelX, -30.0f, 30.0f) - camSx);
        camSy   += cCam    * (clampf(t.camVelY, -30.0f, 30.0f) - camSy);
        camSz   += cCam    * (clampf(t.camVelZ, -30.0f, 30.0f) - camSz);
        masterRef += cMaster * (clampf(t.masterVolume, 0.0f, 1.5f) - masterRef);
        rainS   += cRain   * (clampf(t.rainIntensity, 0.0f, 1.0f) - rainS);

        if ((ctrlCount++ & 31u) == 0u) controlUpdate();

        if (acFading) {
            acWeight += acFadeInc;
            if (acWeight >= 1.0f) { acWeight = 1.0f; acFading = false; }
        }
        const float wCur = acFading ? acWeight : 1.0f;
        const float wPrev = acFading ? (1.0f - acWeight) : 0.0f;

        const float fadeBoost = acFading ? 1/std::sqrt(wCur*wCur+wPrev*wPrev)-1 : 0;

        // ---- layered ambient surf beds (separate decorrelated noise buses)
        float nRumL = rngRumL.nextBipolar();
        float nRumR = rngRumR.nextBipolar();
        float common = 0.5f * (nRumL + nRumR);
        float rumInL = 0.72f * common + 0.28f * nRumL;
        float rumInR = 0.72f * common + 0.28f * nRumR;
        float rumL = rumL2.lp(rumL1.lp(rumInL, aR), aR);
        float rumR = rumR2.lp(rumR1.lp(rumInR, aR), aR);

        float nMidL = rngMidL.nextBipolar();
        float nMidR = rngMidR.nextBipolar();
        float smLp, smBpL, smHp, smLpR, smBpR, smHpR;
        surfMidL.tick(nMidL, smLp, smBpL, smHp);
        surfMidR.tick(nMidR, smLpR, smBpR, smHpR);

        float nHissL = rngHissL.nextBipolar();
        float nHissR = rngHissR.nextBipolar();
        float hL = hissLp.lp(hissL2.hp(hissL1.hp(nHissL, aH), aH), aHL);
        float hR = hissRp.lp(hissR2.hp(hissR1.hp(nHissR, aH), aH), aHL);

        float ambSurfL = rumL * ampRumble + smBpL * ampMid + hL * ampHiss;
        float ambSurfR = rumR * ampRumble + smBpR * ampMid + hR * ampHiss;

        // ---- discrete breaker voices
        float breakerL = 0.0f, breakerR = 0.0f;
        float localEvents[kMaxSurfSrc]{};
        auto emitLocal = [&](auto& voice) {
            float left = 0, right = 0;
            voice.render(fsr,left,right);
            localEvents[voice.emitter] += 0.70710678f*(left+right);
        };
        for (auto& b : breakers) {
            if (!b.active) continue;
            if (b.emitter>=0) emitLocal(b);
            else b.render(fsr,breakerL,breakerR);
        }
        for (auto& p : foamPops)
            if (p.active && p.emitter>=0) emitLocal(p);
        ambSurfL += breakerL;
        ambSurfR += breakerR;

        // ---- spatial shoreline surf emitters (decorrelated per-source synthesis)
        float spatialL = 0.0f, spatialR = 0.0f;
        int maxSurf = acCur.surfCount;
        if (acFading && acPrev.surfCount > maxSurf) maxSurf = acPrev.surfCount;
        if (maxSurf > kMaxSurfSrc) maxSurf = kMaxSurfSrc;
        bool doSpatial = (spatialMix > 0.0004f) || (acFading && maxSurf > 0);
        if (doSpatial && maxSurf > 0) {
            for (int ss = 0; ss < maxSurf; ++ss) {
                // Independent excitations remove coherent crossover notches.
                // The low band includes the swell rumble. Bound the top band
                // instead of feeding unfiltered energy up to Nyquist.
                for(int b=0;b<kBands;++b) {
                    float lo,mid,hi;
                    sourceBand[ss][b].tick(srcRng[ss].nextBipolar(),lo,mid,hi);
                    surfRing[ss][b][surfRingPos]=(b==0 ? lo : mid)*srcAmps[b]*srcMod[ss];
                }
                float body = srcTransient[ss].lp(localEvents[ss],aH);
                if (std::abs(body)<1e-20f) srcTransient[ss].reset();
                surfRing[ss][1][surfRingPos]+=body;
                surfRing[ss][3][surfRingPos]+=localEvents[ss]-body;
            }

            for (int ss = maxSurf; ss < kMaxSurfSrc; ++ss)
                for (int b = 0; b < kBands; ++b)
                    surfRing[ss][b][surfRingPos] = 0.0f;
            for (int si = 0; si < 2; ++si) {
                if (si == 1 && !acFading) break;
                const acoustics::PropSnapshot& sn = (si == 0) ? acCur : acPrev;
                float wgt = (si == 0) ? wCur : wPrev;
                if (wgt <= 0.0f) continue;
                int ns = std::min(sn.surfCount, maxSurf);
                for (int s = 0; s < ns; ++s) {
                    const acoustics::PropSurf& ps = sn.surf[s];
                    const float drift = si==0 ? dolOffset[s] : previousOffset[s];
                    const float mix = wgt*(1+decorrelation[s]*fadeBoost);
                    float dl = clampf(ps.delayL, 0.0f, maxRingSec) * fsr + drift;
                    float dr = clampf(ps.delayR, 0.0f, maxRingSec) * fsr + drift;
                    dl = clampf(dl, 1.0f, (float)(kSurfRingLen - 2));
                    dr = clampf(dr, 1.0f, (float)(kSurfRingLen - 2));
                    int il = (int)dl; float fl = dl - (float)il;
                    int ir = (int)dr; float fr = dr - (float)ir;
                    int p0l = surfRingPos - il; if (p0l < 0) p0l += kSurfRingLen;
                    int p1l = p0l - 1; if (p1l < 0) p1l += kSurfRingLen;
                    int p0r = surfRingPos - ir; if (p0r < 0) p0r += kSurfRingLen;
                    int p1r = p0r - 1; if (p1r < 0) p1r += kSurfRingLen;
                    for (int b = 0; b < kBands; ++b) {
                        float vl = surfRing[s][b][p0l] * (1.0f - fl) + surfRing[s][b][p1l] * fl;
                        float vr = surfRing[s][b][p0r] * (1.0f - fr) + surfRing[s][b][p1r] * fr;
                        spatialL += vl * ps.gain[0][b] * mix;
                        spatialR += vr * ps.gain[1][b] * mix;
                    }
                }
            }
        } else {
            // keep the delay rings clean/zero when no spatial scene is active
            for (int ss = 0; ss < kMaxSurfSrc; ++ss)
                for (int b = 0; b < kBands; ++b)
                    surfRing[ss][b][surfRingPos] = 0.0f;
        }
        // Doppler delay drift integration (per source, clamped to +/-20 ms)
        for (int s = 0; s < maxSurf; ++s) {
            dolOffset[s] = clampf(dolOffset[s] - (srcDopplerRatio[s] - 1.0f),
                                  -fsr * 0.02f, fsr * 0.02f);
            if (acFading)
                previousOffset[s] = clampf(previousOffset[s]-(previousRatio[s]-1),-fsr*0.02f,fsr*0.02f);
        }
        surfRingPos++; if (surfRingPos >= kSurfRingLen) surfRingPos = 0;

        float surfL = ambSurfL * (1.0f - 0.80f * spatialMix) + spatialL * spatialMix;
        float surfR = ambSurfR * (1.0f - 0.80f * spatialMix) + spatialR * spatialMix;

        // ---- wind: low whoosh + mid body + high whistle (relative wind / cam motion)
        float nWindL = rngWindL.nextBipolar();
        float nWindR = rngWindR.nextBipolar();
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
        float nCamL = rngCamL.nextBipolar();
        float nCamR = rngCamR.nextBipolar();
        float camL = camLpL.lp(nCamL, aCL) * ampCam * camGainL;
        float camR = camLpR.lp(nCamR, aCL) * ampCam * camGainR;

        // ---- optional rain (drop-size hiss + sparse noise droplets)
        float rainL = 0.0f, rainR = 0.0f;
        if (rainS > 0.003f) {
            float nrL = rngRainL.nextBipolar(), nrR = rngRainR.nextBipolar();
            float rl, rb, rh, rlR, rbR, rhR;
            rainSvfL.tick(nrL, rl, rb, rh);
            rainSvfR.tick(nrR, rlR, rbR, rhR);
            float rg = 0.55f + 0.65f * rainGrain;
            rainL = rb * ampRain * rg;
            rainR = rbR * ampRain * rg;
            for (auto& p : rainPops) {
                if (p.active) p.render(fsr, rainL, rainR);
            }
        }

        if(thunder.gain > 0) thunder.render(rainL, rainR);

        // ---- foam fizz: granular high-pass hiss + noise-based air foam bursts
        float nFoamL = rngFoamL.nextBipolar();
        float nFoamR = rngFoamR.nextBipolar();
        float fizzHpL = foamL2.hp(foamL1.hp(nFoamL, aFH), aFH);
        float fizzHpR = foamR2.hp(foamR1.hp(nFoamR, aFH), aFH);
        float fizzL = fizzHpL * ampFoam * (0.55f + 0.65f * fizzGrain);
        float fizzR = fizzHpR * ampFoam * (0.55f + 0.65f * fizzGrain);
        for (auto& p : foamPops) {
            if (p.active && p.emitter<0) p.render(fsr, fizzL, fizzR);
        }

        // Measured resonances have already traversed their plume. The
        // broad offshore chorus uses the old diffuse low-pass path.
        float uwBubbleL = 0, uwBubbleR = 0, plumeL = 0, plumeR = 0;
        for (auto& b : uwBubbles) {
            if (!b.active) continue;
            if (b.measured) b.render(plumeL,plumeR);
            else b.render(uwBubbleL,uwBubbleR);
        }

        // ---- footsteps / rock impacts
        float stepL = 0.0f, stepR = 0.0f;
        for (auto& v : steps) {
            if (v.active) v.render(fsr, stepL, stepR);
        }
        for(unsigned k=0;k<contactCount;){
            if(contacts[k].render(stepL,stepR)) ++k;
            else contacts[k]=contacts[--contactCount];
        }

        // ---- early reflections + late diffuse reverb from the traced scene
        float sendMono = 0.52f * 0.5f * (surfL + surfR)
                       + 0.58f * 0.5f * (stepL + stepR)
                       + 0.10f * 0.5f * (windL + windR)
                       + 0.28f * 0.5f * (fizzL + fizzR)
                       + 0.30f * 0.5f * (breakerL + breakerR);
        float sendBands[kBands];
        {
            float lp1, bp1, hp1, lp2, bp2, hp2, lp3, bp3, hp3;
            sendSplit[0].tick(sendMono, lp1, bp1, hp1);
            sendSplit[1].tick(hp1, lp2, bp2, hp2);
            sendSplit[2].tick(hp2, lp3, bp3, hp3);
            sendBands[0] = lp1;
            sendBands[1] = lp2;
            sendBands[2] = lp3;
            sendBands[3] = hp3;
            for (int b = 0; b < kBands; ++b) reflRing[b][reflRingPos] = sendBands[b];
        }

        float reflL = 0.0f, reflR = 0.0f;
        bool tapsActive = (acCur.tapCount > 0) || (acFading && acPrev.tapCount > 0);
        float wetAcc = wetS[0] + wetS[1] + wetS[2] + wetS[3];
        if (tapsActive || wetAcc > 0.0004f) {
            if (tapsActive) {
                for (int si = 0; si < 2; ++si) {
                    if (si == 1 && !acFading) break;
                    const acoustics::PropSnapshot& sn = (si == 0) ? acCur : acPrev;
                    float wgt = (si == 0) ? wCur : wPrev;
                    if (wgt <= 0.0f) continue;
                    for (int ti = 0; ti < sn.tapCount && ti < kMaxTaps; ++ti) {
                        const acoustics::PropTap& tp = sn.taps[ti];
                        float dls = clampf(tp.delayL, 0.0f, maxReflSec) * fsr;
                        float drs = clampf(tp.delayR, 0.0f, maxReflSec) * fsr;
                        int il = (int)dls; float fl = dls - (float)il;
                        int ir = (int)drs; float fr = drs - (float)ir;
                        int p0l = reflRingPos - il; if (p0l < 0) p0l += kReflRingLen;
                        int p1l = p0l - 1; if (p1l < 0) p1l += kReflRingLen;
                        int p0r = reflRingPos - ir; if (p0r < 0) p0r += kReflRingLen;
                        int p1r = p0r - 1; if (p1r < 0) p1r += kReflRingLen;
                        float tl = 0.0f, tr = 0.0f;
                        for (int b = 0; b < kBands; ++b) {
                            float vl = reflRing[b][p0l] * (1.0f - fl) + reflRing[b][p1l] * fl;
                            float vr = reflRing[b][p0r] * (1.0f - fr) + reflRing[b][p1r] * fr;
                            tl += vl * tp.gain[0][b];
                            tr += vr * tp.gain[1][b];
                        }
                        reflL += tl * wgt;
                        reflR += tr * wgt;
                    }
                }
            }
            if (wetAcc > 0.0004f) {
                const float hNorm = 0.35355339f;
                static const float outL[8] = { 1, -1, 1, 0, 1, -1, 0, 1 };
                static const float outR[8] = { 0, 1, -1, 1, 1, 0, -1, -1 };
                for (int b = 0; b < kBands; ++b) {
                    if (wetS[b] < 0.00025f) continue;
                    float fd[8];
                    for (int k = 0; k < 8; ++k) {
                        fd[k] = fdnBuf[b][k][fdnPos[b][k]];
                    }
                    // 8-point fast Walsh-Hadamard mixing
                    for (int step = 1; step < 8; step <<= 1) {
                        for (int ii = 0; ii < 8; ii += step << 1) {
                            for (int jj = 0; jj < step; ++jj) {
                                float u = fd[ii + jj], v = fd[ii + jj + step];
                                fd[ii + jj] = u + v;
                                fd[ii + jj + step] = u - v;
                            }
                        }
                    }
                    float inFdn = sendBands[b] * 0.26f;
                    float revL = 0.0f, revR = 0.0f;
                    for (int k = 0; k < 8; ++k) {
                        float y = fd[k] * hNorm * fdnG[b][k];
                        fdnBuf[b][k][fdnPos[b][k]] = inFdn + y;
                        fdnPos[b][k]++;
                        if (fdnPos[b][k] >= fdnLen[k]) fdnPos[b][k] = 0;
                        revL += y * outL[k];
                        revR += y * outR[k];
                    }
                    reflL += revL * wetS[b] * 0.85f;
                    reflR += revR * wetS[b] * 0.85f;
                }
            }
        }
        reflRingPos++; if (reflRingPos >= kReflRingLen) reflRingPos = 0;

        // ---- dry (air) stereo mix
        float dryL = surfL + windL + camL + rainL + fizzL + stepL + reflL;
        float dryR = surfR + windR + camR + rainR + fizzR + stepR + reflR;

        // ---- underwater path: separate sound speed/pressure/bubble-muffled bus
        float u1L, u2L, u3L, u4L, u5L, u6L;
        uwLp1L.tick(dryL, u1L, u2L, u3L);
        uwLp2L.tick(u1L, u4L, u5L, u6L);
        float u1R, u2R, u3R, u4R, u5R, u6R;
        uwLp1R.tick(dryR, u1R, u2R, u3R);
        uwLp2R.tick(u1R, u4R, u5R, u6R);
        float uwLpL = u4L;
        float uwLpR = u4R;

        float nUwL = rngUwL.nextBipolar();
        float nUwR = rngUwR.nextBipolar();
        float uwCommon = 0.5f * (nUwL + nUwR);
        float uwRumL = uwRumL2.lp(uwRumL1.lp(0.72f * uwCommon + 0.28f * nUwL, aUR), aUR);
        float uwRumR = uwRumR2.lp(uwRumR1.lp(0.72f * uwCommon + 0.28f * nUwR, aUR), aUR);

        float bubFiltL = uwBubbleLpL.lp(uwBubbleL, aUB);
        float bubFiltR = uwBubbleLpR.lp(uwBubbleR, aUB);

        float uw = clampf(uwS, 0.0f, 1.0f);
        float uwOutL = uwLpL * 1.35f + uwRumL * ampUwRumble * 0.85f + bubFiltL * 0.85f + plumeL;
        float uwOutR = uwLpR * 1.35f + uwRumR * ampUwRumble * 0.85f + bubFiltR * 0.85f + plumeR;
        float mixL = dryL * (1.0f - uw) + uwOutL * uw;
        float mixR = dryR * (1.0f - uw) + uwOutR * uw;

        // ---- DC blocker
        float yL = mixL - dcXL + dcR * dcYL;
        dcXL = mixL; dcYL = yL;
        float yR = mixR - dcXR + dcR * dcYR;
        dcXR = mixR; dcYR = yR;

        // ---- master volume + linked soft limiter
        float oL = yL * masterRef;
        float oR = yR * masterRef;
        if (!std::isfinite(oL)) oL = 0.0f;
        if (!std::isfinite(oR)) oR = 0.0f;
        float gain=stereoGain(oL,oR);
        out[2 * i] = oL*gain;
        out[2 * i + 1] = oR*gain;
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

    while (!stopFlag.load(std::memory_order_acquire)) {
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }
    if (coInit) CoUninitialize();
#else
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
    impl_->pRainIntensity.store(p.rainIntensity, std::memory_order_relaxed);
}

void AudioEngine::Impl::enqueue(const Event& event) {
    uint32_t w = evWrite.load(std::memory_order_relaxed);
    uint32_t r = evRead.load(std::memory_order_acquire);
    if (w - r >= kEventCap) {
        evDropped.fetch_add(1, std::memory_order_relaxed);
        return;
    }
    events[w & (kEventCap - 1u)] = event;
    evWrite.store(w + 1, std::memory_order_release);
}

void AudioEngine::triggerFootstep(const FootstepContact& contact, float strength) noexcept {
    if (impl_) impl_->enqueue({contact, clampf(strength, 0.05f, 2.0f)});
}

void AudioEngine::triggerContact(const ContactSound& c) noexcept {
    if(!impl_ || c.material>ContactMaterial::Sand || !std::isfinite(c.workJ) || c.workJ<=0 ||
       !std::isfinite(c.sizeM) || c.sizeM<=0 || !(c.distanceM>=0 && c.distanceM<=512) ||
       !std::isfinite(c.soundSpeedMps) || c.soundSpeedMps<=0 || !std::isfinite(c.pan) ||
       !std::isfinite(c.wetness) || !std::isfinite(c.occlusion)) return;
    Impl::Event e;
    e.kind=Impl::Event::Contact;
    e.impact=c;
    impl_->enqueue(e);
}

void AudioEngine::triggerThunder(float delaySeconds, float strength, float pan) noexcept {
    if (!impl_ || !std::isfinite(delaySeconds) || !std::isfinite(strength) || !std::isfinite(pan)) return;
    Impl::Event e;
    e.kind=Impl::Event::Thunder;
    e.thunderDelay = clampf(delaySeconds, 0.0f, 20.0f);
    e.strength = saturate01(strength);
    e.contact.pan = clampf(pan, -1.0f, 1.0f);
    impl_->enqueue(e);
}

void AudioEngine::triggerFootstep(FootstepSurface surface, float strength, float pan) noexcept {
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
    return impl_ ? impl_->reportedTaps.load(std::memory_order_relaxed) : 0;
}
int AudioEngine::acousticSurfCount() const noexcept {
    return impl_ ? impl_->reportedSurf.load(std::memory_order_relaxed) : 0;
}
float AudioEngine::acousticRt60() const noexcept {
    if (!impl_) return 0.0f;
    return impl_->reportedMeanRt.load(std::memory_order_relaxed);
}
float AudioEngine::acousticRt60Band(int band) const noexcept {
    if (!impl_ || band < 0 || band >= acoustics::kBands) return 0.0f;
    return impl_->reportedRt[band].load(std::memory_order_relaxed);
}
bool AudioEngine::acousticUnderwater() const noexcept {
    return impl_ && impl_->reportedUnderwater.load(std::memory_order_relaxed);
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
void AudioEngine::updateAcousticScene(const AcousticScene& scene, const float listenerPos[3], float yawRad) noexcept {
    if (!impl_) return;
    auto& snap = impl_->acSlot[impl_->acWrite];
    if (!acoustics::buildPropagationSnapshot(scene,listenerPos,yawRad,snap)) return;
    impl_->reportedTaps.store(snap.tapCount,std::memory_order_relaxed);
    impl_->reportedSurf.store(snap.surfCount,std::memory_order_relaxed);
    impl_->reportedUnderwater.store(snap.underwater,std::memory_order_relaxed);
    float total = 0;
    for (int b=0; b<kBands; ++b) {
        total += snap.rt60Bands[b];
        impl_->reportedRt[b].store(snap.rt60Bands[b],std::memory_order_relaxed);
    }
    impl_->reportedMeanRt.store(total/kBands,std::memory_order_relaxed);
    impl_->acWrite = impl_->acMiddle.exchange(impl_->acWrite|Impl::dirty,
                                             std::memory_order_acq_rel)&~Impl::dirty;
}

} // namespace tl
