#pragma once
// Tideline Engine — audio propagation / acoustics math (phase 2 realism upgrade).
// Pure deterministic physical acoustics used by both the live engine and offline tests.
// No allocation, no locks, no dependencies on the OS audio backend.
#include "audio/audio.h"
#include <cmath>
#include <cstdint>

namespace tl {
namespace acoustics {

constexpr int kBands = 4;
constexpr int kMaxTaps = 10;
constexpr int kMaxSurfSrc = 6;
constexpr float kBandCenterHz[kBands] = { 250.0f, 700.0f, 2000.0f, 6000.0f };
constexpr float kSpeedOfSoundAir = 343.0f;
constexpr float kSpeedOfSoundWater = 1521.5f;

// Surface classes used for frequency-dependent reflection coefficients.
// Matches AcousticScene::surfaceKindAt (0 sand, 1 wet sand, 2 rock, 3 grass, 4 water).
enum class SurfaceKind : uint8_t { Sand = 0, WetSand = 1, Rock = 2, Grass = 3, Water = 4 };

// ---- atmospheric acoustics (ISO 9613-1) ----
// Returns attenuation coefficient [dB/m] at frequency freqHz for temperature tempC and
// relative humidity humidityPct (0..100). Valid for audible band, 10..20000 Hz.
float isoAirAbsorptionDbPerM(float freqHz, float tempC, float humidityPct);
inline float dbPerMToAmplitude(float dbPerM, float distanceM) {
    return std::pow(10.0f, -dbPerM * distanceM / 20.0f);
}
float airSoundSpeed(float tempC);

// ---- ground / water reflection ----
// Delany-Bazley porous reflection magnitude for flow resistivity sigma [Pa s/m^2],
// incidence cosTheta = 1 normal .. 0 grazing, wetness 0..1 (raises reflectivity).
float porousReflectionMag(float sigma, float freqHz, float cosTheta, float wetness);
// Coherent specular reflection magnitude of a rough air/water interface.
// sigmaEtaM is RMS surface height [m]; returns ~0.98 for calm, drops with k*sigma_h*cos.
float waterCoherentReflection(float freqHz, float cosTheta, float sigmaEtaM);
// Per-band reflection magnitudes for a surface class.
void surfaceReflectionBands(SurfaceKind kind, const float freqs[kBands], float cosTheta,
                            float wetness, float sigmaEtaM, float outR[kBands]);

// ---- diffraction / occlusion ----
// Maekawa single-edge diffraction attenuation [dB] for Fresnel number N = 2*delta/lambda.
float maekawaDiffractionDb(float fresnelN);
// Band attenuation factors from geometric path difference delta [m] (>=0) and c [m/s].
void diffractionBandGains(float deltaM, float speed, float outGain[kBands]);

// ---- HRTF (rigid sphere + pinna approximation) ----
// Woodworth interaural time difference [s], az=0 front, +pi/2 right, pi behind.
float hrtfItdSeconds(float azRad, float speed = 343.0f, float headRadiusM = 0.0875f);
// Per-ear per-band head-shadow + pinna gains (amplitude), az as above, el elevation.
void hrtfEarBandGains(float azRad, float elRad, float speed, float gainL[kBands], float gainR[kBands]);

// ---- Minnaert bubble resonance ----
// f0 = 3.283/a * sqrt(1 + depth/10.33) [Hz], radius a [m], depth [m].
float minnaertFreq(float radiusM, float depthM);
// Q(a) = 1 / [k a + 0.008 + 0.035 (a/1e-4)^-1/2]
float minnaertQ(float radiusM, float cWater = 1500.0f);
float minnaertDecayTau(float radiusM, float depthM);

// ---- underwater acoustics ----
// Mackenzie sound speed [m/s] for tempC, salinity [PSU], depth [m].
float underwaterSoundSpeed(float tempC, float salinityPsu, float depthM);
// Bottom impedance pressure reflection coefficient (rho*c sediment vs water).
float underwaterBottomReflection(float rhoSed = 1800.0f, float cSed = 1650.0f,
                                 float rhoWater = 1025.0f, float cWater = 1521.5f);
// Pressure-release sea surface reflection coefficient (-1).
float underwaterSurfaceReflection();
// Bubble cloud extinction coefficient [1/m] at freqHz from Minnaert resonance damping.
float bubbleExtinctionNpPerM(float freqHz, float radiusM, float numberDensityPerM3,
                             float depthM, float cWater = 1521.5f);

// ---- image source helper ----
struct ImageSourceHit {
    bool valid = false;
    float delay = 0.0f;
    float pathLen = 0.0f;
    float bounceY = 0.0f;
    float bounceX = 0.0f;
    float bounceZ = 0.0f;
};
ImageSourceHit imageSourcePlane(float sx, float sy, float sz,
                                float lx, float ly, float lz,
                                float planeY, float speed);

// ---- ready-to-use propagation snapshot (built on game thread, consumed realtime) ----
struct PropTap {
    float delayL = 0.0f, delayR = 0.0f;      // seconds (total path + ITD)
    float gain[2][kBands]{};                 // [ear: 0=L,1=R][band]
};
struct PropSurf {
    float delayL = 0.0f, delayR = 0.0f;
    float gain[2][kBands]{};
    float strength = 1.0f;
    float popRateHz = 0, bubbleRateHz = 0;
    float bubbleRadiusM = 0, eventGain = 0;
    float breakerRateHz = 0, breakerStrength = 0;
    float bubbleLossNp[kBands]{}; // integrated attenuation of the direct path
    // Unit direction from listener to source in listener/camera frame (for Doppler).
    float dirRight = 0.0f, dirFwd = 1.0f, dirUp = 0.0f;
};

// Classical Doppler frequency ratio for a listener approaching a static source at
// radialClosingSpeed (>0 approaching). Clamped to keep realtime reads stable.
inline float dopplerFrequencyRatio(float radialClosingSpeed, float speed) {
    float c = speed > 50.0f ? speed : 343.0f;
    float r = 1.0f / (1.0f - radialClosingSpeed / c);
    return r < 0.85f ? 0.85f : (r > 1.18f ? 1.18f : r);
}
// One measured patch along a submerged ray. The game thread prepares a
// cumulative distribution so the callback can choose a source in one draw.
constexpr int kPlumeSegments = 12;
struct BubbleArrival {
    float cumulativeHz = 0;
    float radiusM = 0, depthM = 0;
    float delayL = 0, delayR = 0;
    float gainL = 0, gainR = 0;
};
struct PropSnapshot {
    bool underwater = false;
    int tapCount = 0;
    PropTap taps[kMaxTaps];
    int surfCount = 0;
    PropSurf surf[kMaxSurfSrc];
    float rt60Bands[kBands] = { 0.45f, 0.45f, 0.45f, 0.45f };
    float wetGainBands[kBands] = { 0.0f, 0.0f, 0.0f, 0.0f };
    float airAbsDbPerM[kBands] = { 0.0f, 0.0f, 0.0f, 0.0f };
    float speedOfSound = kSpeedOfSoundAir;
    float meanReflect = 0.2f;
    float bubbleExtinction[kBands] = { 0.0f, 0.0f, 0.0f, 0.0f };
    float pressureGain = 1.0f;
    bool measuredWater = false;
    float offshoreMix = 1; // unmeasured share of audible source power
    int plumeCount = 0;
    BubbleArrival plumes[kMaxSurfSrc*kPlumeSegments];
    float eventActivity = 0.0f;       // strongest audible tile
    float eventPan = 0.0f;            // activity-weighted bearing
};

// Deterministic propagation build: direct shoreline emitters with ISO air absorption,
// Delany-Bazley/rock/rough-water reflection, HRTF, Maekawa occlusion, image-source
// water/ground bounces and a 2-bounce ray trace feeding per-band late-reverb energy.
bool buildPropagationSnapshot(const AcousticScene& scene, const float listenerPos[3],
                              float yawRad, PropSnapshot& out);

} // namespace acoustics
} // namespace tl
