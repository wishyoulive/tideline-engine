#pragma once
// Tideline Engine — procedural audio pillar (phase 1 isolated module).
// All sound is synthesized at runtime from math + simulation state. No sample assets.
// See docs/AUDIO.md for architecture, physical mapping and integration notes.
#include <cstdint>
#include "sim/surf_water.h"

namespace tl {

// Physical contact state at the foot strike point. The synth derives every acoustic
// parameter (grain band, grain rate/tau, damping, pore squelch, splash bands/energy/duration)
// from these quantities using granular-contact / porous-medium scaling laws rather than
// switching on named surface types.
struct FootstepContact {
    float impactSpeed       = 0.75f;    // normal foot impact speed [m/s]
    float effectiveMassKg   = 1.1f;     // effective foot+leg mass [kg]
    float contactAreaM2     = 0.009f;   // bearing contact patch [m^2]
    float grainDiameterM    = 0.00035f; // median grain diameter d50 [m]
    float grainDensityKgM3  = 2650.0f;  // solid grain density [kg/m^3]
    float moisture          = 0.0f;     // substrate water saturation 0..1
    float waterDepthM       = 0.0f;     // free water layer above substrate [m]
    float compaction        = 0.25f;    // relative compaction 0..1
    float pan               = 0.0f;     // stereo pan -1..1 (pan of the foot)
    float rockiness         = 0.0f;     // 0 = granular sand/soil .. 1 = hard rock/stone impact
};

// A single physical impulse, localized relative to the listener at emission.
// See docs/CONTACT_SOUND.md for material assumptions and propagation limits.
enum class ContactMaterial : uint8_t { Timber, Rock, Sand };
struct ContactSound {
    ContactMaterial material = ContactMaterial::Sand;
    float workJ = 0;       // mechanical energy dissipated on contact [J]
    float sizeM = 1;       // pole length, stone diameter or disturbed soil width [m]
    float wetness = 0;     // material saturation [0,1]
    float distanceM = 0;   // path length to listener [m]
    float pan = 0;         // listener-relative direction, -1 left to +1 right
    float occlusion = 0;   // clear at 0, fully screened at 1
    float soundSpeedMps = 343;
};

// Spatial acoustics: game thread supplies the real scene (terrain heightfield, rock
// obstacles, water plane, shoreline surf emitters, listener pose) a few times per second.
// The engine ray-traces early reflections / occlusion / late reverb from this geometry.
class RockMesh;
class AcousticGeometry;
using AcousticRockMesh = RockMesh;
// Optional analytic primitives for synthetic scenes and legacy callers.
struct AcousticObstacle {
    float x = 0, y = 0, z = 0;       // ellipsoid centre (world)
    float rx = 1, ry = 1, rz = 1;    // ellipsoid radii (world)
};
struct SurfSource {
    float x = 0, y = 0, z = 0;       // world position (shoreline emitter)
    float strength = 1.0f;           // relative source amplitude
    float activity = -1.0f;          // local swash activity 0..1, negative if unavailable
    SurfWater water;
};
struct AcousticScene {
    void* heightUser = nullptr;
    float (*heightAt)(void* user, float x, float z) = nullptr; // terrain height callback
    const AcousticObstacle* obstacles = nullptr;
    int obstacleCount = 0;
    int surfSourceCount = 0;
    SurfSource surfSources[6];
    float seaLevel = 0.0f;
    float airTempC = 20.0f;
    float humidity = 60.0f; // relative humidity in percent, as used by ISO 9613-1
    // Optional surface material classification: 0=sand, 1=wet sand, 2=rock, 3=grass, 4=water.
    // When null the propagator infers rock/wet-sand/sand from terrain slope and sea level.
    uint8_t (*surfaceKindAt)(void* user, float x, float z) = nullptr;
    void* surfaceUser = nullptr;
    // Sea-state / bubble-layer inputs (optional, additive): RMS wave height [m] for the
    // coherent rough-water reflection loss, wind speed [m/s] and foam/turbulence [0..1].
    float waveRmsHeight = 0.0f;
    float windSpeed = 0.0f;
    float foam = 0.15f;
    SurfWater listenerWater;
    const AcousticRockMesh* rockMesh = nullptr; // borrowed during synchronous propagation only
    // Optional additional samples along submerged paths, called synchronously.
    void* waterUser = nullptr;
    SurfWater (*waterAt)(void* user, float x, float z) = nullptr;
    float listenerDepthM = -1; // depth under the local wave, negative uses the tide plane
    // Borrowed only during synchronous snapshot and contact queries on the game thread.
    const AcousticGeometry* moving = nullptr;
};

// Supply the nearest shoreline crossings first. Blend in the offshore bed
// before the crossings leave the 80 m search window. Call once per scene build.
void blendOffshoreSurf(AcousticScene& scene, float x, float z, float yawRad,
                       float strength) noexcept;

// Legacy convenience labels retained for offline tests; mapped to physical FootstepContact
// states (moisture / waterDepth), never to separate DSP code paths.
enum class FootstepSurface : uint32_t {
    DrySand = 0,
    WetSand = 1,
    Wading  = 2,
};

// Physical inputs pushed from the game/renderer thread once per frame.
// All fields are POD floats; values are clamped/smoothed inside the audio thread.
struct AudioParams {
    float windSpeed       = 4.0f;   // wind speed [m/s]
    float windDirRel      = 0.0f;   // wind direction relative to camera forward [rad], + = right
    float waveEnergy      = 0.25f;  // normalised swash/wave energy (0 calm .. ~1.5 strong)
    float shoreFlow       = 0.0f;   // mean swash/shore flow speed [m/s]
    float foam            = 0.0f;   // foam / turbulence [0..1]
    float underwater      = 0.0f;   // 0 = in air, 1 = submerged (smoothed internally)
    float underwaterDepth = 0.0f;   // metres below surface (drives muffle/bubbles)
    float camVelX         = 0.0f;   // camera-local right velocity [m/s]
    float camVelY         = 0.0f;   // camera-local up velocity [m/s]
    float camVelZ         = 0.0f;   // camera-local forward velocity [m/s]
    float masterVolume    = 0.8f;   // 0..1 (soft-limited headroom applied after)
    float rainIntensity   = 0.0f;   // 0..1 rain (Marshall-Palmer drop-size hiss); optional
};

// The game thread publishes parameters through atomics and one-shot sounds
// through an SPSC ring buffer.
// The realtime audio callback performs no allocation and takes no locks.
class AudioEngine {
public:
    AudioEngine() noexcept;
    ~AudioEngine();

    AudioEngine(const AudioEngine&) = delete;
    AudioEngine& operator=(const AudioEngine&) = delete;

    // Prepares DSP state and allocates internal buffers. Does NOT start the device/thread.
    // sampleRate is currently fixed to 48000 (WASAPI shared output resamples via OS if needed).
    bool init(uint32_t sampleRate = 48000u, uint32_t seed = 0x71D31AE5u) noexcept;

    // Starts the dedicated audio thread + WASAPI stream (or silent fallback / Linux stub).
    bool start() noexcept;
    void stop() noexcept;
    void shutdown() noexcept;

    // Game thread: publish latest physical snapshot (lock-free, safe before start).
    void updateParams(const AudioParams& p) noexcept;

    // Recompute spatial acoustics for the current listener/scene (call from game thread
    // ~4 Hz or when the camera moves; ray tracing runs synchronously on this thread).
    void updateAcousticScene(const AcousticScene& scene, const float listenerPos[3], float yawRad) noexcept;

    // Game thread: enqueue a one-shot sound (SPSC ring, drops if full).
    void triggerFootstep(const FootstepContact& contact, float strength = 1.0f) noexcept;
    void triggerContact(const ContactSound& contact) noexcept;
    void triggerThunder(float delaySeconds, float strength, float pan) noexcept;
    void triggerFootstep(FootstepSurface surface, float strength = 1.0f, float pan = 0.0f) noexcept;

    // Deterministic offline render into interleaved stereo float (L,R pairs).
    // Call only when the realtime thread is not running (used by tools/audio test).
    void renderOffline(float* interleavedStereo, uint32_t frames) noexcept;

    int acousticTapCount() const noexcept;
    int acousticSurfCount() const noexcept;
    float acousticRt60() const noexcept;
    float acousticRt60Band(int band) const noexcept;
    bool acousticUnderwater() const noexcept;
    bool isRunning() const noexcept;
    bool isDeviceActive() const noexcept;
    uint32_t sampleRate() const noexcept;
    const char* statusMessage() const noexcept;

private:
    struct Impl;
    Impl* impl_ = nullptr;
};

} // namespace tl
