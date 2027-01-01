// Tideline Engine — audio acoustics / propagation math (phase 2 maximally-realistic audio).
#include "audio/acoustics.h"
#include "audio/contact_sources.h"
#include "audio/moving_mesh.h"
#include "audio/rock_mesh.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace tl {
// Keep the near emitters at their physical locations. First retire the
// outer three, then admit the three offshore directions in the free slots.
// Normalise squared weights to undo changes in the propagator's 1/sqrt(N).
void blendOffshoreSurf(AcousticScene& scene, float x, float z, float yawRad,
                       float strength) noexcept {
    int count = std::clamp(scene.surfSourceCount,0,acoustics::kMaxSurfSrc);
    const float range = count ? std::hypot(scene.surfSources[0].x-x,scene.surfSources[0].z-z) : 80;
    const float outer = surfWaterEdgeWeight((48-range)/16);
    const float ocean = surfWaterEdgeWeight((range-48)/24);
    if (outer == 0) count = std::min(3,count);
    if (ocean == 1) count = 0;
    float power = 0;
    for (int i=0; i<count; ++i) {
        auto& s = scene.surfSources[i];
        const float weight = i<3 ? 1-ocean : outer;
        if (s.activity>=0)
            s.strength *= 1 + s.water.weight()*(0.5f*s.activity-0.2f);
        s.strength *= weight;
        power += weight*weight;
    }
    if (ocean>0) {
        for (float angle : {-0.9f,0.0f,0.9f}) {
            SurfSource s;
            s.x = x+42*std::sin(yawRad+angle);
            s.y = scene.seaLevel;
            s.z = z-42*std::cos(yawRad+angle);
            if (scene.waterAt) s.water = scene.waterAt(scene.waterUser,s.x,s.z);
            s.strength = strength*ocean;
            power += ocean*ocean;
            scene.surfSources[count++] = s;
        }
    }
    const float correction = std::sqrt(float(count)/std::max(1e-9f,power));
    for (int i=0; i<count; ++i) scene.surfSources[i].strength *= correction;
    scene.surfSourceCount = count;
}

namespace acoustics {
namespace {

constexpr float kPi = 3.14159265358979323846f;
constexpr float kTwoPi = 6.28318530717958647692f;
constexpr float kLn10Over20 = 0.1151292546497022f; // dB/m -> Np/m amplitude

inline float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}
inline float saturate01(float x) { return clampf(x, 0.0f, 1.0f); }

inline void equalPowerPan(float pan, float& gl, float& gr) {
    float ang = (clampf(pan, -1.0f, 1.0f) + 1.0f) * 0.7853981634f;
    gl = std::cos(ang);
    gr = std::sin(ang);
}

} // namespace

// ------------------------------------------------------------------ atmospheric
float airSoundSpeed(float tempC) {
    float t = clampf(tempC, -40.0f, 60.0f);
    return 331.3f * std::sqrt(1.0f + t / 273.15f);
}

float isoAirAbsorptionDbPerM(float freqHz, float tempC, float humidityPct) {
    double f = (double)std::max(freqHz, 1.0f);
    double T = (double)std::max(tempC, -40.0f) + 273.15;
    double T0 = 293.15, T01 = 273.16;
    double pr = 101.325, pa = 101.325;
    double hum = (double)clampf(humidityPct, 0.0f, 100.0f);
    double psat = pr * std::pow(10.0, -6.8346 * std::pow(T01 / T, 1.261) + 4.6151);
    double hr = hum * psat / pr;
    double frO = (pa / pr) * (24.0 + 4.04e4 * hr * (0.02 + hr) / (0.391 + hr));
    double frN = (pa / pr) * std::pow(T / T0, -0.5) *
                 (9.0 + 280.0 * hr * std::exp(-4.170 * (std::pow(T / T0, -1.0 / 3.0) - 1.0)));
    double bracket = 1.84e-11 * std::pow(pa / pr, -1.0) * std::pow(T / T0, 0.5)
                   + std::pow(T / T0, -2.5) *
                     (0.01275 * std::exp(-2239.1 / T) / (frO + f * f / frO)
                    + 0.1068 * std::exp(-3352.0 / T) / (frN + f * f / frN));
    double alpha = 8.686 * f * f * bracket; // dB/m (f in Hz)
    if (!std::isfinite(alpha) || alpha < 0.0) alpha = 0.0;
    return (float)alpha;
}

// ------------------------------------------------------------------ reflection
float porousReflectionMag(float sigma, float freqHz, float cosTheta, float wetness) {
    float s = clampf(sigma, 500.0f, 5.0e6f);
    float f = std::max(freqHz, 20.0f);
    float X = 1.2f * f / s;
    float Xm = std::max(X, 1e-4f);
    // Delany-Bazley characteristic impedance (normalised to rho0*c0).
    float zr = 1.0f + 0.0571f * std::pow(Xm, -0.754f);
    float zi = -0.0870f * std::pow(Xm, -0.732f);
    float cc = clampf(cosTheta, 0.08f, 1.0f);
    float nr = zr * cc - 1.0f, ni = zi * cc;
    float dr = zr * cc + 1.0f, di = zi * cc;
    float mag = std::sqrt((nr * nr + ni * ni) / std::max(1e-8f, dr * dr + di * di));
    mag = clampf(mag, 0.0f, 0.98f);
    // A water film / capillary saturation closes surface pores and adds a coherent
    // specular component (wet sand is measurably more reflective than dry sand).
    float w = saturate01(wetness);
    if (w > 0.0f) {
        float rigid = 0.86f;
        float mixW = 0.22f * w;
        mag = mag * (1.0f - mixW) + rigid * mixW;
    }
    return clampf(mag, 0.02f, 0.98f);
}

float waterCoherentReflection(float freqHz, float cosTheta, float sigmaEtaM) {
    float k = kTwoPi * std::max(freqHz, 1.0f) / kSpeedOfSoundAir;
    float sh = std::max(sigmaEtaM, 0.0f);
    float x = k * sh * std::max(cosTheta, 0.0f);
    float loss = std::exp(-2.0f * x * x);
    // Air/water acoustic impedance mismatch gives near-total pressure reflection.
    return clampf(0.98f * loss, 0.0f, 0.985f);
}

void surfaceReflectionBands(SurfaceKind kind, const float freqs[kBands], float cosTheta,
                            float wetness, float sigmaEtaM, float outR[kBands]) {
    float cc = clampf(cosTheta, 0.05f, 1.0f);
    float w = saturate01(wetness);
    switch (kind) {
        case SurfaceKind::Water:
            for (int b = 0; b < kBands; ++b)
                outR[b] = waterCoherentReflection(freqs[b], cc, sigmaEtaM);
            break;
        case SurfaceKind::Rock:
            // Hard fractured rock: high reflectivity with a gentle HF roll-off.
            for (int b = 0; b < kBands; ++b) {
                float f = freqs[b];
                float r = 0.90f - 0.025f * std::log10(std::max(f, 100.0f) / 100.0f);
                outR[b] = clampf(r * (0.93f + 0.07f * cc), 0.55f, 0.96f);
            }
            break;
        case SurfaceKind::Grass: {
            // Grass/vegetation mat: more porous/absorptive than bare sand, lows survive.
            float sigma = 9000.0f * (1.0f + 5.0f * w);
            for (int b = 0; b < kBands; ++b)
                outR[b] = porousReflectionMag(sigma, freqs[b], cc, w * 0.6f);
            break;
        }
        case SurfaceKind::WetSand: {
            float sigma = 35000.0f * (1.0f + 8.0f * std::max(w, 0.7f));
            for (int b = 0; b < kBands; ++b)
                outR[b] = porousReflectionMag(sigma, freqs[b], cc, std::max(w, 0.75f));
            break;
        }
        case SurfaceKind::Sand:
        default: {
            float sigma = 35000.0f * (1.0f + 6.0f * w);
            for (int b = 0; b < kBands; ++b)
                outR[b] = porousReflectionMag(sigma, freqs[b], cc, w);
            break;
        }
    }
}

// ------------------------------------------------------------------ diffraction
float maekawaDiffractionDb(float fresnelN) {
    if (!std::isfinite(fresnelN)) return 0.0f;
    if (fresnelN <= -0.15f) return 0.0f;
    float v = 3.0f + 20.0f * fresnelN;
    if (v <= 1.0f) return 0.0f;
    float db = 10.0f * std::log10(v);
    return clampf(db, 0.0f, 28.0f);
}

static void barrierGains(float deltaM, float between, float speed, float outGain[kBands]) {
    float delta = std::max(deltaM, 0.0f);
    float c = std::max(speed, 100.0f);
    for (int b = 0; b < kBands; ++b) {
        float lambda = c / std::max(kBandCenterHz[b], 20.0f);
        float N = 2.0f * delta / lambda;
        // ISO 9613-2:2024 eq. 20. The C3 spacing factor tends to one
        // when the first and last exposed edges coincide.
        const float e2 = between * between, w2 = 25 * lambda * lambda;
        const float spacing = (e2 + w2) / (e2 / 3 + w2);
        float il = maekawaDiffractionDb(N * spacing);
        outGain[b] = std::pow(10.0f, -il / 20.0f);
    }
}

void diffractionBandGains(float deltaM, float speed, float outGain[kBands]) {
    barrierGains(deltaM, 0, speed, outGain);
}

// ------------------------------------------------------------------ HRTF
float hrtfItdSeconds(float azRad, float speed, float headRadiusM) {
    float s = std::sin(azRad);
    float lat = clampf(s, -1.0f, 1.0f); // lateral component; front/back = 0
    float theta = std::asin(lat);       // signed angle from median plane
    float c = std::max(speed, 100.0f);
    return (headRadiusM / c) * (theta + std::sin(theta));
}

void hrtfEarBandGains(float azRad, float elRad, float speed, float gainL[kBands], float gainR[kBands]) {
    (void)speed;
    float ce = std::cos(elRad);
    float lat = clampf(std::sin(azRad) * ce, -1.0f, 1.0f); // +1 = hard right
    float rear = saturate01(-std::cos(azRad) * ce);
    const float fBand[kBands] = { 250.0f, 700.0f, 2000.0f, 6000.0f };
    const float rearDb[kBands] = { 0.25f, 0.6f, 1.4f, 2.6f };
    for (int b = 0; b < kBands; ++b) {
        float freqScale = std::pow(std::max(fBand[b], 50.0f) / 4000.0f, 0.65f);
        // Right ear: shadow when source is on the left (lat < 0).
        float cosPhiR = lat;
        float shadowR = saturate01((1.0f - cosPhiR) * 0.5f);
        float dbR = 4.7f * shadowR * freqScale + rear * rearDb[b];
        // Left ear: shadow when source is on the right.
        float cosPhiL = -lat;
        float shadowL = saturate01((1.0f - cosPhiL) * 0.5f);
        float dbL = 4.7f * shadowL * freqScale + rear * rearDb[b];
        gainR[b] = std::pow(10.0f, -dbR / 20.0f);
        gainL[b] = std::pow(10.0f, -dbL / 20.0f);
    }
}

// ------------------------------------------------------------------ Minnaert
float minnaertFreq(float radiusM, float depthM) {
    float a = std::max(radiusM, 1e-6f);
    float d = std::max(depthM, 0.0f);
    return (3.283f / a) * std::sqrt(1.0f + d / 10.33f);
}

float minnaertQ(float radiusM, float cWater) {
    float a = std::max(radiusM, 1e-6f);
    float ka = (kTwoPi * minnaertFreq(a, 0.0f) * a) / std::max(cWater, 100.0f);
    float bracket = ka + 0.008f + 0.035f * std::sqrt(1e-4f / std::max(a, 1e-7f));
    return 1.0f / std::max(bracket, 1e-4f);
}

float minnaertDecayTau(float radiusM, float depthM) {
    float f0 = minnaertFreq(radiusM, depthM);
    float q = minnaertQ(radiusM);
    float tau = q / (kPi * std::max(f0, 1.0f));
    return clampf(tau, 0.0012f, 0.045f);
}

// ------------------------------------------------------------------ underwater
float underwaterSoundSpeed(float tempC, float salinityPsu, float depthM) {
    // Mackenzie (1981) nine-term equation.
    double T = (double)clampf(tempC, -2.0f, 35.0f);
    double S = (double)clampf(salinityPsu, 0.0f, 42.0f);
    double D = (double)std::max(depthM, 0.0f);
    double c = 1448.96 + 4.591 * T - 5.304e-2 * T * T + 2.374e-4 * T * T * T
             + 1.340 * (S - 35.0) + 1.63e-2 * D + 1.675e-7 * D * D
             - 1.025e-2 * T * (S - 35.0) - 7.139e-13 * T * D * D * D;
    return (float)c;
}

float underwaterBottomReflection(float rhoSed, float cSed, float rhoWater, float cWater) {
    float zs = std::max(rhoSed, 100.0f) * std::max(cSed, 100.0f);
    float zw = std::max(rhoWater, 100.0f) * std::max(cWater, 100.0f);
    return clampf((zs - zw) / (zs + zw), -0.99f, 0.99f);
}

float underwaterSurfaceReflection() { return -1.0f; }

float bubbleExtinctionNpPerM(float freqHz, float radiusM, float numberDensityPerM3,
                             float depthM, float cWater) {
    // Single-size limit of bubblyMediumProperties in physics/engine/acoustics.cpp.
    // k² = (omega/c)² + 4 pi N a r²/(1-r²-i r/Q), r=f/f0.
    // Return Im(k), an amplitude loss per metre. Avoid cancellation off resonance.
    if (!(radiusM>0 && freqHz>0 && numberDensityPerM3>0 && cWater>0)) return 0;
    const double r = double(freqHz)/minnaertFreq(radiusM,depthM);
    const double re = 1-r*r;
    const double im = r/minnaertQ(radiusM,cWater);
    const double scale = 4.0*kPi*radiusM*numberDensityPerM3*r*r/(re*re+im*im);
    const double k = double(kTwoPi)*freqHz/cWater;
    const double x = k*k+scale*re, y = scale*im;
    const double mag = std::hypot(x,y);
    return float(x>=0 ? y/std::sqrt(2*(mag+x)) : std::sqrt(0.5*(mag-x)));
}

// ------------------------------------------------------------------ image source
ImageSourceHit imageSourcePlane(float sx, float sy, float sz,
                                float lx, float ly, float lz,
                                float planeY, float speed) {
    ImageSourceHit r;
    float my = 2.0f * planeY - sy;
    float denom = my - ly;
    if (std::fabs(denom) < 1e-4f) return r;
    float t = (planeY - ly) / denom;
    if (t <= 0.0f || t >= 1.0f) return r;
    float dx = sx - lx, dy = my - ly, dz = sz - lz;
    float len = std::sqrt(dx * dx + dy * dy + dz * dz);
    r.valid = true;
    r.pathLen = len;
    r.delay = len / std::max(speed, 50.0f);
    r.bounceY = planeY;
    r.bounceX = lx + (sx - lx) * t;
    r.bounceZ = lz + (sz - lz) * t;
    return r;
}

// ------------------------------------------------------------------ propagation
namespace {

inline float terrainAt(const AcousticScene& sc, float x, float z) {
    return sc.heightAt ? sc.heightAt(sc.heightUser, x, z) : -1000.0f;
}

struct SceneHit {
    bool hit = false;
    float t = 0.0f;
    float px = 0, py = 0, pz = 0;
    float nx = 0, ny = 1, nz = 0;
    bool water = false;
    bool obstacle = false;
    bool sheet = false;
    float slope = 0.0f;
    AcousticRockMesh::Hit rock;
};

// Open pores absorb part of the reflected/diffracted field. Model that fraction
// with the same porous surface law as sediment, using the rock's flow resistivity.
float rockResponse(const AcousticRockMesh::Hit& rock, int band, float cosine, float wet) {
    if (rock.porosity <= 0 || rock.resistivity <= 0) return 1.0f;
    float porous = porousReflectionMag(rock.resistivity, kBandCenterHz[band], cosine, wet);
    return 1 - saturate01(rock.porosity) * (1 - porous);
}

bool rayEllipsoid(const AcousticObstacle& ob, float ox, float oy, float oz,
                  float dx, float dy, float dz, float tMax,
                  float& tHit, float& nx, float& ny, float& nz) {
    if (ob.rx <= 1e-4f || ob.ry <= 1e-4f || ob.rz <= 1e-4f) return false;
    float idx = dx / ob.rx, idy = dy / ob.ry, idz = dz / ob.rz;
    float oxr = (ox - ob.x) / ob.rx, oyr = (oy - ob.y) / ob.ry, ozr = (oz - ob.z) / ob.rz;
    float A = idx * idx + idy * idy + idz * idz;
    float B = 2.0f * (oxr * idx + oyr * idy + ozr * idz);
    float C = oxr * oxr + oyr * oyr + ozr * ozr - 1.0f;
    float disc = B * B - 4.0f * A * C;
    if (disc < 0.0f || A < 1e-8f) return false;
    float sd = std::sqrt(disc);
    float t = (-B - sd) / (2.0f * A);
    if (t <= 1e-3f) t = (-B + sd) / (2.0f * A);
    if (t <= 1e-3f || t >= tMax) return false;
    tHit = t;
    float hx = ox + dx * t - ob.x, hy = oy + dy * t - ob.y, hz = oz + dz * t - ob.z;
    nx = hx / (ob.rx * ob.rx);
    ny = hy / (ob.ry * ob.ry);
    nz = hz / (ob.rz * ob.rz);
    float nl = std::sqrt(nx * nx + ny * ny + nz * nz);
    if (nl < 1e-8f) { nx = 0; ny = 1; nz = 0; }
    else { nx /= nl; ny /= nl; nz /= nl; }
    return true;
}

SceneHit traceSceneRay(const AcousticScene& sc, float ox, float oy, float oz,
                       float dx, float dy, float dz, float maxDist) {
    SceneHit best;
    float bestT = maxDist;

    // nearest ellipsoid intersection (analytic)
    for (int i = 0; i < sc.obstacleCount; ++i) {
        float t, nx, ny, nz;
        if (rayEllipsoid(sc.obstacles[i], ox, oy, oz, dx, dy, dz, bestT, t, nx, ny, nz)) {
            bestT = t;
            best.hit = true; best.t = t;
            best.px = ox + dx * t; best.py = oy + dy * t; best.pz = oz + dz * t;
            best.nx = nx; best.ny = ny; best.nz = nz;
            best.water = false; best.obstacle = true;
        }
    }

    if (sc.rockMesh && sc.rockMesh->intersect({ox,oy,oz}, {dx,dy,dz}, bestT, best.rock)) {
        bestT = best.t = best.rock.t;
        best.hit = best.obstacle = true;
        best.px = ox + dx*bestT; best.py = oy + dy*bestT; best.pz = oz + dz*bestT;
        best.nx = best.rock.normal.x; best.ny = best.rock.normal.y; best.nz = best.rock.normal.z;
    }
    // terrain march up to current nearest candidate
    if (sc.heightAt) {
        float prevT = 0.0f;
        float prevY = oy;
        float prevGround = terrainAt(sc, ox, oz);
        float prevClear = prevY - prevGround;
        float t = 0.35f;
        float limit = std::min(maxDist, bestT);
        for (int i = 0; i < 160 && t < limit; ++i) {
            float step = 0.45f + t * 0.045f;
            if (step > 2.5f) step = 2.5f;
            float qx = ox + dx * t, qy = oy + dy * t, qz = oz + dz * t;
            float g = terrainAt(sc, qx, qz);
            float clear = qy - g;
            if (clear <= 0.0f && prevClear > 0.0f) {
                float frac = prevClear / std::max(prevClear - clear, 1e-6f);
                float ht = prevT + (t - prevT) * clampf(frac, 0.0f, 1.0f);
                if (ht < bestT) {
                    float hx = ox + dx * ht, hz = oz + dz * ht;
                    float gy = terrainAt(sc, hx, hz);
                    const float e = 0.5f;
                    float hx1 = terrainAt(sc, hx + e, hz) - terrainAt(sc, hx - e, hz);
                    float hz1 = terrainAt(sc, hx, hz + e) - terrainAt(sc, hx, hz - e);
                    float nx = -hx1 / (2.0f * e), nz = -hz1 / (2.0f * e), ny = 1.0f;
                    float nl = std::sqrt(nx * nx + ny * ny + nz * nz);
                    if (nl < 1e-6f) nl = 1.0f;
                    nx /= nl; ny /= nl; nz /= nl;
                    bestT = ht;
                    best.hit = true; best.t = ht;
                    best.px = hx; best.py = gy; best.pz = hz;
                    best.nx = nx; best.ny = ny; best.nz = nz;
                    best.water = false; best.obstacle = false;
                    best.slope = std::sqrt(nx * nx + nz * nz) / std::max(0.2f, ny);
                    break;
                }
            }
            prevT = t; prevY = qy; prevClear = clear;
            t += step;
        }
    }

    // water plane crossing (only after terrain so the nearer hit wins)
    if (dy < -1e-5f || dy > 1e-5f) {
        float tSea = (sc.seaLevel - oy) / dy;
        if (tSea > 0.02f && tSea < bestT) {
            float wx = ox + dx * tSea, wz = oz + dz * tSea;
            float g = terrainAt(sc, wx, wz);
            if (sc.seaLevel > g + 0.005f) {
                bestT = tSea;
                best.hit = true; best.t = tSea;
                best.px = wx; best.py = sc.seaLevel; best.pz = wz;
                best.nx = 0; best.ny = 1; best.nz = 0;
                best.water = true; best.obstacle = false; best.slope = 0.0f;
            }
        }
    }
    // Test last so a nearer beach or wave skips posing distant geometry.
    AcousticGeometry::Hit moving;
    if (sc.moving && sc.moving->intersect({ox,oy,oz},{dx,dy,dz},bestT,moving)) {
        bestT = best.t = moving.t;
        best.hit = best.obstacle = true;
        best.water = false;
        best.sheet = moving.kgM2>0;
        best.rock = {};
        best.px = ox + dx*bestT; best.py = oy + dy*bestT; best.pz = oz + dz*bestT;
        best.nx = moving.normal.x; best.ny = moving.normal.y; best.nz = moving.normal.z;
    }
    return best;
}

SurfaceKind classifySurface(const AcousticScene& sc, const SceneHit& h) {
    if (h.water) return SurfaceKind::Water;
    if (h.obstacle) return h.sheet ? SurfaceKind::Grass : SurfaceKind::Rock;
    if (sc.surfaceKindAt) {
        int k = (int)sc.surfaceKindAt(sc.surfaceUser, h.px, h.pz);
        if (k >= 0 && k <= 4) return (SurfaceKind)k;
    }
    if (h.py < sc.seaLevel + 0.05f) return SurfaceKind::WetSand;
    if (h.slope > 0.55f) return SurfaceKind::Rock;
    if (h.py < sc.seaLevel + 0.65f) return SurfaceKind::WetSand;
    return SurfaceKind::Sand;
}

float surfaceWetness(SurfaceKind kind, const AcousticScene& sc, const SceneHit& h) {
    switch (kind) {
        case SurfaceKind::WetSand: return 0.9f;
        case SurfaceKind::Sand: return clampf(0.10f + 0.25f * std::max(0.0f, 1.0f - (h.py - sc.seaLevel) / 3.0f), 0.05f, 0.4f);
        case SurfaceKind::Grass: return 0.25f;
        case SurfaceKind::Rock: return 0.4f;
        case SurfaceKind::Water:
        default: return 1.0f;
    }
}

float sceneWaveRms(const AcousticScene& sc) { return sc.waveRmsHeight; }

void reflectionBandsAt(const AcousticScene& sc, const SceneHit& h, float cosTheta,
                       float outR[kBands]) {
    SurfaceKind kind = classifySurface(sc, h);
    float wet = surfaceWetness(kind, sc, h);
    float sigmaEta = (kind == SurfaceKind::Water) ? sceneWaveRms(sc) : 0.0f;
    surfaceReflectionBands(kind, kBandCenterHz, clampf(cosTheta, 0.05f, 1.0f), wet, sigmaEta, outR);
    if (h.obstacle && h.rock.t > 0)
        for (int b = 0; b < kBands; ++b) outR[b] *= rockResponse(h.rock, b, cosTheta, wet);
}

bool segmentVisible(const AcousticScene& sc, float ax, float ay, float az,
                    float bx, float by, float bz, float margin = 0.02f) {
    float dx = bx - ax, dy = by - ay, dz = bz - az;
    float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
    if (dist < 1e-3f) return true;
    // Exact mesh and optional analytic primitives
    float invDist = 1.0f / dist;
    float ux = dx * invDist, uy = dy * invDist, uz = dz * invDist;
    AcousticRockMesh::Hit rock;
    if (sc.rockMesh && sc.rockMesh->intersect({ax,ay,az}, {ux,uy,uz}, dist-0.02f, rock)) return false;
    for (int i = 0; i < sc.obstacleCount; ++i) {
        float t, nx, ny, nz;
        if (rayEllipsoid(sc.obstacles[i], ax, ay, az, ux, uy, uz, dist - 0.02f, t, nx, ny, nz))
            return false;
    }
    if (sc.heightAt) {
        int steps = (int)clampf(dist / 1.5f, 8.0f, 64.0f);
        for (int i = 1; i < steps; ++i) {
            float u = (float)i / (float)steps;
            float qx = ax + dx * u, qy = ay + dy * u, qz = az + dz * u;
            if (qy < terrainAt(sc, qx, qz) + margin) return false;
        }
    }
    AcousticGeometry::Hit moving;
    return !sc.moving || !sc.moving->intersect({ax,ay,az},{ux,uy,uz},dist-0.001f,moving);
}

// The shortest profile over the screens is the upper convex hull in a
// vertical slice. u measures progress along the original segment, h is
// displacement above it in metres. A nearly vertical ray bends sideways.
struct BarrierProfile {
    static constexpr int samples=80, meshEdges=4;
    struct Point { float u,h; };
    V3 origin,delta,up;
    // Endpoints, interior terrain samples and independent rock/actor searches.
    Point points[samples+1+2*meshEdges];
    int count=1;

    BarrierProfile(V3 a,V3 d,V3 direction):origin(a),delta(d),
            up(std::abs(direction.y)<0.95f ? V3{0,1,0} : V3{1,0,0}){
        points[0]={0,0};
    }
    void add(Point p){
        // Terrain arrives in order. Only the few mesh edges need insertion.
        int i=count++;
        while(i>0 && points[i-1].u>p.u){
            points[i]=points[i-1];
            --i;
        }
        points[i]=p;
    }

    // Starting with an actual solid hit, lift the ray to a gap, then check
    // both legs independently. Explore breadth first so the near side of
    // a rounded rock cannot exhaust the budget before checking the far side.
    template<class Trace> void mesh(float firstHit,float step,Trace trace){
        struct Leg { Point a,b; };
        Leg pending[2*meshEdges-1];
        pending[0]={{0,0},{1,0}};
        int end=1,searches=0;
        for(int i=0;i<end && searches<meshEdges;++i){
            auto [a,b]=pending[i];
            V3 from=origin+delta*a.u+up*a.h;
            V3 span=delta*(b.u-a.u)+up*(b.h-a.h);
            float distance=length(span);
            if(distance<0.002f) continue;
            V3 dir=span/distance;
            float t=i?trace(from,dir,distance-0.001f):firstHit;
            if(!(t>0)) continue;
            ++searches;
            auto blocked=[&](float offset){
                float hit=trace(from+up*offset,dir,distance-0.001f);
                if(!(hit>0)) return false;
                t=hit;
                return true;
            };
            float lo=0,hi=step;
            for(int k=0;k<16 && blocked(hi);++k){ lo=hi; hi*=2; }
            for(int k=0;k<9 && hi-lo>0.001f;++k){
                float mid=0.5f*(lo+hi);
                if(blocked(mid)) lo=mid;
                else hi=mid;
            }
            float u=t/distance;
            Point edge{a.u+(b.u-a.u)*u,a.h+(b.h-a.h)*u+hi};
            if(!(edge.u>a.u && edge.u<b.u)) continue;
            add(edge);
            if(searches==meshEdges) break;
            pending[end++]={a,edge};
            pending[end++]={edge,b};
        }
    }

    void gains(float speed,float out[kBands]){
        points[count++]={1,0};
        int n=1;
        for(int i=1;i<count;++i){
            const Point p=points[i];
            if(p.u==points[n-1].u){
                if(p.h<=points[n-1].h) continue;
                --n;
            }
            // Remove crests hidden below a straight leg, including coplanar
            // duplicates. The slope must strictly decrease at each bend.
            while(n>1){
                Point a=points[n-2],b=points[n-1];
                if((b.h-a.h)*(p.u-b.u)>(p.h-b.h)*(b.u-a.u)) break;
                --n;
            }
            points[n++]=p;
        }
        // Accumulate in double to retain small detours on long paths.
        auto distance=[&](Point a,Point b){
            double u=double(b.u)-a.u,h=double(b.h)-a.h;
            double dx=delta.x*u+up.x*h,dy=delta.y*u+up.y*h,dz=delta.z*u+up.z*h;
            return std::sqrt(dx*dx+dy*dy+dz*dz);
        };
        double between=0;
        for(int i=2;i+1<n;++i) between+=distance(points[i-1],points[i]);
        double path=distance(points[0],points[1])+between+distance(points[n-2],points[n-1]);
        barrierGains(float(path-distance(points[0],points[n-1])),float(between),speed,out);
    }
};

// Thin leaves and fabric follow the limp-sheet mass law. On reaching the
// layer limit, trace once for solids so a thick canopy cannot hide a trunk.
float movingTransmission(const AcousticGeometry& mesh,V3 a,V3 dir,float dist,float speed,
                         float gains[kBands]){
    constexpr int maxSheets=32;
    AcousticGeometry::Hit hit;
    float start=0;
    const float impedance=speed*(speed>1000 ? 1025.f : 1.2f);
    for(int layer=0;layer<=maxSheets;++layer){
        if(!mesh.intersect(a+dir*start,dir,dist-start-0.001f,hit,layer==maxSheets)) break;
        start+=hit.t;
        if(hit.kgM2<=0) return start;
        float x=kPi*hit.kgM2*std::abs(dot(dir,hit.normal))/impedance;
        for(int b=0;b<kBands;++b){
            float z=x*kBandCenterHz[b];
            gains[b]=std::max(0.015f,gains[b]/std::sqrt(1+z*z));
        }
    }
    return 0;
}

void occlusionBandGains(const AcousticScene& sc, float ax, float ay, float az,
                        float bx, float by, float bz, float speed, float outGain[kBands]) {
    std::fill_n(outGain,kBands,1.f);
    V3 a{ax,ay,az},delta{bx-ax,by-ay,bz-az};
    float dist=length(delta);
    if(dist<0.05f) return;
    V3 direction=delta/dist;
    BarrierProfile profile(a,delta,direction);
    if(sc.heightAt || sc.obstacleCount>0){
        int steps=int(clampf(dist/1.2f,16,BarrierProfile::samples));
        for(int i=1;i<steps;++i){
            float u=float(i)/steps;
            V3 q=a+delta*u;
            float h=sc.heightAt?terrainAt(sc,q.x,q.z)-q.y:0;
            for(int o=0;o<sc.obstacleCount;++o){
                const auto& ob=sc.obstacles[o];
                float x=(q.x-ob.x)/std::max(ob.rx,1e-3f);
                float z=(q.z-ob.z)/std::max(ob.rz,1e-3f);
                float r2=x*x+z*z;
                if(r2<1) h=std::max(h,ob.y+ob.ry*std::sqrt(1-r2)-q.y);
            }
            if(h>0.02f) profile.add({u,h});
        }
    }
    AcousticRockMesh::Hit rock;
    if(sc.rockMesh && sc.rockMesh->intersect(a,direction,dist-0.001f,rock)){
        // The BVH bounds the rock height. Keep a short first step for
        // large surfaces and overhangs, and a finer one for moving branches.
        float step=clampf(sc.rockMesh->top()-std::min(ay,by)+0.01f,0.01f,0.5f);
        profile.mesh(rock.t,step,[&](V3 p,V3 d,float limit){
            AcousticRockMesh::Hit hit;
            return sc.rockMesh->intersect(p,d,limit,hit)?hit.t:0.f;
        });
    }
    if(sc.moving){
        float t=movingTransmission(*sc.moving,a,direction,dist,speed,outGain);
        if(t>0) profile.mesh(t,0.01f,[&](V3 p,V3 d,float limit){
            AcousticGeometry::Hit hit;
            return sc.moving->intersect(p,d,limit,hit,true)?hit.t:0.f;
        });
    }
    if(profile.count==1) return;
    float diff[kBands];
    profile.gains(speed,diff);
    for(int b=0;b<kBands;++b){
        float porous=rockResponse(rock,b,-dot(direction,rock.normal),0.4f);
        outGain[b]=clampf(outGain[b]*diff[b]*porous,0.015f,1.f);
    }
}

void addTap(PropSnapshot& snap, float delayL, float delayR,
            const float gainL[kBands], const float gainR[kBands]) {
    float energy = 0.0f;
    for (int b = 0; b < kBands; ++b)
        energy += gainL[b] * gainL[b] + gainR[b] * gainR[b];
    if (energy < 1e-10f) return;
    // merge taps within 2.5 ms (incoherent-ish sum; keeps tap count bounded)
    for (int i = 0; i < snap.tapCount; ++i) {
        if (std::fabs(snap.taps[i].delayL - delayL) < 0.0025f &&
            std::fabs(snap.taps[i].delayR - delayR) < 0.0025f) {
            for (int b = 0; b < kBands; ++b) {
                snap.taps[i].gain[0][b] += gainL[b];
                snap.taps[i].gain[1][b] += gainR[b];
            }
            return;
        }
    }
    if (snap.tapCount < kMaxTaps) {
        int i = snap.tapCount++;
        snap.taps[i].delayL = delayL; snap.taps[i].delayR = delayR;
        for (int b = 0; b < kBands; ++b) {
            snap.taps[i].gain[0][b] = gainL[b];
            snap.taps[i].gain[1][b] = gainR[b];
        }
    } else {
        int weakest = 0; float we = 1e30f;
        for (int i = 0; i < kMaxTaps; ++i) {
            float e = 0.0f;
            for (int b = 0; b < kBands; ++b)
                e += snap.taps[i].gain[0][b] * snap.taps[i].gain[0][b]
                   + snap.taps[i].gain[1][b] * snap.taps[i].gain[1][b];
            if (e < we) { we = e; weakest = i; }
        }
        if (energy > we) {
            int i = weakest;
            snap.taps[i].delayL = delayL; snap.taps[i].delayR = delayR;
            for (int b = 0; b < kBands; ++b) {
                snap.taps[i].gain[0][b] = gainL[b];
                snap.taps[i].gain[1][b] = gainR[b];
            }
        }
    }
}

} // namespace

bool buildPropagationSnapshot(const AcousticScene& scene, const float listenerPos[3],
                              float yawRad, PropSnapshot& out) {
    out = PropSnapshot{};
    const float lx = listenerPos[0], ly = listenerPos[1], lz = listenerPos[2];
    if (!std::isfinite(lx+ly+lz+yawRad+scene.seaLevel+scene.airTempC+scene.humidity+scene.foam+
                       scene.listenerDepthM+scene.waveRmsHeight)) return false;
    const float sx = std::sin(yawRad), cz = std::cos(yawRad);
    const float fwdX = sx, fwdZ = -cz;
    const float rgtX = cz, rgtZ = sx;
    const float tempC = scene.airTempC;
    const float hum = scene.humidity;
    const float depth = clampf(scene.listenerDepthM>=0 ? scene.listenerDepthM : scene.seaLevel-ly,0,11000);
    const bool underwater = depth > (scene.listenerDepthM>=0 ? 0.0f : 0.03f);
    out.underwater = underwater;

    float alpha[kBands];
    for (int b = 0; b < kBands; ++b) {
        alpha[b] = isoAirAbsorptionDbPerM(kBandCenterHz[b], tempC, hum);
        out.airAbsDbPerM[b] = alpha[b];
    }
    const float cAir = airSoundSpeed(tempC);
    const float cWater = underwaterSoundSpeed(tempC, 35.0f, depth);
    const float speed = underwater ? cWater : cAir;
    out.speedOfSound = speed;
    out.pressureGain = underwater ? 2.0f : 1.0f; // +6 dB pressure doubling into water

    const int nSrc = std::clamp(scene.surfSourceCount,0,kMaxSurfSrc);
    for (int i=0; i<nSrc; ++i) {
        const auto& src = scene.surfSources[i];
        if (!std::isfinite(src.x+src.y+src.z+src.strength+src.activity)) return false;
    }
    const float norm = 0.85f/std::sqrt(float(std::max(1,nSrc)));

    // Evaluate extinction locally, then integrate it. Averaging radii before
    // evaluating resonance would turn two different plumes into a third one.
    const float beta = 0.00015f+0.0012f*clampf(scene.foam,0,1.5f);
    constexpr float seaRadius = 0.0008f;
    const float seaN = beta / ((4.0f/3.0f)*kPi*seaRadius*seaRadius*seaRadius);
    auto extinction = [&](const SurfWater& w, float sampleDepth, float (&outBands)[kBands]) {
        const float weight = w.weight();
        const float a = weight>0 ? w.radiusM() : 0;
        const float n = a>0 ? std::min(1e14f,w.coverage*w.submergedPerM2/std::max(w.depthM,0.01f)) : 0;
        for (int b=0; b<kBands; ++b) {
            const float hz = kBandCenterHz[b];
            // Limit the bulk approximation in very dense, strongly scattering foam.
            const float measured = n>0 ? std::min(2.0f,bubbleExtinctionNpPerM(hz,a,n,sampleDepth,cWater)) : 0;
            const float sea = weight<1 ? std::min(2.0f,bubbleExtinctionNpPerM(hz,seaRadius,seaN,sampleDepth,cWater)) : 0;
            outBands[b] = (1-weight)*sea+weight*measured;
        }
    };
    if (underwater) extinction(scene.listenerWater,depth,out.bubbleExtinction);
    auto agitation = [](const SurfWater& w) {
        const float rms = std::sqrt((2.f/3)*w.tkeM2S2);
        return rms/(rms+0.18f);
    };
    auto bubbleRate = [&](const SurfWater& w) {
        if (w.weight()==0 || w.radiusM()==0) return 0.0f;
        const float plume = w.submergedPerM2/(w.submergedPerM2+1e6f);
        return w.confidence*(2+6*agitation(w))*std::sqrt(w.coverage)*plume;
    };

    const float sigmaEta = std::max(scene.waveRmsHeight, 0.0f);
    float directEnergy[kBands]{};

    auto bounceVisible = [&](float x, float y, float z, const SurfSource& src) {
        return segmentVisible(scene, lx, ly, lz, x, y, z, 0.0f) &&
               segmentVisible(scene, x, y, z, src.x, src.y, src.z, 0.0f);
    };
    float activitySum = 0, totalPower = 0, offshorePower = 0;
    auto addSurfSource = [&](const SurfSource& src) {
        if (out.surfCount >= kMaxSurfSrc) return;
        float dx = src.x - lx, dy = src.y - ly, dz = src.z - lz;
        float dist = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (!(dist<=350)) return;
        float hx = dx * rgtX + dz * rgtZ;
        float hf = dx * fwdX + dz * fwdZ;
        float az = std::atan2(hx, hf);
        float horiz = std::sqrt(dx * dx + dz * dz);
        float el = std::atan2(dy, std::max(horiz, 0.01f));

        // A finite patch overhead or directly underfoot has no unique
        // bearing. Ease to diffuse, centred sound at the patch centre.
        const float bearing = surfWaterEdgeWeight(horiz/0.6f);
        float itd = bearing*hrtfItdSeconds(az,speed);
        float hrtfL[kBands], hrtfR[kBands];
        hrtfEarBandGains(az,el,speed,hrtfL,hrtfR);
        for (int b=0; b<kBands; ++b) {
            hrtfL[b] = 1+ (hrtfL[b]-1)*bearing;
            hrtfR[b] = 1+ (hrtfR[b]-1)*bearing;
        }

        float diff[kBands];
        occlusionBandGains(scene, lx, ly, lz, src.x, src.y, src.z, speed, diff);
        float strength = std::max(0.0f, src.strength);
        float spread = 12.0f / (12.0f + dist);

        PropSurf ps;
        ps.strength = strength;
        ps.dirRight = hx/std::max(dist,0.6f);
        ps.dirFwd = hf/std::max(dist,0.6f);
        ps.dirUp = dy/std::max(dist,0.6f);
        const auto& w = src.water;
        const float measured = w.weight();
        const float audible = strength*spread*diff[2];
        totalPower += audible*audible;
        offshorePower += audible*audible*(1-measured);
        float sourceActivity = std::max(src.activity,0.0f);
        float low = 1, high = 1;
        if (measured>0) {
            out.measuredWater = true;
            const float agitationRms = agitation(w);
            const float fizz = w.surfacePerM2/(w.surfacePerM2+1e5f);
            const float area = std::sqrt(w.coverage);
            low += measured*(-0.30f+area*0.70f*agitationRms);
            high += measured*(-0.45f+area*(0.60f*fizz+0.35f*agitationRms));
            const float local = area*(0.6f*agitationRms+0.4f*fizz);
            sourceActivity = measured*local;
            ps.popRateHz = measured*(3+12*agitationRms)*area*fizz;
            ps.bubbleRadiusM = w.radiusM();
            ps.bubbleRateHz = bubbleRate(w);
            ps.breakerRateHz = measured*0.40f*local*agitationRms;
            ps.breakerStrength = 0.35f+1.4f*local;
            ps.eventGain = saturate01(audible);
        } else if (w.valid()) {
            sourceActivity = 0;
        }
        auto sourceBand = [=](int b) { return low+(high-low)*float(b)/float(kBands-1); };
        if (sourceActivity > 0) {
            float activity = saturate01(sourceActivity*norm*audible);
            out.eventPan += ps.dirRight * activity;
            activitySum += activity;
            out.eventActivity = std::max(out.eventActivity, activity);
        }
        if (!underwater) {
            for (int b = 0; b < kBands; ++b) {
                float air = std::pow(10.0f, -alpha[b] * dist / 20.0f);
                float base = norm * strength * spread * air * diff[b] * sourceBand(b);
                ps.gain[0][b] = base * hrtfL[b];
                ps.gain[1][b] = base * hrtfR[b];
                directEnergy[b] += ps.gain[0][b] * ps.gain[0][b] + ps.gain[1][b] * ps.gain[1][b];
            }
            ps.delayL = dist / cAir + 0.5f * itd;
            ps.delayR = dist / cAir - 0.5f * itd;
        } else {
            // Surface emitter heard through the water column: Snell cone, +6 dB pressure
            // doubling, bubble-layer extinction, faster c_w and bottom bounce tap.
            float cone = 0.12f + 0.88f / (1.0f + (horiz / (1.13f * std::max(depth, 0.05f))) *
                                               (horiz / (1.13f * std::max(depth, 0.05f))));
            const float waterPath = std::hypot(horiz,depth);
            float groundY = terrainAt(scene,lx,lz);
            if (groundY > scene.seaLevel-0.2f) groundY = scene.seaLevel-std::max(3.0f,depth*2);
            const float bedDepth = std::max(depth,scene.seaLevel-groundY);
            const float vdiff = 2*bedDepth-depth;
            const float bPath = std::hypot(horiz,vdiff);
            float bottomLoss[kBands]{};
            // Keep a fixed number of intervals as the listener moves. Adjacent
            // distances therefore sample almost identical water columns.
            const int steps = scene.waterAt ? kPlumeSegments : 1;
            float lastDirect[kBands], lastBottom[kBands];
            for (int b=0; b<kBands; ++b)
                lastDirect[b] = lastBottom[b] = out.bubbleExtinction[b];
            for (int i=1; i<=steps; ++i) {
                const float t = float(i)/steps;
                const SurfWater patch = i==steps ? src.water :
                    scene.waterAt(scene.waterUser,lx+t*dx,lz+t*dz);
                const float rayDepth = depth*(1-t);
                const float bounceDepth = bedDepth-std::abs(bedDepth-depth-t*vdiff);
                float direct[kBands], bottom[kBands];
                extinction(patch,rayDepth,direct);
                extinction(patch,bounceDepth,bottom);
                for (int b=0; b<kBands; ++b) {
                    ps.bubbleLossNp[b] += (0.5f*waterPath/steps)*(lastDirect[b]+direct[b]);
                    bottomLoss[b] += (0.5f*bPath/steps)*(lastBottom[b]+bottom[b]);
                    lastDirect[b] = direct[b];
                    lastBottom[b] = bottom[b];
                }

                // One source patch and one path's worth of distributed plume.
                // The interior quadrature weights prevent a denser sampling
                // grid from creating more audible events. Arrival times and
                // screening use only the water already crossed by this ray.
                const float rate = i==steps ? ps.bubbleRateHz : bubbleRate(patch)/steps;
                if (!(rate>0 && strength>0)) continue;
                const float radius = patch.radiusM();
                const float emitterDepth = std::min(80.0f,0.5f*patch.depthM);
                const float f0 = minnaertFreq(radius,emitterDepth);
                if (f0>26000) continue;
                const float distance = std::hypot(horiz*t,depth-emitterDepth);
                const float side = clampf(hx*t/std::max(distance,0.05f),-1,1);
                const float itdBubble = hrtfItdSeconds(std::asin(side),cWater);
                int band = 0;
                while (band<kBands-2 && f0>kBandCenterHz[band+1]) ++band;
                const float frac = saturate01((f0-kBandCenterHz[band])/
                    (kBandCenterHz[band+1]-kBandCenterHz[band]));
                const float loss = (1-frac)*ps.bubbleLossNp[band]+frac*ps.bubbleLossNp[band+1];
                const float screen = (1-frac)*diff[band]+frac*diff[band+1];
                const float amplitude = norm*strength*screen*std::exp(-loss)*(12/(12+distance));
                if (amplitude<1e-5f) continue;
                auto& p = out.plumes[out.plumeCount];
                p.cumulativeHz = rate+(out.plumeCount ? out.plumes[out.plumeCount-1].cumulativeHz : 0);
                ++out.plumeCount;
                p.radiusM = radius;
                p.depthM = emitterDepth;
                p.delayL = std::max(0.0f,distance/cWater+0.5f*itdBubble);
                p.delayR = std::max(0.0f,distance/cWater-0.5f*itdBubble);
                equalPowerPan(side,p.gainL,p.gainR);
                p.gainL *= amplitude;
                p.gainR *= amplitude;
            }
            for (int b = 0; b < kBands; ++b) {
                float att = std::exp(-ps.bubbleLossNp[b]);
                float base = norm * strength * cone * out.pressureGain * (10.0f / (10.0f + waterPath))
                           * att * diff[b] * sourceBand(b);
                ps.gain[0][b] = base * hrtfL[b];
                ps.gain[1][b] = base * hrtfR[b];
                directEnergy[b] += ps.gain[0][b] * ps.gain[0][b] + ps.gain[1][b] * ps.gain[1][b];
            }
            ps.delayL = waterPath / cWater + 0.5f * itd;
            ps.delayR = waterPath / cWater - 0.5f * itd;
            // bottom reflection path (image source across bottom sediment impedance)
            float rBot = underwaterBottomReflection(1800.0f, 1650.0f, 1025.0f, cWater);
            float gl[kBands], gr[kBands];
            for (int b = 0; b < kBands; ++b) {
                float att = std::exp(-bottomLoss[b]);
                float rb = rBot * (1.0f - 0.10f * (float)b); // sediment absorbs highs slightly
                float base = norm * strength * cone * out.pressureGain * (10.0f / (10.0f + bPath))
                           * att * rb * sourceBand(b);
                gl[b] = base * hrtfL[b];
                gr[b] = base * hrtfR[b];
            }
            float t = (bedDepth-depth) / std::max(0.001f,vdiff);
            if (t > 0 && t < 1 && bounceVisible(lx+dx*t, groundY, lz+dz*t, src))
                addTap(out, bPath / cWater + 0.5f * itd, bPath / cWater - 0.5f * itd, gl, gr);
        }
        out.surf[out.surfCount++] = ps;
    };
    for (int i = 0; i < nSrc; ++i) addSurfSource(scene.surfSources[i]);
    if (activitySum > 0) out.eventPan /= activitySum;
    if (totalPower>0) out.offshoreMix = saturate01(offshorePower/totalPower);

    if (underwater) {
        // Pressure-release surface + impedance bottom give a short underwater reverberant field.
        float surfR = underwaterSurfaceReflection();
        float bottomR = underwaterBottomReflection(1800.0f, 1650.0f, 1025.0f, cWater);
        float dbar = std::max(4.0f, 2.0f * depth + 8.0f);
        for (int b = 0; b < kBands; ++b) {
            float meanR2 = clampf(0.45f * bottomR * bottomR + 0.12f * (surfR * surfR), 0.05f, 0.9f);
            float alphaNp = alpha[b] * kLn10Over20;
            float lnR2 = -std::log(meanR2);
            float rt = 13.8155f / (cWater * (2.0f * alphaNp + lnR2 / dbar));
            out.rt60Bands[b] = clampf(rt, 0.20f, 1.8f);
            float att = std::exp(-out.bubbleExtinction[b] * std::min(depth, 3.0f));
            out.wetGainBands[b] = clampf(0.03f + 0.18f * att, 0.0f, 0.22f);
        }
        out.meanReflect = 0.3f;
        return true;
    }

    // ---- deterministic image-source reflections (water plane + locally flat ground)
    for (int i = 0; i < nSrc; ++i) {
        const SurfSource& src = scene.surfSources[i];
        float strength = std::max(0.0f, src.strength);
        float ax = src.x - lx, az = src.z - lz;
        float horiz = std::sqrt(ax * ax + az * az);
        if (horiz < 0.05f) continue;

        // water mirror (air side only)
        if (ly > scene.seaLevel + 0.02f) {
            float my = 2.0f * scene.seaLevel - src.y;
            float denom = my - ly;
            if (denom < -1e-4f) {
                float t = (scene.seaLevel - ly) / denom;
                if (t > 0.0f && t < 1.0f) {
                    float bx = lx + (src.x - lx) * t;
                    float bz = lz + (src.z - lz) * t;
                    if (terrainAt(scene, bx, bz) < scene.seaLevel - 0.02f &&
                        bounceVisible(bx,scene.seaLevel,bz,src)) {
                        float pLen = std::sqrt(horiz * horiz + (my - ly) * (my - ly));
                        float cosInc = std::fabs(scene.seaLevel - ly) /
                                       std::max(0.05f, std::sqrt((bx - lx) * (bx - lx) + (bz - lz) * (bz - lz) +
                                                                 (scene.seaLevel - ly) * (scene.seaLevel - ly)));
                        float R[kBands];
                        surfaceReflectionBands(SurfaceKind::Water, kBandCenterHz, cosInc, 1.0f, sigmaEta, R);
                        float hx = bx - lx, hz = bz - lz;
                        float azm = std::atan2(hx * rgtX + hz * rgtZ, hx * fwdX + hz * fwdZ);
                        float elv = std::atan2(scene.seaLevel - ly, std::max(std::sqrt(hx * hx + hz * hz), 0.05f));
                        float itd = hrtfItdSeconds(azm, speed);
                        float hl[kBands], hr[kBands];
                        hrtfEarBandGains(azm, elv, speed, hl, hr);
                        float gl[kBands], gr[kBands];
                        for (int b = 0; b < kBands; ++b) {
                            float air = std::pow(10.0f, -alpha[b] * pLen / 20.0f);
                            float base = norm * strength * 0.85f * (12.0f / (12.0f + pLen)) * R[b] * air;
                            gl[b] = base * hl[b];
                            gr[b] = base * hr[b];
                        }
                        addTap(out, pLen / cAir + 0.5f * itd, pLen / cAir - 0.5f * itd, gl, gr);
                    }
                }
            }
        }

        // ground mirror (only when local terrain is approximately planar)
        if (scene.heightAt && ly > scene.seaLevel + 0.05f) {
            float hL = terrainAt(scene, lx, lz);
            float hS = terrainAt(scene, src.x, src.z);
            float hM = terrainAt(scene, lx + ax * 0.5f, lz + az * 0.5f);
            if (hL > scene.seaLevel + 0.03f &&
                std::fabs(hL - hS) < 0.35f &&
                std::fabs(hM - 0.5f * (hL + hS)) < 0.35f) {
                float planeY = 0.5f * (hL + hS);
                float my = 2.0f * planeY - src.y;
                float denom = my - ly;
                if (ly > planeY + 0.05f && src.y > planeY + 0.05f && denom < -1e-4f) {
                    float t = (planeY - ly) / denom;
                    if (t > 0.0f && t < 1.0f) {
                        float bx = lx + (src.x - lx) * t;
                        float bz = lz + (src.z - lz) * t;
                        float bg = terrainAt(scene, bx, bz);
                        if (std::fabs(bg - planeY) < 0.35f && bg > scene.seaLevel + 0.02f &&
                            bounceVisible(bx,bg,bz,src)) {
                            SceneHit bounce;
                            bounce.px = bx; bounce.py = bg; bounce.pz = bz;
                            bounce.nx = 0; bounce.ny = 1; bounce.nz = 0;
                            bounce.water = false; bounce.obstacle = false;
                            bounce.slope = 0.0f;
                            float cosInc = std::min(1.0f, std::fabs(ly - planeY) /
                                std::max(0.05f, std::sqrt((bx - lx) * (bx - lx) + (bz - lz) * (bz - lz) +
                                                          (ly - planeY) * (ly - planeY))));
                            float R[kBands];
                            reflectionBandsAt(scene, bounce, cosInc, R);
                            float pLen = std::sqrt(horiz * horiz + (my - ly) * (my - ly));
                            float hx = bx - lx, hz = bz - lz;
                            float azm = std::atan2(hx * rgtX + hz * rgtZ, hx * fwdX + hz * fwdZ);
                            float elv = std::atan2(planeY - ly, std::max(std::sqrt(hx * hx + hz * hz), 0.05f));
                            float itd = hrtfItdSeconds(azm, speed);
                            float hl[kBands], hr[kBands];
                            hrtfEarBandGains(azm, elv, speed, hl, hr);
                            float gl[kBands], gr[kBands];
                            for (int b = 0; b < kBands; ++b) {
                                float air = std::pow(10.0f, -alpha[b] * pLen / 20.0f);
                                float base = norm * strength * 0.70f * (12.0f / (12.0f + pLen)) * R[b] * air;
                                gl[b] = base * hl[b];
                                gr[b] = base * hr[b];
                            }
                            addTap(out, pLen / cAir + 0.5f * itd, pLen / cAir - 0.5f * itd, gl, gr);
                        }
                    }
                }
            }
        }
    }

    // ---- 2-bounce deterministic reverse ray tracing for early taps + diffuse late field
    const int nRays = 96;
    float reflSum[kBands]{};
    float lateE[kBands]{};
    int reflHits = 0;
    float pathSum = 0.0f;
    int pathCount = 0;
    float tapScale = 0.75f;

    for (int ri = 0; ri < nRays; ++ri) {
        float u = (float)ri + 0.5f;
        float phi = std::acos(1.0f - 2.0f * u / (float)nRays);
        float theta = 2.39996323f * (float)ri;
        float dx = std::sin(phi) * std::cos(theta);
        float dy = std::cos(phi);
        float dz = std::sin(phi) * std::sin(theta);
        if (dy < -0.45f) dy = -0.45f;
        float dl = std::sqrt(dx * dx + dy * dy + dz * dz);
        dx /= dl; dy /= dl; dz /= dl;

        SceneHit h1 = traceSceneRay(scene, lx, ly, lz, dx, dy, dz, 90.0f);
        if (!h1.hit) continue;
        float cos1 = clampf(std::fabs(dx * h1.nx + dy * h1.ny + dz * h1.nz), 0.08f, 1.0f);
        float R1[kBands];
        reflectionBandsAt(scene, h1, cos1, R1);
        for (int b = 0; b < kBands; ++b) {
            reflSum[b] += R1[b] * R1[b];
            lateE[b] += (R1[b] * R1[b]) / (1.0f + h1.t * 0.04f);
        }
        reflHits++;
        pathSum += h1.t; pathCount++;

        float dn = dx * h1.nx + dy * h1.ny + dz * h1.nz;
        float r1x = dx - 2.0f * dn * h1.nx;
        float r1y = dy - 2.0f * dn * h1.ny;
        float r1z = dz - 2.0f * dn * h1.nz;

        // arrival HRTF for first hit direction
        float arrX = h1.px - lx, arrY = h1.py - ly, arrZ = h1.pz - lz;
        float az1 = std::atan2((arrX * rgtX + arrZ * rgtZ), (arrX * fwdX + arrZ * fwdZ));
        float el1 = std::atan2(arrY, std::max(std::sqrt(arrX * arrX + arrZ * arrZ), 0.05f));
        float itd1 = hrtfItdSeconds(az1, speed);
        float hl1[kBands], hr1[kBands];
        hrtfEarBandGains(az1, el1, speed, hl1, hr1);

        // NEE to each shoreline source from hit 1
        for (int s = 0; s < nSrc; ++s) {
            const SurfSource& src = scene.surfSources[s];
            float psx = src.x - h1.px, psy = src.y - h1.py, psz = src.z - h1.pz;
            float psd = std::sqrt(psx * psx + psy * psy + psz * psz);
            if (psd < 0.5f || psd > 160.0f) continue;
            float cosA = (r1x * psx + r1y * psy + r1z * psz) / psd;
            if (cosA < 0.22f) continue;
            if (!segmentVisible(scene, h1.px + h1.nx * 0.08f, h1.py + h1.ny * 0.08f,
                                h1.pz + h1.nz * 0.08f, src.x, src.y + 0.05f, src.z)) continue;
            float pathLen = h1.t + psd;
            if (pathLen > 0.85f * cAir) continue;
            float strength = std::max(0.0f, src.strength);
            float gl[kBands], gr[kBands];
            for (int b = 0; b < kBands; ++b) {
                float air = std::pow(10.0f, -alpha[b] * pathLen / 20.0f);
                float base = tapScale * norm * strength * (12.0f / (12.0f + pathLen))
                           * R1[b] * air * (0.35f + 0.65f * cosA);
                gl[b] = base * hl1[b];
                gr[b] = base * hr1[b];
            }
            addTap(out, pathLen / cAir + 0.5f * itd1, pathLen / cAir - 0.5f * itd1, gl, gr);
        }

        // second bounce
        float ox2 = h1.px + h1.nx * 0.06f, oy2 = h1.py + h1.ny * 0.06f, oz2 = h1.pz + h1.nz * 0.06f;
        float remain = 90.0f - h1.t;
        if (remain < 1.0f) continue;
        SceneHit h2 = traceSceneRay(scene, ox2, oy2, oz2, r1x, r1y, r1z, remain);
        if (!h2.hit) continue;
        float cos2 = clampf(std::fabs(r1x * h2.nx + r1y * h2.ny + r1z * h2.nz), 0.08f, 1.0f);
        float R2[kBands];
        reflectionBandsAt(scene, h2, cos2, R2);
        for (int b = 0; b < kBands; ++b) {
            reflSum[b] += R1[b] * R1[b] * R2[b] * R2[b];
            lateE[b] += (R1[b] * R1[b] * R2[b] * R2[b]) / (1.0f + (h1.t + h2.t) * 0.035f);
        }
        reflHits++;
        pathSum += h1.t + h2.t; pathCount++;

        float dn2 = r1x * h2.nx + r1y * h2.ny + r1z * h2.nz;
        float r2x = r1x - 2.0f * dn2 * h2.nx;
        float r2y = r1y - 2.0f * dn2 * h2.ny;
        float r2z = r1z - 2.0f * dn2 * h2.nz;

        float arr2X = h2.px - lx, arr2Y = h2.py - ly, arr2Z = h2.pz - lz;
        float az2 = std::atan2((arr2X * rgtX + arr2Z * rgtZ), (arr2X * fwdX + arr2Z * fwdZ));
        float el2 = std::atan2(arr2Y, std::max(std::sqrt(arr2X * arr2X + arr2Z * arr2Z), 0.05f));
        float itd2 = hrtfItdSeconds(az2, speed);
        float hl2[kBands], hr2[kBands];
        hrtfEarBandGains(az2, el2, speed, hl2, hr2);

        for (int s = 0; s < nSrc; ++s) {
            const SurfSource& src = scene.surfSources[s];
            float psx = src.x - h2.px, psy = src.y - h2.py, psz = src.z - h2.pz;
            float psd = std::sqrt(psx * psx + psy * psy + psz * psz);
            if (psd < 0.5f || psd > 160.0f) continue;
            float cosA = (r2x * psx + r2y * psy + r2z * psz) / psd;
            if (cosA < 0.28f) continue;
            if (!segmentVisible(scene, h2.px + h2.nx * 0.08f, h2.py + h2.ny * 0.08f,
                                h2.pz + h2.nz * 0.08f, src.x, src.y + 0.05f, src.z)) continue;
            float pathLen = h1.t + h2.t + psd;
            if (pathLen > 0.85f * cAir) continue;
            float strength = std::max(0.0f, src.strength);
            float gl[kBands], gr[kBands];
            for (int b = 0; b < kBands; ++b) {
                float air = std::pow(10.0f, -alpha[b] * pathLen / 20.0f);
                float base = tapScale * 0.75f * norm * strength * (12.0f / (12.0f + pathLen))
                           * R1[b] * R2[b] * air * (0.35f + 0.65f * cosA);
                gl[b] = base * hl2[b];
                gr[b] = base * hr2[b];
            }
            addTap(out, pathLen / cAir + 0.5f * itd2, pathLen / cAir - 0.5f * itd2, gl, gr);
        }
    }

    if (reflHits > 0) {
        float dbar = clampf(pathSum / (float)std::max(1, pathCount), 4.0f, 80.0f);
        float meanR = 0.0f;
        for (int b = 0; b < kBands; ++b) {
            float meanR2 = clampf(reflSum[b] / (float)reflHits, 0.02f, 0.98f);
            meanR += std::sqrt(meanR2);
            float alphaNp = alpha[b] * kLn10Over20;
            float lnR2 = -std::log(meanR2);
            float rt = 13.8155f / (speed * (2.0f * alphaNp + lnR2 / dbar));
            out.rt60Bands[b] = clampf(rt, 0.18f, 2.6f);
            float eAvg = lateE[b] / (float)nRays;
            out.wetGainBands[b] = clampf(0.01f + 0.32f * eAvg, 0.0f, 0.24f);
        }
        out.meanReflect = clampf(meanR / (float)kBands, 0.0f, 1.0f);
    } else {
        for (int b = 0; b < kBands; ++b) {
            out.rt60Bands[b] = 0.35f;
            out.wetGainBands[b] = 0.0f;
        }
        out.meanReflect = 0.1f;
    }
    (void)directEnergy;
    return true;
}

} // namespace acoustics

ContactSound localContact(const AcousticScene& scene,const ContactSource& src,
                          V3 listener,V3 right,float airC){
    V3 v=src.point-listener;
    const float distance=length(v);
    if(!(distance<=512) || !std::isfinite(airC)) return {};
    ContactSound out{src.material,src.workJ,src.sizeM,src.wetness,distance};
    out.pan=distance>1e-5f ? std::clamp(dot(v,right)/distance,-1.f,1.f) : 0;
    out.soundSpeedMps=scene.listenerDepthM>0 && src.point.y<scene.seaLevel ?
                      acoustics::kSpeedOfSoundWater : acoustics::airSoundSpeed(airC);
    float gains[acoustics::kBands];
    acoustics::occlusionBandGains(scene,listener.x,listener.y,listener.z,
                                 src.point.x,src.point.y,src.point.z,out.soundSpeedMps,gains);
    out.occlusion=1-std::clamp((gains[1]+gains[2])*0.5f,0.f,1.f);
    return out;
}
} // namespace tl
