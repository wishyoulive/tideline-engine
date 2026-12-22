// Particle simulation (compute): airborne dust/salt, saltating sand grains, surf spray/mist.
#include "common.slang"

[[vk::binding(1, 0)]] RWStructuredBuffer<Particle> parts;
[[vk::binding(2, 0)]] Texture2D<float> heightTex;
[[vk::binding(3, 0)]] SamplerState sampClamp;

float randHash(uint i, uint k) { return hashUf(i * 747796405u + k * 2891336453u + 12345u); }

// Note: Slang duplicate UBO binding in common.slang (u at binding 0) would collide; we use u2 only.
// (common.slang declares `u` at binding 0, so we simply use u in this file — kept consistent.)

[shader("compute")]
[numthreads(256, 1, 1)]
void particles_sim_main(uint3 id : SV_DispatchThreadID) {
    uint i = id.x;
    uint count = uint(u.p8.x);
    if (i >= count) return;
    float dt = clamp(u.p1.y, 0.0, 0.05);
    float t = u.p1.x;
    float sea = u.p1.z;
    float windSpeed = u.p1.w;
    float3 cam = u.camPosTime.xyz;
    Particle p = parts[i];
    float type = p.velType.w;
    float3 pos = p.posSize.xyz;
    float3 vel = p.velType.xyz;
    float size = p.posSize.w;
    uint seed = i * 2654435761u;

    if (type < 0.5) {
        // ---------- airborne dust / salt motes: wind + curl-ish turbulence + slow settling
        float2 wdir = normalize(float2(sin(0.7), -0.72));
        float3 wind = float3(wdir.x, 0.0, wdir.y) * (0.6 + 0.65 * windSpeed);
        // turbulence from smooth 3D noise (finite-diff gives a swirl)
        float3 tp = pos * 0.16 + float3(0.0, -t * 0.09, t * 0.04);
        float3 nv;
        nv.x = fbm3(tp + float3(0.0, 1.7, 0.0), 2, 811u);
        nv.y = fbm3(tp + float3(3.1, 0.0, 0.0), 2, 812u);
        nv.z = fbm3(tp + float3(0.0, 0.0, 5.3), 2, 813u);
        float3 turb = (nv - 0.5) * 1.6 * (0.5 + 0.4 * windSpeed);
        float3 target = wind + turb;
        vel += (target - vel) * clamp(dt * 1.6, 0.0, 1.0);
        vel.y -= 0.05 * dt; // very slow settling for fine dust
        pos += vel * dt;
        // respawn / wrap around camera box
        float R = 26.0;
        float3 rel = pos - cam;
        if (rel.x > R) pos.x -= 2.0 * R; else if (rel.x < -R) pos.x += 2.0 * R;
        if (rel.z > R) pos.z -= 2.0 * R; else if (rel.z < -R) pos.z += 2.0 * R;
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        float top = bed + 13.0;
        float bottom = bed + 0.02;
        if (pos.y > top) { pos.y = bottom + randHash(i, uint(t * 3.0) + 11u) * 3.0; pos.x = cam.x + (randHash(i, 21u) - 0.5) * 2.0 * R; pos.z = cam.z + (randHash(i, 22u) - 0.5) * 2.0 * R; vel = float3(0,0,0); }
        if (pos.y < bottom) { pos.y = top - randHash(i, uint(t * 5.0) + 31u) * 4.0; vel = float3(0,0,0); }
    } else if (type < 1.5) {
        // ---------- saltating sand grains: ballistic hops + wind push near the ground
        float2 wdir = normalize(float2(sin(0.7), -0.72));
        float3 wind = float3(wdir.x, 0.0, wdir.y) * (1.0 + 0.9 * windSpeed);
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        vel += float3(wind.x * 2.8, -GRAV * 1.4, wind.z * 2.8) * dt;
        pos += vel * dt;
        if (pos.y < bed + 0.015) {
            pos.y = bed + 0.015;
            // bounce: lift with wind-driven saltation
            float hop = 0.25 + 0.7 * randHash(i, uint(t * 12.0) + 7u);
            vel.y = abs(vel.y) * 0.32 + hop * (0.5 + 0.4 * windSpeed);
            vel.x = vel.x * 0.55 + wind.x * 1.2;
            vel.z = vel.z * 0.55 + wind.z * 1.2;
            // keep near camera
            float3 rel = pos - cam;
            if (length(rel.xz) > 24.0 && randHash(i, uint(t) + 3u) < 0.25) {
                pos = cam + float3((randHash(i, 4u) - 0.5) * 36.0, 0.0, (randHash(i, 5u) - 0.5) * 36.0);
                pos.y = heightSample(heightTex, sampClamp, pos.xz) + 0.05;
                vel = float3(wind.x * 0.4, 0.4, wind.z * 0.4);
            } else if (abs(rel.x) > 22.0 || abs(rel.z) > 22.0) {
                pos = cam + float3((randHash(i, uint(t * 2.0) + 14u) - 0.5) * 38.0, 0.0, (randHash(i, uint(t * 2.0) + 15u) - 0.5) * 38.0);
                pos.y = heightSample(heightTex, sampClamp, pos.xz) + 0.03;
            }
        }
    } else {
        // ---------- surf spray / mist: born at the moving swash edge, carried by wind, short life
        float age = p.posSize.w; // reuse? no: size holds world size; use seed-derived life
        float2 wdir = normalize(float2(sin(0.7), -0.72));
        float3 wind = float3(wdir.x, 0.15, wdir.y) * (1.0 + 0.8 * windSpeed);
        vel += (wind * 0.6 - vel) * clamp(dt * 0.9, 0.0, 1.0) + float3(0.0, 0.35, 0.0) * dt;
        float swirl = fbm3(pos * 0.6 + float3(0.0, t * 0.5, 0.0), 2, 821u) - 0.5;
        vel.x += swirl * 1.2 * dt; vel.z -= swirl * 0.8 * dt;
        pos += vel * dt;
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        // lifetime check: high above ground / far away / survived long -> respawn near surf edge
        float lifeRand = randHash(i, 202u);
        float3 rel = pos - cam;
        bool dead = (pos.y < bed + 0.02) || (pos.y > bed + 9.0) || (length(rel.xz) > 30.0) ||
                    (randHash(i, uint(floor(t * 1.5)) + 19u) < 0.035 * (1.0 + 4.0 * lifeRand));
        if (dead) {
            float x = cam.x + (randHash(i, uint(floor(t * 3.0)) + 41u) - 0.5) * 46.0;
            float sz = shoreZ(x);
            float ph = 0.56 * t - 0.046 * x + 0.75 * sin(x * 0.062 + 1.1) + 0.35 * sin(x * 0.021 + 0.3);
            float surge = pow(max(sin(ph), 0.0), 1.6);
            float z = sz + 0.4 + 4.6 * surge * randHash(i, uint(floor(t * 2.0)) + 42u);
            bed = heightSample(heightTex, sampClamp, float2(x, z));
            pos = float3(x, max(bed, sea) + 0.08 + randHash(i, 43u) * 0.65, z);
            vel = float3((randHash(i, 44u) - 0.5) * 1.5, 0.9 + randHash(i, 45u) * 2.0, 0.4 + randHash(i, 46u) * 1.0);
            size = 0.008 + randHash(i, 47u) * 0.028;
        }
    }
    p.posSize = float4(pos, size);
    p.velType = float4(vel, type);
    parts[i] = p;
}
