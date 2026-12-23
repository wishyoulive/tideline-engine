// Particle simulation (compute): wind-blown saltating sand grains (types 0/1),
// breaking-wave spray droplets emitted from the actual swash state (type 2),
// and wading/footstep splash droplets (type 3). No ambient floating "dust motes".
#include "common.slang"

[[vk::binding(1, 0)]] RWStructuredBuffer<Particle> parts;
[[vk::binding(2, 0)]] Texture2D<float> heightTex;
[[vk::binding(3, 0)]] SamplerState sampClamp;
[[vk::binding(4, 0)]] Texture2D<float4> swashTex;
[[vk::binding(5, 0)]] Texture2D<float4> bedTex;

float randHash(uint i, uint k) { return hashUf(i * 747796405u + k * 2891336453u + 12345u); }

// Swash state at world xz (bed height, water depth h, depth-averaged velocity, foam concentration).
void simWaterAt(float2 xz, out float bed, out float h, out float2 vel, out float foam) {
    bed = heightSample(heightTex, sampClamp, xz);
    float inside;
    float4 sw = swashSample(swashTex, xz, inside);
    h = inside > 0.5 ? max(sw.r, 0.0) : 0.0;
    vel = h > 1e-3 ? float2(sw.g, sw.b) / h : float2(0.0, 0.0);
    foam = inside > 0.5 ? max(sw.a, 0.0) : 0.0;
}

[shader("compute")]
[numthreads(256, 1, 1)]
void particles_sim_main(uint3 id : SV_DispatchThreadID) {
    uint i = id.x;
    uint count = uint(u.p8.x);
    if (i >= count) return;
    float dt = clamp(u.p1.y, 0.0, 0.05);
    if (dt <= 0.0) return;
    float t = u.p1.x;
    float sea = u.p1.z;
    float windSpeed = u.p1.w;
    // Natural gust modulation (two incommensurate frequencies) so transport pulses instead of
    // blowing as a steady sheet.
    float gust = 1.0 + 0.30 * sin(t * 0.55) + 0.16 * sin(t * 1.37 + 1.2);
    float2 wdir = normalize(u.p12.xy + float2(1e-4, 0.0));
    float3 wind3 = float3(wdir.x, 0.0, wdir.y) * windSpeed * gust;
    float3 cam = u.camPosTime.xyz;
    float3 footPos = u.p10.xyz;
    float footSpeed = u.p10.w;
    float3 footVel = u.p11.xyz;
    float footImpulse = u.p11.w;

    Particle p = parts[i];
    float type = p.velType.w;
    float3 pos = p.posSize.xyz;
    float3 vel = p.velType.xyz;
    float size = p.posSize.w;
    uint seed = i * 2654435761u;

    if (type < 0.5) {
        // ---------- fine wind-lifted sand grains: stay in the boundary layer, gravity + drag
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        float2 swVel; float swFoam; float h;
        simWaterAt(pos.xz, bed, h, swVel, swFoam);
        bool submerged = (h > 0.008) || (bed < sea - 0.04);
        float alt = max(pos.y - bed, 0.002);
        // logarithmic-ish wind shear: weak right at the bed, approaching wind speed by ~0.4 m
        float shear = clamp(log(alt / 0.003) / log(0.45 / 0.003), 0.05, 1.4);
        float3 target = wind3 * (0.30 + 0.75 * shear);
        vel += (target - vel) * clamp(dt * 2.6, 0.0, 1.0);
        vel.y -= gravAccel() * dt;
        pos += vel * dt;
        if (pos.y <= bed + 0.002) {
            pos.y = bed + 0.002;
            float r = randHash(i, uint(t * 9.0) + 13u);
            vel.y = 0.05 + 0.35 * r * max(windSpeed, 0.2);
            vel.x = wind3.x * (0.25 + 0.25 * r);
            vel.z = wind3.z * (0.25 + 0.25 * r);
        }
        // respawn if it drifted off the dry beach, too high, or wind died
        float inW; float4 bdW = swashSample(bedTex, pos.xz, inW);
        float wetS = inW > 0.5 ? clamp(bdW.r, 0.0, 1.0) : 0.0;
        float liftThresh = 3.0 + 4.5 * wetS;   // damp/cohesive sand raises the entrainment threshold
        bool off = (length(pos.xz - cam.xz) > 20.0) || (alt > 0.45) || submerged || (windSpeed * gust < liftThresh) ||
                   (pos.x < -127.0 || pos.x > 127.0 || pos.z < -70.0 || pos.z > 86.0);
        if (off) {
            float x = cam.x + (randHash(i, uint(t * 2.0) + 21u) - 0.5) * 34.0;
            float z = cam.z + (randHash(i, uint(t * 2.0) + 22u) - 0.5) * 34.0;
            float nb = heightSample(heightTex, sampClamp, float2(x, z));
            float nh; float2 nv; float nf;
            simWaterAt(float2(x, z), nb, nh, nv, nf);
            if (nh > 0.008 || nb < sea - 0.04) {
                x = cam.x; z = cam.z;
                nb = heightSample(heightTex, sampClamp, float2(x, z));
            }
            pos = float3(x, nb + 0.01 + 0.25 * randHash(i, 23u), z);
            vel = wind3 * 0.3 + float3(0.0, 0.1, 0.0);
        }
    } else if (type < 1.5) {
        // ---------- saltating sand grains: ballistic hops with wind drag and inelastic bounce
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        float2 swVel; float swFoam; float h;
        simWaterAt(pos.xz, bed, h, swVel, swFoam);
        bool submerged = (h > 0.01) || (bed < sea - 0.04);
        float3 rel = vel - wind3;
        vel -= rel * clamp(dt * (1.1 + windSpeed * 0.10), 0.0, 1.0);
        vel.y -= gravAccel() * dt;
        pos += vel * dt;
        float alt = pos.y - bed;
        if (alt <= 0.004) {
            pos.y = bed + 0.004;
            float r = randHash(i, uint(t * 11.0) + 7u);
            float r2 = randHash(i, uint(t * 7.0) + 31u);
            // Hop height scales with wind shear (5-45 cm), never hovering
            float up = (0.10 + 0.22 * r2) * (0.15 + 0.08 * windSpeed);
            vel.y = abs(vel.y) * 0.22 + up;
            vel.x = wind3.x * (0.35 + 0.35 * r) + vel.x * 0.35;
            vel.z = wind3.z * (0.35 + 0.35 * r) + vel.z * 0.35;
        }
        float inW; float4 bdW = swashSample(bedTex, pos.xz, inW);
        float wetS = inW > 0.5 ? clamp(bdW.r, 0.0, 1.0) : 0.0;
        float liftThresh = 2.6 + 4.0 * wetS;
        bool off = submerged || (windSpeed * gust < liftThresh) || (alt > 0.5) || (length(pos.xz - cam.xz) > 16.0) ||
                   (pos.x < -127.0 || pos.x > 127.0 || pos.z < -70.0 || pos.z > 86.0) ||
                   (randHash(i, uint(floor(t * 0.7)) + 5u) < 0.012);
        if (off) {
            float x = cam.x + (randHash(i, uint(t * 2.0) + 41u) - 0.5) * 24.0;
            float z = cam.z + (randHash(i, uint(t * 2.0) + 42u) - 0.5) * 24.0;
            float nb = heightSample(heightTex, sampClamp, float2(x, z));
            float nh; float2 nv; float nf;
            simWaterAt(float2(x, z), nb, nh, nv, nf);
            float inB; float4 bdB = swashSample(bedTex, float2(x, z), inB);
            float wetB = inB > 0.5 ? clamp(bdB.r, 0.0, 1.0) : 0.0;
            if (nh > 0.005 || nb < sea + 0.02 || wetB > 0.42) {
                x = cam.x; z = cam.z;
                nb = heightSample(heightTex, sampClamp, float2(x, z));
            }
            pos = float3(x, nb + 0.008, z);
            vel = wind3 * 0.45 + float3(0.0, 0.25, 0.0);
        }
    } else {
        // ---------- spray / splash droplets (type 2 surf spray, type 3 wading splash)
        float bed = heightSample(heightTex, sampClamp, pos.xz);
        float2 swVel; float swFoam; float h;
        simWaterAt(pos.xz, bed, h, swVel, swFoam);
        float surfEta = bed + h;
        float rLife = randHash(i, uint(floor(t * 8.0)) + 51u);

        // 1) footstep splash burst (only when the player is actually standing in the swash sheet)
        bool spawned = false;
        if (footImpulse > 0.01) {
            float fh; float2 fv; float ff; float fbed;
            simWaterAt(footPos.xz, fbed, fh, fv, ff);
            if (fh > 0.015) {
                float prob = 0.0012 * footImpulse * (0.5 + 0.8 * randHash(i, uint(floor(t * 60.0)) + 71u));
                if (randHash(i, uint(floor(t * 60.0)) + 72u) < prob) {
                    float ang = randHash(i, 73u) * TAU;
                    float rad = 0.06 + 0.18 * randHash(i, 74u);
                    float2 off2 = float2(cos(ang), sin(ang)) * rad;
                    // sample water at the splash point so it starts exactly on the local surface
                    float2 q = footPos.xz + off2;
                    float qb; float qh; float2 qv; float qf;
                    simWaterAt(q, qb, qh, qv, qf);
                    float qEta = qb + qh;
                    pos = float3(q.x, qEta + 0.015, q.y);
                    float up = 0.55 + 1.15 * randHash(i, 75u) + 0.35 * saturate(qh / 0.25);
                    vel = float3(footVel.x * 0.45 + qv.x * 0.35 + cos(ang) * (0.35 + 0.9 * randHash(i, 76u)),
                                 up,
                                 footVel.z * 0.45 + qv.y * 0.35 + sin(ang) * (0.35 + 0.9 * randHash(i, 76u)));
                    size = 0.004 + 0.010 * randHash(i, 77u);
                    type = 3.0;
                    spawned = true;
                }
            }
        }
        // 2) continuous wading wake droplets when moving through water near the feet
        if (!spawned && footSpeed > 0.35 && rLife < dt * footSpeed * 0.0011) {
            float dist2 = dot(pos.xz - footPos.xz, pos.xz - footPos.xz);
            if (dist2 < 4.0 && pos.y < surfEta + 1.5) {
                float fbed; float fh; float2 fv; float ff;
                simWaterAt(footPos.xz, fbed, fh, fv, ff);
                if (fh > 0.015) {
                    float ang = randHash(i, 78u) * TAU;
                    float2 q = footPos.xz + float2(cos(ang), sin(ang)) * (0.08 + 0.25 * randHash(i, 79u));
                    float qb; float qh; float2 qv; float qf;
                    simWaterAt(q, qb, qh, qv, qf);
                    pos = float3(q.x, qb + qh + 0.01, q.y);
                    vel = float3(footVel.x * 0.35 + qv.x * 0.3 + cos(ang) * 0.5,
                                 0.35 + 0.7 * randHash(i, 80u),
                                 footVel.z * 0.35 + qv.y * 0.3 + sin(ang) * 0.5);
                    size = 0.003 + 0.008 * randHash(i, 81u);
                    type = 3.0;
                    spawned = true;
                }
            }
        }

        if (!spawned) {
            // 3) ballistic motion of an existing droplet: gravity + quadratic-ish air drag
            float3 relv = vel - wind3 * 0.25;
            float drag = 0.55 + 2.2 / (0.02 + size * 180.0);
            vel -= relv * clamp(drag * dt, 0.0, 0.7);
            vel.y -= gravAccel() * dt;
            pos += vel * dt;
            float alt = pos.y - surfEta;
            // dead when it lands back on the surface/bed, leaves the active area, or gets too high
            bool dead = (alt < 0.0) || (length(pos.xz - cam.xz) > 32.0) || (alt > 3.0) ||
                        (pos.y < bed - 0.2) || (pos.x < -127.5 || pos.x > 127.5 || pos.z < -71.5 || pos.z > 87.5);
            if (dead) {
                // respawn from the simulated breaking/foam state (rejection sample a few points)
                float2 q = cam.xz;
                float qbed = bed, qh = 0.0, qfoam = 0.0; float2 qvel = float2(0.0, 0.0);
                bool found = false;
                for (int k = 0; k < 4; k++) {
                    uint kk = uint(k) * 97u + uint(floor(t * 3.0)) * 31u;
                    float rx = randHash(i, kk + 1u);
                    float rz = randHash(i, kk + 2u);
                    float2 cand = cam.xz + float2(rx - 0.5, rz - 0.5) * 34.0;
                    float cb; float ch; float2 cv; float cf;
                    simWaterAt(cand, cb, ch, cv, cf);
                    float spd = length(cv);
                    if (ch > 0.06 && (cf > 0.035 || spd > 0.95)) {
                        q = cand; qbed = cb; qh = ch; qfoam = cf; qvel = cv; found = true;
                        break;
                    }
                }
                if (found) {
                    float spd = length(qvel);
                    float r1 = randHash(i, uint(floor(t * 5.0)) + 101u);
                    float r2 = randHash(i, 102u);
                    float r3 = randHash(i, 103u);
                    // start just above the local free surface, carry part of the water velocity
                    pos = float3(q.x + (r1 - 0.5) * 0.15, qbed + qh + 0.012 + 0.02 * r2, q.y + (r2 - 0.5) * 0.15);
                    float up = 0.35 + 0.55 * saturate(spd / 1.8) + 0.45 * saturate(qfoam) + 0.35 * r3;
                    vel = float3(qvel.x * 0.55 + (r1 - 0.5) * 0.8 * (0.4 + spd),
                                 up,
                                 qvel.y * 0.55 + (r3 - 0.5) * 0.8 * (0.4 + spd));
                    size = 0.0035 + 0.009 * r1 * (0.7 + 0.5 * saturate(qfoam));
                    type = 2.0;
                } else {
                    // park dead below the bed until a valid source appears
                    pos = float3(cam.x + (randHash(i, uint(floor(t * 2.0)) + 111u) - 0.5) * 40.0, -100.0,
                                 cam.z + (randHash(i, uint(floor(t * 2.0)) + 112u) - 0.5) * 40.0);
                    vel = float3(0.0, 0.0, 0.0);
                }
            }
        }
    }

    if (pos.y < -200.0) pos.y = -100.0;
    size = clamp(size, 0.0005, 0.08);
    p.posSize = float4(pos, size);
    p.velType = float4(vel, type);
    parts[i] = p;
}
