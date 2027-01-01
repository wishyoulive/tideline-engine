// Particle simulation (compute): wind-blown saltating sand grains (types 0/1),
// breaking-wave spray droplets emitted from the actual swash state (type 2),
// and wading/footstep splash droplets (type 3). No ambient floating "dust motes".
#include "common.slang"
#include "saltation.slangh"

[[vk::binding(1, 0)]] RWStructuredBuffer<Particle> parts;
[[vk::binding(2, 0)]] Texture2D<float> heightTex;
[[vk::binding(3, 0)]] SamplerState sampClamp;
[[vk::binding(4, 0)]] Texture2D<float4> swashTex;
[[vk::binding(5, 0)]] Texture2D<float4> bedTex;
[[vk::binding(6, 0)]] Texture2D<float4> matTex;
[[vk::binding(7, 0)]] Texture2D<float4> shoreTex;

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

// A zero return rejects both wet and immobile sites. The material ID
// and flags are categorical, so never filter across a rock boundary.
float mobileSand(float2 xz, out float diameter, out float bedChange) {
    diameter = 0.0;
    bedChange = 0.0;
    if (swashInside(xz)<0.5) return 0.0;
    int2 index = int2(floor((xz-float2(SWASH_X0,SWASH_Z0))/SWASH_CELL));
    float4 m = matTex.Load(int3(clamp(index,int2(0,0),int2(SWASH_NX-1,SWASH_NZ-1)),0));
    int flags = matFlagsFromTex(m);
    if ((flags & (MF_ERODIBLE|MF_ROCK|MF_OBSTACLE|MF_GRAVEL))!=MF_ERODIBLE) return 0.0;
    float inside;
    float h = swashSample(swashTex,xz,inside).r;
    // The shore texture includes lingering rain, footprint wetness and
    // the changing bed. Legacy setups can disable the canonical solver.
    float wet;
    if (u.p12.z>0.5) {
        float4 shore = swashSample(shoreTex,xz,inside);
        wet = max(shore.r,0.0);
        bedChange = shore.g;
    } else {
        wet = max(swashSample(bedTex,xz,inside).r,0.0);
    }
    if (h>SWASH_DRY_EPS || wet>=0.18) return 0.0;
    diameter = matD50FromTex(m);
    return max(0.0,saltationRatio(diameter,wet)-1.0)*(1.0-wet/0.18);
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

    if (type<1.5) {
        // Track a sample of airborne fines and larger saltating grains.
        // A rejected source stays parked. Never pile rejected candidates
        // up at the ground directly beneath the viewer.
        bool fine = type<0.5;
        float density = u.skyWeight[5].w;
        float shear = u.skyWeight[4].w;
        bool flying = pos.y>-90.0 && density>0.0;
        if (flying) {
            // Drag on a quartz grain. A semi-implicit update keeps the
            // smallest grains from overshooting the boundary-layer wind.
            float3 relative = vel-wind3*0.36;
            float speed = length(relative);
            float d = max(size,0.00006);
            float Re = max(1.0,d*speed/1.5e-5);
            float Cd = 0.4 + 4.0*rsqrt(Re) + 24.0/Re;
            float drag = 0.75*(1.225/2650.0)*Cd*speed*dt/d;
            vel -= relative*(drag/(1.0+drag));
            vel.y -= gravAccel()*dt;
            pos += vel*dt;
            float diameter, bedChange;
            float source = mobileSand(pos.xz,diameter,bedChange);
            float ground = heightSample(heightTex,sampClamp,pos.xz)+bedChange;
            flying = source>0.0 && pos.y>ground+0.5*d && length(pos.xz-cam.xz)<20.0;
        }
        if (!flying) {
            pos.y = -100.0;
            vel = 0.0;
            if (shear>0.0 && density>0.0) {
                uint tick = uint(floor(t*120.0))*4099u;
                float2 uv = float2(randHash(i,tick+21u),randHash(i,tick+22u));
                float2 candidate = cam.xz + (uv-0.5)*(fine ? 34.0 : 24.0);
                float diameter, bedChange;
                float source = mobileSand(candidate,diameter,bedChange);
                float chance = 1.0-exp(-dt*24.0*density*source);
                if (randHash(i,tick+23u)<chance) {
                    float r = randHash(i,tick+24u);
                    size = diameter*(fine ? 0.32+0.49*r : 0.78+0.99*r);
                    float y = heightSample(heightTex,sampClamp,candidate)+bedChange;
                    pos = float3(candidate.x,y+0.5*size,candidate.y);
                    float kick = sqrt(min(1.0,source))*min(shear,0.65);
                    vel = wind3*(0.07+0.14*r);
                    vel.y = kick*(fine ? 2.2+2.8*r : 1.3+1.6*r);
                }
            }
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
            // Spherical drop drag, using diameter in metres. The implicit
            // update stays dissipative even for the smallest visible drops.
            float3 relv = vel - wind3 * 0.25;
            float airspeed = length(relv);
            float diameter = max(size,0.0005);
            float Re = max(1.0,diameter*airspeed/1.5e-5);
            float Cd = 0.4 + 4.0*rsqrt(Re) + 24.0/Re;
            float drag = 0.75*(1.225/1000.0)*Cd*airspeed*dt/diameter;
            vel -= relv * (drag/(1.0+drag));
            vel.y -= gravAccel() * dt;
            pos += vel * dt;
            float alt = pos.y - surfEta;
            // dead when it lands back on the surface/bed, leaves the active area, or gets too high
            bool dead = (alt < 0.0) || (length(pos.xz - cam.xz) > 32.0) || (alt > 3.0) ||
                        (pos.y < bed - 0.2) || (pos.x < -127.5 || pos.x > 127.5 || pos.z < -71.5 || pos.z > 87.5);
            if (dead) {
                // Draw sparse ejecta from *moving*, aerated bores. A
                // stationary raft has gas but no launch energy. Fast
                // clear water has momentum but no bursting interface.
                uint tick = uint(floor(t*120.0))*4099u;
                float2 q = cam.xz;
                float qh = 0.0, qfoam = 0.0;
                float2 qvel = 0.0;
                bool found = false;
                for (int k = 0; k < 4; k++) {
                    uint key = uint(k)*97u + tick;
                    float2 sampleUV = float2(randHash(i,key+1u),randHash(i,key+2u));
                    float2 cand = cam.xz + (sampleUV-0.5)*34.0;
                    float inGrid;
                    float4 sw = swashSample(swashTex,cand,inGrid);
                    if (inGrid<0.5 || sw.x<=0.02 || sw.w<=0.025) continue;
                    float2 flow = sw.yz/sw.x;
                    float speed2 = dot(flow,flow);
                    float fr2 = speed2/max(gravAccel()*sw.x,1e-6);
                    float active = smoothstep(0.55*0.55,1.10*1.10,fr2)
                                 * smoothstep(0.025,0.35,sw.w)
                                 * smoothstep(0.16,1.21,speed2)
                                 * smoothstep(0.02,0.08,sw.x);
                    if (randHash(i,key+3u)<active*(12.0*dt)) {
                        q = cand; qh = sw.x; qfoam = sw.w; qvel = flow;
                        found = true;
                        break;
                    }
                }
                if (found) {
                    float r = randHash(i,tick+601u);
                    float rise = randHash(i,tick+602u);
                    float side = randHash(i,tick+603u)-0.5;
                    // Visible tail of the spume distribution around the
                    // capillary length. Finer aerosol belongs to the air.
                    float capillary = sqrt(0.072/(1000.0*max(gravAccel(),0.1)));
                    size = clamp(capillary*(0.20+2.15*r*r),0.0005,0.007);
                    float y = heightSample(heightTex,sampClamp,q) + qh;
                    pos = float3(q.x,y+0.5*size,q.y);
                    // Split a bounded share of the flow's kinetic energy
                    // between downrange transport, transverse scatter and lift.
                    float2 carry = qvel*min(1.0,3.25/length(qvel));
                    float jet = sqrt(0.45+0.55*saturate(2.0*qfoam));
                    float2 drift = 0.55*carry + float2(-carry.y,carry.x)*(0.56*side*jet);
                    vel = float3(drift.x,length(carry)*jet*(0.32+0.43*rise),drift.y);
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
    size = clamp(size, type<1.5 ? 0.00006 : 0.0005, 0.08);
    p.posSize = float4(pos, size);
    p.velType = float4(vel, type);
    parts[i] = p;
}
