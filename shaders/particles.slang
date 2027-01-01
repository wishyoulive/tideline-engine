// Particle rendering: saltating sand grains (types 0/1) and water spray/splash droplets (types 2/3).
// Sub-pixel energy conservation for grains; small lit droplets for spray (no floating soft puffs).
#include "common.slang"

[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(10, 0)]] StructuredBuffer<Particle> parts;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct PSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
    [[vk::location(1)]] float4 col : COLOR0;
    [[vk::location(2)]] float2 misc : TEXCOORD1; // x type, y energy
    [[vk::location(3)]] nointerpolation float4 spray : TEXCOORD2; // position and solar phase
};

// The particle draw has an optional procedural tail, after the simulated SSBO.
// Sample a periodic world-space volume. Fade before wrapping so camera movement
// retains parallax and reveals new drops without a simulation or per-frame uploads.
PSOut precipitationVertex(uint id, float2 c) {
    PSOut o;
    o.pos = float4(0, 0, -1, 1);
    o.uv = c;
    o.col = 0.0;
    o.misc = 0.0;
    o.spray = 0.0;
    uint seed = id * 2654435761u;
    bool snow = hashUf(seed + 1u) < u.p18.w;
    float size = hashUf(seed + 2u);
    float3 cell = float3(hashUf(seed + 3u), hashUf(seed + 4u), hashUf(seed + 5u));
    // Bound the response to changes in wind by using time since spawn, not
    // absolute engine time. Each particle fades through its own independent reset.
    float life = snow ? 6.0 : 2.4;
    float age = frac(u.p1.x / life + hashUf(seed + 6u));
    float t = (age - 0.5) * life;
    float fall = (snow ? lerp(0.55, 1.5, size) : lerp(4.5, 9.0, size)) * sqrt(gravAccel() / 9.81);
    float2 wind = u.p12.xy * u.p1.w * (snow ? 0.73 : 0.42);
    float3 velocity = float3(wind.x, -fall, wind.y);
    float3 motion = velocity * t;
    if (snow) {
        float phase = 3.0 * t + TAU * cell.y;
        motion.xz += float2(sin(phase), cos(phase)) * 0.13;
        velocity.xz += float2(cos(phase), -sin(phase)) * 0.39;
    }
    float3 d = (frac(cell + (motion - u.camPosTime.xyz) / 18.0 + 0.5) - 0.5) * 18.0;
    float depth = dot(d, u.camFwd.xyz);
    float dist = length(d);
    if (depth < 0.16 || dist >= 8.95) return o;
    float fade = smoothstep(0.20, 0.72, dist) * (1.0 - smoothstep(6.0, 8.95, dist));
    fade *= smoothstep(0.0, 0.08, min(age, 1.0 - age));

    // Orient exposure streaks along the projected path. Attenuate the coverage
    // of subpixel drops instead of allowing a minimum-size luminous streak.
    velocity -= d * (dot(velocity, u.camFwd.xyz) / depth);
    float2 v = float2(dot(velocity, u.camRight.xyz), dot(velocity, u.camUp.xyz));
    float speed = length(v);
    float2 axis = speed > 0.001 ? v / speed : float2(0, 1);
    float radius = snow ? lerp(0.0020, 0.0060, size) : lerp(0.00065, 0.00165, size);
    float pixel = 2.0 * depth * u.camRight.w * u.p0.w;
    float width = max(radius, 0.8 * pixel);
    float height = width + speed * (snow ? 0.0018 : 0.005);
    float2 offset = float2(axis.y, -axis.x) * width * c.x + axis * height * c.y;
    o.pos = worldToClip(u.camPosTime.xyz + d + u.camRight.xyz * offset.x + u.camUp.xyz * offset.y);

    float3 sky = sampleSky(skyTex, sampSky, float3(0, 1, 0));
    // Mean cloud transmission over the small precipitation volume. The
    // atmosphere LUT contains clear sky, with cloud extinction applied here.
    float opticalDepth = max(0.0, u.p16.x) * 120.0;
    float transmission = lerp(1.0, exp(-opticalDepth), saturate(u.p3.w));
    float3 direct = sunLightRadiance() * transmission;
    float forward = pow(saturate(dot(d / dist, u.sunDir.xyz)), 8.0);
    float3 col = snow ? sky * 2.8 + direct * (0.22 + 0.12 * forward)
                      : sky * 0.72 + direct * (0.04 + 0.34 * forward);
    o.col = float4(col, 1.0);
    o.misc = float2(snow ? 5.0 : 4.0, fade * radius / width);
    return o;
}

[shader("vertex")]
PSOut particles_vs_main(uint corner : SV_VertexID, uint pi : SV_InstanceID) {
    PSOut o;
    // One triangle strip per particle, preserving the original quad diagonal.
    float2 c = float2((corner & 1u) != 0u ? 1.0 : -1.0, (corner & 2u) != 0u ? 1.0 : -1.0);
    if (pi >= uint(u.p8.x)) return precipitationVertex(pi - uint(u.p8.x), c);
    Particle p = parts[pi];
    float3 wp = p.posSize.xyz;
    float type = p.velType.w;
    o.spray = 0.0;
    if (wp.y < -90.0 || u.p6.z > 0.5 || (type>1.5 && u.p6.w>0.5)) {
        o.pos = float4(0,0,-1,1);
        o.uv = c;
        o.col = 0.0;
        o.misc = 0.0;
        return o;
    }
    float worldSize = p.posSize.w;
    float3 cam = u.camPosTime.xyz;
    float3 toP = wp - cam;
    float dist = max(length(toP), 0.05);
    float3 V = toP / dist;
    float resY = max(u.p0.y, 1.0);
    float tanH = max(u.camRight.w, 0.05);
    // projected radius in pixels of the true particle radius
    float pxRadius = worldSize * 0.5 / (dist * tanH) * resY * 0.5;
    float minPx = (type > 1.5) ? 1.0 : 0.85;
    float renderPx = max(pxRadius, minPx);
    float energy = saturate((pxRadius * pxRadius) / (renderPx * renderPx));
    energy *= exp(-dist * 0.045);
    float halfW = renderPx * dist * tanH * 2.0 / resY;
    float2 offset = c*halfW;
    if (type > 1.5) {
        // Integrate over a short exposure. The longer footprint must
        // conserve the original subpixel droplet's projected area.
        float2 motion = float2(dot(p.velType.xyz,u.camRight.xyz),dot(p.velType.xyz,u.camUp.xyz));
        float speed = length(motion);
        float2 axis = speed>1e-5 ? motion/speed : float2(0,1);
        float halfH = halfW + min(2.4*halfW,speed/600.0);
        offset = float2(axis.y,-axis.x)*(halfW*c.x) + axis*(halfH*c.y);
        energy *= halfW/halfH;
    }
    float3 wpv = wp + u.camRight.xyz*offset.x + u.camUp.xyz*offset.y;
    o.pos = worldToClip(wpv);
    o.uv = c;

    float3 L = u.sunDir.xyz;
    float cosViewSun = saturate(dot(V, L));   // forward scattering toward the sun
    float3 sunRad = sunLightRadiance();
    float phase = pow(cosViewSun, 8.0);
    float seed = hashUf(pi * 2654435761u + 17u);
    float glint = pow(hashUf(pi * 747796405u + 7u), 8.0);
    float3 skyAmb = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 col;
    if (type < 1.5) {
        // Solid sand grains: warm diffuse-lit specks with occasional quartz glints.
        col = sunRad * (0.0035 + 0.10 * phase) * float3(1.0, 0.80, 0.58) * (0.5 + 0.7 * seed)
            + skyAmb * 0.028 * float3(1.0, 0.86, 0.70);
        col += sunRad * glint * 0.25 * step(0.86, seed);
    } else {
        // Spherical water drops scatter forward. Save their phase for
        // the fragment stage, where depth and projected shadows are known.
        const float g = 0.72;
        float h = rsqrt(1.0+g*g-2.0*g*dot(V,L));
        o.spray = float4(wp,(1.0-g*g)*h*h*h/(4.0*PI));
        col = skyAmbientUp(skyTex,sampSky)*0.5;
    }
    o.col = float4(col, 1.0);
    o.misc = float2(type, energy);
    return o;
}

[shader("fragment")]
float4 particles_fs_main(PSOut i) : SV_Target {
    float r2 = dot(i.uv, i.uv);
    if (r2 > 1.0) discard;
    float type = i.misc.x;
    float energy = i.misc.y;
    float mask;
    float3 color = i.col.rgb;
    if (type > 3.5) {
        mask = (1.0 - smoothstep(0.04, 1.0, r2)) * (type > 4.5 ? 0.95 : 0.75);
    } else if (type > 1.5) {
        mask = 1.0 - smoothstep(0.35,1.0,r2);
        float sh = sunVisibility(i.spray.xyz,float2(0,0),shadowTex);
        if (sh>0.0) sh *= cloudShadowTrans(i.spray.xyz,u.sunDir.xyz);
        color += sunLightRadiance()*(sh*i.spray.w);
    } else {
        mask = (1.0 - smoothstep(0.30, 1.0, r2)) * 0.85;
    }
    // SRC_ALPHA blending applies the coverage once.
    return float4(color, saturate(mask * energy));
}
