// The cached sky LUT contains clear-air radiance. Integrate the advected
// clouds from the physical or mirrored eye, then attenuate the solar disc
// using their optical thickness. Post handles downward rays above the deck.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;   // 512^2 weather/cirrus noise
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;   // 64^3 tileable shape/billow/detail volume
[[vk::binding(18, 0)]] SamplerState sampNoise;            // repeat/linear 3D sampler
[[vk::binding(35, 0)]] Texture2D<float4> skyLayer;

struct SkyVSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
};

[shader("vertex")]
SkyVSOut sky_vs_main(uint vid : SV_VertexID) {
    SkyVSOut o;
    float2 p = float2((vid == 1u) ? 3.0 : -1.0, (vid == 2u) ? 3.0 : -1.0);
    o.pos = float4(p, 1.0, 1.0);
    o.uv = float2(p.x * 0.5 + 0.5, p.y * 0.5 + 0.5);
    return o;
}

#include "cloud_transport.slang"

// Omit the finite weather grid from both view and light rays when the
// published volume weight is zero. The default handles every weight.
[[vk::constant_id(0)]] const uint PROCEDURAL_SKY = 0;

// A jagged, world-anchored discharge projected onto a vertical plane through
// the ground strike. The mirrored camera sees the same channel and cloud glow.
float channelNoise(float t, uint seed) {
    return lerp(hash11(t, seed), hash11(t + 1.0, seed), frac(t)) - 0.5;
}
float3 lightningRadiance(float3 dir, float cloudT) {
    float2 delta = u.p9.xy - u.camPosTime.xz;
    float range = max(length(delta), 1.0);
    float2 front = delta / range;
    float facing = dot(dir.xz, front);
    if (facing <= 0.01) return 0;
    float rayLen = range / facing;
    float base = max(u.p15.x - u.p1.z, 1.0);
    float h = (u.camPosTime.y + dir.y * rayLen - u.p1.z) / base;
    float x = dot(dir.xz, float2(-front.y, front.x)) * rayLen / base;
    float glow = exp(-5.5 * (x * x + (h - 1.0) * (h - 1.0))) * (0.5 + 2.8 * (1.0 - cloudT));
    float line = 0.0;
    if (h >= 0.0 && h <= 1.16 && abs(x) < 0.5) {
        uint seed = asuint(u.p9.y);
        float bend = 0.135 * channelNoise(h * 6.0, seed)
                   + 0.046 * channelNoise(h * 23.0, seed + 1u)
                   + 0.014 * channelNoise(h * 92.0, seed + 2u);
        float dx = x - bend * smoothstep(0.0, 0.1, h);
        float pixel = max(0.0006, rayLen * u.p0.w * u.camRight.w / base);
        float fork = saturate((0.63 - h) * 3.0);
        float branch = dx + fork * (0.22 + 0.07 * channelNoise(h * 37.0, seed + 3u));
        line = 9.0 * exp(-abs(dx) / pixel) + 1.1 * exp(-abs(dx) * 96.0);
        line += 2.5 * exp(-abs(branch) / pixel) * (1.0 - fork) * step(h, 0.63);
        line *= 1.0 - smoothstep(0.92, 1.16, h);
    }
    return float3(0.70, 0.81, 1.0) * u.sunColor.w * (glow + line);
}

float3 skyDirection(float2 uv) {
    float3 dir = skyRayFromUV(uv);
    if (u.camFwd.w > 0.5) dir.y = -dir.y;
    return dir;
}

// RGB carries sky radiance up to the eye. Alpha carries the separate
// transmittance needed for the solar disc, aureole and lightning.
float4 skyRadiance(float3 dir, float3 sunRad) {
    float3 col = sampleSky(skyTex, sampSky, dir);
    float3 sd = normalize(u.sunDir.xyz);
    float cloudCover = saturate(u.p3.w);
    float up = dir.y;
    float cosS = dot(dir, sd);
    float cloudT = 1.0;
    // Match the extinction limit used by distant water where the finite
    // offshore mesh ends. At the beach the existing LUT horizon is unchanged.
    if (up < 0.025 && u.camPosTime.y > u.p1.z + 25.0) {
        float3 horizon = hazeColor(skyTex, sampSky, dir)
                       + sunRad * 0.02 * pow(saturate(cosS), 8.0);
        float mix = smoothstep(25.0, 250.0, u.camPosTime.y - u.p1.z)
                  * (1.0 - smoothstep(0.0, 0.025, up));
        col = lerp(col, horizon, mix);
    }
    bool lowHorizon = u.weather.x > 0.0 && up > -0.025 && u.camPosTime.y < u.p15.x;
    if (cloudCover >= 0.002 && (up > 0.0 || lowHorizon)) {
        float4 ice = highIceClouds(dir, sd, sunRad, cloudCover, 1e8);
        col = col * (1.0 - ice.a) + ice.rgb;
        cloudT *= 1.0 - ice.a;

        float3 ambient = clearSkyAmbientUp(skyTex, sampSky) * u.p16.w;
        col = shadedHaze(col, ambient, up);
        float deckT;
        float4 cl = marchVolumetricClouds(dir, sd, ambient, deckT, CLOUD_CUTOFF, PROCEDURAL_SKY != 0);
        col = col * (1.0 - cl.a) + cl.rgb;
        cloudT *= deckT;
    }

    // Optical depth of the unresolved stratus between precipitation and
    // cloud base. The same extinction applies to the direct solar disc and
    // mirrored sky. A clear deck still allows a passing sun shower.
    float overcast = saturate(u.p18.z) * smoothstep(0.32, 0.95, cloudCover);
    // Once the eye clears the stratus, it no longer filters the sky above.
    if (up > 0.0) overcast *= 1.0 - smoothstep(u.p15.x - 140.0, u.p15.x, u.camPosTime.y);
    if (overcast > 0.0) {
        float tr = exp(-overcast * (1.8 + 1.3 * saturate(up)));
        float3 diffuse = sampleSky(skyTex, sampSky, float3(0,1,0));
        float zenith = dot(diffuse, float3(0.213,0.715,0.072));
        float grey = dot(col, float3(0.213,0.715,0.072));
        float3 deck = float3(0.82,0.90,1.0) * (zenith * 0.78 + min(grey, zenith * 1.5) * 0.45);
        col = lerp(deck, col, tr);
        cloudT *= tr;
    }

    return float4(col, cloudT);
}

float4 skySources(float3 dir, float3 sunRad, float4 layer) {
    float3 col = layer.rgb;
    float cloudT = layer.a;
    float3 sd = normalize(u.sunDir.xyz);
    // Physical solar disc: angular radius 0.2665 deg, limb darkening, transmitted sunlight
    // (atmospheric extinction has already reddened sunRad); clouds occlude it via cloudT.
    const float SUN_R = 0.00465047;
    // Chord length is well-conditioned near alignment and agrees with the
    // angular radius to better than 1 ppm at the solar limb.
    float cosA = dot(dir, sd);
    float ang = length(dir - sd);
    float halfPixel = u.camRight.w * u.p0.w;
    float disc = 0.0;
    if (ang < SUN_R + halfPixel) {
        float r = ang / SUN_R;
        float mu = sqrt(saturate(1.0 - r * r));
        float coverage = 1.0 - smoothstep(SUN_R - halfPixel, SUN_R + halfPixel, ang);
        disc = (0.30 + 0.70 * pow(mu, 0.60)) * coverage;
    }
    // Water synthesizes the direct reflection via roughness-aware glitter.
    // Keep the aureole narrow: the atmosphere LUT already contains the broad Mie lobe.
    if (u.camFwd.w < 0.5) {
        col += sunRad * (disc * 7.0 * cloudT);
        float tight = exp(-ang * ang * 4800.0) * 0.32;
        float wide = exp(-ang * ang * 180.0) * 0.042;
        col += sunRad * (tight + float3(1.0, 0.88, 0.72) * wide) * cloudT;
    } else {
        float haloR = pow(saturate(cosA), 36.0) * 0.008 + pow(saturate(cosA), 8.0) * 0.003;
        col += sunRad * haloR * cloudT * 0.35;
    }
    if (u.sunColor.w > 0.0) col += lightningRadiance(dir, cloudT);
    return float4(col, 1.0);
}

[shader("fragment")]
float4 sky_fs_main(SkyVSOut i) : SV_Target {
    float3 dir = skyDirection(i.uv);
    float3 sunRad = sunLightRadiance();
    if (u.camFwd.w < 0.5 && u.p6.w > 0.5) {
        float3 skyAmb = skyAmbientUp(skyTex, sampSky);
        return float4(underwaterBackground(dir, sunRad, skyAmb), 1.0);
    }
    return skySources(dir, sunRad, skyRadiance(dir, sunRad));
}

[shader("fragment")]
float4 sky_layer_main(SkyVSOut i) : SV_Target {
    return skyRadiance(skyDirection(i.uv), sunLightRadiance());
}

[shader("fragment")]
float4 sky_resolve_main(SkyVSOut i) : SV_Target {
    // Integrate optical depth from this frame's camera. The narrow sources
    // keep their full angular extent even when the cloud march is coarser.
    return skySources(skyDirection(i.uv), sunLightRadiance(), skyLayer.SampleLevel(sampClamp, i.uv, 0));
}
