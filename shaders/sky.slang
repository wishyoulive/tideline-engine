// Sky background: fullscreen sample of the baked HDR skylight LUT + analytic sun disc and glare.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;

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

[shader("fragment")]
float4 sky_fs_main(SkyVSOut i) : SV_Target {
    float3 dir = skyRayFromUV(i.uv);
    if (u.camFwd.w > 0.5) dir.y = -dir.y; // planar reflection pass: mirrored ray
    float3 sunRad = u.sunColor.rgb * u.sunDir.w;
    // Camera below the free surface: background is the water column, not the sky.
    if (u.camFwd.w < 0.5) {
        float3 cam = u.camPosTime.xyz;
        float surf = waterSurfaceElevation(cam.xz, u.p1.x, u.p1.z, u.p2.x, heightTex, sampClamp, swashTex);
        if (cam.y < surf - 0.003) {
            float3 skyAmb = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
            return float4(underwaterBackground(dir, sunRad, skyAmb), 1.0);
        }
    }
    float3 col = sampleSky(skyTex, sampSky, dir);
    float3 sd = u.sunDir.xyz;
    float cosA = dot(dir, sd);
    // sun angular radius ~0.58 deg + soft limb, high HDR radiance so post bloom catches it
    float disc = smoothstep(0.999982, 0.999992, cosA);
    float halo = pow(saturate(cosA), 900.0) * 0.55 + pow(saturate(cosA), 90.0) * 0.06;
    // horizon atmospheric extinction dims the disc as sun approaches horizon
    float ext = smoothstep(-0.015, 0.06, sd.y);
    col += sunRad * (disc * 38.0 * (0.45 + 0.55 * ext) + halo * (0.35 + 0.45 * ext));
    // subtle horizon haze brightening toward sun (aerial perspective at grazing angles)
    return float4(col, 1.0);
}
