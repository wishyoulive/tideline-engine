// Mean-flow channel surface. Station and the transverse axis come from
// geodetic drainage, so travelling to the next chart keeps the same ripples.
#include "common.slang"
[[vk::binding(1,0)]] SamplerState sampClamp;
[[vk::binding(2,0)]] Texture2D<float4> skyTex;
[[vk::binding(3,0)]] Texture2D<float> shadowTex;
[[vk::binding(4,0)]] Texture2D<float4> reflTex;
[[vk::binding(5,0)]] Texture2D<float> heightTex;
[[vk::binding(7,0)]] SamplerState sampSky;
[[vk::binding(13,0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17,0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18,0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct Channel {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 section : TEXCOORD0;
    [[vk::location(2)]] float4 flow : TEXCOORD1;
};
struct Surface {
    float4 clip : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 section : TEXCOORD1;
    [[vk::location(2)]] float3 flow : TEXCOORD2;
    [[vk::location(3)]] nointerpolation float base : TEXCOORD3;
    [[vk::location(4)]] nointerpolation float3 sky : TEXCOORD4;
};

[shader("vertex")]
Surface river_vs_main(Channel i) {
    Surface o;
    o.wp = i.pos;
    o.wp.y += i.flow.z*u.p1.z;
    o.clip = worldToClip(o.wp);
    o.section = i.section;
    o.flow = i.flow.xyz;
    o.base = i.flow.w;
    o.sky = skyAmbientUp(skyTex,sampSky);
    return o;
}

// Gravity-capillary dispersion on a moving layer. Evaluate slopes directly
// in reach coordinates, filtering components above the pixel Nyquist rate.
float2 waveSlope(float2 p, float2 direction, float lambda, float depth, float elapsed,
                 float current, float footprint, float phase) {
    // Choose the nearest wavenumber periodic in 256 downstream metres.
    // Changing station origin on travel then costs an integer turn.
    float k = (2.0*PI/256.0)*round(direction.x*256.0/lambda)/direction.x;
    float omega = sqrt((max(u.p12.w,0.1)+7.28e-5*k*k)*k*tanh(k*depth));
    float a = k*dot(direction,p) - (omega + k*current*direction.x)*elapsed + phase;
    return direction*cos(a)*noiseAA(footprint,1.0/lambda);
}

// Separate the fractional position from the integer lattice address.
// Downstream frequencies are multiples of 1/256 cycles per metre.
float riverNoise(float2 p, float base, float2 freq, uint seed) {
    p *= freq;
    float2 f = frac(p);
    float2 q = floor(p) + float2(base*freq.x,0);
    float2 w = f*f*(3.0-2.0*f);
    // The station offset is an integral number of lattice cells. Share
    // the four products across the interpolation taps, keeping the same
    // floating-point rounding for remote stations at the next cell.
    const uint2 mul = uint2(0x9E3779B1u,0x85EBCA77u);
    uint2 lo = uint2(int2(q))*mul;
    uint2 hi = uint2(int2(q+1.0))*mul;
    uint y0 = lo.y ^ (seed*0xC2B2AE3Du), y1 = hi.y ^ (seed*0xC2B2AE3Du);
    return lerp(lerp(hashUf(lo.x^y0),hashUf(hi.x^y0),w.x),
                lerp(hashUf(lo.x^y1),hashUf(hi.x^y1),w.x),w.y);
}
float riverEddies(float2 p, float base) {
    return 2.0*(4.0*riverNoise(p,base,float2(0.5,1.16),177u)
               +2.0*riverNoise(p,base,float2(1.0,2.35),278u)
               +riverNoise(p,base,float2(2.0625,4.76),379u))/7.0-1.0;
}

[shader("fragment")]
float4 river_fs_main(Surface i) : SV_Target {
    float3 wp = i.wp;
    float2 p = wp.xz;
    float2 st = i.section.xy;
    float2 dp = abs(ddx(p))+abs(ddy(p));
    float pixel = max(0.001,0.5*(dp.x+dp.y));
    float depth = wp.y-heightSample(heightTex,sampClamp,p);
    float bank = i.section.z-abs(st.y);
    float speed = length(i.flow.xy);
    float2 dir = speed>0.0001 ? i.flow.xy/speed : float2(1,0);
    float2 crossFlow = float2(dir.y,-dir.x);
    float3 eye = u.camPosTime.xyz;
    float dist = max(0.001,length(eye-wp));
    float3 V = (eye-wp)/dist;
    float3 grade = cross(ddx(wp),ddy(wp));
    grade *= sign(grade.y)*rsqrt(max(dot(grade,grade),1e-18));
    if (bank<0.0 || depth<=0.0 || wp.y<=u.p1.z) discard;
    if (abs(u.p6.z-4.0)<0.5)
        return float4(saturate(depth/3.0),saturate(depth/10.0),0,1);
    if (abs(u.p6.z-11.0)<0.5)
        return float4(saturate(speed*0.2),0.5+0.5*dir.x,0.5+0.5*dir.y,1);

    float g = max(0.1,u.p12.w);
    float froude = speed*rsqrt(g*max(depth,0.045));
    float turbulence = smoothstep(0.18,1.05,froude);
    float wind = saturate(u.p1.w/12.0);
    float nearBank = exp(-max(0.0,bank)*1.4);
    // Two out-of-phase flow maps avoid stretching the pattern indefinitely
    // where velocity changes. Both are purely functions of physical time.
    float clock = u.p1.x/9.0;
    float phase = frac(clock), second = frac(clock+0.5);
    float mix = abs(2.0*phase-1.0);
    float2 drift = float2(speed*9.0,0);
    float2 a = st-drift*(phase-0.5);
    float2 b = st-drift*(second-0.5);
    float curls = lerp(riverEddies(a,i.base),riverEddies(b,i.base),mix);
    float2 f = float2(2.875,5.4);
    float boil = lerp(riverNoise(a,i.base,f,87u),riverNoise(b,i.base,f,87u),mix);
    float amp = (0.008+0.016*wind+0.018*turbulence+0.012*nearBank)*smoothstep(0.0,0.08,depth);
    float2 slope = waveSlope(st,float2(0.8,0.6),1.74,depth,u.p1.x,speed,pixel,3.4*curls)
                 + waveSlope(st,float2(-0.96,0.28),0.68,depth,u.p1.x,speed,pixel,5.8*curls)
                 + waveSlope(st,float2(0.28,-0.96),0.41,depth,u.p1.x,speed,pixel,5.0*curls)
                 + waveSlope(st,float2(-0.6,-0.8),0.17,depth,u.p1.x,speed,pixel,6.6*boil)
                 + waveSlope(st,float2(0.96,-0.28),0.074,depth,u.p1.x,speed,pixel,3.1*boil);
    float2 ripple = amp*(slope.x*dir+slope.y*crossFlow);
    float3 N = normalize(float3(grade.x-ripple.x,max(grade.y,0.2),grade.z-ripple.y));
    float3 L = normalize(u.sunDir.xyz);
    float3 sun = sunLightRadiance();
    float3 ambient = i.sky;
    if (u.p6.w>0.5 && V.y<0.0) {
        float3 diffuse = waterBodyRadiance(reflect(-V,N),sun,ambient);
        float f = fresnelDielectric(saturate(dot(-N,V)),WATER_IOR,1.0);
        if (f<1.0) {
            float3 transmitted = refract(-V,-N,WATER_IOR);
            diffuse = lerp(sampleSky(skyTex,sampSky,transmitted),diffuse,f);
        }
        return float4(applyUnderwaterFog(diffuse,eye,wp,sun,ambient),1);
    }

    float sh = shadowOnPlane(wp,grade,shadowTex);
    if (sh>0.0) sh *= cloudShadowTrans(wp,L);
    // Coloured dissolved matter and suspended mineral load increase in
    // shallow fast water. Keep dissolved returns separate from white spray.
    float load = saturate(0.085+0.32*turbulence+0.13*nearBank+0.08*speed+0.12*u.p18.z);
    float foam = smoothstep(0.68,1.24,froude)*smoothstep(0.43,0.93,boil+curls*0.32);
    foam *= 0.6*smoothstep(0.025,0.14,depth);
    float3 bed = lerp(float3(0.063,0.071,0.045),float3(0.22,0.18,0.12),
                      riverNoise(st,i.base,float2(3.5,3.5),149u));
    bed *= (sun*sh*saturate(L.y)/PI+ambient*0.92);
    float planar = 1.0-smoothstep(0.1,1.3,abs(wp.y-u.p9.z));
    float3 col = shadeWaterSurfaceCore(p,wp,N,V,dist,depth,i.flow.xy,foam,load,u.p1.x,
                                      bed,sun,ambient,L,sh,planar,i.clip.xy*u.p0.zw,
                                      skyTex,sampSky,reflTex,sampClamp,
                                      zeroFoamSample(),float2(0,0),0.0,pixel);
    col = lerp(col,hazeColor(skyTex,sampSky,-V),hazeFadeFactor(dist));
    float edge = smoothstep(0.0,max(0.04,pixel*0.8),bank);
    float alpha = edge*smoothstep(0.001,0.12,depth);
    if (alpha<0.001) discard;
    return float4(max(col,0),alpha);
}
