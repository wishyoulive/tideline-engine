// World-space hands share rock_vs_main and the existing scene descriptor set.
#include "common.slang"
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct GripIn {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 wn : TEXCOORD1;
    [[vk::location(2)]] float3 localQ : TEXCOORD2;
    [[vk::location(3)]] float3 info : TEXCOORD3;
};

[shader("fragment")]
float4 grip_fs_main(GripIn i) : SV_Target {
    float3 P=i.wp;
    if(u.p5.x>0.5 && P.y<u.p1.z) discard;
    float3 V=u.camPosTime.xyz-P;
    float distanceM=length(V);
    V/=max(distanceM,1e-5);
    float3 N=normalize(i.wn);
    if(dot(V,N)<0) N=-N;
    float2 uv=i.localQ.xy;
    float2 dx=ddx(uv),dy=ddy(uv);
    float3 T=ddx(P)*dy.y-ddy(P)*dx.y;
    T-=N*dot(N,T);
    T*=sign(dx.x*dy.y-dx.y*dy.x)*rsqrt(max(dot(T,T),1e-25));
    float3 B=cross(N,T);
    float footprint=max(length(dx),length(dy));
    float kind=i.info.x, tone=saturate(i.info.y);
    float occlusion=saturate(i.info.z);
    float wet=max(saturate(i.localQ.z),1-smoothstep(-0.02,0.02,P.y-u.p1.z));
    float3 albedo,transmission=0;
    float2 slope=0;
    float roughness,f0,wrap=0,sheen=0;

    if(kind<0.5) {
        // UVs are distances along the hand. Resolve furrows only while
        // their spacing exceeds a pixel. The pattern follows articulation.
        float grain=vnoise2(uv*float2(520,740),31u)-0.5;
        float mottling=vnoise2(uv*float2(85,62),53u)-0.5;
        float fine=1-smoothstep(0.00029,0.0016,footprint);
        float furrow=sin(TAU*(1050*uv.y+2.1*mottling+0.20*grain));
        float fold=1-smoothstep(0.72,0.99,occlusion);
        float pressure=saturate(6*(i.info.z-1));
        slope=float2(grain,0.35*furrow+0.6*grain)*fine*0.15;
        slope.y+=0.055*fold*sin(uv.y*TAU*225)*(1-smoothstep(0.001,0.004,footprint));
        float blood=0.11*mottling+0.09*fold;
        albedo=lerp(float3(0.515,0.247,0.163),float3(0.371,0.153,0.091),tone);
        albedo*=float3(1+blood,1-0.7*blood,1-blood);
        albedo*=1+0.085*grain*fine+0.12*mottling;
        albedo=lerp(albedo,float3(0.61,0.36,0.24),0.57*pressure);
        albedo*=1-0.13*wet;
        float film=saturate(wet*(1+0.60*mottling));
        roughness=lerp(0.50+0.065*grain*fine,0.19,film);
        f0=lerp(0.029,0.021,film);
        wrap=0.21;
        // Short red-weighted scatter under grazing and back light.
        transmission=float3(0.075,0.014,0.005)*(1-0.55*tone);
    } else if(kind<1.5) {
        // Nail bed, pale crescent at the cuticle and a short free edge.
        float x=2*uv.x-1;
        float edge=min(uv.x,1-uv.x);
        float root=1-smoothstep(0.035,0.13,min(edge,uv.y));
        float crescent=1-smoothstep(0.10,0.19,uv.y+0.28*x*x);
        float tip=smoothstep(0.864,0.946,uv.y+0.047*x*x);
        float ridge=(vnoise2(uv*float2(37,4),71u)-0.5)*(1-smoothstep(0.01,0.10,footprint));
        albedo=lerp(float3(0.558,0.269,0.218),float3(0.71,0.525,0.389),tip+0.38*crescent);
        albedo*=1-0.18*root+0.07*ridge;
        slope.x=0.048*ridge;
        roughness=lerp(0.32,0.17,wet)+0.05*tip;
        f0=lerp(0.041,0.022,wet);
        wrap=0.11;
    } else {
        // Faded twill sleeve. The tighter cuff is sewn near each rolled
        // edge, with a filtered stitch pattern at roughly 3.5 mm pitch.
        bool cuff=kind>2.5;
        float2 thread=uv*(cuff?float2(506,616):float2(468,392));
        float fade=1-smoothstep(0.23,0.89,footprint*(cuff?616.:468.));
        float over=0.5+0.5*cos((thread.x+thread.y)*PI);
        slope=0.31*fade*sin(thread*TAU)*float2(over,1-over);
        float weave=0.07*(over-0.5)*fade;
        float wear=vnoise2(uv*float2(18,34),13u)-0.5;
        float fibre=vnoise2(uv*float2(108,67),7u)-0.5;
        albedo=cuff?float3(0.035,0.067,0.071):float3(0.057,0.109,0.103);
        albedo*=1+weave+0.34*wear+0.19*fibre;
        if(cuff) {
            float hem=min(abs(uv.y+0.024),abs(uv.y+0.005));
            float w=max(0.00016,0.5*footprint);
            float seam=1-smoothstep(0.00047-w,0.00047+w,hem);
            float stitch=0.5+0.5*sin(uv.x*TAU*286)*(1-smoothstep(0.0009,0.003,footprint));
            albedo=lerp(albedo,float3(0.285,0.219,0.128),seam*stitch*0.62);
        }
        albedo*=1-0.46*wet;
        roughness=lerp(0.73,0.46,wet);
        f0=0.028;
        sheen=0.06*(1-wet);
    }

    float3 n=normalize(N+slope.x*T+slope.y*B);
    float3 L=u.sunDir.xyz;
    float nl=dot(n,L),nv=saturate(dot(n,V));
    float sh=shadowOnPlane(P,N,shadowTex)*cloudShadowTrans(P,L);
    float3 beam=sunLightRadiance()*sh;
    float3 sky=skyIrradiance(skyTex,sampSky,L);
    float hemi=0.5+0.5*n.y;
    float3 bounce=lerp(float3(0.36,0.30,0.25),float3(1,1,1),hemi);
    float3 halfDir=normalize(V+L);
    float spec=FresnelSchlick(saturate(dot(V,halfDir)),f0);
    float3 col=albedo*(sky*bounce*occlusion+beam*saturate((nl+wrap)/(1+wrap)))/(PI*(1+wrap));
    col+=beam*transmission*saturate(-nl)*occlusion/PI;
    col+=beam*saturate(nl)*(ggxSpec(n,L,V,roughness)*spec+sheen*pow(1-nv,4.0));
    float3 R=reflect(-V,n);
    float3 environment=sampleSky(skyTex,sampSky,R);
    float gloss=(1-roughness)*(1-roughness);
    col+=lerp(sky*bounce/PI,environment,gloss)*occlusion*
         lerp(f0,FresnelSchlick(nv,f0),gloss);
    if(u.camFwd.w<0.5 && u.p6.w>0.5)
        col=applyUnderwaterFog(col,u.camPosTime.xyz,P,sunLightRadiance(),sky/PI);
    else col=lerp(col,hazeColor(skyTex,sampSky,-V),hazeFadeFactor(distanceM));
    return float4(col,protectedLight(albedo*sky*bounce*occlusion/(PI*(1+wrap)),col));
}
