// Dynamic panel stream shares the position, normal and two float3 attributes
// of solid debris. Here localQ carries woven coordinates and retained water.
#include "common.slang"
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct WeaveIn {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 wn : TEXCOORD1;
    [[vk::location(2)]] float3 localQ : TEXCOORD2;
    [[vk::location(3)]] float3 info : TEXCOORD3;
};

[shader("fragment")]
float4 weave_fs_main(WeaveIn i) : SV_Target {
    float3 P=i.wp;
    if(u.p5.x>0.5 && P.y<u.p1.z) discard;
    float3 V=u.camPosTime.xyz-P;
    float dist=length(V);
    V/=max(dist,1e-5);
    float3 N=normalize(i.wn);
    float upFacing=N.y;
    if(dot(N,V)<0) N=-N;
    float2 uv=i.localQ.xy;
    float wet=saturate(i.localQ.z);
    float2 p=uv*float2(2.08,2.065);
    float2 dx=ddx(uv), dy=ddy(uv);
    float3 tangent=ddx(P)*dy.y-ddy(P)*dx.y;
    tangent*=sign(dx.x*dy.y-dx.y*dy.x)*rsqrt(max(1e-25,dot(tangent,tangent)));
    float3 b=cross(N,tangent);
    float seed=i.info.x;
    // Plain weave. Alternating over/under crossings rotate the local normal.
    float2 strand=p*float2(520,444);
    float2 span=fwidth(strand);
    float fade=1-smoothstep(0.24,0.86,max(span.x,span.y));
    float2 cycle=cos(strand*PI);
    float pick=0.5+0.5*cycle.x*cycle.y;
    float2 f=sin(strand*2.0*PI)*float2(pick,1-pick);
    float2 edge=min(uv,1-uv);
    float hem=1.0-smoothstep(0.017,0.023,min(edge.x,edge.y));
    float3 n=normalize(N+(tangent*f.x+b*f.y)*(0.46*fade));
    float fibres=0.5*(vnoise2(p*float2(9,19),19u)+vnoise2(p*float2(22,5),17u));
    float3 diffuse=lerp(float3(0.42,0.28,0.139),float3(0.53,0.42,0.25),seed);
    diffuse*=0.81+0.36*fibres+0.16*fade*(pick-0.5);
    diffuse*=1.0-0.31*hem;
    diffuse*=lerp(1.0,0.49,wet);
    float3 L=u.sunDir.xyz;
    float nl=dot(n,L);
    float sh=shadowOnPlane(P,N,shadowTex)*cloudShadowTrans(P,L);
    float3 beam=sunLightRadiance()*sh;
    float3 sky=skyIrradiance(skyTex,sampSky,L);
    // The weave transmits a small, amber-tinted part of the incident beam.
    float3 through=float3(0.16,0.12,0.089)*saturate(-nl)*(1-0.6*hem);
    float ambient=0.45+0.55*saturate(0.5+0.5*n.y);
    float3 col=diffuse*(sky*ambient+beam*(saturate(nl)+through))/PI;
    float sheen=pow(1.0-saturate(dot(V,n)),4.0);
    float glint=ggxSpec(n,L,V,lerp(0.53,0.23,wet));
    col+=beam*saturate(nl)*(0.035*glint+0.07*sheen*(1-wet));
    // A thin frost first fills the low spots in the weave. In deep snow
    // the underside remains cloth and receives less transmitted sunlight.
    if(i.info.y>0.0){
        float veil=1.0-exp(-i.info.y*max(0.0,upFacing)*(0.58+1.95*fibres));
        if(dot(i.wn,V)>0){
            float3 snowColor=lerp(float3(0.90,0.94,0.98),float3(0.67,0.74,0.80),wet);
            float3 ice=snowColor*(sky*ambient+beam*saturate(dot(N,L)))/PI;
            col=lerp(col,ice,veil);
        }else col-=diffuse*beam*through*veil/PI;
    }
    if (u.camFwd.w<0.5 && u.p6.w>0.5)
        col=applyUnderwaterFog(col,u.camPosTime.xyz,P,sunLightRadiance(),sky/PI);
    else col=lerp(col,hazeColor(skyTex,sampSky,-V),hazeFadeFactor(dist));
    return float4(col,protectedLight(diffuse*sky*(ambient/PI),col));
}
