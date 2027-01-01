// Shared woody cohorts outside the plant contact radius. Shadows, mirrors
// and the main pass use the same posed roots and leaf-edge coverage.
#include "common.slang"
[[vk::binding(1,0)]] SamplerState sampClamp;
[[vk::binding(2,0)]] Texture2D<float4> skyTex;
[[vk::binding(3,0)]] Texture2D<float> shadowTex;
[[vk::binding(7,0)]] SamplerState sampSky;
[[vk::binding(13,0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17,0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18,0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct Instance {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 normal : NORMAL;
    [[vk::location(2)]] float2 uv : TEXCOORD0;
    [[vk::location(3)]] float4 leaf : TEXCOORD1;
    [[vk::location(4)]] float4 root : TEXCOORD2;
    [[vk::location(5)]] float4 axis : TEXCOORD3;
    [[vk::location(6)]] float phase : TEXCOORD4;
};

struct Crown {
    float4 clip : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 normal : TEXCOORD1;
    [[vk::location(2)]] float2 uv : TEXCOORD2;
    [[vk::location(3)]] float4 surface : TEXCOORD3; // kind, visibility, seed, moisture
    [[vk::location(4)]] float variation : TEXCOORD4;
};

float2 rotateTree(float2 xz,float2 axis) {
    return float2(dot(xz,axis),dot(xz,float2(-axis.y,axis.x)));
}
[shader("vertex")]
Crown forest_vs_main(Instance i) {
    Crown o;
    float3 p=i.pos;
    p.xz=rotateTree(p.xz,i.axis.xy)*i.axis.z;
    p.y*=i.root.w;
    float3 n=i.normal;
    n.xz=rotateTree(n.xz,i.axis.xy)/i.axis.z;
    n.y/=i.root.w;
    float t=u.p1.x;
    float2 wind=u.p12.xy;
    float speed=max(0.0,u.p1.w*u.p19.x);
    float pressure=saturate(speed*speed/(95.0+speed*speed));
    // Convect large gusts across the stand. Fine flutter follows each
    // frond's own phase and vanishes at its branch attachment.
    float crosswind=dot(float2(-wind.y,wind.x),i.root.xz);
    float s=dot(wind,i.root.xz)-t*min(25.0,speed);
    float gust=0.68+0.22*sin(s*0.29+crosswind*0.05)+0.10*sin(s*0.83+i.phase*6.28);
    float flex=i.leaf.z*pressure;
    float flutter=sin(t*(3.7+1.4*i.phase)+6.28*i.leaf.w+s*0.25);
    float curve=saturate(i.pos.y/8.0);
    float lean=curve*curve*(0.40+0.82*i.phase)*pressure*gust;
    p.xz+=wind*(lean+flex*(0.1+0.08*flutter));
    p.y+=flex*(0.12*flutter-0.08)-lean*lean*0.075;
    n.y-=dot(n.xz,wind)*(curve*0.21*gust*pressure+0.12*flex*flutter);
    o.wp=i.root.xyz+p;
    o.normal=normalize(n);
    o.uv=i.uv;
    o.surface=float4(i.leaf.xy,i.leaf.w,i.axis.w);
    o.variation=i.phase;
    o.clip=worldToClip(o.wp);
    if(u.p6.z>0.5 && u.p5.x<0.5) o.clip.z=-1;
    return o;
}

// Split palm pinnae and notched needle clusters. Reduce the gaps to a
// mean extinction when individual slits project to less than a pixel.
float leafCoverage(Crown i) {
    float d=abs(2*i.uv.x-1);
    float v=i.uv.y;
    bool palm=i.surface.x>1.5;
    float cycles=palm ? 34.0 : 12.0;
    float rib=v*cycles-d*(palm?1.6:1.1)+i.surface.z;
    float period=fwidth(rib);
    float gap=abs(frac(rib)-0.5)*2;
    float resolved=1.0-smoothstep(0.21,0.74,period);
    float slot=palm ? smoothstep(0.055,0.93,d)*0.48 : smoothstep(0.18,0.99,d)*0.87;
    // Break up the ends of the pine sprays in branch coordinates.
    // Irregularly spaced whorls leave gaps under the leading shoot. Keep
    // the innermost shaft solid in silhouettes and the shadow atlas.
    if(i.surface.x>0.5 && !palm){
        float notch=vnoise2(float2(i.uv.x*5.7,v*11.4)+i.surface.z*73.,589u);
        float open=smoothstep(.1,.48,d+.41*notch-.18);
        if(notch<open*.43*(1.-smoothstep(.48,1.9,period))) discard;
    }
    if(i.surface.x>0.5 && gap<slot*resolved) discard;
    return i.surface.x<0.5 ? 1.0 : 1.0-slot*(1.0-resolved);
}
[shader("fragment")]
void forest_depth_fs_main(Crown i) {
    leafCoverage(i);
}

[shader("fragment")]
float4 forest_fs_main(Crown i) : SV_Target {
    float cover=leafCoverage(i);
    float3 wp=i.wp;
    float3 direction=u.camPosTime.xyz-wp;
    float distance=max(length(direction),0.01);
    float3 V=direction/distance;
    float3 N=normalize(i.normal);
    if(dot(V,N)<0.0) N=-N;
    float3 L=normalize(u.sunDir.xyz);
    float3 sun=sunLightRadiance();
    float3 sky=skyIrradiance(skyTex,sampSky,L)/PI;
    float clouds=cloudShadowTrans(wp,L);
    float visibility=shadowOnPlane(wp,N,shadowTex)*clouds;
    float ao=saturate(i.surface.y);
    float pigment=saturate(0.13+0.71*i.surface.w+0.31*(i.variation-0.5)+0.15*(i.surface.z-0.5));
    float ndl=dot(N,L);
    float wet=saturate(u.p18.z)*(1.0-u.p18.w);
    float3 albedo,transmit=0;
    float age=lerp(0.72,1.18,i.surface.z);
    if(i.surface.x<0.5) {
        float ridges=vnoise2(float2(i.uv.x*17,i.uv.y*2.7),41u);
        float scales=vnoise2(i.uv*float2(6,14),115u);
        albedo=lerp(float3(0.041,0.026,0.015),float3(0.21,0.146,0.085),0.67*ridges+0.33*scales);
    } else if(i.surface.x>1.5) {
        albedo=lerp(float3(.20,.16,.047),float3(.032,.104,.023),pigment);
        transmit=lerp(float3(.16,.104,.022),float3(.070,.141,.019),pigment);
    } else {
        // The coarse facets stand in for many needles. Younger tips
        // have less chlorophyll and a higher near-green transmittance.
        float young=saturate(i.uv.y*.54+.38*i.surface.z+.32*i.variation-.24);
        albedo=lerp(float3(.152,.139,.056),float3(.032,.079,.046),pigment);
        albedo=lerp(albedo,float3(.122,.182,.066),young*young);
        transmit=albedo*float3(.61,.91,.56);
    }
    float caught=u.p18.w*saturate(N.y*1.4)*saturate(u.p18.z*1.5);
    albedo=lerp(albedo*age*(1.0-0.24*wet),float3(0.74,0.81,0.86),caught);
    float3 incident=sun*saturate(L.y)/PI;
    float3 daylight=sky+incident*(.19*(1.-clouds));
    float3 bounce=float3(.23,.21,.115)*(daylight+.71*incident*clouds);
    float3 diffuse=lerp(bounce,daylight,.5+.5*N.y)*lerp(.48,1.,ao);
    float3 rear=lerp(daylight,bounce,.5+.5*N.y)*lerp(.33,.94,ao);
    float3 direct=sun*(visibility/PI);
    float3 col=albedo*(diffuse+direct*saturate(ndl));
    float forward=pow(saturate(-dot(L,V)),4.0);
    col+=transmit*(1-caught)*(rear+direct*saturate(-ndl)*(0.72+0.75*forward));
    // Unresolved gaps expose the lit inner crown. Darkening gaps to
    // black biases summer forests toward a silhouette at distance.
    float3 interior=albedo*(daylight+.11*incident*clouds)*(.43+.38*ao);
    col=lerp(interior,col,cover);
    if(ndl>0.0 && visibility>0.0) {
        float lobe=ggxSpec(N,L,V,lerp(0.62,0.34,wet));
        col+=sun*(ndl*visibility*lobe*0.024);
    }
    if(u.camFwd.w<0.5 && u.p6.w>0.5) col=applyUnderwaterFog(col,u.camPosTime.xyz,wp,sun,sky);
    else col=lerp(col,hazeColor(skyTex,sampSky,-V)*0.98,hazeFadeFactor(distance));
    return float4(max(col,0),protectedLight(albedo*diffuse*cover,col));
}
