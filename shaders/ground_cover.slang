// Explicit grass blades, rosettes and curled leaf litter. One deformation
// feeds the colour, reflection and shadow passes.
#include "common.slang"
[[vk::binding(1,0)]] SamplerState sampClamp;
[[vk::binding(2,0)]] Texture2D<float4> skyTex;
[[vk::binding(3,0)]] Texture2D<float> shadowTex;
[[vk::binding(7,0)]] SamplerState sampSky;
[[vk::binding(11,0)]] Texture2D<float4> footprintTex;
[[vk::binding(13,0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(15,0)]] Texture2D<float4> shoreTex;
[[vk::binding(17,0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18,0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct Blade {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 normal : NORMAL;
    [[vk::location(2)]] float4 blade : TEXCOORD0; // U, V, organ seed, kind
    [[vk::location(3)]] float4 root : TEXCOORD1;  // position, yaw
    [[vk::location(4)]] float4 size : TEXCOORD2;  // height, width, type, site seed
    [[vk::location(5)]] float4 site : TEXCOORD3;  // normal XZ, moisture, shade
};

struct Leaf {
    float4 clip : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 n : TEXCOORD1;
    [[vk::location(2)]] float2 uv : TEXCOORD2;
    [[vk::location(3)]] nointerpolation float4 pigment : TEXCOORD3;
    [[vk::location(4)]] nointerpolation float2 habitat : TEXCOORD4;
};
float2 heading(float2 v,float2 cs) {
    return float2(dot(v,cs),dot(v,float2(-cs.y,cs.x)));
}

[shader("vertex")]
Leaf ground_vs_main(Blade i){
    float3 root=i.root.xyz;
    float2 cs=float2(cos(i.root.w),sin(i.root.w));
    // A shoot retains its character across mesh levels and wind phases.
    // Distinct elongation and spread move even the tips of neighbouring
    // leaves apart inside each rosette. Apply the inverse to the normal.
    float2 habit=frac(i.size.w*float2(23.76,3.95)+i.blade.z*float2(6.71,18.49));
    float width=i.size.y*(.80+.58*habit.x),height=i.size.x*(.70+.57*habit.y);
    float3 p=i.pos*float3(width,height,width);
    float3 n=i.normal;
    n.y*=width/max(height,1.e-5);
    p.xz=heading(p.xz,cs);
    n.xz=heading(n.xz,cs);
    // Use the tangent plane for every blade foot, including litter.
    float2 slope=i.site.xy*rsqrt(max(.16,1.-dot(i.site.xy,i.site.xy)));
    p.y-=dot(p.xz,slope);
    n.xz+=n.y*slope;
    bool dry=i.size.z>1.5;
    float wear=0,wet=0;
    float2 uv=(root.xz-float2(-80.,-24.))/160.;
    float weight=swashDomainWeight(root.xz,2.);
    if(u.p12.z>.5 && weight>0. && all(uv>0.) && all(uv<1.)){
        float4 stamp=footprintTex.SampleLevel(sampClamp,uv,0);
        wear=stamp.r*weight;
        wet=stamp.b;
        root.y+=-.026*wear+.007*stamp.a*weight;
    }
    if(u.p12.z>.5 && weight>0.){
        float2 cell=(root.xz-float2(SWASH_X0,SWASH_Z0))/SWASH_CELL;
        float4 shore=shoreTex.Load(int3(clamp(int2(cell),int2(0),int2(SWASH_NX-1,SWASH_NZ-1)),0));
        root.y+=shore.y*weight;
        wet=max(wet,shore.x);
    }
    if(!dry){
        // Convect gusts across patches. Bend about the blade base with
        // pressure proportional to wind speed squared. Footprints retain
        // the crushed height after the walker has left.
        float2 wind=u.p12.xy;
        float speed=clamp(u.p1.w*u.p19.x,0.,40.);
        float gustPhase=dot(root.xz,wind)*1.87-u.p1.x*(.74+.65*speed);
        float wave=.68+.25*sin(gustPhase)+.14*sin(gustPhase*2.34+TAU*i.blade.z);
        float pressure=speed*speed/(72.+speed*speed);
        float2 drift=wind*pressure*wave;
        float3 away=root-u.p10.xyz;
        float touch=saturate(1.-dot(away,away)*3.7)*saturate(2.*u.p10.w);
        float2 push=away.xz*rsqrt(.003+dot(away.xz,away.xz));
        float2 bend=drift*(1.-.4*i.site.w)+push*(touch*1.73);
        float hinge=i.blade.y*i.blade.y;
        float3 turn=float3(bend.y,0,-bend.x)*hinge;
        float3 dp=cross(turn,p),dn=cross(turn,n);
        // Cayley rotation keeps the length finite even during a gust
        // combined with a large contact impulse.
        float inv=1./(1.+.25*dot(turn,turn));
        p+=(dp+.5*cross(turn,dp))*inv;
        n+=(dn+.5*cross(turn,dn))*inv;
        p.y*=1.-.83*wear;
        p.xz+=cs*(i.size.x*wear*.62*hinge);
        p.y=max(p.y,-dot(p.xz,slope)+.003*i.blade.y);
    }
    float3 wp=root+p;
    wp.y+=dry?.002:-.008*(1.-i.blade.y);
    Leaf o;
    o.wp=wp;
    o.n=normalize(n);
    o.uv=i.blade.xy;
    o.pigment=float4(i.size.z,i.size.w,i.blade.z,i.site.z);
    o.habitat=float2(i.site.w,wet);
    o.clip=worldToClip(wp);
    if(u.p6.z>.5 && u.p5.x<.5) o.clip.z=-1;
    return o;
}

[shader("fragment")]
void ground_depth_fs_main(Leaf i){}

[shader("fragment")]
float4 ground_fs_main(Leaf i) : SV_Target {
    float3 dir=u.camPosTime.xyz-i.wp;
    float dist=max(.001,length(dir));
    float3 V=dir/dist;
    float3 N=normalize(i.n);
    if(dot(N,V)<0) N=-N;
    float3 sun=sunLightRadiance(),L=u.sunDir.xyz;
    float3 sky=skyIrradiance(skyTex,sampSky,L)/PI;
    float along=i.uv.y,across=abs(i.uv.x*2.-1.);
    float kind=i.pigment.x, seed=i.pigment.y, organ=i.pigment.z;
    float age=frac(seed+organ*.83);
    float shade=i.habitat.x;
    float rain=saturate(u.p18.z)*(1.-u.p18.w);
    float wet=saturate(max(rain,i.habitat.y));
    float green=saturate(.085+.92*i.pigment.w+.58*(seed-.5)+.32*(organ-.5));
    float dryTip=smoothstep(.95,1.37,along+.55*age-.32*green);
    float3 straw=lerp(float3(.145,.077,.023),float3(.406,.28,.108),age);
    float3 fresh=kind<.5 ? float3(.126,.218,.063) : float3(.071,.162,.052);
    fresh*=lerp(float3(.72,.93,.85),float3(1.45,1.22,.74),age);
    float3 albedo=lerp(straw,fresh,green*(1.-dryTip));
    if(kind>1.5) albedo=straw*lerp(float3(.34,.21,.22),float3(.89,.70,.54),seed);
    float band=fwidth(i.uv.x);
    float rib=1-smoothstep(.035,.15+band,across);
    float veins=cos(39.*across+(kind<.5?organ:along*64.));
    float fleck=vnoise2(i.uv*float2(7,25),uint(age*101.));
    albedo*=.95+(.22*rib+.063*veins+.36*(fleck-.5))*(1.-smoothstep(.03,.28,band));
    albedo*=lerp(.66,1.2,seed)*(1.-.26*wet);
    float snow=u.p18.w*u.p18.z*saturate(1.7*N.y);
    albedo=lerp(albedo,float3(.73,.79,.86),snow);
    float cloud=cloudShadowTrans(i.wp,L);
    float visibility=shadowOnPlane(i.wp,N,shadowTex)*cloud;
    float ao=(kind>1.5?.9:.54+.55*along)*(1.-.23*shade);
    float3 direct=sun*saturate(L.y)/PI;
    float3 skylight=sky+direct*(.19*(1.-cloud));
    float3 bounce=(skylight+direct*(.58*cloud))*float3(.19,.16,.095);
    float3 light=lerp(bounce,skylight,.5+.5*N.y)*ao;
    float cosine=dot(L,N);
    float through=kind>1.5?.05:lerp(.37,.69,green)*(1-snow);
    float scatter=saturate(-cosine)*through*(.85+.93*pow(saturate(-dot(V,L)),4.));
    float3 back=lerp(skylight,bounce,.5+.5*N.y)*ao;
    float3 col=albedo*(light+back*through+sun*visibility*(saturate(cosine)+scatter)/PI);
    col+=sun*(visibility*saturate(cosine)*ggxSpec(N,L,V,lerp(.60,.31,wet))*.024);
    if(u.camFwd.w<.5 && u.p6.w>.5) col=applyUnderwaterFog(col,u.camPosTime.xyz,i.wp,sun,sky);
    else col=lerp(col,hazeColor(skyTex,sampSky,-V)*.98,hazeFadeFactor(dist));
    return float4(max(col,0),protectedLight(albedo*light,col));
}
