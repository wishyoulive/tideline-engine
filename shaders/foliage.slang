// Procedural foliage renderer: trunks/branches (bark) and leaves/fronds/blades/needles.
// Geometry is built once from the engine's cellular plant architecture; per-frame node
// transforms + plant tissue state come from the botany engine snapshot SSBOs.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex;
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;

struct FoliageNode { float4 posScale; float4 quat; uint2 optics; float2 sizeM; };
struct FoliagePlantState { float4 a; float4 b; };

[[vk::binding(28, 0)]] StructuredBuffer<FoliageNode> fNodes;
[[vk::binding(29, 0)]] StructuredBuffer<FoliagePlantState> fPlants;

#include "cloud_shadow.slang"

struct VSIn {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(4)]] float3 tube : TEXCOORD2;   // base radius, tip radius, length
    [[vk::location(5)]] float2 ids : TEXCOORD3;    // node and packed plant/junction IDs
    [[vk::location(1)]] float3 nrm : NORMAL;
    [[vk::location(2)]] float2 uv : TEXCOORD0;
    [[vk::location(3)]] float4 extra : TEXCOORD1; // x=nodeIndex, y=plantIndex, z=tissue, w=ao or root radius
};

struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 nrm : TEXCOORD1;
    [[vk::location(2)]] float3 uv : TEXCOORD2;
    [[vk::location(3)]] nointerpolation float3 extra : TEXCOORD3;
    [[vk::location(4)]] float ao : TEXCOORD4;
};

float3 qrotF(float4 q, float3 v) {
    float3 u = q.xyz;
    float3 t = cross(u, v) * 2.0;
    return v + t * q.w + cross(u, t);
}

[shader("vertex")]
VSOut foliage_vs_main(VSIn i) {
    VSOut o;
    uint link = 0;
    float radius = 0;
    int ni = (int)(i.extra.z < 0.0 ? i.ids.x : i.extra.x);
    FoliageNode nd = fNodes[ni];
    if (i.extra.z < 0.0) {
        // A rooted stem widens into the substrate. The sign carries this
        // flag only on stems, not on articulated joints or loose timber.
        float collar = (i.tube.x < 0.0 && nd.posScale.w>0.0) ? 1.0 - i.pos.y : 0.0;
        float base = abs(i.tube.x);
        radius = lerp(base, i.tube.y, i.pos.y) * (1.0 + 0.35*collar);
        i.pos *= float3(radius, i.tube.z, radius);
        i.pos.y -= collar * max(0.11, 0.80*base);
        i.uv.y = i.pos.y;
        i.nrm.y += (base - i.tube.y + 0.35*collar*base) / max(i.tube.z, 0.004);
        if (i.pos.y == 0.0) link = uint(frac(i.ids.y)*256.0);
        i.extra.xyz = float3(i.ids.x,floor(i.ids.y),0.0);
    }

    float4 q = normalize(nd.quat);
    // Matching junction rings use the same quaternion and radius on
    // both sides. A joint cannot open when the next branch bends away.
    if (link!=0) {
        FoliageNode parent = fNodes[ni-int(link)];
        // Only weld two rings on the same moving piece of timber.
        if (parent.sizeM.x==nd.sizeM.x) q = normalize(parent.quat);
    }
    float sc = nd.posScale.w;
    float3 delta = qrotF(q, i.pos * abs(sc));
    float3 normal = qrotF(q, i.nrm);
    float tissue = i.extra.z;
    // The root and stem collar have different bark but share the same
    // ground contact path. Neither receives the height clamp for leaves.
    if (tissue == 0.25 || tissue == 0.375) {
        radius = i.extra.w;
        i.extra.w = tissue == 0.25 ? 0.90 : 0.62;
    }

    // Positive attached leaves bend under wind load and water loss.
    // Coordinates along the organ replace UV height as the joint weight.
    // Texture UVs restart at each pinna, grain and petal.
    if (tissue > 0.5 && tissue < 4.5 && tissue != 2.25 && sc > 0.5) {
        float2 air = u.p12.xy;
        float basePhase = dot(nd.posScale.xz, air) * 0.82 - u.p1.x*(0.96 + 0.24*u.p1.w);
        float drift = sin(basePhase);
        float t = saturate(length(i.pos) / max(nd.sizeM.x, 0.001));
        float phase = i.extra.x*2.4 + basePhase*1.91 + t*1.34;
        float w = saturate(u.p1.w * u.p19.x * 0.084);
        float drop = float(nd.optics.y >> 24) / 255.0;
        float bend = t * (tissue < 2.1 ? 0.26 : 0.105);
        float3 gust = float3(air.x,0,air.y) * (w * (0.64 + 0.54*drift + 0.27*sin(phase)));
        float3 stem = qrotF(q, float3(0,1,0));
        float3 turn = cross(stem, gust - float3(0,drop*1.45,0)) * bend;
        if (tissue >= 3.0 && tissue < 3.25) {
            float label = floor(i.uv.x*0.5);
            float x = i.uv.y;
            turn += stem * (0.037*w*x*x*sin(phase + 0.95*label));
        }
        // Second-order rotation keeps the length of the blade and rotates its
        // optical normal with it, even when the wind blows across the midrib.
        float3 dp = cross(turn, delta);
        float3 dn = cross(turn, normal);
        delta += dp + 0.5 * cross(turn, dp);
        normal += dn + 0.5 * cross(turn, dn);
    }
    float3 wp = nd.posScale.xyz + delta;
    // Negative scale belongs to a detached body. Only attached geometry
    // receives the heightfield constraint. Rigid contacts stay in the solver.
    if (tissue > 0.5 && sc > 0.5) {
        float ground = heightSample(heightTex, sampClamp, wp.xz);
        float2 gs = (wp.xz - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL;
        if (all(gs>=0.0) && all(gs<float2(SWASH_NX, SWASH_NZ))) {
            ground = max(ground, swashElevTex.Load(int3(int2(gs), 0)));
        }
        wp.y = max(wp.y, ground + 0.003);
    }
    o.pos = worldToClip(wp);
    if (u.p6.z > 0.5 && u.p5.x < 0.5) o.pos.z = -1.0;
    o.wp = wp;
    o.nrm = normal;
    // Interpolate the half-width separately to keep the midrib centred
    // through a taper. Shared tubes carry their own physical radius.
    o.uv = float3(i.uv, tissue == 1.0 ? abs(i.uv.x) : radius);
    o.extra = i.extra.xyz;
    o.ao = i.extra.w;
    return o;
}

// Each tapered bundle represents finer, paired needles. Cut alternating
// slots at its margins only while the comb projects to several pixels.
// Keep its central axis solid in both the colour and the shadow passes.
void needleCoverage(VSOut i) {
    if (i.extra.z!=4.0) return;
    float across=abs(2.0*i.uv.x-1.0);
    float edge=across/max(0.08,1.0-i.uv.y);
    float comb=7.5*i.uv.y-1.23*across+0.71*i.uv.x;
    float resolved=1.0-smoothstep(.26,.85,fwidth(comb));
    float split=.86*resolved*smoothstep(.15,.92,edge);
    if (abs(frac(comb)-.5)*2.0<split) discard;
}

[shader("fragment")]
void foliage_depth_fs_main(VSOut i) {
    needleCoverage(i);
}

#include "foliage_optics.slang"

// Tags and UV axes are shared with shorebird_mesh.h. Pigment and shafts
// follow the articulated surface. Fade fine barring before it can alias.
Tissue makeShorebird(float tag,float2 uv,float2 px,out float wet) {
    Tissue m;
    m.slope=0;
    m.through=0;
    m.roughness=.68;
    wet=0;
    float part=round(tag*32);
    float3 buff=float3(.425,.333,.231);
    float3 cream=float3(.623,.562,.475);
    float3 umber=float3(.104,.074,.050);
    float3 sepia=float3(.038,.028,.023);
    if(part>=6) {
        bool eye=part==9;
        float join=veinFilter(frac(uv.x*2+.5)-.5,.06,2*px.x);
        float3 horn=lerp(float3(.147,.092,.067),float3(.021,.016,.014),smoothstep(.01,.047,uv.y));
        m.albedo=eye ? float3(.005,.003,.002) : part==10 ? .61*buff :
                 part==6 ? horn*(1-.46*join) : float3(.078,.075,.066);
        m.roughness=eye ? .19 : .46;
        wet=eye ? .95 : .22;
    } else if(part==5) {
        float x=frac(uv.x)-.5;
        float shaft=veinFilter(x,.022,px.x);
        float detail=1-smoothstep(.21,.81,max(px.x*4,px.y*13));
        float fibre=vnoise2(uv*float2(7,31)+abs(x)*5,975u)-.5;
        float band=vnoise2(float2(uv.x*3,uv.y*14+abs(x)*2.2)+.25*fibre,947u);
        float edge=veinFilter(.5-abs(x),.052,px.x);
        float mark=detail*(.32*(band-.5)+.12*fibre+.08*edge+.075*shaft);
        float pale=.19+.06*hash21(float2(floor(uv.x),1),973u)+mark;
        m.albedo=lerp(sepia,buff,saturate(pale));
        m.slope.x=.075*sign(x)*shaft+.085*detail*fibre;
        m.through=.065*m.albedo;
    } else {
        // Dorsal saddle, scalloped wing coverts and streaked breast.
        // Neck V is physical distance along its bend.
        float side=abs(frac(uv.x+.5)-.5);
        float2 scale=part==3 ? float2(38,97) : part==4 ? float2(18,23) :
                     part==1 ? float2(46,31) : float2(39,17);
        float2 q=uv*scale;
        float detail=1-smoothstep(.29,.98,max(px.x*scale.x,px.y*scale.y));
        float streak=0;
        if(detail>0) {
            float2 warp=float2(vnoise2(q*.66,901u),vnoise2(q*.75,931u))-.5;
            float2 local=q+warp*.68;
            float grain=vnoise2(local*float2(3.1,2.3),937u)-.5;
            float mottling=vnoise2(local*float2(1.8,.82),917u)-.5;
            streak=detail*(.47*mottling+.51*grain+.19*warp.y);
            m.slope=.15*detail*float2(grain,mottling);
            side+=.024*detail*warp.x;
        }
        float belly=part==1 ? smoothstep(.20,.39,side) : part==3 ? .66 : 0;
        float3 back=lerp(umber,buff,saturate(.18+streak*1.18));
        m.albedo=lerp(back,cream,saturate(belly+streak*.92));
        if(part==2) {
            // Pale median crown stripe, dark lateral crown and eye line.
            float crown=veinFilter(side-.087,.063,px.x+.019);
            float line=veinFilter(side-.218+(uv.y-.5)*.035,.018,px.x+.008);
            float3 pale=lerp(buff,cream,saturate(.51+streak));
            m.albedo=lerp(pale,sepia,saturate(.84*crown+.95*line-.53*streak));
        }
    }
    return m;
}

// Terrain renders first and depth-tests the buried portion. Only exposed
// root fragments need a soil contact estimate, with the same deformation
// as terrain_vs_main. No per-root readback or reattachment after a dig.
float rootContact(float3 wp, inout float wet) {
    float ground = heightSample(heightTex,sampClamp,wp.xz);
    if (u.p12.z>0.5) {
        float inside;
        float4 shore = shoreSample(shoreTex,wp.xz,inside);
        if (inside>0.5) {
            float4 stamp = footprintSample(footprintTex,wp.xz,inside);
            float weight = swashDomainWeight(wp.xz,2.0);
            ground += (shore.g - 0.026*stamp.r + 0.007*stamp.a)*weight;
            wet = max(wet,weight*saturate(shore.r+stamp.b));
        }
    }
    // Guard against the underside showing through a clipped near plane.
    if (wp.y+0.004<ground) discard;
    return 1.0 - smoothstep(0.0,0.058,wp.y-ground);
}

[shader("fragment")]
float4 foliage_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float3 dv = u.camPosTime.xyz - wp;
    float dist = length(dv);
    float3 V = dv / max(1e-6,dist);
    float3 L = normalize(u.sunDir.xyz);
    float3 sunRad = sunLightRadiance();
    float3 sky = skyIrradiance(skyTex, sampSky, L) / PI;
    float3 N = normalize(i.nrm);
    bool lower = dot(N,V)<0;
    float tissue = i.extra.z;
    float node = i.extra.x;
    float plantIdx = i.extra.y;
    float2 uv = i.uv.xy;
    if (tissue == 1.0) uv.x = 0.5 + 0.5*uv.x/max(1e-7,i.uv.z);
    float2 du = ddx(uv);
    float2 dvUV = ddy(uv);
    float2 footprint = abs(du)+abs(dvUV);
    float3 dp = ddx(wp)*dvUV.y - ddy(wp)*du.y;
    float orientation = sign(du.x*dvUV.y-du.y*dvUV.x);
    needleCoverage(i);
    float wet = 0.0;
    float3 emitted = 0.0;
    Tissue m;

    if (tissue < 0.5) {
        FoliagePlantState ps = fPlants[int(plantIdx)];
        if (ps.b.w < -1.5) {
            m=makeShorebird(tissue,uv,footprint,wet);
        } else if (ps.b.w < 0.0) {
            // Crabs share the branch stream. Keep the shell flecks fixed to
            // each joint and keep the eye surfaces distinct from the legs.
            float joint = round(node - ps.a.w);
            float fleck = hash21(floor(uv*float2(42,190))+joint*7,871u);
            bool eye = joint == 5 || joint == 7;
            float3 shell = lerp(float3(0.40,0.145,0.045), float3(0.78,0.55,0.32),fleck);
            m.albedo = eye ? float3(0.009,0.006,0.004) : shell;
            wet = eye ? 1.0 : 0.76;
            m.roughness = eye ? 0.24 : 0.39;
            m.slope = 0;
            m.through = 0;
        } else {
            wet = saturate(ps.a.z);
            bool root = tissue == 0.25;
            bool crown = tissue == 0.375;
            float contact = 0.0;
            if (root || crown) contact = rootContact(wp,wet);
            m = makeBark(uv,footprint,ps.b.w,node,wet,i.uv.z,root);
            if (root || crown) {
                m.albedo *= lerp(float3(0.86,0.88,0.90),float3(0.56,0.48,0.37),contact);
                i.ao *= 1.0 - 0.55*contact;
            }
        }
        if (ps.b.x < 0.0) {
            float pulse = 0.76 + 0.17*sin(13.0*u.p1.x+wp.x*19.0)+0.07*sin(23.0*u.p1.x+wp.z*14.0);
            float charred = saturate(0.32 + 0.42*sin(115.0*wp.y+wp.x*40.0) + 0.27*sin(wp.z*80.0+wp.y*30.0));
            m.albedo *= 0.24;
            emitted = float3(8.0,1.16,0.11)*(-ps.b.x)*pulse*charred*charred;
        }
    } else {
        uint2 optical = fNodes[int(node)].optics;
        float4 chem = unpackOrgan(optical.x);
        float4 condition = unpackOrgan(optical.y);
        wet = chem.z;
        if (tissue < 4.5) {
            m = makeBlade(uv,footprint,node,plantIdx,tissue,chem,condition,lower);
        } else {
            m = makeBloom(uv,footprint,tissue,plantIdx,node,chem,condition);
        }
    }
    // Derive the tangent frame from this actual strip. Slopes rotate with
    // the plant rather than retaining an arbitrary world-space direction.
    float3 tangent = dp - N*dot(N,dp);
    tangent *= orientation*rsqrt(max(1e-28,dot(tangent,tangent)));
    float3 nf = normalize(N + tangent*m.slope.x + cross(N,tangent)*m.slope.y);
    if (lower) nf = -nf;
    float lightDot = dot(nf,L);
    float ndl = saturate(lightDot);
    float ndv = saturate(dot(nf,V));
    float skyVisibility = cloudShadowTrans(wp,L);
    float visible = shadowOnPlane(wp, N, shadowTex)*skyVisibility;
    float3 sun = sunRad*visible;
    float ao = saturate(i.ao);
    float skyFraction = saturate(0.5 + 0.5*nf.y);
    // The underside sees the surrounding ground, including sunlit sand
    // outside the current leaf's shadow. A fraction of the beam removed
    // by cloud scattering re-enters the diffuse hemisphere.
    float3 incident = sunRad*saturate(L.y)/PI;
    float3 diffuse = sky + incident*(0.19*(1.0-skyVisibility));
    float3 bounce = float3(0.44,0.36,0.25)*(diffuse+incident*(0.78*skyVisibility));
    float3 front = lerp(bounce,diffuse,skyFraction)*(0.47+0.53*ao);
    float3 rear = lerp(diffuse,bounce,skyFraction)*(0.22+0.78*ao);
    float f0 = lerp(0.035,0.021,wet);
    float fresnel = FresnelSchlick(ndv, f0);
    float3 col = m.albedo*(front + sun*ndl/PI)*(1.0-fresnel);
    float forward = pow(saturate(-dot(V,L)),4.0);
    col += m.through*(rear + sun*saturate(-lightDot)*(0.80+0.81*forward)/PI);
    // The half-vector is undefined on the exact backlighting axis.
    if (ndl>0.0 && ndv>0.0) {
        float3 H = normalize(V+L);
        float specular = FresnelSchlick(saturate(dot(H,V)),f0)*ggxSpec(nf,L,V,m.roughness);
        col += sun*ndl*specular;
    }
    if (tissue==1.0) {
        // Approximate the broad specular lobe by the fraction of sky
        // around the reflected direction. The waxy top scatters less.
        float reflectedY = reflect(-V,nf).y;
        float lobe = smoothstep(-m.roughness,m.roughness,reflectedY);
        float3 reflected = lerp(bounce,diffuse,lobe);
        col += reflected*fresnel*(lower ? 0.41 : 0.62)*(0.33+0.67*ao);
    } else col += front*fresnel*(0.20+0.26*wet);
    col += emitted;
    if (u.camFwd.w < 0.5 && u.p6.w > 0.5) {
        col = applyUnderwaterFog(col, u.camPosTime.xyz, wp, sunRad, sky);
    } else {
        col = lerp(col, hazeColor(skyTex,sampSky,-V)*0.98, hazeFadeFactor(dist));
    }
    return float4(col,protectedLight(m.albedo*front*(1.0-fresnel),col));
}
