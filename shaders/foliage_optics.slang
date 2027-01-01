// Linear reflectance, hemispherical transmission and local surface slope.
// The CPU packs chemical and mechanical leaf states in two UNORM8x4 words.
float4 unpackOrgan(uint v) {
    return float4(v & 255u, (v >> 8) & 255u, (v >> 16) & 255u, v >> 24) / 255.0;
}

struct Tissue {
    float3 albedo;
    float3 through;
    float2 slope;
    float roughness;
};

// Filter periodic anatomy well before the period drops below two pixels.
float tissueBand(float x, float footprint) {
    float strength = 1.0 - smoothstep(0.12, 0.44, footprint);
    float d = abs(frac(x + 0.5) - 0.5);
    return strength * (1.0 - smoothstep(0.0, 0.075 + 0.4*footprint, d));
}

// Filter a vein of half-width h by the projected pixel footprint. As the
// vein becomes subpixel its contribution fades in proportion to width.
float veinFilter(float d, float h, float px) {
    float w = max(0.0001, 0.66*px);
    float edge = max(0.0,h-w);
    return (1.0-smoothstep(edge,h+w,abs(d))) * min(1.0,2.0*h/(h+w+edge));
}

void broadDetail(float2 uv, float2 pixel, float seed, float detail, bool lower,
                 inout float3 viable, out float rib, out float mottling, out float2 relief) {
    float x = uv.x-0.5, lateral = abs(x)*2.0;
    float t = saturate((uv.y-0.076)/0.924);
    float side = sign(x);
    float2 p = uv*float2(7.0,10.5)+seed*39.4;
    float2 variegation = float2(vnoise2(p,821u),vnoise2(p*1.91,831u))-0.5;
    float rateMottle = max(pixel.x,1.5*pixel.y);
    variegation *= 1.0-smoothstep(float2(0.036,0.018),float2(0.11,0.06),rateMottle);
    float fine = 1.0-smoothstep(0.008,0.030,rateMottle);
    float granule = 0;
    if (fine>0.0) granule = (vnoise2(p*6.17,833u)-0.5)*fine;
    mottling = detail * (0.81*variegation.x+0.59*variegation.y+0.68*granule);

    // Alternating secondary veins curve toward the tip and thin before
    // reaching the rim. The primary axis continues into the petiole.
    float pairs = 6.5+3.3*seed;
    float turn = 0.79 + 0.28*seed + 0.074*variegation.x;
    float arc = lateral*(turn+0.84*lateral)*(1.0-0.42*t);
    float stagger = 0.19*sin(t*19.0 + seed*8.0 + side*2.38);
    float phase = t*pairs - arc + side*(0.07+0.12*seed) + stagger + 0.079*variegation.y;
    float rate = (pairs+1.0)*pixel.y + (1.8+3.2*lateral)*pixel.x;
    float offset = frac(phase+0.5)-0.5;
    float taper = smoothstep(0.02,0.23,t)*smoothstep(0.0,0.04,lateral)
                * (1.0-smoothstep(0.76,1.0,lateral));
    float axisWidth = lerp(0.011,0.003,t);
    float mid = veinFilter(x,axisWidth,pixel.x);
    float resolved = 1.0-smoothstep(0.17,0.54,rate);
    float vein = veinFilter(offset,0.032-0.022*lateral,rate)*taper*resolved;
    float petiole = 1.0-smoothstep(0.075,0.165,uv.y);
    float rim = veinFilter(0.5-abs(x),0.008,pixel.x);
    float small = 0;
    if (fine>0.0) {
        float branches = 11.7*lateral + 1.7*offset + 0.66*variegation.y + 0.48*granule;
        float capillary = frac(branches+0.5)-0.5;
        small = veinFilter(capillary,0.035,23.4*pixel.x+1.7*rate)
              * (1.0-smoothstep(0.18,0.44,abs(offset))) * fine * taper;
    }
    rib = saturate(mid+0.55*vein+0.27*small+petiole)*detail;
    // Use a smooth slope on either side of the vein. A sign flip at
    // the centre would turn a tiny camera motion into a specular flash.
    float groove = offset*(1.0-2.0*abs(offset));
    float ridge = 0.24*clamp(offset*21.0,-1.0,1.0)*vein
                + (0.42+0.35*variegation.x)*groove*taper*resolved;
    float fold = clamp(x/(axisWidth+pixel.x),-1.0,1.0);
    relief = float2(fold*(mid*0.33 - 0.10*(1.0-lateral)),0);
    relief += float2(-0.51*side,0.85)*ridge;
    relief += float2(0.097,-0.05)*mottling + float2(-0.091,0.078)*granule;
    relief *= detail;
    viable *= 1.0 + 0.45*mottling + 0.14*granule;
    float3 bundle = lower ? float3(0.36,0.42,0.14) : float3(0.23,0.31,0.102);
    viable = lerp(viable,bundle,0.43*rib);
    viable = lerp(viable,float3(0.28,0.31,0.086),saturate(0.31+0.37*mottling)*rim*detail);
}

Tissue makeBlade(float2 uv, float2 footprint, float id, float plant,
                 float tissue, float4 chem, float4 condition, bool lowerSide) {
    bool sedge = tissue == 2.0625;
    bool grass = tissue == 2.0 || sedge;
    bool broad = tissue == 1.0;
    bool palm = tissue >= 3.0 && tissue < 3.5;
    bool pinna = palm && tissue < 3.25;
    bool stem = (palm && !pinna) || tissue == 2.25 || tissue == 4.25;
    float age = palm ? saturate(frac(4.0*tissue)*2.0) : 0.0;
    float label = pinna ? floor(uv.x*0.5) : 0.0;
    uv.x -= 2.0*label;
    float seed = frac(0.618034*id + 0.3467*label + 0.331*plant);
    float detail = 1.0 - smoothstep(0.045,broad ? 0.16 : 0.29,max(footprint.x,2.4*footprint.y));
    float x = uv.x - 0.5;
    float d = abs(x);
    float edge = smoothstep(0.34,0.50,d);
    float tip = smoothstep(0.6,1.0,uv.y);
    float4 leaf = saturate(chem);
    float wet = leaf.z;
    float damage = saturate(1.0-condition.x + condition.z);
    float3 viable;
    if (palm) viable = float3(0.089,0.169,0.051) * lerp(1.13,0.84,age);
    else if (broad) viable = float3(0.045,0.128,0.044);
    else if (grass) viable = sedge ? float3(0.074,0.166,0.053) : float3(0.168,0.202,0.077);
    else viable = float3(0.044,0.102,0.060);
    if (stem) viable = lerp(viable,float3(0.29,0.216,0.071),tissue==4.25 ? 0.95 : 0.40);
    viable *= 0.91 + 0.18*frac(0.4173*plant);
    viable *= lerp(float3(0.76,0.85,0.98),float3(1.21,1.13,0.84),seed);
    viable *= lerp(0.79,1.08,smoothstep(0.01,0.94,uv.y));
    float rib = 0.0;
    float mottling = 0.0;
    float2 relief = 0.0;
    if (broad && detail>0.0) {
        broadDetail(uv,footprint,seed,detail,lowerSide,viable,rib,mottling,relief);
    } else if (detail>0.0) {
        float2 pattern = uv * float2(4,23) + seed*37.0;
        mottling = (vnoise2(pattern,821u)-0.5)*detail;
        float halfWidth = 0.059 * (1.0-0.69*uv.y);
        float central = 1.0-smoothstep(0.0,halfWidth+0.8*footprint.x,d);
        float stripes = grass ? 7.0 : 13.0;
        float phase = uv.x*stripes;
        float rate = footprint.x*stripes;
        float lateral = tissueBand(phase,rate);
        rib = saturate(central+0.43*lateral)*detail;
        relief = float2(0.19*sign(x)*central,0) * detail;
        relief += float2(0.075,-0.043)*mottling;
        if (max(footprint.x,footprint.y)<0.022) {
            float speck = vnoise2(uv*float2(41,63)+seed*19.42,833u)-0.5;
            float fade = 1.0-smoothstep(0.006,0.022,max(footprint.x,footprint.y));
            mottling += 0.72*speck*fade;
            relief += float2(0.063,0.036)*speck*fade;
        }
        viable *= 1.0+0.34*mottling + 0.15*rib - 0.083*edge*detail;
    }
    // Margins and tips desiccate before the midrib. Salt and local tissue
    // health come from this organ, including after harvesting.
    float straw = (grass || pinna) ? smoothstep(0.88+0.19*seed-0.12*age,1.06+0.04*seed,uv.y) : 0.0;
    float burn = saturate(leaf.w*(0.54+edge*0.90+tip*0.54)+damage*(0.28+edge+tip)
                          + 0.38*straw);
    if (broad) {
        // Patchy injury spreads inward from exposed tissue as the leaf dries.
        float injury = saturate(leaf.w + damage*(1.0 - 0.5*condition.y));
        burn = saturate(burn + injury*(0.52*mottling + edge*(0.40+0.41*mottling) - 0.22*rib));
    }
    float senescence = saturate(leaf.y*(0.76+0.28*tip)+0.44*(1.0-leaf.x)*tip);
    if (pinna) senescence += age*age*(0.08+0.08*frac(id*0.419));
    if (grass) senescence += 0.27*smoothstep(0.60,0.99,seed);
    if (stem) senescence *= 0.4;
    senescence=saturate(senescence);
    float3 ageing = lerp(float3(0.38,0.276,0.069),float3(0.52,0.394,0.110),seed);
    float3 live = lerp(viable,ageing,senescence);
    float3 dry = lerp(float3(0.316,0.206,0.058),float3(0.43,0.368,0.214),saturate(leaf.w+seed*0.55));
    live = lerp(live,dry,burn);
    // The underside has less wax and a more diffuse pale spongy layer.
    float3 face = lowerSide ? live*float3(1.14,1.06,1.20) : live;
    // Optical path varies with turgor and vein thickness. Transmission
    // through woody axes and sheaths is much weaker than through a lamina.
    float thickness = (stem ? 2.35 : grass ? 0.78 : palm ? 1.08 : broad ? 1.0 : 1.46)
                    * (0.79 + 0.21*condition.y + (broad ? 0.43 : 0.19)*rib);
    float3 tau = (float3(1.24,1.19,1.48)+leaf.x*float3(1.82,0.40,2.05))*thickness;
    Tissue m;
    m.albedo = face*(1.0-0.26*wet);
    m.through = (1.0-m.albedo)*exp(-tau)*(1.0-0.68*burn)*(0.81+0.12*wet);
    m.slope = relief;
    m.roughness = lerp(lowerSide ? 0.57 : 0.48,0.29,wet)+0.10*(1.0-detail);
    if (broad) {
        float cuticle = lowerSide ? 0.57 : 0.43;
        m.roughness = lerp(cuticle+0.084*mottling,0.26,wet)+0.11*(1.0-detail);
    }
    return m;
}

// Bark uses local cylindrical UVs so open-air sway cannot slide the grain.
// Transverse scars mark palm leaves shed on successive growth rings.
Tissue makeBark(float2 uv, float2 footprint, float species, float node, float wet, float radius, bool root) {
    float seed = frac(0.754877*node);
    float theta = uv.x*TAU;
    float2 around = float2(cos(theta), sin(theta));
    float3 surface;
    float2 slope = 0;
    bool twig = (species==4.0 || root) && radius>0.0;
    float r = twig ? radius : 0.17;
    float3 cylinder = float3(around*r, uv.y + 3.41*seed);
    float footprintM = max(TAU*r*footprint.x,footprint.y);
    // Match the size of a shrub's lenticels to its actual cross section.
    // The coarser bark on large trunks retains its original scale.
    float patch = vnoise3(cylinder*(twig ? float3(31,31,17) : float3(6.4,6.4,4.8)),810u);
    if (twig) cylinder.xy += around.yx*(patch-0.5)*0.009 + seed*0.73;
    float split = vnoise3(cylinder*(twig ? float3(122,122,39) : float3(27,27,9)),811u);
    if (twig) {
        patch = lerp(patch,0.5,smoothstep(0.014,0.046,footprintM));
        split = lerp(split,0.5,smoothstep(0.004,0.019,footprintM));
    }
    float grain = twig ? 1.0-smoothstep(0.003,0.015,footprintM)
                       : 1.0-smoothstep(0.010,0.046,footprintM);
    float fibre = 0.0;
    float grit = 0.0;
    if (grain>0.0) {
        fibre = grain*(vnoise3(cylinder*(twig ? float3(412,412,116) : float3(81,81,24)),815u)-0.5);
        float fine = 1.0-smoothstep(0.0025,0.016,twig ? 2.8*footprintM : footprintM);
        if(fine>0.0) grit = fine*(vnoise3(cylinder*(twig ? float3(327,327,540) : float3(183,183,210)),816u)-0.5);
    }
    float pigment = saturate(0.53*patch+0.47*split+0.48*fibre+0.31*grit);
    if (root) {
        float3 plane = species==1.0 ? float3(0.221,0.177,0.130) : float3(0.150,0.102,0.068);
        surface = plane * (0.61+0.74*pigment);
        surface *= 0.93 + 0.12*smoothstep(0.14,0.53,split);
        if (species==3.0) surface *= float3(1.24,1.38,0.94);
    } else if (species==1.0) {
        float warp = vnoise2(float2(uv.y*5.8,seed*15),818u);
        float ridge = 8.3*uv.y + 0.20*around.y + 0.39*patch + 0.25*split
                    + 0.93*warp + seed + 0.13*fibre + 0.09*grit;
        float band = tissueBand(ridge,9.5*footprint.y+1.5*footprint.x);
        float lip = tissueBand(ridge+0.13,9.5*footprint.y+1.5*footprint.x);
        surface = lerp(float3(0.073,0.045,0.028),float3(0.41,0.362,0.294),pigment);
        surface *= 1.0 - (0.51+0.28*split)*band + 0.19*lip;
        slope.y = 0.41*lip-0.46*band;
    } else {
        surface = lerp(float3(0.048,0.028,0.016),float3(0.305,0.206,0.125),pigment);
        surface *= 0.58+0.57*smoothstep(0.14,0.53,split);
        if(species==3.0) surface = lerp(surface,float3(0.18,0.16,0.058),0.55);
    }
    if (twig && !root) {
        float pore = smoothstep(0.17,0.35,grit + 0.12*fibre);
        surface = lerp(surface,float3(0.40,0.34,0.23),0.40*pore);
        surface *= lerp(float3(0.79,1.13,0.73),float3(0.85,0.96,1.08),smoothstep(0.005,0.022,r));
        surface *= 1.0+0.31*fibre+0.26*grit;
    } else surface *= 1.0+0.42*fibre+0.47*grit;
    slope.x = 0.28*(split-0.5)+0.82*fibre;
    slope.y += 0.72*grit;
    if (root) slope *= 0.43;
    float lichen = smoothstep(0.62,0.85,patch+0.10*fibre)*(0.31+0.25*wet);
    Tissue m;
    m.albedo = lerp(surface,float3(0.164,0.180,0.085),lichen)*(1.0-0.38*wet);
    m.through = 0;
    m.slope = slope;
    m.roughness = lerp(0.83,0.43,wet);
    return m;
}

// Map fibres to the skin in 3D. Sampling a sphere avoids a discontinuity
// at the longitude seam and contracts both pores and scars near the poles.
Tissue makeHusk(float2 uv, float2 pixel, float age, float salt) {
    float y=cos(PI*uv.y), radius=sin(PI*uv.y);
    float2 axis=float2(cos(2*PI*uv.x),sin(2*PI*uv.x));
    float3 p=float3(axis*radius,1.24*y);
    float variant=frac(0.594*floor(uv.x*0.5)+0.318);
    float3 origin=float3(13.2,9.53,34.1)*variant;
    float px=max(6.28*radius*pixel.x,3.90*pixel.y);
    float mid=1-smoothstep(0.026,0.085,px);
    float fine=1-smoothstep(0.010,0.033,px);
    float patch=vnoise3(p*3.7+origin,861u)-0.5;
    float cortex=(vnoise3(p*float3(14,14,8.6)+origin,863u)-0.5)*mid;
    float fibre=(vnoise3(p*float3(32,32,4)+origin+patch,864u)-0.5)*mid;
    float stipple=0, grain=0;
    if(fine>0.0) {
        stipple=(vnoise3(p*68+origin,865u)-0.5)*fine;
        grain=(vnoise3(p*float3(86,86,13)+origin+fibre,867u)-0.5)*fine;
    }
    float polarity=0.47*uv.y+0.18*variant;
    float maturity=saturate(0.57*variant+0.74*age+polarity-0.17+0.44*patch+0.17*cortex);
    float3 skin=lerp(float3(0.083,0.148,0.027),float3(0.365,0.237,0.054),maturity);
    float lenticel=smoothstep(0.22,0.40,stipple+0.26*cortex)*fine;
    // Dark cork beside a paler scuffed edge. Both follow the same warped
    // surface coordinates and broaden as the fruit dries.
    float lesion=patch+0.62*cortex+0.27*fibre+0.25*grain+0.19*salt+0.10*age;
    float border=smoothstep(0.27,0.36,lesion);
    float scar=smoothstep(0.34,0.42,lesion+0.06*stipple);
    float tip=smoothstep(0.915,1.0,abs(y)+0.08*cortex+0.037*fibre);
    skin=lerp(skin,float3(0.47,0.317,0.125),0.84*border);
    skin=lerp(skin,float3(0.085,0.040,0.016),saturate(scar+0.68*lenticel+0.85*tip));
    Tissue m;
    m.albedo=skin*max(0.3,1+0.33*cortex+0.42*fibre+0.51*grain+0.42*stipple);
    m.slope=float2(0.24*fibre+0.30*grain+0.07*cortex,0.20*stipple-0.055*lenticel);
    m.roughness=0.55+0.11*scar+0.04*tip+0.10*grain;
    m.through=0;
    return m;
}

Tissue makeBloom(float2 uv, float2 footprint, float tissue, float plant, float node,
                 float4 chem, float4 condition) {
    float seed = frac(plant*0.618 + node*0.134);
    float health = condition.x;
    float senescence = chem.y;
    float wet = chem.z;
    Tissue m;
    m.slope = 0;
    m.through = 0;
    m.roughness = 0.66;
    if (tissue > 8.5) {
        // Pollen and anthers.
        m.albedo = float3(0.85,0.46,0.058)*(0.70+0.30*health);
        m.albedo *= 0.77+0.23*vnoise2(uv*16,871u);
    } else if (tissue < 5.5) {
        // Each plant keeps its own blossom palette.
        float variant = frac(plant*0.682+0.21);
        float3 petal = variant<0.42 ? float3(0.78,0.71,0.58) :
            variant<0.72 ? float3(0.66,0.26,0.33) : float3(0.74,0.48,0.114);
        float vein = tissueBand(6.0*uv.x,6.0*footprint.x);
        float throat = 1.0 - smoothstep(0.0,0.48,uv.y);
        float ramp = 0.69 + 0.24*uv.y - 0.09*vein;
        m.albedo = lerp(petal,float3(0.71,0.38,0.075),0.72*throat)*ramp;
        m.through = m.albedo*(0.25-0.12*throat)*health;
        m.slope = float2(0.28*(uv.x-0.5),0.04*vein);
        m.roughness = 0.52;
    } else if (tissue < 6.5) {
        m.albedo = lerp(float3(0.22,0.17,0.060),float3(0.59,0.41,0.18),uv.y);
        m.albedo *= 0.77+0.34*seed;
        m.through = m.albedo*0.30;
    } else if (tissue == 6.75 || tissue == 7.25) {
        bool stalk=tissue==6.75;
        float2 q=uv*(stalk?float2(19,78):float2(15,4.5));
        float fibres=(vnoise2(q,855u)-0.5)*(1-smoothstep(0.022,0.1,footprint.x));
        float edge=stalk ? 0.0 : smoothstep(0.63,1.0,uv.y+fibres*0.21);
        m.albedo=lerp(float3(0.108,0.078,0.018),float3(0.38,0.241,0.093),
                       saturate(0.19+0.87*fibres+0.65*edge+0.28*seed));
        m.slope=float2(fibres*0.44,0.04*edge);
        m.roughness=0.7;
    } else if (tissue == 7.0 && uv.x>1.5) {
        m=makeHusk(uv,footprint,senescence,chem.w);
    } else if (tissue < 7.5) {
        float fibre = vnoise2(float2(uv.x*66.0+seed,uv.y*4.0),852u);
        m.albedo = lerp(float3(0.136,0.180,0.049),float3(0.297,0.154,0.056),saturate(0.54*seed+senescence));
        m.albedo *= 0.71+0.45*fibre;
        m.slope.x = (fibre-0.5)*0.20;
        m.roughness = 0.44;
    } else if (tissue == 8.25) {
        float scale=frac(floor(uv.x*0.5)*0.613+seed);
        float grain=(vnoise2(uv*float2(8.2,3.8),857u)-0.5)*(1-smoothstep(0.04,0.28,footprint.x));
        float lip=smoothstep(0.53,0.84,uv.y+0.16*grain);
        float worn=smoothstep(0.75,0.91,uv.y+0.21*grain);
        m.albedo=lerp(float3(0.066,0.032,0.012),float3(0.32,0.149,0.060),0.42*scale+0.52*lip);
        m.albedo=lerp(m.albedo,float3(0.47,0.308,0.132),worn*0.77)*(1+0.54*grain);
        m.roughness=0.76;
        m.slope=float2(0.19*grain,0.21*(lip-worn));
    } else {
        // Overlapping scales on a helical cone.
        float sc = tissueBand(uv.y*9.0+uv.x*3.0,9.0*footprint.y+3.0*footprint.x);
        m.albedo = lerp(float3(0.24,0.15,0.074),float3(0.091,0.046,0.031),sc);
        m.slope.y = -0.23*sc;
        m.roughness = 0.77;
    }
    m.roughness *= 1.0-0.41*wet;
    m.albedo = lerp(m.albedo,float3(0.23,0.136,0.052),0.67*senescence)*(1.0-0.34*wet);
    return m;
}
