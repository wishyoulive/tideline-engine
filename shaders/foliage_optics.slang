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

Tissue makeBlade(float2 uv, float2 footprint, float id, float plant,
                 float tissue, float4 chem, float4 condition, bool lowerSide) {
    bool grass = tissue == 2.0;
    bool broad = tissue == 1.0;
    bool palm = tissue >= 3.0 && tissue < 3.5;
    bool pinna = palm && tissue < 3.25;
    bool stem = (palm && !pinna) || tissue == 2.25 || tissue == 4.25;
    float age = palm ? saturate(frac(4.0*tissue)*2.0) : 0.0;
    float label = pinna ? floor(uv.x*0.5) : 0.0;
    uv.x -= 2.0*label;
    float seed = frac(0.618034*id + 0.3467*label + 0.331*plant);
    float detail = 1.0 - smoothstep(0.045,0.29,max(footprint.x,2.4*footprint.y));
    float x = uv.x - 0.5;
    float d = abs(x);
    float edge = smoothstep(0.34,0.50,d);
    float tip = smoothstep(0.6,1.0,uv.y);
    float4 leaf = saturate(chem);
    float wet = leaf.z;
    float damage = saturate(1.0-condition.x + condition.z);
    float3 viable;
    if (palm) viable = float3(0.089,0.169,0.051) * lerp(1.13,0.84,age);
    else if (broad) viable = float3(0.057,0.139,0.045);
    else if (grass) viable = float3(0.168,0.202,0.077);
    else viable = float3(0.044,0.102,0.060);
    if (stem) viable = lerp(viable,float3(0.29,0.216,0.071),tissue==4.25 ? 0.95 : 0.40);
    viable *= 0.91 + 0.18*frac(0.4173*plant);
    viable *= lerp(float3(0.76,0.85,0.98),float3(1.21,1.13,0.84),seed);
    viable *= lerp(0.79,1.08,smoothstep(0.01,0.94,uv.y));
    float rib = 0.0;
    float mottling = 0.0;
    float2 relief = 0.0;
    if (detail>0.0) {
        float2 pattern = uv * (broad ? float2(9,14) : float2(4,23)) + seed*37.0;
        mottling = (vnoise2(pattern,821u)-0.5)*detail;
        float halfWidth = (broad ? 0.028 : 0.059) * (1.0-0.69*uv.y);
        float central = 1.0-smoothstep(0.0,halfWidth+0.8*footprint.x,d);
        float phase = broad ? (7.1+4.7*seed)*uv.y - (3.2+2.8*d)*d - 0.42*x + 0.12*mottling
                            : uv.x*(grass ? 7.0 : 13.0);
        float rate = broad ? 10.0*footprint.y+5.4*footprint.x
                           : footprint.x*(grass ? 7.0 : 13.0);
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
                    * (0.79 + 0.21*condition.y + 0.19*rib);
    float3 tau = (float3(1.24,1.19,1.48)+leaf.x*float3(1.82,0.40,2.05))*thickness;
    Tissue m;
    m.albedo = face*(1.0-0.26*wet);
    m.through = (1.0-m.albedo)*exp(-tau)*(1.0-0.68*burn)*(0.81+0.12*wet);
    m.slope = relief;
    m.roughness = lerp(lowerSide ? 0.57 : 0.48,0.29,wet)+0.10*(1.0-detail);
    return m;
}

// Bark uses local cylindrical UVs so open-air sway cannot slide the grain.
// Transverse scars mark palm leaves shed on successive growth rings.
Tissue makeBark(float2 uv, float2 footprint, float species, float node, float wet) {
    float seed = frac(0.754877*node);
    float theta = uv.x*TAU;
    float2 around = float2(cos(theta), sin(theta));
    float3 surface;
    float2 slope = 0;
    float3 cylinder = float3(around*0.17, uv.y + 3.41*seed);
    float patch = vnoise3(cylinder*float3(6.4,6.4,4.8),810u);
    float split = vnoise3(cylinder*float3(27,27,9),811u);
    float footprintM = max(1.07*footprint.x,footprint.y);
    float grain = 1.0-smoothstep(0.010,0.046,footprintM);
    float fibre = 0.0;
    float grit = 0.0;
    if (grain>0.0) {
        fibre = grain*(vnoise3(cylinder*float3(81,81,24),815u)-0.5);
        float fine = 1.0-smoothstep(0.0025,0.016,footprintM);
        if(fine>0.0) grit = fine*(vnoise3(cylinder*float3(183,183,210),816u)-0.5);
    }
    float pigment = saturate(0.53*patch+0.47*split+0.48*fibre+0.31*grit);
    if (species==1.0) {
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
    surface *= 1.0+0.42*fibre+0.47*grit;
    slope.x = 0.28*(split-0.5)+0.82*fibre;
    slope.y += 0.72*grit;
    float lichen = smoothstep(0.62,0.85,patch+0.10*fibre)*(0.31+0.25*wet);
    Tissue m;
    m.albedo = lerp(surface,float3(0.164,0.180,0.085),lichen)*(1.0-0.38*wet);
    m.through = 0;
    m.slope = slope;
    m.roughness = lerp(0.83,0.43,wet);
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
        float vein = tissueBand(5.0*uv.x,5.0*footprint.x);
        m.albedo = petal*(0.66+0.32*uv.y+0.08*vein);
        m.through = m.albedo*0.20*health;
        m.roughness = 0.50;
    } else if (tissue < 6.5) {
        m.albedo = lerp(float3(0.22,0.17,0.060),float3(0.59,0.41,0.18),uv.y);
        m.albedo *= 0.77+0.34*seed;
        m.through = m.albedo*0.30;
    } else if (tissue < 7.5) {
        float fibre = vnoise2(float2(uv.x*66.0+seed,uv.y*4.0),852u);
        m.albedo = lerp(float3(0.136,0.180,0.049),float3(0.297,0.154,0.056),saturate(0.54*seed+senescence));
        m.albedo *= 0.71+0.45*fibre;
        m.slope.x = (fibre-0.5)*0.20;
        m.roughness = 0.44;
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
