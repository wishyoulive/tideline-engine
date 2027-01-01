// Sub-grid sediment shading. All lengths are in metres. Keep the lattice in
// world space even when gusts turn or the material changes beneath a pixel.
[[vk::binding(16, 0)]] StructuredBuffer<WorldData> sandWorld;

// Every procedural lattice has a whole number of cells per 128 m sector.
// Add the sector in integer space, preserving sub-millimetre detail even far
// from the original coast. Unsigned arithmetic also covers negative sectors.
static const float SAND_SECTOR = 128.0;
uint2 sedimentCell(float2 cell, int2 cellsPerSector, bool skew = false) {
    uint4 region = sandWorld[0].region;
    uint sector = region.w==0u ? 0u : region.y;
    uint2 lattice = uint2(int2(cell)) + uint2(cellsPerSector)*sector;
    if (surfaceChart()) {
        // The second column of the lattice transform differs for the
        // symmetric triangular skew and the ordinary rotated sites.
        int2 stepZ = int2(skew ? cellsPerSector.y : -cellsPerSector.y,cellsPerSector.x);
        lattice += uint2(stepZ)*region.z;
    }
    return lattice;
}

// Moving by one cell adds a constant to the corresponding integer
// product (including at unsigned wraparound). Compute the global cell,
// the two products and the seed once for all four interpolation sites.
static const uint2 GRID_MUL = uint2(0x9E3779B1u,0x85EBCA77u);
uint4 latticeKeys(uint2 cell, uint seed) {
    uint2 lo = cell*GRID_MUL, hi = lo+GRID_MUL;
    uint y0 = lo.y^seed, y1 = hi.y^seed;
    return uint4(hashU(lo.x^y0), hashU(hi.x^y0), hashU(lo.x^y1), hashU(hi.x^y1));
}
// Derivatives use the same four corner values as the height field.
// The compiler can omit either component for colour- or slope-only uses.
float3 latticeField(float2 f, uint2 cell, uint seed) {
    float4 h = float4(latticeKeys(cell,seed)&0xFFFFFFu)*(1.0/16777216.0);
    float2 w = f*f*(3.0-2.0*f);
    float v = lerp(lerp(h.x,h.y,w.x),lerp(h.z,h.w,w.x),w.y);
    float2 g = 6.0*f*(1.0-f)*float2(lerp(h.y-h.x,h.w-h.z,w.y),lerp(h.z-h.x,h.w-h.y,w.x));
    return float3(v,g);
}
uint sedimentSeed(uint seed) {
    return seed ^ sandWorld[0].region.x*0xA511E9B3u;
}

// Reuse the same four hashes for the height and its two analytic derivatives.
// The gradient is with respect to the rotated lattice, returned in XZ order.
float3 sandRelief(float2 p, float frequency, float2 axis, uint seed) {
    float2 basis = round(float2(axis.x,-axis.y)*(frequency*SAND_SECTOR));
    int2 stride = int2(basis);
    float2 q = (basis*p.x + float2(-basis.y,basis.x)*p.y)/SAND_SECTOR;
    float2 ip = floor(q), f = q-ip;
    float3 field = latticeField(f,sedimentCell(ip,stride),sedimentSeed(seed*0xC2B2AE3Du));
    float2 along = normalize(float2(basis.x,-basis.y));
    return float3(field.x-0.5, along*field.y + float2(-along.y,along.x)*field.z);
}

// Sample the same bilinear bed used by the vertex stage and differentiate
// its live Exner displacement analytically. No additional texture fetches.
float4 mobileBed(Texture2D<float4> state, float2 p, float inside, out float2 gradient) {
    gradient = 0.0;
    if (inside<0.5) return 0.0;
    float2 q = (p-float2(SWASH_X0,SWASH_Z0))/SWASH_CELL-0.5;
    int2 cell = int2(floor(q));
    float2 w = frac(q);
    int2 limit = int2(SWASH_NX-1,SWASH_NZ-1);
    int2 a = clamp(cell,int2(0,0),limit), b = clamp(cell+1,int2(0,0),limit);
    float4 x0 = state.Load(int3(a,0)), x1 = state.Load(int3(b.x,a.y,0));
    float4 z0 = state.Load(int3(a.x,b.y,0)), z1 = state.Load(int3(b,0));
    float4 low = lerp(x0,x1,w.x), high = lerp(z0,z1,w.x);
    gradient = float2(lerp(x1.g-x0.g,z1.g-z0.g,w.y),high.g-low.g)/SWASH_CELL;
    return lerp(low,high,w.y);
}

// Combine two neighbouring, stationary ripple trains. Turning the wind fades
// between them without sliding a whole sheet of sand about the world origin.
// Project the footprint onto the wavevector so a grazing camera can still
// resolve the transverse ripple pattern. Filter each harmonic separately.
float3 sandRipple(float2 p, float2 axis, float3 warp, float2 dx, float2 dy) {
    float2 k = 38.0*axis;
    // A whole number of cycles per east-west sector avoids phase resets.
    k.x = round(k.x*(SAND_SECTOR/TAU))*(TAU/SAND_SECTOR);
    if (surfaceChart()) k.y = round(k.y*(SAND_SECTOR/TAU))*(TAU/SAND_SECTOR);
    float phase = dot(p,k) + warp.x;
    float2 grad = k + warp.yz;
    float2 width = float2(dot(grad,dx),dot(grad,dy));
    float a = exp2(-0.105*dot(width,width));
    float s, c;
    sincos(phase,s,c);
    float a2 = a*a;
    float hi = a2*a2;
    // A steeper lee face and a long stoss slope. A crest also sorts the
    // coarser matrix. Integrate away its colour modulation with its slope.
    return float3(a*s + 0.44*hi*s*c, grad*(a*c + 0.44*hi*(c*c-s*s)));
}

float3 aeolianBed(float2 p, float2 dx, float2 dy, float3 warp) {
    float2 wind = u.p12.xy;
    if (surfaceChart()) {
        float4 b = sandWorld[0].materialBasis;
        wind = float2(dot(wind,b.xy),dot(wind,b.zw));
        wind *= rsqrt(max(dot(wind,wind),1e-8));
    }
    float2 cardinal = abs(wind.x) > abs(wind.y) ? float2(1,0) : float2(0,1);
    float2 diagonal = float2(0.70710678,wind.x*wind.y<0.0 ? -0.70710678 : 0.70710678);
    float weight = smoothstep(0.0,1.0,2.0*abs(wind.x*wind.y));
    // Each orientation has an oblique companion. Interference interrupts
    // long, parallel crests. Pair weights go to zero before switching axes.
    float3 bed = 0.0;
    if (weight<1.0) {
        float2 oblique = cardinal*1.29 + float2(-cardinal.y,cardinal.x)*0.27;
        bed = sandRipple(p,cardinal,warp,dx,dy)*0.72
            + sandRipple(p,oblique,-0.8*warp,dx,dy)*0.38;
    }
    if (weight>0.0) {
        float2 oblique = diagonal*1.29 + float2(-diagonal.y,diagonal.x)*0.27;
        float3 other = sandRipple(p,diagonal,warp,dx,dy)*0.72
                     + sandRipple(p,oblique,-0.8*warp,dx,dy)*0.38;
        bed = lerp(bed,other,weight);
    }
    return bed;
}

// A random site per cell with a finite support. At +/-0.29 cell jitter and
// <=0.38 cell radius, the nearest four cells include all possible fragments
// and their contact penumbrae. Pack site coordinates, size and occupancy in
// one hash. Only resolve mineral, aspect and orientation for the winner.
struct SandSite {
    float2 offset;
    float radius;
    float coverage;
    uint key;
};
SandSite sandSite(float2 p, float frequency, float occupancy, uint seed) {
    const float2 axis = float2(0.8,0.6);
    // Site frequencies are multiples of five, so the 3:4:5 rotation
    // also has exact, integer cell offsets between neighbouring sectors.
    float2 basis = round(float2(axis.x,-axis.y)*(frequency*SAND_SECTOR));
    float2 q = (basis*p.x + float2(-basis.y,basis.x)*p.y)/SAND_SECTOR;
    float2 base = floor(q-0.5);
    uint4 keys = latticeKeys(sedimentCell(base,int2(basis)),sedimentSeed(seed));
    float least = 1.0;
    float2 offset = 2.0;
    float radius = 0.2, eligibility = -1.0;
    uint key = 0u;
    [unroll]
    for (int j=0;j<4;++j) {
        float2 cell = base+float2(j&1,j>>1);
        uint h = keys[j];
        float2 r = float2(h&255u,(h>>8)&255u)*(0.58/255.0)-0.29;
        float2 d = q-cell-0.5-r;
        float size = 0.12 + 0.26 * (float((h>>16)&255u)/255.0);
        float metric = dot(d,d) - size*size;
        float weight = occupancy - (float(h>>24)+0.5)/256.0;
        bool take = metric<least && weight > -0.045;
        least = take ? metric : least;
        offset = take ? d : offset;
        radius = take ? size : radius;
        eligibility = take ? weight : eligibility;
        key = take ? h : key;
    }
    // Transform and smooth the winner once, preserving first-site ties.
    SandSite best;
    best.offset = least<1.0 ? axis*offset.x + float2(-axis.y,axis.x)*offset.y : float2(2,2);
    best.radius = radius;
    best.coverage = smoothstep(-0.045,0.045,eligibility);
    best.key = key;
    return best;
}

// The sorted tail contains shell splinters, weathered lithics and quartz.
// They are embedded in the matrix. Shade a chipped cap, contact shadow and
// curved growth lines in the fragment's own frame, never in screen space.
void lagFragments(float2 p, float pix, float frequency, uint seed,
                  float abundance, float shells, float wet, float pack,
                  inout float3 albedo, inout float2 slope, inout float polish) {
    float pitch = pix*frequency;
    if (pitch>=0.49 || abundance<=0.0) return;
    SandSite site = sandSite(p,frequency,abundance,seed);
    float2 r = site.offset / site.radius;
    if (dot(r,r)>2.56) return;
    uint bits = hashU(site.key^0x7577DF21u);
    float2 axis = normalize(float2(bits&255u,(bits>>8)&255u)-127.5);
    float2 side = float2(-axis.y,axis.x);
    float m = float((bits>>16)&255u)/255.0;
    float kind = float(bits>>24)/256.0;
    bool shell = kind<shells;
    float squash = lerp(1.04,1.84,m)+(shell ? 0.44 : 0.0);
    float2 v = float2(dot(r,axis),dot(r,side)*squash);
    float d = dot(v,v);
    // Truncate two sides for an uneven, angular outline.
    float cut = max(1.75*v.x - 0.45*v.y + 0.9 - m, -1.7*v.y + 0.34*v.x);
    d = max(d,cut*(shell ? 0.94 : 0.63));
    float filter = pitch/site.radius;
    float aa = clamp(filter*1.2,0.04,1.0);
    float vis = site.coverage*(1.0-smoothstep(0.045,0.49,pitch));
    float mask = (1.0-smoothstep(1.0-aa,1.0+aa,d))*vis;
    float cap = saturate(1.0-d);
    float2 normal = axis*v.x + side*v.y*squash;
    float3 mineral = lerp(float3(0.13,0.115,0.104),float3(0.66,0.63,0.54),m);
    if (shell) {
        float rib = sin(25.0*(v.x+0.31*v.y*v.y)) * noiseAA(filter,3.9);
        mineral = lerp(float3(0.64,0.43,0.27),float3(0.89,0.85,0.78),m) * (1.0+0.12*rib);
        normal = normal*0.46 + axis*(0.20*rib);
    } else if (kind>0.86) {
        mineral = lerp(float3(0.27,0.15,0.07),float3(0.78,0.73,0.62),m);
    }
    float lift = 1.0-0.55*pack;
    // Occlude a narrow contact band, offset a little down-sun according
    // to the exposed height. The displaced cap tapers before the cell edge.
    float2 shift = u.sunDir.xz*(0.36*lift/(0.7+saturate(u.sunDir.y)));
    float2 vs = v + float2(dot(shift,axis),dot(shift,side)*squash);
    float shadow = 1.0-smoothstep(0.5,1.22+aa,dot(vs,vs));
    float ring = 1.0-smoothstep(0.85,1.65+aa,d);
    float shade = (0.21*ring + 0.47*shadow)*(1.0-smoothstep(1.8,2.56,dot(r,r)));
    albedo *= 1.0 - shade*vis*lift;
    mineral *= (0.79 + 0.21*cap)*(1.0 - (shell ? 0.22 : 0.47)*wet);
    albedo = lerp(albedo,mineral,mask);
    slope = lerp(slope,-normal*(0.54*lift),mask);
    // Wet, polished grains have a narrower lobe than the porous bed.
    // Collapse the response smoothly as a facet falls below a pixel.
    float smoothness = shell ? 0.72 : 0.42 + 0.51*kind;
    polish = lerp(polish,smoothness*(1.0-smoothstep(0.07,0.56,filter)),mask);
}

// Unresolved grains affect the mean slope and colour over a footprint.
// Use independent, variance-normalised lanes on a triangular grid, without
// painting square cells into the normal map. Adjacent levels share exactly
// the same world-space samples at the transition between them.
float3 sedimentRandom(uint2 products, uint seed) {
    uint key = hashU(products.x^products.y^seed);
    return float3(key&1023u,(key>>10)&1023u,(key>>20)&1023u)*(1.0/1023.0)-0.5;
}
float3 sedimentNoise(float2 q, uint level) {
    // A rational skew near (sqrt(3)-1)/2 keeps sector offsets integral
    // from the coarsest 8 cells/m band through every power of two above it.
    const float skew = 375.0/1024.0;
    const float unskew = skew/(1.0+2.0*skew);
    int2 stride = int2(1399,375)*int(1u<<(level-3u));
    uint seed = sedimentSeed(level*0xAFB42FCDu);
    float2 i = floor(q+(q.x+q.y)*skew);
    float2 r0 = q-i+(i.x+i.y)*unskew;
    float2 axis = r0.x>r0.y ? float2(1,0) : float2(0,1);
    float2 r1 = r0-axis+unskew;
    float2 r2 = r0-1.0+2.0*unskew;
    float3 w = max(0.5 - float3(dot(r0,r0),dot(r1,r1),dot(r2,r2)),0.0);
    w *= w;
    w *= rsqrt(max(dot(w,w),1e-8));
    uint2 lo = sedimentCell(i,stride,true)*GRID_MUL;
    uint2 hi = lo+GRID_MUL;
    uint2 mid = r0.x>r0.y ? uint2(hi.x,lo.y) : uint2(lo.x,hi.y);
    return w.x*sedimentRandom(lo,seed) + w.y*sedimentRandom(mid,seed)
         + w.z*sedimentRandom(hi,seed);
}
float3 sedimentBands(float2 p, float pix, float diameter) {
    float level = clamp(log2(0.46/max(pix,0.00019)),3.0,12.0);
    uint id = uint(floor(level));
    float2 q = p*float(1u<<id);
    float f = smoothstep(0.0,1.0,frac(level));
    float3 a = sedimentNoise(q,id);
    float3 b = sedimentNoise(q*2.0,id+1u);
    float variance = saturate(diameter/max(pix,1e-5));
    return lerp(a,b,f)*sqrt(variance/(1.0-2.0*f*(1.0-f)));
}

float4 sedimentBlend(int property, float dune, float gravel) {
    float4 fines = lerp(sandWorld[0].mat[MAT_SAND].p[property],
                        sandWorld[0].mat[MAT_DUNE_SAND].p[property],dune);
    return lerp(fines,sandWorld[0].mat[MAT_GRAVEL].p[property],gravel);
}

// The smallest resolved grains carry mineral-specific tints and slopes.
// For sub-pixel grains the bed's bulk colour and roughness already include
// their ensemble. Do not scatter bright hash noise into distant pixels.
void mineralMatrix(float2 p, float pix, float diameter, float dune, float gravel, float wet,
                   float loose, inout float3 albedo, inout float2 slope) {
    const float frequency = 2780.0;
    float f = pix*frequency;
    if (f>=0.76) return;
    float4 minerals = sedimentBlend(3,dune,gravel);
    SandSite site = sandSite(p,frequency,1.0,0x714A61D9u);
    float2 v = site.offset * (0.00025/(diameter*(site.radius+0.17)));
    float d = dot(v,v);
    float aa = clamp(f*3.2,0.08,1.4);
    float vis = 1.0-smoothstep(0.12,0.76,f);
    float coverage = (1.0-smoothstep(1.0-aa,1.0+aa,d))*vis;
    float pick = float(site.key>>24)/256.0;
    float3 ratio = pick<minerals.x ? float3(1.17,1.19,1.23) :
                   pick<minerals.x+minerals.y ? float3(0.94,0.73,0.59) :
                   pick<1.0-minerals.w ? float3(0.51,0.56,0.63) : float3(0.17,0.18,0.21);
    albedo *= (1.0-0.15*vis) + coverage*(ratio-0.80);
    slope -= v * (0.40*coverage*loose*(1.0-0.42*wet));
}
