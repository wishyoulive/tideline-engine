// Canonical material / rock / shore shared definitions (CPU mirror: src/world/shore_state.h).
// No descriptor bindings here so every shader (graphics + compute, include-common or not) can use it.

struct MaterialRec { float4 p[8]; };
struct RockRec {
    float4 centerRad;
    float4 radiiRot;
    float4 ident;
    float4 mass;
    float4 strata;
    float4 strataColA;
    float4 strataColB;
    float4 cavity;
    float4 cavity2;
    float4 mineralMix;
    float4 clast;
    float4 joints[5];
    float4 pad[16];
};
struct WorldData {
    MaterialRec mat[32];
    RockRec rock[64];
    uint4 region; // seed variation, two signed material tile indices, sector width in metres
    float4 materialBasis;
    float4 materialOrigin;
    float4 habitat;
};

static const int MAT_SAND = 0;
static const int MAT_GRAVEL = 1;
static const int MAT_DUNE_SAND = 2;
static const int MAT_SANDSTONE = 3;
static const int MAT_GRANITE = 4;
static const int MAT_BASALT = 5;
static const int MAT_GNEISS = 6;
static const int MAT_CLIFF = 7;

static const int MF_ROCK = 1;
static const int MF_ERODIBLE = 2;
static const int MF_GRAVEL = 4;
static const int MF_COHESIVE = 8;
static const int MF_OBSTACLE = 16;
static const int MF_CLIFF = 32;

int matIdFromTex(float4 m) { return int(m.r * 255.0 + 0.5); }
int matFlagsFromTex(float4 m) { return int(m.g * 255.0 + 0.5); }
float matD50FromTex(float4 m) { return 5e-5 * exp2(m.b * 11.0); }
float matManningMulFromTex(float4 m) { return m.a * 2.5; }

// Shared equilibrium capillary wetness formula (used by shore_step and shader fallback).
float canonicalCapillaryWetness(float bedY, float seaLevel, float capillary) {
    return saturate(1.0 - (bedY - seaLevel) / max(capillary, 1e-4));
}

float shorelineSafe(float v) {
    return (v == v && abs(v) < 1e20) ? v : 0.0;
}
