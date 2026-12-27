// GPU tile reduction of the coastal solver state for audio/foliage coupling.
// 32x20 tiles (each 32x32 cells of the 1024x640 swash grid) -> tiny 10 KB readbacks at ~20 Hz
// instead of copying 2.6 MB of full state, keeping audio/foliage coupling non-stalling.
// tileOut:      r=sum flow speed [m/s], g=sum foam F, b=max flow speed, a=wet cell count (<0 = invalid)
// tileShoreOut: r=sum shore wetness, g=sum bed dz [m], b=sum foam+wet, a=same wet count/flag
[[vk::binding(0, 0)]] Texture2D<float4> swashState;
[[vk::binding(1, 0)]] RWTexture2D<float4> tileOut;
[[vk::binding(2, 0)]] Texture2D<float4> shoreState;
[[vk::binding(3, 0)]] RWTexture2D<float4> tileShoreOut;

static const int TILE_NX = 32;
static const int TILE_NY = 20;
static const int TILE_CELLS = 32;

[shader("compute")]
[numthreads(8, 8, 1)]
void coast_tiles_main(uint3 id : SV_DispatchThreadID) {
    int tx = int(id.x);
    int ty = int(id.y);
    if (tx >= TILE_NX || ty >= TILE_NY) return;
    int x0 = tx * TILE_CELLS;
    int y0 = ty * TILE_CELLS;
    float sumSpeed = 0.0;
    float sumFoam = 0.0;
    float maxSpeed = 0.0;
    float wet = 0.0;
    float sumWetShore = 0.0;
    float sumDz = 0.0;
    float sumWetFoam = 0.0;
    bool bad = false;
    for (int j = 0; j < TILE_CELLS; ++j) {
        for (int i = 0; i < TILE_CELLS; ++i) {
            float4 s = swashState.Load(int3(x0 + i, y0 + j, 0));
            float4 sh = shoreState.Load(int3(x0 + i, y0 + j, 0));
            float h = s.x, qx = s.y, qy = s.z, F = s.w;
            if (!(h == h) || abs(h) > 3.0e38 || !(qx == qx) || abs(qx) > 3.0e38 ||
                !(qy == qy) || abs(qy) > 3.0e38 || !(F == F) || abs(F) > 3.0e38 ||
                h < -1e-6 || h > 1.0e4) {
                bad = true;
                continue;
            }
            if (sh.x == sh.x && abs(sh.x) < 1e10) sumWetShore += clamp(sh.x, 0.0, 1.0);
            if (sh.y == sh.y && abs(sh.y) < 100.0) sumDz += sh.y;
            if (h <= 0.01) continue;
            float sp = sqrt(qx * qx + qy * qy) / h;
            if (!(sp == sp) || abs(sp) > 3.0e38) { bad = true; continue; }
            sumSpeed += min(sp, 20.0);
            if (sp > maxSpeed) maxSpeed = sp;
            float Fc = clamp(F, 0.0, 1.0);
            sumFoam += Fc;
            sumWetFoam += Fc + clamp(sh.x, 0.0, 1.0) * 0.25;
            wet += 1.0;
        }
    }
    if (bad) wet = -1000000.0;
    tileOut[int2(tx, ty)] = float4(sumSpeed, sumFoam, maxSpeed, wet);
    tileShoreOut[int2(tx, ty)] = float4(sumWetShore, sumDz, sumWetFoam, wet);
}
