// GPU tile reduction of the coastal solver state for acoustic/audio coupling.
// 32x20 tiles (each 32x32 cells of the 1024x640 swash grid) -> tiny 10 KB readback at ~20 Hz
// instead of copying 2.6 MB of full state, keeping the audio path non-stalling.
// Output per tile: r=sum flow speed over wet cells [m/s], g=sum foam F over wet cells,
// b=max flow speed [m/s], a=wet cell count (negative flag if any non-finite/invalid cell).
[[vk::binding(0, 0)]] Texture2D<float4> swashState;

[[vk::binding(1, 0)]] RWTexture2D<float4> tileOut;

static const int TILE_NX = 32;
static const int TILE_NY = 20;
static const int TILE_CELLS = 32; // 32 * 32 = 1024 = SWASH_NX, 20 * 32 = 640 = SWASH_NZ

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
    bool bad = false;
    for (int j = 0; j < TILE_CELLS; ++j) {
        for (int i = 0; i < TILE_CELLS; ++i) {
            float4 s = swashState.Load(int3(x0 + i, y0 + j, 0));
            float h = s.x, qx = s.y, qy = s.z, F = s.w;
            // strict finite/bounds validation (mirrors CPU fallback validation)
            if (!(h == h) || abs(h) > 3.0e38 || !(qx == qx) || abs(qx) > 3.0e38 ||
                !(qy == qy) || abs(qy) > 3.0e38 || !(F == F) || abs(F) > 3.0e38 ||
                h < -1e-6 || h > 1.0e4) {
                bad = true;
                continue;
            }
            if (h <= 0.01) continue;
            float sp = sqrt(qx * qx + qy * qy) / h;
            if (!(sp == sp) || abs(sp) > 3.0e38) { bad = true; continue; }
            sumSpeed += min(sp, 20.0);
            if (sp > maxSpeed) maxSpeed = sp;
            sumFoam += clamp(F, 0.0, 1.0);
            wet += 1.0;
        }
    }
    if (bad) wet = -1000000.0;
    tileOut[int2(tx, ty)] = float4(sumSpeed, sumFoam, maxSpeed, wet);
}
