# Pass 3 — post-merge water/foam regression fixes

Reproduced user screenshots: normal close-up water turned into flat pastel-blue sheet with
black/blue blobs after ~15 s simulated (900 frames), with foam population ON; setting
`swash.foam.population 0` or `FtMax=FrMax=0` restored normal water.

Root causes & fixes:
1. W3 foam population entrainment was tuned against old swell forcing; with W1 JONSWAP/WaveUB
   swash TKE/breaking pumped Ft/Fr/Gb to caps across the surf zone in ~15 s. Recalibrated
   defaults in main.cpp/swash.h: C_brk 0.060->0.0009 m, C_tke 0.006->0.00015 m,
   raftYield 0.06->0.012, kRaft 0.06->0.12 1/s, kThick0 0.55->0.8 1/s,
   FtMax 0.08->0.003 m, FrMax 0.03->0.00012 m, GbMax 0.05->0.0002 m.
2. Bubble column (applyBubbleColumn in foam.slang) made even tiny Gb opaque pastel-blue:
   reduced optical depth factor 0.15->0.010 and tau_b clamp 12->2, min bubble radius 5e-5,
   backscatter coefficient 0.35->0.12.
3. Foam slab lighting at low sun/grazing read as blue sky paint: foam now uses rough-slab
   effective cosine (ndl*1.5+0.22), partial neutralization of sky ambient (80% toward luminance)
   and stronger sun contribution in foam.slang.
4. Far-field whitecap patch hash cells (0.8x0.4 m) aliased into black stipple dots in aerial/
   distant views: oceanWhitecapSample now takes pixFoot and blends patch/detail toward mean
   coverage when sub-pixel.

Verified: headless exact user close-up camera warmup 900 (~15 s) now keeps normal dark rippled
water with sparse lacy white/grey foam instead of pastel sheet/black blobs; preset1 golden shot
normal; ~17 ms @640x360 during test. Remaining art tuning: lacy foam contrast/distance breakup,
cloud detail, terrain color blend, extreme wind1000+sea5 Exner aftermath behavior.
