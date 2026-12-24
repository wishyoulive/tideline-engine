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

Second fix batch (art + extreme-state cleanup):
5. Terrain/rock lighting de-saturated: removed leftover W5 pre-W1 sun multipliers
   (terrain sunRadFull*3.10 -> 1.0, rock *1.80 -> 1.15) and rebalanced ambient/Lambert so sand/
   grass are no longer neon orange/yellow under W1 calibrated sunset radiometry; sand albedo
   shifted slightly toward neutral quartz; post.saturation default 1.04 -> 0.98.
6. Terrain brown strip: reduced W5 ridged gully erosion depth (0.85 -> 0.25 m) so inland grass
   no longer shows a bare brown road-like swath.
7. Extreme storm aftermath: shore.maxDz 0.25 -> 0.06 m, shore.exner.erode 1e-4 -> 6e-5 m/s,
   shore.dryTau 90 -> 45 s so wind1000/sea5 Exner excavation and wet persistence relax to a
   believable scale instead of leaving huge wavy bed craters.
8. Cloud detail: cloud domain scale 14000 -> 10500 m, added second shape octave in cloudCore,
   three-octave detail erosion in cloudDensity with sharper threshold — smaller, more ragged
   cumulus silhouettes with crisp edges instead of giant soft blobs.

Realism recovery pass (why merged build looked flatter than pre-merge W1):
- Terrain/rock lighting was inconsistent after W5/W2 merge: W1 calibrated ocean radiometry, but
  terrain kept W5 sunRadFull*3.10 and rock W2 *1.80 with old sky-sample ambient, producing neon
  sand/grass and flat/plastic rocks. Rebalanced terrain to sunRadFull*2.4 + sky-sample ambient and
  rock to *1.80 + sky-sample ambient; restored warm/golden contrast.
- W2 rock shader rewrite had lost the old rock's rich surface detail: restored visible mineral
  grains (lower freq so not AA-erased), 3D fracture/vein network, multi-scale fbm normal bump
  (coarse 13x + fine 38x), stronger mottling/lichen/moss, sun-bleached crust and natural lift.
- W5 cloud raymarch produced giant soft blobs from the coarse 64^3 shape volume: added second shape
  octave, gentle procedural sub-voxel silhouette noise (tuned so edges are ragged, not shredded),
  three-octave detail erosion and finer domain scale (10.5 km).
- Sand micro-detail: re-enabled medium-footprint grain variation and neutralized albedo slightly.
- post.saturation restored nearby default 1.06.

Foam visual realism pass (physics state kept):
- W3 applyFoamPopulation used low-frequency 3D value noise -> soft blobs; rewrote coverage detail
  with warped open cellular lace (worley2 big/fine bubble holes + high-freq 3D strands), narrower
  smoothstep edges, thickness/normal modulation, and distance AA blending to mean coverage.
- Foam slab lit too blue/lilac (sky ambient and KM water absorption tint): nearly neutralized sky
  ambient toward luminance, boosted rough-slab sun component + small neutral fill, brighter wet
  sheen/sparkle -> foam reads cream/white with cool shadows.
- Kept W3 population physics state/caps calibrated earlier so normal play doesn't saturate.

Cloud 3D fly-through pass:
- Sky raymarch now starts from the real world camera position u.camPosTime.xyz (was fixed at
  origin/4 m) and uses a general ray/slab intersection for upward, horizontal and descending rays;
  weather map is anchored at mid-slab world position, so clouds stay fixed in world space and
  flying above/through the slab behaves correctly.
- Added post-pass cloud interception (post bindings 5/6/7/8: cloudNoiseTex, cloudShapeTex,
  sampNoise, skyTex): when camera is inside/above the slab, rays are sampled through the cloud
  slab and composited in front of terrain/ocean; inside a dense local cloud cell the frame fades
  to white/grey cloud whiteout. Ground cameras skip this pass (zero cost), sky shader still draws
  clouds above horizon.
- Cloud color neutralized toward white/grey instead of lavender overcast; opacity tuned so above-
  deck view reveals ocean/terrain through breaks at default cloud cover.
