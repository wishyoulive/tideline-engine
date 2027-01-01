#include "core/params.h"
#include "physics/engine/cloud_light.h"
#include "core/pack.h"
#include "sim/checkpoint.h"
#include "sim/mission.h"
#include "core/resolutions.h"
#include "gpu/vk.h"
#include "physics/engine/foam_admission.h"
#include "render/renderer.h"
#include "world/world.h"
#ifndef TL_HEADLESS
#include "app/interactive.h"
#endif
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <sstream>
#include <chrono>
#include <algorithm>
#include <charconv>
#include <cstdlib>

using namespace tl;

static void defineParams(bool interactive){
    auto& P = Params::I();
    P.define("sun.elevation", 4.0, "deg", "Sun elevation above the horizon (0 = horizon)", -10.0, 90.0);
    P.define("sun.azimuth", -9.0, "deg", "Sun azimuth (0 = toward -Z ocean, positive toward +X)", -180.0, 180.0);
    P.define("sun.intensity", 6.0, "1", "Top-of-atmosphere solar radiance scale; atmosphere extinction reddens it physically", 0.0, 100.0);
    P.define("sun.temperatureK", 5772, "K", "Emitter colour temperature at fixed photopic intensity", 1800, 20000);
    P.define("sun.color.r", 1.0, "1", "Solar spectrum tint red (top of atmosphere; default white)", 0.0, 4.0);
    P.define("sun.color.g", 1.0, "1", "Solar spectrum tint green (top of atmosphere; default white)", 0.0, 4.0);
    P.define("sun.color.b", 1.0, "1", "Solar spectrum tint blue (top of atmosphere; default white)", 0.0, 4.0);
    P.define("sky.haze", 0.55, "1", "Aerosol/haze multiplier for sky scattering and horizon glow", 0.0, 5.0);
    P.define("sky.clouds", 0.16, "1", "Cloud cover 0..1 (cumulus deck + high cirrus, physically lit)", 0.0, 1.0);
    P.define("rock.pores", 1, "1", "Exchange air, brine and heat through boulders and fractures", 0, 1);
    P.define("weather.pressure", 101325, "Pa", "Local surface pressure for pore ventilation and bubble expansion", 20000, 180000);
    P.define("ocean.absorption550", 0.018, "1/m", "Particle absorption at 550 nm in addition to pure water", 0, 1);
    P.define("ocean.backscatter550", 0.0044, "1/m", "Particle backscattering at 550 nm in addition to pure water", 0, 0.12);
    P.define("ocean.salinity", 35.0, "g/kg", "Dissolved salt in sea spray for rock efflorescence (0 fresh water)", 0.0, 250.0);
    P.define("ocean.tide", 0.0, "m", "Sea level relative to the heightfield datum", -5.0, 5.0);
    P.define("ocean.swell", 1.0, "1", "Primary swell amplitude multiplier", 0.0, 4.0);
    P.define("ocean.choppiness", 0.6, "1", "Wave crest sharpness / chop", 0.0, 2.0);
    P.define("ocean.foam", 0.85, "1", "Whitewater / foam amount", 0.0, 2.0);
    P.define("ocean.roughness", 0.09, "1", "Microfacet roughness of water surface", 0.01, 0.5);
    P.define("sand.wetness", 1.0, "1", "Wet-sand and swash film strength", 0.0, 2.0);
    P.define("sand.ripples", 1.0, "1", "Sand ripple strength", 0.0, 2.0);
    P.define("wind.speed", 4.5, "m/s", "Wind speed driving waves, dust, spray and vegetation", 0.0, 80.0);
    P.define("wind.fetch", 15000.0, "m", "Wind fetch for the JONSWAP wind-sea spectrum (onshore component scales it)", 50.0, 200000.0);
    P.define("post.exposure", 1.0, "1", "Manual exposure multiplier", 0.05, 10.0);
    P.define("post.bloom", 0.65, "1", "Bloom strength", 0.0, 3.0);
    P.define("post.bloomThreshold", 0.95, "1", "HDR luminance threshold for energy-aware bloom prefilter", 0.05, 8.0);
    P.define("post.bloomKnee", 0.45, "1", "Soft-knee width for bloom threshold", 0.01, 4.0);
    P.define("post.saturation", 1.06, "1", "Post-ACES saturation (bounded to avoid highlight blowout)", 0.6, 1.3);
    P.define("post.flare", 0.40, "1", "Subtle physical lens flare strength (0 = off)", 0.0, 2.0);
    P.define("post.godrays", 0.35, "1", "Subtle screen-space sun shaft strength (0 = off)", 0.0, 2.0);
    P.define("sky.cloud.steps", 0.0, "1", "Volumetric cloud ray-march steps (0 = auto from render.quality)", 0.0, 64.0);
    P.define("sky.cloud.shadowSteps", 0.0, "1", "Cloud self-shadow march steps (0 = auto from render.quality)", 0.0, 12.0);
    P.define("sky.cloud.scale", 1.0, "1", "Volumetric cloud shape scale multiplier", 0.3, 3.0);
    P.define("sky.cloud.base", 1250.0, "m", "Cloud slab base altitude (flat condensation base)", 300.0, 5000.0);
    P.define("sky.cloud.top", 2900.0, "m", "Cloud slab top altitude (domed cumulus tops)", 600.0, 8000.0);
    P.define("sky.cloud.density", 0.010, "1/m", "Cloud extinction coefficient scale", 0.001, 0.2);
    P.define("sky.cloud.phase", 0.68, "1", "Cloud Henyey-Greenstein forward scattering anisotropy", 0.0, 0.95);
    P.define("sky.cloud.ambient", 0.85, "1", "Cloud sky-ambient multiple-scatter fill", 0.0, 2.0);
    P.define("sky.cloud.windX", 5.0, "m/s", "Cloud drift velocity X", -100.0, 100.0);
    P.define("sky.cloud.windZ", 1.8, "m/s", "Cloud drift velocity Z", -100.0, 100.0);
    P.define("render.quality", 1.0, "1", "Render quality tier: 0 low, 1 medium, 2 high (cloud steps/flare taps)", 0.0, 2.0);
    P.define("render.sharpness", 0.35, "1", "Local contrast recovery when upscaling the scene (0 = off)", 0.0, 1.0);
    P.define("render.textureMiB", 0.0, "MiB", "Soft texture budget, 0 uses the GPU heap budget", 0.0, 8192.0);
    P.define("render.targetFps", interactive ? 60.0 : 0.0, "fps", "Viewer and benchmark GPU frame target, 0 locks the requested scale", 0.0, 144.0);
    P.define("render.cloudScale",0,"1","Sky radiance resolution relative to the scene (0 auto, 0.25 to 1 fixed)",0,1);
    P.define("lod.enabled", 1.0, "1", "Adaptive detail for the active scene and its simulations", 0.0, 1.0);
    P.define("lod.errorPixels", 1.0, "px", "Target projected feature error in internal scene pixels", 0.1, 4.0);
    P.define("lod.near", 8.0, "m", "Always use full detail within this distance of the viewer", 2, 100);
    P.define("lod.maxLevel", 2.0, "1", "Slow state update stride limit as a power of two (0, 1, 2, 3)", 0, 3);
    P.define("ocean.lod", 1.0, "1", "Offshore geometry error sensitivity", 0.5, 3.0);
    P.define("terrain.detail", 1.0, "1", "Terrain geometry error sensitivity", 0.5, 3.0);
    P.define("lod.waveCfl", 1.0, "1", "Plan coastal steps from measured wave speeds with a safety margin", 0.0, 1.0);
    P.define("lod.dryCoast", 1, "1", "On dry inland charts advance soil and weather without the ocean flow solve", 0, 1);
    P.define("render.culling",1,"1","Cull geometry against each view volume, including the sun and reflection",0,1);
    P.define("render.waterPrepass", 1, "1", "Reject hidden material shading beneath opaque water", 0, 1);
    P.define("render.terrainVariants", 1, "1", "Specialize the ordinary and reflected terrain passes", 0, 1);
    P.define("refl.scale", 0.5, "1", "Reflection width and height relative to scene", 0.25, 0.5);
    P.define("post.bloomScale", 0.5, "1", "Bloom width and height relative to scene", 0.25, 0.5);
    P.define("render.scale", 1.0, "1", "3D scene scale, or upper limit with adaptive resolution. UI stays at output size", 0.25, 1.0);
    P.define("render.hands",1,"1","Show articulated hands while carrying an object",0,1);
    P.define("render.upscale",3,"1","At 80% scale or below, 0 full-size post, 1 linear, 2 cubic, 3 auto by quality",0,3);
    P.define("perf.log", 1.0, "1", "Log per-pass GPU timestamp diagnostics (1 = on)", 0.0, 1.0);
    P.define("perf.breakdown",0,"1","Time individual draws and CPU preparation for profiling",0,1);
    P.define("post.grain", 0.0, "1", "Filmic grain strength (default off for clean image)", 0.0, 0.5);
    P.define("post.vignette", 1.0, "1", "Vignette strength", 0.0, 2.0);
    P.define("shadow.bias", 0.000004, "1", "Shadow depth bias", 0.0, 0.05);
    P.define("shadow.strength", 1.0, "1", "Shadow strength 0..1", 0.0, 1.0);
    P.define("render.rayTracing",0,"1","Near terrain contact shadows and sky visibility via Vulkan ray queries",0,1);
    P.define("render.rayMiB",64,"MiB","Limit for local ray geometry, acceleration structures and build workspace",0,256);
    P.define("render.indirect",3,"1","Local diffuse exchange (0 off, 1 short, 2 detailed, 3 by render quality)",0,3);
    P.define("shadow.atlasMax", 4096, "px", "Maximum resident D32 atlas width before memory budgeting", 512, 8192);
    P.define("shadow.rate", 12, "Hz", "Nearest moving shadow refresh frequency, 0 for edits and camera changes only", 0, 120);
    P.define("shadow.sunRadius", 0.2665, "deg", "Apparent solar radius for contact hardening", 0, 2);
    P.define("shadow.terrain", 1, "1", "Terrain and deformed shore cast shadows", 0, 1);
    P.define("shadow.size", 2048.0, "px", "Local shadow resolution over 56 m, up to 32K on resident pages", 512.0, 32768.0);
    P.define("shadow.pages", 4, "tiles/frame", "Refresh budget for the 16K and 32K shadow detail atlas, zero uses clipmaps alone", 0, 8);
    P.define("particles.dustDensity", 1.0, "1", "Wind-driven sand grain emission multiplier", 0.0, 3.0);
    P.define("render.fov", 56.0, "deg", "Vertical field of view", 20.0, 110.0);
    P.define("refl.enabled", 1.0, "1", "Planar water/wet-sand reflections (0 = sky reflection only)", 0.0, 1.0);
    P.define("fabric.substeps", 8, "1", "Internal fabric solves per 120 Hz contact tick", 4, 32);
    P.define("foliage.enabled", 1.0, "1", "Procedural cellular foliage/vegetation (growth, physiology, wind, weather response)", 0.0, 1.0);
    P.define("foliage.density", 1.0, "1", "Foliage placement density multiplier (applied at world start)", 0.0, 3.0);
    P.define("foliage.forestRange",500,"m","Visible forest radius on surface charts",0,500);
    P.define("foliage.groundRange",26,"m","View radius for grass, ground herbs and leaf litter",0,42);
    P.define("foliage.groundCover",1,"1","Density of short vegetation and leaf litter",0,1);
    P.define("ecology.treeRadius",14,"m","Activate nearby trees as living tissue up to the region plant limit",0,50);
    P.define("foliage.growth", 1.0, "1", "Live foliage growth rate multiplier (meristem division/carbon allocation)", 0.0, 5000.0);
    P.define("foliage.windResponse", 1.0, "1", "Foliage mechanical wind response gain", 0.0, 3.0);
    P.define("weather.precipitation", -1.0, "1", "Precipitation intensity (-1 live, 0 dry, 1 heavy)", -1.0, 1.0);
    P.define("weather.humidity", -1.0, "1", "Surface relative humidity (-1 for live weather)", -1.0, 1.0);
    P.define("ocean.temperatureC", 18.0, "C", "Water temperature for immersion and bed heat exchange", -2.0, 45.0);
    P.define("surface.current", 0.0, "nA/m2", "External vertical electric current density into the land and ocean", -1000.0, 1000.0);
    P.define("surface.heat", 0.0, "W/m2", "Additional heat input to the skin layer", -200.0, 200.0);
    P.define("surface.groundwater", 1.0, "1", "Finite aquifer, spring flow and root competition on world creation", 0, 1);
    P.define("ecology.succession",1,"1","Allow seeds and stranded fruit to establish new plants",0,1);
    P.define("ecology.seedInterval",15,"s","Time between natural seed dispersal opportunities",0.5,3600);
    P.define("ecology.plantLimit",384,"plants","Total canopy slots allowed for natural recruitment",0,4096);
    P.define("ecology.youngLimit",32,"plants","Maximum living seedlings younger than 30 days",0,512);
    P.define("surface.chemistry",1,"1","Initialise carbonate and oxygen transport on region creation",0,1);
    P.define("surface.calcite",1000*phys::CarbonateField::beachKgM2,"g/m2","Initially accessible calcium carbonate per square metre of sand",0,500);
    P.define("surface.labileCarbon",phys::CarbonateField::beachCarbonGm2,"g C/m2","Initially available organic carbon in wet sand",0,50);
    P.define("surface.co2Pa",42,"Pa","Partial pressure of carbon dioxide above the surface film",0,5000);
    P.define("surface.grainMicrons",250,"um","Exposed mineral grain diameter for exchange and projected area",2,4000);
    P.define("surface.energy", 1.0, "1", "Couple ground heat, phase changes, salinity and electrical conduction", 0, 1);
    P.define("debug.surface", 0.0, "1", "Ground maps (0 off, 1 thermal, 2 salt, 3 conductivity, 4 potential, 5 pH, 6 calcite saturation, 7 projected grain coverage)", 0, 7);
    P.define("weather.lightning", 0.0, "1", "Enable storm flashes and delayed thunder (0 off, 1 on)", 0.0, 1.0);
    P.define("weather.airTempC", -100.0, "C", "Air temperature (-100 live, snow below -1, rain above 2)", -100.0, 60.0);
    P.define("weather.live", -1, "1", "Prognostic atmosphere (-1 for interactive only, 0 off, 1 always)", -1, 1);
    P.define("weather.volume", 1, "1", "Resolved 3D cloud extinction contribution", 0, 1);
    P.define("weather.regional",0,"1","Create a 32 km weather domain around the local 8 km grid in new regions",0,1);
    P.define("weather.noxPpb",.2,"ppb","Initial regional near-surface nitrogen oxides (0 disables trace chemistry)",0,500);
    P.define("weather.ozonePpb",20,"ppb","Initial ozone for new regions with trace chemistry",0,500);
    P.define("weather.dropletPhase", 1, "1", "Scatter sunlight by the live distribution of droplet sizes", 0, 1);
    P.define("weather.lightSweeps", phys::CloudLight::defaultSweeps, "1",
             "Diffuse cloud light sweeps per weather update (0 = local approximation)", 0, phys::CloudLight::maxSweeps);
    P.define("weather.nuclei", 100, "cm^-3", "Cloud condensation nuclei at initial activation", 1, 10000);
    P.define("weather.timeScale", 1, "1", "Atmosphere time multiplier (0 and 1 real time)", 0, 3600);
    P.define("weather.variability", 1, "1", "Initial maritime relative humidity contrast", 0, 2);
    P.define("weather.frontPeriod", 60, "s", "Time for the regional wind to adjust toward its boundary value", 10, 3600);
    P.define("debug.view", 0.0, "1", "Debug channel: 0 final, 1 terrain film/wet/refl, 2 terrain normal, 3 ocean foam, 4 ocean depth, 5 reflection texture, 7 sky-only, 10 swash depth h (0..2m), 11 flow speed |q|/h (0..5 m/s), 12 foam channels (r=sim F, g=stranded, b=sediment), 13 bed wetness (r=wet, g=suspended sediment), 14 sim wet mask + surface elevation, 20 canonical shore state (wet,dz,comp,armour), 21 material map, 22 rock cavity/AO, 23 rock strata/lithology, 24 underwater absorption/caustics, 25 foam population (Ft,Fr,Gb,age scaled), 26 bubble radii/column optics, 27 material coords + coverage, 28 rock temperature, saturation and pressure, 29 calcite grain cover, pH and saturation", 0.0, 29.0);
    // General simulation parameters (exposed for the console/mod experiments; consumed by kernels as they land)
    P.define("player.muscle.punchForce", 850.0, "N", "Peak actuator force of a punch (body mechanics + tissue limits still apply)", 0.0, 1e30);
    P.define("player.tissue.bone.tensileStrength", 130e6, "Pa", "Cortical bone ultimate tensile stress", 0.0, 1e30);
    P.define("player.tissue.skin.toughness", 3500.0, "J/m^2", "Skin tear energy per area", 0.0, 1e30);
    P.define("core.gravity", 9.81, "m/s^2", "Gravitational acceleration at the active world surface", -1e6, 1e6);

    // ---- Swash shallow-water simulation (see docs/SWASH_SIM.md) ----
    P.define("swash.initialWaves", 1, "1", "Start beach water with the incident wave field (0 starts from rest)", 0, 1);
    P.define("swash.enabled", 1.0, "1", "Enable the new physics-engine coastal/shallow-water simulation stepping", 0.0, 1.0);
    P.define("physics.gpu", 1.0, "1", "Coastal physics backend: 1 = GPU compute with automatic CPU fallback, 0 = force CPU fallback", 0.0, 1.0);
    P.define("physics.live", 1.0, "1", "Step all live physics modules (weather, spectral, acoustics, thermo, hydro, rigid, FEM, Maxwell, planet, quantum)", 0.0, 1.0);
    P.define("physics.live.couple", 1.0, "1", "Couple live physics outputs into sky, wind, audio and optics (0 = simulate only)", 0.0, 1.0);
    P.define("swash.friction", 0.025, "s/m^(1/3)", "Bottom friction: Manning n (semi-implicit drag; 0.025 ~ sand/gravel)", 0.0, 2.0);
    P.define("swash.infiltration", 2e-4, "m/s", "Darcy infiltration rate from water sheet into substrate (scaled by saturate(h/hRef))", 0.0, 1.0);
    P.define("swash.evaporation", 0.004, "1/s", "Substrate wetness evaporation/drying rate", 0.0, 10.0);
    P.define("swash.drainage", 0.02, "1/s", "Substrate gravity drainage rate (wetness decay)", 0.0, 10.0);
    P.define("swash.foamGen", 0.25, "1", "Foam generation scale where breaking/turbulent dissipation occurs", 0.0, 10.0);
    P.define("swash.foamDecay", 0.65, "1/s", "Suspended foam decay rate", 0.0, 10.0);
    P.define("swash.foamStrand", 0.5, "1", "Rate of foam stranding onto bed when water sheet falls below foamMinDepth", 0.0, 10.0);
    P.define("swash.foamMinDepth", 0.02, "m", "Water depth below which foam strands onto the bed", 0.0, 1.0);
    P.define("swash.foamMax", 1.0, "1", "Maximum foam concentration cap", 0.0, 10.0);
    P.define("swash.inflow.mean", 0.0, "m", "Seaward boundary mean water-level offset", -5.0, 5.0);
    P.define("swash.runoff",1.0,"1","River discharge as a fraction of long-term flow at the upstream boundary",0,2);
    P.define("swash.inflow.amp", 0.235, "m", "Legacy swell amplitude (boundary forcing now driven by wind.speed/fetch/angle + ocean.swell)", 0.0, 5.0);
    P.define("swash.inflow.period", 9.0, "s", "Legacy primary swell period (superseded by wind-sea JONSWAP spectrum)", 0.5, 60.0);
    P.define("swash.inflow.amp2", 0.12, "m", "Legacy secondary swell amplitude (superseded by shared WaveUB spectrum)", 0.0, 5.0);
    P.define("swash.inflow.period2", 5.5, "s", "Legacy secondary swell period (unused)", 0.5, 60.0);
    P.define("swash.inflow.phase", 0.0, "rad", "Legacy secondary swell phase offset (unused)", -100.0, 100.0);
    P.define("swash.inflow.angle", 0.0, "rad", "Legacy inflow angle (superseded by wind.angle)", -3.14159265, 3.14159265);
    P.define("swash.sediment.erode", 0.02, "1", "Sediment resuspension scale from bed shear", 0.0, 10.0);
    P.define("swash.sediment.deposit", 0.02, "1", "Sediment deposition/settling scale", 0.0, 10.0);
    P.define("swash.minDepth", 1e-4, "m", "Dry tolerance / minimum water depth [m]", 0.0, 0.1);
    P.define("swash.maxSpeed", 20.0, "m/s", "Velocity cap for the shallow-water solver", 0.0, 200.0);
    P.define("swash.substeps", 1.0, "1", "Minimum physics-engine substeps per frame (CFL may raise it)", 1.0, 64.0);
    P.define("swash.turb.cs", 0.12, "1", "Turbulence eddy-viscosity closure coefficient (Smagorinsky/mixing length)", 0.0, 2.0);
    P.define("swash.turb.damp", 0.2, "1/s", "Turbulent kinetic energy dissipation rate", 0.0, 10.0);
    P.define("swash.sediment.shieldsCrit", 0.045, "1", "Critical Shields parameter for sediment resuspension", 0.0, 1.0);
    P.define("swash.sediment.settling", 0.01, "m/s", "Sediment settling velocity", 0.0, 1.0);
    P.define("swash.wind.drag", 0.0012, "1", "Surface wind shear drag coefficient", 0.0, 0.1);
    // ---- w3-foam-population: layered sea foam population state + optics ----
    P.define("swash.foam.population", 1.0, "1", "Use advected whitecaps, rafts and submerged bubbles for foam transport and optics (0 for scalar foam)", 0.0, 1.0);
    P.define("swash.foam.kThick0", 1.4, "1/s", "Fresh thick whitecap bursting decay rate (a_s=aRef)", 0.0, 20.0);
    P.define("swash.foam.kRaft", 0.30, "1/s", "Stabilised floating raft decay rate", 0.0, 5.0);
    P.define("swash.foam.raftYield", 0.012, "1", "Fraction of burst thick foam converted to persistent raft", 0.0, 1.0);
    P.define("swash.foam.subFrac", 0.35, "1", "Fraction of entrained air injected as submerged bubbles", 0.0, 1.0);
    P.define("swash.foam.C_brk", phys::coastalBreakerRate, "m/s", "Air column rate for a full breaker, before foamGen", 0.0, 5.0);
    P.define("swash.foam.C_tke", 0.010, "1", "Air entrainment scale from TKE", 0.0, 1.0);
    P.define("swash.foam.aInjSub", 1.5e-4, "m", "Injected submerged bubble radius", 1e-5, 2e-3);
    P.define("swash.foam.aInjSurf", 5.0e-4, "m", "Injected surface bubble radius", 2e-5, 4e-3);
    P.define("swash.foam.K_ep", 2.0e-12, "m^2/s", "Epstein-Plesset bubble dissolution coefficient", 0.0, 1e-8);
    P.define("swash.foam.aMin", 5.0e-6, "m", "Bubble radius below which number/gas is dissolved away", 1e-7, 1e-4);
    P.define("swash.foam.HmixMax", 0.5, "m", "Maximum mixing depth for bubble rise/flux", 0.05, 5.0);
    P.define("swash.foam.advMax", 32.0, "m", "Clamp on advected material-coordinate displacement", 1.0, 256.0);
    P.define("swash.foam.C_cs", 0.5, "1", "Submerged bubble coalescence coefficient", 0.0, 5.0);
    P.define("swash.foam.C_ct", 0.6, "1/s", "Surface bubble coalescence coefficient", 0.0, 5.0);
    P.define("swash.foam.C_brksurf", 0.8, "1/s", "Surface thick-foam turbulent breakup number growth", 0.0, 10.0);
    P.define("swash.foam.C_kb", 0.1, "1", "Submerged turbulent breakup coefficient", 0.0, 5.0);
    P.define("swash.foam.aRef", 1.0e-3, "m", "Reference surface bubble radius for burst decay exponent", 1e-5, 1e-2);
    P.define("swash.foam.kStrandMul", 1.2, "1", "Stranded foam decay = kStrandMul * kRaft", 0.0, 5.0);
    P.define("swash.foam.strandScale", 0.02, "m", "Gas volume per legacy bed.z stranded inventory unit", 1e-4, 1.0);
    P.define("swash.foam.ageMax", 600.0, "s", "Maximum surface foam age (clamp)", 1.0, 3600.0);
    P.define("swash.foam.FtMax", 0.003, "m", "Thick whitecap air thickness cap", 0.0, 1.0);
    P.define("swash.foam.FrMax", 0.00012, "m", "Floating raft air thickness cap", 0.0, 1.0);
    P.define("swash.foam.GbMax", 0.0002, "m", "Submerged bubble-column air thickness cap", 0.0, 1.0);
    P.define("swash.foam.NsMax", 1.0e12, "1/m^2", "Surface/submerged bubble number cap", 1.0e6, 1.0e16);
    P.define("swash.foam.C_wind", 0.25, "1", "Wind aeration scale (Monahan W(U10) excess)", 0.0, 5.0);
    P.define("swash.foam.C_rock", 1.0, "1", "Air entrainment from drag at exposed rock wakes (0 disables)", 0.0, 5.0);
    P.define("swash.foam.initFt", 0.0, "m", "Initial thick foam thickness injected on wet cells (tests)", 0.0, 0.08);
    P.define("swash.foam.initFr", 0.0, "m", "Initial raft foam thickness injected on wet cells (tests)", 0.0, 0.03);
    P.define("swash.foam.initGb", 0.0, "m", "Initial submerged bubble gas column injected on wet cells (tests)", 0.0, 0.05);
    P.define("swash.foam.initAb", 1.5e-4, "m", "Initial submerged bubble radius for initGb (tests)", 1e-5, 2e-3);
    P.define("swash.foam.initAs", 5.0e-4, "m", "Initial surface bubble radius for initFt/initFr (tests)", 2e-5, 4e-3);
    P.define("swash.foam.initAge", 0.0, "s", "Initial foam age (tests)", 0.0, 600.0);
    P.define("wind.angle", 0.0, "rad", "Wind direction relative to +z (0 = blowing toward +z)", -3.14159265, 3.14159265);
    P.define("shore.canonical", 1.0, "1", "Canonical shore/material/rock state path (1 = matTex+shoreTex+material coupling, 0 = legacy solver hash path)", 0.0, 1.0);
    P.define("shore.capillary", 0.20, "m", "Capillary fringe thickness for canonical wetness equilibrium", 0.0, 2.0);
    P.define("shore.exner.erode", 6e-5, "m/s", "Exner mobile-bed erosion thickness rate scale (finite mobile inventory)", 0.0, 0.1);
    P.define("shore.exner.deposit", 120.0, "1", "Exner settling deposition multiplier (shallow-swash capture efficiency)", 0.0, 500.0);
    P.define("shore.shieldsCrit", 0.04, "1", "Canonical shore Exner critical Shields parameter for sediment mobilization", 0.005, 0.2);
    P.define("shore.rhoBulk", 1643.0, "kg/m3", "Bulk density of deposited/mobile sediment for Exner dz conversion", 500.0, 4000.0);
    P.define("shore.mobileDepth", 0.06, "m", "Finite mobile sediment inventory thickness (erodible sand)", 0.0, 2.0);
    P.define("shore.armour.rate", 0.5, "1/s", "Armouring growth/decay rate (erosion lag + Bagnold saltation)", 0.0, 20.0);
    P.define("shore.compact.rate", 0.02, "1/s", "Swash consolidation compaction rate", 0.0, 10.0);
    P.define("shore.maxDz", 0.06, "m", "Clamp on canonical morphodynamic bed delta dz", 0.0, 5.0);
    P.define("shore.dryTau", 45.0, "s", "Persistent wetness evaporation e-folding time for receding water on sand/rock", 0.1, 3600.0);
    P.define("audio.enabled", 1.0, "1", "Procedural audio output (0 = muted; synthesized live from sim state)", 0.0, 1.0);
    P.define("audio.master", 0.8, "1", "Master audio volume (soft-limited headroom)", 0.0, 1.0);

    // ---- Interactive camera / window / sim loop (read every frame; console-editable) ----
    defineMissionParams();
    P.define("ecology.enabled",1.0,"1","Shore wildlife",0,1);
    P.define("camera.walkMode", 0.0, "1", "0 = free-fly camera, 1 = walk on terrain (F toggles)", 0.0, 1.0);
    P.define("camera.walkSpeed", 3.2, "m/s", "Walk speed", 0.1, 50.0);
    P.define("camera.runSpeed", 7.0, "m/s", "Walk/run speed (Shift)", 0.1, 100.0);
    P.define("camera.flySpeed", 9.0, "m/s", "Free-fly speed", 0.1, 500.0);
    P.define("camera.lookSens", 0.10, "deg/count", "Mouse look sensitivity (degrees per raw mouse count)", 0.005, 2.0);
    P.define("camera.eyeHeight", 1.70, "m", "Eye height above ground in walk mode", 0.2, 10.0);
    P.define("sim.timeScale", 1.0, "1", "Simulation time scale (dt multiplier)", 0.0, 8.0);
    P.define("sim.workers",0,"threads","Simulation CPU threads including the caller (0 auto, 1 serial)",0,8);
    P.define("sim.maxDt", 0.0333333, "s", "Maximum simulation dt per frame (clamps hitches)", 0.001, 0.25);
    P.define("window.vsync", 1.0, "1", "1 = FIFO vsync, 0 = try mailbox/immediate", 0.0, 1.0);
}

static bool splitCommands(const std::string& s, std::vector<std::string>& out){
    std::string cur;
    for(char c : s){
        if(c == ';' || c == '\n'){ if(!cur.empty()){ out.push_back(cur); cur.clear(); } }
        else cur.push_back(c);
    }
    if(!cur.empty()) out.push_back(cur);
    return true;
}

static void printHelp(){
    printf("Tideline Engine\n");
    printf("  --bench N              measure N headless frames after priming (1/60 s steps, optional --shot)\n");
    printf("  --bench-hz N           simulation steps per second during benchmark (30..240, default 60)\n");
    printf("  --settle N             exclude N additional rendered frames before benchmarking\n");
    printf("  --shot <path.png>      render a still (headless HDR->PNG)\n");
#ifndef TL_HEADLESS
    printf("  (no --shot or --bench) open the interactive window (live sim, WASD + mouse look, ~ console)\n");
    printf("  --selftest [dir]       scripted real-window selftest (default dir shots/selftest)\n");
#endif
    printf("  --mission FILE.csv     simulate a seeded flight with --mission-seconds N\n");
    printf("  --planet LAT LON       explore a coastline on a seeded planet\n");
    printf("  --river LAT LON        travel to a routed river mouth near these coordinates\n");
    printf("  --surface LAT LON      start on the exact planetary surface without finding a beach\n");
    printf("  --travel LAT LON       visit a surface waypoint, repeat for a route or use with --load\n");
    printf("  --mode sandbox|survival   free editing or physical resources and walk only\n");
    printf("  --load FILE --save FILE   load a checkpoint or save on clean exit\n");
    printf("  --pack FILE            import a data-only parameter pack\n");
    printf("  --export-pack FILE     write current parameters after --exec\n");
    printf("  --preset <1..4>        camera/light preset\n");
    printf("  --seed N               generate a repeatable shoreline (uint32, default 1337)\n");
    printf("  --resolution PRESET    540p, 720p, 1080p, 1440p, 2160p or 4320p (16:9)\n");
    printf("  --width W --height H   output size (viewer up to 1600x900, headless 3840x2160 by default)\n");
    printf("  --warmup N             warmup steps at 1/30 s for particles AND swash sim (default 100)\n");
    printf("  --sim-init <mode>      swash initial state: beach|dry|bowl|channel (default beach)\n");
    printf("  --live                 run the coupled 3D atmosphere in headless captures and benchmarks\n");
    printf("  --dump-sim <prefix>    write depth, speed, foam, wetness and shore PNGs plus [sim] stats\n");
    printf("  --dump-refl <png>      dump planar reflection debug image (headless)\n");
    printf("  --exec \"cmd; cmd\"      run console commands before rendering / sim init\n");
#ifndef TL_HEADLESS
    printf("  --frames N             interactive: stop after N frames (0 = unlimited)\n");
    printf("  --fixed-dt <sec>       interactive: force simulation dt per frame\n");
    printf("  --novsync              interactive: prefer mailbox/immediate present\n");
    printf("  --no-capture           interactive: do not capture the mouse on click\n");
#endif
    printf("  --gpu <substr>         pick a Vulkan device whose name contains substr (e.g. nvidia, intel)\n");
    printf("  --camera x y z yaw pitch  override camera pose (e.g. underwater: 0 -1.5 -20 0 8)\n");
    printf("  --validate             enable Vulkan validation layer if installed\n");
    printf("  --list-params          print parameter registry\n");
    printf("  --help\n");
#ifndef TL_HEADLESS
    printf("Controls: click/Tab capture mouse, WASD + Space/Ctrl fly, Shift boost, wheel/+- FOV, F walk, 1-4 presets,\n");
    printf("          Q dig, B fill, M strike rock, H fell, N plant, K fire, J shelter, V repair, F6 export pack\n");
    printf("          E harvest, G lift/drop, T throw, X eat, U stow/retrieve, F5 save, ~ console, F12 PNG screenshot, R reset velocity, Esc release/quit\n");
#endif
}

int main(int argc, char** argv){
    std::string shot;
    bool liveRequested=false;
    int presetIdx = 1, width = 3840, height = 2160, warmup = 100;
    bool explicitW=false, explicitH=false;
    std::string execCmds, dumpRefl, dumpSimPrefix, simInit = "beach";
    uint32_t sceneSeed = 1337;
    Checkpoint session;
    std::string loadPath,savePath,packPath,exportPath,missionPath;
    double missionSeconds=6000;
    bool planetRequested=false, riverRequested=false;
    bool surfaceRequested=false;
    std::vector<std::array<double,2>> route;
    double latitude=0,longitude=0;
    int benchFrames = 0;
    int settleFrames = 0, benchHz = 60;
    bool listParams = false, validate = false;
    std::string gpuFilter;
#ifndef TL_HEADLESS
    int maxFrames = 0;
    double fixedDt = 0.0;
    bool noVsync = false, noCapture = false;
    std::string selftestDir;
    bool selftestRequested = false;
#endif
    bool camOverride = false;
    V3 camPos{}; float camYaw = 0.0f, camPitch = 0.0f;
    for(int i=1;i<argc;i++){
        std::string a = argv[i];
        if(a=="--mission" && i+1<argc) missionPath=argv[++i];
        else if(a=="--mission-seconds" && i+1<argc){
            char* end=nullptr;
            missionSeconds=std::strtod(argv[++i],&end);
            if(*end || !(missionSeconds>=1 && missionSeconds<=86400)) return 1;
        } else if(a=="--planet" || a=="--river" || a=="--surface" || a=="--travel"){
            if(i+2>=argc) return 1;
            auto number=[](const char* arg,double& value){
                char* end=nullptr;
                value=std::strtod(arg,&end);
                return end!=arg && !*end && std::isfinite(value);
            };
            double lat,lon;
            if(!number(argv[++i],lat) || !number(argv[++i],lon) ||
               std::abs(lat)>90 || std::abs(lon)>180){
                fprintf(stderr,"Invalid %s latitude or longitude.\n",a.c_str());
                return 1;
            }
            if(a=="--travel") route.push_back({lat,lon});
            else{
                latitude=lat;
                longitude=lon;
                planetRequested=true;
                riverRequested=a=="--river";
                surfaceRequested=a=="--surface";
            }
        } else if(a=="--load" || a=="--save" || a=="--pack" || a=="--export-pack"){
            if(i+1>=argc || !*argv[i+1]) return 1;
            std::string& path=a=="--load" ? loadPath : a=="--save" ? savePath : a=="--pack" ? packPath : exportPath;
            path=argv[++i];
        } else if(a=="--mode"){
            if(i+1>=argc) return 1;
            std::string mode=argv[++i];
            if(mode!="sandbox" && mode!="survival") return 1;
            session.survival=mode=="survival";
        } else if(a=="--seed"){
            const char* arg = i+1 < argc ? argv[++i] : "";
            const char* end = arg + strlen(arg);
            auto result = std::from_chars(arg, end, sceneSeed);
            if(result.ec != std::errc{} || result.ptr != end){
                fprintf(stderr, "--seed requires an integer from 0 to 4294967295.\n");
                return 1;
            }
        }
        else if(a=="--settle" || a=="--bench-hz"){
            if(i+1>=argc) return 1;
            const char* arg=argv[++i];
            int value=0;
            const char* end=arg+std::strlen(arg);
            auto result=std::from_chars(arg,end,value);
            if(result.ec!=std::errc{} || result.ptr!=end ||
               (a=="--settle" ? value<0 || value>1000000 : value<30 || value>240)){
                fprintf(stderr,"Invalid %s value '%s'.\n",a.c_str(),arg);
                return 1;
            }
            (a=="--settle" ? settleFrames : benchHz)=value;
        }
        else if(a=="--bench"){
            const char* arg = i+1 < argc ? argv[++i] : "";
            const char* end = arg + strlen(arg);
            auto result = std::from_chars(arg, end, benchFrames);
            if(result.ec != std::errc{} || result.ptr != end || benchFrames < 1 || benchFrames > 1000000){
                fprintf(stderr, "--bench requires a frame count from 1 to 1000000.\n");
                return 1;
            }
        }
        else if(a=="--shot" && i+1<argc) shot = argv[++i];
        else if(a=="--preset" && i+1<argc) presetIdx = atoi(argv[++i]);
        else if(a=="--resolution"){
            const char* value = i+1<argc ? argv[++i] : "";
            auto it = std::find_if(resolutions.begin(), resolutions.end(),
                [value](const Resolution& r){ return !strcmp(value, r.name); });
            if(it == resolutions.end()){
                fprintf(stderr, "Invalid --resolution '%s'. Expected 540p, 720p, 1080p, 1440p, 2160p or 4320p.\n", value);
                return 1;
            }
            width = it->width; height = it->height; explicitW=explicitH=true;
        }
        else if(a=="--width" && i+1<argc){ width=atoi(argv[++i]); explicitW=true; }
        else if(a=="--height" && i+1<argc){ height=atoi(argv[++i]); explicitH=true; }
        else if(a=="--live") liveRequested=true;
        else if(a=="--warmup" && i+1<argc) warmup = atoi(argv[++i]);
        else if(a=="--exec" && i+1<argc) execCmds = argv[++i];
        else if(a=="--dump-refl" && i+1<argc) dumpRefl = argv[++i];
        else if(a=="--dump-sim" && i+1<argc) dumpSimPrefix = argv[++i];
        else if(a=="--sim-init" && i+1<argc) simInit = argv[++i];
        else if(a=="--validate") validate = true;
        else if(a=="--gpu" && i+1<argc) gpuFilter = argv[++i];
        else if(a=="--camera" && i+5<argc){
            camOverride = true;
            camPos.x = (float)atof(argv[++i]); camPos.y = (float)atof(argv[++i]); camPos.z = (float)atof(argv[++i]);
            camYaw = (float)atof(argv[++i]); camPitch = (float)atof(argv[++i]);
        }
#ifndef TL_HEADLESS
        else if(a=="--frames" && i+1<argc) maxFrames = atoi(argv[++i]);
        else if(a=="--fixed-dt" && i+1<argc) fixedDt = atof(argv[++i]);
        else if(a=="--novsync") noVsync = true;
        else if(a=="--no-capture") noCapture = true;
        else if(a=="--selftest"){
            selftestRequested = true;
            if(i+1<argc && argv[i+1][0] != '-') selftestDir = argv[++i];
            else selftestDir = "shots/selftest";
        }
        else if(a=="--interactive"){ /* default when no --shot or --bench */ }
#else
        else if(a=="--selftest" || a=="--interactive" || a=="--frames" || a=="--fixed-dt" ||
                a=="--novsync" || a=="--no-capture"){
            fprintf(stderr, "%s requires an interactive build.\n", a.c_str());
            return 1;
        }
#endif
        else if(a=="--list-params") listParams = true;
        else if(a=="--help" || a=="-h"){ printHelp(); return 0; }
    }
    if(!benchFrames && (settleFrames || benchHz!=60)){
        fprintf(stderr,"--bench-hz and --settle require --bench.\n");
        return 1;
    }
    bool interactive=false;
#ifndef TL_HEADLESS
    interactive=shot.empty() && !benchFrames && exportPath.empty() && missionPath.empty() && !listParams;
#endif
    if(interactive){
        if(!explicitW) width=1600;
        if(!explicitH) height=900;
    }
    defineParams(interactive);
    if(!loadPath.empty()){
        if(!session.load(loadPath)){ fprintf(stderr,"Invalid checkpoint %s\n",loadPath.c_str()); return 1; }
        sceneSeed=session.seed;
        planetRequested=session.planet;
        riverRequested=session.river;
        surfaceRequested=surfaceRegionValid(session.sector);
        latitude=session.latitude;
        longitude=session.longitude;
    }
    if(!route.empty() && !surfaceRequested){
        fprintf(stderr,"--travel requires --surface or a saved surface route.\n");
        return 1;
    }
    if(!missionPath.empty()){
        auto& p=Params::I();
        if(!packPath.empty() && !loadPack(packPath,p)) return 1;
        std::vector<std::string> commands;
        splitCommands(execCmds,commands);
        for(auto& command:commands) p.exec(command);
        if(!exportPath.empty() && !exportPack(exportPath,p)) return 1;
        return runMission(sceneSeed,missionPath,missionSeconds);
    }
    if(listParams){
        auto v = Params::I().list();
        for(auto p : v) printf("%s = %g %s\n", p->path.c_str(), p->value, p->unit.c_str());
        return 0;
    }
#ifdef TL_HEADLESS
    if(shot.empty() && !benchFrames && exportPath.empty()){
        fprintf(stderr, "This headless build requires --shot <path.png> or --bench N. Use --help for options.\n");
        return 1;
    }
#endif
    if(width <= 0 || height <= 0 || warmup < 0){
        fprintf(stderr, "Width and height must be positive and warmup must be non-negative.\n");
        return 1;
    }
    fprintf(stderr,"[dbg] world gen...\n");
    World world;
    if(planetRequested) {
        if(!(surfaceRequested?world.generateSurface(sceneSeed,latitude,longitude,session.sector):
             world.generatePlanet(sceneSeed,latitude,longitude,session.sector,riverRequested))){
            fprintf(stderr,"Unable to load a %s on the requested planet.\n",
                    surfaceRequested?"surface chart":riverRequested?"river mouth":"coast");
            return 2;
        }
        Params::I().set("core.gravity",world.site.gravity);
    } else world.generate(sceneSeed);
    fprintf(stderr, "[world] seed=%u rocks=%zu\n", sceneSeed, world.rocks.size());
    fprintf(stderr,"[dbg] world done\n");
    if(presetIdx < 1 || presetIdx > (int)world.presets.size()) presetIdx = 1;
    const auto pre = world.presets[presetIdx-1];
    auto& P = Params::I();
    P.set("sun.elevation", pre.sunElDeg, false);
    P.set("sun.azimuth", pre.sunAzDeg, false);
    if(!session.applySettings()){
        fprintf(stderr,"The saved simulation uses incompatible parameters.\n");
        return 1;
    }
    if(session.coast.active()){
        warmup=0;
        simInit=swashInitModeName(SwashInitMode(session.coast.mode));
    }
    if(!packPath.empty() && !loadPack(packPath,P)){
        fprintf(stderr,"Invalid parameter pack %s\n",packPath.c_str()); return 1;
    }
    if(!loadPath.empty()){
        P.set("foliage.density",session.density);
        P.set("ecology.enabled",session.wildlife);
        P.set("camera.walkMode",session.walking);
        camOverride=true; camPos=session.eye; camYaw=session.yaw; camPitch=session.pitch;
    }
    if(liveRequested) P.set("weather.live",1);
    if(session.survival) P.set("camera.walkMode",1.0);
    if(!exportPath.empty() && shot.empty() && !benchFrames){
        std::vector<std::string> commands;
        splitCommands(execCmds,commands);
        for(auto& command:commands) P.exec(command);
        if(!exportPack(exportPath,P)){ fprintf(stderr,"Cannot write parameter pack.\n"); return 1; }
        return 0;
    }
    CameraState cam;
    cam.pos = V3{ pre.x, world.heightAt(pre.x, pre.z) + pre.eyeHeight, pre.z };
    cam.yawDeg = pre.yawDeg; cam.pitchDeg = pre.pitchDeg; cam.fovDeg = pre.fovDeg;
    if(camOverride){ cam.pos = camPos; cam.yawDeg = camYaw; cam.pitchDeg = camPitch; }
    if(session.coast.active()) cam.fovDeg=session.fov;

#ifndef TL_HEADLESS
    if(shot.empty() && !benchFrames){
        AppOptions opt;
        opt.width = width; opt.height = height; opt.preset = presetIdx; opt.warmup = warmup;
        opt.simInit = simInit; opt.execCmds = execCmds; opt.gpuFilter = gpuFilter;
        opt.maxFrames = maxFrames; opt.fixedDt = fixedDt;
        opt.noVsync = noVsync; opt.validate = validate; opt.captureOnClick = !noCapture;
        opt.selftestDir = selftestRequested ? selftestDir : std::string();
        opt.camOverride = camOverride; opt.camPos = camPos; opt.camYaw = camYaw; opt.camPitch = camPitch;
        opt.session=&session;
        opt.route=route;
        opt.savePath=savePath;
        opt.loaded=!loadPath.empty();
        return runInteractive(world, presetIdx, opt);
    }
#endif

    if(!execCmds.empty()){
        std::vector<std::string> cmds; splitCommands(execCmds, cmds);
        for(auto& c : cmds){
            std::string out = P.exec(c);
            fprintf(stderr, "> %s\n%s\n", c.c_str(), out.c_str());
        }
    }
    if(!exportPath.empty() && !exportPack(exportPath,P)) return 1;
    Gpu gpu;
    if(!gpu.init(false, nullptr, gpuFilter.c_str(), validate,P.get("render.rayTracing",0)>0.5)) return 2;
    Renderer renderer;
    if(!renderer.init(gpu, world, width, height, shot, true, benchFrames>0)){
        gpu.shutdown();
        return 3;
    }
    P.onSet([&](const std::string& path, double){
        if(path.rfind("sun.",0)==0 || path.rfind("sky.",0)==0) renderer.skyDirty = true;
    });
    if(!loadPath.empty() && !renderer.restoreTerrain(session)){
        fprintf(stderr,"Could not restore terrain edits.\n");
        renderer.shutdown();
        gpu.shutdown();
        return 4;
    }
    // swash initial condition (after --exec so params like ocean.tide influence it)
    const double startTime = loadPath.empty() ? pre.time - 3.0 : session.time;
    renderer.initSwash(simInit, P.getf("ocean.tide", 0.0), startTime);
    if(!loadPath.empty() && !renderer.restoreSession(session)){
        renderer.shutdown();
        gpu.shutdown();
        return 4;
    }
    for(auto stop:route) if(!renderer.travelTo(cam,session,stop[0],stop[1])){
        fprintf(stderr,"Could not visit %.9f %.9f. No save written.\n",stop[0],stop[1]);
        renderer.shutdown();
        gpu.shutdown();
        return 4;
    }
    // warmup before capture: particles AND swash advance at the same 1/30 s cadence (deterministic)
    for(int i=0;i<warmup;i++){
        double tw = startTime + i*(1.0/30.0);
        renderer.simParticles(cam, tw, 1.0f/30.0f);
        renderer.stepSwash(tw, 1.0f/30.0f);
    }
    double tFinal = !loadPath.empty() ? session.time : startTime + warmup*(1.0/30.0) + 0.016;
    // Prime pipelines, the atmosphere LUT and the shadow cache before measuring.
    // Headless renderFrame waits for queue completion. Exclude PNG readback and encoding.
    using Clock = std::chrono::steady_clock;
    std::vector<double> samples;
    samples.reserve(benchFrames);
    double totalMs = 0;
    const double frameStep=1.0/benchHz;
    for(int frame = 0; frame <= benchFrames + settleFrames; ++frame){
        auto start = Clock::now();
        bool advance=frame!=0 || !session.coast.active();
        // Advance the same clock once per step so saving between any two
        // frames cannot change the floating-point order of time additions.
        if(frame>0) tFinal+=frameStep;
        if(advance && (session.survival || session.player.vessel.level ||
                       !session.work.camps.empty() || !session.work.cuts.empty())){
            const auto rain=renderer.precipitationNow();
            const auto ground=renderer.surfaceAt(cam.pos.x,cam.pos.z);
            phys::PlayerEnvironment env;
            env.airTempC=rain.airTempC;
            env.rain=rain.liquid();
            env.groundC=ground.surfaceC;
            env.waterC=P.get("ocean.temperatureC",18);
            env.depth=ground.depth;
            env.windSpeed=P.get("wind.speed",4.5);
            env.humidity=P.get("weather.humidity",-1);
            if(env.humidity<0) env.humidity=renderer.weatherCoupled() ? renderer.atmosphere().now.humidity : .6;
            renderer.advanceCamp(session,cam,frameStep,env,cam.pos.y-.80);
            if(session.survival){
                const double kg=session.work.load()+renderer.carriedOrgans()+session.player.vessel.mass();
                session.player.advance(frameStep,0,0,kg,env);
            }
            renderer.updateFieldwork(session,frameStep);
        }
        if(!renderer.renderFrame(cam, tFinal, advance ? float(frameStep) : 0, advance)){
            renderer.shutdown();
            gpu.shutdown();
            return 3;
        }
        double ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        if(frame == 0){
            fprintf(stderr, "[tideline] frame time %.2f ms (%.1f fps)\n", ms, 1000.0/std::max(0.001, ms));
        } else if(frame>settleFrames){
            samples.push_back(ms);
            totalMs += ms;
        }
    }
    if(benchFrames){
        std::sort(samples.begin(), samples.end());
        double median = (samples[(benchFrames-1)/2] + samples[benchFrames/2]) * 0.5;
        double p95 = samples[(benchFrames*95 - 1)/100];
        fprintf(stderr, "[bench] %dx%d frames=%d mean_ms=%.3f median_ms=%.3f p95_ms=%.3f fps=%.2f hz=%d settled=%d\n",
                width, height, benchFrames, totalMs/benchFrames, median, p95,
                1000.0*benchFrames/std::max(0.001, totalMs),benchHz,settleFrames);
    }
    if(renderer.atmosphere().ready()){
        const auto& a=renderer.atmosphere();
        const auto& c=a.now.optics;
        fprintf(stderr,"[atmosphere] t=%.3f cover=%.6g base_m=%.2f top_m=%.2f tau=%.6g radius_um=%.5g solar_wm2=%.5g air_c=%.5g humidity=%.5g rain_mm=%.9g snow_mm=%.9g evap_kg=%.8g sensible_j=%.8g\n",
                a.elapsed(),c.cloudFraction,c.cloudBaseM,c.cloudTopM,c.opticalDepth,c.liquidRadiusM*1e6,
                a.now.solar,a.now.airC,a.now.humidity,a.sum.liquidKgM2,a.sum.snowKgM2,a.sum.localVapourKg,a.sum.localSensibleJ);
        if(const auto* region=a.region()){
            const auto b=region->budget();
            const auto deck=region->cloudOptics();
            fprintf(stderr,"[regional] t=%.3f cover=%.6g tau=%.6g airborne_kg=%.10g precip_kg=%.10g surface_kg=%.10g into_local_kg=%.10g into_local_j=%.10g\n",
                    a.elapsed(),deck.cloudFraction,deck.opticalDepth,b.airKg,b.precipKg,
                    b.fromSurfaceKg,b.intoFineKg,b.intoFineJ);
            if(a.model().config().traceChemistry){
                const auto& m=a.model();
                int i=m.cidx(Atmosphere::mid,Atmosphere::mid,0);
                fprintf(stderr,"[photochemistry] no_ppb=%.10g no2_ppb=%.10g o3_ppb=%.10g light=%.10g exterior_nox_mol=%.12g exterior_ox_mol=%.12g into_local_nox_mol=%.12g into_local_ox_mol=%.12g\n",
                        m.noPpb[i],m.no2Ppb[i],m.o3Ppb[i],m.photoLight[i],b.nitrogenMol,b.oxidantMol,
                        b.intoFineNitrogenMol,b.intoFineOxidantMol);
            }
        }
        const auto salt=a.aerosolBudget();
        fprintf(stderr,"[aerosol] salt_ug_m3=%.8g extinction_m1=%.8g tau=%.8g emitted_kg=%.8g dry_kg=%.8g wet_kg=%.8g error_kg=%.6g\n",
                a.now.saltUgM3,a.now.aerosolExtinction,a.now.aerosolOpticalDepth,
                salt.emittedKg,salt.dryKg,salt.wetKg,salt.residualKg());
    }
    const auto& minerals=renderer.hydrologyState().carbonate;
    if(minerals.enabled()){
        const auto error=minerals.residual();
        const auto& budget=minerals.state.budget;
        fprintf(stderr,"[chemistry] air_mol=%.10g calcite_loss_mol=%.10g heat_j=%.10g carbon_error=%.6g calcium_error=%.6g charge_error=%.6g\n",
                budget.air,budget.dissolved,budget.reactionJ,error.carbon,error.calcium,error.alkalinity);
        fprintf(stderr,"[oxygen] air_mol=%.10g respired_mol=%.10g oxygen_error=%.6g labile_error=%.6g\n",
                budget.airOxygen,budget.respired,error.oxygen,error.labile);
    }
    bool saved = shot.empty() || renderer.saveLdrPng(shot);
    if(!dumpRefl.empty() && !renderer.saveReflDebugPng(dumpRefl)) saved = false;
    if(!dumpSimPrefix.empty() && !renderer.dumpSim(dumpSimPrefix)) saved = false;
    if(!savePath.empty()){
        saved = renderer.captureSession(session,cam,tFinal) &&
                session.save(savePath) && saved;
    }
    renderer.shutdown();
    gpu.shutdown();
    return saved ? 0 : 4;
}
