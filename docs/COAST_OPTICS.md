# Coastal optics

## Underwater view

The renderer applies one spectral attenuation and in-scatter model to the visible water surface, submerged sand, rocks, foliage and distant background. Ambient light fades with the depth of the eye below the mean tide. Direct light includes a forward lobe aligned with the refracted sun. The phase function uses the same asymmetry parameter as `waterMediumOptics()` in the CPU optics module.

At the water surface the shader splits a ray using unpolarized dielectric Fresnel reflectance and Snell's law with the [seawater indices](SPECTRAL_WATER.md) for the current temperature and salinity. Each colour band has its own critical angle. A surface normal can turn total internal reflection into a direct view of the sky. The reflected ray samples an approximate local bed plane. The water path and unresolved slope of the wave field determine how much detail remains visible. Terrain and cloud shadows attenuate the transmitted solar disc. The post-process lens flare and radial shafts are disabled underwater because their air-space sun position would be incorrect.

## Wave-focused sunlight

A ray entering the sea bends at the visible surface normal and intersects a local bed tangent. In the solver domain the ocean vertices carry both free-surface slope and bed slope, using wet neighbours. Interpolating them avoids sudden shifts of the ray at cell edges. The material map, grain field and world coordinates agree with the exposed beach. The shallow sheet starts at the terrain, so it first estimates the air-side interface along the view ray.

Only direct sunlight is focused. Fresnel transmission reduces the entering beam. The beam travels obliquely to the bed while diffuse skylight attenuates over the vertical depth. Both return along the refracted camera ray. The direct-light cosine accounts for the projected area in air. The same three-band coefficients apply on both paths.

For a water column of depth `h`, let `A` and `B` be the angles of the solar beam in air and water from the vertical, `n` the green-band index, and `b` the horizontal ray offset per metre of fall towards the sun. A small surface slope `s` moves the ray landing by

```
h * (1 - cos(A)/(n*cos(B))) * (s + b*dot(b,s))
```

`water_packets.slangh` evaluates five of the interface's travelling carriers, with wavelengths from 1.45 to 0.23 m, at the estimated solar entry point. The longer packets shift the entry point used for finer ones. Their height quadratures supply curvature. The first variation of ray concentration is the negative divergence of the landing displacement. The shader uses the second-order intensity of two equal principal contractions, subtracts the expected quadratic term for unit mean and limits the RMS near folds. Mean preservation assumes independent phases.

The footprint combines the projected pixel, unresolved slope variance, finite solar disc (`shadow.sunRadius`) and spread of refractive indices. Fine packets fade under the footprint before their evaluation is skipped. The gain approaches one over long paths and with calm water. Foam obscures the bed. No extra render pass, saved state or history buffer is needed.

## Surface and horizon

The open-ocean mesh now reads the same displaced components, phases, gravity-dependent dispersion and depth cap as the inlet and CPU water probe. Components smaller than the local mesh spacing or screen resolution fade out. The solver still controls the near shore. At grazing angles, the longer dimension of the projected pixel footprint contributes to filtering the slope bands. This reduces horizontal aliasing in the reflected sky near the horizon.

## Reproduce

Use a headless build with Vulkan. The regression test computes the apparent solar elevation for calm water, checks the location of the brightest pixel, compares captures with and without air-space post effects, and checks for a false sun reflection on submerged sand.

```sh
python3 tests/coast_optics.py
python3 tests/seabed_light.py --out build/caustic-views
c++ -std=c++20 -O2 -Isrc -isystem third_party tests/seabed_light.cpp \
    build/obj/src_render_radiometry.cpp.o build/obj/src_physics_engine_optics.cpp.o \
    build/obj/src_physics_engine_spectral_rt.cpp.o -o build/seabed_light
build/seabed_light
build/tideline --camera 0 -1.8 -44 0 50 --width 960 --height 540 --warmup 4 --exec "set sun.azimuth 0; set sun.elevation 58; set sky.clouds 0" --shot window.png
build/tideline --planet 19.5 -154.9 --width 960 --height 540 --warmup 4 --shot horizon.png
```

Use `wind.speed`, `wind.angle`, `ocean.choppiness` and `ocean.swell` to vary the interface. Set `debug.view` to 24 to inspect absorption and caustics on submerged sand and rocks.

The C++ check uses the object files from a Linux build. It compares the shader formula to independent finite differences of the refracted rays, verifies the source and dispersion footprint, intersects tilted beds, and integrates a pair of waves for unit mean. The Vulkan check uses a submerged frame at seed 1337, varies choppiness, angular radius, time and salinity and compares the same view at double resolution.

## Limits

The coefficients use three spectral bands. The projected beam uses a local tangent and the carrier Hessian omits slow envelope derivatives. A scalar blur approximates directional variance. The intensity estimate cannot reconstruct individual rays at a fold. The shallow sheet uses the existing local sediment colour and moves the beam footprint. Internal reflections approximate the bed as sand and omit geometry intersections. Sky refraction samples the atmosphere lookup texture and omits individual cloud shapes. The light model uses a visibility gain for gameplay and has no radiometric calibration. No extra textures, ray tracing support or render passes are required.

## Sun shafts above water

Jittering the final light-shaft sample across the solar disc created bright flecks
on shadowed surfaces below the sun. The post pass now samples at interval
midpoints and uses the filtered bloom buffer when available. A luminance
roll-off bounds the contribution from each tap. The optics test compares the
same patch of shaded rock with shafts on and off. The standard deviation of the
normalized brightness difference fell from 0.0430 to 0.00183 in the reference
view on a Radeon RX 640.
