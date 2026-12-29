# Coastal optics

## Underwater view

The renderer applies one spectral attenuation and in-scatter model to the visible water surface, submerged sand, rocks, foliage and distant background. Ambient light fades with the depth of the eye below the mean tide. Direct light includes a forward lobe aligned with the refracted sun. The phase function uses the same asymmetry parameter as `waterMediumOptics()` in the CPU optics module.

At the water surface the shader splits a ray using unpolarized dielectric Fresnel reflectance and Snell's law with a water index of 1.333. A surface normal can turn total internal reflection into a direct view of the sky. The reflected ray samples an approximate local bed plane. The water path and unresolved slope of the wave field determine how much detail remains visible. Terrain and cloud shadows attenuate the transmitted solar disc. The post-process lens flare and radial shafts are disabled underwater because their air-space sun position would be incorrect.

The seabed receives a refracted beam with a cosine correction and separate attenuation for the diffuse sky. Submerged sand and rock no longer reflect the above-water sky as a thin wet film. Two crossed, wind-oriented short waves approximate the change in area of a solar ray bundle. Their projection moves with sun angle, depth and gravity. The caustic gain is bounded and filtered by the projected pixel footprint.

## Surface and horizon

The open-ocean mesh now reads the same displaced components, phases, gravity-dependent dispersion and depth cap as the inlet and CPU water probe. Components smaller than the local mesh spacing or screen resolution fade out. The solver still controls the near shore. At grazing angles, the longer dimension of the projected pixel footprint contributes to filtering the slope bands. This reduces horizontal aliasing in the reflected sky near the horizon.

## Reproduce

Use a headless build with Vulkan. The regression test computes the apparent solar elevation for calm water, checks the location of the brightest pixel, compares captures with and without air-space post effects, and checks for a false sun reflection on submerged sand.

```sh
python3 tests/coast_optics.py
build/tideline --camera 0 -1.8 -44 0 50 --width 960 --height 540 --warmup 4 --exec "set sun.azimuth 0; set sun.elevation 58; set sky.clouds 0" --shot window.png
build/tideline --planet 19.5 -154.9 --width 960 --height 540 --warmup 4 --shot horizon.png
```

Use `wind.speed`, `wind.angle`, `ocean.choppiness` and `ocean.swell` to vary the interface. Set `debug.view` to 24 to inspect absorption and caustics on submerged sand and rocks.

## Limits

The water coefficients are three fixed spectral bands. The beam and depth approximations assume a locally flat interface. Caustics use an analytic short-wave model. Internal reflections approximate the bed as sand and omit geometry intersections. Sky refraction samples the atmosphere lookup texture and omits individual cloud shapes. The light model uses a visibility gain for gameplay and has no radiometric calibration. No extra textures, ray tracing support or render passes are required.

## Sun shafts above water

Jittering the final light-shaft sample across the solar disc created bright flecks
on shadowed surfaces below the sun. The post pass now samples at interval
midpoints and uses the filtered bloom buffer when available. A luminance
roll-off bounds the contribution from each tap. The optics test compares the
same patch of shaded rock with shafts on and off. The standard deviation of the
normalized brightness difference fell from 0.0430 to 0.00183 in the reference
view on a Radeon RX 640.
