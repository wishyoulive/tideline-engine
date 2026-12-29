# Surf sound and cloud lighting

## What to listen for

Walk down to the water and turn side-on to the surf. A breaking wave on the left raises the
left emitter's high-frequency energy and foam-pop rate. A quieter patch on the right keeps
its own rate. Below the surface, a plume changes both the resonant bubble voices and the
attenuation along the path to the listener.

## From the water solver to the listener

The coastal solver tracks surface and submerged bubble counts per square metre, submerged
gas volume per square metre, turbulent kinetic energy per kilogram and water depth.
The GPU reduces these fields alongside the existing wetness and flow measurements. A group
of 64 threads processes each 32 by 32 cell patch. Three planes covering 32 by 20 patches
cost 30 KiB per sample in total. The target cadence is 20 samples per simulated second.
The renderer consumes the completed transfer after its normal frame fence.

At the propagation refresh rate of about 4 Hz, each surf source and the listener sample
their own 8 m patches. GPU interpolation combines sums and counts before dividing by the
number of wet cells. The CPU backend samples an 8 m square directly from its coarser grid.
Cells shallower than 1 cm are excluded from the water averages. Wet coverage is separate.
A dry patch has zero activity. Missing measurements outside the domain allow the existing
sea-state estimates to take over.

Each emitter derives its turbulent velocity scale from the square root of two thirds of
the kinetic energy per kilogram. Surface counts drive audible pops. Submerged counts and
gas volume give the radius of an equal-volume sphere for the Minnaert resonance. The
number per square metre divided by mean wet depth estimates the number per cubic metre.
Underwater attenuation uses extinction at the source and listener, averaged along the
path. Those two endpoints approximate the intervening plume. The listener also supplies
the extinction for the late reverberant field.

Counts are compressed into bounded rates that fit the fixed voice pools. Individual
computed bubbles are statistical populations. The gain curves and size spread are
synthesis choices. Frequencies above 45 percent of the audio sample rate are skipped to
prevent foldover. Broad ambient surf and breaker crests retain their wave-set model.

## Cloud lighting

The cloud ray march uses direct illumination and two approximate diffuse scattering orders.
The second and third orders broaden the two Henyey–Greenstein lobes by raising each
anisotropy factor to the corresponding power. The incoming optical depth comes from the
existing shadow samples. Halving that depth per order approximates shorter escape paths.
Differences in transmittance weight the extra orders and go to zero on clear rays.
These approximations avoid additional density texture reads. The atmospheric spectral LUT
still has its own diffuse approximation.

## Checks

Run the offline stereo and propagation test from the repository root on Linux.

```sh
c++ -std=c++20 -O2 -Isrc -isystem third_party tests/surf_sound.cpp \
  src/audio/audio.cpp src/audio/acoustics.cpp src/core/params.cpp -pthread -o build/test-surf
build/test-surf
```

After a Linux build, run `python3 tests/run_water_contact.py` to check seeded foam
populations on Vulkan and the CPU. The angular cloud and sun checks are available through
`python3 tests/run_swash_tests.py --skip-build --only T11`.
