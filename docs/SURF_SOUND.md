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
their own 8 m patches. Both simulation backends interpolate sums and counts before
dividing by the number of wet cells. Cells shallower than 1 cm are excluded from the
water averages. Wet coverage remains separate. A measured dry patch produces no local
events. The renderer fades measurement confidence over the outer 8 m of the solver
window. Missing observations use a sea-state estimate.

## From a breaking crest to the ears

Turbulent kinetic energy per kilogram sets a velocity scale of `sqrt(2 TKE / 3)`.
The combination of agitation, wet coverage and surface count controls a local
breaker and foam-pop process. The low and high parts of each transient go into
the source's own band delay lines. They experience its travel time, head shadow,
atmospheric loss and acoustic screening. The broad surf bed still follows the
wave set. The unmeasured share of audible source power sets the weight of the
offshore event generators, so a dry patch cannot silence distant sea foam.

The three farthest shoreline emitters fade out between 32 and 48 m from the
nearest crossing. Between 48 and 72 m the remaining crossings give way to three
offshore sources. Squared source weights are normalized during the transition.
The shore finder searches 80 m in each direction. The handover therefore
finishes before a straight shoreline leaves that search window. The camera's
estimated depth under the local wave selects the propagation medium.

## Submerged paths

The game thread divides each submerged ray into 12 intervals, sampling the
intervening water through `AcousticScene::waterAt`. At most 66 additional
water samples per scene refresh cover six emitters. The same samples supply
the direct path and the bottom reflection, which have different depths.
Offline callers without a sampler get endpoint quadrature.

- Number per wet square metre divided by mean wet depth gives a volumetric
  concentration. Multiplication by wet area fraction gives the patch mean.
  Gas volume divided by bubble count gives the volume of a representative
  sphere. Pressure at the sampled depth shifts its Minnaert frequency.
- For each band and point the implementation takes the single-size limit of
  [the engine's bubbly-medium model](../src/physics/engine/acoustics.cpp),
  using the audio oscillator's damping. The imaginary part of the complex
  wavenumber gives amplitude loss per metre. Trapezoidal integration along
  the path gives loss in nepers. A wave with loss `L` reaches the receiver
  with amplitude multiplied by `exp(-L)`. The listener's local concentration
  controls the late reverberant field.
- A measured plume between two clear endpoints also emits sound. The game
  thread records bubble size, representative depth, travel time, separate
  ear gains and cumulative event rate. The audio thread draws from this
  distribution and excites damped oscillators at the source pressure.
  A fixed voice pool bounds work at storm concentrations. Resonances above
  45 percent of the audio sample rate are skipped.

The synthesis compresses population counts into audible rates. The assumed
bubble depth is half the wet column depth, capped at 80 m. Radius scatter,
the seawater prior and the 2 Np/m attenuation cap are approximations. The
direct path supplies screening and band losses for bubble events. The
four bands cannot resolve every narrow resonance. Shoreline geometry and
source selection still affect the mix on winding coasts. The renderer
supplies bulk observations without tracking individual bubbles in 3D.

## Moving listener

The game thread and callback own separate slots in a three-slot buffer.
Exchanging the middle slot publishes the latest complete snapshot, including
when several updates arrive between audio blocks. Diagnostic getters read
atomic counters. The callback finishes each 85 ms blend before adopting the
next snapshot. It keeps the previous Doppler delay advancing during the
blend. Coincident taps use unit-sum weights and widely separated taps use
equal-power weights. Scene sampling, geometry and path integration stay on
the game thread.

## Cloud lighting

The visible sky, aerial view, reflections and shadows sample one advected cloud
field. See [Cloud transport](CLOUD_TRANSPORT.md) for the density model, self-shadow
march, approximate scattering orders, controls and comparison tests.

## Checks

Run the offline stereo and propagation tests from the repository root on Linux.

```sh
c++ -std=c++20 -O2 -Isrc -isystem third_party tests/surf_sound.cpp \
  src/audio/audio.cpp src/audio/acoustics.cpp src/core/params.cpp -pthread -o build/test-surf
build/test-surf
c++ -std=c++20 -O2 -Isrc -isystem third_party tests/audio_plumes.cpp \
  src/audio/audio.cpp src/audio/acoustics.cpp src/core/params.cpp -pthread -o build/test-plumes
build/test-plumes
```

The plume test compares attenuation against a complex-arithmetic reference,
checks measured stereo against an identically seeded clear path, and sweeps the
shore handover in 10 cm steps. It also checks an abrupt 180 degree turn, rapid
publication from a second thread and identical output for different callback
sizes. Its CPU timing covers two seconds of six-source synthesis at 48 kHz.

After a Linux build, run `python3 tests/run_water_contact.py` to check seeded foam
populations on Vulkan and the CPU. The angular cloud and sun checks are available through
`python3 tests/run_swash_tests.py --skip-build --only T11`.
