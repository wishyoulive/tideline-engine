# Contact sounds

Send one `tl::ContactSound` through `AudioEngine::triggerContact` when an
impact dissipates mechanical work. Use the work of the impact itself in
joules. A resting object under pressure has no new impact to report.
Use the listener position at emission for range and direction.

In the interactive build, excavating or dropping sand uses the blade's work
or the mass and drop height of the deposit. Chopping and pruning excite
wood. A folding shelter generates one timber impact when it hits the bed.
Rock strikes use the size of the resonating boulder and a settling boulder
uses the kinetic energy lost on contact. Collisions with water keep their
splash sound. The localizer traces the path through the rock mesh and over
the terrain, and uses the same diffraction estimates as the surf sources.
Air temperature changes the travel time. When both ends of the path are
under the water plane the propagation speed is 1,521.5 m/s.

```cpp
tl::ContactSound event;
event.material = tl::ContactMaterial::Timber;
event.workJ = float(report.impactJ);
event.sizeM = 2.1f;
event.wetness = float(frame.wetness());
event.distanceM = listenerRange;
event.pan = listenerRightCosine;
audio.triggerContact(event);
```

## What changes the sound

| Material | Meaning of `sizeM` | Response |
| --- | --- | --- |
| Timber | Free pole length | A short crack excites three bending modes. Doubling length at fixed radius divides each frequency by four. |
| Rock | Stone diameter | A short click excites a transverse mode and two irregular upper modes. Doubling diameter halves their frequencies. |
| Sand | Width of disturbed soil | A compressive thump and a burst of grain noise. A wider patch extends the settling time. |

All three excite a low, heavily damped ground response. Wetness reduces
high-frequency transmission. It also shortens the solid resonances and
weakens the grain noise. The timber estimate uses a free-ended circular
beam with the nominal 22.27 mm radius and dry material constants from the
[shelter frame](CAMP_FRAME.md), with a radius limit for small splinters.
The stone estimate uses a shear modulus of 26 GPa and density of
2,650 kg/m³. Bulk modes fade out near Nyquist so small chips retain a
click without folding ultrasonic resonances into the audible band.
These are approximations of the vibrating objects. Actual joint
constraints and the resonances of an individual fractured mesh can differ.

The direct path starts after `round(sampleRate × distanceM / soundSpeedMps)`
samples from the receiving audio block. Pan is equal power from −1 at left
to +1 at right. Beyond one metre, pressure falls as the inverse of range.
The source amplitude grows as the square root of work at low energies
and compresses smoothly for large impacts. Playback levels are relative
and have no calibrated sound pressure reference. The caller may supply
occlusion from 0 to 1 to screen the source and change the default sound
speed of 343 m/s. The impact enters the existing early reflection, reverb,
underwater and limiter paths. The common reflection field approximates the
local environment. The direct path holds its initial range and pan.

## Runtime limits and checks

Nonfinite inputs, nonpositive work, size or speed, unknown materials and
ranges outside 0–512 m are ignored. The model bounds size to 0.01–24 m
and propagation speed to 250–1,700 m/s. The game thread uses the same
64-event queue as footsteps and thunder. The callback has eight contact
voices with independent noise seeds. When full, a louder pending event
can displace a quieter pending one. Playing sounds finish their decay.
When no contacts are active the mixer skips the voice loop.

Run `python3 tests/run_features.py --jobs 1 contact_sound` on Linux. The
[offline test](../tests/contact_sound.cpp) subtracts a matched ambience
render and measures delay, stereo energy, size-dependent frequency,
wet damping and attenuation. It also checks deterministic playback with
different buffer sizes, mixed event types, invalid input and overflow.
