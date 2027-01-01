# Floating foam and wet films

The coastal solver transports the volume of air per square metre in thick foam
(`Ft`) and in thin floating rafts (`Fr`). It also carries the number of surface
bubbles, the age of the foam and a material displacement. Both the ocean and
the shallow shore sheet use these quantities in `shaders/foam.slang`.
See [Foam limits](FOAM_CAPACITY.md) for admission at saturation and
[Breaking surf](SURF_OPTICS.md) for submerged air, spray and stranded gas.

## Motion and light

The main patch moves in `worldXZ + (dx, dz)`. Smaller daughter films
inherit half the displacement, approximating renewal throughout the
parent parcel's lifetime. Each band keeps a fixed scale in its own
coordinates. Changing the bubble count at fixed gas volume
changes the radius, the transparency of the windows and the optical depth.
The centres of the windows stay anchored as the bubbles grow. New gas and
mixing still change the material coordinates through the solver.

The target patch fraction is `A = 1 - exp(-Ft / 0.0028 - Fr / 0.00048)`, with
gas quantities in metres. Thick foam forms broad sheets. Rafts and older foam
break up along the rims of open pockets. At close range a shared set of three
sites defines the clumps and their curved windows. Smaller bubbles appear in
the wet film between them. Drainage leaves occasional isolated rims near the
edges of a patch.

The mean slab thickness inside a patch starts at `(Ft + Fr) / (packing * A)`.
Local variation in thickness, wetness and slope changes the light across it.
The existing two-stream model combines the reflected and transmitted radiance
in linear colour. Wet caps use the water shader's sun half-vector and Fresnel
factor to blend in a directional reflection. With no surface gas, this step
returns the incoming water colour unchanged.

## Filtering and limits

The shader differentiates the gas-weighted displacement using the same four
coastal samples used for interpolation. A conservative estimate of how much
material fits in a screen pixel controls the filter. This works inside the
shoreline branches without screen-space derivatives or extra texture reads.
Tiny windows fade first. Quality 0 fades the finest bubbles earlier. When the
effective footprint reaches 15 cm the remaining patches give way to the
area-weighted slab. The contour fades to zero at trace concentrations.

The shapes and drainage rates are procedural approximations. They represent
groups of bubbles and do not track the trajectory of each bubble. The target
coverage is a statistical average. Individual close-ups can differ from it.
Offshore whitecaps still use the spectrum's estimated age and drift, as
described in [Waves, foam and surface light](WATER_APPEARANCE.md).

## Reproducing the checks

Build the native renderer, then run the following Vulkan tests with NumPy
installed. The first command after the build accepts `--gpu` and `--quality`
for comparisons between devices and rendering settings.

```sh
python3 build.py
python3 tests/foam_material.py --out shots/foam
python3 tests/water_appearance.py --out shots/water
```

The material test holds the camera and gas inventory fixed and changes the
mean radius from 1.20 mm to 1.21 mm. It measures edge correlation and the
upper tail of pixel changes so a sliding pattern cannot pass on mean brightness
alone. It also compares a half-resolution capture to a two-by-two average of
the original and checks for detail in a thin raft. These comparisons use the
displayed images. The water suite separately checks ageing, entrained gas,
surface brightness and the evolution of a quiet patch.
