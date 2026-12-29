# Sunlight and seawater

The sky and the direct solar beam now use the same emitter. The renderer
integrates Planck radiance and the engine's CIE 1931 functions every 5 nm
from 380 to 780 nm. Each of the ten atmospheric transfer bands gets its
linear RGB weights before the extinction calculation. Samples on an edge
are split equally. Negative colour-matching coefficients remain signed
until after summation. A change in `sun.temperatureK` keeps the integrated
photopic intensity fixed. The default is 5772 K. The RGB tint controls
remain available for art direction. The weather model has its own broadband
solar energy budget.

The wet terrain, rock, foam and sea passes share the same water coefficients.
At 650, 550 and 450 nm, pure water absorption is 4π times the imaginary part
of the refractive index divided by wavelength, using the [engine's Segelstein
tables](../src/physics/engine/spectral_rt.cpp). Particles add absorption
proportional to inverse wavelength and backscatter proportional to its square
root. The default particle contribution at 550 nm is 0.018 m⁻¹ for absorption
and 0.0044 m⁻¹ for backscatter. `ocean.absorption550` and
`ocean.backscatter550` set those independently. The solver adds local
resuspended sediment and bubble effects separately.

The real index follows [Quan and Fry, equation 3 and table 1](https://wm.umg.edu.pl/sites/default/files/zalaczniki/refr-sal-temper.pdf).
The fit is held at the nearest boundary beyond 0–30 °C and 0–35 g/kg.
The underwater sky uses the separate Fresnel response, critical angle and sun
direction for each band. The above-water view uses the green index for geometry
and a three-channel approximation to attenuation and backscatter. Changing
salinity also affects material and pore physics. Changing optical controls
alone does not add sediment to the water.

For an elevated camera looking down, the optical path ends at the camera.
The renderer integrates the lower Rayleigh and aerosol layers along that
segment, with a single scattering approximation. At grazing incidence it
still fades the outer edge of the finite water mesh into the sky.

## Checks

```sh
python3 tests/run_features.py
python3 tests/spectral_water.py
python3 tests/coast_optics.py
python3 tests/cloud_transport.py
python3 tests/water_appearance.py
```

The CPU test integrates a white path through ten bands and compares it to
a separate full-spectrum CIE integral. The GPU tests compare actual images
with independent variations in emitter temperature, particulate absorption,
scattering, salinity and water temperature. The four refraction samples
in the CPU test were selected from the fresh and salt water data in table 1.
