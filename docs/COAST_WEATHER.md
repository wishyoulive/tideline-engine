# A live atmosphere over the catchment

Use `--live` to turn on the interactive weather model during a Linux capture.
Without that option headless runs use the prescribed weather, which is useful
for repeating a camera test. A saved session preserves the chosen mode.

```sh
build/tideline --live --seed 1337 --width 1280 --height 720 --warmup 90 \
    --exec 'set sky.clouds 0.55; set weather.timeScale 6' --shot live.png --save live.sav
build/tideline --load live.sav --bench 30 --shot later.png
python3 tests/restart.py --live
build/features/atmosphere --long
```

## Where the water goes

The model has 8 × 8 columns with 8 layers, each 1 km × 1 km × 375 m. A
256 × 160 m patch of coast overlaps the central column. The renderer advances
the air every 0.1 s of simulation time. It passes the signed mass of water
evaporated or condensed on land, transpiration drawn from the aquifer, and
the sensible heat exchanged with exposed ground. The lower boundary removes
the land area from its bulk flux calculation. Submerged ground exchanges
heat with seawater. The remaining sea surface has a prescribed temperature.

Temperature, pressure, winds and humidity drive pore ventilation, aerosol
transport, cooling, waves and plant mechanics. The local radiative fluxes
drive the material columns. The solar angle and strength remain controllable.
Liquid rain and frozen fallout are accumulated separately. Excess delivery
above 0.008 kg/m²/s waits in transit and is saved. The prescribed rain
control overrides delivery for experiments. It is an external forcing.
The ocean is an open boundary. Atmospheric closure alone does not establish
a closed planetary water or energy balance.

The C-grid solver advects momentum through the dual cells around faces.
Reconstruction limits the slope and the pressure projection enforces
the reference-density continuity equation. Scalar diffusion uses the same
dry-mass conductance on either side of a face. This matters when layers have
different densities. The terrain, local ocean and atmosphere have different
resolutions and do not exchange a separate velocity profile at each beach cell.

## Reproducible checks

The extended test in [atmosphere.cpp](../tests/atmosphere.cpp) runs 10,800
simulated seconds of saturated air at 24 °C over a 29 °C sea with 18 droplets
per cubic centimetre at activation. It counts imported vapour, local exchanges,
bulk evaporation, all suspended phases and fallout. On Linux the maximum
relative mass residual was 3.54 × 10⁻¹⁵, peak local wind was 5.49 m/s and the
central column received 1.563 mm of rain. The test also saves and restores
during convection. This checks numerical stability and consistency for this
scenario. It does not validate rainfall against an observed storm.

`weather.timeScale` accelerates the air only. A call advances at most sixteen
stable substeps and preserves the time still owed. The lateral boundaries
are periodic with an imposed upwind moisture and temperature exchange and
relaxation of the mean wind. The sky synthesizes unresolved structure below
the kilometre grid and outside the local volume. See [live cloud rendering](LIVE_CLOUDS.md).
