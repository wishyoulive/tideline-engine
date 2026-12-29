# Coastal catchment

Every 0.1 simulated seconds, a 128 × 80 grid of 2 m cells tracks snow water
equivalent, liquid film, soil water, surface salt and dissolved pore salt.
Precipitation activates the model. Thaw adds fresh water. A downhill sheet
flow moves liquid and its dissolved load between cells. Evaporation leaves
crystals that can dissolve during the next storm. Infiltration moistens roots
and drainage carries salt out of the soil. Each transfer has a mass budget.

At the tide line the CPU and GPU coast solvers receive a single pulse of fresh
water per update. One catchment cell delivers equal depth to 3 × 3 CPU cells
or 8 × 8 GPU cells. The terrain shader reads the snow, liquid film and salt
crust. Plant physiology also samples the soil moisture and pore salt.

Set `weather.precipitation` to 1 and `weather.airTempC` to −5 for a snow
test. Let the simulation run for 30 seconds, then raise the temperature to
20 to see melting. Set precipitation to 0 to watch drying.

This is a shallow catchment approximation. The grid uses starting topography
and tide elevation, with estimated melt and infiltration rates. Snow changes
surface appearance without displacing geometry. Marine spray is an external
salt source and export to the sea is a sink. The offshore solver does not
advect salinity or resolve variable-density currents.

Run `c++ -std=c++20 -O2 -Isrc tests/hydrology.cpp -o build/hydrology && build/hydrology`
to check snowfall, dissolution, transport and conservation.

## Groundwater and roots

The live scene initializes an unconfined four-metre aquifer below each
2 m catchment cell. Percolation carries solvent, dissolved salt and heat
out of the root zone and into this store. A half-second finite-volume
step exchanges fluid between cells using the difference in hydraulic head,
overlapping wet thickness and harmonic conductivity. Inundated pores
refill from an external tidal boundary. An overfull land cell discharges
a spring into the surface film. Evaporation and transpiration leave salt
behind. Energy follows the transported solution and a thermal link
exchanges heat between pore water and the sediment.

The initial water table, hydraulic properties and brackish transition
are estimates for gameplay. This is a depth-integrated porous layer.
It has no vertical salinity profile and no long-range pressure solution
through bedrock. The local ocean is an open boundary. The aquifer ledger
records the net mass and heat that cross it.

Two samples on each living root locate the available stocks. The
absorbing area, local water table and capillary height set its share.
Each plant receives a cap before the xylem update and spends only the
amount it takes up. Dormant updates reserve no water. Unmapped plants
continue to receive the external weather boundary. Version 5 saves
retain the aquifer cells, half-second phase and exchange totals.
Set `surface.groundwater` to 0 before creating a world to exercise
the weather-only root supply.

`tests/groundwater.cpp` checks heat, water and salt closure across a
tidal cycle, warm rain, a spring, sand, soil and rock,
then places twelve plants on a shared patch after a dry interval.
The test also exhausts the liquid supply to check for overdrawing.
