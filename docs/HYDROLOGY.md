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
