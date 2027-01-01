# Living sedge communities

River sedge is a freshwater tussock in the [surface chart](SURFACE_ROUTE.md)
simulation. Each clump has five to seven shoots, three ranks of narrow
blades per shoot, fibrous roots, and two to four seed-bearing culms at
initial maturity. Younger plants can have fewer organs. The triangular
stalk carries green bracts, hanging fruit and an upright terminal spike.
The blades respond to wind, water loss, pressure from the player and stress.
The shoots are flexible and yield no timber.

## Visiting a bank

Use either of the seed 1337 cameras below. The first creek crosses
semi-arid ground. The second river is in temperate forest at 1,879 m.

```sh
build/tideline --seed 1337 --surface 27.51422482502 -27.49544837798 \
    --camera -15.437 23.557 20.084 -32.462 -9 --exec "set sun.elevation 26" --shot creek.png
build/tideline --seed 1337 --surface -11.72275642933 -37.96850692575 \
    --camera -.235 1881.37 9.016 -54.772 -9 --exec "set sun.elevation 26" --shot river.png
```

The usual harvest action takes one spike. Its collision sphere represents
the fruiting part. The fingers hold the thinner stem below it. The spike
retains its species when carried between charts. A dropped spike that
comes to rest on suitable saturated soil can germinate if it retains
enough dry reserves and water. Standing shoots can also disperse seed
by wind. The ordinary [succession rules](SUCCESSION.md) govern spacing,
light competition, transfer from the donor and replacement of dead stems.

## Bank and water budget

The sampler places potential clumps in groups along the geographic left
and right banks of each [routed channel](SURFACE_RIVERS.md). Patch keys use
the drainage cell and downstream station in 4.8 m intervals. Positions
and headings follow the chart rotation. The candidates require a warm
enough growing season, little marine mixing, no conflicting plant or
boulder, and a bed between 16 cm below and 32 cm above mean stage.
The new sites follow the original upland plants. They use at most 110
additional live slots at normal density, 160 at high density, and always
share the overall plant cap. Initial roots stay within 70 m of the chart
centre so they remain inside the local aquifer.

On a new chart the shallow bank starts with pore water near channel stage.
The transition to the upland water table spans 1.5 to 6 m beyond each
bank. Gently graded alluvial deposits can hold water on terrain that the
upland slope rule would have classified as rock. Boulders and steep cuts
retain their hard substrate. The initial water, salt and heat are part of
the [groundwater](HYDROLOGY.md) inventory. Later uptake draws from the
same finite stocks as neighbouring plants, leaving salt in the soil.
Turning off groundwater restores the ordinary weather-driven plant
boundary. A restored water table replaces the generated one.

The 20 Hz plant clock samples ponded depth and salinity. An emerged tuft
can tolerate shallow water. As water covers most of the shoot, light and
root conductance fall. Salt reduces uptake and increases injury. Rain
washes the exposed blades and supplies the soil reservoir. A cotyledon
can establish only below 6.5 cm of flooding and 8 g/kg salinity, with
at least 48% relative root moisture. Saved plants retain any deferred
exposure as well as the ordinary tissue and stand records.

These are game-scale approximations. The river uses its existing mean
stage, without ongoing recharge from an infinite channel. Oxygen transport
within the shoot is represented by submergence stress. The model does
not resolve individual grains, seasonal flood hydrographs or a connected
underground network between clumps.

## Tests

```sh
python3 tests/run_features.py --jobs 1 river_sedge juvenile succession checkpoint
```

The tests cover root debits on both charts, chart rotation, canopy and
clump budgets, harvest, carried seeds, a second generation paid from
living tissue, dry and flooded conditions, rain, salt, geometry, saved
forcing and archive validation.
