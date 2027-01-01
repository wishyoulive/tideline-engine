# Water and timber in the field

Walk with F in sandbox or start in survival. Press I to open the pack.
You can move while it is open. Number keys act on supplies. I or Escape
closes it. Closing restores the sandbox camera shortcuts.

| Key | Action | Cost or source |
| --- | --- | --- |
| 1 | Carve a bowl, then fit staves and a lid | 0.35 kg of timber, then another 0.60 kg |
| 2 | Scoop water 85 cm ahead | A puddle, river, estuary or sea |
| 3 | Drink up to 220 g | Requires space in the stomach and a cool liquid |
| 4 | Start or stop heating with fire stones | Stay within 1.5 m of a lit fire |
| 5 | Tip out everything, including ice and dry deposits | Ground or open water ahead |
| 6 | Stack up to 2 kg of timber | A nearby shelter holds 24 kg |
| 7 | Retrieve up to 2 kg | Limited by available space in the pack |
| 8 | Wring out a wet roof | Attached fabric within reach |

A bowl holds 500 g and a canteen holds 1,600 g. Both the vessel and the
contents count toward the carried load. In survival, collecting water or
materials also checks available space against 25 kg. Sandbox waives recipes.
Watch the salinity in grams per kilogram while filling. A fresh addition can
dissolve salt left over from a previous batch.

## Try a camp

Fell trees with H. Face a clear site and use J to spend 12 kg on a
shelter. Stack spare wood with 6. Move toward the edge and face out.
Press K on clear ground at least 1.7 m from the shelter centre to start
a fire. Each fire or refuelling costs 0.65 kg. Crafting, construction
and repairs spend carried wood first and draw any shortfall from the
nearest accessible stock. A failed action leaves the stock intact.

For a repeatable rainstorm, open the console and enter `set weather.precipitation 1`
and `set weather.airTempC 12`. Watch the retained mass rise on the pack
panel under a roof. Each fabric node contributes water in proportion to its
rest area. Wringing the roof lowers both its wetness and the weight supported
by the frame. Torn, detached cloth cannot supply a second copy of this water.
Return both settings to automatic with `-1` and `-100` respectively.

## Transfers and limits

* Ground interactions operate on the same 2 m cells that supply runoff and
  surface wetness. A transaction removes only liquid and dissolved salts,
  leaving ice, excess crystals and calcite grains in the cell. Pouring can
  return frozen solvent and crystals. The column and the vessel share
  [the saline freezing curve and dissolution energy](MATERIAL_COLUMN.md).
* Dissolved inorganic carbon, alkalinity, calcium and oxygen travel as passive
  tracers, measured in moles per vessel. They mix in the bowl and remain in
  the residue during boiling. Chemical reactions and gas exchange are active
  in the catchment. The vessel does not solve them internally.
* Open water is a boundary reservoir. River salinity includes the local
  estuary blend. The offshore boundary uses the configured seawater.
  Transfers beyond the catchment leave the finite domain. Ground budgets
  count signed hand transfers separately from runoff into the swash solver.
* Heating diverts up to 15% of the selected fire's thermal output, capped
  at 1,400 W. Moving away stops it. The vessel exchanges heat with the air.
  The weather solver receives sensible heat and water vapour on its next
  coupling tick. Boiling is fixed at 100 degrees C and leaves salt behind.
  The model omits pressure-dependent boiling, stone handling and convection
  inside the vessel.
* Drinking transfers both mass and salt to [digestion](NUTRITION.md).
  Untreated supplies and deteriorating food can cause a delayed, temporary
  reduction in mobility and increase fluid and energy use. These are game
  mechanics. They do not predict real illness or drinking-water safety.
* The stack consists of tapered logs sized by the same 520 kg/m³ timber
  density used by harvesting and structural calculations. Logs, fire frames
  and moving poles obstruct the walker and hand reach. Logs stay stacked
  until withdrawn or used. They are not loose rigid bodies.

## Persistence and checks

A checkpoint with a vessel, symptoms or hand-transfer totals uses file
version 20. The vessel and condition travel with the player. Roof water,
wood stacks and the signed transfer totals stay in each region. A cold
record without transfers only needs a one-byte empty flag when copied to
version 20. Untouched worlds can still use versions 17 through 19.

Run the standalone and rendered checks from the repository root.

```sh
python3 tests/run_features.py provisions provision_exchange nutrition checkpoint region_cache
python3 build.py
python3 tests/run_water_contact.py
```

The portable-water test covers 12,000 thermal cycles, treatment, dilution,
salt rejection, ice, residue and delayed symptoms. The exchange test includes
a partly frozen bowl, a rain-loaded sheet, refuelling at the construction
limit, and a route through both cached and paged-out sectors. The Vulkan
scenes use the same actions as the keyboard and sample the coastal and
inland water sources on both simulation backends.
