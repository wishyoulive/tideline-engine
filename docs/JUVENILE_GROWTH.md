# From cotyledon to crown

An emerged seedling carries its original collar, root and cotyledon through
development. Established plants created with full canopies retain their
existing growth path. A seedling can extend a new shoot, develop lateral
roots and open a crown from its own assimilated carbon and stored water.

## Geometry

The first new shoot's meristem records the number of completed divisions.
A division scales the young axis and its tissue cells together, reinforces
the collar and appends new organs in deterministic order. Lateral roots
grow earlier in the sequence than the crown. Blades use successive golden
angles around the axis. The first shoot carries a tuft of basal tillers for
grass, radiating branches for shrubs, an apical fan for palms or tapering
branch levels for pines. [Sedge](RIVER_SEDGE.md) tillers each carry three
ranks of sheathing leaves.

| Growth form | Crown divisions | Main axis at final division | New blades or clusters |
| --- | ---: | ---: | ---: |
| Dune grass | 52 | 0.065 m | 52 |
| Beach shrub | 74 | 0.85 m | 150 |
| Coconut palm | 96 | 4.85 m | 16 |
| Coastal pine | 96 | 5.42 m | 90 |
| River sedge | 58 | 0.065 m | 36 |

The main axis excludes the 3 cm collar, blade lengths and lateral reach.
These targets approximate the engine’s species. Division counts are
developmental steps, with no fixed duration or guaranteed mature height.
The geometry model scales young internodes together. It does not model
individual growth rings or the permanent length of each woody section.
A broken axis keeps its existing geometry and uses the ordinary tissue
solver. A complete healthy crown can fund one reproductive organ, which
then follows normal harvest, ripening and [dispersal](SUCCESSION.md) rules.

## Paying for growth

The plant first builds a proposed structure in isolation. The same tissue
builder used at germination measures biomass, storage, root area, axial
conductance, bending stiffness and breaking moments. The plant pays
0.45 kg of structural carbon per kg of new dry matter, with an 80% growth
yield. Growth respiration accounts for the remainder of the charge.
At least 0.002 kg of soluble carbon per kg of dry tissue must remain.
At reserve saturation, 0.25 kg C per kg dry, a recruit declines excess
fixation before transport. This prevents years of carbon accumulation
while its growth is water-limited.

All water for expansion comes from existing compartments. Redistribution
preserves their established gradients where possible. A proposal must
retain at least 55% of the enlarged water capacity. A rejected proposal
spends only a developmental opportunity. Root uptake, transpiration,
abscission and maintenance still follow the [plant exchange](TISSUE.md).
There is no external fertilizer supply or explicit mineral nutrient pool.

The saved meristem and ordered skeleton provide the growth state. Older
cotyledons can retain a set of early blades ahead of the new shoot. A
geometry-only division also advances the mesh version so a changed trunk
or frond rebuilds even between new leaf appearances.

## Verification

Run `python3 tests/run_features.py juvenile tissue stand_competition`.
The juvenile test follows all five species for a year of hourly samples
under constant favorable light. It checks water and carbon balances, cell
inventories, renderer organ meshes, structural anchors and archive reloads.
Other cases cover depleted reserves, limited root water, seed production,
day and night exposure, wind and deterministic worker scheduling.
These accelerated tests describe the model under controlled forcing.
A field forecast would require site and species calibration.
