# Shore crab foraging

Walk along the tideline near grass clumps. Drop a ripe seed head, flower
cluster, cone or coconut near a crab with **G** and back away several
metres. A visible, settled item with storage tissue can draw a scavenger.
It walks sideways, turns to face the food and alternates its claws. If you
run back toward it, it can abandon the meal and keep retreating briefly
after you stop.

The [habitat and controls](ECOLOGY.md) are unchanged. Foraging uses the
20 Hz plant clock, the live terrain and water query, the walker pose and
the same detached objects used for [eating](NUTRITION.md) and [carrying](GRIP.md).

## What a crab can detect

| Cue | Model |
| --- | --- |
| Light | Strength depends on sun elevation, incident intensity, cloud cover and the [local canopy](SUCCESSION.md). The visual range from the food surface varies from 0.48 to 3.86 m. |
| Carried scent | A downwind observer can detect up to 4.36 m in an open, dry breeze. Rain, crown shelter, spoilage, depletion and crosswind reduce that distance. |
| Barriers | Short, overlapping sphere probes against the rock geometry and samples of the bed along the eye ray reject obstructed candidates. Reaching the food requires a second clear path at mouth height. |
| Threats | Closing speed extends the startle radius by at most 1.4 m. The animal steers away from an estimate of the approaching walker's path. Very close contact can startle it even in darkness. |

The canopy attenuation comes from the same direct and diffuse optical
depths and wind wake used by seed recruitment. The smell model is a local
directional cue. It has no persistent concentration field and cannot trace
an odour around corners. A high wall can block the cue even when the real
wind could carry it over the wall.

## Contact and accounting

A crab avoids steep steps, rocks, occupied ground and deeper water.
Flooding above 45 mm redirects its escape uphill. The solver tests local
turns, keeps a short-lived preference for one side of an obstacle and
stays within its seven metre territory. It can remain trapped by a closed
barrier. The body uses a clearance sphere. Claws rotate about their joints
during a meal but do not exert physical forces on the fruit.

Food can be taken only from exposed, relatively still items. Held, packed,
fully spoiled, buried and fast-moving items are ignored. A crab can reach
94 mm past its mouth. A fresh meal supplies at most 12 mg of dry matter per
second. Intake is also bounded by the remaining edible mass, a minimum
shell and the animal's remaining capacity. Water and dissolved salt stay
with the food. The body shrinks at constant mean density and its drag area
changes with the square of its radius.

A hungry crab below 0.6 g of reserves can also graze exposed, living tissue.
Each withdrawal subtracts carbon at the affected organ and updates the
plant total, leaf and individual cell shares immediately. The carbohydrate
approximation uses 0.40 kg of carbon per kg of dry food.

Three quarters of ingested dry matter enters the reserve, up to 2 g. The
rest enters the waste total. Maintenance, locomotion, climbing and flooding
debit the reserve at 16.7 MJ per kg of dry equivalent. This ledger includes
respired matter in waste. Offspring receive a transfer from the parent
only when their home is free and sufficiently dry. The rates and distances
are gameplay approximations for one species.

## Runtime and replay

Observers are sorted by horizontal position. Each plant or detached item
is tested against nearby observers in persistent source order. Each animal
keeps the four strongest detached candidates and the four nearest grazing
candidates for terrain queries. A weaker cue can go unnoticed if all four
stronger sources are hidden. The canopy sweep is skipped when there is no
nearby threat, food or hungry grazer. Encounters do not store object pointers
between ticks. Saves retain the escape direction, alert response, feeding
pose and turn preference alongside movement, reserves and waste.

Run the CPU regressions from the repository root on Linux.

```sh
python3 tests/run_features.py --jobs 2 ecology foraging succession plant_archive checkpoint
```

The tests cover moving and receding walkers, shade, shelter, wind reversal,
darkness, blocked sight, skirting a low rock, competing scavengers, partial
meals, grazing carbon balance, claw movement, flooding and replay.
