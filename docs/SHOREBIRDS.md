# Hunting on the tidal flats

Watch the wet sand at low tide in daylight. A bird steps slowly toward a
crab, then breaks into a run. The crab can spot it, turn away and flee.
An approaching walker can startle the bird into flight and spare the crab.
During a flood the bird lifts off and steers toward higher ground.

The model takes its bill shape, head markings, beach habitat and crab diet
from the Cornell Lab's [Hudsonian Whimbrel field guide](https://www.allaboutbirds.org/guide/Whimbrel/overview)
and [identification photos](https://blog.allaboutbirds.org/guide/Hudsonian_Whimbrel/id).
The speeds, thresholds, costs and population sizes below are gameplay
parameters. They have no field calibration.

## Habitat and movement

- The same `ecology.enabled` switch seeds [crabs](ECOLOGY.md) first.
  Three, eight and thirteen living crabs permit one, two and three birds.
  A site still needs gently sloped, exposed ground with wet sand or nearby
  tidal water, obstacle clearance and at least 15 m between bird territories.
  The search has eight candidate bearings per occupied crab home.
- Birds stay within 12 m of their own starting point. The 20 Hz wildlife
  step samples bed height, normal and depth. Each attempted move checks
  body clearance against stone and timber at most 9 cm apart. A running
  walker can alarm a bird farther away than a standing observer can.
  Body height follows a damped controller with bounded acceleration during
  takeoff and landing. Wind adds horizontal drift. A depth above 11 cm
  triggers takeoff. Strongly inundated patches can leave a bird circling.
- A hunting bird traces sight lines to at most three nearby candidates.
  Low light and rain shorten visual range. Water over 7.5 cm conceals
  prey. At close range the legs crouch, the neck flexes and the bill dips.
  The rendered bill tip must touch one of the four tapered shell segments
  on a clear path before a reserve can change hands.

## Dry matter and persistence

Each bird starts with 4.2 g of dry food equivalent. A contact transfers a
crab's remaining reserve exactly once, crediting 76% to the bird and 24%
to its waste. The crab keeps its prior waste and its empty territory.
Digestion takes 95–160 s. A bird at or above 4.5 g waits for its reserve
to drop before the next hunt. The 9 g cap is checked before committing
to a target. Walking, wingbeats, positive ascent and maintenance consume
reserve at 16.7 MJ/kg. The accounting identity in kg is

```text
reserve + waste = 0.0042 + ingested
```

`ingested` is a cumulative counter. Only reserve and waste contribute to
the current dry-matter balance. The ledger excludes structural body mass,
water and carcasses. A bird with zero reserve stops moving and its mesh
disappears. The region retains that record so revisiting cannot mint a
fresh bird. Bird migration, reproduction and soil return are outside this
model.

The [canopy archive](PLANT_ARCHIVE.md) stores each bird's rig, territory,
motion, wing and foot phases, alertness, probe, food ledger and timers.
The checkpoint still owns the crab records. Old regions keep their prior
population. Only a newly generated habitat can seed birds.

## Rendering and tests

Fourteen joint transforms drive the body, neck, head, tail, two-link legs,
feet, wings and wrists. The procedural mesh shares the rig's link lengths
and bill endpoint. The two index streams retain the leading edges and
feather tips. The shader filters fine feather bars as they recede. The
body probe approximates collision. Individual feathers and toes exert no
forces on the world.

For a close view of a freshly generated bird on the default island, use

```sh
build/tideline --seed 1337 --preset 3 --width 960 --height 540 --warmup 0 \
  --camera -25.46845 0.35778 8.53192 -162.2789 -7.6404 \
  --exec 'set sun.elevation 33' --shot shorebird.png
```

Run `python3 tests/run_features.py --jobs 1 shorebird ecology foraging plant_archive branch_fracture`.
The focused suite checks habitat rejection, body clearance, prey escape,
physical strikes, hunger, flight, mass accounting, archive corruption,
replay during a strike and flight, and both mesh index streams.
The `shorebird_scene` Vulkan test crosses between two coastal sectors, compares
the population and archive on return, then tests loading the older layout.
