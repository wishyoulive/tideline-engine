# Shore wildlife

Walk along the wet sand below the first clumps of dune grass. Small shore crabs
move sideways and flee when you get close. Drop edible plant material on the
ground and step back a few metres to give scavengers room to approach it.
On open flats, watch for [curved-billed shorebirds](SHOREBIRDS.md) stalking
the same crabs. Approach on foot to interrupt a hunt.

## Habitat and controls

The scene generator searches downhill from low vegetation for gentle,
unobstructed ground near the waterline. Habitat depends on the seed, terrain,
vegetation, water and rocks. It can support up to 18 territories, with every
fourth territory initially vacant. A barren shore can have none.

Wildlife is enabled by default. To generate a new scene without animals, load
a parameter pack with `--pack quiet.pack` containing these two lines.

```text
tideline-pack 1
ecology.enabled 0
```

The toggle takes effect when the scene is generated. Disabling foliage also
suspends animal ticks and hides the shared geometry. Checkpoints retain the
occupants, movement, age, reserves, waste and inherited speed of each territory.
The canopy archive stores home locations and posed joints.

## Simulation

- The 20 Hz foliage step drives foraging, escape and metabolism. Temperature,
  rain and wind affect movement. Rising water prompts uphill escape, using the
  same bed, depth and current query as other moving objects. Outside active
  water samples this query falls back to the tide. Rocks, steep drops, deep
  water and the seven metre home radius limit travel.
- A crab can take dry matter from dropped food within reach. Stowed, held and
  fully spoiled items are excluded. Hungry crabs also tap nearby plants' sugar
  stores. Each bite reduces the source mass, credits 75% to the animal and
  accounts for the rest as waste. Respiration and locomotion debit reserves.
  At zero reserves the animal dies and frees its territory.
- A well-fed adult can transfer reserves to an offspring in a nearby vacant
  territory. Its speed varies deterministically around the parent's speed.
  Occupancy changes use existing geometry without reallocating the mesh.
- Each shell, two claws, eyes and eight articulated walking legs use 32 rigid
  segments in the foliage renderer. Two-link leg poses follow travel distance
  and the local terrain normal. The legs are visual and exert no contact
  forces. Body movement uses local steering and terrain probes.

- A crab can also see a nearby hunting bird. A rock can conceal either animal.
  A successful strike empties the crab's reserve and frees its existing slot
  for later recruitment. The predator pays for its own movement and digestion.

Both species use simplified energy costs and life histories. Waste is an
accounting total and does not fertilize soil. Movement uses local steering.

## Regression test

Run `python3 tests/run_features.py` or build the focused test from the repo root
in Bash with a C++20 compiler.

```bash
c++ -std=c++20 -O2 -Isrc tests/ecology.cpp \
  src/physics/engine/{ecology,shorebird,foliage,scene_motion,rigid_dem}.cpp \
  -o /tmp/test-ecology && /tmp/test-ecology
```
