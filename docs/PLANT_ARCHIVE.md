# Saving the living canopy

`src/physics/engine/plant_archive.h` stores the ordered plant system for
same-build continuation. It preserves dormant plants, live and shed organs,
seed and growth counters, skeleton poses and forces, cell chemistry,
tissue storage, exchange totals and partially elapsed detail clocks.
Pending work includes the time-weighted weather and local root allocation.
The next stochastic growth draw uses the saved seed and division count.

The archive includes structure meshes' skeletons, imported loose-organ rigs
and animal joint poses in their original slots. It excludes scene pointers,
callbacks, graphics resources, collision caches and external body motion.
The checkpoint owner retains detached bodies and crab records separately.
When a branch fractures, the FOL2 archive also owns the [fallen branch](BRANCH_FRACTURE.md)
and its support geometry, including the mapping to its original wooden segments.
FOL3 adds [shorebirds](SHOREBIRDS.md), allowing zero fallen branches and
appending bird records, including depleted territories.

FOL4 adds [canopy competition](SUCCESSION.md) when a biological plant has
non-default stand state. It permits empty branch and bird sections. A
predictor row per biological slot preserves light transmission, the lateral
gradient, chronic suppression, dead stem time, exported residue and the
original site's identity after replacement. Each row has a two-byte mask
and at most 69 bytes of overrides. No additional per-leaf fields are saved.
FOL1–3 load with open light and zero history. Their encodings stay unchanged
until a newer feature needs storage. The outer checkpoint version is unchanged.
The renderer also owns its fractional time to the next plant tick.

FOL5 applies only when a [river sedge](RIVER_SEDGE.md), its original
slot identity or a transported spike is present. This tag permits an
empty stand history. Each sedge work row retains two additional doubles
for flood depth in metres and salinity in g/kg. The species and spike
have distinct one-byte IDs. This keeps a carried spike identifiable
across regions. Existing FOL1–4 records retain their original layout.

## Integration

1. Capture after the plant step with `encodePlants(foliage)`. An empty result
   means the source was invalid. An empty forest still has a valid header.
2. Validate a complete region with `validPlantArchive(bytes, crabs, items)`.
   The single-argument overload checks only the botanical block.
3. Use `decodePlants(foliage, bytes)` to replace the canopy. Failure leaves
   the old system untouched. Success rebuilds its GPU-ready snapshot and
   clears previous external bodies and crabs. The branch and bird records
   come from the archive.
4. Call `bindPlantActors(foliage, crabs, items)` to check the body references
   and rebuild the final snapshot. This preserves each animal's archived
   ground-relative pose. It reconstructs the habitat origin and rig index
   from the corresponding plant record. Rebuild the mesh for the restored
   topology even if the version counter matches the previous sector.
5. Provide the current scene queries on the next simulation step. Pending
   weather retains numeric parameters only. The plant solver uses no world
   callback to integrate an already elapsed plant interval.

For an item newly crossing a sector boundary, set `transported=true` and
`plant=UINT32_MAX` on the incoming body. Binding reuses an unoccupied loose
rig in the destination or appends one. Items already saved in that region
retain their precise indices. Duplicate body references and duplicate
held items are rejected.

## Format and limits

`FOL1` uses fixed-width little-endian fields and a checksum to detect
accidental corruption. Masks omit repeated bit patterns within a tissue or
organ type. The decoder can predict synchronized cell values from their
organ's storage and pose. Overrides store exact scalar bits when the
prediction differs. No precision reduction is used. Matching floating-point
evaluation and the same schema are required.

The reader checks byte availability, finite scalar bounds, array budgets,
parent ordering, contiguous cell ownership, tissue composition and aggregate
mass before replacing the active canopy. Limits include 128 MiB per block,
320 MiB of decoded record storage, 18,432 plant or prop slots, 64 animal
rigs and 16,384 loose bodies. Each plant supports up to 1,024 nodes, 512
leaves and seven tissue records per node. In one 210-plant sample with
97,664 cells and 18,730 nodes the block occupied 7,203,744 bytes before
any checkpoint compression.

## CPU verification

```sh
c++ -std=c++20 -O2 -Isrc tests/plant_archive.cpp \
  src/physics/engine/{foliage,ecology,shorebird,scene_motion,rigid_dem}.cpp \
  -o /tmp/tideline-plant-archive
/tmp/tideline-plant-archive
```

The test compares encoded state and GPU snapshot bits before and after
160 further plant ticks, including a flush of deferred work, weather changes,
storm damage, growth, harvesting, wildlife and transported items. It also
checks malformed input with both intact and recomputed checksums, and
verifies that failed reads leave the original system usable.
