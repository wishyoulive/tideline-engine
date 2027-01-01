# Saving long surface routes

A [surface route](SURFACE_ROUTE.md) can now pass the former 256-region
limit and the 2 GiB checkpoint boundary. Crossing a region still pauses
its local simulation. Returning restores the saved water, atmosphere,
plant tissues, animals, rock motion and player edits. Inventory and held
objects travel with the player.

The following example visits several regions, then returns to the first
location in a separate process. Run it from the repository root after
building the Linux headless executable.

```sh
build/tideline --surface 19.5 -154.9 --seed 1337 --width 320 --height 180 \
  --travel 19.7 -154.7 --travel 20 -155 --travel 21 -156 --travel 22 -157 \
  --warmup 0 --bench 1 --save route.sav
build/tideline --load route.sav --travel 19.5 -154.9 --width 320 --height 180 \
  --bench 1 --save return.sav
```

## Memory and disk

The engine keeps the active region and up to three inactive regions decoded.
It can stage one more during a transition. The largest individual region and
its validation buffers still have to fit in memory. Each archived region also
needs a small in-memory index entry and a 64-bit offset per 64 KiB page.
The index grows with the route.

Older regions share a temporary file in the system temporary directory. Its
pages are reused when a region returns to memory. Copies of a session keep
their own references to immutable pages. The system releases the backing
file on the last close, including on process exit. On Linux the file is
unlinked after exclusive creation. On Windows it uses delete-on-close.

A transition reads and validates the destination and writes any required
eviction before switching worlds. If temporary storage is unavailable, the
switch fails and the active region stays playable. Rebuilding geometry,
restoring the solver and paging are synchronous. Large regions can cause
visible pauses.

Allow space for the scratch file, the existing save and its replacement.
The scratch file can reach the high-water mark of simultaneously archived
pages. Saving writes a separate file beside the target, flushes it and
renames it only on success. Loading validates every region and the final
checksum before replacing the current session. The save is self-contained,
so the input file can be moved after a successful load.

## Format

The reader accepts versions 1 through 20. Sessions without chemistry or supplies retain
the version 17 layout for at most three inactive regions and version 18 for
longer routes. Version 18 uses an unsigned 64-bit inactive count followed by
strictly increasing signed 64-bit region IDs. Version 19 uses the same count
and ordering and adds [dissolved oxygen](OXYGEN.md) to each active chemistry
block. Version 20 adds [portable supplies](FIELD_PACK.md) to the player record
and a flag ahead of each region. A set flag introduces the signed totals for
solvent, salt, dissolved inorganic carbon, alkalinity, calcium and oxygen moved
by hand. Each file uses the latest layout needed by any of its records, including
those on disk. The active ID cannot appear in the list.
Changing residency alone leaves the serialized bytes unchanged.

The available [chart addresses](../src/world/surface_region.h), free disk
space and 64-bit file offsets bound long routes. Coastal strips still use
their existing signed ID range. Per-field limits and consistency checks apply
to every region. Engines built before oxygen transport cannot read version 19.

## Verification

```sh
python3 tests/run_features.py --jobs 1 checkpoint region_cache dissolved_oxygen provision_exchange
```

The CPU test visits 601 regions, reverses the route and compares the entire
save. It also checks independent copied sessions, repeated page reuse,
older records, corruption and failed writes.

The optional larger test constructs packed 1024×640 coast planes. Use a
disposable working directory and keep at least 6 GiB free on the temporary
and working filesystems. On Linux the following limits the test process to
256 MiB of virtual memory.

```sh
(cd build/features && ulimit -v 262144 && ./region_cache --large)
```

The test writes and reloads a checkpoint larger than 2 GiB, removes the file
and revisits regions on both sides of the boundary. It compares the packed
planes exactly. An isolated Linux x86-64 run with GCC at `-O2` saved
2,191,862,804 bytes across 289 archived regions, including 209 complete
coast records. Peak resident memory was 87,124 KiB. This measures storage
with synthetic fields and excludes the renderer.
