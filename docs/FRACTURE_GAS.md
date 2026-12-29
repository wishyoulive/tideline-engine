# Air and brine inside fractured rock

[FractureGas](../src/physics/engine/fracture_gas.h) attaches three rigid
control volumes to one [aggregate](AGGREGATES.md). Node 0 represents the
connected pores. Nodes 1 and 2 represent the geometric cavities. When
the cavities intersect, node 1 stores the volume of their union. A chip
can expose a pocket, compress its gas as seawater enters, and leave a pool
of brine after the tide falls.

The scene runs this exchange every 100 ms with `rock.pores=1`.
View 28 maps the rock temperature, saturation and pressure to red, green
and blue. A checkpoint stores pore state, elapsed time and cumulative
transfers. Changing the tide or chipping a boulder changes the boundary
conditions on the next exchange.

The [scene coupling](../src/render/rock_pores.cpp) samples eight points
around each boulder. On dry land the wettest adjacent catchment cell
supplies a finite amount of brine. Salt, water and sensible heat leave
that cell as they enter the stone. The sea and air act as open reservoirs.
The GPU uses the local tide where water probe data is unavailable.
An immersed vent injects gas and bubble count into wet coast cells,
using the receiving pressure and a 0.16 mm effective pore throat.
`emittedM3` measures the injected volume before dissolution, entrainment
limits or clipping at a dry cell. Air released outside the population
solver is counted separately in `unresolvedKg`.

After a Linux build, `python3 tests/run_water_contact.py` runs the same
breach in both coast backends with other aeration sources disabled.

## Coupling a rock

1. Call `reset(rock, material, temperatureC, pressurePa)` with the current
   `RockRec` and its lithology. The initial gas is dry.
2. Call `advance(dt, boundary)` for each local step. `waterLevel` is a world
   elevation in metres. A negative `availableWaterKg` selects an unlimited
   external reservoir. For a local film, set `wetness` and supply the actual
   solvent budget. Give each later rock only what remains in its cell.
   `salinity` is grams of salt per kg of solution. The incoming mixture
   is limited to 250 g/kg, and freshwater has salinity zero.
3. After a successful strike, pass the changed rock to
   `recut(rock, material, boundary)`. The matrix loses a proportional share
   of fluid with the detached material. Gas remaining in a breached cavity
   subsequently escapes according to its pressure. `FractureResult::ventedAirKg`
   is the reference-density mass of the newly exposed geometric void. Using
   that figure as a second source would count the air twice.
4. Store `snapshot()` as 12 doubles, in node order. Each node supplies dry
   air kg, liquid solvent kg, salt kg and temperature in kelvin. Replay
   the geometry first, call `reset`, then `restore`. An inactive cavity has
   four zeros. Restoration checks the actual volume and pressure before
   replacing any state.

Each `GasFlux` covers one entire call. `accepted == false` indicates that
the previous state was retained and the fluxes are zero. In particular,
a rejected pressure or temperature cannot silently enter the next save.
The checks guard numerical validity. They do not imply physical accuracy
over the entire accepted range.

| Quantity | Units | Positive direction |
| --- | --- | --- |
| `airOutKg` | kg | Into the atmosphere, negative during refill |
| `bubbleKg` | kg | Into the water, always nonnegative |
| `waterInKg` | kg | Liquid solvent into the rock |
| `saltInKg` | kg | Dissolved salt into the rock |
| `heatInJ` | J | Into the rock through its boundary, including transported energy |
| `wallHeatJ` | J | Non-advective part of `heatInJ`, including supplied `heatW` |
| `chipJ` | J | Stored sensible energy carried by detached solid |
| `pressurePa` | Pa | Largest final absolute gas pressure among the nodes |
| `excessPa` | Pa | Largest positive excess over the local air or water head |
| `saturation` | 1 | Liquid volume divided by total void volume |

Energy uses an absolute temperature reference. In particular, `chipJ`
follows the fragment. Adding that inventory as heat to the sea would
artificially warm the water. The four residuals compare pre-step and
post-step inventories against the external flows above.

## Model and units

- Matrix storage is the remaining aggregate volume times its pore fraction.
  The two normalized sphere volumes and their exact overlap scale by the
  product of the three ellipsoid radii. The solid thermal capacity is
  partitioned between the matrix and the cavity linings.
- The material permeability scales with the porosity factor
  `φ³/(1−φ)²` relative to the lithology reference. Grain-scale residual
  slits add parallel conductance proportional to aperture cubed. Local
  aggregate pore fraction modifies the resistance of each lining.
- Dry air obeys `p = m R T / (V − Vliquid)`. A porous link of area `A` and
  length `L` uses compressible Darcy flow
  `ṁ = k A (p₁² − p₂²) / (2 μ L R T)`. Matrix gas mobility decreases as
  `(1 − saturation)³`. Liquid carries its dissolved salt and sensible
  energy along the pressure, capillary and gravity gradient.
- A breached pocket has an effective mouth derived from the cut scale and
  cavity radius. Air discharge follows the isentropic pressure ratio up
  to choking. Gas can escape under water when its pressure exceeds the
  head at the top of the mouth plus the surface-tension threshold.
  Water can enter at the bottom simultaneously. Both rates use one
  implicit final pressure, solved in a bracket. Residual gas occupies at
  least 0.01% of a volume.
- Air carries `cp T` per unit mass across a boundary. Water transports
  sensible energy and pressure work. The solid, gas and brine share one
  local temperature. Integrating equal and opposite internal fluxes
  preserves mass and thermal energy in a sealed, insulated rock.
- Normal steps subdivide at 0.1 s for intact rock and 0.025 s for open
  cavities. The cap of 256 substeps bounds work for long calls. For
  transient measurements supply the changing boundary at a short,
  fixed interval.

## Verification and limits

Run the focused CPU test from the repository root.

```sh
c++ -std=c++20 -O2 -Isrc tests/fracture_gas.cpp src/physics/engine/fracture_gas.cpp \
    src/world/world.cpp src/world/rock_gen.cpp src/world/planet_stream.cpp \
    src/physics/engine/planet.cpp -o /tmp/tideline-fracture-gas
/tmp/tideline-fracture-gas
```

The test exercises sealed heating, internal relaxation, immersed venting,
salt transport, actual tool cuts, pressure bounds, rejected saves and
repeatable drainage. It compares a dry discharge against the isothermal
pressure solution and checks convergence as the step is halved. The
finite thermal capacity produces a small departure from isothermal flow.

The model resolves bulk pressure and inventory. It approximates throat
sizes, connected porosity, residual cracks, capillary suction and wall
conductance. Tiny isolated vesicles have no independent evolving state.
The liquid stays single-phase. Freezing, evaporation, gas dissolution,
salt crystallization, individual bubble trajectories and strain-driven
changes in pore volume are outside this solver. At a single site the
caller supplies salinity, heat and the available water mass. Conservation
of the surrounding world requires applying the corresponding boundary
fluxes exactly once.
