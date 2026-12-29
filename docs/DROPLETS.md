# Cloud particles, fallout and radiation

`WeatherModel3D` couples liquid and frozen condensate, rain, snow, solar
and thermal radiation, and the air near the ground. The weather grid is
coarser than the rendered cloud volume. A grid cell describes a population
of particles.

## Reproduce the checks

```sh
c++ -std=c++20 -O2 -Isrc tests/droplets.cpp src/physics/engine/weather3d.cpp -o /tmp/tideline-drops
/tmp/tideline-drops
python3 tests/run_physics.py weather3d
```

The standalone test includes these controlled cases. Values are rounded.

| Experiment | Result |
| --- | --- |
| Increase liquid number from 100 to 800 per cm³ with 0.12 kg/m² liquid at the same height | Effective radius drops from 15.54 to 7.77 µm and visible optical depth rises from 11.59 to 23.17 |
| Solve the same two columns under overhead sun | Ground-level downward shortwave flux falls from 652.5 to 452.6 W/m² |
| Hold 1.2 g/kg cloud water at saturation for an initial 100 s conversion step, without accretion or fallout | At 50 and 400 drops per cm³, rain production is 7.44 and 0.181 mg/kg |
| Run 128 seeded mixed-phase cases with sedimentation | Both the closed water budget and the constant-latent-heat enthalpy budget pass a relative tolerance of 10⁻¹² |
| Reload a nonuniform 8 × 8 × 6 atmosphere and continue for two steps | All 8,405 serialized doubles match the uninterrupted run on the same build |

## Particle populations

Enable `WeatherConfig::spectrumRain` alongside `WarmRain` or `Full`.
The default configuration preserves the adjustable Kessler autoconversion
law. `Full` also permits ice and snow. Temperatures are in kelvin and the
mixing ratios use kg of species per kg of dry air.

- Liquid mass and drop number travel through the same advection and diffusion
  stages. The number field `cloudDrops` is in drops per kg of dry air.
  New cloud water can activate drops up to `cloudNumberM3` (default 10⁸ per m³).
  As water evaporates, drops shrink. The 1 µm volume-radius floor limits
  the number that can remain active in a nearly dry cell.
- The spectrum mode uses the [Khairoutdinov–Kogan autoconversion fit](https://acp.copernicus.org/articles/21/3103/2021/acp-21-3103-2021.html)
  to estimate the transfer from cloud water to rain. For liquid mixing ratio
  `q` and concentration `N` in drops per cm³ the initial rate is
  `1350 q^2.47 N^(-1.79)` per second. The solver integrates that power law
  at fixed concentration during the reaction. The next stage integrates
  Kessler accretion with the total liquid inventory fixed. Both processes
  remove number in proportion to the cloud mass transferred.
- Liquid and ice use gamma radius distributions with assumed shape
  parameters of 10 and 5. Ice number is prescribed by `iceNumberM3`
  (default 10⁵ per m³). Rain uses the same Marshall–Palmer diameter
  distribution for optical area, ventilation and terminal speed. Snow
  has a 0.5 mm representative radius.
- Cloud droplet mass and number settle at different speeds. Integrating
  Stokes settling over each moment gives a higher fall speed to the mass,
  since large drops carry a disproportionate share. Both speeds have a
  0.25 m/s ceiling. Rain uses an analytic mass-weighted integral of the
  existing bounded exponential terminal-speed fit.
- Every sedimentation substep recomputes the rain speed in the receiving
  cells. Newly wetted layers can carry rain onward during the same call.
  Transfers cannot exceed the donor inventory. The solver caps work at 200
  substeps per column, so extremely long intervals can delay arrival at
  the ground. Use `stableTimeStep()` for normal driving.

## Optical moments

`cloudOptics(i,j)` returns one vertical column. `meanCloudOptics()` sums
over the horizontal domain before deriving radii from the ratio of the
third and second moments. An empty phase has radius zero. Liquid, ice,
rain and snow paths are in kg/m². `opticalDepth` includes liquid and ice.
`precipOpticalDepth` reports rain and snow separately from the cloud deck.

A cloudy column contains at least one layer with visible optical depth of
0.01 or more. `cloudFraction` is the area share of these columns.
`cloudBaseM` and `cloudTopM` average their lowest and highest cloudy
interfaces, in model altitude coordinates. Both equal zero in clear air.
A multi-layer column can have clear air between these two heights.

Visible extinction uses twice the geometric cross section. For path `W`,
particle density `rho` and effective radius `re`, the result is
`1.5 W / (rho re)`. The five solar bands use the same particle moments as
the model diagnostics. The three thermal bands approximate particle
absorption by the geometric area. The direct solar source starts inside
an optically thin sublayer. Successive doublings account for transmission
and repeated scattering through the rest of the cloud. This lets an
optically thick layer shade the lower atmosphere even when the cloud
occupies just one grid level.

## Water exchange and restart

`addSurfaceExchange(i, j, vapourKg, sensibleJ)` transfers signed integrated
amounts to the lowest fluid cell. Positive values enter the air. Use the
returned `vapourKg` and `sensibleJ` to debit the connected reservoirs.
`enthalpyJ` includes `Lv0 * vapourKg`. Counting that latent energy a
second time would create an energy error. A downward transfer is bounded
by the available vapour. Solid columns, non-finite input and transfers
outside the supported atmospheric temperature and moisture range return
zero. Supply only additional fluxes when built-in `surfaceFluxes` are
enabled.

`snapshot()` returns a vector of doubles. `restore(state)` checks the grid,
configuration, field bounds, solid walls, periodic faces and surface ice
inventory before replacing the state. Reload with the same configuration
and build for numerical replay. The caller owns the clock that schedules
weather steps and any external reservoirs.

## Cost and scope

A homogeneous layer with no horizontal divergence admits an exact vertical
pressure correction. General flows use the existing pressure solver, with
a cold start when the old pressure gives a larger residual. Identical
adjacent columns share their full radiative solution. Distinct columns
share only the constant quadrature nodes and reuse each layer's particle
moments and Planck integration across spectral bands.

This bulk model assumes an available aerosol population, equivalent
spherical ice and a fixed distribution shape. It omits aerosol chemistry,
graupel, hail, riming, irregular crystal habits and the sensible heat
carried by departing precipitation. Its saturation and fallout checks use
the model's constant latent heat convention. The tests establish numerical
budgets and expected responses to controlled changes. They do not establish
forecast skill or reproduce the drop spectrum of a specific storm.
