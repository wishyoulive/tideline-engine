# Marine aerosol in local weather

The [salt transport model](../src/sim/marine_aerosol.cpp) carries dry
sea-salt mass in three forms on the 8 × 8 × 8 weather grid. A layer
stores free aerosol, cloud-borne salt and salt in falling rain or snow,
each in kg/m². Water, wind, droplet number and energy still belong to
[the weather solver](../src/physics/engine/weather3d.cpp). This is a
passive tracer. It diagnoses haze and transfers material to the surface
without changing the weather solver's water, radiation or heating.

## Inputs and outputs

Set both source inputs on `Atmosphere::Forcing` at initialization and
on each advance. A new marine site starts with up to six hours of
emissions, capped at 50 mg/m² and split 60%, 30%, 10% across its lowest
three layers. The initial mass is reported separately. Zero salinity
or zero regional marine fraction disables new emissions. Previously
emitted salt remains until it deposits.

| Field | Units | Meaning |
| --- | --- | --- |
| `seaSalinity` | g/kg | Sea salt content, default 35, capped at 100 |
| `marineFraction` | 0–1 | Regional availability of marine surface, default 1 |
| `now.saltUgM3` | µg/m³ | Free dry salt in the lowest central layer |
| `now.aerosolExtinction` | m⁻¹ | Visible haze extinction in that layer |
| `now.aerosolOpticalDepth` | 1 | Vertical integral of haze over the central column |
| `now.drySalt` | kg/m²/s | Dry salt settled in the central column per caller second |
| `now.wetSalt` | kg/m²/s | Salt delivered with liquid and frozen precipitation per caller second |

Only columns marked as ocean emit spray. The central column's emitting
area is further reduced by `resolvedM2`, the resolved land area in its
1 km² footprint. The free aerosol extinction excludes cloud-bound salt
to avoid counting cloud droplets twice. For a uniform near-surface
path of length `d`, the haze transmittance is
`exp(-now.aerosolExtinction * d)`.

### Surface coupling

In the viewer and headless `--live` mode, the local submerged fraction
sets the emitting area, up to the weather grid's nominal 5/8 ocean
fraction. A wholly inland chart starts with no marine source. The
lowest layer adds to visible haze. Direct sunlight is attenuated by
the column optical depth along a slant path, with a finite near-horizon
distance. The render approximation treats sea salt as grey scatterers.

The receiving terrain converts kg to g once, sends deposited salt to the
same brine and carbonate code as coastal splash, and includes it in
`Hydrology::Budget::marineSalt`. The atmosphere transfers the dry mass
of dissolved salt. The surface computes its heat of dissolution locally.
Submerged cells return fallout to the sea. The ocean boundary remains an
external reservoir.

* Dry deposition occurs independently of rain. Wet deposition cannot
  exceed 0.035 kg salt per kg of actual host-model fallout. It uses the
  **same delivery fraction** as the bounded liquid and snow queue. The
  wet reading covers both phases combined. Apply it once. If a receiver
  needs separate loads, split by the delivered water mass fractions.
* With automatic precipitation, use the coupled wet dose on receiving
  surface area. Manual rain or snow overrides surface weather independently
  of the simulated column. It carries no modeled wet dose. A manual
  override does not suspend cloud scavenging or store up a future dose.
  Dry delivery can continue during the override. These atmospheric
  totals describe delivery at the weather boundary. A catchment should
  book only what it actually accepts.
* The renderer steps local weather at 10 Hz. At 60 fps a new reading
  is available every six frames, with up to 100 ms of sampling latency.
  The central rate already includes weather acceleration. Integrate it
  over **caller time**, without a second time-scale multiplier. When
  multiple weather ticks run before a surface update, use the change in
  cumulative delivery across those ticks. No tick means no new dose.
  Rain and snow held above the delivery limit incur further delay.

## Bulk physics and limits

* At 35 g/kg the dry source is `1.473974e-13 * U10^3.41` kg/m²/s,
  with 10 m wind in m/s capped at 20. It scales linearly with salinity
  and emitting fraction. This is the integrated bubble spectrum for
  1–10 µm radius at 80% relative humidity from the
  [Monahan formulation](https://publications.gc.ca/collections/collection_2011/ec/En57-36-2008-6-eng.pdf#page=11).
  The integration assumes a dry density of 2,160 kg/m³ and a
  [dry radius half the reference radius](https://www.ecmwf.int/sites/default/files/elibrary/2008/11281-aerosol-analysis-and-forecast-ecmwf-integrated-forecast-system-forward-modelling.pdf#page=6).
  Larger direct shoreline splash and spume fall outside this mode.
* Upwind transport uses the weather solver's staggered winds and eddy
  diffusivity. Horizontal edges wrap. Vertical boundaries block air
  transport. Each donor shares a positive outgoing limit across all
  faces and phases. Settling can still carry material through the ground.
* Hygroscopic growth uses a [sea-salt hygroscopicity](https://pubs.acs.org/doi/10.1021/acs.est.2c02162)
  of 1.1 with relative humidity limited to 95%. The growth factor cubed
  is `1 + 1.1 RH/(1-RH)`. The dry spectrum gives an area-weighted radius
  of 1.684 µm for geometric extinction and a mass-weighted RMS radius
  of 2.577 µm for Stokes settling. Associated water changes effective
  radius and density only. There is no separate vapor debit.
* Cloud uptake approaches a 60 s timescale in thick cloud, at half the
  maximum rate for 0.05 g/m³ of condensate. Rain collectors use the
  host's Marshall–Palmer spectrum and fall velocity. A 1 mm snow
  collector has effective density 100 kg/m³ and speed 1.2 m/s.
  [Below-cloud collection](https://acp.copernicus.org/articles/22/11381/2022/index.html)
  is approximated by swept volume times a bulk efficiency. The chosen
  efficiencies are `(St/(St+0.35))²` for coarse salt and 0.8 for
  cloud material, with `St` the particle Stokes number. These are
  modeling assumptions. The solver does not resolve individual
  collision mechanisms or a distribution of aerosol sizes.
* The dissolved salt load is capped at 3.5% of local carrier water.
  Shrinking clouds transfer excess to available precipitation. When
  carrier water evaporates, residual salt re-enters the free aerosol.
  Cloud and precipitation separately settle at their host fall speeds.

## Conservation and replay

`Atmosphere::aerosolBudget()` reports two overlapping views. Across
the whole domain, initial plus emitted mass equals airborne, cloud,
falling, dry-deposited and wet-deposited mass combined, all in kg.
`residualKg()` reports the difference. In the central column,
`dryKgM2` is delivered immediately and `wetKgM2` equals
`heldWetKgM2 + suppliedWetKgM2`. These central amounts are already
included in the domain deposition totals.

Atmosphere snapshot version 2 appends the salt fields, delivery rates
and counters. The resulting 12,442 doubles fit the existing checkpoint
limit. Version 1 retained no salinity history. It restores with empty
salt stores and identical weather fields. The
[CPU regression](../tests/aerosol.cpp) exercises spectrum integration,
wind and mixing, dry fallout, activation, rain and snow scavenging,
evaporation, accelerated delivery, conservation, invalid snapshots and
deterministic replay. Run both weather suites with
`python3 tests/run_features.py atmosphere aerosol`. The integration
case in [spray_deposition.cpp](../tests/spray_deposition.cpp) isolates a
high beach from splash and checks deposited mass against the weather
ledger, including long frames, dry overrides and a fresh water reset.
The headless `[aerosol]` line reports the salt loading, optical depth,
domain deposition and mass residual.
