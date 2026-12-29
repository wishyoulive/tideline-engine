# Coastal material columns

[`material_column.h`](../src/physics/engine/material_column.h) advances one square metre of exposed or submerged ground. Each tile stores three doubles for skin temperature, deep temperature and charge per area. The column reads the same surface and pore reservoirs that hydrology transports. It allocates no storage, has no neighbour dependency and can advance independently per tile.

## Integration order

1. Keep the material fixed for a given substrate. Select sand, soil, rock or a permanent water slab. Set `marine` when a rising tide covers the bed.
2. Add precipitation and spray to the hydrology cell. Set `rainKgM2s` and `snowKgM2s` to the rates already applied. The rates supply the sensible heat correction and the energy cost of dissolving crust. The column never adds a second dose of precipitation.
3. Call `advanceMaterialColumn(state, material, cell, forcing, seconds)`. The usual hydrology tick is 0.1 s. It updates `cell.water` and `cell.snow` in place. On land this step owns thaw, freezing, evaporation, dew, frost and sublimation. Multiply `evaporationKgM2` by tile area to update the signed water loss. Negative loss is atmospheric deposition.
4. Apply infiltration, drainage and runoff. Limit transported salt to the dissolved fraction. Call `inspectMaterialColumn` with the updated cell to sample the final properties without advancing time. During immersion the column exchanges heat and charge with the sea. Hydrology retains ownership of marine melt, precipitation and export.

Use `advanceMaterialColumn<false>` in a hot loop to omit the four residuals. The temperatures, charge, phase changes, physical transfers and post-step properties are the same. Residual fields in this mode are zero by construction. Checkpoints need the three state variables and the existing cell reservoirs. A change of material changes the heat capacity and capacitance, so any material replacement should account for that change in energy.

| Input or output | Units and meaning |
| --- | --- |
| `cell.water`, `cell.snow`, `cell.soil` | kg/m² of liquid, snow water equivalent and pore water |
| `cell.salt`, `cell.brine` | g/m² of total surface salt and pore salt |
| `airC`, `skyC`, `seaC` | °C, with an effective radiating temperature for the sky |
| `humidity`, `windMs` | Fraction relative to liquid water and wind speed in m/s |
| `solarWm2`, `heatWm2` | Incident sunlight and signed additional heat flux in W/m² |
| `currentAm2` | Signed external current into the surface in A/m² |
| `salinity`, `seaSalinity` | Grams of dissolved salt per kg of solution |
| `crustGm2`, `dissolvedGm2` | Solid and dissolved fractions of the surface salt inventory |
| `frozenKgM2` | Signed snow gain, including vapour deposited as frost or lost to sublimation |
| `conductivitySm`, `potentialV` | Effective leakage conductivity in S/m and signed voltage relative to ground |

## Heat, salt and phase equilibrium

The skin is 1 cm thick above a 12 cm reservoir. Wetness changes thermal conductivity and albedo, and snow increases reflected sunlight. Surface exchange uses the existing weather module's Buck saturation pressures and water heat capacities. Wind drives sensible heat exchange and vapour transport. The longwave term uses the secant of the Stefan–Boltzmann law between the original skin temperature and sky temperature. The new skin and deep temperatures are solved together. Setting `atmosphere=false` disables air, sky and vapour exchange while leaving explicit sunlight and heat sources available for controlled tests.

With 0 °C liquid as the reference, the surface enthalpy in J/m² is

```text
H = (Cmatrix + Cl × water + Ci × snow) × surfaceC
    − Lf × snow + ΔHsolution × dissolvedSalt
```

The matrix term includes the heat capacity of the surface salt. The vapour flux carries its own sensible and latent enthalpy. Therefore removing a kilogram of ice requires the sublimation heat and removing liquid requires the evaporation heat. Incoming rain can cool the surface both by sensible heat exchange and by dissolving salt.

The equilibrium cap of 360 g/kg of **solvent** matches hydrology and approximates [USGS measurements at 0 and 25 °C](https://pubs.usgs.gov/bul/0669/report.pdf#page=212). Dissolution consumes about [3.9 kJ/mol of NaCl](https://alpha.chem.umb.edu/chemistry/genchem/104/files/104overheads/Ch104KotzCh14ov1.pdf#page=9). An empirical water activity curve approaches 0.753 at saturation, consistent with [the NIST humidity table](https://nvlpubs.nist.gov/nistpubs/Legacy/BSS/nbsbuildingscience157.pdf#page=56). This allows dry crust to take up moisture before pure water would form dew.

Freezing rejects salt into the remaining liquid. Three linear intervals in salt per kg of solvent connect pure water, [seawater freezing points at 35 and 100 g/kg of solution](https://www.teos-10.org/pubs/Feistel_2008.pdf#page=19) and the [approximate NaCl eutectic near −21 °C](https://www.fhwa.dot.gov/publications/research/safety/95202/005.cfm). In a mixed cell, substituting the freezing curve into the enthalpy equation gives a quadratic with one positive root. The pure-water and eutectic plateaus use linear latent heat balances. No iterative phase search or per-tile equilibrium database is needed.

## Charge and energy accounting

A fixed 10 cm path leaks charge through the matrix, connected pore water and a parallel surface film. The pore term uses an [Archie-type saturation exponent of two](https://pubs.usgs.gov/sir/2011/5005/downloads/SIR11-5005.pdf#page=6). The fluid conductivity approximation is anchored to [standard seawater at 15 °C and practical salinity 35](https://www.teos-10.org/pubs/gsw/html/gsw_C3515.html). Its temperature correction is a local approximation. The fit uses g/kg as a proxy for practical salinity.

For fixed conductivity during a tick, the exact solution of `dq/dt = current − q/τ` uses `τ = permittivity / conductivity`. It remains stable when seawater relaxes charge many orders of magnitude faster than a weather tick. The integrated current to ground gives the source work. The difference between that work and the change in stored field energy heats the skin.

The default audited call checks the following balances per square metre.

```text
Δ(water + snow) + evaporation = 0
crust + dissolvedSalt = surfaceSalt
Δcharge + groundCharge = current × seconds
Δ(skin enthalpy + deep sensible heat + field energy) = netHeat + electricalWork
```

`netHeatJm2` includes radiation, sensible air or sea heat, vapour, precipitation correction and the imposed heat source. `conductionJm2` is positive into the deep layer. Both conduction and `jouleJm2` are internal transfers. Adding either again to the total energy budget would double count energy.

The audit begins after incoming material has been placed in the cell and ends before transport. Runoff, pore mass transfers and ocean export can carry enthalpy between calls. A domain-wide energy budget must account for those transfers separately. The local solution assumes finite coastal weather inputs, nonnegative stores and weak currents in a linear dielectric. Its scope excludes boiling, electrical breakdown, electromagnetic wave propagation, pore freezing and detailed multicomponent brine chemistry. The dry and wet material coefficients are representative presets. The seawater and salt fits are approximations for interactive use.

## Verification

Run the column suite from the repository root with a C++20 compiler.

```sh
c++ -std=c++20 -O2 -I src tests/material_column.cpp -o /tmp/tideline-column
/tmp/tideline-column
```

[The tests](../tests/material_column.cpp) check a closed two-layer heat balance, phase boundaries, rain dissolving crust, frost and sublimation, salt-driven moisture uptake, submerged mass isolation, transient and stiff charge relaxation, timestep convergence and 30,000 seeded cases comparing the production and audited paths. The residuals measure bookkeeping and numerical accuracy. They do not measure agreement with a specific beach.
