# Foam admission and turnover

The coast stores thick foam and raft gas as equivalent columns in metres. They share a surface bubble count per square metre. The submerged column has its own count. Air from a breaker, wind or rock wake enters only if the receiver can hold both its volume and its number.

For bubble volume `v = 4πa³/3`, the admitted column is the least of the offered column, free gas capacity and free count capacity times `v`. Only this amount dilutes the old surface age and displacement. Rise transfers the same fraction of both measured submerged moments. The radius limit for rise speed cannot create or remove bubbles during that transfer. Bubbles unable to rise remain submerged and can still dissolve. Unaccepted bed gas stays stranded and continues its ordinary decay.

The caps are local storage limits. Transport into an already overloaded cell vents excess gas with its proportional count. Bursting removes a fraction of the pre-burst population, then only the retained raft volume generates daughter bubbles. Dissolution, breakup and coalescence remain independent physical source and sink terms. These limits do not turn foam into a globally conservative fluid or feed momentum back into the water.

## Breaker rate

Both backends use the same Froude and depth gates, generation multiplier and turbulent-speed contribution. At `swash.foamGen=0.25` and `swash.foam.subFrac=0.35`, the former full-breaker source of 1.1 m/s could fill the 3 mm surface reservoir from empty in 17 ms. Its count kept increasing after saturation. The new `swash.foam.C_brk=0.045` m/s gives about 0.41 s for the same turnover before losses or additional sources, comparable to the 0.5 s wind overturn model. `swash.foam.C_tke` stays at 0.010. Existing parameter names and saved population layouts are unchanged. An explicit `set swash.foam.C_brk 1.1` still requests the former rate with the corrected admission rule.

The following GPU checkpoint samples use seed 1337 after 100 warmup steps. They include cells with |x| below 9 m, z between −5 and 16 m, depth above 4 cm and Froude number above 0.75. Saturated means thick gas above 2.9 mm. The listed gas percentiles include the raft.

| Preset and model | Saturated | Surface gas p10 / median / p90 (mm) | Median radius (mm) | Median age (s) |
| --- | ---: | ---: | ---: | ---: |
| 3, previous | 100% | 3.01 / 3.02 / 3.05 | 0.20 | 0.04 |
| 3, paired limits with old rate | 100% | 2.98 / 2.99 / 3.03 | 0.47 | 0.35 |
| 3, paired limits and new rate | 18% | 0.52 / 1.82 / 3.00 | 0.43 | 0.21 |
| 1, paired limits and new rate | 73% | 2.16 / 3.00 / 3.01 | 0.41 | 0.45 |

`tests/shore_waves.py` suppresses rock wakes. Between steps 30 and 100 the front moved 2.50 m for seed 1337 and 3.25 m for 1729. At step 100 the 2 m transects contained 4.45 and 6.09 m² of integrated floating tracer. The central 16 m retained 0.01176 and 0.00123 m² of stranded tracer in the 8-bit diagnostic. Those areas integrate normalized state. Multiply the stranded area by the strand scale to obtain the gas volume. Cold start still had no visible breaker in the transect at step 210.

## Checks

Run these checks from the repository root on Linux.

```sh
python3 build.py
python3 tests/run_physics.py foam_population foam_transport fluid_grid coastal
python3 tests/run_water_contact.py
python3 tests/shore_waves.py
python3 tests/run_swash_tests.py --skip-build --only T2B,T6
```

The native `foam_capacity` test reads the actual GPU buffers after twelve steps of a uniform supercritical channel with physical sinks disabled. It checks separate gas and number limits, the implied surface and submerged radii and the whole 0.2 s of retained material age. CPU tests also exercise partial admission, jammed rise, rewetting, displacement and zero capacity.
