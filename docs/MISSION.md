# Orbital survey experiment

Run a seeded flight without initializing Vulkan. The first command follows the default survey instrument for 6,000 simulated seconds. The second repeats it with a heavier payload and a delayed second burn.

```sh
build/tideline --seed 1337 --mission build/survey.csv --mission-seconds 6000
build/tideline --seed 1337 --mission build/heavy.csv --mission-seconds 6000 \
  --exec "set mission.payload 600; set mission.delay 900"
```

Use `build/tideline.exe` on Windows. Each command overwrites the named CSV. The duration accepts 1 to 86,400 seconds. Parameter packs and `--exec` use the regular registry. Command overrides take precedence over a pack.

Plot `altitude_m`, `irradiance_Wm2` and `battery_J` against `time_s` to see orbit raising, eclipse and recharging. A seed of 1337 with default settings gives a 416 kg initial mass. After burning 23 kg of propellant and releasing 45 kg of empty structure, the vehicle has 348 kg left. The ideal integrated thrust increment is about 175 m/s. Actual velocity also changes under gravity and drag.

| Parameter | Meaning | Default |
|---|---|---|
| `mission.altitude` | Initial platform altitude in m | 360000 |
| `mission.payload` | Payload in kg | 320 |
| `mission.array` | Panel area in m² | 2 |
| `mission.burn` | First ignition in seconds after deployment | 40 |
| `mission.delay` | Coast in seconds after separation | 120 |
| `mission.pitch` | Angle in degrees outward from the local orbital tangent | 0 |
| `mission.sample` | Output interval rounded to seconds | 10 |
| `mission.stage1.dry`, `mission.stage2.dry` | Structure mass in kg | 45, 28 |
| `mission.stage1.fuel`, `mission.stage2.fuel` | Propellant mass in kg | 14, 9 |
| `mission.stage1.thrust`, `mission.stage2.thrust` | Vacuum thrust in N | 750, 300 |
| `mission.stage1.exhaust`, `mission.stage2.exhaust` | Effective exhaust velocity in m/s | 2800, 3100 |

## Model and limits

- The existing planetary seed functions generate a star, three planets, a moon and a minor body. The home planet uses the WGS84 equatorial radius and the shared Earth mass. The star's luminosity, radius and temperature come from approximate mass and fractional main-sequence age relations. These are fictional coplanar systems. Stellar evolution during flight is negligible here.
- Pairwise Newtonian gravity advances the six massive bodies in barycentric coordinates using velocity Verlet. CSV position and velocity are relative to the home planet in inertial axes. Differential accelerations include the star, moon and neighbouring planets. `system_energy_drift` measures relative energy change in the six massive bodies only.
- The surveyor is a test particle. It starts in a circular equatorial orbit. Two finite burns consume propellant at thrust divided by exhaust speed. The time integrator splits at ignition and exhaustion and returns to one-second ticks. Pointing is ideal. Stage separation has no kick, and discarded structures and exhaust are recorded as mass leaving the craft.
- Geometric eclipses interrupt the solar array. The battery powers a 220 W instrument bus. A single thermal reservoir absorbs sunlight and a fraction of aerodynamic losses, then radiates as a grey body. The co-rotating two-layer exponential atmosphere is an approximate drag model. Flight stops on surface contact.
- The experiment is separate from the beach simulation. Sharing the seed and geodesy does not synchronize the orbital state to shoreline tides or weather. There is no ascent, flight UI, landing control, orbital checkpoint, colony, evolving galaxy or relativistic travel model in this path.

## Verification

`tests/orbit.cpp` checks momentum, angular momentum and energy drift, eclipses, orbit closure, stage mass, ideal thrust increment, power loss, parameter validation and exact telemetry replay on one build. It also compares common samples at two output cadences. The test writes a temporary CSV in its working directory.

```sh
mkdir -p build
c++ -std=c++20 -O2 -Isrc tests/orbit.cpp src/physics/engine/orbit.cpp \
    src/physics/engine/planet.cpp src/sim/mission.cpp src/core/params.cpp -o build/test-orbit
(cd build && ./test-orbit)
```
