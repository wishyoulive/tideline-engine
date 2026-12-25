# Physics Engine Overhaul (replacement architecture)

## Backup
- Git tag `backup-physics-pre-overhaul` + branch `legacy-physics-pass3` point at the pre-overhaul tree.
- `backup/physics_pre_overhaul_pass3.tar.gz` snapshots src/sim, src/physics, swash/shore/foam/surface
  shaders and physics docs.

## Hard ownership boundary
The physics engine (`src/physics/engine/`) owns simulation state and stepping. It does **not** include
renderer, terrain/geo, audio, platform or UI headers. Consumers (renderer, audio, gameplay, save) only
read immutable snapshots/events and submit intents (forces/impulses/spawns/material edits). Geo queries
(terrain distribution, biomes) are separate data supplied as field/material inputs, not physics logic.

## New engine core (first migration slice)
- `PhysicsEngine`: fixed-timestep real-time loop (accumulator, max substeps, interpolation alpha,
  deterministic tick), canonical body registry, material registry (derived via universal element core),
  environment (wind/fluid medium, external gravitational sources incl Sun/Moon/Earth, uniform fields),
  spatial-hash short-range broadphase + direct gravity, per-body force accumulator with mandatory
  dominant-force comparison, semi-implicit integration, snapshots for external readers, scalar fields.
- `spawnSphere(materialId, x,y,z, radius)`: adding an object only needs its material/composition ID;
  mass/volume/density/charge/cohesion/adhesion/wind drag derive automatically from the material table.
- Bodies can be arbitrary composition IDs; materials derive from element fractions (all 118 elements).
- Physics constants/derivations come from `src/physics/universal.*` and `advanced.*`; old shader pillars
  remain in tree as legacy reference until migrated behind snapshots.

## Migration phases
1. Engine core + tests (**this pass**) — independent real-time CPU physics core, snapshot API.
2. Wire live app: physics owns state; renderer reads snapshots; port swash/shore/foam state and kernels
   into physics module (GPU backend with CPU parity), remove renderer-owned solver plumbing/proxies.
3. Add universal fields: continuous fluid+sediment+foam/bubble moments, thermo/chemistry/weather,
   radiative-transfer state for optics/audio derived from same fields.
4. Granular/rigid/soft/contact/fracture/digging/vegetation kernels on the same force accumulator;
   player/tools/objects/creatures only submit intents/entities.
5. Planet-scale procedural terrain/atmosphere as external fields/bounds consumed by physics; detail
   signals; relativistic/astrophysical regime hooks via advanced kernels (no fake FTL/time travel).
6. Performance: GPU spatial kernels/parity, multithreading, regression hashes, real-time budgets.

## First core slice landed (backup + engine core)
- Backup: tag backup-physics-pre-overhaul, branch legacy-physics-pass3,
  backup/physics_pre_overhaul_pass3.tar.gz.
- src/physics/engine/physics_engine.h/.cpp: independent real-time fixed-step engine core
  (no renderer/geo/audio includes):
  * PhysicsConfig (fixed dt/max substeps, ambient medium wind/density/viscosity, fluid/wind,
    buoyancy, gravity sources, force enable flags)
  * material registry with addMaterial (composition -> derived properties), spawnSphere derives
    mass/volume/temp from material ID (porosity-aware bulk density)
  * gravity sources (Sun/Earth/Moon default solar-system option) + mutual body gravity + external
    gravity acceleration; Coulomb/Debye, London dispersion/Hamaker, capillary liquid bridges,
    Hertz contact via universal kernels; wind/fluid drag (Stokes/nonlinear Re) & buoyancy
  * force accumulator per body with mandatory dominant-force comparison; deterministic
    fixed-step accumulator with clamping/interpolation alpha and stats; snapshot() read-only
    export for renderer/audio/gameplay; scalar 2D fields + conservative explicit diffusion kernel
  * engine_core_test.cpp: free-fall 1s -> y=-3.95m vy=-9.82m/s @120 ticks, grain cohesion
    dominates gravity, wind drag dominant/accelerates body, bit-identical determinism, field
    diffusion conserves total, 100 grains x12 substeps ~0.7ms CPU, snapshot export. 0 FAIL.
- Live engine integration NOT done yet: renderer/swash/foam/shore/audio still run on legacy pillars;
  next phase moves live solver state/pipelines behind PhysicsEngine ownership/snapshots.

## Fluid field layer landed
- src/physics/engine/fluid_grid.{h,cpp}: conserved 2D shallow-water field (h, qx, qy, bed, foam)
  owned by PhysicsEngine: explicit Rusanov finite-volume fluxes, CFL substepping, zero-flux wall
  boundary with hydrostatic pressure reaction (exact lake-at-rest), wind surface stress,
  semi-implicit Manning friction, bilinear state sampling, volume diagnostics.
- PhysicsEngine coupling: fluids_ grids stepped in every substep before forces; bodies inside a
  fluid grid use local water surface/velocity for submerged drag + buoyancy (air outside);
  addFluidGrid/fluidGrid accessors; snapshots/fields remain read-only consumer API.
- fluid_grid_test.cpp: lake-at-rest exact (maxq/maxdh=0), dam-break volume drift -3.9e-10 &
  spread & boundedness, wind momentum input, floating cork buoyancy > weight & rises. 0 FAIL.

## Foam / bubble population physics landed (engine-owned fluid state)
- FluidGrid2D now stores physical foam/bubble population per cell: Ft (thick whitecap air),
  Fr (floating raft air), Gb (submerged bubble-column air), Nb/Ns (bubble number densities),
  foamAge; SI units, + injectFoam, foamAirVolumeM3/Surface/Submerged, mean bubble radii,
  stepFoam().
- stepFoam: conservative upwind advection with fluid velocity (closed domain drift 0 in test),
  breaking-wave air entrainment from Froude number, buoyant bubble rise Gb->Ft, Epstein-Plesset
  dissolution, thick->raft bursting, raft decay, caps; sources toggle for tests/calm.
- foam_population_test.cpp: breaking entrainment produces bounded foam (a_s ~0.4mm, a_b ~0.1mm),
  foam decays after sources off, bubbles rise Gb->Ft, conservative advection drift 0. 0 FAIL.
- Renderer/audio not yet reading new foam state; live W3 foam remains legacy until integration.

## Particle / granular physics layer landed
- Fixed contact-force sign in universal kernel (repulsion now pushes bodies apart), added Coulomb
  tangential friction at contact points with rotational torque coupling + rolling resistance.
- Entity rotation: quaternion orientation, angular velocity, inertia (sphere 2/5 m r^2 or override),
  friction/restitution/rolling material values propagated from SubstanceSpec on spawnSphere;
  applyImpulseAtPoint() adds linear + torque impulse; engine integrates angular dynamics with
  quaternion normalization and ambient angular damping; BodySnapshot exports orientation/omega/torque.
- Fluctuation-dissipation Brownian motion: deterministic splitmix64 RNG seeded from config; thin
  bodies get Gaussian thermal force variance 2*gamma*kB*T/dt with Stokes gamma=6*pi*mu*r.
- Charged-particle relativistic dynamics: Boris-style push (half E, exact Rodrigues rotation in B
  with gamma correction, half E) preserving speed in B, ExB drift verified; two-body decay
  momentum from Kallen function (E1+E2=M c^2), beta-from-momentum helper.
- Tests: granular_particle_test (contact repulsion sign, friction reduces slip and induces spin +
  torque, offset impulse rotation + |q|=1, seeded Brownian determinism/seed changes) 0 FAIL;
  particle_physics_test (B energy, E accel, ExB drift, decay kinematics) 0 FAIL; all prior tests 0 FAIL.

## Optics / light dual-nature layer landed (engine-owned)
- src/physics/engine/optics.{h,cpp}: wave + particle optics, spectral media, radiative transfer.
- Particle nature: photon energy/momentum/flux, radiation pressure (absorb/mirror), photoelectric
  threshold KE, Compton scattering wavelength shift/recoil/electron KE, pair-production threshold.
- Wave optics: Sellmeier dispersion (water/quartz/air + generic Lorentz-Lorenz from material),
  Fresnel s/p reflectance, Snell/TIR, Brewster/critical angle, thin-film Airy interference,
  double-slit interference+envelope, Rayleigh cross-section (lambda^-4), full Mie series
  (Bohren-Huffman, small-x Rayleigh limit and large-x extinction ~2 validated; complex index
  absorption), geometric-optics fallback for x>140.
- Spectral media: pure-water absorption spectrum (400-700 nm), molecular scattering, clarity/
  chlorophyll/sediment medium model; bubble population optics derived from fluid-grid Gb/Nb state
  (number density, mean radius, Mie sigma_ext/sigma_sca, g) + applyBubbleLayer.
- Radiative transfer: two-stream Kubelka-Munk slab with multiple scattering, absorption and
  background reflectance; Beer-Lambert limit, conservative R+T=1, R+T+A=1 verified.
- optics_test.cpp: 36 checks 0 FAIL (all wave/particle/media/RT values above).
- Not yet wired into renderer; renderer optics remain legacy until integration.

## Thermodynamics + chemistry + phase-change layer landed
- src/physics/engine/thermo_chem.{h,cpp}: ChemistryRegistry with arbitrary species composition,
  molar mass, formation enthalpy, cp, molar volume; balanced reactions (elemental/mass validation),
  derived or explicit reaction enthalpy, Arrhenius kinetics; ThermoMaterial derived from substance
  (Dulong-Petit solid cp, measured water/ice/quartz/air overrides, conductivity, emissivity,
  melting/boiling points, latent fusion/vaporization, column thickness).
- ThermoChemGrid2D: conserved enthalpy per area + mass; piecewise enthalpy->temperature with
  latent-heat phase pinning (solid/liquid/vapor fractions), explicit 2D conduction substepped
  for stability with insulated conservation, radiative exchange (solar absorptivity + Stefan-
  Boltzmann to ambient), upwind fluid advection of energy and species, per-cell Arrhenius reaction
  networks with mass conservation and heat release/absorption (-dH -> thermal).
- PhysicsEngine owns thermo grids (addThermoGrid/thermoGrid), steps them after fluid substeps with
  engine chemistry registry, fluid advection coupling, config sunIrradianceWm2/ambientTempK.
- thermo_chem_test.cpp: water cp/Lf/Lv, latent heat melt/boil pinning, conduction energy drift 0,
  radiative cooling/solar warming, Arrhenius temperature ratio match, exothermic heat release,
  H2+0.5O2->H2O mass/element balance + derived -285.8 kJ/mol, species advection conservation
  3.6e-16. 0 FAIL.

## Solid mechanics / fracture / granular bed layer landed
- src/physics/engine/mechanics.{h,cpp}:
  * material mechanical properties from composition: Young's modulus (quartz 70 GPa, rock/wood/
    steel overrides, otherwise derived from cohesive strength x solid fraction²), tensile strength,
    fracture strain.
  * SoftBody: nodes + Hookean bonds with axial stiffness k=E*A/L, dashpot damping, break strain
    from material; createRod/createPlate builders; computeForces/step; fracture events + released
    elastic energy; mass/kinetic/momentum diagnostics.
  * GranularBed2D: bed thickness field, bulk density from porosity, mass; excavation with tool
    stress vs material cohesion (tool fails if stress < cohesion), circular removal conserving
    excavated mass; conservative sandpile avalanche relaxation to angle of repose (4-neighbour
    excess transfer), final slope diagnostic.
- PhysicsEngine::fractureBody(id, fragments, burstSpeed): deterministic zero-mean Fibonacci-sphere
  fragment burst conserving mass, volume and total momentum; records FractureEvent list exposed via
  fractureEvents(); fragments are ordinary material entities integrated by the same engine.
- mechanics_test.cpp: hooke law exact, bond fracture at strain threshold, plate creation,
  excavation mass conservation & tool failure, avalanche restitution to tan(repose) with zero mass
  drift, body fracture mass/momentum conservation. 0 FAIL.

## Atmospheric + cloud microphysics layer landed
- src/physics/engine/atmosphere.{h,cpp}: moist-air thermodynamics (Buck saturation vapor
  pressure over water/ice, saturation mixing ratio, RH, dew point inversion, dry/moist adiabatic
  lapse rates, hydrostatic scale height/pressure, LCL, virtual temperature/buoyancy/Brunt-Vaisala).
- ColumnState microphysics: saturation adjustment condensing/evaporating cloud water with moist
  psychrometric denominator + latent heating/cooling (conserves qv+qc); Kessler autoconversion
  qc->qr above threshold + rain fallout to surface precipitation accumulator (water conserved).
- Cloud optics coupling: droplet number/mass -> effective radius, LWP, geometric-optics optical
  depth 3*LWP/(2 rho_w reff), liquid-volume-fraction absorption, conservative scattering medium;
  two-stream slab verifies thin R~0.72/T~0.28, thick R~0.92/T~0.08.
- AtmosphereGrid2D: 2D layer with conservative upwind wind advection of vapor/cloud/rain/ice,
  per-column saturation adjustment and Kessler rainout, surface precipitation bookkeeping.
- PhysicsEngine owns atmosphere grids (addAtmosphereGrid/atmosphereGrid), steps in substeps with
  config windVelocity; config enableAtmosphere.
- atmosphere_test.cpp: thermodynamics values, dewpoint, lapse rates, hydrostatic pressure, LCL,
  condensation/evaporation conservation+latent heat, Kessler conservation/rain, cloud optics
  thickness contrast, 2D grid advection+microphysics water drift 2.5e-3 with rain. 0 FAIL.

## Atomic/electronic structure + ab-initio quantum chemistry slice landed
- src/physics/engine/quantum_chem.{h,cpp}:
  * hydrogenic radial wavefunctions R_nl for arbitrary n,l (generalized Laguerre), radial
    probability, normalization/mean/most-probable radius (1s max=1 bohr, <r>=1.5; 2p max=4),
    orbital energies -Z²/(2n²) Hartree.
  * normalized primitive Gaussian s integrals (Boys F0, overlap, kinetic, nuclear attraction,
    two-electron ERIs); STO-3G H contraction normalized; H2/H2+ basis set builder; electron
    density from density matrix.
  * restricted closed-shell Hartree-Fock SCF (Löwdin orthogonalization 2x2, Fock J/K from ERI,
    density mixing): H2 SCF converged Etot=-1.1167 Hartree at R=1.4 bohr, HOMO=-0.578/LUMO=0.670;
    equilibrium scan R=1.350 bohr (0.714 A), binding 0.1843 Hartree=5.02 eV vs two isolated
    STO-3G H atoms (H2+ one-electron total -0.583 Hartree at R=2).
  * Honest limits: minimal STO-3G basis, H2/H2+ closed-shell RHF only; RHF static-correlation
    dissociation error documented (far-R RHF rises; binding compared to isolated atoms); not
    QCD/QFT or general many-electron relativistic quantum chemistry.
- quantum_chem_test.cpp: 0 FAIL (orbitals, normalization, Boys, STO-3G normalization, H2 SCF,
  HOMO/LUMO, electron density, equilibrium bond length/binding, H2+ energy).

## Electromagnetism + coherent optics / laser layer landed
- src/physics/engine/electromagnetism.{h,cpp} (engine-owned; no audio/renderer deps):
  * full EM spectrum region classification (radio/microwave/THz/IR/visible/UV/X-ray/gamma).
  * broadband material dispersion: complex permittivity from Lorentz oscillators + Drude plasma,
    complex refractive index, speed in medium, absorption coefficient from extinction k, skin
    depth, metal reflectivity below/above plasma frequency (verified Cu skin depth 2.06 um @1GHz).
  * 2D TEz Maxwell FDTD Yee grid with per-cell eps/mu/sigma, PEC boundaries, Gaussian pulse,
    Poynting/energy diagnostics; verified pulse arrival vacuum 51 steps vs dielectric eps=4 101
    steps (speed ratio 0.505) and bounded energy.
  * coherent/laser physics: Einstein A/B relation A/B=hbar*w^3/(pi^2 c^3) with g1 B12=g2 B21;
    Fabry-Perot cavity photon lifetime + threshold gain (mirror+internal loss); threshold pump
    density; two-level rate equations with pump/spontaneous/stimulated emission + photon loss
    (verified population conservation and stimulated depletion of upper level); laser output
    intensity; Schawlow-Townes linewidth scaling; TEM00 Gaussian beam Rayleigh range, w(z),
    intensity profile (1/e^2), far-field divergence, peak waist intensity.
- PhysicsEngine owns FDTD grids (addEMGrid/emGrid), advancing Maxwell steps with CFL substeps each
  physics substep; engine has zero renderer/audio/platform includes.
- electromagnetism_test.cpp: 0 FAIL; all prior suites re-run 0 FAIL. exe rebuilt.

## Cellular biology / genetics / evolution layer landed
- src/physics/engine/biology.{h,cpp}: CellGenome (10 continuous genes: uptake, yield, motility,
  division mass, lifespan, tempOpt, tempTol, mutation rate, photosynthesis, half-saturation) with
  heterotroph/phototroph defaults; Cell (mass, energy, age, genome, lineage, generation, radius).
- Metabolism: Monod nutrient uptake, Q10+thermal-tolerance temperature response, oxygen limitation,
  maintenance energy burn -> detritus, yield conversion nutrient -> biomass + waste detritus;
  mass conserved across nutrient/biomass/detritus fields.
- Life cycle: growth, binary division with genome mutation (gene-scaled Gaussian), division cost
  to detritus, lifespan/toxin/starvation death returning biomass to detritus; chemotaxis up
  nutrient gradient + Motility/Brownian jitter.
- Ecosystem2D: diffusing nutrient/oxygen/toxin fields, detritus remineralisation, oxygen supply,
  nutrient decay->detritus, conservative upwind advection via FluidGrid2D; sampling/bilinear
  deposition; mass diagnostics.
- PhysicsEngine owns ecosystems (addEcosystem/ecosystem), steps with fluid advection in substeps.
- biology_test.cpp: cell radius/mass, temp/Monod curves, growth+division with mass conservation,
  mutation on/off, competitive selection (fast lineage dominates 3996 vs 4), starvation/toxin death
  mass conservation, field advection/diffusion conservation. 0 FAIL.
