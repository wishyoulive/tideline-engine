# Tideline Universal Physics Architecture

Goal: one physics universe. Every object/field is a state record referencing material/composition IDs;
all behaviour is derived from shared physical laws and properties, never per-object/per-scene scripts.
Adding sand, water, wood, a tool, a tree, a creature, a planet or a rocket = adding material/composition
data + entity records; the solver derives forces, light, acoustics, chemistry and breakage.

## Honest scope / layers of reality
We implement physics as a hierarchy of **effective theories**, each layer derived from the layer below
where practical and using measured/CODATA constants. No classical engine can compute all of QCD/QFT/quantum
gravity at planetary scale; instead the universal core owns the interfaces and derives effective parameters
from atomic/nuclear data so all higher layers agree.

1. **Quantum / atomic layer (effective)**
   - CODATA constants (hbar, c, e, kB, G, eps0, mu0, NA, alpha, me, mp, u...).
   - Element/isotope table: Z, molar mass, ionization energy, polarizability, electronegativity, vdW/covalent
     radii, nuclear binding per nucleon, decay mode/rate.
   - Effective derivation: London dispersion C6 = (3/4) I alpha^2, LJ epsilon/sigma, Hamaker constant,
     surface tension/cohesive energy, ionic charge, electronic polarizability. Quantum occupation/Pauli
     excluded volume enters via vdW radii and equations of state, not a many-body wavefunction.
   - Strong/weak forces appear inside nuclei as binding mass defect and radioactive decay/weak transitions;
     nuclear reactions use isotope tables. No claim of simulating quarks/gluons numerically.

2. **Molecular / condensed layer**
   - Pairwise van der Waals/LJ (cohesion & adhesion), Coulomb, screened Debye-Huckel electrolyte,
     induced-dipole polarization, capillary/surface tension, hydrogen-bond/water cohesion, friction/contact,
     adhesion energy from Hamaker + liquid bridge/salinity, thermal equipartition/heat capacity/phase change
     (melting/boiling/evaporation/sublimation) derived from atomic data and material tables.

3. **Continuum / fluid layer**
   - Conservation of mass, momentum, energy, species. Navier-Stokes/swash/foam/bubble populations,
     porous media (Darcy), thermodynamics, salinity/chemistry, sediment transport, Exner morphodynamics,
     acoustics (same state -> pressure waves). Wind is part of the same fluid/energy system (momentum
     transfer to water/sand/foliage/objects), not a separate cosmetic parameter.

4. **Granular / rigid / soft / living layer**
   - Contact with complementarity/force comparison; granular excavation; fracture/breakage derived from
     material strength/toughness/porosity/cementation; soft/viscoelastic/vegetation mechanics; muscle/biology
     later, all interacting through the same force accumulator.

5. **Celestial layer**
   - Same Newtonian gravity kernel on all masses; Sun/Moon/planets are entities. Solar gravity acts on every
     node (ocean, sand grains, player, rockets) though local forces dominate by many orders of magnitude.
     Tides come from differential gravity. Escape/orbits use the same integrator. GR corrections are a
     documented optional effective term, not a separate gameplay mode.

## Universal data model (first core: src/physics/universal.{h,cpp})
- SI units everywhere; constants from CODATA; deterministic double-precision reference kernels.
- ElementRec table -> SubstanceSpec (composition fractions) -> derived properties:
  molar mass, number density, polarizability, ionization/HOMO proxy, C6 dispersion, LJ epsilon/sigma,
  Hamaker constant, surface energy, cohesive/adhesive strength, density/porosity/phase.
- Entity: id, material/composition, position, velocity, mass/volume/charge/temperature, shape radius.
- Force kernels: gravity pair, Coulomb/screened, LJ/vdW, capillary, drag/buoyancy, normal/contact,
  thermal radiation/pressure hooks, nuclear binding/decay layer.
- ForceAccumulator records each term separately; `dominant()` performs mandatory force comparison so
  gameplay logic never invents forces/collisions without checking which physics dominates.
- Every future gameplay system must go through this accumulator; no special-case "chop" or "dig" force.

## Required integration milestones (after foundation)
1. Make canonical solver state (water/bed/foam/bubbles/shore/material) an instance of universal fields;
   remove legacy/parallel copies and proxy paths (audio included).
2. Feed material-derived parameters into swash/foam/rock/terrain/audio/optics.
3. Float32/GPU parity kernels for each force layer + deterministic tests (same constants, same derivations).
4. Wire render lighting/acoustics to the same species/bubble/material state; replace optical fudge factors
   with spectral Mie/radiative-transfer approximations driven by the population state.
5. Streaming/detail-signal bounds for planet-scale procedural terrain/atmosphere; all regions reference the
   same physics kernels at different resolutions (no LOD rules, only resolution/detail signals).

## What "quantum to macro" honestly means here
- Quantum/atomic: effective electronic/nuclear properties from element/isotope tables, statistical occupation,
  uncertainty/Brownian/kB T effects represented where measurable.
- No full QFT/QCD/quantum-gravity simulation; no engine on Earth can do that in real time. The architecture
  keeps those layers replaceable behind the same material/state interfaces so improved models can drop in.


## v0 implementation landed (this pass)
- `src/physics/elements_118.inc`: effective reference data for Z=1..118 (symbol/name/atomic mass/
  ionization/polarizability/vdW radius/electronegativity/dominant mass number/no-stable-isotope flag;
  measured references where available, periodic-trend/estimated for superheavy; generator in
  `tools/physics/gen_elements.py`).
- `src/physics/universal.{h,cpp}`: CODATA constants, element lookup, substance derivation
  (molar mass, London C6, LJ sigma/epsilon, Hamaker, surface energy, cohesive strength, screening),
  semi-empirical nuclear binding (liquid-drop strong-force layer), weak-decay hook, gravity/Coulomb/
  dispersion/capillary/Hertz-contact kernels, force accumulator with per-term tracking and
  mandatory dominant-force comparison. O(N^2) double reference implementation; GPU/spatial kernels later.
- `tools/physics/physics_core_test.cpp`: 20 checks pass (all 118 elements contiguous, sand/water
  Hamaker/gamma, grain mass/gravity, Sun/Earth gravity, vdW > gravity by 1e12 at 1 nm, Coulomb,
  Fe/U semi-empirical binding, weak hook, kB T, Stefan-Boltzmann).
- Not yet wired into renderer/swash/audio; next is canonical state + GPU float parity + replacing
  per-pillar approximations, then full 4-force/spatial-field kernels.
