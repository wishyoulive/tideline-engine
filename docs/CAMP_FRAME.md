# Timber frame mechanics

Press **J** on clear ground. In Survival you need 12 kg of timber.
Digging under the feet with **Q** can topple the frame. Refill the holes
with **B**, face the damaged shelter and use **V** to replace broken timber
and reset the stakes. Detached fabric stays on the ground. A torn roof
may still let rain through after the frame is upright again.

Checkpoint version 16 records both the moving rim and the cloth. Older
shelters retain the 3 kg of timber spent when they were built.

A `tl::phys::CampFrame` models the eight poles supporting a lean-to.
The [fabric](FABRIC.md) supplies the weight of the sheet and retained
water. Both systems run at 120 Hz. Each frame step checks the forces on
each post, the capacity of the sand around it and the bending loads in
the roof members. Losing a single support redistributes load to the
remaining three. Losing another support, losing a roof member or
exceeding 12 cm of elastic sway releases the frame into a folding motion.

## Timber and geometry

The inventory is dry timber mass. At 520 kg/m³, the nominal 12 kg assembly
has post radii of 22.27 mm at the base. The 3 kg legacy assembly has radii
of 11.12 mm. Both use a tip radius of 95% of the base radius. The radius
solver totals the volumes of all eight tapered sections, using
`π L (r₀² + r₀ r₁ + r₁²) / 3` per member. All poses preserve cut lengths.

The four posts occupy the corners of a 2.08 × 1.84 m rectangle. They start
0.25 m below the camp base. The lacing lies on `y = 1.812 − 0.51 z` in camp
coordinates. The beams sit one mean radius below it. This preserves the
original fabric grid when the timber mass changes.

| `pose()` index | Member |
| --- | --- |
| 0, 1 | Low and high posts at negative X |
| 2 | Rafter joining posts 0 and 1 |
| 3, 4 | Low and high posts at positive X |
| 5 | Rafter joining posts 3 and 4 |
| 6, 7 | High and low cross rails with 10 cm end overhangs |

## Loads and support

Pass world elevations in `Loads::bedY` and local soil saturation in
`soilWet`. Sample the four locations given by `base + CampFrame::foot(i)`
in post order 0, 1, 3, 4. Pass the horizontal and vertical air velocity in
m/s and water-equivalent rain and snow rates in kg/m²/s. `sheetKg` already
includes retained rain. `coverage` scales pressure and intercepted
precipitation if the caller has a connected-area estimate for torn fabric.

- Pressure on the sheet resolves relative wind into normal and tangential
  components with the same drag coefficients as the cloth solver. Each
  pole adds drag based on its projected area.
- Snow accumulates over the horizontal projection. A positive air
  temperature and warm rain supply melt energy at 334 kJ per kg. The
  report separately records snowfall, melt and shedding. Snow above
  250 kg/m² and snow released by collapse leave the frame budget.
- Each support takes a signed vertical reaction. The sum balances the
  vertical load, and the two first moments balance overturning. A negative
  reaction demands resistance to pullout. The shaft and toe resistances
  are separate, following the decomposition in
  [FHWA Soils and Foundations, volume II, section 9.4](https://www.fhwa.dot.gov/engineering/geotech/pubs/nhi06089.pdf#page=132).
  Only compression engages the toe. If effective soil unit weight is γ,
  embedded length is D and radius is r, the assumed lateral limit is
  `3.2 γ r D²`, pullout limit is `0.38 π γ r D²` and toe capacity is
  `22 π r² γ D`. Saturation reduces effective soil weight.
- Slender post compression uses the lesser of crushing resistance and
  [Euler's pinned column load](https://ocw.mit.edu/courses/2-002-mechanics-and-materials-ii-spring-2004/9aebe9fc6669d928aa716a5033cc9c9f_lab_1_s04.pdf#page=5)
  `π² EI / L²`. The utilization adds bending moment divided by section
  capacity. A simply supported roof member takes a uniform share of the
  sheet load and its own weight and drag. Each member and footing accumulates
  irreversible damage proportional to squared excess above its limit.

The dry material assumptions are 12 GPa elastic modulus, 32 MPa crushing
strength and 64 MPa bending strength. A damp pole softens and loses strength.
The [USDA Wood Handbook, chapter 5](https://research.fs.usda.gov/treesearch/62244)
describes variation with moisture, species and grain. The in-game constants,
soil coefficients and failure times are gameplay assumptions. They cannot
establish a safe real-world load.

## Motion, saving and repair

Intact motion uses one shared lateral displacement. Each post contributes
`3 EI / L³` to its stiffness. For fixed coefficients, the implicit midpoint
step balances work, kinetic energy, elastic energy and damping. A failure
releases the unsupported poles into a single folding mode. The roof
descends, slides and pitches down to meet the highest of the four sampled
beds. Rod mass contributes one third to the effective kinetic mass and
one half to the falling weight. The step updates speed from gravitational
work, wind work and hinge dissipation. Any remaining kinetic energy is
lost at bed contact. The report exposes that impact once.

`anchor(u,v)` returns the current local lacing point. Apply
`newFrame.deform(oldFrame.undeform(point))` to move the connected sheet
without stretching it in a frame change. The four edges remain a rigid
rectangle. `snapshot()` saves 26 numbers including timber mass, sub-tick
time, snow, moisture, motion and irreversible damage. Restoring rejects
invalid combinations without changing the current frame. The tool code
charges `repairKg()` for replacement material before `repair()` resets
the structure. Repair preserves moisture. Missing ground must be restored
separately.

This is a reduced model. The frame does not fracture into independent
debris, simulate loose lashings or resolve a spatial snow drift. The
pressure estimate uses the mean sheet plane and receives no individual
thread impulses. The final contact plane is sampled at failure and
assumes inelastic contact. Lost snow, discarded timber and impact heat
are reported or removed at the system boundary.

## Checking changes

Run `python3 tests/run_features.py --jobs 1 camp_frame` on Linux. The
suite checks timber volume, force and moment balance, wind loading,
snow and melt accounting, loss of support, buckling, repair, invalid
archives, restart during collapse and replay at 24 through 240 Hz.
It also advances the real sheet on both frame sizes in 4.5 and 8 m/s
wind and checks for unintended tearing.
