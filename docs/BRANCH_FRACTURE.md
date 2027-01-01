# When a shoot breaks

A failed stem or branch and all its attached descendants become one rigid body.
The stump keeps its existing node numbers. Harvested and previously shed organs
remain independent, so a second cut cannot duplicate their mass.

## Loads and failure

Wind drag acts on the projected areas of foliage and wood. A reverse pass adds
the area and mass moments of each subtree at each attachment. The motion
solver advances damped angular springs using the carried rotational inertia.
Species, wood fraction and tissue geometry determine stiffness. A bending
reaction in N m is compared with the rupture moment

```
r  = sqrt(radiusBase * radiusTip)
Z  = pi * r^3 / 4
M0 = strength * (0.22 + 0.78 * woodFrac) * Z
Mc = M0 * (0.25 + 0.75 * health) * (1 - 0.45 * (1 - turgor) * (1 - woodFrac))
```

The effective radius accounts for taper. The strength parameters in the
tissue model are nominal game material values. The solver stops the joint
at failure and releases disjoint subtrees in parent-first order. A gust has
to load a joint sufficiently to break it. There is no minimum wind speed.

For a point contact, call
`FoliageSystem::strikeBranch(plant, node, worldPoint, impulseNs, durationS)`.
Supply the **delivered** world-space impulse in N s and contact duration in
seconds. The caller owns impactor momentum and its energy budget. The method
follows the load path from the selected organ toward the root, combining
bending and axial stress with torsional and transverse shear on the circular
section. It returns true if the most heavily loaded support fails. A lighter
strike excites that joint's bending mode. Invalid contacts return false.

## State and motion

* Each `ShedBranch` records the source plant and root, the source node IDs
  and their local poses, dry biomass, retained water and soluble carbon.
  Its wet mass equals dry biomass plus water. Stored carbon equals soluble
  carbon plus 45 percent of dry biomass. The living plant loses exactly those
  stores and reports the transfer in its shed-water and shed-carbon totals.
* Released tissue stops transporting sap, growing and photosynthesizing.
  The source nodes keep their last world transforms. The moving render
  snapshot applies one rigid transform to those poses. Negative scale
  marks rigid geometry. For wood, the first size component stores the
  detached root ID plus one to distinguish adjacent cut surfaces.
* Tapered circular sections, blade plates and storage organs contribute
  their individual centres and full inertia tensors. The parallel-axis
  theorem gives the combined inertia at the centre of mass. Linear and
  angular momentum at release include parent motion, joint velocities
  and any delivered point impulse. `origin`, `impulse` and `angularImpulse`
  retain those initial values while the body moves.
* Use `stepPlants` and `stepDetached` or the combined `step`. The standalone
  `stepPlant` physiology helper has no scene owner and only accounts for
  the tissue leaving the source plant. The full system keeps the bodies.
  When stepping motion separately call `updateDetachedTransforms` to refresh
  the snapshot. Use each branch's `extent` around its current centre for
  visibility bounds.

The existing fixed-rate contact island receives the measured inertia tensor
and support spheres along woody segments and at fruit centres. Endpoint
contacts with terrain and rock apply torque about the branch centre. The
sleep test checks whether the support patches can balance gravity and wind,
including after erosion. A submillimetre contact tolerance keeps several
supports engaged on level sand.

This is a rigid approximation of a fallen limb. Flexible blades have no
ground collider. Obstacle contacts sample the wood at discrete points, so a
small obstacle can fit between samples. Water displacement, interactions
with the walker and other loose bodies use the equivalent-volume sphere.
Detached branches do not currently fragment again or resume growth.

## Replay and checks

The botanical archive retains the FOL1 layout when there are no detached
branches. FOL2 adds branch motion, material totals, ordered piece masses
and the fractional motion clock. The reader derives support samples and
inertia from the frozen source poses and rejects duplicate, invalid,
disconnected or unowned pieces and inconsistent mass. The checkpoint
continues to store harvested items, other debris and wildlife separately.

Run the CPU test from the repository root.

```sh
c++ -std=c++20 -O2 -Isrc tests/branch_fracture.cpp \
  src/physics/engine/{foliage,ecology,shorebird,scene_motion,rigid_dem}.cpp \
  -o /tmp/tideline-branch-fracture
/tmp/tideline-branch-fracture
```

It checks weak and axial contacts, rupture, inherited momentum, mass and
carbon balance, a previously harvested palm, rigid leaf poses, rock impact,
erosion beneath one end, sleep and restart during both flight and contact.
A seeded pine test keeps the tree intact through calm and 6 m/s wind and
checks deterministic fracture order during a 44 m/s storm.

## Testing a cut from the player camera

Aim at a branch within 2.35 m and press **L**. Solid ground, rock or a
trunk in front of the target blocks the stroke. The tool uses a 0.9 kg
head at up to 10 m/s. The effective mass at contact incorporates both
the limb's translation and the moment about its center. The applied
impulse can flex a stiff joint or release the subtree. **H** retains
the separate trunk notch and felling action. Detached timber cannot
also be collected from the original trunk.

`tests/branch_scene.cpp` exercises the actual tool, physical release,
rendering and save path in `python3 tests/run_water_contact.py`.
After linking, `build/branch_scene gpu build/limb` also captures a
before/after pair across one second. The scene is selected from the
seeded plant rig, so the test can follow changes to procedural geometry.
