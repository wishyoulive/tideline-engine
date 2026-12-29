# Articulated grip

`src/physics/engine/grip.h` drives one or two hands around the **same
detached organ** used by the inventory, eating and loose-body solver.
It stores no pointer to the part. Growing the inventory vector does not
invalidate the hand rig.

## Try it in the game

In Sandbox, press **F** to enter walk mode. Survival starts on foot.
Press **E** near a ripe plant or find a fallen part. Approach it and wait
for the **G lift** prompt. Fast-moving items and items behind rocks are
out of reach. Switching to free flight releases the held item.

| Key | Action |
| --- | --- |
| **G** | Lift a nearby loose part or drop the held part. |
| **T** | Throw the held part in the direction of the camera. |
| **U** | Stow the held part or retrieve the last stowed part. |
| **X** | Eat a mouthful if the held part has an edible portion. |

Use **F1** and toggle **Hands while carrying**, or enter
`set render.hands 0` in the **~** console. Enter `set render.hands 1`
to restore the mesh. Hiding hands leaves grip loads, slip and item
controls active. Turning off foliage also hides the hands.

## Integration

`Renderer::carry` in `src/render/carry.cpp` computes the target from
the camera basis, field of view and item type. It checks terrain and
rocks at both the target and the moving centre. A two-handed grip uses
a centred target. A seed head needs room below the target for the hand
gripping the lower stalk.

```cpp
if (held) {
    tl::phys::GripInput input{target,eye,forward,right,up,walkerVelocity,
                              gravity,player.wetness,player.fatigue,player.chill};
    if (!rig.advance(dt,*held,input)) held=nullptr;
} else {
    rig.clear();
}
```

Vectors are `rd::Vec3` in world metres. Supply the camera basis and the
player's physical velocity in m/s. Camera rotation does not contribute
a translational force. Call `rig.correct(*held, center)` after any further
collision correction to translate the pose and object together.

Use the existing player controls for release, throw, stow, retrieval and
eating. An overload can also release the same item. In that case the rig
returns false and supplies the departing velocity, so calling the manual
release helper again would overwrite the slip momentum.

## Drawing the pose

`rig.pose.count` is zero when the grip is inactive. The right hand is first.
Each `GripHand` provides world-space elbow, cuff, wrist and palm locations.
`normal` points into the object, `across` toward the index finger and
`forward` along the fingers.

Each finger has four joint centres and four pad radii in metres.
The thumb uses a metacarpal
and two phalanges. The other four digits have three phalanges each.
Thumb, index, middle, ring and little finger appear in that order.
`touching`, `contact`, `contactNormal` and `normalN` expose the active contact
and estimated normal load for each digit.

`tl::GripMesh::build(pose, wetness)` in `src/render/grip_mesh.h` turns
these joints into indexed triangles. It sweeps rounded cross sections
along the forearm, rolled cuff, wrist, palm and fingers. The wrist
spreads its bend over several sections to keep the inner surface from
folding over. The thumb base blends into the palm, and each nail follows
its distal bone. A cleared pose empties both streams.

The renderer uploads the mesh in world space for the main view,
reflections and shadow depth pass. The 48-byte vertex contains position,
normal, local UV with wetness, and material ID with tone and contact
response. `shaders/grip.slang` shades skin, nails, sleeve and cuff.
Water darkens the fabric and smooths skin highlights. Pressure lightens
the pads, and fine texture fades as its spacing falls below a pixel.

## Mechanics and limits

* The item is approximated by a capsule. Its radius follows the organ
  mesh and shrinks with consumed volume. Fingers grasp a seed head or
  flower by its thin stem. Opposed palms cradle the coconut cluster.
* A closed pose is solved in each digit's flexion plane. Links stop at
  tangents to the object expanded by their pad radius. Distal joints
  continue to curl where possible. Easing the angles over 220 ms keeps
  every bone length fixed. The object rotates from its fallen orientation
  into the grasp while the hands stay aligned with the intended grip.
  A minimum-jerk lift follows, with a longer
  duration for distant objects.
* A critically damped spring gives carried mass a small inertial lag.
  The load combines gravity, filtered player acceleration and the wrist
  moment of an offset grip. Available normal force is limited by each
  finger's contact lever and joint torque. Surface friction falls with
  wetness. Fatigue and cold reduce strength. Brief overloads can recover
  before the object slides clear. The release speed is evaluated at the
  crossing within the frame.
* The dimensions and strength coefficients approximate an adult hand.
  The pose is a contact model for these organs. It does not resolve skin
  deformation, collisions between individual fingers and the scene, or a
  full shoulder and elbow inverse-kinematics chain. Ground and rock
  clearance remain the carried body's responsibility.

A save needs only the existing held-item record. A newly bound held item
resumes at static equilibrium. The pickup phase, spring deflection and
partial slip are transient. Teleports and sector changes reset velocity
history. A paused frame cannot release a held object.

## CPU checks

```sh
c++ -std=c++20 -O2 -Isrc tests/grip.cpp -o /tmp/tideline-grip
/tmp/tideline-grip
c++ -std=c++20 -O2 -Isrc tests/grip_mesh.cpp -o /tmp/tideline-grip-mesh
/tmp/tideline-grip-mesh
```

`tests/grip.cpp` sweeps all four organ types at two sizes, verifies pad clearance,
continuous closure and bone lengths, and checks inventory reallocation,
eating, stowing, aim changes, pauses and sector transitions. It compares
wet and dry carry at 20, 60, 120 and 240 Hz and checks excess-force work
against the outgoing kinetic energy of an overloaded grip.

`tests/grip_mesh.cpp` picks up inverted parts at three camera pitches.
It checks stem wrapping, nail placement on both hands, finite unit normals,
nonzero triangle area, outward winding, stable topology, dry and wet
attributes, and cleared buffers. Both checks run without Vulkan.

## Close inspection

A held fruit cluster uses a small cached mesh. Its plant seed, organ
index and dimensions set the same three centres used by the canopy.
Only the held mesh adds rounded stems, two whorls of sepals and a
ridged husk, or 86 overlapping scales per cone. A duplicate transform
slot on the GPU hides the coarse version without changing the live
plant or its saved state. Shadows, reflections and the main view all
use the same geometry. Dropping the cluster restores the normal mesh.

The fruit surface uses the inherited skin pattern, dissolved salt
fraction, age and moisture to change colour and roughness. Its film is
a fractional coverage estimate. Rain, immersion and evaporation affect
it separately from stored pulp water. It does not remove water from
the sea. Carrying an item to a new region retains its seed and wetness.
Version 13 saves add these quantities. Older saves recover the seed from
the parent when available and start with a dry film.

Run `python3 tests/run_features.py canopy_mesh player grip grip_mesh` to
check geometry, picking, independent moisture and grip limits. After
a Linux build, `python3 tests/run_water_contact.py` also exercises
hide, stow, retrieve, reload and release with both water solvers.
