# Articulated grip

`src/physics/engine/grip.h` drives one or two hands around the **same
detached organ** used by the inventory, eating and loose-body solver.
It stores no pointer to the part. Growing the inventory vector does not
invalidate the hand rig.

## Integration

Keep a `tl::phys::Grip` alongside the walk controller. Compute the desired
carried centre with the usual reach and rock tests. A two-handed grip
benefits from a centred target. For a seed head, leave room below the
target for the hand gripping the lower stalk.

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

### Drawing the pose

`rig.pose.count` is zero when the hands are hidden. The right hand is first.
Each `GripHand` provides world-space elbow, cuff, wrist and palm locations.
Use the elbow and cuff radii for a tapered sleeve and end its hem at the
cuff. The exposed wrist joins the palm. `normal` points into the object,
`across` toward the index finger and `forward` along the fingers. The palm
can span the four knuckles and the wrist with a rounded thickness of about
30 mm. Connect the thumb base to the thumb side of the palm.

Each finger has four joint centres and four pad radii in metres. Draw
three tapered links with rounded joints. The thumb uses a metacarpal
and two phalanges. The other four digits have three phalanges each.
Thumb, index, middle, ring and little finger appear in that order.
`touching`, `contact`, `contactNormal` and `normalN` expose the active contact
and estimated normal load for each digit.

## Mechanics and limits

* The item is approximated by a capsule. Its radius follows the organ
  mesh and shrinks with consumed volume. Fingers grasp a seed head or
  flower by its thin stem. Opposed palms cradle the coconut cluster.
* A closed pose is solved in each digit's flexion plane. Links stop at
  tangents to the object expanded by their pad radius. Distal joints
  continue to curl where possible. Easing the angles over 220 ms keeps
  every bone length fixed. A minimum-jerk lift follows, with a longer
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
```

The test sweeps all four organ types at two sizes, verifies pad clearance,
continuous closure and bone lengths, and checks inventory reallocation,
eating, stowing, aim changes, pauses and sector transitions. It compares
wet and dry carry at 20, 60, 120 and 240 Hz and checks excess-force work
against the outgoing kinetic energy of an overloaded grip.
