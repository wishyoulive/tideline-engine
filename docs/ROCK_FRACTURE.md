# Rock fracture

Aim at a boulder within 2.6 metres and press **M**. Grazing hits transfer less
energy. Survival mode wears the tool with each successful strike. Loose gravel
and detached chips can block a ray but cannot receive boulder strikes.

## Model

Each impact removes a shallow radial chip. Cohesion, proximity to a joint,
tool condition and impact angle determine its depth. The effective strain and
ejection efficiency are gameplay estimates. Each boulder stores up to 15 cuts
in its existing 512-byte record. Regions retain up to 256 strikes.

The mesh and the shoreline bed sample the same changed radial surface.
A rebuild replaces the shared acoustic and contact triangles, refreshes
shadows and updates the affected coastal bed while retaining the current
waves. Rebuilding the mesh synchronizes with the GPU, so a strike may pause
a frame.

The model integrates removed solid volume across the impact footprint,
excluding previously empty space. Opening connected cavities releases the
estimated mass of trapped air once, using 1.225 kg/m³. There is no gas plume
simulation. The radial mesh can expose the back wall of a cavity but cannot
represent an overhanging lip or a through tunnel.

Five coarse clasts share the removed mass. Their displayed positions are the
estimated landing points of ballistic trajectories. They are stationary
collision geometry. Saving records the strikes, so a load reconstructs the
chips against the restored terrain.

## Checking the model

The fracture case in `tests/run_features.py` checks impact energy, solid and
air mass, ray and contact geometry, loose-chip identification, bounded strike
storage, regional material updates, and deterministic replay.
