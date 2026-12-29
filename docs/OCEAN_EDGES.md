# Water at the edges of a surface chart

In `--surface` mode with the default beach initialization, the shore can
run in any direction. Both coastal solvers check the elevation of each
perimeter face against the tide plus the mean inflow offset. Submerged
faces exchange water with an exterior wave field. Exposed ground acts as
a free-slip wall. A prescribed river discharge takes priority on its
inlet. The original coastal strip and controlled test basins keep their
existing boundaries.

Each face has an inward normal. The solver samples the incident spectrum
at the face centre using the phase origin of the rendered ocean. It keeps
waves travelling into the chart, applies the same depth shoaling and
breaking cap as the ocean mesh, and excludes short bands used only in
surface shading. A component of height `η`, frequency `ω` and local wave
number `k` contributes depth-averaged speed `η ω / (k d)` along its
direction. The velocity calculation uses a minimum depth of 20 cm and
tapers the amplitude at the wetting front.

For subcritical flow let `u` be the inward normal velocity and
`c = sqrt(g h)`. The incoming characteristic `u + 2c` comes from the
exterior and the outgoing `u - 2c` from the adjacent interior cell.
Tangential momentum follows the donor water. In supercritical flow both
characteristics come from the upstream side. The ordinary finite-volume
flux then acts on that boundary state. Incoming ocean water carries zero
suspended sediment. Outgoing water exports the local concentration.

The CPU uses `CoastalParams::oceanEdges` and the GPU reads
`SwashUB.u[6].z`. The calculation is local to each face. It approximates
outgoing radiation, especially at oblique angles. It does not exchange
conserved state with a running neighbouring solver. Fully offshore charts
can instead use spectral waves directly.

Run `python3 tests/run_features.py ocean_edges` for the CPU checks.
These cover individual edges, a rotated oblique wave, still water,
trapped inland water, sediment exchange, inlet priority, supercritical
discharge, a moving tide and the decay of a free pulse. Pulse energy
includes numerical dissipation, so the residual is not a direct
measurement of a reflection coefficient.
