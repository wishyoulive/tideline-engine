# Light near the ground

A dark boulder shelters part of the sky. Bright sand returns warm light to
nearby surfaces. The local lighting pass estimates both effects from visible
geometry in the current frame. It changes the diffuse illumination before
exposure and tone mapping.

## Controls

Use **Bounce** in F1 Graphics or `set render.indirect 1` in the console.

| Value | Method |
| --- | --- |
| 0 | Use the sky and direct lighting already evaluated by each material. |
| 1 | Trace five directions with two depth samples each. Reuse the horizontal bloom target after the vertical blur. |
| 2 | Trace eight directions with three samples each at the scene shading resolution. |
| 3 | Use the matching method for render quality 0, 1 or 2. This is the default. |

Method 1 interpolates the result with a depth check at each of four taps.
It returns to full-resolution evaluation if the bloom target is smaller
than 8 pixels on either axis, including when bloom is disabled. An object
missed at low resolution keeps its existing lighting. No history buffer
or new scene texture is required.

## Radiance and geometry

The alpha channel of opaque HDR colour stores the fraction of light to leave
unchanged. Each material estimates its diffuse sky contribution. The remaining
light includes sun, sheen, transmission and emission. The sand shader accounts
for film reflection and water coverage. A source-over layer of opacity A
reduces the receiving fraction below it by the factor 1 − A. Open sea and
sky carry zero receiving weight. The [ray-query path](RAY_LIGHTING.md)
reduces screen-space exchange over its terrain footprint to prevent double
shadowing. Underwater and diagnostic cameras bypass the pass.

For each receiver the shader reconstructs view-space positions from Vulkan
depth. On each axis it uses the neighbour with the smaller depth jump to
estimate the local tangent. In a vertical slice of the visible hemisphere
let t be elevation from the image plane. The projected normal has components
a along the slice and b towards the eye. The Lambert integral between
the tangent and a raised horizon is proportional to

```text
integral (a cos t + b sin t) cos t dt
```

The cosine outside the brackets accounts for the shrinking solid angle.
Each sample can expose only the portion above the current horizon. For
that portion the shader substitutes incoming colour from the sample for
the blocked sky, with the same five-direction sky irradiance used by the
materials. It limits extreme highlights while retaining the hue of the
correction. Range attenuation goes to zero at 1.25 m. Receiver distance,
projected footprint and uncertain depth across thin objects also fade
the effect.

This is a single-bounce approximation. Hidden and off-screen objects do
not contribute. View-dependent highlights can bias the inferred diffuse
colour. A thin blade smaller than a reduced pixel can miss some contact
lighting. The solver sees only the nearest layer of geometry.

## Checks

`python3 tests/local_light.py` runs the actual Vulkan shaders. It checks
material response, change of colour, automatic quality, a small camera
rotation, diagnostic and underwater bypass, sky and open-water isolation,
odd extents and reduced-resolution reconstruction. Use
`python3 tests/ray_lighting.py` to check ray hardware and fallback.

On an RX 640 using RADV, seed 1337 and preset 1, the median GPU time for
the complete post pass was 1.02 ms with exchange disabled, 1.41 ms with
method 1 and 2.32 ms with method 2. These were 32 frames at 1280 × 720
after eight warmup steps. At 3840 × 2160, 21 frames gave 9.44 ms with
exchange off and 13.13 ms with method 1. Both resolutions used a native
scene and half-size bloom. See [the frame budget](RENDER_BUDGET.md) for
other passes and the distinction between output and internal resolution.
