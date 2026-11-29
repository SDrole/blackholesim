# blackholesim — Kerr black hole simulator

Rendering of a **rotating** black hole (Kerr metric) by **null geodesic**
ray tracing, with a relativistic **Novikov-Thorne** accretion disc.
On the menu: gravitational lensing, asymmetric shadow (frame dragging),
photon ring, complete spectral shift (gravitational + Doppler +
frame-dragging) and verification of the **Carter constant**. Output: an
image **and** scientific data matrices.

Geometrised units `G = c = 1`. The mass sets the scale (`M = 1`), the spin is
`a/M ∈ [0, 1)`. `a = 0` recovers Schwarzschild.

To follow the GRMHD solver tests on CPU, open **Observatory.cmd**.
The window shows the curves, the torus regions, the floor interventions
and the verdict of each trial. [User guide](docs/OBSERVATORY.md)

## Physics

**Kerr metric** (Boyer-Lindquist), `Σ = r² + a²cos²θ`, `Δ = r² - 2Mr + a²`.

**Geodesics — Hamilton-Jacobi formalism.** We integrate the Hamilton
equations derived from the super-Hamiltonian `H = ½ g^{μν} p_μ p_ν = 0`:

```
dxⁱ/dλ = ∂H/∂pᵢ ,     dpᵢ/dλ = -∂H/∂xⁱ
```

Since `t` and `φ` are cyclic, `E = -p_t` and `Lz = p_φ` are conserved by
construction. Only `(r, θ, φ, p_r, p_θ)` is propagated. The decisive
advantage: turning points (where `p_r`, `p_θ` pass through 0) are crossed
**without `√R` sign ambiguity**, unlike the separated first-order equations.
The derivatives `∂H/∂r`, `∂H/∂θ` are computed analytically.

**Carter constant.** `Q = p_θ² + cos²θ(Lz²/sin²θ - a²E²)`, and the Killing
tensor constant `K = Q + (Lz - aE)²`. It is recomputed at every step and its
relative drift is tracked: the program checks `max|ΔK|/|K| < 10⁻⁶`
(typically ~10⁻⁷) and exports a per-pixel map.

**Singularity avoidance.** Boyer-Lindquist coordinates have coordinate
singularities at `r₊` (`Δ→0`) and on the axis (`sinθ→0`). They are handled
by: (1) analytic termination of the ray at `r₊·(1+ε)` — the photon is
captured, so `Δ` never reaches 0 (no division by zero); (2) step bounded by
`0.3(r-r₊)` near the horizon; (3) floors on `Δ` and `sinθ`.

**Novikov-Thorne disc.** Relativistic flux profile of **Page-Thorne (1974)**
starting from the Kerr ISCO (Bardeen formula). Temperature
`T(r) ∝ F(r)^{1/4}`. Observed shift `g = 1/[uᵗ(1 - Ω Lz)]` (prograde circular
orbit, `Ω = √M/(r^{3/2}+a√M)`), black-body colour shifted by `g·T`,
brightness amplified `∝ g⁴`.

## Architecture (`src/`)

| File | Role |
|---|---|
| `Config.hpp`   | All parameters (spin, camera, disc, tolerances) |
| `Vec3`         | 3D vector algebra (colours, background direction) |
| `Metric`       | Kerr geometry, ISCO, orbits, redshift, Page-Thorne flux |
| `Geodesic`     | Canonical state, Hamilton equations, Carter constant |
| `Integrator`   | RK4 (fixed) and RKF45 (adaptive, weighted step control) |
| `Camera`       | Image plane (α,β) + Bardeen initial conditions |
| `Renderer`     | Backward tracing, N.-Thorne disc, Carter tracking, shading |
| `Image`        | Tone mapping + PPM / BMP writing, CSV matrix export |
| `main.cpp`     | Assembly, CLI, Carter conservation report |

## Build (Windows / MSVC)

**Prerequisites** (once only): Visual Studio Build Tools (C++ workload),
CMake, Ninja.
```powershell
winget install --id Microsoft.VisualStudio.BuildTools -e --override "--wait --passive --add Microsoft.VisualStudio.Workload.VCTools --includeRecommended"
winget install --id Kitware.CMake -e
winget install --id Ninja-build.Ninja -e
```

**Build** — use `build_release.bat` at the root (reliable: it adds
`vswhere.exe` to the `PATH` before calling `vcvars64.bat`, without which the
MSVC environment does not initialise correctly):
```powershell
.\build_release.bat
```
Rendering is **pure CPU** (OpenMP multi-threaded) on a machine without an
NVIDIA GPU — the CUDA path below only activates if `nvcc` is detected.

## Running

```powershell
# width height AA  spin(a/M)  output_directory
./build/blackholesim.exe 1200 675 2 0.9 output
./build/blackholesim.exe 800 450 1 0.0 output   # Schwarzschild case (a=0)
```

## Outputs (`output/`)

- `blackhole_kerr.bmp` / `.ppm` — rendered image
- `redshift.csv` — disc `g` factor per pixel (`0` elsewhere)
- `hit_type.csv` — `0` = background, `1` = disc, `2` = horizon
- `carter_drift.csv` — relative drift of `K` along each ray (verification)

## Possible extensions

Geometrically thick disc, retrograde orbits, ZAMO observer at finite
distance (exact tetrad), horizon-penetrating Kerr-Schild coordinates,
band-by-band spectral integration, polarisation.
