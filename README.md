<p align="center">
  <img src="docs/assets/banner.svg" alt="BlackHoleSim: analytic edges of the Kerr shadow for four spins" width="100%">
</p>

<p align="center">
  <img src="https://img.shields.io/badge/C%2B%2B-17-1f3a5f?style=flat-square" alt="C++17">
  <img src="https://img.shields.io/badge/build-CMake-1f3a5f?style=flat-square" alt="CMake">
  <img src="https://img.shields.io/badge/parallel-OpenMP-1f3a5f?style=flat-square" alt="OpenMP">
  <img src="https://img.shields.io/badge/GPU-CUDA%20(optional)-1f3a5f?style=flat-square" alt="CUDA optional">
  <img src="https://img.shields.io/badge/CTest-20%20validation%20tests-8a6d3b?style=flat-square" alt="20 CTest validation tests">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD--3--Clause-1f3a5f?style=flat-square" alt="BSD-3-Clause license"></a>
</p>

<p align="center">
  <a href="#the-two-engines">Engines</a> ·
  <a href="#validation">Validation</a> ·
  <a href="#open-problems">Open problems</a> ·
  <a href="#getting-started">Getting started</a> ·
  <a href="#roadmap">Roadmap</a> ·
  <a href="#contributing">Contributing</a> ·
  <a href="docs/">Documentation</a>
</p>

<br>

**BlackHoleSim** follows light and plasma around a rotating black hole. It
pairs a **null-geodesic ray tracer** in the Kerr metric with an **in-house
general-relativistic MHD solver**, both written in C++17 and kept strictly
independent so that each can be validated on its own.

Every physical claim in this repository is tied to a test with a stated
tolerance, and the long measurements are read against rules **committed before
the run was launched**. Where a result is partial, the documentation says so.

> [!NOTE]
> **Where things stand (November 2026).** The ray tracer is functional. The
> GRMHD solver is **2D axisymmetric** and has been validated up to the linear
> growth rate of the magnetorotational instability on a Kerr torus. It is not
> yet a production GRMHD code: no 3D, no turbulent run, and the renderer does
> not yet read the solver's output. See [Open problems](#open-problems).

<br>

## The two engines

<table>
<tr>
<td width="50%" valign="top">

### Ray tracer · `src/`

Backward tracing of photons in Kerr, Boyer-Lindquist coordinates,
`G = c = M = 1`, spin `0 ≤ a/M < 1`.

- **Hamiltonian geodesics**: `H = ½ g^{μν} p_μ p_ν = 0` integrated in
  `(r, θ, φ, p_r, p_θ)`; turning points crossed without the `√R` sign
  ambiguity
- **RK4 and adaptive RKF45**
- **Self-checking**: the Carter constant is tracked along every ray, with a
  per-pixel drift map (typically ~1e-7, checked against 1e-6)
- **Emission, for now**: a thin Novikov-Thorne disc with the Page-Thorne flux
  and the full gravitational, Doppler and frame-dragging shift
- **CPU (OpenMP)**, optional **CUDA** back end

</td>
<td width="50%" valign="top">

### GRMHD solver · `grmhd/`

Ideal GRMHD in **ingoing Kerr-Schild** coordinates (horizon-penetrating),
finite volumes on a 2D axisymmetric `(r, θ)` grid.

- **Conserved form** with the Killing energy, `√γ`-densitised fields
- **PLM-MC** reconstruction, **HLL** fluxes bounded by the light cone,
  **SSPRK2** time stepping
- **Flux-CT** constrained transport: `∇·B` at round-off level
- **Primitive recovery** in `Z = ρhW²` on the subluminal branch, energy
  residual checked
- **Floors and ceilings** on ρ, u, σ and W, every intervention counted
- **OpenMP**, bit-for-bit identical to the serial run

</td>
</tr>
</table>

The two engines will meet through iharm-style HDF5 snapshots. A small Tk
application, the **Observatory** (`tools/observatory/`), runs the test suite and
plots each trial's diagnostics live ([guide](docs/OBSERVATORY.md)).

<br>

## Validation

The solver was built in stages, each with its own executable tests.
Twenty of them run in CTest in about two minutes on a laptop; the long
convergence runs are separate commands, documented with their exact arguments.

| | Stage | Problem | Reference | Result |
|:-:|:-:|---|---|---|
| ✅ | S1 | Kerr-Schild metric and derivatives | Complex-step differentiation; independent Boyer-Lindquist engine of the ray tracer | Round-off agreement |
| ✅ | S2 | Primitive ↔ conserved inversion | Round trip over ~145,000 states | Pass |
| ✅ | S3 | 1D relativistic Riemann problems | Exact SRHD Riemann solver | Pass; exact HDF5 round trip |
| ✅ | S4 | [Bondi-Michel accretion](docs/S4_BONDI_MICHEL.md), Schwarzschild, 1D | Analytic stationary flow | Error on ρ of 1.5e-5 at 512 cells |
| ✅ | S4 | [Fishbone-Moncrief torus](docs/S4_FISHBONE_MONCRIEF.md), a = 0.9375 | Analytic equilibrium, one orbit | Core density error 2.7 % → 0.71 % → 0.36 % |
| ✅ | S5 | [MHD conversions](docs/S5_S7_VALIDATION.md#s5--magnetic-variables) | 80-digit oracle, 900 states, σ up to ~5e7 | ~4e-16 on conserved variables and fluxes |
| ✅ | S5 | [Smooth waves and relativistic MHD shock tubes](docs/S5_S7_VALIDATION.md#s5--evolution-with-flux-induction-and-gravity) | Exact and published solutions | L1 order ≈ 2 on smooth problems |
| ✅ | S5 | Magnetised Schwarzschild atmosphere | Stationary analytic solution | Converges; `∇·B` ~ 1e-13 |
| ✅ | S6 | [Floors, axis, outflow, φ transport](docs/S5_S7_VALIDATION.md#s6--corrections-and-boundaries) | Unit and transport tests | Pass |
| ✅ | S7 | **[MRI growth rate on a Kerr torus](docs/S5_S7_VALIDATION.md#criterion-a--growth-rate-of-an-identified-mode-on-the-kerr-torus)** (criterion A) | Local analytic dispersion relation | 0.954 → 0.973 → 0.982, see below |
| ⏳ | S7 | Criterion A, inner band | Same | Not resolution-converged, under diagnosis |
| ○ | — | **[EHT code comparison](docs/CRITERION_B_PLAN.md)** (criterion B, Porth et al. 2019) | Nine community codes | Planned; needs 3D |

<details>
<summary><b>Criterion A in detail: the MRI on a Kerr torus</b></summary>

<br>

A Fishbone-Moncrief torus (a = 0.9375) is threaded by a vertical field chosen so
that `k v_A / Ω` is constant across a radial band. It is seeded with the
**exact eigenvector** of a local channel mode, and the measured growth rate is
compared ring by ring with the analytic local rate, on the meridional domain
`r ∈ [10, 44] M`.

| θ cells | cells per wavelength | measured / analytic rate, band r = 16–18 M |
|---:|---:|---:|
| 318 | 48 | 0.954 |
| 424 | 64 | 0.973 |
| 530 | 80 | **0.982** |

- The deviation shrinks monotonically and the three grids are **consistent
  with second-order convergence**, toward an extrapolated limit of 0.997.
  Three points for a three-parameter fit leave no residual: the order is
  *confirmed*, not independently *measured*.
- Relative `∇·B` stays below 1e-12; no floor or ceiling fires in the torus
  core during the measurement.
- Counter-tests behave as theory says: no growth beyond the MRI cutoff
  (gain 1.000) or without field (1.005), and a seed ten times smaller changes
  the rate by 7e-4 Ω.

**What it does not show.** The inner band (r = 13–15 M) drifts away with
resolution (4.8 % → 5.3 % → 5.6 %) and is under diagnosis. The analytic
reference is local and Newtonian, with the relativistic rotation law. The
inner boundary sits at r = 10 M, outside the horizon. This is a linear test:
the non-linear MRI cannot be sustained in 2D (Cowling's theorem).

</details>

<p align="center">
  <img src="docs/S4_TORUS_DENSITY.png" width="560"
       alt="Fishbone-Moncrief torus in Kerr after one orbit, local density change relative to the analytic equilibrium">
  <br>
  <sub>Fishbone-Moncrief torus after one orbit (120 × 72 cells): local density change relative to the analytic equilibrium.</sub>
</p>

<br>

## Open problems

These are the points a careful reader should check first, so they are listed
up front.

| | |
|---|---|
| **No 3D** | The solver is 2D axisymmetric. Sustained MRI turbulence, and so any realistic accretion flow, needs 3D and 3D constrained transport. |
| **Criterion B not run** | The Porth et al. 2019 comparison is [fully specified](docs/CRITERION_B_PLAN.md) but needs 3D at 96³ to 192³, beyond a laptop. |
| **Diffusive Riemann solver** | HLL with light-cone speeds is robust but smears contacts and shocks; no HLLC/HLLD-type solver yet. |
| **Uniform grid** | No logarithmic radial stretching (MKS/FMKS) yet. |
| **Renderer not coupled** | Images still use the thin disc, not GRMHD snapshots; no synchrotron transfer or polarisation yet. |
| **Inner band of criterion A** | Not resolution-converged; diagnosis in progress. |

<br>

## Getting started

Requires a C++17 compiler and CMake ≥ 3.18. OpenMP is recommended; HDF5
(serialisation tests) and CUDA (GPU renderer) are optional and detected
automatically.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build -j 2 --output-on-failure     # GRMHD validation suite
```

```bash
# width  height  samples/pixel  spin a/M  output directory
./build/blackholesim 1200 675 2 0.9 output
./build/blackholesim  800 450 1 0.0 output          # Schwarzschild
```

The renderer writes the image (`.bmp`, `.ppm`) and per-pixel data: redshift,
hit type and Carter-constant drift.

<details>
<summary><b>Windows (MSVC), HDF5, long runs</b></summary>

<br>

- **Windows**: from a Visual Studio x64 developer prompt the commands above
  work as is; `build_release.bat` wraps them and initialises the MSVC
  environment.
- **HDF5**: if it is not found automatically, pass `-DHDF5_ROOT=<prefix>`.
  Without it the project still builds, minus the serialisation tests.
- **Long MRI runs**: up to about 75 minutes each on ten threads. The exact
  commands are in [`docs/S5_S7_VALIDATION.md`](docs/S5_S7_VALIDATION.md#reproducing).

</details>

<br>

## Roadmap

1. **Close S7**: finish the inner-band diagnosis of criterion A.
2. **Sharper numerics**: logarithmic radial grid, a less diffusive Riemann solver.
3. **3D**: 3D constrained transport, then domain decomposition.
4. **Criterion B**: the Porth et al. 2019 SANE torus at 96³–192³, compared on
   accretion rate, horizon magnetic flux and shell-averaged profiles.
5. **Coupling**: iharm-format HDF5 snapshots read by the ray tracer, for our own
   runs and for public GRMHD data alike.
6. **Radiative transfer**: electron temperature (R-high/R-low), thermal
   synchrotron at 230 GHz, then full polarisation with Faraday effects,
   validated against `ipole` on the same source.

The detailed plan is in [`docs/ROADMAP_5_AXES.md`](docs/ROADMAP_5_AXES.md).

<br>

## Repository layout

```
src/                 ray tracer: metric, geodesics, integrators, camera, renderer, CUDA
grmhd/               GRMHD solver, staged tests (tests_s1 … tests_s7_*), Python oracles
tools/observatory/   Tk front end that runs and watches the test suite
docs/                validation records, measurement guide, plans, roadmap
```

<details>
<summary><b>References</b></summary>

<br>

Methods and test problems the implementation follows or compares against.

- Bardeen 1973, *Timelike and null geodesics in the Kerr metric*, in *Black Holes* (Les Houches)
- Page & Thorne 1974, ApJ 191, 499
- Fishbone & Moncrief 1976, ApJ 207, 962
- Balbus & Hawley 1991, ApJ 376, 214
- Komissarov 1999, MNRAS 303, 343
- Tóth 2000, J. Comput. Phys. 161, 605
- Gammie, McKinney & Tóth 2003, ApJ 589, 444
- Noble et al. 2006, ApJ 641, 626
- McKinney 2006, MNRAS 368, 1561
- Giacomazzo & Rezzolla 2006, J. Fluid Mech. 562, 223
- Porth et al. 2019, ApJS 243, 26

</details>

<br>

## Contributing

Contributions and careful questions are welcome, from a fix in the docs to a
new Riemann solver. Read [`CONTRIBUTING.md`](CONTRIBUTING.md) first: it covers
building, the test suite, and the rules every result here follows (reading
rules committed before a run, dated errata, no outputs in the repository).
Issues labelled `good first issue` are a good place to start.

## License

BlackHoleSim is released under the [BSD 3-Clause License](LICENSE).

<br>

---

<sub>BlackHoleSim is an independent learning and research project. Parts of the
code were written with the help of AI coding assistants; the physical choices,
the validation protocol and the reading of every result are the author's
responsibility.</sub>
