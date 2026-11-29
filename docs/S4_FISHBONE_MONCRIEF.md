# S4 - Fishbone-Moncrief equilibrium in Kerr

## Reference case

The second S4 trial reuses the prograde hydrodynamic state of McKinney (2006), section 4.3. In units G = c = M = 1, a = 0.9375, r_in = 6, r_max = 12, Γ = 4/3 and ρ_max = 1. B = 0 and the amplitude of the initial perturbation is zero. The domain covers the whole torus, whose outer equatorial edge is close to 42 M. The coordinate period at the pressure maximum is T = 2π(12^(3/2) + a) ~ 267.08 M. [McKinney, 2006, model parameters](https://arxiv.org/pdf/astro-ph/0603045)

The initial circular motion satisfies u^r = u^θ = 0 and Ω = u^φ/u^t. The rotation constant is l = u^t u_φ. At the pressure maximum we take the prograde geodesic orbit of frequency Ω_K = 1/(r_max^(3/2) + a), hence l = 4.28128. At each point we solve l = (g_tφ + Ω g_φφ)(u^t)² with (u^t)⁻² = -g_tt - 2 Ω g_tφ - Ω² g_φφ. The Euler integral gives ln h = [ln u^t - l Ω] - [ln u^t - l Ω]_edge. The physical lobe occupies r ≥ 6 and h > 1. We set ρ = [(h-1)/(h_max-1)]^(1/(Γ-1)), then u = ρ(h-1)/Γ and p = (Γ-1)u. [Ressler et al., appendix D, rotation and enthalpy convention](https://academic.oup.com/mnras/article/454/2/1848/2892599)

The initialiser uses the analytic circular (t,φ) block of Kerr. The radius, the polar angle and the components of the circular four-velocity have the same values in Boyer-Lindquist and in ingoing Kerr-Schild, because the transformation of t and φ depends only on r. The test searches numerically for the equatorial maximum between 8 and 18 M and recovers 12 M. At nine interior points (three radii, three angles), it differentiates the pressure directly and compares d_i p/(ρ h) with (u^t)²(d_i g_tt + 2 Ω d_i g_tφ + Ω² d_i g_φφ)/2 for i = r,θ. The second expression uses the production KerrSchild derivatives. The maximum absolute residual is 3.26e-11, for a tolerance of 1e-8.

## Numerical path and boundaries

AxisGRHD evolves arbitrary axisymmetric profiles on a uniform (r,θ) grid. The test supplies the initial profile to the constructor. During the evolution, only the recovered primitives feed the scheme. The PLM-MC reconstruction, the HLLE solver and the pressure inversion come from the production hydrodynamic path used by Bondi-Michel. The 2D integrator uses SSPRK2, two fluxes per direction and a single shared flux at each face. The step is at most 0.45 divided by the sum of the two maximum causal speeds divided by the corresponding spatial steps.

The velocity primitives are the contravariant components utilde^i = u^i + β^i u^t, with W = α u^t. In spherical Kerr-Schild the shift is radial. To account for γ_rφ we write the spatial distance as (A dr)² + (B dtheta)² + (C dphi + H dr)², where C = √(γ_φφ), H = γ_rφ/C, B = √(γ_θθ) and A = √(γ_rr - H²). This frame serves both families of faces as well as the recovery. The covariant momenta are transformed by the transpose of the basis change. The wave speeds and the fluxes include the lapse and the shift of each face.

With w = √(γ), the five evolved variables are w(D, S_r, S_θ, S_φ, α E - β^r S_r - D), E = τ + D. The choice of the Killing energy makes it possible to evolve the energy on this stationary metric with zero source. The meridional momentum sources are √(-g) T^μν d_i g_μν/2, pressure and centrifugal pressure included. The azimuthal momentum has a zero source by axisymmetry.

The exterior domain covers 4 ≤ r ≤ 46 and 0.6 ≤ θ ≤ π-0.6, in Kerr-Schild coordinates. Each outer face copies the primitive of the boundary cell (zero gradient). These conditions allow an incoming or outgoing flux. The measured slice includes both sides of the equator and the atmosphere between the surface and the boundaries. The horizon and the axis are outside the domain of this test.

The atmosphere initially corotates with the same Ω law. The initialisation applies ρ ≥ 1e-6 and u ≥ 1e-8 everywhere. The contact with the tenuous gas is handled by the fluxes. At each stage, before the inversion, a specific floor u/ρ ≥ 1e-7 bounds the minimum energy at fixed D and S_i. This limit comes from h_min = 1 + Γ ε_min and W_min² = 1 + Shat²/(D h_min)². After the inversion the absolute bounds are ρ ≥ 1e-9 and u ≥ 1e-11. Every correction is counted. The first driver without the specific bound produced a state too cold for recovery near the inner edge of the torus. The retained trials include this bound. An inversion failure interrupts the computation before validating the step.

## CPU measurements

The masks are fixed at t = 0 from the density of the analytic torus, before the atmosphere is added. The core comprises ρ_FM ≥ 0.1 and the surface layer comprises 0 < ρ_FM < 0.1. The cells initially outside are excluded from the torus norms and included in the global budget. For X = ρ or p, the error is Sum w|X-X_0|/Sum w X_0 inside the mask. The spurious motions are the RMS of u^r and √(γ_θθ) u^θ, weighted by w ρ_0. The azimuthal orbital motion is present at t = 0. The pressure peak is located by the 2D argmax then by a three-point parabolic interpolation in each direction. Its displacement is measured from the interpolated peak of the initial grid, every quarter orbit.

Final measurements in MSVC Release, CUDA disabled, on this laptop. The wall times of the individual trials include initialisation and measurements. Several independent executables shared the CPU. The 40x24 driver over T/8 required 0.23 s.

| Grid | Duration | Time | ρ core | p core | ρ surface | p surface | RMS r, θ core | RMS r, θ surface |
|---|---:|---:|---:|---:|---:|---:|---|---|
| 40x24 | T | 2.1 s | 2.742 % | 3.115 % | 6.436 % | 8.060 % | 0.00447 / 0.00324 | 0.0129 / 0.0150 |
| 80x48 | T | 15.3 s | 0.710 % | 0.884 % | 1.862 % | 1.909 % | 0.00100 / 0.000476 | 0.00680 / 0.00772 |
| 120x72 | T | 47.5 s | 0.360 % | 0.430 % | 0.993 % | 1.031 % | 0.000354 / 0.000288 | 0.00247 / 0.00194 |
| 80x48 | 4T | 56.8 s | 1.271 % | 1.127 % | 2.678 % | 3.116 % | 0.00116 / 0.000757 | 0.00801 / 0.00998 |
| 80x48, reduced source | T | 15.5 s | 68.14 % | 77.23 % | 69.40 % | 82.00 % | 0.0334 / 0.00877 | 0.0410 / 0.0150 |

| Trial | r of the final peak | Maximum peak displacement (M, rad) | Dmass / M0 | Injected mass / M0 | Budget residual / M0 | ρ / energy floors | Energy in core / surface |
|---|---:|---|---:|---:|---:|---:|---:|
| 40x24 | 12.277 | 0.338 / 2.76e-5 | +1.89e-5 | 8.31e-10 | +2.36e-15 | 97,914 / 131,756 | 0 / 45,716 |
| 80x48 | 12.098 | 0.221 / 5.44e-4 | +2.32e-5 | 4.03e-9 | +1.55e-15 | 1,398,602 / 857,265 | 0 / 225,889 |
| 120x72 | 11.881 | 0.151 / 1.41e-4 | +2.24e-5 | 7.81e-9 | -4.46e-15 | 2,663,052 / 1,463,983 | 0 / 312,981 |
| 80x48, 4T | 12.105 | 0.295 / 0.0105 | +6.68e-5 | 8.03e-9 | -1.17e-15 | 1,688,306 / 1,269,289 | 0 / 598,189 |
| Reduced source | 10.262 | 2.082 / 0.00658 | +2.52e-5 | 1.19e-8 | +3.20e-16 | 530,750 / 207,374 | 234 / 156,656 |

The residual subtracts from Dmass the net fluxes of the four boundaries and the floor corrections, weighted by the effective SSPRK2 weights. The mass is integrated per radian in φ. The counters enumerate the interventions at the substages, including repetitions in the same cell. The recovery failures are zero on all the trials of the table. The small injected mass coexists with repeated thermal corrections in the dilute layer.

The counter-test multiplies by 0.9 the single kinetic contribution (ρ h/2)(u^φ)² d_r g_φφ to the radial source, on the same mesh and over the same duration. The mass budget stays closed. The radial displacement of the peak exceeds 2 M and the radial RMS in the core is multiplied by 33. The counter-test requires a core density error above 5 % and a radial RMS above 0.003.

At one orbit the four integrated errors on ρ and p decrease at every refinement. For ρ, the observed orders are about 1.95 and 1.68 in the core, 1.79 and 1.55 at the surface. The interpolation of the peak and its signed deviation from 12 M fluctuate with the sampling of the smooth summit. The surface crosses the cells differently at each resolution, and ρ tends to zero at the edge. The map shows local relative errors of order unity at that location, even when the norm integrated in the mask falls below 1 %. The validation concerns the stated norms, with atmosphere and floors.

![Density variation and contour of the initial torus](S4_TORUS_DENSITY.png)

The regression test imposes on the fine grid budgets of 1 % and 1.5 % on ρ and p in the core, 3 % on p at the surface and a decrease of the four integrated errors over the three grids. The RMS limits are 0.003 in the core and 0.01 at the surface. They leave margin on the measured values and separate the healthy case from the centrifugal defect. On each nominal grid, the peak must stay within less than one cell of its initial position in each direction at the sampled instants, with zero thermal intervention in the core. The mass budget must close to 1e-10. The four-orbit trial also checks the medium-term drift at intermediate resolution.

## Relaunching on this laptop

In the x64 developer terminal, with Ninja, CMake and the HDF5 Conda environment active for the S3 regression, from the root of the repository.

~~~powershell
cmake -S . -B build/bondi-msvc -G Ninja -DBHSIM_CUDA=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release "-DHDF5_ROOT=$env:CONDA_PREFIX/Library"
cmake --build build/bondi-msvc --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi grmhd_s4_torus
ctest --test-dir build/bondi-msvc -j 3 --output-on-failure
.\build\bondi-msvc\grmhd_s4_torus.exe --pilot
.\build\bondi-msvc\grmhd_s4_torus.exe --long
.\build\bondi-msvc\grmhd_s4_torus.exe --control
.\build\bondi-msvc\grmhd_s4_torus.exe --map build/bondi-msvc/torus.csv
conda run -n sciences python grmhd/plot_torus.py build/bondi-msvc/torus.csv docs/S4_TORUS_DENSITY.png
~~~

The eight CTest tests pass in 86.14 s on the last relaunch, including the six pre-existing regressions with Bondi-Michel and the S3 HDF5 serialisation. The nominal CTest test of the torus runs the three grids over one orbit and the second runs the counter-check. The CSV and the figure are optional. The plot uses NumPy and Matplotlib in the local sciences environment. The colour represents (ρ-ρ_0)/ρ_0 per cell, with a linear scale around zero and saturation at ±100 %. The solid contour is the boundary of the initial mask sampled on the grid.

**Verdict.** Both hydrodynamic cases of S4 pass on CPU. The second validates the equilibrium of the torus in an exterior axisymmetric Kerr domain at the measured precisions. The free surface in vacuum, the treatment of the axes and the magnetised evolution are outside the tested perimeter. The curved snapshot writer remains to be developed.
