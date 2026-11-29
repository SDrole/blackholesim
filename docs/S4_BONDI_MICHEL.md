# S4 - Validation of Bondi-Michel accretion

## Starting point

On 24 November 2026, `main` points at `7fef0ab` (pre-S4 hardening),
aligned with the local reference `origin/main`. There was no tracked change
and no GRHD evolution in `grmhd/`. The untracked local file was
preserved. The session log retraces the initial rendering project. The
five-axis roadmap is the reference for the in-house solver.

An isolated copy of `7fef0ab` was built with MSVC 19.51, Ninja and HDF5
in Release. The executables reproduced the counts announced in the
roadmap for S0/S1 (24 assertions), the S1 consolidation (12), S2 (20,
145,036 cases) and S3 (91). The writing, re-reading and HDF5 round trip of S3
were executed, with a deviation of 0 on the serialised data. The Carter
figure of the 640x360 rendering is historical. The S1 consolidation test
does rebuild and exercise its Boyer-Lindquist geodesic oracle.

For Bondi-Michel, the availability of the S3 HDF5 backend is established and the
geometry must be valid everywhere the fluxes and sources are computed.
`RadialGRHD` checks the domain of the metric, propagates the failure of
`metricAt` and controls the radial derivatives on which the sources depend.
Contraction with `d_r g` is sufficient in this case, so the solver
does not call `christoffel()`. An inadmissible inversion interrupts the step
without advancing the state or the time. The vacuum, left open in the exact
Riemann oracle, does not condition this positive-fluid trial. HLLE and the
MC limiter are sufficient for this smooth profile. HLLC mainly concerns the
resolution of contacts. The S3 writer remains a flat 1D backend.

## Radial evolution

`grmhd_radial` assembles `KerrSchild`, the Γ-law EOS and the S2 recovery,
the SRHD flux and HLLE of S3, and the shared MC limiter. The grid is uniform
in areal radius (r), with a midpoint quadrature for the states and
sources. The flux of each face is shared by the two neighbouring cells.
The scheme uses PLM-MC and SSPRK2. With `CFL = 0.4`, the step is bounded
by the radial speeds of the light cones `-beta^r +- alpha/sqrt(gamma_rr)`, which
gives `Dt <= 0.4 Dr` for Schwarzschild in ingoing Kerr-Schild. Only
the accepted evolution contributes to the mass budget and to the simulated time.
The solver is self-contained and links no file of the ray tracer.

In units `G = c = M = 1`, the primitives are `(rho, u, utilde^r)`, where `u`
is the internal energy density and `utilde^r = W v^r` is the radial component
of the HARM primitive velocity. We write `u^mu` for the four-velocity and
`V = u^r/u^t` for the transport velocity in coordinates. The relations are
`W = sqrt(1 + gamma_rr (utilde^r)^2)`, `u^t = W/alpha` and `u^r = utilde^r - beta^r u^t`.
For `b = 2M/r`, `gamma_rr = 1+b`, `alpha = 1/sqrt(1+b)` and
`beta^r = b/(1+b)`.

The Valencia conserved variables are `D = rho W`, `S_r = rho h W^2 gamma_rr v^r` and
`tau = rho h W^2 - p - D`. The scheme evolves these three quantities multiplied
by the volume `w = sqrt(gamma)/sin(theta) = r^2/alpha` per unit solid angle.
At the inversion, it divides by `w` and moves to the radial orthonormal
spatial frame, with `Shat_r = S_r/sqrt(gamma_rr)` and `utildehat^r = sqrt(gamma_rr) utilde^r`. At the faces, the same
frame serves both HLLE states. The local fluxes and their characteristic
speeds move to coordinates through the factor `alpha/sqrt(gamma_rr)` and
the shift `-beta^r`. The momentum flux is brought back to the
covariant component `S_r` before multiplying the three fluxes by `w`.

The densitised source of the radial momentum is
`Q_r = (r^2/2) T^{ab} d_r g_ab`, with
`T^{ab} = rho h u^a u^b + p g^{ab}`. The pressure also contributes through the
two angular components. Writing `E = tau+D` and `F_E`, `F_S` for the
physical fluxes already densitised, the Killing combination `alpha E - beta^r S_r`
has a flux `alpha F_E - beta^r F_S` and a zero source on the stationary metric.
The product rule gives the source of `tau`,
`(beta^r Q_r - (d_r alpha)F_E + (d_r beta^r)F_S)/alpha`, with a zero mass source.
The mass flux at the centres is `w D V = r^2 rho u^r`. We report the
positive accretion rate `Mdot = -4 pi r^2 rho u^r`.

## Independent reference and protocol

The reference uses the stationary integrals of Michel. For
`q = -u^r > 0`, it solves `J = r^2 rho q` and
`B^2 = h^2(1-2M/r+q^2)`, with `p = K rho^Gamma` and
`h = 1 + Gamma K rho^(Gamma-1)/(Gamma-1)`. We set `Gamma = 4/3`, `r_s = 8M`
and `rho_s = 1`. The critical conditions give `q_s^2 = M/(2 r_s)`
and `c_s^2 = q_s^2/(1-3 q_s^2) = 1/13`, hence `J = 16` and
`Mdot = 64 pi ~ 201.06193`. The production metric and the numerical
functions for flux, EOS, source and recovery do not enter this computation.
[Richards, Baumgarte and Shapiro, equations 2-7 and appendix A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8477202/)

At the sonic radius, the roots meet and the critical state is taken
directly. Outside the horizon, the bisection first isolates the minimum
of `h^2(1-2M/r+q^2)` at fixed radius. It takes the root of lower
density than the minimum for the inner supersonic branch and the root of
higher density for the outer subsonic branch. At the horizon and
below, we look for the unique admissible root on the side where
`1-2M/r+q^2 > 0`. The rationalised form of `u^t` stays regular at
`r = 2M`. The test checks the sign change of
`q^2/(1-2M/r+q^2) - c_s^2` on either side of `8M` and checks
the normalisation of the four-velocity and the Bernoulli constant, including
at the horizon. The measured residuals are at most `6.7e-16`.

The grid covers `[1.6M, 20M]`. At the inner face, located below the horizon,
all the characteristics leave the domain. The slope of the first
physical state is computed from the first two centres in order to extrapolate to
that face. The inner ghost state is a copy of the first physical state,
and only the physical upstream state supplies the flux. The two outer ghost
cells keep the analytic primitives of the reservoir during both
substages. No physical state is reinjected after initialisation.
The analytic form therefore prescribes the outer reservoir of this test.

The computation runs for `500M` against an advective crossing time of `113.911M`
obtained by integrating `u^t/q` from the inner to the outer radius. The
measurements are made every `25M`, from the initial state to the final time.
All the physical cells contribute, including the first and
last, those below the horizon and those around the sonic radius.
The ghost cells are excluded. The first zero-gradient reconstruction
at the outlet produced locally a first-order rate error. The one-sided
slope makes it possible to evaluate the whole mesh.

## MSVC Release results

Final dimensionless values at `t = 500M`. The three L1 norms are
averages over radii of the absolute relative errors with respect to the
analytic points at the centres. `E_Mdot` is the maximum of
`|Mdot/Mdot_Michel - 1|`, and `DMdot` the difference between the maximum and
minimum rates, divided by `Mdot_Michel`. The mass budget subtracts from the
discrete mass variation the integral of the numerical fluxes of the two boundary
faces, with the SSPRK2 weights, then divides the residual by the initial mass.

| Cells | Steps | L1 ρ | L1 p | L1 u^r | E_Mdot | DMdot | Mass budget |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 8,700 | 2.35e-4 | 3.93e-4 | 6.49e-5 | 5.81e-3 | 5.85e-3 | 8.09e-15 |
| 256 | 17,400 | 6.05e-5 | 1.03e-4 | 1.68e-5 | 1.60e-3 | 1.61e-3 | 8.11e-14 |
| 512 | 34,800 | 1.54e-5 | 2.62e-5 | 4.26e-6 | 4.20e-4 | 4.23e-4 | 2.41e-14 |
| 256, term omitted | 17,400 | 3.33e-2 | 4.44e-2 | 8.51e-2 | 5.79e-2 | 4.55e-3 | 5.67e-14 |

Orders for `rho, p, u^r, E_Mdot, DMdot` over 128 → 256
(`1.96 / 1.94 / 1.95 / 1.86 / 1.87`) and 256 → 512
(`1.98 / 1.97 / 1.98 / 1.92 / 1.93`). At 512 cells, the sampled
peaks of `E_Mdot` and `DMdot` are `4.204e-4` and `4.230e-4`.
Over the four trials, the sampled minima are at least `0.44967`
for `rho` and `0.07751` for `u`. Zero inversion failures, zero cold
returns at machine precision, zero reconstruction fallbacks and zero
activation of the characteristic guards. The floor activations
are zero in both variables, because the radial solver applies no
corrective floor.

The counter-check removes only `(r^2/2) T^{rr} d_r g_rr` from the
momentum source and keeps the complete energy source. It reaches the
final time with a mass budget at rounding level. The radial deviation reaches
4.10 % during the transient then returns to 0.46 % at the last sample.
At the same instant the rate stays away from the Michel value by 5.79 % at
most, that is 36 times the error of the healthy computation at the same resolution. The
final constancy of the rate and the mass budget are therefore insufficient
to detect this error without comparison with the analytic value.

The regression bounds apply to the peaks of the samples. Each L1
must stay below `1e-3` and the two rate metrics below `1e-2`.
This leaves respectively a factor of about 2.5 and 1.7 on the coarse grid
while rejecting the counter-check. The latter must cross the
final rate threshold and the transient radial deviation threshold with the same
requirements on duration, budget and diagnostics. The final order is required
above 1.5 for each of the five errors on the two refinements.
This margin with respect to order 2 lets the boundary truncation and the
limiter modify the measured order. The final mass budget must stay
below `1e-11`, above the measured cumulative rounding level.

## Reproduction

From an MSVC x64 developer terminal with CMake, Ninja and the HDF5 DLL
accessible. If HDF5 is provided by Conda, activate the relevant environment
and add `$env:CONDA_PREFIX/Library/bin` to the `PATH` if necessary.
`HDF5_ROOT` can be omitted if CMake already finds the library. The S4
computation does not use HDF5, which serves here to reproduce the S3 serialisation test.

```powershell
cmake -S . -B build/bondi-msvc -G Ninja -DBHSIM_CUDA=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release "-DHDF5_ROOT=$env:CONDA_PREFIX/Library"
cmake --build build/bondi-msvc --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi
ctest --test-dir build/bondi-msvc -R '^grmhd_' --output-on-failure
ctest --test-dir build/bondi-msvc -R '^grmhd_s4_bondi' -V
```

The validated perimeter is 1D spherical accretion on Schwarzschild with an
analytic reservoir. The computation uses a linear mesh and does not export
a curved snapshot yet. The Fishbone-Moncrief torus, the hydrodynamic geometry
with spin and at least axisymmetric evolution remain to be
validated before closing S4.
