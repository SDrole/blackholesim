# Reading the BlackHoleSim numbers

This sheet covers the axis 5 solver and its 18 CTest tests. The appendices reproduce the values printed on 24 November 2026, in the display precision of the executables. They also include the long computations cited in the summary. This record relies on the logs recorded during the trials on this laptop.

## Density, core field and orbits

The torus is the ring of gas around the black hole. The **core** denotes the dense part of that ring. The **atmosphere** is very dilute gas placed around the torus so that the solver can evolve every cell. The regions stay drawn in the same place throughout a whole comparison, even if the gas moves.

| What the program says | How to read it |
|---|---|
| `rho` | Density of the gas in its own rest frame. The maximum density of the initial analytic torus is 1. In the S7 test, the atmosphere starts at 0.000001 in that unit. To express a density in kg/m³, a physical reference density would have to be chosen. |
| `core`, `surface`, `atmosphere` | S7 masks defined by the initial analytic density before the atmosphere is added. Core for ρ ≥ 0.2, surface for 0.000001 < ρ < 0.2, atmosphere for ρ ≤ 0.000001. The S4 hydrodynamic test uses a different split, with a core threshold at 0.1. |
| `u`, `p`, `Gamma` | Internal energy per unit volume, pressure and gas index. For the torus, Γ = 4/3 and p = u/3. The magnetised atmosphere starts at u = 1e-8. |
| `B`, `paired_B_L2` | B is the magnetic field vector. The second number compares the three components of the field in a region between two computations at the same instant. In the core, **0.0142365 = 1.42 % deviation** in the counter-test at half an orbit. The code displays a relative field difference here. An intensity in gauss would require a physical scale. |
| `paired_rho_L1`, `paired_p_L1` | Volume sum of the absolute density or pressure deviations, divided by the corresponding volume sum of the nominal computation. **0.218254 = 21.83 % density deviation** in the atmosphere between the two computations at T/2. |
| `paired_velocity_rms` | Root-mean-square deviation between the velocity vectors of the two computations, weighted by the nominal density and the proper volume. 0.033106 in the atmosphere corresponds to 3.31 % of the speed of light. |
| `grid`, `N`, `cells` | Number of cells. 96x64 means 96 in radius and 64 in polar angle, that is 6,144. In this S7 computation, 446 belong to the core, 1,346 to the surface and 4,352 to the atmosphere. |
| `r`, `theta`, `phi`, `a/M` | Radius in units of GM/c², angle from the axis, angle around the axis and the dimensionless rotation of the black hole. For the torus, a/M = 0.9375, the analytic inner edge is at 6 and the initial pressure peaks at 12. |
| `orbits`, `t/T`, `steps`, `seconds` | T is the reference orbital period **at the pressure maximum**, about 267.08 GM/c³. T/8 is one eighth of that period and T/2 half a period. The gas at other radii rotates at other speeds. `steps` counts the integration steps and `seconds` gives the time elapsed on the computer. |

### Complete example at half an orbit

Two 96x64 tori start from the same state. In one of them the energy added is doubled every time an inversion fails and a thermal repair is possible. The pair took 260.103 seconds. The deviations below compare the two final results.

| Region | Density | Pressure | RMS velocity, as a fraction of c | Magnetic field |
|---|---:|---:|---:|---:|
| Core | 0.0741 % | 0.1121 % | 0.000285 | 1.424 % |
| Surface | 0.1327 % | 0.2694 % | 0.001399 | 5.007 % |
| Atmosphere | 21.825 % | 30.399 % | 0.033106 | 22.580 % |

This pair at T/2 is launched separately. The two automatic tests of the magnetised torus use **48x32 and T/8**. The appendices give both branches for each trial.

## Other columns of the magnetised torus

| Display | What the number measures |
|---|---|
| `u_min`, `floors` | Lower bound of the internal energy and number of interventions to enforce it. Nominal value 1e-9, lowered to 1e-10 in the `--compare` variant. A cell can count several times, including at both stages of one timestep. |
| `repairs` | Number of impossible inversions for which the solver was able to build a physical state by raising the energy at fixed conserved mass, momentum and field. |
| `rho,W,sigma` | Three **counters**. They give the interventions of the density floor (1e-7), of the Lorentz factor ceiling W (50) and of the magnetisation ceiling σ (100). W expresses the relativistic effect of the velocity. σ = b²/ρ relates the strength of the field in the fluid frame to the mass density, in code units. |
| `floor_E/M0`, `repair_E/M0` | Killing energy brought into the region by the thermal floor and by the repair, accumulated with the integrator weights. M0 is the initial mass of the gas on the domain per radian of azimuth. Both columns express fractions of M0 c². |
| `added_E/M0`, `boundary_E/M0` | Energy variation due to all the corrections, and net energy entered through the boundaries. The budget also accounts for possible density or velocity corrections. |
| `mass_residual`, `energy_residual` | Difference that remains between the measured variation and the one explained by the corrections and the boundaries, related to M0 or M0 c². A small residual indicates that the accounting closes. |
| `div`, `peak_div` | Largest discrete magnetic divergence found at the measured vertices over the accepted steps, initial state included. In Kerr, the diagnostic concerns the field densitised by the metric. It detects whether the grid creates artificial magnetic sources. |
| `beta_ratio_max` | Initial normalisation of the magnetic loop. The maximum gas pressure divided by the maximum magnetic pressure is 100. The two maxima may be in different cells. |
| `poloidal_energy/initial` | Energy of the field in the radius-polar angle plane, related to its initial value in the measured equatorial band. At 96x64 and T/2, 0.479202 indicates that about 48 % of it remains. |
| `toroidal_energy/poloidal_initial` | Energy of the field that winds around the axis, related to the initial **poloidal** energy in the same band. At 96x64 and T/2, it reaches 5.13248 times that reference. |
| `Qtheta_median` | Median number of polar cells per estimated MRI wavelength, in the vicinity of the equator at initialisation. 0.467, 0.846 and 1.676 on the three grids. It is a resolution indicator. |
| `growth/Omega`, `peak_gain`, `max_log_error`, `q`, `seed` | In the **separate** local column test: fitted growth rate of the mode related to the rotation Ω, maximum amplification observed, maximum deviation in logarithm from the prediction, imposed shear and initial amplitude. At 128 cells the rate is 0.74925 against 0.75 expected. |

### What actually makes the S7 torus test fail

- The modulus of the mass and energy residuals and the maximum divergence must each stay under 1e-10 in their respective units. The regional counters must recover the global counters. When the limits on ρ, W and σ are inactive, the sum of the regional thermal energies must recover the added energy to within 1e-12 M0 c².
- In the paired simulations, the relative density and pressure deviations in the core must each stay under 1 %, and the RMS velocity deviation under 0.001 c. On the CTest driver, the core must count zero thermal floors and zero repairs. The repairs must deposit energy both at the surface and in the atmosphere, and the relative atmospheric density deviation between the two branches must exceed 1e-5.
- The computation requires a positive initial poloidal energy and a finite final ratio. **The percentage field deviation in the core, the compared atmospheric density at T/2 and Q_θ are published as diagnostics.** The code applies no global MRI acceptance ceiling to them. [Conditions executed](../grmhd/tests_s7_loop.cpp)

## How to read the other tests of the campaign

| Tests | Quantities and properties checked |
|---|---|
| S0/S1, geometry and consolidation | Grid, coordinate changes, metric and inverse, determinant, derivatives and Christoffel symbols, regularity at the horizon and near the axis, trajectories and invariants of the geodesics. |
| S2, hydrodynamic recovery | Round trip of the densities, energies and velocities. D is the conserved density, S_i the momentum, τ the conserved energy excluding rest mass. The test compares independent identities, measures the loss of precision for cold gas and checks the rejection of impossible states. |
| S3, hydrodynamic evolution in flat space | Fluxes, wave speeds and causality, conservation of mass and energy, shocks, acoustic propagation, L1/L2/Linf errors, order of convergence, relativistic symmetries, floors, step retries and cancellations, vacuum formation, HDF5 writing and re-reading. |
| S4, Bondi-Michel accretion and counter-test | Sonic radius, mass accretion rate Mdot, transit time of the gas, Bernoulli integral, normalisation of the four-velocity. Drifts of ρ, p and of the radial velocity u^r, maximum deviation of the rate from its reference and radial dispersion of the rate, final measurements and worst sampled measurements, mass budget, minima, counters and orders. The counter-test removes one contribution from the momentum source. |
| S4, hydrodynamic torus and counter-test | Initial Euler equilibrium, rotation parameter, radius and angle of the pressure maximum, displacement of the peak, density and pressure errors in the core then at the surface, radial and polar RMS motions, boundary fluxes, injected mass and recovery failures. The counter-test weakens the centrifugal contribution. |
| S5, magnetised conversions | Number of cases, B=0 limit, weak field, deviations of the conserved variables, of the fluxes and of the primitives from an independent reference, extreme magnetisation, iterations, cold states and unphysical rejections. |
| S5, induction, shocks and waves | Error of the transported field, divergence with and without constrained transport, deviation from the motionless profile, density error of the shocks, density, total pressure, velocity and field of the plateaux. Alfven wave, entropy of the rarefactions and deviations between grids. |
| S5, Kerr | Deviation of the fluxes from the independent tensor computation. Drift of a stationary magnetised atmosphere in Schwarzschild over three grids and maximum divergence. |
| S6, limits and ring | Lorentz factor and magnetisation after capping, momentum error after repair, counters, polar parity, mass budget and divergence. On the ring, transport across the periodic junction, global error and error near the joint. |

In the outputs, an L1 error aggregates the absolute deviations, an L2 gives more weight to the large deviations and an Linf retains the largest. RMS means root mean square. The weightings and normalisations depend on the test. `err` and `tol` denote the measured error and the threshold of the check that appears on the line. `1e-6` reads "one millionth". A counter-test succeeds when the diagnostic detects the introduced defect.

To review the numbers during a new campaign, from the terminal configured for the CPU build:

~~~powershell
ctest --test-dir build/mhd-cpu -V
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.5 --repair-control
~~~

The build settings and the detailed definitions of the other criteria are to be found in the [Bondi-Michel measurements](S4_BONDI_MICHEL.md), the [hydrodynamic torus](S4_FISHBONE_MONCRIEF.md) and the [magnetised campaign](S5_S7_VALIDATION.md).

## Appendix A - outputs of the 18 automatic tests

The blocks follow the CTest numbering. Each block contains the output of its executable.

### 1. grmhd_s1

CTest time:  s. Test passed.

~~~text
=====================================================================
  GRMHD S0-S1 : MKS grid + Kerr-Schild metric
=====================================================================
  [OK  ] T1 metric inverse  g*ginv = I                   err = 4.478e-16  (tol 1.0e-10)
  [OK  ] T2 sqrt(-g) vs Sigma*sin(theta)                 err = 6.042e-16  (tol 1.0e-12)
  [OK  ] T3 metric compatibility  grad_g = 0             err = 8.468e-16  (tol 1.0e-07)
  [OK  ] T4 symmetry Gamma^l_{mu nu} = Gamma^l_{nu mu}   err = 0.000e+00  (tol 1.0e-14)
  [OK  ] T5 stationary + axisymmetric (d_t g = d_phi g = 0)  err = 0.000e+00  (tol 1.0e-16)
  [OK  ] T6 KS regular at the horizon (finite components)  err = 0.000e+00  (tol 1.0e-15)
       (for contrast: in Boyer-Lindquist, g_rr ~ 4.00e+300 at r+)
  [OK  ] T8a conservation of p_t (Killing d_t) along the geodesics  err = 2.983e-13  (tol 1.0e-08)
  [OK  ] T8b conservation of p_phi (Killing d_phi)       err = 2.844e-11  (tol 1.0e-08)
  [OK  ] T8c null character g_munu p^mu p^nu = 0 preserved  err = 5.596e-13  (tol 1.0e-08)
  [OK  ] T7a round trip r <-> x1                         err = 4.263e-16  (tol 1.0e-14)
  [OK  ] T7b round trip theta <-> x2                     err = 1.665e-16  (tol 1.0e-12)
  [OK  ] T7c Jacobian dr/dx1 vs finite differences       err = 2.047e-10  (tol 1.0e-08)
  [OK  ] T7d Jacobian dtheta/dx2 vs finite differences   err = 1.036e-10  (tol 1.0e-08)
  [OK  ] T7e theta mesh monotone (dtheta/dx2 > 0)        err = 0.000e+00  (tol 1.0e-15)
  [OK  ] S0 MKS grid (bounds, valid theta, indexing)     err = 0.000e+00  (tol 1.0e-15)
       (r_inner = 1.1895, r+ = 1.4359  -> boundary INSIDE the horizon)

  H1 -- failure contract of christoffel()
  [OK  ] H1a valid KS point -> success                  
  [OK  ] H1b Gamma non-trivial at a valid point         
       (ring singularity (r=0, th=pi/2) : FAILURE reported)
       (r not finite (NaN) : FAILURE reported)
       (r infinite : FAILURE reported)
  [OK  ] H1c no invalid input returns finite noise      
  [OK  ] H1d Gamma reset to zero when the failure is reported 
  [OK  ] H1e the failure path is REALLY reachable       

  H2 -- domain of the Kerr parameters
  [OK  ] H2a admissible cases accepted (r+ + r- = 2M, r+ r- = a^2) 
       (extremal a=M : r+ = 1, r- = 1)
  [OK  ] H2b extremal case |a|=M supported, r+ = r- = M 
  [OK  ] H2c M<=0 or |a|>M explicitly rejected          
  [OK  ] H2d outside the domain -> NaN, not a plausible horizon 
---------------------------------------------------------------------
  ALL TESTS PASS -- S0/S1 validated, S2 can start.
=====================================================================
~~~

### 2. grmhd_s1_consolidation

CTest time:  s. Test passed.

~~~text
=====================================================================
  S1 CONSOLIDATION: differentiation scheme + KS <-> BL crossing
=====================================================================

  BLOCK A -- verification of the differentiation scheme
  [OK  ] A1a d_r g: finite differences vs complex step         err = 7.616e-11  (tol 1.0e-08)
  [OK  ] A1b d_th g: finite differences vs complex step        err = 1.577e-10  (tol 1.0e-08)
       sweep of the step h (derivative d_r g, spin 0.9, r=4, th=1):
         h = 1e-02  ->  err = 8.395e-08
         h = 1e-03  ->  err = 8.394e-10
         h = 1e-04  ->  err = 8.524e-12
         h = 1e-05  ->  err = 3.786e-11
         h = 1e-06  ->  err = 8.227e-11
         h = 1e-07  ->  err = 5.839e-10
         h = 1e-08  ->  err = 9.265e-09
         h = 1e-09  ->  err = 8.274e-08
         h = 1e-10  ->  err = 3.756e-07
         h = 1e-11  ->  err = 2.596e-06
         h = 1e-12  ->  err = 2.135e-04
       empirical optimum: h = 1e-04 (err 8.52e-12); production h = 1e-6
  [OK  ] A2 production h inside the plateau of the sweep       err = 9.651e+00  (tol 1.0e+03)
  [OK  ] A3a g(-theta) == g(theta): no reflection at the axis  err = 0.000e+00  (tol 1.0e-15)
       d_th g near the axis -- three normalisations:
         theta      |err| abs    rel/|d_th g|   rel/max|g|     max|d_th g_ref|
         1e-07      3.515e-10    1.046e-04      2.091e-11      3.362e-06
         1e-06      9.948e-11    2.959e-06      5.918e-12      3.362e-05
         1e-05      3.744e-10    1.114e-06      2.227e-11      3.362e-04
         1e-04      1.921e-10    5.714e-08      1.143e-11      3.362e-03
         1e-03      5.623e-10    1.673e-08      3.345e-11      3.362e-02
         1e-02      4.825e-10    1.435e-09      2.870e-11      3.362e-01
         1e-01      5.667e-10    1.696e-10      3.373e-11      3.341e+00
  [OK  ] A3b ABSOLUTE error of d_th g bounded up to the axis   err = 5.667e-10  (tol 1.0e-07)
  [OK  ] A3c error relative to max|g| (non-vanishing scale)    err = 3.373e-11  (tol 1.0e-09)
       relative error on the Christoffel symbols near the axis:
         theta = 1e-05     err_rel(Gamma) = 6.202e-13   (max|Gamma| = 1.000e+05)
         theta = 1e-04     err_rel(Gamma) = 6.183e-13   (max|Gamma| = 1.000e+04)
         theta = 1e-03     err_rel(Gamma) = 7.077e-13   (max|Gamma| = 1.000e+03)
         theta = 1e-02     err_rel(Gamma) = 2.199e-12   (max|Gamma| = 1.000e+02)
         theta = 1e-01     err_rel(Gamma) = 6.050e-12   (max|Gamma| = 9.969e+00)
         theta = 5e-01     err_rel(Gamma) = 2.876e-11   (max|Gamma| = 2.120e+00)
  [OK  ] A3d Christoffels: relative error bounded up to 1e-5 rad  err = 2.876e-11  (tol 1.0e-08)

  BLOCK B -- cross validation against the Boyer-Lindquist oracle
       comparison KS (Christoffels) vs BL (bhsim Hamiltonian):
         a=0    equatorial        r: 1.329e-14  th: 0.000e+00  p^r: 2.796e-13  | Carter(BL) 0.00e+00
         a=0.5  inclined          r: 1.577e-13  th: 2.418e-13  p^r: 3.281e-12  | Carter(BL) 3.19e-15
         a=0.9  equatorial        r: 6.043e-14  th: 0.000e+00  p^r: 1.123e-13  | Carter(BL) 0.00e+00
         a=0.9  inclined          r: 1.530e-12  th: 6.692e-13  p^r: 3.705e-12  | Carter(BL) 3.38e-15
         a=0.998 near horizon     r: 4.095e-14  th: 0.000e+00  p^r: 3.620e-13  | Carter(BL) 0.00e+00
  [OK  ] B1a agreement KS vs BL on (r, theta) at lambda=20     err = 1.530e-12  (tol 1.0e-06)
  [OK  ] B1b KS invariants (E, Lz, nullity) along the path     err = 4.550e-11  (tol 1.0e-08)
  [OK  ] B1c Carter conserved on the BL side (oracle sanity)   err = 3.385e-15  (tol 1.0e-08)
       convergence of the KS<->BL discrepancy (lambda_final = 10 fixed):
         dl = 0.80000  discrepancy = 8.033e-08
         dl = 0.40000  discrepancy = 4.875e-09   order = +4.04 (truncation regime)
         dl = 0.20000  discrepancy = 3.156e-10   order = +3.95 (floor reached)
         dl = 0.10000  discrepancy = 2.724e-11   order = +3.53 (floor reached)
         dl = 0.05000  discrepancy = 4.088e-12   order = +2.74 (floor reached)
         dl = 0.02500  discrepancy = 1.040e-12   order = +1.97 (floor reached)
         dl = 0.01250  discrepancy = 1.444e-12   order = -0.47 (floor reached)
  [OK  ] B2a measurement performed in the truncation regime    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] B2b observed convergence order >= 3                   err = 0.000e+00  (tol 1.0e-15)
       (max order observed away from the floor: 4.04; the final plateau
        at ~1e-12 comes from the differentiation floor of the
        Christoffel symbols, which is expected and not a failure)
---------------------------------------------------------------------
  S1 CONSOLIDATION VALIDATED -- the geometry is locked, S2 can start.
=====================================================================
~~~

### 3. grmhd_s2

CTest time:  s. Test passed.

~~~text
=====================================================================
  S2: primitives <-> conserved, PURE RELATIVISTIC HYDRODYNAMICS
       (no magnetic field at this stage)
=====================================================================

  BLOCK A -- massive round trip and conditioning
       round trip P->U->P per regime (20000 cases each):
         regime                             err rho    err u      err v      iters  algo.fail cond.
         low v         (W-1 ~ 1e-8..1e-4)   4.19e-16   8.82e-03   2.65e-15   9      0       0
         mildly rel.   (W 1.01..2)          2.93e-15   2.46e-02   3.57e-15   58     0       0
         relativistic  (W 2..20)            2.34e-13   1.76e+00   1.96e-13   63     0       25
         ultrarel.     (W 20..1000)         5.22e-10   9.32e+02   5.14e-10   61     0       645
         cold          (u/rho ~ 1e-10)      1.10e-12   8.37e+02   1.04e-12   79     0       2089
         hot           (u/rho >> 1)         1.77e-12   3.55e-12   1.69e-12   22     0       0
  [OK  ] A1 round trip: rho and velocity over all regimes        err = 5.216e-10  (tol 1.0e-09)
  [OK  ] A2a NO algorithmic failure (bracket/convergence)        0 algorithmic failure
       -> 2759 cases flagged 'coldAtMachinePrecision': NON-FATAL success
          (converged=true, failure=None, u=0 = best representable
          state). Tallied so that S3 can decide its floor policy
          knowingly.
       conditioning of u: err(u) against W and u/rho:
         W            u/rho          err rel u    digits lost
         1            1e-08          6.80e-10     ~9.2 digits remaining
         1            1e-04          3.34e-13     ~12.5 digits remaining
         1            1e-01          6.94e-16     ~15.2 digits remaining
         1            1e+00          2.22e-16     ~15.7 digits remaining
         1            1e+03          1.14e-16     ~15.9 digits remaining
         1.1          1e-08          1.23e-08     ~7.9 digits remaining
         1.1          1e-04          8.91e-13     ~12.1 digits remaining
         1.1          1e-01          1.11e-15     ~15.0 digits remaining
         1.1          1e+00          2.22e-16     ~15.7 digits remaining
         1.1          1e+03          0.00e+00     ~16.0 digits remaining
         10           1e-08          1.22e-06     ~5.9 digits remaining
         10           1e-04          4.35e-12     ~11.4 digits remaining
         10           1e-01          5.13e-14     ~13.3 digits remaining
         10           1e+00          1.55e-14     ~13.8 digits remaining
         10           1e+03          5.50e-14     ~13.3 digits remaining
         100          1e-08          2.12e-04     ~3.7 digits remaining
         100          1e-04          1.71e-08     ~7.8 digits remaining
         100          1e-01          5.80e-12     ~11.2 digits remaining
         100          1e+00          5.96e-12     ~11.2 digits remaining
         100          1e+03          1.00e-12     ~12.0 digits remaining
  [OK  ] A3 err(u) in the well-conditioned regime (u/rho>=1e-4, W<=10)  err = 4.350e-12  (tol 1.0e-10)
       -> BADLY CONDITIONED DOMAIN DOCUMENTED (not masked): very cold
          fluid (u/rho <~ 1e-8) at high W. Inherent to the conservative
          formulation (u = difference of large terms), not a bug.

  BLOCK B -- INDEPENDENT oracles
  [OK  ] B1a identity  D = rho W                                 err = 4.258e-16  (tol 1.0e-12)
  [OK  ] B1b identity  S_i = rho h W utilde_i                    err = 4.483e-15  (tol 1.0e-10)
  [OK  ] B1c identity  tau = rho h W^2 - p - D                   err = 5.766e-14  (tol 1.0e-09)
  [OK  ] B1d consistency of the reported Lorentz factor          err = 3.517e-16  (tol 1.0e-14)
  [OK  ] B2a fluid at rest: D=rho, tau=u (closed form)           err = 0.000e+00  (tol 1.0e-12)
  [OK  ] B2b cold fluid: explicit algebraic inversion            err = 1.660e-11  (tol 1.0e-09)
       5000 cases compared with the long double reference (pure bisection,
       naive algebra kept for independence)
  [OK  ] B3a rho vs long double reference                        err = 2.770e-12  (tol 1.0e-11)
  [OK  ] B3c W   vs long double reference                        err = 2.770e-12  (tol 1.0e-11)
  [OK  ] B3b u: discrepancy / predicted conditioning bound       err = 5.251e+00  (tol 5.0e+01)
       -> max observed/predicted ratio = 5.25  (bound 1/2*eps*(kappa+2W^2))
          0 cases at kappa > 1e10 (u below the numerical floor of the
          conservative representation), max discrepancy on u = 0.00e+00

  BLOCK C -- physical limits and robustness
       Newtonian limit: tau vs (u + 1/2 rho v^2):
         v = 1e-04     tau = 1.005000e-06  newtonian = 1.005000e-06  diff/v^2 = 1.668
         v = 1e-03     tau = 1.500002e-06  newtonian = 1.500000e-06  diff/v^2 = 1.528
         v = 1e-02     tau = 5.100642e-05  newtonian = 5.100000e-05  diff/v^2 = 1.258
  [OK  ] C1 Newtonian limit: discrepancy of order v^2 (bounded ratio)  err = 1.668e+00  (tol 5.0e+00)
       rejection of the inadmissible conserved states:
         negative density D<0             -> REJECTED (D <= 0)
         momentum > energy (|S|>E)        -> REJECTED (E <= |S| (inadmissible conserved state))
         NaN input                        -> REJECTED (non-finite input (NaN/Inf))
         insufficient energy              -> REJECTED (result outside the physical domain)
  [OK  ] C2 all inadmissible states are rejected, not repaired   
       admissibility boundary: 36 cases, 36 converged, 35 max iterations, max residual 1.33e-08
  [OK  ] C3a no unphysical state returned near the boundary      
  [OK  ] C3b convergence over the whole tested boundary          

  BLOCK D -- conditioning diagnostic (cold at machine precision)
       U(u=0) vs U(u=delta): from which delta onwards do the conserved
       states become IDENTICAL in double?
         W        delta/rho    dD (ulp)       dS (ulp)       dtau (ulp)
         10       1e-12        0.0            9335.0         9359.0
         10       1e-14        0.0            93.0           94.0
         10       1e-16        0.0            1.0            1.0
         10       1e-18        0.0            0.0            0.0
         10       1e-20        0.0            0.0            0.0
         100      1e-12        0.0            7330.0         7330.0
         100      1e-14        0.0            73.0           73.0
         100      1e-16        0.0            1.0            2.0
         100      1e-18        0.0            0.0            0.0
         100      1e-20        0.0            0.0            0.0
  [OK  ] D1 existence of a strictly indistinguishable domain     states with u>0 give a U bitwise identical to u=0
       -> CONCLUSION: for delta/rho <= 1e-18 (in the tested range),
          U(u=delta) is BITWISE identical to U(u=0). The distinction is
          therefore MATHEMATICALLY IMPOSSIBLE after conversion to
          double: it is not a limit of our inversion. The recovery
          returns u=0 (the best representable state) and sets
          coldAtMachinePrecision so that S3 knows.
  [OK  ] D2a hot fluid: flag NOT set                             
  [OK  ] D2b cold fluid: success + negligible u + flag + failure=None  
  [OK  ] D2c state below the threshold: non-fatal success, reported  
       -> the flag is a DIAGNOSTIC, not a failure: converged=true,
          failure=None. S3 will be able to count these cells and decide.
---------------------------------------------------------------------
  145036 cases tested in total.
  S2 VALIDATED -- robust hydro inversion, S3 can start.
=====================================================================
~~~

### 4. grmhd_s3

CTest time:  s. Test passed.

~~~text
=====================================================================
  S3 : 1D SRHD solver in flat space (Minkowski)
=====================================================================

  A -- physical fluxes (before any reconstruction)
  [OK  ] A1 fluid at rest: F = (0, p, 0, 0, 0)                 err = 0.000e+00  (tol 1.0e-15)
  [OK  ] A2 advection: F_D = D v exactly                       err = 1.654e-16  (tol 1.0e-15)
  [OK  ] A3 transverse: F_{S_y} = S_y v^x (no off-diagonal p)  err = 0.000e+00  (tol 1.0e-15)
  [OK  ] A4 identity F_tau: (tau+p)v == S^x - D v^x            err = 7.243e-16  (tol 1.0e-13)
       Newtonian limit of the momentum flux:
         v = 1e-03     F_Sx = 6.76668343e-05  newtonian = 6.76666667e-05  discrepancy/v^2 = 2.478
         v = 1e-02     F_Sx = 1.66693336e-04  newtonian = 1.66666667e-04  discrepancy/v^2 = 1.600
         v = 1e-01     F_Sx = 1.01693603e-02  newtonian = 1.00666667e-02  discrepancy/v^2 = 1.020
  [OK  ] A5 Newtonian limit: discrepancy of order v^2 (bounded ratio)  err = 2.478e+00  (tol 5.0e+01)

  B -- relativistic characteristic speeds
  [OK  ] B1 v->0: lambda_pm = +/- c_s                          err = 0.000e+00  (tol 1.0e-14)
  [OK  ] B2 c_s->0: pure advection (lambda = v)                err = 1.110e-16  (tol 1.0e-15)
  [OK  ] B3 no transverse == relativistic addition (algebraic oracle)  err = 3.331e-16  (tol 1.0e-13)
       causality verified on 1815 states (with transverse velocity)
  [OK  ] B4 |lambda| < 1 everywhere (causality)                
       counter-example (vx=0.9, vt=0.3, c_s=0.5752):
         naive v+c_s = 1.4752  (SUPERLUMINAL!)   |  correct lambda+ = 0.9613

  C -- HLLE Riemann solver in isolation
  [OK  ] C1 consistency: F_HLLE(U,U) == F_phys(U)              err = 2.617e-16  (tol 1.0e-15)
  [OK  ] C2 supersonic to the right: flux = exact left upwind  err = 0.000e+00  (tol 1.0e-15)
  [OK  ] C3 mirror symmetry of the fluxes                      err = 0.000e+00  (tol 1.0e-13)
  [OK  ] C4 finite flux in extreme relativistic regimes        

  D -- discrete global conservation and the contract on U
       periodic domain, 76 steps: dSum(D)=2.198e-16 dSum(Sx)=2.961e-15 dSum(tau)=8.544e-16
       floors: rho=0 u=0 | coldAtMachinePrec=0 | recoveryFail=0
  [OK  ] D1 conservation of sum(D) (periodic)                  err = 2.198e-16  (tol 1.0e-12)
  [OK  ] D2 conservation of sum(tau) (periodic)                err = 8.544e-16  (tol 1.0e-12)
  [OK  ] D3 no floor needed on a smooth problem                
  [OK  ] D4 no recovery failure                                
  [OK  ] D5 no reconstruction fallback (instrumented)          
  [OK  ] D6 no U<-P resynchronisation (the scheme stays conservative)  
       reconstructionFallbacks=0  conservativeResyncs=0
  [OK  ] D7a no resynchronisation on a healthy problem         
  [OK  ] D7b a zero-duration step leaves U bitwise identical   
  [OK  ] D7c no recovery failure (Abort policy active)         

  D8/D9/D10 -- failure paths GENUINELY forced
  [OK  ] D8a a healthy step succeeds before injection          
  [OK  ] D8b the step is reported as failed                    
  [OK  ] D8c the time has NOT advanced                         
  [OK  ] D8d state intact (early failure, stage 1 -- NOT discriminating)  
  [OK  ] D8e the failure is tallied (rejected telemetry)       
  [OK  ] D8e2 'accepted' counters restored by the rollback     
  [OK  ] D8f no non-conservative resynchronisation under Abort  
       Abort: failure='E <= |S| (inadmissible conserved state)' cell=9 stage=1 | t unchanged=0.0062500000000000003
  [OK  ] D8g advanceTo stops immediately and does not advance the time  
  [OK  ] D8h0 control: a healthy step does modify the state    
  [OK  ] D8h1 the failure is indeed detected at STAGE 2        
  [OK  ] D8h2 the time has not advanced                        
  [OK  ] D8h3 U restored identically (bitwise)                 
  [OK  ] D8h4 P restored identically (bitwise)                 
       Rollback stage 2: max|dU|=0.000e+00  max|dP|=0.000e+00  t unchanged=0.0062500000000000003
  [OK  ] D11a control: the injection does produce floors at stage 1  
  [OK  ] D11b failure correctly reported at stage 2            
  [OK  ] D11c the time has not advanced                        
  [OK  ] D11d state restored identically                       
  [OK  ] D11e 'accepted' diagnostics restored by the rollback  
  [OK  ] D11f the rejected attempt is counted                  
  [OK  ] D11g the stage 1 floors are kept in the telemetry     
  [OK  ] D11h the recovery failure is in the telemetry, not in 'accepted'  
       Accepted: floors=20 recFail=0 | Rejected: steps=1 floors=1 recFail=1
  [OK  ] D9a under Fallback, the step carries on               
  [OK  ] D9b the time has advanced                             
  [OK  ] D9c the failure is counted                            
  [OK  ] D9d the non-conservation is tallied                   
       Fallback : recoveryFailures=3  conservativeResyncs=2  t=0.0125
  [OK  ] D10a the solver was indeed failed before reinitialisation  
  [OK  ] D10b initialize() resets ok_ to true                  
  [OK  ] D10c initialize() resets the counters to zero         
  [OK  ] D10c2 initialize() resets the rejected telemetry to zero  
  [OK  ] D10d initialize() resets the time to zero             
  [OK  ] D10e the reinitialised solver advances normally       

  E -- convergence on a SMOOTH solution
       advection of a smooth perturbation (v=0.20, t=0.50, amp=1e-03):
         nx     L1           L2           Linf         L1 order
         50     1.4917e-06   2.2745e-06   7.9709e-06      -  0.00
         100    3.6946e-07   6.4104e-07   2.5714e-06   2.01
         200    8.5536e-08   1.7760e-07   8.9268e-07   2.11
         400    2.0253e-08   5.0471e-08   3.1124e-07   2.08
  [OK  ] E1 measurement performed above the rounding floor     
  [OK  ] E2 PLM+SSPRK2 convergence order >= 1.7                err = 0.000e+00  (tol 1.0e-15)
       -> max order observed: 2.11 (expected ~2 for PLM/MC on a smooth solution;
          the limiter clips the extrema, which slightly degrades the order)

  F -- shock tubes vs the EXACT Riemann oracle
       verification of the jump relations of the oracle (RH):
         p_post=2        Vs=0.780642 Ws^2=2.560e+00  RH: mass 2.84e-16  momentum 2.22e-16  energy 3.16e-16
         p_post=10       Vs=0.936353 Ws^2=8.114e+00  RH: mass 9.49e-16  momentum 1.78e-16  energy 5.69e-16
         p_post=1000     Vs=0.999393 Ws^2=8.245e+02  RH: mass 2.41e-11  momentum 8.27e-12  energy 8.37e-12
  [OK  ] F0 oracle: Rankine-Hugoniot relations verified        err = 2.408e-11  (tol 1.0e-10)
       convergence of the RK4 quadrature towards the CLOSED form:
         N        |v_RK4 - v_close| ordre
         250      2.0322e-12         -  0.00
         500      1.2779e-13       3.99
         1000     9.2149e-15       3.79
         2000     1.5543e-15       2.57
         4000     5.5511e-15       -1.84
         8000     1.6653e-15       1.74
       -> v (closed form) = 0.7139902662905926
  [OK  ] F0b the quadrature converges to the closed form (order >= 3)  
          max order observed: 3.99 - the CLOSED form is therefore the
          exact limit of the integration; it is the one the solver uses,
          with no residual quadrature error.
       -> p* = 1.447685806366694e+00   v* = 7.139902528724025e-01   (residual 0.00e+00, 54 iterations)
  [OK  ] F0c the velocity guard of the oracle never triggered  0 triggers
       shock tubes, comparison with the EXACT oracle:
         MM1 moderate shock     nx=800  t=0.35 CFL=0.40 | L1: rho 1.823e-02  p 7.218e-03  v 1.616e-03
           p*=1.447686e+00 v*=7.139903e-01 | steps=649 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=yes
           -> L1(rho) decreasing with the resolution: YES
         MM2 strong blast       nx=800  t=0.35 CFL=0.40 | L1: rho 7.792e-02  p 6.008e-01  v 6.480e-03
           p*=1.859708e+01 v*=9.604096e-01 | steps=698 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=yes
           -> L1(rho) decreasing with the resolution: YES
         MM3 with initial v     nx=800  t=0.30 CFL=0.40 | L1: rho 9.380e-03  p 6.159e-03  v 6.339e-04
           p*=6.259321e+00 v*=-1.976005e-01 | steps=485 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=yes
           -> L1(rho) decreasing with the resolution: YES
  [OK  ] F1 shock tubes: finite and decreasing errors          
  [OK  ] F2 no recovery failure on the tubes                   
  [OK  ] F2b every solver finishes without abandoning          
       -> total over all tubes/resolutions: floors=0  reconFallbacks=0  Uresyncs=0
         PCM (1st order)        nx=400  t=0.35 CFL=0.40 | L1: rho 1.797e-01  p 1.450e-01  v 1.977e-02
           p*=1.447686e+00 v*=7.139903e-01 | steps=324 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=yes
         PLM/MC (2nd order)     nx=400  t=0.35 CFL=0.40 | L1: rho 3.252e-02  p 1.435e-02  v 3.243e-03
           p*=1.447686e+00 v*=7.139903e-01 | steps=325 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=yes
  [OK  ] F3 1st order mode available and stable                
  [OK  ] F4 PLM more accurate than PCM (L1 rho)                
       -> L1(rho) : PCM 1.7965e-01  vs  PLM 3.2523e-02  (gain x5.52)

  G -- invariance under a Lorentz boost
       invariance of the fluid scalars under a boost:
         v_boost=0.00  W=1.0000  err(rho)=0.00e+00 err(u)=1.31e-16 |u.u+1|=0.00e+00
         v_boost=0.30  W=1.0483  err(rho)=0.00e+00 err(u)=1.31e-16 |u.u+1|=1.11e-16
         v_boost=0.70  W=1.4003  err(rho)=0.00e+00 err(u)=0.00e+00 |u.u+1|=0.00e+00
         v_boost=0.95  W=3.2026  err(rho)=1.78e-15 err(u)=5.75e-15 |u.u+1|=0.00e+00
         v_boost=0.99  W=7.0888  err(rho)=2.84e-15 err(u)=6.92e-15 |u.u+1|=0.00e+00
  [OK  ] G1 rho invariant under a boost (scalar)               err = 2.842e-15  (tol 1.0e-12)
  [OK  ] G2 u invariant under a boost (scalar)                 err = 6.923e-15  (tol 1.0e-10)
  [OK  ] G3 normalisation u^mu u_mu = -1                       err = 1.110e-16  (tol 1.0e-13)
         boost of the problem (vb=0.40): p* invariant to 0.00e+00,
           v* follows the relativistic addition to 1.11e-16
  [OK  ] G4a p* invariant under a boost of the problem         err = 0.000e+00  (tol 1.0e-09)
  [OK  ] G4b v* follows the relativistic addition              err = 1.110e-16  (tol 1.0e-09)

  H -- serialisation HDF5
  [OK  ] H1 HDF5 write                                         
  [OK  ] H2 HDF5 read back                                     
  [OK  ] H3 consistent dimensions                              
  [OK  ] H4 round trip of ALL the datasets (RHO,UU,U1,U2,U3,x)  err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H5 time serialised                                    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H6 gamma serialised                                   err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H7 provenance attributes preserved                    
       -> bhsim_stage='S3-SRHD-flat'  metric='minkowski-cartesian-1d'
          absent_fields='B1,B2,B3 (no magnetic field before S5); a,lapse,shift,FMKS grid (flat space, no curved metric)'
       -> NAMES/CONVENTIONS preparing for iharm (prims/RHO, UU, U1..U3),
          which is NOT a complete iharm snapshot compatibility:
          B1..B3, the FMKS metric/grid and the spin are missing, and the
          geometry is 1D Cartesian. These gaps are declared in the file
          itself, not only in the documentation.

  I -- domain of the Riemann oracle (vacuum)
  [OK  ] I1 vacuum criterion -> Newtonian limit of Toro        err = 8.333e-07  (tol 1.0e-06)
  [OK  ] I2 below the threshold: solved, v*=0, p* decreasing towards 0  
       (symmetric v_crit = 0.367649; p* at 0.99*v_crit = 1.581e-12)
  [OK  ] I3a vacuum formation detected by the criterion        
  [OK  ] I3b the oracle refuses to solve (ok=false)            
  [OK  ] I3c explicit cause = VacuumFormed                     
  [OK  ] I4 invalid inputs -> InvalidInput                     

  J -- symmetry of the oracle (signed mass flux)
  [OK  ] J1 every symmetric collision is solved                
  [OK  ] J2 symmetric collision -> v* = 0 and rho*_L = rho*_R  err = 0.000e+00  (tol 1.0e-12)
  [OK  ] J3 shock branch: left/right mirror symmetry           err = 0.000e+00  (tol 1.0e-14)
  [OK  ] J4 MM1/MM2 unchanged vs the published values          err = 1.365e-05  (tol 1.0e-04)

  K -- convergence on an ACOUSTIC MODE
  [OK  ] K0 relativistic sound speed (c_s > 0.4 c)             
  [OK  ] K1 the wave has propagated (vs a motionless profile)  
       (L1 vs the acoustic solution = 1.068e-10; vs a motionless profile = 7.484e-07)
       N= 32 ->  64 : L1 = 6.7562e-09 -> 1.7994e-09   ordre = 1.909
       N= 64 -> 128 : L1 = 1.7994e-09 -> 4.4232e-10   ordre = 2.024
       N=128 -> 256 : L1 = 4.4232e-10 -> 1.0677e-10   ordre = 2.051
  [OK  ] K2 order >= 1.8 on ALL the refinements (acoustic mode)  
  [OK  ] K3 no characteristic clamp on the acoustic wave       
       (diagnostic: analytic c_s = 0.5163977795, solver lambda+ = 0.5163977795, diff = 0.00e+00)

  L -- the guards did not act
       cs2Clamped=0 discNegative=0 denomDegenerate=0 lambdaClamped=0
  [OK  ] L1 no guard of characteristicSpeeds acted             
       rarefaction clamp of the oracle: 0
  [OK  ] L2 no velocity clamp in the rarefaction oracle        
---------------------------------------------------------------------
  91 tests executed.
  S3 VALIDATED -- reference SRHD solver established.
=====================================================================
~~~

### 5. grmhd_s4_bondi

CTest time:  s. Test passed.

~~~text
Michel: Mdot=2.01061930e+02 transit=1.13911270e+02 Bernoulli_err=2.22044605e-16 norm_err=6.66133815e-16 Mdot_err=2.22044605e-16
full N=128 t=5.00000000e+02 steps=8700 cells_measured=128
  final L1(rho,p,ur)=2.35154716e-04,3.93136352e-04,6.48647794e-05 Mdot_Linf=5.80956424e-03 Mdot_spread=5.85267519e-03
  peak  L1(rho,p,ur)=2.35313598e-04,3.93353791e-04,6.50003650e-05 Mdot_Linf=5.81248559e-03 Mdot_spread=5.85283927e-03
  mass_budget=8.08601646e-15 min(rho,u)=4.50529255e-01,7.77105287e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
full N=256 t=5.00000000e+02 steps=17400 cells_measured=256
  final L1(rho,p,ur)=6.05361582e-05,1.02547032e-04,1.67700388e-05 Mdot_Linf=1.59548186e-03 Mdot_spread=1.60653053e-03
  peak  L1(rho,p,ur)=6.05755225e-05,1.02600237e-04,1.68030139e-05 Mdot_Linf=1.59620676e-03 Mdot_spread=1.60657050e-03
  mass_budget=8.11010333e-14 min(rho,u)=4.49958828e-01,7.75793653e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
full N=512 t=5.00000000e+02 steps=34800 cells_measured=512
  final L1(rho,p,ur)=1.53776987e-05,2.62379142e-05,4.26493173e-06 Mdot_Linf=4.20202533e-04 Mdot_spread=4.22998587e-04
  peak  L1(rho,p,ur)=1.53875185e-05,2.62510985e-05,4.27307379e-06 Mdot_Linf=4.20382316e-04 Mdot_spread=4.23008502e-04
  mass_budget=2.40966980e-14 min(rho,u)=4.49674427e-01,7.75139921e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
observed orders (rho,p,ur,Mdot_Linf,Mdot_spread)=1.95774124e+00,1.93874404e+00,1.95154930e+00,1.86443774e+00,1.86514782e+00
observed orders (rho,p,ur,Mdot_Linf,Mdot_spread)=1.97695750e+00,1.96656079e+00,1.97529147e+00,1.92483545e+00,1.92522365e+00
Bondi-Michel PASS
~~~

### 6. grmhd_s4_bondi_counter_control

CTest time:  s. Test passed.

~~~text
Michel: Mdot=2.01061930e+02 transit=1.13911270e+02 Bernoulli_err=2.22044605e-16 norm_err=6.66133815e-16 Mdot_err=2.22044605e-16
omitted N=256 t=5.00000000e+02 steps=17400 cells_measured=256
  final L1(rho,p,ur)=3.32798913e-02,4.44169856e-02,8.51148362e-02 Mdot_Linf=5.78595560e-02 Mdot_spread=4.55205655e-03
  peak  L1(rho,p,ur)=3.36559417e-02,4.50903903e-02,8.55621654e-02 Mdot_Linf=5.83360014e-02 Mdot_spread=4.10139619e-02
  mass_budget=5.67161934e-14 min(rho,u)=4.49958901e-01,7.75793818e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
Momentum source omission detected
~~~

### 7. grmhd_s4_torus

CTest time:  s. Test passed.

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=40x24 orbits=1 faulty=0 steps=1932 seconds=2.99351
  rho p rms_ur rms_polar 0.0274159 0.0311481 0.00446913 0.00323565
  rho p rms_ur rms_polar 0.0643641 0.0805991 0.0129376 0.0149931
  r_peak=12.2767 theta_peak=1.57082 mass_change=1.88984e-05 boundary=1.88976e-05 floor_mass=8.30775e-10 residual=2.35556e-15 floors=97914,131756 core_surface_thermal=0,45716 recovery=0
  initial_peak=12.0941,1.5708 max_peak_displacement=0.337679,2.75706e-05
N=80x48 orbits=1 faulty=0 steps=4004 seconds=20.8952
  rho p rms_ur rms_polar 0.00709545 0.00884047 0.0010025 0.000475997
  rho p rms_ur rms_polar 0.0186185 0.0190931 0.00680352 0.00772417
  r_peak=12.0978 theta_peak=1.57134 mass_change=2.31575e-05 boundary=2.31535e-05 floor_mass=4.03193e-09 residual=1.54505e-15 floors=1398602,857265 core_surface_thermal=0,225889 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=0.220503,0.000543852
N=120x72 orbits=1 faulty=0 steps=6080 seconds=67.6813
  rho p rms_ur rms_polar 0.00359517 0.00430188 0.000354277 0.000287663
  rho p rms_ur rms_polar 0.00992723 0.01031 0.00247106 0.0019361
  r_peak=11.8807 theta_peak=1.57066 mass_change=2.24364e-05 boundary=2.24286e-05 floor_mass=7.81383e-09 residual=-4.45959e-15 floors=2663052,1463983 core_surface_thermal=0,312981 recovery=0
  initial_peak=12.0081,1.5708 max_peak_displacement=0.1506,0.00014116
~~~

### 8. grmhd_s4_torus_counter_control

CTest time:  s. Test passed.

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=80x48 orbits=1 faulty=1 steps=4004 seconds=20.6622
  rho p rms_ur rms_polar 0.681398 0.77228 0.0333812 0.0087746
  rho p rms_ur rms_polar 0.693993 0.819991 0.0409946 0.0150438
  r_peak=10.2623 theta_peak=1.57737 mass_change=2.52248e-05 boundary=2.52129e-05 floor_mass=1.18787e-08 residual=3.2044e-16 floors=530750,207374 core_surface_thermal=234,156656 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=2.08236,0.00657561
~~~

### 9. grmhd_s5_magnetic

CTest time:  s. Test passed.

~~~text
cases=900 B0=180 U_err=3.68733e-16 flux_err=2.86586e-16 primitive_err=1.96798e-07 max_sigma_at_W70=4.9e+07 iterations=78 cold=0 rejected=5 no_Maxwell_shear=0.923077 weak_field_abs=6.93889e-17
~~~

### 10. grmhd_s5_ct

CTest time:  s. Test passed.

~~~text
wave nx=12 steps=2048 raw=0 L1_Bx=0.0153046 peak_div=1.9984e-14 stationary_control=0.191326
wave nx=12 steps=2048 raw=1 L1_Bx=0.0131428 peak_div=0.0626783 stationary_control=0.195368
wave nx=16 steps=64 raw=0 L1_Bx=0.00799057 peak_div=1.5099e-14 stationary_control=0.199599
wave nx=32 steps=128 raw=0 L1_Bx=0.00170015 peak_div=4.52971e-14 stationary_control=0.204846
wave nx=64 steps=256 raw=0 L1_Bx=0.000388725 peak_div=1.42109e-13 stationary_control=0.205841
~~~

### 11. grmhd_s5_shocks

CTest time:  s. Test passed.

~~~text
slow n=128 L1_jump=0.00972559
slow n=256 L1_jump=0.00505701
slow n=512 L1_jump=0.0031489
fast n=128 L1_jump=0.0569816
fast n=256 L1_jump=0.0355172
fast n=512 L1_jump=0.0215412
tube=1 n=512 rho=0.0695473 ptot=29.1125 vx=0.912068 By=0
tube=1 n=1024 rho=0.0696352 ptot=29.1867 vx=0.911737 By=0
tube=2 n=512 rho=0.240495 ptot=16.06 vx=0.850131 By=9.13221
tube=2 n=1024 rho=0.240634 ptot=16.0749 vx=0.850019 By=9.13591
~~~

### 12. grmhd_s5_fans

CTest time:  s. Test passed.

~~~text
Alfven N=128 L1=0.0111219
Alfven N=256 L1=0.00316652
Alfven N=512 L1=0.000809752
rarefaction N=256 entropy_L1=0.00508525
rarefaction N=512 entropy_L1=0.00280626
rarefaction N=1024 entropy_L1=0.00166149
problem=0 L1_By_grid_difference=0.00154525,0.000822244
rarefaction N=256 entropy_L1=0.00574692
rarefaction N=512 entropy_L1=0.0030578
rarefaction N=1024 entropy_L1=0.00161227
problem=1 L1_By_grid_difference=0.00366376,0.0019608
problem=2 L1_By_grid_difference=0.0332897,0.018311
collision N=256 rho=25.1804 ptot=280.964 vy=-0.681767
collision N=512 rho=26.4615 ptot=280.477 vy=-0.675097
collision N=1024 rho=27.6552 ptot=282.071 vy=-0.679457
problem=3 L1_By_grid_difference=0.186028,0.0768173
~~~

### 13. grmhd_s5_kerr

CTest time:  s. Test passed.

~~~text
Kerr tensor error=2.84582e-15
shell n=24 mean_sum_errors=0.000885742 div=2.99648e-14
shell n=48 mean_sum_errors=7.15729e-05 div=7.31318e-14
shell n=96 mean_sum_errors=1.04926e-05 div=2.06036e-13
~~~

### 14. grmhd_s6_limits

CTest time:  s. Test passed.

~~~text
limits W=3 sigma=20 thermal_repair_dS=3.55271e-15 sphere density=576 energy=576 sigma=0 Wcap=0 thermal_repairs=0 boundary/M=0.0635043 mass_residual=1.9525e-16 polar_parity=3.33493e-11 div=1.22671e-15
~~~

### 15. grmhd_s6_ring

CTest time:  s. Test passed.

~~~text
ring n=48 omega=0.139188 L1=0.00729194 seam_L1=0.00500145 frozen=0.251913 mass_residual=0
ring n=96 omega=0.139188 L1=0.00214513 seam_L1=0.00139758 frozen=0.253094 mass_residual=0
ring n=192 omega=0.139188 L1=0.000608687 seam_L1=0.000357279 frozen=0.253024 mass_residual=0
~~~

### 16. grmhd_s7_loop_smoke

CTest time:  s. Test passed.

~~~text
grid=48x32 beta_ratio_max=100 Qtheta_median=0.466928
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00583827
t/T=0.03125 poloidal_energy/initial=0.695493 toroidal_energy/poloidal_initial=0.0642713
t/T=0.0625 poloidal_energy/initial=0.565061 toroidal_energy/poloidal_initial=0.14196
t/T=0.09375 poloidal_energy/initial=0.487422 toroidal_energy/poloidal_initial=0.238126
t/T=0.125 poloidal_energy/initial=0.437911 toroidal_energy/poloidal_initial=0.343912
u_min=1e-9
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=2.13037e-05 paired_p_L1=2.52037e-05 paired_velocity_rms=6.31202e-06 paired_B_L2=0.000114248
surface cells=340 floors=19560 repairs=15232 floor_E/M0=6.79379e-08 repair_E/M0=4.44522e-06 paired_rho_L1=2.03036e-05 paired_p_L1=3.02186e-05 paired_velocity_rms=2.39234e-05 paired_B_L2=0.000156747
atmosphere cells=1084 floors=18196 repairs=15050 floor_E/M0=1.89381e-08 repair_E/M0=4.30441e-06 paired_rho_L1=0.000539623 paired_p_L1=0.00185524 paired_velocity_rms=0.000280242 paired_B_L2=0.000880618
div=5.50116e-14 mass_residual=1.16456e-15 energy_residual=1.84321e-17 added_E/M0=8.83651e-06 boundary_E/M0=5.13424e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=340 floors=19460 repairs=18564 floor_E/M0=3.03323e-09 repair_E/M0=4.50876e-06
atmosphere cells=1084 floors=18056 repairs=17768 floor_E/M0=9.57959e-10 repair_E/M0=4.3252e-06
div=5.53793e-14 mass_residual=8.19239e-16 energy_residual=4.06553e-17 added_E/M0=8.83795e-06 boundary_E/M0=5.1775e-09 rho,W,sigma=0,0,0
seconds=6.9191
~~~

### 17. grmhd_s7_repair_control

CTest time:  s. Test passed.

~~~text
grid=48x32 beta_ratio_max=100 Qtheta_median=0.466928
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00583827
t/T=0.03125 poloidal_energy/initial=0.695493 toroidal_energy/poloidal_initial=0.0642713
t/T=0.0625 poloidal_energy/initial=0.565061 toroidal_energy/poloidal_initial=0.14196
t/T=0.09375 poloidal_energy/initial=0.487422 toroidal_energy/poloidal_initial=0.238126
t/T=0.125 poloidal_energy/initial=0.437911 toroidal_energy/poloidal_initial=0.343912
u_min=1e-9
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=0.000178068 paired_p_L1=0.000228382 paired_velocity_rms=5.85818e-05 paired_B_L2=0.000894164
surface cells=340 floors=19560 repairs=15232 floor_E/M0=6.79379e-08 repair_E/M0=4.44522e-06 paired_rho_L1=0.000168624 paired_p_L1=0.000240392 paired_velocity_rms=0.000199306 paired_B_L2=0.00155499
atmosphere cells=1084 floors=18196 repairs=15050 floor_E/M0=1.89381e-08 repair_E/M0=4.30441e-06 paired_rho_L1=0.0043071 paired_p_L1=0.0106348 paired_velocity_rms=0.00297501 paired_B_L2=0.00926559
div=5.50116e-14 mass_residual=1.16456e-15 energy_residual=1.84321e-17 added_E/M0=8.83651e-06 boundary_E/M0=5.13424e-09 rho,W,sigma=0,0,0
repair heating x2
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=340 floors=9346 repairs=9276 floor_E/M0=5.49465e-08 repair_E/M0=4.47782e-06
atmosphere cells=1084 floors=4250 repairs=13024 floor_E/M0=2.51375e-08 repair_E/M0=4.31872e-06
div=5.57887e-14 mass_residual=4.18689e-17 energy_residual=3.13532e-17 added_E/M0=8.87663e-06 boundary_E/M0=5.01e-09 rho,W,sigma=0,0,0
seconds=7.01636
~~~

### 18. grmhd_s7_mri_column

CTest time:  s. Test passed.

~~~text
column n=32 q=1.5 seed=1e-06 peak_gain=5.70786 growth/Omega=0.697213 max_log_error=0.133156
column n=64 q=1.5 seed=1e-06 peak_gain=6.41856 growth/Omega=0.7438 max_log_error=0.0158062
column n=128 q=1.5 seed=1e-06 peak_gain=6.5081 growth/Omega=0.74925 max_log_error=0.00195276
column n=128 q=1.5 seed=1e-07 peak_gain=6.5081 growth/Omega=0.74925 max_log_error=0.00195275
column n=64 q=0 seed=1e-06 peak_gain=0.992073
~~~

## Appendix B - outputs of the additional trials cited

Each subtitle identifies the grid, the duration and the variant launched separately from CTest.

### S4 hydrodynamic torus, 80x48, four orbits

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=80x48 orbits=4 faulty=0 steps=16016 seconds=56.7907
  rho p rms_ur rms_polar 0.0127132 0.0112712 0.00115837 0.000757043
  rho p rms_ur rms_polar 0.0267761 0.0311642 0.00800842 0.00998366
  r_peak=12.1045 theta_peak=1.56868 mass_change=6.6832e-05 boundary=6.68239e-05 floor_mass=8.03221e-09 residual=-1.16716e-15 floors=1688306,1269289 core_surface_thermal=0,598189 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=0.295443,0.0105069
~~~

### S7 torus, 96x64, T/8, floor divided by ten

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.03125 poloidal_energy/initial=0.882338 toroidal_energy/poloidal_initial=0.100211
t/T=0.0625 poloidal_energy/initial=0.82903 toroidal_energy/poloidal_initial=0.282856
t/T=0.09375 poloidal_energy/initial=0.789367 toroidal_energy/poloidal_initial=0.534971
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=1.02356e-05 paired_p_L1=1.16249e-05 paired_velocity_rms=1.2593e-05 paired_B_L2=0.000123804
surface cells=1346 floors=90986 repairs=60662 floor_E/M0=2.61775e-08 repair_E/M0=6.91387e-07 paired_rho_L1=3.0352e-05 paired_p_L1=4.11591e-05 paired_velocity_rms=9.13252e-05 paired_B_L2=0.000539179
atmosphere cells=4352 floors=25802 repairs=24392 floor_E/M0=1.5375e-09 repair_E/M0=1.63401e-07 paired_rho_L1=0.0119895 paired_p_L1=0.00484608 paired_velocity_rms=0.00324601 paired_B_L2=0.00406879
div=2.13982e-13 mass_residual=-6.90853e-15 energy_residual=1.06479e-17 added_E/M0=8.82504e-07 boundary_E/M0=8.78288e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=89844 repairs=80898 floor_E/M0=3.48147e-09 repair_E/M0=7.16284e-07
atmosphere cells=4352 floors=25312 repairs=25208 floor_E/M0=1.32071e-10 repair_E/M0=1.66803e-07
div=2.11584e-13 mass_residual=-6.21052e-15 energy_residual=-3.01851e-17 added_E/M0=8.867e-07 boundary_E/M0=8.78377e-09 rho,W,sigma=0,0,0
seconds=77.4239
~~~

### S7 torus, 96x64, T/8, repair doubled

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.03125 poloidal_energy/initial=0.882338 toroidal_energy/poloidal_initial=0.100211
t/T=0.0625 poloidal_energy/initial=0.82903 toroidal_energy/poloidal_initial=0.282856
t/T=0.09375 poloidal_energy/initial=0.789367 toroidal_energy/poloidal_initial=0.534971
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=2.90461e-05 paired_p_L1=3.54107e-05 paired_velocity_rms=2.31074e-05 paired_B_L2=0.000287677
surface cells=1346 floors=90986 repairs=60662 floor_E/M0=2.61775e-08 repair_E/M0=6.91387e-07 paired_rho_L1=7.31886e-05 paired_p_L1=9.48886e-05 paired_velocity_rms=0.000166112 paired_B_L2=0.00203806
atmosphere cells=4352 floors=25802 repairs=24392 floor_E/M0=1.5375e-09 repair_E/M0=1.63401e-07 paired_rho_L1=0.021962 paired_p_L1=0.00910507 paired_velocity_rms=0.00571527 paired_B_L2=0.0216668
div=2.13982e-13 mass_residual=-6.90853e-15 energy_residual=1.06479e-17 added_E/M0=8.82504e-07 boundary_E/M0=8.78288e-09 rho,W,sigma=0,0,0
repair heating x2
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=55978 repairs=32976 floor_E/M0=3.13617e-08 repair_E/M0=6.69342e-07
atmosphere cells=4352 floors=10162 repairs=14548 floor_E/M0=3.61008e-09 repair_E/M0=1.57901e-07
div=2.13225e-13 mass_residual=-4.06081e-15 energy_residual=5.09608e-17 added_E/M0=8.62215e-07 boundary_E/M0=8.77203e-09 rho,W,sigma=0,0,0
seconds=77.3134
~~~

### S7 torus, 96x64, T/2, repair doubled

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
t/T=0.25 poloidal_energy/initial=0.652975 toroidal_energy/poloidal_initial=2.38605
t/T=0.375 poloidal_energy/initial=0.552826 toroidal_energy/poloidal_initial=3.906
t/T=0.5 poloidal_energy/initial=0.479202 toroidal_energy/poloidal_initial=5.13248
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=0.000741272 paired_p_L1=0.00112075 paired_velocity_rms=0.000284553 paired_B_L2=0.0142365
surface cells=1346 floors=488858 repairs=226956 floor_E/M0=2.53941e-07 repair_E/M0=4.5703e-06 paired_rho_L1=0.0013266 paired_p_L1=0.00269372 paired_velocity_rms=0.00139886 paired_B_L2=0.050072
atmosphere cells=4352 floors=94584 repairs=91376 floor_E/M0=6.01009e-09 repair_E/M0=1.16937e-06 paired_rho_L1=0.218254 paired_p_L1=0.303989 paired_velocity_rms=0.033106 paired_B_L2=0.225804
div=2.16757e-13 mass_residual=-8.47356e-15 energy_residual=-1.02239e-17 added_E/M0=5.99953e-06 boundary_E/M0=3.9407e-07 rho,W,sigma=55568,0,0
repair heating x2
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=346462 repairs=129732 floor_E/M0=2.7976e-07 repair_E/M0=4.68104e-06
atmosphere cells=4352 floors=21468 repairs=56886 floor_E/M0=6.71273e-09 repair_E/M0=9.93054e-07
div=2.1666e-13 mass_residual=-2.46805e-15 energy_residual=-6.26273e-18 added_E/M0=5.96066e-06 boundary_E/M0=4.81666e-07 rho,W,sigma=58218,0,0
seconds=260.103
~~~

### S7 torus, 192x128, T/32, floor divided by ten

~~~text
grid=192x128 beta_ratio_max=100 Qtheta_median=1.67643
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00592436
t/T=0.0078125 poloidal_energy/initial=0.977924 toroidal_energy/poloidal_initial=0.0206161
t/T=0.015625 poloidal_energy/initial=0.968426 toroidal_energy/poloidal_initial=0.0441163
t/T=0.0234375 poloidal_energy/initial=0.961233 toroidal_energy/poloidal_initial=0.0760748
t/T=0.03125 poloidal_energy/initial=0.955067 toroidal_energy/poloidal_initial=0.116252
u_min=1e-9
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=3.67993e-08 paired_p_L1=3.64962e-08 paired_velocity_rms=8.85489e-08
surface cells=5334 floors=37412 repairs=23182 floor_E/M0=2.2257e-09 repair_E/M0=7.79559e-09 paired_rho_L1=5.35213e-07 paired_p_L1=5.39178e-07 paired_velocity_rms=6.16542e-06
atmosphere cells=17452 floors=440 repairs=0 floor_E/M0=1.61291e-11 repair_E/M0=0 paired_rho_L1=1.1524e-05 paired_p_L1=0.000106915 paired_velocity_rms=0.000106615
div=9.4038e-13 mass_residual=-2.29179e-15 energy_residual=1.82024e-17 added_E/M0=1.00374e-08 boundary_E/M0=3.14533e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=5334 floors=37122 repairs=36714 floor_E/M0=7.46393e-11 repair_E/M0=9.7124e-09
atmosphere cells=17452 floors=424 repairs=368 floor_E/M0=1.04335e-12 repair_E/M0=1.2205e-11
div=9.4337e-13 mass_residual=-4.65388e-15 energy_residual=2.11229e-17 added_E/M0=9.80029e-09 boundary_E/M0=3.14532e-09 rho,W,sigma=0,0,0
seconds=106.148
~~~

### S7 torus, 192x128, T/8, nominal

~~~text
grid=192x128 beta_ratio_max=100 Qtheta_median=1.67643
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00592436
t/T=0.03125 poloidal_energy/initial=0.955067 toroidal_energy/poloidal_initial=0.116252
t/T=0.0625 poloidal_energy/initial=0.935548 toroidal_energy/poloidal_initial=0.355659
t/T=0.09375 poloidal_energy/initial=0.920852 toroidal_energy/poloidal_initial=0.714168
t/T=0.125 poloidal_energy/initial=0.908933 toroidal_energy/poloidal_initial=1.18254
u_min=1e-9
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=5334 floors=439688 repairs=207734 floor_E/M0=4.23428e-08 repair_E/M0=1.30946e-07
atmosphere cells=17452 floors=49348 repairs=22652 floor_E/M0=1.74776e-09 repair_E/M0=4.88284e-09
div=9.45168e-13 mass_residual=9.66762e-15 energy_residual=1.03135e-16 added_E/M0=1.79872e-07 boundary_E/M0=1.05806e-08 rho,W,sigma=142526,0,0
seconds=258.707
~~~
