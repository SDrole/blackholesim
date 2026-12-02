# Magnetism on CPU — conversions, evolution and Kerr torus

Local measurements of 24 November 2026 on an AMD Ryzen AI 7 445 laptop, MSVC x64 Release, double precision, CUDA disabled. The solvers in `grmhd/` evolve independently of the renderer. The eight S0-S4 regressions passed before magnetism was added (71.03 s). The S3 HDF5 set is enabled on this machine.

## Reproducing

From the root, in the Visual Studio x64 developer PowerShell with CMake. The two paths below correspond to the HDF5 and Ninja installations used on this laptop. On another installation, adapt these two variables. The configuration must announce the S3 serialisation tests.

~~~powershell
$hdfPrefix = "$env:USERPROFILE/miniconda3/Library"
$ninjaExe = "$env:LOCALAPPDATA/Microsoft/WinGet/Packages/Ninja-build.Ninja_Microsoft.Winget.Source_8wekyb3d8bbwe/ninja.exe"
$env:Path = "$hdfPrefix/bin;$env:Path"
cmake -S . -B build/mhd-cpu -G Ninja "-DCMAKE_MAKE_PROGRAM=$ninjaExe" -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release -DBHSIM_CUDA=OFF "-DHDF5_ROOT=$hdfPrefix"
cmake --build build/mhd-cpu --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi grmhd_s4_torus grmhd_s5_magnetic grmhd_s5_evolution grmhd_s5_fans grmhd_s5_kerr grmhd_s6_limits grmhd_s6_ring grmhd_s7_loop grmhd_s7_mri_column grmhd_s7_mri_torus
ctest --test-dir build/mhd-cpu -j 2 --output-on-failure
ctest --test-dir build/mhd-cpu -V -R 'grmhd_s5_kerr|grmhd_s6_ring|grmhd_s7'
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --compare
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --repair-control
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.5 --repair-control
.\build\mhd-cpu\grmhd_s7_loop.exe 192 0.125
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --map build/mhd-cpu/thermal96.csv
conda run -n sciences python grmhd/plot_thermal_map.py build/mhd-cpu/thermal96.csv docs/S7_THERMAL_MAP.png
~~~

The long S7 criterion A measurements are separate. The short CTest target does
not measure any rate: it checks linear theory, the seeding of the eigenvector,
the budgets and the stability counter-test. The `--measure` option enables the
thresholds on the rate.

~~~powershell
# Convergence quartet in theta: 16 / 32 / 48 / 64 cells per vertical
# wavelength in the middle band r = 16 to 18. The last one costs about
# 97 min on this CPU.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 106 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 318 --time 300 --tolerance 0.15 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 424 --time 300 --tolerance 0.15 --verbose
# Independence from the seed amplitude
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 300 --seed 3e-7 --verbose
# Counter-tests: wavenumber beyond the cutoff, then zero field
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --kappa 2.4 --nt 212 --time 150 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --kappa 0 --nt 212 --time 150 --verbose
# Doubled time at fixed resolution, to separate vertical resolution from
# elapsed time in units of 1/Omega. Seed lowered to stay linear.
# WARNING: this command ABORTS at t = 572.9 M on the inner radial
# boundary and returns no measurement. Its replacement at 540 M completes,
# but leaves the linear regime: floors in the core and magnetisation
# ceilings. It measures nothing either. See the dedicated section.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 600 --seed 1e-8 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 540 --seed 1e-8 --verbose
# Domain controls. The full polar wedge also requires the horizon-penetrating
# radial domain, otherwise the polar funnel cannot drain: see the dedicated
# section. Then radial resolution.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 238 --wedge 1.5708 --rin 1.2 --rout 44 --nr 96 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --nr 40 --time 300 --verbose
# Design table only, without evolution
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --design --nt 212
~~~

`--compare` runs two evolutions with different thermal floors. `--repair-control` doubles the energy increment of each repair while keeping the same floor. `--map` exports the nominal computation cell by cell. The detailed CTest results stay in `build/mhd-cpu/Testing/Temporary/LastTest.log`. To regenerate the 900 reference lines, run `python grmhd/magnetic_oracle.py` then `ctest --test-dir build/mhd-cpu -V -R grmhd_s5_magnetic`. The ordinary test reads the shipped table.

**Final regression: 20/20 in 115.58 s** with two simultaneous tests, including HDF5 writing and re-reading. Bondi-Michel at 512 cells recovers 1.54e-5 on ρ and 4.20e-4 on the maximum flow rate at t=500 M. The hydrodynamic torus at 120x72 recovers 0.360 % density error in the core and 0.993 % at the surface at T. Both S4 counter-tests also pass. The suite time includes the short magnetic drivers and the local column. The long torus trials are relaunched with the dedicated commands above.

## S5 — magnetic variables

In the orthonormal frame of the Eulerian observer, the primitives are the proper density ρ, the internal energy density u, the projected spatial velocity Wv and the field B of that observer. 4π is absorbed into B. With p=(Γ-1)u, h=1+(u+p)/ρ and E=BxV, the conserved variables are D=ρ W, S=ρ h W² v + ExB and τ=ρ h W² - p - D + (B²+E²)/2. The inversion brackets Z=ρ h W² on the subluminal branch, imposes u>=0 and checks the energy residual before delivering the primitives. At B=0 it falls back to the existing hydrodynamic inversion. [Noble et al., inversion methods](https://arxiv.org/abs/astro-ph/0512420)

The Python oracle builds the b four-vector and the stress-energy tensor of ideal theory in decimal arithmetic with 80 digits of precision. It evaluates the contravariant components of T and of the induction tensor, then rounds inputs and outputs to binary64 for the C++ test. Recovery takes the **oracle's conserved variables** as input. The grid covers Γ=4/3, three densities, three temperatures, four proper velocities and five field directions including one parallel, one perpendicular and oblique orientations. The 180 zero-field lines include the repetitions due to orientations. The largest W is √(4901), with σ=b²/ρ up to 4.9x10^7.

| Measurement | Measured maximum | Criterion |
|---|---:|---:|
| Error of the conserved variables / (D+τ) | 3.69e-16 | <2e-14 |
| Error of the x flux / (D+τ) | 2.87e-16 | <2e-14 |
| Relative errors on ρ, u and Wv error divided by W | 1.97e-7 | <2e-6 |
| Shear without Maxwell / (D+τ), counter-test | 0.923 | >0.1 |
| Unphysical inputs rejected with output preserved | 5/5 | 5/5 |

The tolerance on u includes the loss of digits when subtracting the electromagnetic energy. Z requires up to 78 iterations. No oracle state was flagged cold at machine precision. A complementary sweep of the B amplitude down to 1e-7 tests the quadratic decay of the excess in τ.

## S5 — evolution with flux, induction and gravity

Finite volumes, MC limiter, HLL bounded by the light cones and two SSPRK2 stages. In ingoing Kerr-Schild, the grid stores √(γ) D, √(γ) S_i, -√(-g)T^t_t - √(γ) D and √(γ) B^i. The orthonormal co-basis includes g_rφ. The momentum sources use (√(-g)/2) T^ab d_i g_ab. FLUX-CT shares one electromotive force per corner. The diagnostic measures the discrete divergence of the densitised fields, at every periodic corner and at the interior corners of the curved domain, at initialisation and after every accepted step. [Toth, 2000](https://doi.org/10.1006/jcph.2000.6519)

| Solution and norm | Resolutions | Successive errors |
|---|---|---|
| Oblique profile in total pressure equilibrium, exact translation, L1(B^x) | 16x32, 32x64, 64x128 | 7.99e-3 → 1.70e-3 → 3.89e-4 |
| Fast shock, L1(ρ) / jump | 128, 256, 512 | 5.70e-2 → 3.55e-2 → 2.15e-2 |
| Slow shock, same norm | 128, 256, 512 | 9.73e-3 → 5.06e-3 → 3.15e-3 |
| Continuous Alfven wave, combined L1 of the transverse fields / 10 | 128, 256, 512 | 1.11e-2 → 3.17e-3 → 8.10e-4 |
| Switch-on / switch-off rarefactions, L1 of the relative polytropic entropy defect | 256, 512, 1024 | 5.09e-3 → 2.81e-3 → 1.66e-3 / 5.75e-3 → 3.06e-3 → 1.61e-3 |
| Stationary magnetised Schwarzschild atmosphere, mean of the sum of the relative errors on ρ, u, B^r | 24x12, 48x24, 96x48 | 8.86e-4 → 7.16e-5 → 1.05e-5 |

Over 2,048 steps of the oblique profile at 12x24, the divergence maximum goes from **2.00e-14 to 6.27e-2** when CT is disabled. The test requires <2e-11 in the nominal case and >1e-4 in the counter-test. The frozen profile gives 0.191 error against 0.0153 for the numerical translation. The L1 orders on the two refinements of the smooth profile are 2.23 and 2.13. The shocks show more diffusion with the HLL light bounds.

The two 1024-cell tubes give p_total=29.1867 and 16.0749 against the exact plateaus 29.27 and 16.11, while v^x=0.911737 and 0.850019 against 0.9115 and 0.8497. The samples at t=0.35 are at ξ=(x-0.5)/t=0.81 and 0.66. The collision gives 282.071 and v^y=-0.67946, references 281.9 and -0.6811. The compound wave is checked by admissibility and by L1(B^y) inter-grid differences of 0.03329 then 0.01831. This last measurement leaves the exact decomposition of its waves open. [Komissarov, corrected states](https://arxiv.org/abs/astro-ph/0209213) and [Giacomazzo & Rezzolla, Riemann plateaus](https://arxiv.org/abs/gr-qc/0507102)

In Schwarzschild, h √(1-2/r)=1.2 and the current-free radial field gives orthonormal B=15/r². The evolution runs to t=0.6 M on a domain from 4 to 12 M in r and from 0.6 to 2.5 radians in θ. The interior measurement covers r from 5.5 to 10.5 and θ from 0.9 to 2.2. The largest divergence reaches 2.06e-13. An independent tensor contraction also checks the fluxes in Kerr at a=0.94 and r=1.2, 2 and 6 M. The S5 trials evolve with the floors disabled and fail at the first impossible inversion.

## S6 — corrections and boundaries

The policy acts on W, ρ, σ=b²/ρ and u. If the conserved energy is insufficient, an explicit repair solves for a state at prescribed u/ρ, with D, S and B fixed. It requires finite inputs and an increase in τ. Outside the trials that enable this policy, the inversion returns its failure. The unit test forces the four limits and recovers W=3, σ=20 and a maximum momentum deviation of 3.55e-15 after repair.

The 24x24 Kerr domain covers both poles and excises at r=1.4 for a=0.6. The radial outflow extends the primitives with zero gradient, which allows inflow through the outer boundary. The axis imposes the parity of the polar components and zero normal flux. At t=1 M, 576 interventions on ρ and 576 on u, zero repairs, net mass flux +6.35 % of M0, mass residual 1.95e-16, parity defect 3.33e-11 and divergence 1.23e-15. The flux in φ uses the metric normal of the face, with its radial component in the local basis. A ring at r=3 M, θ=1.1, a=0.94 isolates the periodic transport in φ over 1.25 turns. The junction is included in the norm. The simultaneous coupling of the three directions and 3D CT remain to be developed.

Over 48, 96 and 192 ring cells, the L1 density errors are 7.29e-3, 2.15e-3 and 6.09e-4. Over the cells less than π/8 from the junction they are 5.00e-3, 1.40e-3 and 3.57e-4. Comparison with a frozen profile gives 0.253 at the fine resolution. The maximum defect of the S5 tensor projection, φ flux included, is 2.85e-15.

## S7 — localisation of the torus corrections

Same Fishbone-Moncrief hydrodynamic torus as S4, a=0.9375, r_in=6 M, r_max=12 M, Γ=4/3. The potential A_φ is proportional to max(ρ_FM-0.2,0). Its discrete curl initialises the loop. The normalisation gives max(p)/max(b²/2)=100. A deterministic relative perturbation of u with amplitude 0.001 seeds the torus. Domain r from 1.2 to 44 M, θ from 0 to π. Initial Eulerian atmosphere at rest with ρ=1e-6, u=1e-8. The nominal bounds are ρ_min=1e-7, u_min=1e-9, σ_max=100 and W_max=50. T=2π(12^(3/2)+a) M at the pressure maximum. [Hydrodynamic torus and parameters](S4_FISHBONE_MONCRIEF.md)

The three masks are **Eulerian, fixed and exhaustive**. They use the analytic ρ_FM at the initial centre of each cell, in units of maximum density. Core if ρ_FM>=0.2, surface if 1e-6<ρ_FM<0.2, atmosphere if ρ_FM<=1e-6. Matter may cross these regions over time. The counters include every intervention at both RK stages. The energies are the signed differences of the conserved Killing energy excluding rest mass, integrated in dr dtheta per radian in φ, with effective RK weights 1/2 and 1. The energy of a repair is measured before the other corrections. The increment of the u floor is isolated at fixed density, velocity and field. All energies in the table are divided by the initial mass M0 c². The energy of the boundary fluxes is counted independently.

| Grid and duration | Region (cells) | u floors | Repairs | Floor energy / M0 | Repair energy / M0 |
|---|---|---:|---:|---:|---:|
| 48x32, T/8 | Core (112) | 0 | 0 | 0 | 0 |
| | Surface (340) | 19,560 | 15,232 | 6.79e-8 | 4.45e-6 |
| | Atmosphere (1084) | 18,196 | 15,050 | 1.89e-8 | 4.30e-6 |
| 96x64, T/8 | Core (446) | 0 | 0 | 0 | 0 |
| | Surface (1346) | 90,986 | 60,662 | 2.62e-8 | 6.91e-7 |
| | Atmosphere (4352) | 25,802 | 24,392 | 1.54e-9 | 1.63e-7 |
| 192x128, T/32 | Core (1790) | 0 | 0 | 0 | 0 |
| | Surface (5334) | 37,412 | 23,182 | 2.23e-9 | 7.80e-9 |
| | Atmosphere (17452) | 440 | 0 | 1.61e-11 | 0 |
| 192x128, T/8 | Core (1790) | 0 | 0 | 0 | 0 |
| | Surface (5334) | 439,688 | 207,734 | 4.23e-8 | 1.31e-7 |
| | Atmosphere (17452) | 49,348 | 22,652 | 1.75e-9 | 4.88e-9 |

At 96x64, the regional partition sums to 8.83e-7 M0 c² and the net incoming energy flux to 8.78e-9 M0 c². The global residual is 1.06e-17 M0 c². The activations of ρ, W and σ are zero. The deposited energy decreases by a factor of ten between 48 and 96 radial cells at equal duration, while the number of interventions increases. The cells and steps become smaller.

At 192x128 and T/8, the solver also activates the density floor 142,526 times, with zero activation of the W and σ ceilings. The increment of all corrections is 1.799e-7 M0 c², the net boundary flux +1.058e-8 and the closure residual +1.03e-16. The two energy columns of the table isolate the thermal contributions.

![Thermal energy added to the torus at 96x64 after one eighth of an orbit](S7_THERMAL_MAP.png)

The deposits concentrate along the inner face of the initial torus, up to the high-latitude layers. Both panels use the same scale. Grey corresponds to zero added energy. The solid line follows the boundary with the atmosphere, the dotted line the edge of the core. The CSV contains the signed energies integrated in each cell and its proper volume. The numerical outputs and CTest work without Matplotlib.

A recount of the CSV at 96x64 gives **112 distinct cells** with a measurable thermal deposit out of 6144. These are 84 of the 1346 surface cells and 28 of the 4352 atmosphere cells. Respectively 46 and 26 of these cells receive an inversion repair. The surface receives 81.3 % of the added thermal energy, the atmosphere 18.7 %. The large number of events therefore comes from repeated corrections in a narrow layer.

### Dynamic effect at 96x64 after T/8

Each comparison restarts from the same primitives, with the same step and the same boundaries. For ρ and p, the diagnostic is int|alt-nom|dV / int nom dV over the fixed mask, with dV=√(γ) dr dtheta. The velocity is the RMS deviation of the orthonormal Eulerian vector v, weighted by the nominal ρ dV, in units of c. The field is the relative L2 deviation of the orthonormal B vector. These norms also measure the propagation of the differences towards cells where no local correction took place.

| Perturbation | Region | Drho | Dp | RMS Dv/c | DB |
|---|---|---:|---:|---:|---:|
| u_min divided by ten | Core | 1.02e-5 | 1.16e-5 | 1.26e-5 | 1.24e-4 |
| | Surface | 3.04e-5 | 4.12e-5 | 9.13e-5 | 5.39e-4 |
| | Atmosphere | 1.20e-2 | 4.85e-3 | 3.25e-3 | 4.07e-3 |
| Energy increment doubled at each repair | Core | 2.90e-5 | 3.54e-5 | 2.31e-5 | 2.88e-4 |
| | Surface | 7.32e-5 | 9.49e-5 | 1.66e-4 | 2.04e-3 |
| | Atmosphere | 2.20e-2 | 9.11e-3 | 5.72e-3 | 2.17e-2 |

The counter-test reduces the number of subsequent repairs (32,976 at the surface, 14,548 in the atmosphere). The total deposited energy becomes 8.62e-7 M0 c². The sensitivity of the atmosphere reaches a few per cent and that of the core stays well below 1 % over this interval. An extrapolation to several orbits would require other measurements. The two pairs at 96 cells took 77 s each in concurrent execution. The regression threshold on the nominal pair is 1 % on ρ and p in the core, 1e-3 c on the velocity. The global budgets must close to 1e-10 of M0 and the partition of the thermal corrections to 1e-12 when the other limits stay inactive.

### Extended counter-test to half an orbit

The 96x64 pair with doubled repair increment took **260.1 s** at T/2. The measurement uses the same cells and the same norms. The two energies on each line are those of the nominal policy, in units of M0 c².

| Region | u floors / repairs | Floor / repair energy | Drho | Dp | RMS Dv/c | DB |
|---|---:|---:|---:|---:|---:|---:|
| Core | 0 / 0 | 0 / 0 | 7.41e-4 | 1.12e-3 | 2.85e-4 | 1.42e-2 |
| Surface | 488,858 / 226,956 | 2.54e-7 / 4.57e-6 | 1.33e-3 | 2.69e-3 | 1.40e-3 | 5.01e-2 |
| Atmosphere | 94,584 / 91,376 | 6.01e-9 / 1.17e-6 | 2.18e-1 | 3.04e-1 | 3.31e-2 | 2.26e-1 |

At T/2, the atmospheric layer depends strongly on the treatment of invalid energies. Even without direct thermal deposit in the core, its field changes by 1.42 % between policies. The density floor intervenes 55,568 times in the nominal case and 58,218 times in the counter-test. The budget of the nominal branch gives 6.00e-6 M0 c² of added energy across all corrections, 3.94e-7 at the boundaries and -1.02e-17 of residual. A budget closing at rounding level coexists here with a measurable dynamic uncertainty.

## Resolution and MRI growth

The initial diagnostic Qtheta=2π |b^hat_θ| / [√(ρ h + b²) Ω u^t √(g_θθ) Dtheta] estimates the number of cells per characteristic wavelength. The median is taken over the row closest to the equator on the θ>π/2 side, between 8 and 18 M. The energies in the table are the Eulerian integrals of Bhat_r²+Bhat_θ² and Bhat_φ² over the same radial interval and |θ-π/2|<=0.3, weighted by the proper volume. The orthonormal toroidal component includes the g_rφ term from initialisation onwards. [Hawley, Guan & Krolik, disc resolution](https://arxiv.org/abs/1103.5987)

| Grid | Initial median Qtheta | E_poloidal(T/8) / E_pol(0) | E_toroidal(T/8) / E_pol(0) | Divergence maximum | Time for one nominal evolution |
|---|---:|---:|---:|---:|---:|
| 48x32 | 0.467 | 0.438 | 0.344 | 5.50e-14 | 2.7 s |
| 96x64 | 0.846 | 0.758 | 0.844 | 2.14e-13 | 31.9 s |
| 192x128 | 1.676 | 0.909 | 1.183 | 9.45e-13 | 258.7 s |

Refinement reduces the loss of poloidal energy. Differential rotation can wind the field and increase Bhat_φ even without exponential amplification of an MRI mode. The torus shows a strong dependence on resolution and no validated global slope. On a uniform mesh with an identical loop, extrapolating Qtheta~10 gives about 1152x768 cells. Assuming a cost proportional to N³ in explicit 2D and the time measured at 192, **one orbit would cost about five days on this CPU**. This is an extrapolation before cache and memory effects. Qtheta is a local indicator and reaching ten cells is not enough to establish the convergence of a rate. A grid concentrated on the disc and the projection of an identified mode would allow a more economical measurement. The turbulent comparison of Porth requires a 3D solver, the flow rate and the magnetic flux at the horizon, and series over much longer times. [Porth et al., 2019](https://arxiv.org/abs/1904.04923)

### Independent measurement in a local column

`grmhd_s7_mri_column` isolates the channel mode in a periodic vertical column of unit length, without stratification. The magnetic flux, the reconstruction, the integrator and the recovery are the same as for S5. The test adds to the right-hand side the rotation forces of the local model linearised on the uniform background, and the induction by shear. It keeps the work terms up to quadratic order. Domain of this approximation: perturbations of 1e-6 or 1e-7, ρ_0=1, u_0=0.01, Bz=0.02. It excludes radial gradients, curvature and non-linear saturation.

For q=-d ln Ω/d ln r=3/2, κ²=Ω². The independent dispersion relation is s⁴+(κ²+2K²)s²+K²(K²-2q Ω²)=0 with K=k v_A, k=2π and v_A=Bz/√(ρ h + Bz²). The choice K/Ω=√(15)/4 predicts s/Ω=3/4. The test initialises the eigenvector then fits, by least squares, the logarithm of the projection of v_radial on cos(kz), at five times between Ω t=0.5 and 2.5. [Hawley & Balbus, local simulations and test of the linear regime](https://adsabs.harvard.edu/pdf/1991ApJ...376..223H)

| Cells per wavelength | Measured s/Ω | Deviation from 0.75 | Measured maximum gain |
|---:|---:|---:|---:|
| 32 | 0.697213 | 0.052787 | 5.708 |
| 64 | 0.743800 | 0.006200 | 6.419 |
| 128 | 0.749250 | 0.000750 | 6.508 |

Dividing the seed by ten still gives 0.749250 at 128 cells. The control at rigid rotation q=0, with the same seed at 64 cells, gives a maximum gain of 0.992 at the measurement instants. The test requires a decrease of the error, a final deviation <0.015 Ω and a change <1e-4 Ω with the weaker seed. The tolerance on the rate separates the fine grid from the under-resolved result at 32 cells. The column validates the rate in the local model, not on the torus. The following section attacks criterion A on the torus itself.

## Criterion A — growth rate of an identified mode on the Kerr torus

Measurements of 27 November 2026, same machine and same build. Target
`grmhd_s7_mri_torus`. The β~100 poloidal loop setup is subject to its own
field, hence to its MRI wavelength, hence to its meshing cost. Here the field
**and** the mode are chosen.

### Setup

Unchanged Fishbone-Moncrief torus (a=0.9375, r_in=6, r_max=12, Γ=4/3), to
which a **vertical field confined to a radial band** is added, built from the
azimuthal potential A_φ = F(r) sin²(θ) S(ρ_FM):

* `F'(r)` is integrated numerically so that the equatorial orthonormal θ
  component is exactly -B_0(r) with v_A = κ Ω(r)/k. The ratio
  **K/Ω = k v_A/Ω is therefore constant over the whole band**: all
  measured rings share the same point of the dispersion relation. Verification
  on the mesh: realised v_A against designed v_A to 0.3-1.8 %, and K/Ω
  measured between 1.003 and 1.019 for a target of 1.
* `S(rho_FM)` is a smooth joint between ρ_FM = 0.03 and 0.12, even about the
  equator. It therefore leaves the field **exactly vertical at the equator**
  and empties the atmosphere of any field: without it, σ = b²/ρ reaches
  185 where ρ falls to 1e-6 and the ceiling σ_max = 100 triggers.
* The curl is discrete, so div B is zero at rounding level by construction,
  just as for the loop of `grmhd_s7_loop`.

The seed is the **exact eigenvector of the local channel mode**, whose magnetic
part also goes through a potential. With the complex amplitudes at e^{st+ikz}
and V = dv_r:

    U/V = Ω s (q K²/s² - (2-q)) / (s² + K²)
    dB_r   = - V (k B_z / s) sin(kz)
    dB_φ = - V (k B_z / s) (U/V - q Ω/s) sin(kz)

This derivation is **cross-checked against the already validated local
column**: at q=3/2 and K/Ω=√(15)/4 it returns s = 0.75 Ω and
U/V = 1 exactly, that is, the eigenvector and the rate of
`grmhd_s7_mri_column`. Residual of the quartic at runtime: 2.22e-16. The test
refuses to start otherwise.

### Two method choices imposed by the measurement

**Paired runs.** Adding a vertical field to a Fishbone-Moncrief equilibrium
leaves a radial magnetic pressure gradient of order 1/β, and the torus
responds with a readjustment at dv ~ c_s/β ~ 8e-4. That is 250 times the
usable seed and it is not an exponential: subtracting the initial state is not
enough, and a fit built that way fits noise (logarithmic residuals up to 1.4 in
a first version). Two identical evolutions are therefore carried out, one
seeded and one not, **with the same time steps**, and all the diagnostics use
their cell-by-cell difference at the same instant.

**Ring-by-ring fit.** Ω varies by 12 % over two mass units in radius. A
wide radial band therefore mixes different rates and its late slope drifts
towards the fastest ring instead of measuring anything. Each ring carries its
own fit, its own local prediction and its own window. Inside a ring, the spread
of the predicted rate due to the vertical stratification of v_A is only
**±0.1 %**, because K/Ω = 1 is placed at the maximum of s(K) where
ds/dK = 0.

### Eigenvector actually written on the mesh

The four projections measured at t=0 against the analytic eigenvector, at
nt=212, ring r=13.1:

| Component | measured / expected | relative deviation |
|---|---:|---:|
| dv_r | 3.000e-6 / 3.000e-6 | 4.0e-8 |
| dv_φ | 3.0308e-6 / 3.0308e-6 | 5.0e-8 |
| dB_r | -3.60391e-6 / -3.60241e-6 | 4.1e-4 |
| dB_φ | 3.57468e-6 / 3.56992e-6 | 1.3e-3 |

The deviation on dB_r is 1.8e-2 at nt=46, 2.6e-3 at nt=106 and 8.7e-4 at
nt=318: this is the discretisation of the curl. The test fails beyond 3 %.

This check brought out **three real errors** that a test only asking
"is it growing" would not have seen:

1. The perturbation was written on `utilde` whereas the eigenvector applies to
   the orthonormal velocity v. The exact first-order inversion is
   dutilde = W(dv + utilde(utilde.dv)); without the second term, dv_r is wrong
   by 11 % and dv_φ by 16 % at these radii.
2. The solver co-basis has e_φ with a radial leg H (the g_rφ term), so the
   seeded dB_r already injects (H/A) dB_r into the orthonormal azimuthal
   component, that is 7.7 % at r=13. This term is now removed explicitly.
3. Subtracting the initial state cancelled the seed, the maximum gain being
   exactly 1. Hence the paired runs.

### Analytic reference per band

Local dispersion relation s⁴ + s²(κ² + 2K²) + K²(K² - 2q Ω²) = 0,
with the rotation law of the torus itself: Ω(r) from the constant-l
solution, q = -dlnΩ/dlnr by central differences, and
κ² = (4-2q)Ω². The torus is at constant l, so q tends to 2 far away
and is only 1.73 at r=13.
[Balbus & Hawley, local analysis](https://doi.org/10.1103/RevModPhys.70.1)

| Band | Ω | q | κ²/Ω² | β | kH | v_φ² | Ω t_end | s_predicted/Ω |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| r = 13 to 15 | 0.0202 → 0.0157 | 1.733 → 1.776 | 0.533 → 0.448 | 56 → 77 | 11.0 | 0.064 | 5.43 | 0.866 → 0.885 |
| r = 16 to 18 | 0.0140 → 0.0116 | 1.794 → 1.819 | 0.413 → 0.362 | 88 → 118 | 14.7 | 0.048 | 3.84 | 0.897 → 0.908 |
| r = 19 to 21 | 0.0102 → 0.0087 | 1.836 → 1.854 | 0.328 → 0.293 | 145 → 190 | 18.2 | 0.036 | 2.85 | 0.918 → 0.927 |

### Convergence of the measured rate

Domain r from 10 to 26, nr=64, θ wedge = π/2 ± 0.7 rad, λ = 3.6 M
(k = 1.74533), seed 3e-6, t_end = 300 M, 24 samples. The ratio is the **median
over the rings of the band** of s_measured/s_predicted. The fit window is
fixed before measurement: gain between e^0.6 and e^3.0, at least 5 samples.

| nt | cells per λ inner / middle / outer | inner | middle | outer |
|---:|---|---:|---:|---:|
| 106 | 19.5 / 16.1 / 13.6 | **0.8325** (8/8) | not measurable (2/8) | no growth (0/8) |
| 212 | 39.0 / 32.1 / 27.3 | **1.0376** (8/8) | **0.7022** (8/8) | not measurable (4/8) |
| 318 | 58.5 / 48.2 / 40.9 | **1.0525** (8/8) | **0.8473** (8/8) | **0.2748** (8/8) |
| 424 | 78.0 / 64.2 / 54.6 | **1.0594** (8/8) | **0.8919** (8/8) | **0.3984** (8/8) |

The number in parentheses is the number of rings that produced a usable fit out
of the number of unstable rings. **An incomplete group is not a measurement**:
at nt=106 the middle band showed a median ratio of 1.08, but over 2 rings out
of 8, the other six oscillating. That is a selection artefact of the gain
window, and the test rejects it through the `missing = 0` condition. This 1.08
does not appear as a result.

Fit quality, measured by the maximum logarithmic residual. At nt=318:
0.034 to 0.081 in the inner band, 0.068 to 0.124 in the middle, up to 0.249
in the outer. At nt=424: 0.033 to 0.082, then 0.067 to 0.128, then **0.123 to
0.417**. **The residual diagnoses the problem by itself**: in the outer band
the series are not exponentials, and refining the mesh does not bring them back
to exponentials — it **degrades** the outer residual from 0.249 to 0.417, the
non-exponential transient now being resolved instead of numerically damped.
Two outer rings even return a negative slope, -0.116 Ω at r = 20.625 at
nt=424 as well as -0.150 Ω at nt=318: the projection there follows no
single growing mode, and their band median describes no rate.

Mode identification at nt=424, **and a convention error corrected on
30 November 2026**. The dB/dv ratio actually measured in the fit window was
compared with -k b_z/s_predicted. On this domain it falls within **0.2 to
1.9 %** of that value in the middle band, against 12.1 to 16.5 % in the inner
and 11.3 to 72.7 % in the outer. Those figures were re-measured on 30 November
2026 by recomputing this grid with the same binary, and they come back
identical: 0.19 to 1.88 %, 12.14 to 16.46 %, 11.27 to 72.69 %, together with
every group median, 1.05944 / 0.89186 / 0.39840, the outer residual of
0.416622, `middle_error` = 0.10814 and `verdict=fail`.

**The comparison itself was the wrong one, and the apparent 2 % agreement was a
cancellation.** The eigenvector fixes dB_r/dv_r = -k b_z/s with the **actual**
growth rate s, not with the predicted one. Dividing by s_predicted folds the
rate error back into the eigenstructure test, and in the middle band of this
domain the two happened to cancel: the rate is 10.8 % low and the measured
dB/dv is about 11 % low, so their ratio sits at 1.00. Measured against
-k b_z/s_measured instead, the middle band is **7.5 to 13.9 %** off, the inner
band **5.9 to 12.4 %**, and the outer band 34 to 103 % where its fits are
broken anyway.

Three consequences, and they are not cosmetic. The 2 % figure is **not** an
independent verification of the mode identification: it was computed from
s_predicted, the very quantity under test. The open point recorded here
earlier, that the inner band carried a **worse** eigenstructure than the middle
one although its rate was better matched, **dissolves**: with the right
denominator the inner band is the better of the two, as its rate already
suggested, and there was never a paradox to explain. What is left is one
coherent systematic: |dB/dv| sits **between 5.9 % and 24.5 % below**
-k b_z/s_measured in every band of every grid of both domains, the broken outer
band of [10, 26] excepted, and it worsens outwards, where cells per wavelength
also decrease outwards while v_φ² and 1/kH both improve. It is recorded as a
diagnostic and not turned into a budget: `ring.bz` is a weighted ring average
while dB/dv is a ratio of fitted projections, and `ring.dBdv` is sampled at the
last point of the fit window instead of being fitted over it. Neither is
repaired here. **Nothing in criterion A depends on this**: the declared gate is
on the rate, and the only place dB/dv enters a guard is its sign, which is
unaffected.

### Observed convergence order

The three usable grids of the middle band, 0.7022 then 0.8473 then 0.8919,
give increments of 0.1451 then 0.0445. Writing ratio(h) = A - B h^p with
h = 1/nt, these three points fix **p = 2.36** and a limit **A = 0.938**, that
is a residual deviation of 0.062. The inner band, 1.0376 then 1.0525 then
1.0594, gives p = 1.19 and A = 1.077, that is 0.077.

These two extrapolations are **indicative and not measured**: three points for
three parameters, hence zero degrees of freedom and no residual to examine.
The order of 1.19 of the inner band is moreover too low for a second-order
scheme on a smooth problem, which suggests that its residual drift does not
obey a single power law. Testing them requires a fifth grid: nt=530 predicts
0.911 in the middle band and 1.063 in the inner, for about three hours of CPU.
**Nothing in the verdict rests on this extrapolation.**

### What resolution controls and what it does not

A collapse test over all rings of all runs **fails**: at comparable
resolution, about 40 cells per wavelength, the inner band gives 1.04 and the
outer band 0.27. Vertical resolution is therefore not the only control
variable. The second is the **elapsed time in units of Ω⁻¹**: 5.43 in the
inner band, 3.84 in the middle, 2.85 in the outer. The outer band did not have
time to settle into exponential growth, which its logarithmic residual of 0.25
confirms independently.

The fourth grid confirms this in the most direct way: at nt=424 the outer band
has 54.6 cells per wavelength, **more than the inner band had at nt=212**
where it already returned 1.0376 with 39.0, and its ratio is still only 0.398
for a residual of 0.417. It is therefore not resolution that it lacks.

Radial resolution control at nt=212: nr=40 gives 1.1142 in the inner band
against 1.0376 at nr=64, and 0.6804 against 0.7022 in the middle. The radial
direction therefore matters at the 7 % level in the inner band, even though
the mode is axisymmetric at zero k_r: it is the background, the gradients of
Ω and of the field, that requires this resolution. nr=64 is retained,
nr=40 is insufficient.

### Full polar wedge control — an instructive failure

The control at `--wedge 1.5708`, that is the pole-to-pole wedge with the axis
conditions, **does not survive** on the default radial domain: at t = 255.7 M
the inversion fails with D ≤ 0 in cell (i=5, j=0), that is r ~ 11.4 and
θ ~ 0.007, right next to the north axis. The cause is identifiable: the
polar funnel drains, and with an inner radial boundary at r=10, **outside the
horizon**, it has nowhere to empty into. `grmhd_s7_loop` survives there
because its inner boundary is at r=1.2, inside the horizon.

The reduced θ wedge of the default setup is therefore not only an economy:
it is also what makes the measurement robust, since the ρ_FM joint empties
the field well before the θ boundaries and no polar funnel is simulated.
The correct control combines both domains, `--wedge 1.5708 --rin 1.2
--rout 44 --nr 96`, and costs about two hours at useful resolution on this
CPU: **it remains to be done.**

### Extended time — two instructive failures, a single cause

The doubled-time run, `--nt 212 --time 600 --seed 1e-8`, was meant to separate
vertical resolution from elapsed time in Ω⁻¹ by taking the outer band
from 2.85 to 5.7 Ω⁻¹. It **aborts at t = 572.9 M**, at 95 % of the way,
without returning any measurement:
`MHD recovery cell 11392 t=572.890213 D <= 0`.

With the `j nr + i` indexing of `FiniteVolumeMHD`, cell 11392 is i = 0,
j = 178: the **first radial ring**, r ~ 10.125, at θ ~ 2.05 rad, that is
0.48 rad below the equator and near the southern θ boundary. This is the
tenuous atmosphere of the inner radial boundary, where the ρ_FM joint has
already cancelled the field, more than three mass units from the measured
rings.

The cause is the same as for the polar wedge: **the inner radial boundary is
at r = 10, outside the horizon and not causally excluded.** At t = 300 M it
holds; at t = 573 M the atmosphere there has drifted enough for the inversion
to fail. The `RecoveryFailurePolicy::Abort` contract then brings down the whole
run, healthy bands included. That is the intended behaviour: the measurement
is not rescued by the failure being far from the core.

The replacement, `--time 540`, placed below the failure time, **completes
without aborting in 53.6 min and measures nothing.** The monitored invariants
condemn it, and that is their role.

| Diagnostic | t = 300 M | t = 540 M |
|---|---:|---:|
| floors in the core | 0 | 266,660 |
| repairs in the core | 0 | 266,652 |
| W then σ ceilings | 0 then 0 | 12,147 then 741,090 |
| added energy / M0 | 2.9e-7 | **1.98** |
| maximum gain, inner band | 214 | **1.2e7** |

Same grid, same domain, same θ wedge, same wavelength; only the duration
and the seed change, and the seed is 300 times **smaller**, hence more linear.
Linear theory predicts gains of e^9.43, e^6.79 and e^5.10 depending on the
band; the run returns 1.2e7, 3.4e6 and 1.3e6, that is three to four orders of
magnitude too much **in all three bands at once**. This is therefore not a
local saturation of the channel mode, it is a global contamination, and at
r = 14.875 the dB/dv ratio is -33.4 against -1.08 expected.

Since the fit window is bounded in gain, each ring crosses it in a different
time interval, which **dates the switch**. With the measured slopes:

| Ring | window closed around | log residual | state |
|---|---:|---:|---|
| r = 13.125 | 163 M | 0.030 | clean, ratio 1.057 |
| r = 16.125 | 306 M | 0.120 | degraded |
| r = 17.875 | 306 M | 0.293 | degraded |
| r = 19.125 | 461 M | 0.483 | destroyed |
| r = 20.625 | beyond | 1.013 | destroyed |

The damage is **monotonic in the window closing time**: the inner ring, whose
measurement is finished around 163 M, stays impeccable. The contamination
therefore appears **between 300 and 460 M**, which is consistent with the hard
failure at 572.9 M.

A trap worth flagging, because it is tempting. The outer band goes from 0.398
at t = 300 M and nt=424 to 0.702 at t = 540 M and nt=212, which looks like the
sought confirmation: elapsed time would help it more than resolution. It is
**unusable, and not merely uncertain.** The spurious growth raises the measured
slopes towards the prediction, so this apparent improvement is exactly what a
contamination would manufacture, and the window of that band closes in the
middle of the polluted zone. This number does not appear as a result.

**Consequence: the question "resolution or elapsed time" is not settled
directly, and cannot be settled on this domain.** It is settled only by the
two indirect arguments already established, the failure of the collapse test
at equal resolution and the outer logarithmic residual that worsens with
refinement. Both failures have the same single root, the inner radial boundary
outside the horizon, and the default setup is now bounded:
**300 M held, degradation between 300 and 460 M, hard failure at 573 M.** Any
longer measurement requires the horizon-penetrating domain.

That domain carries its own difficulty, which must be stated before using it.
The control announced elsewhere in this document, `--rin 1.2 --rout 44
--nr 96`, gives dr = 0.446, that is **coarser than the `--nr 40` control of
the default domain**, dr = 0.400, which the section on radial resolution
declares insufficient at the 7 % level in the inner band. As it stands, this
control would therefore conflate the change of domain with a radial
under-resolution already known to matter. Recovering dr = 0.25 on [1.2, 44]
requires nr=172.

### Horizon-penetrating domain at dr = 0.446 — a measured dead end

This control was run despite the warning above, in order to turn it into a
bound rather than a conjecture:

```
grmhd_s7_mri_torus --measure --nt 212 --rin 1.2 --rout 44 --nr 96 --time 300 --verbose
```

Grid 96x212, dr = 0.4458, dtheta = 0.0066, 2,557 s on ten threads. The
comparison is therefore made at **equal dtheta** with the nt=212 grid of the
default domain, and not with nt=424.

| band | default [10, 26], dr = 0.25 | horizon [1.2, 44], dr = 0.446 |
|---|---:|---:|
| inner r=[13,15] | **1.0376** (8/8) | **0.4088** (5/5) |
| middle r=[16,18] | **0.7022** (8/8) | **0.5101** (5/5) |
| outer r=[19,21] | not measurable (4/8) | **0.8747** (4/4) |

**The reading rule fixed before the measurement does not cover this result**,
and that is recorded here rather than corrected after the fact. It said: inner
band between 1.04 and 1.12, the domain is exonerated; around 0.8 or 1.4, there
is a real problem. The result is 0.409, outside both branches and well below
the problem marker.

The invariants condemn this run before the fits do, which is the intended
behaviour of the protocol.

| | default nt=424 | horizon dr = 0.446 |
|---|---:|---:|
| `rho, W, sigma` | **0, 0, 0** | **20,647,354, 14,220, 11,435** |
| surface floors | 33,090 | 1,330,451 |
| atmosphere floors | 214,078 | 30,282,408 |
| added energy / M0 | 2.85e-7 | **7.06e-5** |
| max log residual per band | 0.082 / 0.129 / 0.417 | 1.145 / 1.433 / 0.621 |

The Lorentz and magnetisation ceilings **trigger for the first time**: they are
rigorously zero on the four grids of the default domain. The added energy is
248 times larger. All three logarithmic residuals exceed the 0.25 guard, so no
fit is admissible.

The core nevertheless stays clean in both cases, zero floors and zero repairs,
and the measured bands lie entirely in the core: at the equator, ρ_FM is
0.97 at r=13 and 0.30 at r=21, for a peak of 0.994, and the core extends from
r=7.7 to r=23.3. **The degradation of the inner band is therefore not a local
clipping**; it arrives from inside the domain. The dB/dv ratio says so
unambiguously: in the inner band it is +1.00, -0.25, +0.16, +1.21 and +1.92
for an expectation of -1.15, that is **the sign inverted on four rings out of
five**. On the default domain, the same rings give -0.92 to -1.04 for -1.08 to
-1.20 expected.

The outer band falls into the trap already defused for the 540 M run: it goes
from not measurable to 0.875, which looks like the sought confirmation. The
spurious growth raises the measured slopes towards the prediction, so this
improvement is exactly what a contamination manufactures, and its residuals of
0.46 to 0.62 are two to three times the guard. **This number does not appear
as a result.**

Conclusion. Moving the inner radial boundary from r=10 to r=1.2 did not remove
the contamination: it introduced a stronger source, the funnel and the
atmosphere, whose waves reach the inner band in less than 300 M. The run
however conflates **two changes**, the domain and dr going from 0.25 to 0.446,
so it can neither exonerate nor condemn the penetrating domain itself. It is
retained as a measured dead end: **at dr = 0.446, this domain is unusable**,
and the question is settled only at dr = 0.25, that is nr=172.

### Outer boundary moved to r=44 — the outer band was a boundary artefact

Two runs were declared before being launched, with their reading rule, after
the two dead ends above had excluded resolution and elapsed time as the cause
of the outer band's failure.

**Run 0, instrumentation only.** Adds three counters that did not exist:
`boundary_E/M0`, the energy entering or leaving through the domain faces
normalised by the initial mass; `floors_in_bands` and `repairs_in_bands`, the
floor activations located inside the three measured bands rather than in the
core as a whole. These counters carry **no pre-declared threshold**, since no
baseline existed for them. They are diagnostics, not gates.

**Run 1, one single change.** The outer radial boundary goes from r=26 to
r=44, at constant dr = 0.25, so 136 radial cells instead of 64. Everything
else is held fixed: nt=424, wedge ±0.7 rad, t_end = 300 M, seed 3e-6,
λ = 3.6 M, k = 1.74533, tolerance 0.15.

```
grmhd_s7_mri_torus --measure --nt 424 --rin 10 --rout 44 --nr 136 --time 300 --verbose
```

**Reading rule fixed before the measurement.** The outer band's edge sits at
r=21, five cells from the former boundary at r=26. If that proximity is the
cause, moving the boundary to r=44 must raise the outer median towards the
inner and middle ones *and* lower its maximum logarithmic residual below the
0.25 guard, both at once. If only the median rises, the reading is a
contamination that pushes slopes towards the prediction, as already defused
twice above, and the number is not retained. If neither moves, the cause is
not the boundary.

Both moved together. 3,289 s on ten threads, 57,664 cells, 2.1 times the
cost of the nt=424 reference.

| band | reference 64x424, [10, 26] | Run 1 136x424, [10, 44] |
|---|---:|---:|
| inner r=[13,15] median | 1.0594 | **1.0530** |
| middle r=[16,18] median | 0.8919 | **0.9729** |
| outer r=[19,21] median | 0.3984 | **0.9339** |
| max log residual, inner | 0.082 | **0.0653** |
| max log residual, middle | 0.129 | **0.0794** |
| max log residual, outer | **0.4166** | **0.1470** |
| rings fitted / required | 8/8, 8/8, 8/8 | 8/8, 8/8, 8/8 |

All three pre-declared gates of the target hold for the first time, and none
of them was moved:

| Gate declared in advance | Threshold | Run 1 |
|---|---|---:|
| middle-band deviation r=[16,18] | < 0.15 | **0.0271** |
| max log residual, **each** band | < 0.25 | **0.1470** |
| `missing` per band | = 0 | **0 / 0 / 0** |
| relative ∇·B | < 1e-12 | 4.85e-13 |
| floors and repairs in the core | = 0 | **0 / 0** |
| ρ, W, σ ceilings | = 0 | **0, 0, 0** |

`grmhd_s7_mri_torus --measure` returns `verdict=pass`.

The negative slopes are gone. All 24 fitted rings give a positive s/Ω between
0.832 and 0.934, and `dBdv` carries the correct sign on every one of them,
from -1.04 in the inner band to -0.55 in the outer one against -1.20 to -0.62
expected. The inner and middle medians barely move, -0.6 % and +9.1 %, so
the change did not act on the bands through the mesh: it removed a source.

**Diagnosis.** The outer band's non-exponential transient was neither a
resolution problem nor a duration problem. It came from the outer boundary at
r=26, five cells from the band edge. This also explains the one result that
had looked backwards: refining had *degraded* the outer residual, 0.249 at
nt=318 then 0.4166 at nt=424. The mesh was resolving a reflected wave ever
better instead of damping it numerically.

**What this run does not establish.**

* **One grid, not three.** The protocol requires convergence on at least
  three grids. This is a confirmed diagnosis and a pass of the pre-declared
  gates on the new domain, not a convergence study on it. Two further grids
  on [10, 44] are needed before S7 criterion A can be declared valid.
* `boundary_E/M0` = **4.27e-3**, four orders of magnitude above
  `added_E/M0` = 6.89e-7. There is **no pre-declared threshold** for it and no
  baseline, the counter being Run 0 instrumentation, so this figure is
  recorded and not read as a pass or a failure. Whether it is normal for an
  open outer boundary carrying the torus wind is an open question.
* The outer band keeps a **monotone systematic drift**: its median falls from
  0.9714 at r=19.125 to 0.8981 at r=20.875, steadily. The band passes its
  guards but is not flat, and the drift is not explained.
* `floors_in_bands` = 25,648 and `repairs_in_bands` = 25,600, against zero
  floors and zero repairs in the core. These are consistent: the band cells
  extend to θ = ±0.7 rad, where ρ_FM leaves the core, while the equatorial
  rings that carry the fits stay inside it. The counter is new, so there is
  nothing to compare it with.

### Counter-tests

| Counter-test | Expected | Measured |
|---|---|---|
| K/Ω = 2.4, beyond the cutoff √(2q)Ω ~ 1.86 Ω | no growth | **maximum gain 1.000** in all three bands |
| Zero field, same velocity seed | no growth | maximum gain 1.005 |
| Seed divided by ten | same rate | 1.0384 against 1.0376 (inner), 0.7082 against 0.7022 (middle) |

The cutoff is a sharp prediction of the dispersion relation, obtained by
changing **only** the field strength: same mesh, same seed, same code path.
Realised K/Ω between 2.42 and 2.45, s_predicted zero everywhere.
The rate deviation with the seed divided by ten is 7e-4 Ω, for a threshold
fixed at 0.02 Ω.

### Invariants and budgets

Measured on the seeded branch, same region masks as `grmhd_s7_loop`.

| Grid | mass residual / M0 | energy residual / M0 | relative div B | floors in the core | ρ floor, W, σ ceilings |
|---|---:|---:|---:|---:|---:|
| 64x106 | 2.04e-15 | 4.10e-17 | 3.50e-13 | 0 | 0, 0, 0 |
| 64x212 | -1.32e-15 | -1.40e-16 | 5.12e-13 | 0 | 0, 0, 0 |
| 64x318 | -2.65e-15 | 1.06e-16 | 7.09e-13 | 0 | 0, 0, 0 |
| 64x424 | -4.21e-16 | 1.39e-16 | 5.11e-13 | 0 | 0, 0, 0 |

The core of the torus undergoes **no** floor intervention over these durations,
and neither the density floor, nor the Lorentz factor ceiling, nor the
magnetisation ceiling triggers anywhere.

The label of the last column must be read with care, and an earlier version of
this document wrongly announced it as three ceilings. In `MHDLimits.cpp`, the
`density` counter is incremented by `if (f.rho < l.minDensity)`: it is a
**floor** on density at 1e-9, so it can only trigger in near-vacuum. The
`sigma` counter is indeed a magnetisation ceiling, σ_max = 100, but it is
**implemented as a density floor**, by raising ρ up to
(B²+(B.u)²)/(W² σ_max). Only `lorentz` is a direct ceiling, W_max = 50.
The distinction matters when interpreting a non-zero counter: a density floor
that triggers points at the tenuous atmosphere, not at the torus, whose
density is seven orders of magnitude above the floor.

The div B criterion is **normalised**, and that is a deliberate change with
respect to `grmhd_s7_loop`. The `FiniteVolumeMHD` diagnostic differences the
densitised field and divides by the mesh spacing: its absolute value grows as
1/(dr dtheta) at fixed field. The bound of 1e-10 inherited from the loop is
therefore resolution-dependent and cannot be carried over as it stands to a
finer mesh: it would be crossed at nt=318 for a purely arithmetic reason. The
normalised version divides by max(√(γ)|B^r|/dr, √(γ)|B^θ|/dtheta)
and requires less than 1e-12, which does test what it claims to test: that the
divergence stays at accumulated rounding level. The corresponding absolute
values are 1.94e-11, 3.65e-11, 7.58e-11 and 7.28e-11; the fourth does not
continue the growth of the first three, which changes nothing in the argument
since the criterion is the normalised version.

### Verdict

The threshold had been fixed **before measurement** at 0.15 on the median of
the r = 16 to 18 band at the finest grid, with an announced error budget of
order v_φ² and 1/kH.

* **Declared band, r = 16 to 18, nt=424: deviation 0.1081 for a tolerance of
  0.15. The threshold is met.** Neither the threshold nor the band was moved:
  it is the grid that was refined by one notch, from 48.2 to 64.2 cells per
  wavelength, after the deviation of 0.1527 found at nt=318.
* **This fourth grid was announced before it was computed.** The previous
  version of this document, at commit `ed9239c`, already named it in its
  remaining limits: "A grid at nt=424 would cost about two hours on this CPU
  and has not been done." It was therefore not chosen after the fact in order
  to cross the line, and the point is verifiable in the git history. It
  matters, because the sequence of ratios is monotonically increasing towards
  1: refining mechanically improves the number, and without that prior
  commitment the crossing would be worth nothing.
* **The extrapolated limit also meets the threshold**, at 0.062 for the
  observed order of 2.36. That is a confirmation, not a measurement, and the
  verdict does not rest on it.
* **Superseded for the domain [10, 44], see Run 1 above**, where this same
  guard gives 0.1470 and the target returns `verdict=pass`. The paragraph
  below remains the verdict **on the default domain [10, 26]**.
* **`grmhd_s7_mri_torus --measure` returns `fail` at nt=424 on [10, 26]**, on a
  different and also pre-declared guard: the maximum logarithmic residual must
  stay under 0.25 in every measured band, and the outer band gives 0.4166.
  This guard does not concern the agreement of the rates but the quality of
  the fits. It is not moved either, and its scope over the three bands is not
  restricted after the fact to the declared band alone. At nt=318 that same
  guard passed by a hair, at 0.2489 for 0.25.
* **Inner band, r = 13 to 15: 1.0376 then 1.0525 then 1.0594** at 39, 58 and
  78 cells per wavelength. **Correction with respect to the previous version
  of this document**, which declared it "converged in resolution": it is still
  drifting, by +0.7 % at the last refinement after +1.5 % at the previous one.
  The deviation to quote is therefore **5.9 % at the finest grid**, and not
  5.3 %, and the word "converged" is withdrawn. The fits there remain clean
  exponentials, residual 0.033 to 0.082, and the elapsed time there is
  5.4 Ω⁻¹. This band satisfies the 0.15 tolerance with margin.

The measured rate **exceeds** the local Newtonian prediction by 5.9 % in the
inner band and is **below** it by 10.8 % in the middle one. Both deviations are
bounded in modulus by the two assumed approximations of the reference —
non-relativistic local dynamics, of order v_φ², and WKB locality, of order
1/kH, that is 6.4 % and 9.1 % in the inner band, 4.8 % and 6.8 % in the middle
one — but **they have opposite signs**, and this budget predicts no sign. It
bounds the deviation, it does not explain it. The residual resolution drift of
the two bands, also of opposite signs, forbids attributing the difference to
physics alone.

Therefore: **the pre-declared threshold of 0.15 on the pre-declared band is
met at the fourth grid, at 0.1081, but the `grmhd_s7_mri_torus --measure`
target returns `fail` on the residual guard of the outer band.** S7 is not
declared validated. The obstacle has changed in nature: it is no longer the
agreement of the rates in the declared band, it is the fact that the outer
band is not, at 300 M, in exponential growth — which requires evolution time
and not mesh, and which the doubled-time run was meant to establish before it
aborted.

### Next measurement — Runs 2 and 3, declared before being launched

Criterion A now passes every pre-declared gate, but on **one grid**. The
protocol requires convergence on at least three. Runs 2 and 3 supply the two
missing grids on the new domain, and **this section fixes their reading rule
before they are run**, so that the rule is verifiable in the git history and
cannot be adjusted to the result afterwards.

**The two runs.** Same domain [10, 44], same dr = 0.25, so nr=136 throughout;
only nt changes. Everything else is held at the Run 1 values: wedge ±0.7 rad,
t_end = 300 M, seed 3e-6, λ = 3.6 M, k = 1.74533, tolerance 0.15.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 10 --rout 44 --nr 136 --time 300 --verbose
grmhd_s7_mri_torus --measure --nt 212 --rin 10 --rout 44 --nr 136 --time 300 --verbose
```

Both refine downwards rather than upwards. The sequence nt = 212, 318, 424
then matches the one already measured on [10, 26], so the two domains are
compared grid by grid at equal resolution, and the cost stays bounded:
scaling the 3,289 s of Run 1 by (nt/424)², since the cell count and the number
of steps are each proportional to nt, gives about 31 min at nt=318 and 14 min
at nt=212, roughly three quarters of an hour for both.

**Reading rule, fixed here before measurement.**

1. **Guards at every grid.** The maximum logarithmic residual must stay under
   0.25 in each of the three bands, `missing` must be 0 per band, the relative
   ∇·B under 1e-12, and the core must show zero floors, zero repairs and zero
   ρ, W or σ ceiling. A grid that violates any of these is not read at all,
   its fits being inadmissible. This is the guard that caught the artefact.
2. **The residual must not grow with refinement.** On [10, 26] the outer
   band's residual went 0.249 at nt=318 then 0.4166 at nt=424, and that
   inversion was the signature of the reflected wave. If the same inversion
   reappears on [10, 44], the boundary explanation is incomplete and Run 1 is
   not a sufficient diagnosis.
3. **The declared gate stays where it is**: deviation under 0.15 on the median
   of the r = [16,18] band **at the finest grid**, which is nt=424 and already
   gives 0.0271. It is deliberately **not** required at the coarse grids: at
   nt=212 the deviation is a discretisation effect, 0.2978 on [10, 26], and
   demanding 0.15 there would be a gate that fails for the wrong reason.
4. **Convergence.** The three medians of the middle band must be monotone in
   resolution and their deviation from 1 must decrease as the grid is
   refined. Fitting A - B h^p on the three points with h = 1/nt, the observed
   order p must lie in [1, 3], consistent with a second-order scheme on a
   smooth problem, and the extrapolated limit must satisfy |A - 1| < 0.15, the
   same tolerance as the declared gate. **Three points for three parameters
   leaves zero degrees of freedom**, so this fit has no residual to examine
   and is a confirmation, not a measurement; testing it would need a fourth
   grid. The verdict rests on points 1 to 3, not on the extrapolation.
5. **The outer band is the discriminating one.** The boundary at r=44 is the
   same on all three grids, so if its recovery at nt=424 was real, the outer
   band must also be admissible at nt=318 and nt=212. If it degrades there the
   way it did on [10, 26], the cause is not the boundary alone.

**The counter-test that must fail is already in hand**, and no new run is
needed for it: the nt=424 reference on [10, 26], same dr, same seed, same
duration, differing only by the outer boundary, gives an outer residual of
0.4166 and the target returns `fail`. Moving the boundary is therefore the
only change that separates a pass from a failure.

**What will still be missing afterwards.** `boundary_E/M0` will have three
values instead of one, but still no pre-declared threshold, so it remains a
recorded diagnostic. The monotone drift inside the outer band, from 0.9714 at
r=19.125 to 0.8981 at r=20.875, is not addressed by these runs. And none of
this concerns the non-linear phase, which stays forbidden in 2D by Cowling's
theorem.

### Runs 2 and 3 — result, read by the rule declared above

Both grids were computed with the rule of the section above already in the git
history, at commit `315a3fb`, and nothing in that rule was touched afterwards.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 10 --rout 44 --nr 136 --time 300 --tolerance 0.15 --verbose
grmhd_s7_mri_torus --measure --nt 212 --rin 10 --rout 44 --nr 136 --time 300 --tolerance 0.15 --verbose
```

`--tolerance 0.15` is passed explicitly because the default of the binary is
0.5, the regression guard of the short CTest target; 0.15 is the value declared
for Runs 2 and 3 and the one Run 1 used. Run sequentially on ten threads, each
grid therefore getting the same resources as Run 1: 2,003 s at nt=318 and
1,104 s at nt=212, against the announced 31 and 14 min. The (nt/424)² scaling
holds at nt=318, 8 % low, and underestimates nt=212 by a third, the per-step
cost not falling quite linearly in nt.

| | nt=212 | nt=318 | nt=424 (Run 1) |
|---|---:|---:|---:|
| cells | 28,832 | 43,248 | 57,664 |
| cells per λ, band mean, inner / middle / outer | 39.0 / 32.1 / 27.3 | 58.5 / 48.2 / 40.9 | 78.0 / 64.2 / 54.6 |
| inner r=[13,15] median | 1.0288 | 1.0481 | 1.0530 |
| middle r=[16,18] median | 0.8794 | 0.9543 | 0.9729 |
| outer r=[19,21] median | 0.7569 | 0.8818 | 0.9339 |
| max log residual, inner | 0.0625 | 0.0597 | 0.0653 |
| max log residual, middle | 0.1378 | 0.0890 | 0.0794 |
| max log residual, outer | **0.2697** | 0.1637 | 0.1470 |
| rings fitted / required | 8/8, 8/8, 8/8 | 8/8, 8/8, 8/8 | 8/8, 8/8, 8/8 |
| relative ∇·B | 4.76e-13 | 6.83e-13 | 4.85e-13 |
| core floors / repairs | 0 / 0 | 0 / 0 | 0 / 0 |
| ρ, W, σ ceilings | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |
| `added_E/M0` | 1.15e-6 | 8.79e-7 | 6.89e-7 |
| `boundary_E/M0` | 4.18e-3 | 4.24e-3 | 4.27e-3 |
| seconds | 1,104 | 2,003 | 3,289 |
| `--measure` verdict | **fail** | pass | pass |

**Point 1, guards at every grid. The nt=212 grid is inadmissible and is not
read.** Its outer band gives a maximum logarithmic residual of 0.2697 for a
guard of 0.25, exceeded by 0.0197. Every other guard holds there: `missing` is
0 in all three bands, the relative ∇·B is 4.76e-13, and the core shows zero
floors, zero repairs and zero ceiling. The target fails that grid for exactly
this reason and not for the rate: the assertion that trips is the per-band
residual guard, while `middle_error` is 0.1206, under the 0.15 tolerance. The
written rule and the binary therefore reject the same grid on the same
quantity. The nt=318 grid passes every guard and returns `verdict=pass`.

**Point 2, the residual must not grow with refinement. The inversion of
[10, 26] does not reappear.** The outer band falls monotonically, 0.2697 then
0.1637 then 0.1470, where the former domain rose, 0.249 at nt=318 then 0.4166
at nt=424. The middle band also falls, 0.1378 then 0.0890 then 0.0794. The
inner band is the one exception and it must be recorded: 0.0625, 0.0597, then
0.0653, a rise of 0.0056 at the finest grid. Read literally against the
heading of point 2 that is a growth; the body of the point defines the test as
the outer-band inversion that signalled the reflected wave, and the inner
figure stays about four times under the guard. It is reported here rather than
set aside, and it is not the reason the verdict below is negative.

**Point 3, the declared gate.** Unchanged and still met: deviation 0.0271 on
the middle band at the finest grid, nt=424, against 0.15. Runs 2 and 3 do not
touch that number. Recorded but deliberately not required by the rule, the
coarse grids satisfy it as well, 0.0457 at nt=318 and 0.1206 at nt=212.

**Point 4, convergence. Not evaluable.** The declared fit needs three
admissible grids and point 1 leaves two. Computed on the three grids anyway,
the middle band would give an order p = 2.94 and a limit A = 0.9870, that is
an extrapolated deviation of 0.0130, inside both declared windows. **That
result does not count**, for the same reason as the 1.08 rejected at nt=106
earlier in this document: it draws its most favourable number from a grid the
rule excludes. It is quoted so that a reader who sees the flattering figure
also sees it refused. What the two admissible grids do support, without a fit:
the middle median is monotone and its deviation decreases with refinement,
0.0457 then 0.0271.

**Point 5, the outer band is the discriminating one. It did not degrade the
way it did on [10, 26].** The wedge and dr are the same on both domains, so at
equal nt the mesh is the same and the cells per wavelength of each band are
identical to the three rows of the [10, 26] table above, 39.0 / 32.1 / 27.3 at
nt=212 through 78.0 / 64.2 / 54.6 at nt=424. The comparison is therefore grid
by grid at strictly equal resolution:

| outer band r=[19,21] | [10, 26] | [10, 44] |
|---|---|---|
| nt=212 median | not measurable (4/8) | 0.7569 (8/8) |
| nt=318 median | 0.2748 | **0.8818** |
| nt=424 median | 0.3984 | **0.9339** |
| nt=318 max log residual | 0.249 | **0.1637** |
| nt=424 max log residual | 0.4166 | **0.1470** |

The new domain is better at every grid and improves with refinement, where the
old one was unmeasurable at nt=212 and got worse from nt=318 to nt=424. The
failure at nt=212 is therefore not the inversion point 5 was written to catch:
it is ordinary under-resolution, 27.3 cells per wavelength averaged over the
band and a maximum gain of 8.32 over the run against 13.9 at nt=318 and 16.1
at nt=424. **The boundary diagnosis of Run 1 comes out of these two runs
strengthened, not weakened.**

**A new limit of the diagnostics, found at nt=212.** The eight ratios of its
outer band are bimodal: six rings fall monotonically from 0.7917 at r=19.125
to 0.6650 at r=20.375, then the last two jump to 1.0412 and 1.0511 at
r=20.625 and r=20.875, with residuals of 0.0586 and 0.0516, far below the
0.2697 of the other six. Their median, 0.7569, therefore describes no single
behaviour. With a maximum gain of 8.32 in that band the declared fit window,
gain between e^0.6 and e^3.0, barely fits, and this is the same class of
selection artefact as the nt=106 case rejected earlier — except that there
`missing = 0` caught it, whereas here all eight rings do produce a fit, so
that guard does not fire. No admissibility guard on the spread of the ratios
inside a band exists in the target, and one would have caught this. It is
recorded as a gap, and not introduced here as a new gate.

#### Convergence verdict

**Convergence on three grids is not established.** Three grids were declared,
three were computed, **two are admissible**. The protocol requires at least
three, so **S7 criterion A stays not validated on [10, 44]**, and the
pre-declared gates of Run 1 remain a confirmed diagnosis on one grid plus a
second admissible grid that agrees with it, not a convergence study.

The obstacle has again changed nature, and that is the useful result: it is no
longer the outer boundary at r=26, which these runs confirm was the cause of
the outer band failure; it is no longer the agreement of the rates in the
declared band, met at 0.0271; it is that **the coarsest of the three declared
grids does not resolve the outer band well enough for its fits to be read at
all**. Had the guard been dropped, the three-point fit would have delivered
every declared number. It was not dropped.

**What is still missing.**

* **A third admissible grid.** The grid that failed is the coarsest, so the
  sequence cannot be repaired downwards: it has to be extended upwards, which
  means a grid finer than nt=424. At constant nr=136, nt=530 would cost about
  (530/424)² times the 3,289 s of Run 1, that is roughly 86 min, and would
  give the admissible sequence 318, 424, 530. **No such run is declared
  here**: under the protocol a new grid is only usable if its reading rule is
  committed before it is launched, and that has not been done.
* `boundary_E/M0` now has the three announced values, 4.18e-3, 4.24e-3 and
  4.27e-3, varying by 2.1 % across a factor two in dθ. Being that insensitive
  to the mesh, it is not a discretisation artefact. There is still **no
  pre-declared threshold** for it, so it stays a recorded diagnostic and is
  read neither as a pass nor as a failure. `added_E/M0` falls with refinement,
  1.15e-6 then 8.79e-7 then 6.89e-7.
* **The monotone drift inside the outer band is not addressed**, as announced.
  At nt=318 it runs from 0.9234 at r=19.125 to 0.8406 at r=20.875, the same
  shape as the 0.9714 to 0.8981 of Run 1.
* **The inner band deviation grows with refinement on this domain too**,
  0.0288 then 0.0480 then 0.0530, which reproduces the 0.0376, 0.0525, 0.0594
  of [10, 26]. Being present on both domains, it is not a boundary effect.
  Point 4 requires a decreasing deviation of the middle band only, so this is
  not a declared failure, but it is the same open point already recorded in
  the verdict on [10, 26].
* None of this concerns the non-linear phase, which stays forbidden in 2D by
  Cowling's theorem.

### Run 4 — nt=530, declared before being launched

Runs 2 and 3 left convergence resting on two admissible grids, nt=318 and
nt=424, where the protocol requires three. The grid that failed guard 1 is the
**coarsest** of the three declared, so the sequence cannot be repaired
downwards: it has to be extended upwards. Run 4 supplies that third admissible
grid, and **this section fixes its reading rule, with every outcome, before it
is launched**, so the rule is verifiable in the git history and cannot be
adjusted to the result afterwards. It is the same device as commits `ed9239c`
and `315a3fb`.

**Nothing in the rule of `315a3fb` is modified by this section, and the
per-band residual guard stays at 0.25.** What follows adds the outcomes that
`315a3fb` did not have to foresee, because it did not know which grid would
fail.

**The run.** Same domain [10, 44], same dr = 0.25, so nr=136; only nt changes,
to 530. Everything else is held at the Run 1 values: wedge ±0.7 rad,
t_end = 300 M, seed 3e-6, λ = 3.6 M, k = 1.74533, 24 samples, tolerance 0.15.

```
grmhd_s7_mri_torus --measure --nt 530 --rin 10 --rout 44 --nr 136 --time 300 --tolerance 0.15 --verbose
```

That is 72,080 cells, dθ = 1.4/530 = 0.00264151, and cells per wavelength of
97.5 / 80.2 / 68.2 as the band mean of the inner, middle and outer bands, a
quarter more than nt=424 in each. Scaling the 3,289 s of Run 1 by (530/424)²
gives about **86 min** on ten threads, the cell count and the step count each
being proportional to nt. The nt=212 measurement showed that scaling to be
optimistic by a third downwards in nt; upwards it should hold better, but the
figure is an estimate and not a declared quantity.

**Convergence will be read on nt=318, 424 and 530.** The nt=212 grid stays
excluded by guard 1 and is not reinstated.

#### Reading rule, fixed here before measurement

**1. Guards at nt=530, unchanged from `315a3fb`.** Maximum logarithmic residual
under 0.25 in each of the three bands, `missing` = 0 per band, relative ∇·B
under 1e-12, and zero floors, zero repairs and zero ρ, W or σ ceiling in the
core. **A grid that violates any of these is not read at all**, its fits being
inadmissible. All four grids computed on this domain so far give exactly zero
floors, zero repairs and zero ceilings in the core, and a relative ∇·B between
4.76e-13 and 6.83e-13.

**2. If every guard holds, the grid is admissible and the following are read,
in this order.**

* **2a. The declared physical gate moves to nt=530**, because the rule of
  `315a3fb` sets it "on the median of the r = [16,18] band **at the finest
  grid**", and nt=530 becomes the finest. Deviation from 1 must be under 0.15.
  It is **not** re-anchored to nt=424 to keep the 0.0271 already in hand. That
  0.0271 stays recorded as the nt=424 value.
* **2b. Monotonicity.** The middle-band medians 0.954274 at nt=318 and
  0.972932 at nt=424 must be continued: m(530) must **exceed 0.972932** and its
  deviation from 1 must **decrease**, hence m(530) < 1.027068. A median below
  0.972932, or above 1.027068, breaks the monotone approach and is a declared
  failure of point 4 of `315a3fb`, to be written as such.
* **2c. The three-point fit, and its prediction recorded in advance.** Fitting
  A - B h^p on the three admissible grids with h = 1/nt, the observed order p
  must lie in [1, 3] and the extrapolated limit must satisfy |A - 1| < 0.15.
  On the two admissible grids alone the model already predicts m(530), and
  that prediction is written here before the measurement:

  | assumed order p | extrapolated A | predicted m(530) |
  |---:|---:|---:|
  | 1.0 | 1.0289 | 0.98413 |
  | 1.5 | 1.0075 | 0.98277 |
  | 2.0 | 0.9969 | 0.98157 |
  | 2.5 | 0.9907 | 0.98051 |
  | 3.0 | 0.9865 | 0.97958 |

  With m(318) and m(424) fixed, p is a monotone function of m(530), so the
  declared window p ∈ [1, 3] **is algebraically the same statement** as
  **m(530) ∈ [0.97958, 0.98413]**. That is a window 0.0046 wide, declared
  before the measurement, and it is the sharpest prediction this measurement
  chain has made. A median outside it means **the three medians are not
  described by a single power law**, which is to be recorded as a failure of
  the convergence model. It is **not** a failure of criterion A: `315a3fb`
  already states that this fit confirms and does not measure, three points for
  three parameters leaving zero degrees of freedom, and that the verdict rests
  on points 1 to 3. That subordination is not revised here, in either
  direction — the fit cannot rescue the verdict and cannot sink it.
* **2d. The outer band remains the discriminating one.** Its residual must
  continue to fall, after 0.1637 at nt=318 and 0.1470 at nt=424. Any increase
  is treated under point 3 below even when it stays under the 0.25 guard: it
  would mean the reflected-wave signature is returning at higher resolution,
  and it must be written down as such rather than tolerated because the gate
  still passes.
* **2e. The inner band's residual gets a third value.** It read 0.0597 at
  nt=318 then 0.0653 at nt=424, a rise already recorded against the literal
  heading of point 2 of `315a3fb`. Declared now, before seeing it: a value
  above 0.0653 makes that a monotone degradation of the inner band's fit
  quality under refinement, which must be recorded as an open failure of point
  2 read literally and which forbids quoting any extrapolated limit for the
  inner band; a value below 0.0653 makes the single rise at nt=424 scatter, and
  that reading is then equally fixed in advance. **Either way this is not a
  gate.** The only residual gate is the 0.25 of guard 1, and it is not moved.
* **2f. The inner band's deviation gets a fourth value**, after 0.0288, 0.0480
  and 0.0530. Declared now: if it keeps growing, the inner band is not
  resolution-converged on this domain either, the 5.3 % quoted at nt=424 is not
  a limit value, and no extrapolation of that band is quoted. Point 4 requires
  a decreasing deviation of the **middle** band only, so this is a recorded
  diagnostic and not a declared failure.

**3. If any guard fails, nt=530 is inadmissible and is not read.** Its medians
are not quoted as results, and no fit is performed on it. The declared
consequence depends on which guard failed, and all five cases are fixed here.

* **3a. Outer-band residual at or above 0.25.** It would have gone 0.1637,
  0.1470, then at least 0.25 — **that is the inversion of [10, 26] reappearing
  on [10, 44]**, which is exactly what point 2 of `315a3fb` was written to
  catch. Declared consequence: **the boundary explanation of Run 1 is
  incomplete**, the outer band's recovery at nt=424 cannot be attributed to the
  boundary at r=44 alone, and the domain [10, 44] is itself put back in
  question. This is the outcome that must fail if the Run 1 diagnosis is wrong,
  and it is the counter-test Run 4 carries in itself.
* **3b. Inner- or middle-band residual at or above 0.25.** Both have stayed at
  or under 0.1378 on all four grids measured on this domain, so this would be
  without precedent and would point at the scheme or at the fit window rather
  than at a boundary. Declared consequence: criterion A stays not validated and
  **the measurement chain itself is suspect**, to be diagnosed before any
  further grid is computed.
* **3c. `missing` above 0 in any band.** The maximum gain rises with
  refinement, 8.32 at nt=212 then 13.9 at nt=318 and 16.1 at nt=424, so rings
  are expected to keep producing fits. A missing ring would mean the declared
  fit window, gain between e^0.6 and e^3.0 with at least 5 samples, no longer
  brackets the growth at this resolution. Declared consequence: recorded as a
  window problem and not as a physical result, exactly as the 1.08 of nt=106
  was.
* **3d. Relative ∇·B at or above 1e-12.** Declared consequence: inadmissible,
  and constraint preservation at this resolution becomes the blocking issue,
  ahead of criterion A.
* **3e. Any nonzero floor, repair or ceiling in the core.** All four grids on
  this domain give exactly zero. Declared consequence: recorded as the
  resolution at which the core stops being clean, and criterion A stays not
  validated.

**4. No substitution, in any outcome.** If nt=530 is inadmissible, this rule
does **not** permit falling back on the sequence 212, 318, 424, nor on a
two-grid fit over 318 and 424, nor on relaxing the 0.25 guard, nor on moving
the declared gate back to nt=424. Convergence would then still rest on two
admissible grids, **criterion A would stay not validated**, and the next step
would require a further run declared in advance in the same way as this one.

**5. The verdict, in advance, for the one favourable outcome.** If every guard
of point 1 holds at nt=530 and points 2a and 2b are met, then **convergence is
established on three admissible grids on [10, 44] and S7 criterion A is
declared valid on that domain**, with the extrapolation of 2c as a
confirmation and not as a measurement. No other outcome produces that
declaration.

**The counter-test is unchanged and already in hand**: the nt=424 reference on
[10, 26], same dr, same seed, same duration, differing only by the outer
boundary, gives an outer residual of 0.4166 and the target returns `fail`.
Moving the boundary stays the only change that separates a pass from a
failure.

**What Run 4 will not settle, whatever it returns.** `boundary_E/M0` will have
a fourth value after 4.18e-3, 4.24e-3 and 4.27e-3, and still **no
pre-declared threshold**, so it stays a recorded diagnostic. The monotone drift
inside the outer band, 0.9714 to 0.8981 at nt=424 and 0.9234 to 0.8406 at
nt=318, is not addressed. The absence of any guard on the spread of the ratios
inside a band, which let the bimodal outer band of nt=212 reach a median at
all, is recorded as a gap and is **not** repaired by this run. And none of this
concerns the non-linear phase, which stays forbidden in 2D by Cowling's
theorem.

### Run 4 — result, read by the rule declared above

The rule of the section above was committed at `fc7f9fe` before this grid was
launched, and nothing in it was touched afterwards. The grid actually computed
is the declared one: `grid=136x530 domain=[10,44] wedge=0.7
dtheta=0.00264151 lambda=3.6 k=1.74533 seed=3e-06 t_end=300`, 72,080 cells,
cells per wavelength of 97.5 / 80.3 / 68.2 as band means against the
97.5 / 80.2 / 68.2 announced. It took **4,396 s on ten threads**, 73 min
against the roughly 86 min estimated; the (nt/424)² scaling, optimistic by a
third downwards in nt, is pessimistic by 15 % upwards. The estimate was
declared as an estimate and is not read as a result.

| | nt=318 | nt=424 | **nt=530** |
|---|---:|---:|---:|
| cells | 43,248 | 57,664 | **72,080** |
| cells per λ, band mean, inner / middle / outer | 58.5 / 48.2 / 40.9 | 78.0 / 64.2 / 54.6 | **97.5 / 80.3 / 68.2** |
| inner r=[13,15] median | 1.0481 | 1.0530 | **1.0558** |
| middle r=[16,18] median | 0.9543 | 0.9729 | **0.98156** |
| outer r=[19,21] median | 0.8818 | 0.9339 | **0.9591** |
| max log residual, inner | 0.0597 | 0.0653 | **0.0647** |
| max log residual, middle | 0.0890 | 0.0794 | **0.0750** |
| max log residual, outer | 0.1637 | 0.1470 | **0.1406** |
| rings fitted / required | 8/8, 8/8, 8/8 | 8/8, 8/8, 8/8 | **8/8, 8/8, 8/8** |
| relative ∇·B | 6.83e-13 | 4.85e-13 | **6.33e-13** |
| core floors / repairs | 0 / 0 | 0 / 0 | **0 / 0** |
| ρ, W, σ ceilings | 0, 0, 0 | 0, 0, 0 | **0, 0, 0** |
| `added_E/M0` | 8.79e-7 | 6.89e-7 | **5.86e-7** |
| `boundary_E/M0` | 4.24e-3 | 4.27e-3 | **4.29e-3** |
| seconds | 2,003 | 3,289 | **4,397** |
| `--measure` verdict | pass | pass | **pass** |

**Point 1, guards. Every guard holds, so the grid is admissible.** Maximum
logarithmic residual 0.0647 / 0.0750 / 0.1406 against 0.25; `missing` = 0 in
the three bands, 8 rings fitted out of 8 required in each; relative ∇·B of
6.33e-13 against 1e-12, that being the maximum over the whole run and not only
its final value; zero floors, zero repairs and zero ρ, W or σ ceiling in the
core, at every one of the 24 checkpoints as well as in the closing audit. All
24 fitted rings give a positive s/Ω, between 0.867 and 0.937, and `dBdv`
carries the correct sign on every one of them, from -1.044 in the inner band
to -0.542 in the outer.

**Point 2a, the declared gate, moved to the finest grid as the rule requires.**
The finest grid is now nt=530 and the gate is read there: `middle_error` =
**0.0184** against a tolerance of 0.15. It was not re-anchored to nt=424 to
keep the 0.0271 already in hand; that 0.0271 stays recorded as the nt=424
value, and 0.0184 is the number this measurement reports.

**Point 2b, monotonicity. Met.** The middle medians read 0.954274, 0.972932
then **0.981564**: the last exceeds 0.972932 as required and stays well under
the 1.027068 that would have signalled an overshoot. The deviation from 1
decreases at each refinement, 0.0457 then 0.0271 then 0.0184.

**Point 2c, the pre-declared window. Hit.** The window written down before the
measurement was **m(530) ∈ [0.97958, 0.98413]**, 0.0046 wide, algebraically
equivalent to the declared p ∈ [1, 3]. The measurement gives **0.981564**,
inside it. The three-point fit on the three admissible grids returns an
observed order **p = 2.002** and an extrapolated limit **A = 0.9969**, that is
|A - 1| = 0.0031 against the declared 0.15. The row of the declared table for
an assumed second order predicted 0.981568 and the measurement gives 0.981564,
**an agreement of 4e-6**, so the scheme is second order on this problem to the
precision this chain can resolve.

That agreement does **not** promote the fit. Three points for three parameters
still leaves zero degrees of freedom and no residual to examine, and
`315a3fb` subordinated the fit to points 1 to 3. `fc7f9fe` fixed in advance
that this subordination would not be revised **in either direction**, so a
spectacular confirmation counts no more than a poor one would have: it
confirms, it does not measure. Testing the order itself still requires a
fourth admissible grid.

**Point 2d, the outer band. Met.** Its residual continues to fall, 0.1637 then
0.1470 then **0.1406**, and its median continues to rise, 0.8818 then 0.9339
then 0.9591. Nothing of the reflected-wave signature returns at higher
resolution.

**Point 2e, the inner band's residual, read in the direction fixed in
advance.** The declared alternative was: above 0.0653, a monotone degradation;
below, the single rise at nt=424 was scatter. The measurement gives
**0.0647**, below. **The literal failure of point 2 recorded on the inner band
at nt=424 is therefore closed as scatter**, by a reading fixed before the
number was known, and the inner residual is flat across the three admissible
grids, 0.0597, 0.0653, 0.0647.

**Point 2f, the inner band's deviation, likewise.** It reads 0.0480, 0.0530
then **0.0558**: it kept growing. By the reading declared in advance, the
inner band is **not resolution-converged on this domain**, the 5.3 % quoted at
nt=424 is not a limit value, and **no extrapolated limit for that band is
quoted here** — the rule withholds it, and it is withheld. This is a recorded
diagnostic and not a declared failure, point 4 requiring a decreasing
deviation of the middle band only.

#### Verdict

Point 5 of `fc7f9fe` stated the one favourable outcome in advance: guards of
point 1 holding at nt=530, plus 2a, plus 2b. **All three are met**, and 2c and
2d are met as well while 2e resolved in the favourable direction. Therefore,
by the rule committed before the measurement:

**Convergence is established on three admissible grids on the domain [10, 44],
and S7 criterion A is declared valid on that domain.**

The chain that gets there is worth stating plainly, because each link was
fixed before the link was tested. The outer band's failure was diagnosed as a
boundary artefact by Run 1 and the diagnosis was confirmed, not assumed: at
strictly equal mesh the outer median went from 0.2748 to 0.8818 at nt=318 when
the boundary moved from r=26 to r=44, and the counter-test still fails, the
nt=424 reference on [10, 26] giving an outer residual of 0.4166 and
`verdict=fail`. The coarsest declared grid was then excluded by the residual
guard rather than being read, and the guard was not relaxed to recover it.
The replacement grid was declared with every outcome written down, including
the five ways it could have been inadmissible, and it came back admissible on
all of them.

**What this verdict does not cover.**

* **The inner band is not resolution-converged**, by its own declared reading
  at point 2f: its deviation grows at every refinement, 0.0480, 0.0530,
  0.0558. Criterion A is declared on the pre-declared band, r = 16 to 18, and
  the inner band's agreement is a recorded diagnostic that is still drifting.
  The same pattern appears on [10, 26], 0.0376, 0.0525, 0.0594, so it is not a
  property of this domain.
* **The observed order is confirmed, not measured.** p = 2.002 rests on three
  points and three parameters. A fourth admissible grid would be needed to
  test it, and none is declared here.
* `boundary_E/M0` now has four values, 4.18e-3, 4.24e-3, 4.27e-3 and 4.29e-3,
  varying by 2.5 % across a factor two and a half in dθ. It is therefore not a
  discretisation artefact, and it still has **no pre-declared threshold**, so
  it stays a recorded diagnostic read neither as a pass nor as a failure.
  `added_E/M0` keeps falling with refinement, 1.15e-6, 8.79e-7, 6.89e-7,
  5.86e-7.
* **The monotone drift inside the outer band is not addressed**, as announced.
  At nt=530 it runs from 0.9872 at r=19.125 to 0.9356 at r=20.875.
* **No guard on the spread of the ratios inside a band exists**, the gap that
  let the bimodal outer band of nt=212 produce a median at all. Run 4 does not
  repair it, as declared.
* **None of this concerns the non-linear phase**, which stays forbidden in 2D
  by Cowling's theorem. Criterion A is a linear-growth measurement and is
  declared valid as such and no further.

### Why the inner band does not converge — diagnosis and ordered plan

The inner band r = [13,15] is the one quantity criterion A leaves drifting. Its
deviation from the prediction **grows** at every refinement, 0.0480 at nt=318,
0.0530 at nt=424, 0.0558 at nt=530, and the same pattern appears on [10, 26],
0.0376, 0.0525, 0.0594. This section diagnoses it from the measurements
already in hand, excludes what can be excluded with numbers, and fixes the
reading rule of each diagnostic run **before** any of them is launched. No run
is launched by this section.

#### What the existing data already shows

The excess over the prediction is not a property of the band: it is a decaying
function of radius, anchored where the seeded field reaches full strength.
`radialBand(r) = smoothstep(r, 10, 12) * (1 - smoothstep(r, 24, 26))`, so the
field ramps from zero at r=10 to full strength at **r=12**, and `bandLo`=12 and
`bandHi`=24 are fixed defaults that are **not exposed on the command line**.

| r | r - 12 | ratio at nt=530 | excess |
|---:|---:|---:|---:|
| 13.125 | 1.125 | 1.0757 | **+7.57 %** |
| 13.375 | 1.375 | 1.0747 | +7.47 % |
| 13.625 | 1.625 | 1.0585 | +5.85 % |
| 13.875 | 1.875 | 1.0705 | +7.05 % |
| 14.125 | 2.125 | 1.0531 | +5.31 % |
| 14.375 | 2.375 | 1.0487 | +4.87 % |
| 14.625 | 2.625 | 1.0355 | +3.55 % |
| 14.875 | 2.875 | 1.0217 | +2.17 % |
| *15.125 to 15.875* | | *built but never fitted* | |
| 16.125 | 4.125 | 0.9811 | **-1.89 %** |
| 16.875 | 4.875 | 0.9793 | -2.07 % |

Four facts follow, and they point the same way.

1. **The excess decays with distance from r=12** and crosses zero between
   r=15 and r=16, which falls in the four rings that are built but never
   fitted. Beyond it the middle band sits on a small negative plateau. **A
   systematic error budget predicts no sign change.**
2. **The excess grows as dθ is refined, at a fixed ring.** At r=13.125 it
   reads +6.25 %, +6.77 %, +7.42 % then +7.57 % at nt=212, 318, 424 and 530.
   That is precisely the signature this document established for the outer
   band on [10, 26]: a mesh resolving a disturbance ever better instead of
   damping it numerically. A physical systematic would be
   resolution-independent.
3. **Both domains share the suspect region.** [10, 26] and [10, 44] have the
   same inner boundary at r=10 **and** the same envelope ramp [10, 12], which
   is why the inner band behaves identically on both while the outer band was
   cured by moving a boundary the two domains did **not** share.
4. **The outer analogue is benign at 12.5 cells.** The ramp-down at [24, 26]
   sits 12.5 cells from the outer band's edge at r=20.875 and the outer band
   converges; the ramp-up at [10, 12] sits **4.5 cells** from the inner band's
   edge at r=13.125. The asymmetry is in the setup, not in the physics.

#### What is excluded, with numbers

* **Non-linearity is excluded.** At the end of the declared fit window, gain
  e^3.0, the perturbation reaches **0.57 %** of v_A in the inner band, against
  0.82 % in the middle and 1.10 % in the outer: the inner band is the *least*
  non-linear of the three inside the window. Its total gain of 257 is reached
  only after the window closes, at 63 % of the run.
* **Under-resolution of the band itself is excluded.** The inner band has the
  **most** cells per wavelength of the three, 97.5 against 80.3 and 68.2, and
  it is the only one that does not converge.
* **The reference's error budget is excluded, and this is new with Run 4.**
  The middle band converges to 0.9969, so the local Newtonian WKB reference is
  good to **0.3 %** there, where v_φ² = 4.8 % and 1/kH = 0.068. In the inner
  band those two are 6.4 % and 0.091, larger by a factor 1.33 each. For the
  same reference to be wrong by 6.5 % in the inner band and 0.3 % in the
  middle, its error would have to scale as the **10.8th power** of those
  quantities. No credible budget behaves that way, so neither the Newtonian
  dynamics nor the WKB locality of the reference can be the cause. Before Run 4
  this argument was unavailable, the middle band's own 10.8 % deficit being
  indistinguishable from a reference error.
* **Eigenstructure mismatch is excluded, and the figure that suggested
  otherwise was a convention error.** This was the one open inconsistency of
  this section and it is now closed, by re-measurement rather than by argument.
  Recomputing the [10, 26] grid at nt=424 on 30 November 2026 reproduces its
  committed numbers exactly, the 0.2 to 1.9 % of the middle band included, so
  no figure was mistyped. The comparison divided by s_predicted instead of the
  measured s, which folds the rate error into the eigenstructure test and, in
  that band, cancelled against it. Against -k b_z/s_measured the deviation on
  [10, 44] at nt=530 is **6.3 to 10.7 %** in the inner band, 10.7 to 14.3 % in
  the middle and 18.0 to 18.9 % in the outer; on [10, 26] at nt=424 it is
  **5.9 to 12.4 %** inner and 7.5 to 13.9 % middle. **The inner band is the
  best of the three on both domains**, so the eigenstructure does not single it
  out and cannot be the cause of its excess. Both quoted ranges were correct
  measurements of the same quantity on two domains; the quantity was the wrong
  one.

#### Leading cause, and the three candidates inside r <= 12

The excess is a disturbance launched from inside r <= 12 and resolved better as
dθ is refined. Three candidates live there, and no measurement in hand
separates them:

* **(a) the envelope ramp [10, 12]**, 8 cells wide at dr=0.25, whose radial
  gradient in b_z and whose seed amplitude taper both sit 4.5 cells from the
  band edge;
* **(b) the inner radial boundary at r=10**, 12.5 cells from the band edge,
  against the 5 cells that destroyed the outer band on [10, 26];
* **(c) radial under-resolution of (a) and (b) at dr=0.25**, never refined:
  every grid of this whole study refined dθ alone. The document already records
  that nr=40 instead of 64 moved the inner band to 1.1142, so radial
  resolution demonstrably moves this band by several per cent.

#### Ordered plan, each run's reading rule fixed here before measurement

The guards of point 1 of `315a3fb` apply unchanged at every grid below, the
residual guard stays at 0.25, and **criterion A's declared band r = [16,18],
its gate of 0.15 and its verdict are not touched by any of these runs.** Every
run below changes exactly one thing and every one of them *adds* information;
none weakens the physics.

**D1 — instrument the four unfitted rings. One change, output only.** Fit and
print the rings in the gaps r in (15,16) and (18,19) as **diagnostic rings that
never enter a group median or a gate**. They are already built; only the fit
and the printing are added, after the group loop and over rings that belong to
no group, so no median, no residual guard and no gate can see them.

*Grids.* **nt=530 and nt=318**, nr=136, domain [10, 44], every other parameter
at the Run 1 values. Both are grids already measured and already admissible,
which makes each run its own regression test: every `fit` line, every group
median and every residual **must reproduce** the committed values of `6218c2d`
and `2a579dc` to the digits printed there. Any difference is a bug in the
change and the shape is then not read at all. About 73 min and 33 min.

*Reading rule, fixed here before measurement.* The guards of point 1 must hold
at each grid or that grid is not read. The excess over the prediction at the
two rings that bracket the gap is **+2.17 % at r=14.875 and -1.89 % at
r=16.125 at nt=530**, and **+0.52 % and -4.48 % at nt=318**; those are measured
values already in hand, and the prediction concerns only the four rings between
them, r = 15.125, 15.375, 15.625 and 15.875.

* **At nt=530**: the four interpolate monotonically from +2.17 % to -1.89 %,
  within the +-1 % ring-to-ring scatter already visible inside the inner band,
  and the sign change falls between r = 15.2 and r = 15.8. Straight-line
  interpolation of the two bracketing values puts it at r = 15.54.
* **At nt=318**: the four interpolate monotonically from +0.52 % to -4.48 %,
  same +-1 % scatter, and the sign change falls at **r = 15.0 +- 0.25**, that
  is at or just below the first gap ring, so at nt=318 all four may legitimately
  be negative. Straight-line interpolation puts it at r = 15.01.

**The two windows are different because the measured brackets are different,
and they are written down here before the gap rings are fitted.** That the
crossing moves outward from r = 15.0 to r = 15.5 as dθ is refined is itself
part of the signature of a disturbance being resolved rather than damped, and
D1 tests whether the four rings in between follow it.

If both grids interpolate as declared, the excess is **one smooth radial
profile anchored at r <= 12** and D2 to D4 proceed. If either grid shows a
jump, a second sign change, or scatter beyond +-2 %, the single-profile
hypothesis is **wrong**, this plan stops, and it is rewritten before anything
else is run. If a gap ring produces no fit at all, the shape is **incomplete**
at that radius: it is recorded as such and is read neither as a confirmation
nor as a refutation.

**D2 — refine dr. One change.** nt=318 held, nr from 136 to 272, so dr from
0.25 to 0.125 on [10, 44]. The ramp goes from 8 to 16 cells, the band-to-
boundary separation from 12.5 to 25 cells, and dr/r halves. The mesh stays
dθ-limited for the time step, r dθ = 0.044 at r=10 against dr = 0.125, so the
step count is unchanged and the cost is about **2 x 2,003 s, near 67 min**.
*Reading rule.* Primary quantity: the inner-band median, 1.0481 at
nt=318/nr=136. The threshold is fixed here at **0.01**, which is above the
scatter of a median over 8 rings and is 18 % of the 0.0558 excess to be
explained. If the inner median moves by more than 0.01 towards 1, **radial
discretisation is a material contributor** and the convergence study of the
inner band must be redone in both mesh directions. If it moves by less than
0.01, **dr=0.25 is exonerated** at this radius and candidate (c) is removed.
The middle median is reported in both cases: its gate has 0.1316 of margin so
no plausible shift threatens it, but if it moves by more than 0.01 the
convergence study of criterion A itself must be repeated in two directions,
and that is stated here so it cannot be waved away later.

**D3 — move the inner radial boundary. One change.** r_in from 10 to 8 at
constant dr=0.25, constant nt=318 and constant `bandLo`=12, so the ramp stays
at [10, 12] in the same physical place while the boundary moves 8 cells away
from it. nr = 144. Cost: cells x 1.06 and steps x 1.25 since the step follows
r_min dθ, about **2,650 s, near 44 min**.
*Declared risk and its consequence.* The torus core begins at r = 7.7, so a
boundary at r=8 sits just inside the core instead of in the surface. **If any
floor, repair or ceiling appears in the core, the grid is inadmissible by
guard 1 and this test is void** — it is not reinterpreted, and the retry moves
the boundary to r=9, still inside the surface.
*Reading rule.* Same 0.01 threshold on the inner-band median. Above it, the
boundary at r=10 contaminates the inner band, the exact mirror of Run 1, and
the cure is a domain change. Below it, **the boundary is exonerated** and
candidate (a) is the only one of the three left.

**D4 — move the envelope ramp. One change.** `bandLo` from 12 to 11, so the
ramp becomes [9, 11], run with the boundary already at r=8 from D3 so the ramp
stays entirely inside the domain and the field still vanishes at the boundary.
The band edge at r=13.125 then sits 8.5 cells from the ramp end instead of 4.5.
This needs `bandLo` and `bandHi` exposed as options, a change that only **adds
a knob**: the defaults stay 12 and 24, so every run already recorded in this
document stays reproducible unchanged.
*D4 cannot be run before D3, and that was found only when the knob was built.*
The envelope ramps up over [bandLo-2, bandLo], so `bandLo` = 11 puts the foot
of the ramp at r = 9, **outside a domain that starts at r = 10**. The field
would then be clipped by the inner boundary instead of vanishing there, which
is a different perturbation and not a ramp moved further from the band. The
option therefore refuses it: the binary now checks that
[bandLo-2, bandHi+2] fits inside [rIn, rOut] and throws otherwise, so the
dependency is enforced by the code and not only by this paragraph. **D4 is
admissible only on a domain whose inner boundary is at r <= 9, which is D3's
grid**, and running it on D3's grid is also what keeps D4 a one-change test.
*Reading rule.* Declared: if the excess at r=13.125 falls by at least a third,
from +7.57 % to below +5.0 %, **the ramp is the source** and the setup must
place the measured band further from it. If it moves by less than the +-1 %
ring scatter, the ramp is exonerated as well. **Declared in advance**: moving
`bandLo` changes the equilibrium, so this run is **not** a grid of criterion
A's convergence study and its middle median is **not** comparable with the
0.9543 / 0.9729 / 0.98156 sequence. It is a diagnostic and nothing else.

**If all three candidates are exonerated.** Then the excess is not an artefact
of the setup and the reference is wrong in the inner band after all, against
the 10.8th-power argument above. The response is then to **improve the
reference, not to weaken the measurement**: solve the dispersion relation with
the relativistic terms in the comoving frame, and treat the radial structure
non-locally instead of ring by ring. Narrowing the band, loosening the
tolerance or shortening the run are **not** options and are refused here in
advance.

**What this plan does not address.** The monotone drift inside the outer band,
0.9872 to 0.9356 at nt=530, is a separate open point. The absence of a guard on
the spread of ratios inside a band stays a recorded gap. And none of this
concerns the non-linear phase, forbidden in 2D by Cowling's theorem.

### Remaining limits of this measurement

* The middle band is not converged at 64.2 cells per vertical wavelength:
  0.8919 at nt=424 after 0.8473 at nt=318, the rise continues. Testing the
  extrapolation to 0.938 requires a fifth grid, nt=530, that is about three
  hours on this CPU. It has not been done.
* **Superseded by Run 1.** This limit used to read: the outer band needs more
  time, not resolution, since at nt=424 it has 54.6 cells per wavelength, more
  than the inner band at nt=212, and stays at 0.398 with a residual of 0.417.
  Both halves of that diagnosis were wrong. Moving the outer boundary from
  r=26 to r=44 at constant dr, nt and t_end brings the band to 0.9339 with a
  residual of 0.1470: the cause was the boundary five cells from the band
  edge, not the mesh and not the clock. The figures 0.398 and 0.417 stand as
  measurements on [10, 26]; their interpretation does not.
* **The new domain [10, 44] has one grid, not three.** The protocol requires
  convergence on at least three. Criterion A is therefore still not declared
  valid, although every pre-declared gate now holds, and the two further
  grids are the next measurement.
* `boundary_E/M0` = 4.27e-3 on Run 1 has **no pre-declared threshold** and no
  baseline. It is recorded, not read.
* The direct test of elapsed time is **impossible on the default domain**.
  `--time 600` aborts at t = 572.9 M on the inner radial boundary;
  `--time 540` completes but leaves the linear regime, with 266,660 floors in
  the core against zero at 300 M. The setup holds 300 M and degrades between
  300 and 460 M. The test requires the horizon-penetrating domain, where
  nr=172 is necessary so as not to degrade dr in the process, and whose real
  cost remains to be measured.
* The analytic reference is **local Newtonian** with the relativistic rotation
  law. The full relativistic dispersion relation in the comoving frame is not
  derived here, and the deviations of +5.9 % and -10.8 % are therefore not
  decomposed between their causes, only bounded in modulus by them. Their
  opposite signs remain unexplained.
* The default domain is a meridional patch: inner radial boundary at r=10,
  hence **outside the horizon and not causally excluded**, and θ
  boundaries at ±0.7 rad where the field is zero through the ρ_FM joint.
  The paired difference cancels the background, readjustment and boundary
  transients included, at first order in the seed, but not beyond.
* β goes down to 56 in the inner band: the initial equilibrium is perturbed
  at the level of 2 %, and that is precisely what the paired runs neutralise.
* None of this concerns the non-linear phase. The saturation of the channel
  mode and sustained turbulence remain **forbidden in 2D by Cowling's
  theorem** and require 3D.

### D1 — result, read by the rule declared above

Both grids were computed with the rule of the section above already in the git
history, at commit `133f50f`, and with the instrumentation at `13a2d01`.
Nothing in the rule was touched afterwards.

```
grmhd_s7_mri_torus --measure --nt 530 --rin 10 --rout 44 --nr 136 --time 300 --tolerance 0.15 --verbose
grmhd_s7_mri_torus --measure --nt 318 --rin 10 --rout 44 --nr 136 --time 300 --tolerance 0.15 --verbose
```

**The regression test declared with the change passes exactly.** Stripping the
new `diag` lines and the wall-clock line, the nt=530 log is **identical, line
for line**, to the log of Run 4 committed at `6218c2d`, and the nt=318 log is
identical to the log of Run 2 committed at `2a579dc`: every `fit` line, every
`group` line, every `@invariant` line, the closing audit and the `criterion`
line. Both return `verdict=pass`. The diagnostic rings therefore touch no
median, no guard and no gate, as declared. Only the wall clock differs,
4,288 s against 4,397 s and 1,619 s against 2,003 s; it is not a declared
quantity and the arithmetic is bit for bit the same.

#### The declared reading, grid by grid

The prediction concerned the four rings of the gap r in (15,16), their two
bracketing values being measurements already in hand.

| | 14.875 | **15.125** | **15.375** | **15.625** | **15.875** | 16.125 |
|---|---:|---:|---:|---:|---:|---:|
| excess at nt=530 | +2.167 % | **+0.671** | **-0.102** | **-1.124** | **-1.786** | -1.888 % |
| deviation from the chord | | -0.685 | -0.647 | -0.858 | -0.709 | |
| excess at nt=318 | +0.518 % | **-0.991** | **-2.447** | **-3.265** | **-4.054** | -4.479 % |
| deviation from the chord | | -0.510 | -0.966 | -0.785 | -0.574 | |

**Monotonicity, both grids: met.** At nt=530 the six values run +2.167, +0.671,
-0.102, -1.124, -1.786, -1.888, and at nt=318 they run +0.518, -0.991, -2.447,
-3.265, -4.054, -4.479. Both sequences are strictly decreasing, with no jump
and no second sign change.

**The declared windows on the sign change: both hit.** At nt=530 the crossing
falls between r=15.125 and r=15.375, at **r = 15.34** by straight-line
interpolation, inside the declared [15.2, 15.8]; the rule's own straight-line
prediction was 15.54. At nt=318 it falls between r=14.875 and r=15.125, at
**r = 14.96**, inside the declared 15.0 +- 0.25; the rule's prediction was
15.01. The two windows were different because the measured brackets were
different, and both were written down before these four rings were fitted.

**The declared +-1 % scatter: met, and it is not scatter.** The four deviations
from the straight chord are -0.685, -0.647, -0.858 and -0.709 at nt=530 and
-0.510, -0.966, -0.785 and -0.574 at nt=318. All eight lie inside +-1 %, but
they also all carry the **same sign** and nearly the same magnitude, about
-0.7 %. That is not ring-to-ring scatter: it is a gentle, consistent convexity
of one curve. The declared rule asked for a smooth profile and got something
smoother than it asked for.

#### Verdict

**The single-profile hypothesis is confirmed on both grids. The excess is one
smooth radial profile anchored at r <= 12, and D2 to D4 proceed**, D4 only
after D3 for the reason recorded above. By the rule committed at `133f50f`,
nothing here stops the plan and nothing here is rewritten.

#### What the continuous profile additionally shows, which was not predicted

With the gaps filled, the ratio is now known at all 32 rings between r=13.125
and r=20.875 with no hole. Three facts follow that **the declared rule did not
foresee**, and they are recorded as such: they are observations, not
predictions met, and they must not later be quoted as though they had been
declared.

**1. The profile is two declines with a plateau between them, and the declared
band sits on the plateau.** At nt=530: a steep fall from +7.57 % at r=13.125
to -1.89 % at r=16.125, then a plateau at -1.9 +- 0.4 % across r = 16.1 to
18.9, then a second fall to -6.44 % at r=20.875. At nt=318 the same shape, from
+6.77 % down to -4.48 %, a plateau at -4.5 +- 0.6 %, then a fall to -15.9 %.
The pre-declared measurement band r = [16,18] is therefore **the one radial
interval of the whole measured domain where the ratio is flat**. It was chosen
before any of this was visible, for the stated reason that it is the compromise
between relativistic corrections inwards and WKB locality outwards, and that
choice turns out to sit between the two declines. This is recorded as a caution
as much as a vindication: the flatness of the band is a property of lying
between two disturbances, not evidence that they are absent, and the plateau's
own level still moves with resolution, -4.5 % then -1.9 %.

**2. Refinement moves the whole profile upwards, by an amount that grows
outwards.** From nt=318 to nt=530 the signed excess rises at **every one of the
32 rings**: +0.80 % at r=13.125, +1.65 % at r=14.875, +1.66 % at r=15.125,
+2.59 % at r=16.125, +3.11 % at r=17.875, +9.51 % at r=20.875. One
single-signed correction, monotone in radius.

**3. Therefore the inner band not converging and the outer band converging are
the same correction with opposite signs.** The profile is positive inside
r = 15 and negative outside it, so one upward correction makes the deviation
from 1 shrink everywhere outside r = 15.125 and **grow** everywhere at or
inside r = 14.875. Ring by ring, |excess| decreases with refinement at all 24
rings from r=15.125 outwards and increases at all 8 rings from r=14.875
inwards. **The dividing line falls inside the gap that was never fitted**,
which is exactly why it had never been seen: before D1 the boundary between the
converging and the diverging part of the domain was invisible.

That reframes the question the ordered plan has to answer. It is no longer "why
does the inner band behave differently", since nothing about the inner band's
response to refinement is special once the profile is continuous: it is **why
the uncorrected profile is positive inside r = 15**. A positive excess anchored
where the envelope reaches full strength is still what has to be explained, and
D2 to D4 still separate the three candidates inside r <= 12. The shift is not a
pure truncation error of the vertical mesh either: r² grows by a factor 2.5
from r=13.125 to r=20.875 while the shift grows by a factor 12. No model of it
is proposed here.

#### What D1 does not settle

* **Nothing about the cause.** D1 was declared as a shape test and it tested a
  shape. Which of the ramp, the inner boundary or dr=0.25 launches the
  disturbance is untouched, and that is what D2 and D3 are for.
* **The second gap, r in (18,19), was not covered by the prediction.** Its four
  rings read -3.57, -4.61, -5.28 and -5.96 % at nt=318 and -0.83, -1.40, -0.49
  and -0.83 % at nt=530. The first of them sits about 1.1 % above its inner
  neighbour on both grids, and at nt=530 the four are not monotone. Their
  logarithmic residuals climb through this gap, 0.0900 to 0.1219 at nt=530 and
  0.1028 to 0.1397 at nt=318, so features of order 1 % there are not separable
  from the quality of the fit itself. **No reading was declared for them and
  none is taken.**
* **The absence of a guard on the spread of the ratios inside a band** is
  untouched, as is the monotone drift inside the outer band, which the filled
  profile now shows beginning inside the (18,19) gap rather than at the band
  edge.
* **The dB/dv systematic recorded earlier is untouched.** The diagnostic rings
  carry the same signature, |dB/dv| below -k b_z/s_measured, and they are not
  used to study it.
* **Criterion A is unaffected in both directions.** Its band, its gate, its
  guards and its verdict are the ones committed at `6218c2d`, and the regression
  test above is the proof that this run changed none of them.

### D3 — result, read by the rule declared above

The rule was in the git history at `133f50f` before this grid was launched and
nothing in it was touched afterwards. The grid computed is the declared one,
`grid=144x318 domain=[8,44]`, with dr=0.25, nt=318 and `bandLo`=12 all held,
so the envelope ramp stays at [10,12] in the same physical place while the
inner boundary moves 8 cells away from it.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 144 --time 300 --tolerance 0.15 --verbose
```

**The declared risk did not materialise.** The torus core begins at r = 7.7, so
the boundary at r = 8 sits just inside the core, and the rule made the grid
void if any floor, repair or ceiling appeared there. The core holds 8,842 cells
on this grid and reports `floors=0 repairs=0` in the closing audit and
`core_floors=0 core_repairs=0 rho=0 W=0 sigma=0` at every one of the 24
checkpoints. The retry at r = 9 was therefore not triggered, and the decision
was taken by the launch script from the log, not by a later reading.

**Point 1, guards. Every guard holds, so the grid is admissible and is read.**
Maximum logarithmic residual 0.0418 / 0.0860 / 0.1676 against 0.25; `missing` =
0 and 8 rings fitted out of 8 required in each band; relative ∇·B of 6.83e-13
against 1e-12 as a maximum over the whole run; zero floors, repairs and
ceilings in the core. `verdict=pass`.

| | baseline, r_in=10, nr=136 | **D3, r_in=8, nr=144** |
|---|---:|---:|
| cells | 43,248 | **45,792** |
| inner r=[13,15] median | 1.04805 | **1.02821** |
| middle r=[16,18] median | 0.95427 | **0.97444** |
| outer r=[19,21] median | 0.88184 | **0.91455** |
| worst log residual, inner | 0.0597 | **0.0418** |
| worst log residual, middle | 0.0890 | **0.0860** |
| worst log residual, outer | 0.1637 | **0.1676** |
| rings fitted / required | 8/8, 8/8, 8/8 | **8/8, 8/8, 8/8** |
| relative ∇·B | 6.83e-13 | **6.83e-13** |
| core floors / repairs | 0 / 0 | **0 / 0** |
| ρ, W, σ ceilings | 0, 0, 0 | **0, 0, 0** |
| `added_E/M0` | 8.79e-7 | **9.49e-7** |
| `boundary_E/M0` | 4.24e-3 | **3.45e-3** |
| seconds | 1,619 | **1,947** |
| `--measure` verdict | pass | **pass** |

The comparison is exact where it has to be: the predicted rate is **identical
to the last printed digit at all 32 rings**, the ring radii are the same because
dr is unchanged and r = 13.125 is a cell centre on both grids, and the fit
window, the guards and the band definitions are untouched.

#### The declared reading

The declared primary quantity was the inner-band median, 1.0481 at
nt=318/nr=136, with a threshold of 0.01. It reads **1.02821**, a move of
**0.0198 towards 1**, twice the threshold. By the rule committed before the
measurement: **the boundary at r = 10 contaminates the inner band, the exact
mirror of Run 1, and the cure is a domain change.** Candidate (b) of the three
is a material contributor and is not exonerated.

#### A confound the declared rule did not foresee, and what it does and does not spoil

D3 was declared as one change. It is not one change. The time step is set by
the CFL bound `0.4 / (s_r/dr + s_θ/dθ)`, in which the angular term is evaluated
at the **innermost** radius, so moving r_in from 10 to 8 necessarily shortens
the time step as well as moving the boundary. This was not noticed when the
plan was declared, and it is recorded here as a flaw of the plan and not of the
measurement. The test does not report dt or the step count, so the factor is
not measured; the wall clock puts the extra work at about 14 % beyond the 6 %
that the extra cells explain, which is consistent with a time step 10 to 20 %
shorter.

The inner-band reading above survives it, for two reasons that are independent
of the exact factor.

**First, a bound, ring by ring.** Assume only that the discretisation error of
the measured ratio at a fixed ring is monotone in dθ and in dt separately. The
step from nt=318 to nt=530 refines dθ by 1.667 **and** dt by the same 1.667,
while D3 refines dθ not at all and dt by at most 1.25. The pure-mesh part of
D3's shift therefore has the same sign as the nt=318 to nt=530 shift at that
ring and no larger a magnitude. At r=13.125 that bound is **[0, +0.008]**,
and the shift actually observed is **-0.0918**. The four innermost rings of the
band read

| r | 13.125 | 13.375 | 13.625 | 13.875 |
|---|---:|---:|---:|---:|
| ratio at r_in=10 | 1.0677 | 1.0659 | 1.0561 | 1.0578 |
| ratio at r_in=8 | **0.9759** | **0.9926** | **1.0070** | **1.0210** |
| D3 shift | -0.0918 | -0.0732 | -0.0491 | -0.0368 |
| mesh bound, from the nt step | +0.008 | +0.009 | +0.002 | +0.013 |

so in the inner half of the band the shift is large, negative, and of the
**opposite sign** to anything mesh refinement produces there. No time step can
account for it.

**Second, the fit quality, which refinement could not improve and the boundary
move did.** The inner band's worst logarithmic residual is flat across the
three refinements of the nt sequence, 0.0597, 0.0653, 0.0647 — three
refinements of dθ and dt together bought nothing. Moving the boundary takes it
to **0.0418**, 30 % better, at the coarsest of the three meshes. That is what
removing a contaminant does to a single-mode fit, and it rests on no assumption
at all.

**What the bound then says about the other two bands.** Applied at all 32
rings, it leaves a mesh-irreducible part of the shift that is confined to the
inside of the domain and vanishes identically over its outer half:

| r | 13.125 | 13.625 | 14.125 | 14.375 | 14.875 | 15.375 | 16.125 | 16.625 | 16.875 and beyond |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| D3 shift | -0.0918 | -0.0491 | -0.0046 | +0.0074 | +0.0354 | +0.0500 | +0.0372 | +0.0309 | +0.012 to +0.038 |
| mesh bound | +0.008 | +0.002 | +0.013 | +0.014 | +0.016 | +0.023 | +0.026 | +0.028 | +0.026 to +0.095 |
| irreducible | **-0.0918** | **-0.0491** | **-0.0046** | 0 | **+0.0189** | **+0.0266** | **+0.0113** | **+0.0033** | **0, all 16 rings** |

So the part of D3's shift that no refinement of this mesh can produce is large
and negative at the inner edge, crosses zero near r = 14.4, is positive at the
2 to 3 % level between r = 14.6 and r = 16.6, and is **exactly zero from
r = 16.875 outwards, at every one of the sixteen remaining rings**. The outer
band's whole +0.0327 shift and five of the middle band's eight rings are
accounted for by the shortened time step alone.

That is the signature of an effect anchored at the moved boundary and dying out
about 27 cells away from it, and it is **not** a monotone decay: it changes
sign. No model of that sign change is proposed here.

For criterion A's own band it means the contamination reaches only its three
innermost rings, at +1.1 %, +0.6 % and +0.3 %, and that the +0.0202 move of its
median is mostly the time step. That is a weaker statement than the raw move
would suggest, and it is the one the data supports.

#### Verdict

**The inner radial boundary at r = 10 contaminates the inner band. Candidate
(b) is a material contributor, it is not exonerated, and the cure is a domain
change**, by the threshold declared at `133f50f` and by two pieces of evidence
the confound cannot touch: a shift of the opposite sign to any refinement of
this mesh at the four innermost rings, and a fit quality that three refinements
of the nt sequence could not improve and that moving the boundary improved by
30 %.

Nothing about the middle or the outer band is attributed to the boundary, and
candidates (a), the envelope ramp, and (c), dr=0.25, are untouched by this run.

#### What the profile now looks like

With the boundary at r = 8 the signed excess is no longer a single decline. It
starts **below** the prediction at the inner edge, rises to a maximum near
r = 14.4, and then falls:

| r | 13.125 | 13.625 | 14.375 | 15.375 | 16.125 | 17.375 | 18.875 | 20.875 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| excess at r_in=8 | -2.41 % | +0.70 % | **+4.24 %** | +2.56 % | -0.76 % | -3.17 % | -3.49 % | -12.12 % |
| excess at r_in=10 | +6.77 % | +5.61 % | +3.50 % | -2.45 % | -4.48 % | -4.52 % | -5.96 % | -15.95 % |

Two things follow, and they are observations, not declared readings.

The reframed question D1 left — **why is the uncorrected profile positive
inside r = 15** — is answered in part: because of the boundary at r = 10. Move
it and the inner edge drops from +6.8 % to -2.4 %.

What replaces it is a new question of the same kind: the profile now carries a
**hump peaking at +4.2 % near r = 14.4**, which the previous profile hid under
its own decline. Nothing in the setup is anchored at r = 14.4, and the ramp at
[10,12] has not moved. The hump sits inside the very interval where the
mesh-irreducible part of the shift is still non-zero and changes sign, so part
of its shape is the boundary move's own doing and it is not yet a clean feature
of a clean domain. Confirming it needs a second grid at r_in=8. That hump is
what D4 would test, and it is not tested here.

#### What D3 does not settle

* **Candidate (a), the envelope ramp, is untouched**, and D4 is now feasible:
  it needs the boundary at r ≤ 9 for `bandLo`=11 to keep the field vanishing
  inside the domain, and this run shows r = 8 is admissible.
* **Candidate (c), dr=0.25, is untouched**, that being D2.
* **No convergence sequence exists on [8, 44].** This is one grid. Whether the
  limit of the middle band depends on the domain is open, and settling it needs
  three admissible grids at r_in=8, declared in advance as the [10,44] sequence
  was. Criterion A's band, gate, guards and verdict are the ones committed at
  `6218c2d`, on the domain they were declared on, and this diagnostic does not
  touch them.
* **The test should report dt and the step count.** It does not, which is why
  the confound above can only be bounded and not measured. That is an
  output-only change and it is recorded here as owed.
* `boundary_E/M0` falls from 4.24e-3 to 3.45e-3 when the boundary moves. It has
  no pre-declared threshold and stays a recorded diagnostic, read neither as a
  pass nor as a failure.
* **The dB/dv systematic is untouched**, as is the absence of a guard on the
  spread of the ratios inside a band, and the monotone drift inside the outer
  band, which at r_in=8 still runs from 0.9484 at r=19.125 to 0.8789 at
  r=20.875.

### The div B guard, corrected and re-declared before any grid is read against it

D2 refines dr, and it is the first run of this whole study to do so: every grid
before it refined dθ alone. It returned a normalised ∇·B of **1.38921e-12**
against the declared 1e-12, the binary's own conservation and counter budget
check threw, and **no verdict was produced**. The four other components of that
check were comfortably inside their bounds: mass residual 6.48e-15 and energy
residual 2.12e-17 against 1e-10, and the two counter identities held exactly,
2,524,430 = 2,524,430 floors and 1,373,974 = 1,373,974 repairs. The grid's
other guards held as well, `missing` = 0 with 16 rings fitted out of 16
required in each band and a core of 16,004 cells at zero floors and zero
repairs. **The grid is inadmissible by point 3d and it has not been read**, and
the sections below were written without its band medians being looked at.

#### Why the old measure is not a guard in the radial direction

`divergenceScale()` returned a maximum over the whole mesh of
max(√γ|B^r|/dr, √γ|B^θ|/dθ). With dθ 57 times smaller than dr the denominator
is set by the angular term, which does not contain dr at all, while the peak
divergence sits in a cell where the radial difference dominates and grows as
1/dr. Normalising a maximum by a maximum taken somewhere else is not a
normalisation. A four-point scan over the corners of the refinement square,
short runs at t_end=20 M, measures the defect directly:

| t_end = 20 M | nr=136, nt=318 | nr=136, nt=530 | nr=272, nt=318 | nr=272, nt=530 |
|---|---:|---:|---:|---:|
| absolute ∇·B | 7.76e-11 | 1.20e-10 | 1.58e-10 | 2.35e-10 |
| old normalised | 6.81e-13 | 6.33e-13 | **1.39e-12** | **1.24e-12** |

The old measure is **flat under dθ refinement**, 6.81e-13 to 6.33e-13 across a
factor 1.667, and **doubles under dr refinement**, 2.03 at nt=318 and 1.95 at
nt=530, while the absolute divergence follows 1/(dr dθ) as this document
already recorded it would. The 2.033 that D2 produced at t_end=300 M is the
same arithmetic.

**This does not reopen criterion A.** Its convergence study refined dθ alone,
and the scan shows the old measure is sound in exactly that direction. The
three admissible grids of [10, 44] were read under a guard that was valid for
the refinement they used. What the old measure cannot do is carry a bound
across a change of dr, which is what D2 is.

#### The measure that replaces it as the enforced bound

Each corner's divergence is divided by the scale of the very terms differenced
**at that corner**, |S^r|/dr + |S^θ|/dθ taken from the same four states. It is
the relative cancellation error of that difference, dimensionless, with no dr
or dθ left to carry a bound away from its grid.

One restriction is part of the definition, and its reason is recorded because
it was found the hard way. A relative measure says nothing where the field has
underflowed: outside the support of the tapered seed the densitised components
are subnormal residues of order 1e-322, and the ratio of two subnormals is
arbitrary. Unrestricted, the measure returned **exactly 0.5** at r = 35.125 on
nt=530 and 1.59e-3 on another grid, from corners holding 1e-322 of field.
**Only corners carrying at least 1e-3 of the peak cell scale are taken.** The
fraction is fixed by machine precision and by the level to be resolved, not by
any result: the rounding floor of a corner holding a fraction f of the peak is
about ε/f, so f = 1e-3 leaves the measure sensitive to 2e-13, two orders of
magnitude below the bound it has to test, while a corner holding less than a
thousandth of the peak field is blind at that level by construction.

Both measures are printed, at every checkpoint and in the closing audit. Every
value already recorded in this document keeps its meaning, and the enforced
bound moves to the new one.

#### Invariance, measured before the threshold was chosen

The same four-point scan, with the restriction in place:

| t_end = 20 M | nr=136, nt=318 | nr=136, nt=530 | nr=272, nt=318 | nr=272, nt=530 |
|---|---:|---:|---:|---:|
| new measure | 2.00904e-12 | 2.17239e-12 | 2.06759e-12 | 2.29850e-12 |
| ratio to nr=136, nt=318 | 1.000 | 1.081 | 1.029 | **1.144** |

dθ refined by 1.667 moves it by 8.1 %, dr refined by 2 moves it by 2.9 %, and
both at once by 14.4 %, against the factor 2.03 that the old measure gives for
dr alone. The two drifts compose about multiplicatively, 1.081 x 1.029 = 1.112
against 1.144 observed. The restriction changes **nothing** at nr=136/nt=318, where the
unrestricted measure returns the same 2.00904e-12 to the last printed digit:
it removes the underflowed corners and nothing else.

#### Calibration

Calibrated on the cheapest grid whose guards all hold, nt=318, nr=136 on
[10, 44], over the full 300 M, before any threshold was written down. That run
also serves as a regression test of the new diagnostic: with the new field and
the wall clock stripped, its log is **identical line for line** to the log
committed at `2a579dc` — every `fit`, every `group`, every `diag`, every
`@invariant`, the closing audit and the `criterion` line, and the old measure
reproduces 6.83157e-13 to the last digit. The diagnostic touches no
arithmetic.

| | value |
|---|---:|
| old normalised ∇·B | 6.83157e-13 |
| **new measure, peak over the run** | **6.65022e-12** |
| new measure, first checkpoint | 1.64595e-12 |
| verdict | pass |

The measure grows through a run, by about a factor four from the first
checkpoint to the last, which is why the calibration is taken over the full
300 M and not from a short run.

#### The threshold, declared here

**The enforced bound on the new measure is 1.0e-11**, that is 1.50 times the
calibration value of 6.65022e-12, rounded up.

The margin is chosen to discriminate, and that is the whole point of writing
it here. D2 refines dr alone, for which the scan measures a drift of 2.9 %, so
the value to expect is about **6.84e-12**. A failure of invariance would
instead double it, to about **1.37e-11**. The bound is placed between the two,
essentially at their geometric mean of 9.68e-12 rounded up: it accepts the
expected value with 46 % of room, which is three times the largest drift
measured anywhere on the refinement square, and it rejects the failure
signature.

**The declared consequences, both of them.**

* If D2 returns a new measure near 6.84e-12, that is the calibration times
  the 2.9 % the scan measured for dr, the correction is confirmed, the grid is
  admissible, and D2 is read by the rule declared at `133f50f` with its
  threshold of 0.01 on the inner-band median.
* If D2 returns a new measure at or above 1.0e-11, and in particular if it
  returns about 1.37e-11, **the correction has failed, the grid
  stays inadmissible, and D2 is still not read.** Constraint preservation at
  dr=0.125 then becomes the blocking issue ahead of the inner-band diagnosis,
  exactly as point 3d said for the old measure. No third normalisation will be
  invented to recover the grid.

**No substitution, in either outcome.** This declaration does not permit
relaxing the 0.25 residual guard, which D2's outer band already approaches at
0.247351, nor reading a band whose grid is inadmissible, nor reporting the
inner-band median of an inadmissible grid as an indication.

#### What this correction does not do

* **It does not revisit any verdict.** Criterion A stays declared on [10, 44]
  as committed at `6218c2d`, on three grids refined in dθ, the direction in
  which the old measure is sound.
* **The new measure's value is known on one grid of that sequence only**,
  nt=318. If a future reading needs it on nt=424 and nt=530, those grids must
  be re-run; their values are not inferred here.
* **It says nothing about the time step.** D3 recorded that the CFL bound ties
  dt to the innermost radius and that the test reports neither dt nor the step
  count. That remains owed and is not addressed here.

### D2 — result, read by the rule declared above

Grid 272 x 318 on [10, 44], dr from 0.25 to 0.125, nt held at 318, every other
option unchanged. 4,352.85 s, `verdict=pass`. This is the re-run: the first
attempt was declared void and unread at `3ed326f` because the normalised ∇·B
guard failed, and this one carries the corrected measure declared there.

#### The guards, checked before any median was looked at

| guard | bound | measured |
|---|---|---|
| per-cell normalised ∇·B, peak over the run | < 1.0e-11 | **7.32495e-12** |
| mass residual | < 1e-10 | 6.47983e-15 |
| energy residual | < 1e-10 | 2.12391e-17 |
| core floors / repairs / ρ,W,σ ceilings | all 0 | 0, 0, and 0,0,0 |
| rings fitted per band | 16 of 16 | 16, 16, 16, `missing`=0 |
| worst log residual, inner band | < 0.25 | 0.0870052 |
| worst log residual, middle band | < 0.25 | 0.102575 |
| worst log residual, outer band | < 0.25 | **0.247351** |

The counter identities hold exactly: 2,524,430 floors = 0 + 3,002 + 2,521,428
over core, surface and atmosphere, and 1,373,974 repairs = 0 + 242 +
1,373,732. The core holds 16,004 cells and is untouched at all 24 checkpoints.

**Every guard holds, so the grid is admissible and the bands are read.** Two
remarks are owed before that.

The outer band's worst residual, 0.247351, uses 98.9 % of its bound. The
declaration at `3ed326f` said in advance that nothing there permits relaxing
the 0.25 guard, and nothing here does: the outer band is inside its bound and
is read as such, with no margin to spare.

The ∇·B measure came in at 7.32495e-12, which is 73 % of the declared bound
and **10.1 % above the calibration** of 6.65022e-12. The four-point scan had
measured 2.9 % for a refinement in dr alone, so the value expected in the
declaration was about 6.84e-12 and the measurement is 7 % above that. The
reason is visible in the calibration section itself: the scan was run at
t_end = 20 M, while the measure grows through a run by about a factor four,
so a drift measured on a short run does not have to be the drift at 300 M.
**This is a limitation of how the invariance was measured, and it is recorded
here rather than explained away.** The bound still discriminated exactly as it
was built to: 7.32e-12 is 27 % below the bound and 47 % below the 1.37e-11
failure signature, so the outcome is the first of the two declared branches
and not a borderline call.

#### The old measure failed by the predicted amount

The run also settles the diagnosis made at `3ed326f`, because both measures
were printed:

| | nt=318, nr=136 | nt=318, nr=272 | ratio |
|---|---:|---:|---:|
| absolute ∇·B | 7.78337e-11 | 1.58472e-10 | 2.036 |
| old normalised measure | 6.83157e-13 | 1.38921e-12 | **2.033** |
| new per-cell measure | 6.65022e-12 | 7.32495e-12 | 1.101 |

The old measure doubles under a halving of dr, 2.033 against the 2.03
predicted from the short-run scan, to three digits, while the absolute
divergence follows 1/(dr dθ) at 2.036. The defect was diagnosed
quantitatively before this grid was run and it reproduced at full duration.
The new measure moves by a tenth of that.

#### The reading

The rule declared at `133f50f`: primary quantity the inner-band median,
1.04805 at nt=318/nr=136, threshold **0.01**.

| band | nr=136 | nr=272 | move |
|---|---:|---:|---:|
| **inner, r=[13,15]** | **1.04805** | **1.02845** | **0.01960 towards 1** |
| middle, r=[16,18] | 0.954274 | 0.958178 | 0.003904 |
| outer, r=[19,21] | 0.881837 | 0.890005 | 0.008168 |

The inner median moves **0.01960, almost exactly twice the declared 0.01**.
By the rule as written: **radial discretisation is a material contributor to
the inner-band excess, candidate (c), dr = 0.25, is not exonerated, and the
convergence study of the inner band must be redone in both mesh directions.**

The middle median moves 0.003904, below the 0.01 that would have forced a
two-direction repeat of the criterion A convergence study itself. That clause
is **not** triggered. Criterion A's own margin widened rather than narrowed:
`middle_error` 0.0457264 to 0.0418217 against a tolerance of 0.15.

#### The shape, not only the median

Halving dr does not scale the inner-band excess down; it changes its shape.

| ring | nr=136 ratio | | ring | nr=272 ratio |
|---|---:|---|---|---:|
| 13.125 | 1.06773 | | 13.0625 | 1.00277 |
| 13.375 | 1.06585 | | 13.4375 | 1.01982 |
| 13.625 | 1.05610 | | 13.6875 | 1.02900 |
| 13.875 | 1.05783 | | 13.9375 | 1.03656 |
| 14.125 | 1.04001 | | 14.0625 | **1.03745** |
| 14.375 | 1.03501 | | 14.4375 | 1.03265 |
| 14.625 | 1.02066 | | 14.6875 | 1.02791 |
| 14.875 | 1.00518 | | 14.9375 | 1.01483 |

The coarse grid decreases monotonically from +6.77 % at the inner edge of the
band to +0.52 % at its outer edge. The refined grid does the opposite at the
inner edge: it starts at +0.28 %, rises to a maximum of **+3.75 % at
r = 14.06**, and comes back down to +1.48 %. The excess that the coarse grid
reported at r ≈ 13 is **almost entirely gone**, and what is left is a hump in
the middle of the band.

#### D2 and D3 agree, and that is a result in itself

D3 moved the inner boundary from r=10 to r=8 at constant dr; D2 halves dr at
constant boundary. They are different changes, and they land on the same
number:

| | inner median | innermost fitted ring | hump |
|---|---:|---:|---|
| reference, r_in=10, dr=0.25 | 1.04805 | +6.77 % at r=13.125 | none, monotone fall |
| D3, r_in=8, dr=0.25 | 1.02821 | **-2.41 %** at r=13.125 | +4.24 % near r=14.4 |
| D2, r_in=10, dr=0.125 | 1.02845 | **+0.28 %** at r=13.0625 | +3.75 % near r=14.06 |

The two medians differ by 0.00024, a tenth of the threshold either of them was
read against. Both tests remove most of the excess at the inner edge of the
band and leave a hump of about +4 % near r = 14.

One quantity orders the three runs: the number of **cells** between the inner
radial boundary and the first fitted ring. It is 12.5 for the reference, 20.5
for D3 and 24.5 for D2, and the excess at that ring falls monotonically with
it, +6.8 %, −2.4 %, +0.3 %. That is a hypothesis this measurement suggests; it
is **not** established here, for two reasons written down rather than left
implicit. D3 changed the time step as well as the boundary, as its own section
records. And halving dr lowers the truncation error everywhere in the domain,
not only near the boundary, so D2's inner edge could improve for a reason that
has nothing to do with the distance to r=10. Two mechanisms landing on the
same median may be one mechanism or may be a coincidence, and this plan cannot
tell them apart.

#### Verdict

**D2 passes its guards and is read. Candidate (c), the radial resolution, is a
material contributor: the inner median moves by twice the declared threshold
and the shape of the band changes qualitatively. Candidate (c) is not removed,
and by the rule the inner-band convergence study is owed in both mesh
directions.**

Taken with D3, which implicated candidate (b), the inner radial boundary, the
plan has now found **two material contributors and eliminated none**. The
inner-band excess of criterion A is not attributable to a single cause by
these four tests, and the question D1 reframed — why the uncorrected profile
is positive inside r = 15 — is answered in part by the boundary, in part by
dr, and not at all for the +4 % hump near r = 14 that both refinements leave
standing.

Boundary accounting moved in the same direction as D3 but less far:
`boundary_E/M0` 0.00423981 to 0.00397965, against 0.00345356 for D3. Added
energy is essentially unchanged, 8.79e-07 to 8.68e-07.

#### What D2 does not settle

* **It does not establish convergence in dr.** Two grids are two points. The
  rule asked whether dr = 0.25 was exonerated and the answer is no; it did not
  ask, and this cannot answer, what the converged inner median is.
* **It says nothing about the time step.** dr = 0.125 is still well above
  r dθ = 0.044 at r = 10, so the CFL bound stays angular and dt should be
  unchanged. The cost ratio of 2.225 against a cell count ratio of 2 is
  consistent with that once the new diagnostic's own overhead is counted, but
  it is indirect: **the test still reports neither dt nor the step count**,
  which D3 already recorded as owed and which is now owed twice.
* **It does not touch the middle or the outer band's verdict.** Both stay
  inside their declared gates, and criterion A as declared at `910c7fb` is
  untouched by this run.
* **The hump near r = 14 has no explanation.** It survives both a doubled
  radial resolution and a boundary moved eight cells away, which is what makes
  it the thing left to explain.

### D4 and D5 — declared before being launched

D2 and D3 each implicated a candidate and eliminated none, so the plan of
`133f50f` is not finished. Candidate (a), the envelope ramp, is still untested,
and the crest of about +4 % near r = 14 that both refinements leave standing
has no explanation at all. The two runs below are declared here, in this order,
before either of them is launched. D4's reading rule **replaces** the one
declared at `133f50f`, for the reason given under it; D5 is new and completes a
factorial design three of whose four cells are already measured. No run is
launched by this section.

**The thread count is not a confound.** Both runs use ten OpenMP threads. Every
threaded loop writes one distinct index per iteration and reduces into no
shared accumulator, so the arithmetic is bit for bit independent of the thread
count. That property was re-checked on the default grid at one thread against
ten before these runs were launched, and the two logs are identical outside the
wall-clock line. The quantities declared below are therefore comparable with
every grid already recorded in this document.

#### D4 — move the envelope ramp. One change on D3's grid.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 144 --time 300 --tolerance 0.15 --bandlo 11 --verbose
```

`bandLo` from 12 to 11, so the envelope reaches full strength over [9, 11]
instead of [10, 12] and the inner edge of the measured band, r = 13.125, sits
8.5 cells from the end of the ramp instead of 4.5. Everything else is D3's
grid: r_in = 8, r_out = 44, nr = 144, dr = 0.25, nt = 318, `bandHi` = 24. The
baseline it is read against is **D3 itself**, recorded above, and not the
[10, 44] reference. Estimated cost: D3's own 1,947 s, near 33 min.

**Why the rule declared at `133f50f` is replaced rather than applied.** That
rule reads: if the excess at r = 13.125 falls by at least a third, from +7.57 %
to below +5.0 %, the ramp is the source. On D3's grid — which is the grid the
same plan declared for D4 — that ring already reads **-2.41 %** with `bandLo`
still at 12. The trigger is therefore met before D4 changes anything, and the
rule as written would pass whatever D4 did. It is vacuous, not strict, and
applying it would be worse than replacing it: the quantity it was built to
watch, the excess at the inner edge of the band, has since been moved by two
other changes. The rule below is declared on the one feature that survived both
of them.

**The crest, defined as a measurement.** Over the fitted rings with r < 16 —
the eight band rings of r = [13,15] and the four diagnostic rings of the gap
r in (15,16), all printed by `--verbose` — let **E_max** be the largest excess
over the prediction and **r_max** the radius at which it occurs. On D3's grid
the recorded values are **E_max = +4.24 % at r_max = 14.375**. The limitation of
that baseline is stated rather than hidden: the D3 section tabulates seven of
the eight band rings and r = 14.625 is not among them. Its two neighbours read
+4.24 % and +4.06 %, so it cannot raise E_max by more than about 0.1 % nor move
r_max by more than one ring, and neither margin reaches any branch boundary
below.

**One side effect of the only knob available, declared.** `bandLo` sets the
upper end of the ramp, so moving it from 12 to 11 both moves the ramp inwards
and **widens the full-strength interval** from [12, 24] to [11, 24]. It is not
a translation of the whole envelope, and no option in this binary performs one.
The ramp does move, which is what branches A and B read, but the widening comes
with it and cannot be separated by this run. It is recorded here so that
neither branch is later quoted as though the ramp had moved alone.

**Declared prediction.** The envelope reaches full strength at r = `bandLo`, so
moving `bandLo` by 1.0 moves that anchor inwards by four cells. If the crest is
launched by the ramp, two things must happen together: it must follow the anchor
inwards, and it must weaken, because its distance from the band edge nearly
doubles.

**Branches, disjoint, fixed here before measurement.**

* **A — the ramp is the source.** `r_max <= 13.875` **and** `E_max < +2.8 %`.
  The radius has moved inwards by at least 0.5, half of the ramp's displacement
  and two ring spacings, and the height has fallen by at least a third, the same
  fraction the replaced rule used. Then candidate (a) is a material contributor,
  **all three candidates of `133f50f` are implicated and none is exonerated**,
  and the measurement must place the band further from the ramp.
* **B — the ramp is exonerated.** `E_max` between +3.24 % and +5.24 %, within
  the +-1 % ring scatter of +4.24 %, **and** `r_max` between 14.125 and 14.625,
  within one ring of 14.375. The crest does not follow the ramp, candidate (a)
  falls, and the crest then has no candidate left anywhere in the setup. That is
  the case the plan's closing clause already covers: **improve the reference,
  never weaken the measurement.** Narrowing the band, loosening the tolerance
  and shortening the run stay refused.
* **C — partial, or no crest at all.** Anything else. Three sub-cases are named
  so that none of them is improvised afterwards: the height falls but the radius
  does not move; the radius moves but the height does not; or no ring with
  r < 16 exceeds +1 %, so there is no crest to locate. In every one of them the
  ramp is coupled to the crest without being its sole anchor, **no causal
  attribution is made**, and the next run is declared only after this reading,
  never before it.

**Reported without a gate.** The inner-band median, which carries **no
threshold for D4**: moving `bandLo` changes the equilibrium, so it is not
comparable with D3's 1.02821 in the way D2's and D3's medians were comparable
with the reference. For the same reason, and as `133f50f` already declared,
**D4 is not a grid of criterion A's convergence study and its middle median is
not comparable** with the 0.9543 / 0.9729 / 0.98156 sequence or with D3's
0.97444. Criterion A's band, gate, guards and verdict stay the ones committed
at `6218c2d`.

**What D4 settles about the time step at no extra cost.** The CFL bound is
`0.4 / (s_r/dr + s_θ/dθ)` with the face speeds taken from the metric alone, so
it is a function of the mesh and the geometry and does **not** depend on
`bandLo`. D4 shares D3's mesh exactly. The `dt_cfl` and `steps` that the test
now prints are therefore **D3's own**, and the confound D3 could only bound from
the wall clock becomes a measured number. It is declared here as what it is: a
property of the geometry recovered after the fact, not a new measurement of
D3's physics.

**Guards.** Every guard of point 1 of `315a3fb` applies unchanged and each one
is a veto: per-cell normalised ∇·B below 1.0e-11, mass and energy residuals
below 1e-10, zero floors, repairs and ceilings in the core, 8 rings fitted of 8
required in every band with `missing` = 0, and a worst logarithmic residual
below 0.25 in every band. The core risk of a boundary at r = 8 was declared at
`133f50f` and D3 showed it admissible at this dr; it is re-checked and is still
a veto. If any guard fails, the grid is **void and unread**, as the first D2
attempt was at `3ed326f`: no median and no crest of a void grid is quoted, not
even as an indication.

#### D5 — complete the factorial. r_in = 8 and dr = 0.125 together.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 288 --time 300 --tolerance 0.15 --verbose
```

D2's verdict left one question open and said so: the boundary and the radial
resolution landed on the same inner median, 1.02821 against 1.02845, and two
mechanisms landing on one number may be one mechanism or may be a coincidence.
D5 settles it, because three cells of a 2x2 design on (r_in, dr) are already
measured and D5 is the fourth.

**nr = 288, not 272.** On [8, 44] a count of 272 gives dr = 36/272 = 0.13235,
and r = 13.0625 is then not a cell centre: the ring radii would differ from
D2's, and both the ring-by-ring comparison and the check that the predicted rate
matches to the last printed digit would be lost. nr = 288 gives dr = 0.125
exactly, so D5 shares **D2's entire ring set**, 16 rings per band, with
r = 13.0625 as the innermost fitted ring on both.

| cell | r_in | nr | dr | cells to the first fitted ring | inner median |
|---|---:|---:|---:|---:|---:|
| reference | 10 | 136 | 0.25 | 12.5 | 1.04805 |
| D3 | 8 | 144 | 0.25 | 20.5 | 1.02821 |
| D2 | 10 | 272 | 0.125 | 24.5 | 1.02845 |
| **D5** | **8** | **288** | **0.125** | **40.5** | **to be measured** |

**Each hypothesis predicts a number, and both numbers are computed here.** Write
m for D5's inner-band median.

* **Two independent mechanisms, additivity.** The boundary move measured
  -0.01984 on the reference and the dr refinement measured -0.01960 on the same
  reference, so m = 1.04805 - 0.01984 - 0.01960 = **1.00861**.
* **One mechanism, the cells between the inner boundary and the first fitted
  ring.** This hypothesis predicts itself from its own three points: 12.5 to
  20.5 cells cost -0.0198, while 20.5 to 24.5 cost only -0.00024. It is already
  **saturated** beyond about twenty cells, so 40.5 cells must buy nothing
  further and m = **1.02821**.

The two predictions differ by 0.01960, **twice the 0.01 threshold** that both
D2 and D3 were read against, so the test is powered. Write
`delta = 1.02821 - m` for what the second change buys beyond the first.

**Branches, disjoint, fixed here before measurement.**

* **A — the shifts add.** `m <= 1.0135`, that is delta at least 75 % of 0.0196.
  The boundary and the radial resolution are **two independent mechanisms**, the
  single-cause reading of the cell count is **refuted**, and the inner band's
  convergence study is a two-dimensional study, which D2's verdict already
  requires.
* **B — one mechanism.** `m >= 1.0233`, that is delta at most 25 %. The second
  change buys nothing: D2 and D3 were measuring **the same thing**, the cell
  count is the controlling variable, and the cause is one boundary layer
  resolved in cells rather than two separate causes.
* **C — partial redundancy.** `1.0135 < m < 1.0233`. Neither reading is
  supported. The response is the two-dimensional convergence study with **no
  causal claim attached**, and this branch is written here so that it is read as
  a declared outcome and not as a disappointment.

**Reported without a gate**, with one clause that does bite. The middle-band
median: if it moves by more than 0.01 from D2's 0.958178, the two-direction
repeat of criterion A's own convergence study is triggered, exactly as declared
at `133f50f`; D2 did not trigger it, at 0.003904. The excess at r = 13.0625,
directly comparable with D2's +0.28 % because the ring set is identical. The
crest, which D2 puts at +3.75 % near r = 14.06 and D3 at +4.24 % near r = 14.4:
it is **declared here** that a crest surviving above +2 % on D5 has survived a
halved dr and a boundary moved twenty cells outwards **at the same time**, which
leaves the ramp as its only remaining anchor, while a crest below +2 % was a
residue of the two contributors and weakens what D4 is looking for. And
`dt_cfl` with `steps`, which make D5 **the first grid of this study whose
time-step confound is measured rather than bounded**.

**Guards, and a declared risk that is likely to fire.** Every guard of point 1
of `315a3fb` applies unchanged, each a veto, with the same consequence as for
D4: a failure makes the grid void and unread and no median of it is quoted.

The divergence is not the risk. D3 left the relative ∇·B unchanged to the last
digit, 6.83e-13 before and after, so moving the inner boundary does not touch
it, and dr is the same as D2's. Something near D2's 7.32e-12, 73 % of the bound,
is what is expected.

**The outer band's logarithmic residual is the risk, and it is quantified before
the run.** Its history: 0.1637 at the nt=318 reference, improving to 0.1470 and
0.1406 as nt is refined, 0.1676 when D3 moved the boundary, a factor 1.0238, and
**0.247351 when D2 halved dr**, a factor 1.511, which used 98.9 % of the 0.25
bound. Combining the two factors gives 0.247351 x 1.0238 = **0.2533** for D5,
above the bound by 1.3 %. **D5 therefore stands close to an even chance of
returning `verdict=fail` on the outer band, and that is declared here before it
is launched rather than explained after it.** The guard sets one verdict for the
whole run, so a breach in the outer band makes the entire grid inadmissible: the
inner median is then **not read**, not even as an indication, and no partial
reading is improvised. The 0.25 bound is not relaxed, the bands are not
narrowed, the run is not shortened. If it fires, the degradation of the outer
band's fit under radial refinement becomes the thing to explain, and completing
the factorial at the higher nt where that fit is known to be better would need
three further grids, which is a cost to weigh and not a step to take silently.

Estimated cost: D2's 4,353 s scaled by 1.059 in cells and about 1.09 in steps,
near **5,000 s, about 1 h 25**, with the usual wall-clock spread.

### D4 — result, read by the rule declared above

The rule was in the git history at `fd744c5` before this grid was launched, and
nothing in it was touched afterwards. The grid computed is the declared one,
`grid=144x318 domain=[8,44]` with dr=0.25, nt=318 and `bandHi`=24 all held and
`bandLo` moved from 12 to 11, so the envelope reaches full strength over [9, 11]
and the inner edge of the band sits 8.5 cells from the end of the ramp instead
of 4.5. 2,036.23 s at ten OpenMP threads, `verdict=pass`.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 144 --time 300 --tolerance 0.15 --bandlo 11 --verbose
```

#### The guards, checked before the crest was looked at

| guard | bound | measured |
|---|---|---|
| per-cell normalised ∇·B, peak over the run | < 1.0e-11 | **8.5553e-12** |
| mass residual | < 1e-10 | -1.52259e-14 |
| energy residual | < 1e-10 | 2.01841e-16 |
| core floors / repairs | 0 / 0 | **0 / 0** at all 24 checkpoints |
| ρ, W, σ ceilings | all 0 | 0, 0, 0 |
| rings fitted per band | 8 of 8 | 8, 8, 8, `missing`=0 |
| worst log residual, inner band | < 0.25 | 0.0551664 |
| worst log residual, middle band | < 0.25 | 0.102554 |
| worst log residual, outer band | < 0.25 | 0.20503 |

**Every guard holds, so the grid is admissible and the crest is read.** The core
holds 8,842 cells, the same count as D3, and is untouched throughout. One remark
is owed before the reading and is taken up again at the end: the per-cell
divergence uses **85.6 % of its bound**, more than D2's 73 % did at half this dr.

#### The declared reading

The crest was defined as a measurement over the fitted rings with r < 16, the
eight band rings and the four diagnostic rings of the gap r in (15,16). Those
twelve excesses are

| r | 13.125 | 13.375 | 13.625 | **13.875** | 14.125 | 14.375 | 14.625 | 14.875 | 15.125 | 15.375 | 15.625 | 15.875 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| excess | +3.015 | +3.202 | +4.296 | **+4.808** | +4.523 | +4.146 | +3.121 | +2.535 | +1.172 | -0.083 | -0.877 | -1.861 |

so **E_max = +4.808 % and r_max = 13.875**, against the baseline of **+4.24 % at
r = 14.375** on D3's grid. The three declared branches evaluate as follows, and
the two conditions of each branch split apart:

* **Branch A, the ramp is the source.** `r_max <= 13.875` is **met**, exactly at
  the boundary: the crest moved inwards by 0.50, two ring spacings, which is the
  declared half of the ramp's displacement. `E_max < +2.8 %` is **not met**: the
  height did not fall by a third, it **rose** by 0.57 points. A fails.
* **Branch B, the ramp is exonerated.** `E_max` in [+3.24, +5.24] % is **met**,
  +4.808 % lying inside the +-1 % scatter of +4.24 %. `r_max` in
  [14.125, 14.625] is **not met**: the crest left that window. B fails.
* **Branch C.** Everything else, and the outcome is precisely one of the three
  sub-cases named in advance: **the radius moves but the height does not.**

**Verdict, by the rule committed at `fd744c5`: branch C. The ramp is coupled to
the crest without being its sole anchor. No causal attribution is made.
Candidate (a) is neither implicated as a material contributor nor exonerated,
and the next run is declared only after this reading.** Declaring C before the
measurement is what makes this readable at all: A's radius test and B's height
test both passed, on the same grid, and an undeclared rule would have allowed
either conclusion to be quoted.

#### The whole structure translates inwards, at about half the ramp's step

The crest is not the only feature that moved, and the amount is consistent
across three independent markers. Ring by ring against D3, whose grid this is:

| r | 13.125 | 13.375 | 13.625 | 13.875 | 14.125 | 14.375 | 14.875 | 15.375 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| D3, `bandLo`=12 | 0.9759 | 0.9926 | 1.0070 | 1.0210 | 1.0354 | 1.0424 | 1.0406 | 1.0256 |
| D4, `bandLo`=11 | **1.03015** | **1.03202** | **1.04296** | **1.04808** | **1.04523** | **1.04146** | **1.02535** | **0.999174** |
| shift | +0.0543 | +0.0394 | +0.0360 | +0.0271 | +0.0098 | -0.0009 | -0.0153 | -0.0264 |

The shift is large and positive at the inner edge, crosses zero near r = 14.35,
and is negative beyond it. That is a profile moved inwards, not a profile damped.

| marker | D3, ramp at [10,12] | D4, ramp at [9,11] | displacement |
|---|---:|---:|---:|
| crest radius | 14.375 | 13.875 | **-0.50** |
| outer zero crossing | 15.95 | 15.36 | **-0.59** |
| inner zero crossing | 13.50 | below 13.125 | at most -0.38, out of the band |
| crest height | +4.24 % | +4.81 % | **+0.57 points** |

The ramp moved inwards by 1.00 and the structure followed by 0.50 to 0.59,
roughly half, while growing. **This is an observation and not a declared
reading**, and it must not later be quoted as a prediction met.

Two facts cut against the picture that motivated branch A. The inner edge of the
band is now 8.5 cells from the end of the ramp instead of 4.5, and its excess
**rose** from -2.41 % to +3.015 %; a disturbance decaying with distance from the
ramp cannot do that. And the one candidate explanation available for the growth
was declared in advance with the run: `bandLo` moves the ramp inwards **and
widens the full-strength interval** from [12, 24] to [11, 24], so D4 adds a unit
of full-strength field on the inner side at the same time as it moves the ramp.
No option in this binary translates the envelope whole, so these two cannot be
separated here, and that is why branch C makes no attribution.

#### What D4 settles about the time step

```
dt_cfl=0.0137596 steps=21816 dt_mean=0.0137514
```

The CFL bound takes its face speeds from the metric alone, so it is a function
of the mesh and the geometry and not of `bandLo`. D4 shares D3's mesh exactly,
and these are therefore **D3's own numbers**, recovered after the fact as the
declaration said they would be. The internal check holds: 21,816 steps against
the 21,804 that 300 / dt_cfl requires, the 12 extra being the substeps clipped
onto the 24 sample times, and dt_mean x steps = 300.0.

The *ratio* that D3's confound needs is still not measured, because the
[10, 44] nr=136 baseline predates this instrumentation. It can be **bounded**,
using the CFL bound's form `0.4 / (s_r/dr + s_θ/dθ)` and the fact that both face
speeds are maximised at the innermost face and are larger at r=8 than at r=10.
Two measurements of this [8, 44] geometry at dr=0.25, nt=46 and nt=318, give
s_r = 1.0073 and s_θ = 0.0551 for it; the [10, *] geometry at nt=46 and the same
dr gives one equation, and monotonicity in r_in closes it to an interval. The
result is that the baseline's step at nt=318 lies in [0.01409, 0.01636], so
**D3's step was between 2.4 % and 15.9 % shorter** than the baseline's.

D3 assumed "at most 1.25" for that factor when it bounded its own confound ring
by ring. The measured bound is **at most 1.19**, slightly tighter, so **D3's
verdict is unaffected and its mesh bound is marginally stronger** than it
claimed. Closing the interval to a single number needs one short run on the
[10, 44] nr=136 nt=318 grid, which prints dt_cfl at construction; it is not
launched here.

#### Reported without a gate, and not comparable

The inner-band median reads 1.03674 and the middle 0.965678, the outer 0.91317,
with `criterion middle_error=0.0343222 tolerance=0.15`. As declared at
`fd744c5` and already at `133f50f`, **moving `bandLo` changes the equilibrium**,
so none of these is comparable with D3's 1.02821 / 0.97444 / 0.91455, nor the
middle one with the 0.9543 / 0.9729 / 0.98156 convergence sequence. **D4 is not
a grid of criterion A's convergence study.** Criterion A's band, gate, guards
and verdict stay the ones committed at `6218c2d`. `boundary_E/M0` reads
0.0041953 against D3's 0.00345356 and keeps no threshold.

#### What D4 does not settle, and one pre-declared expectation it refutes

* **The crest still has no cause.** It survived a halved dr in D2, a boundary
  moved eight cells away in D3, and a ramp moved four cells inwards here, which
  shifted it without weakening it. Candidate (a) is not resolved in either
  direction.
* **The ramp and the width of the full-strength band are confounded**, by the
  only knob the binary exposes. Separating them needs an option that translates
  the envelope at constant width, which does not exist and is not built here.
* **The expectation declared for D5's divergence guard is refuted, and D5's
  risk of being void is higher than declared.** `fd744c5` says "the divergence
  is not the risk" for D5, reasoning from D3's unchanged *old* measure and from
  D2's 73 % of the bound. D4 is the first dr=0.25 grid on [8, 44] whose per-cell
  measure is recorded and it reads **8.5553e-12, 85.6 % of the bound**, above
  D2's value at twice the dr. Applying the calibrated 1.101 for a halving of dr
  gives about 9.4e-12 for D5, 94 % of the bound, and the calibration is already
  known to under-predict at full duration by about 10 %. So D5 now stands at
  real risk on **two** guards, the outer band's logarithmic residual and the
  per-cell divergence, where the declaration named only the first. The bound is
  not relaxed on that account: the consequence is only that a void D5 is more
  likely than the declaration said, and this is recorded before D5 is read.
  **That estimate was itself wrong, and the D5 section records by how much**:
  the measured divergence came in 17 % under it and the guard was never close.
  This bullet stands exactly as written, because it was written before D5 ran
  and the record is of what was expected, not of what turned out.
* **The dB/dv systematic is untouched**, as is the absence of a guard on the
  spread of ratios inside a band, and the monotone drift inside the outer band.

### D5 — void by the guard declared for it, and unread

D5 was attempted twice. The first attempt was **stopped by the environment at
t = 75 of 300** because the machine ran critically low on memory while the
session was idle; that stop is external to the measurement, no guard fired and
the run never reached the fitting stage, and no number from its partial log is
used anywhere. The second attempt is the one read here: it ran to the end,
4,561.69 s at ten OpenMP threads, and returned **`verdict=fail`**.

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 288 --time 300 --tolerance 0.15 --verbose
```

#### The guards, and the one that breached

| guard | bound | measured |
|---|---|---|
| per-cell normalised ∇·B, peak over the run | < 1.0e-11 | 7.76891e-12 |
| mass residual | < 1e-10 | 1.49254e-14 |
| energy residual | < 1e-10 | 9.68821e-17 |
| core floors / repairs | 0 / 0 | 0 / 0 at all 24 checkpoints |
| ρ, W, σ ceilings | all 0 | 0, 0, 0 |
| rings fitted per band | 16 of 16 | 16, 16, 16, `missing`=0 |
| worst log residual, inner band | < 0.25 | 0.0783128 |
| worst log residual, middle band | < 0.25 | 0.112548 |
| **worst log residual, outer band** | **< 0.25** | **0.251687 — BREACHED** |

**The grid is void. By the rule committed at `fd744c5`, nothing in it is read.**
The breach sets one verdict for the whole run, so no median of this grid is
quoted here, not even as an indication, the three declared branches on m are
**not evaluated**, the crest is not located, and no partial reading is
improvised. The 0.25 bound is not relaxed, the bands are not narrowed and the
run is not shortened. Only the guards above, and the mesh quantities of the next
subsection, are recorded — the same treatment the first D2 attempt received at
`3ed326f`, whose divergence value was recorded while its median was not.

#### The declared risk fired, and it fired where it was declared to

The declaration computed this in advance: the outer band's residual went to
0.247351 under a halved dr, a factor 1.511, and to 0.1676 under D3's boundary
move, a factor 1.0238, so D5 combining both was predicted at
0.247351 x 1.0238 = **0.2533** against a bound of 0.25, and the declaration said
in those words that D5 "stands close to an even chance of returning
`verdict=fail` on the outer band, and that is declared here before it is
launched rather than explained after it."

The measured value is **0.251687**. The prediction was high by 0.0016, **0.6 %
in relative terms**, and it was committed before the grid was launched. The
guard did exactly what it was built to do and the outcome was not a surprise to
the record.

#### One pre-declared expectation held, and one revision of mine was wrong

The declaration said the divergence was not the risk for D5 and expected
something near D2's 7.32e-12. It reads **7.76891e-12**, 77.7 % of the bound.
**That expectation held.**

The revision written into the D4 section did not. Reasoning from D4's 8.5553e-12
on the [8, 44] grid at dr=0.25 and the calibrated 1.101 for a halving of dr, it
put D5 near 9.4e-12, 94 % of the bound, and warned that D5 stood at risk on two
guards rather than one. The measured value is 17 % below that estimate and the
divergence guard was never close. The error is recorded rather than quietly
dropped: **the 1.101 factor was calibrated for a halving of dr at constant
domain, and it was applied here across a change of `bandLo` as well, since
D4 carries `bandLo`=11 and D5 carries 12.** A factor measured for one change
does not transfer across a second one, which is the same lesson the
calibration section already recorded about transferring a short-run drift to a
full-duration run.

#### What is recorded from a void grid: the mesh, not the physics

```
dt_cfl=0.0120219 steps=24960 dt_mean=0.0120192
```

The CFL bound is computed at construction from the metric and the mesh alone,
before a single step is taken, so it is not a reading of this grid's evolution
and it survives the grid being void. It settles a point that a **committed**
section gets wrong.

The D2 section states: "dr = 0.125 is still well above r dθ = 0.044 at r = 10,
so the CFL bound stays angular and dt should be unchanged." **That is not
right**, and the arithmetic needs no void grid to show it. Two admissible
measurements of the [8, 44] geometry at dr=0.25 — D4's nt=318 at 0.0137596 and
the nt=46 verification run at 0.052288 — solve the bound
`0.4 / (s_r/dr + s_θ/dθ)` for that geometry, giving s_r = 1.0073 and
s_θ = 0.0551. The radial term is then **14 % of the bound at dr=0.25 and 24 % at
dr=0.125**, not a negligible one, and halving dr is predicted to shorten the
step by a factor 1.139. D5's `dt_cfl` corroborates it at 1.144, the residual
0.6 % being the innermost face radius moving from 8.125 to 8.0625 with dr.

Carried to the [10, 44] geometry of D2 itself, whose nt=46 bound of 0.0572821
closes the same system under monotonicity in r_in, the same arithmetic puts
D2's own step **about 14 % shorter at nr=272 than at nr=136**. D2's section
asserts the opposite. That is a correction to a committed section, so it is
not made by editing that section: it is recorded as a dated erratum at the end
of this document, and the reasoning and the numbers live there.

#### What the void leaves open

* **The factorial is still incomplete and the question D2 left open is still
  open.** Whether the inner boundary and the radial resolution are one mechanism
  or two is untouched: the fourth cell has no admissible measurement.
* **The declaration at `fd744c5` stays untouched and unspent.** Its branches,
  its thresholds and its two predicted numbers, 1.00861 and 1.02821, were not
  evaluated and remain the rule for whenever an admissible grid at r_in=8 and
  dr=0.125 exists.
* **The degradation of the outer band's fit under radial refinement is now the
  obstacle, and it is a finding in its own right.** The residual runs 0.1637 at
  dr=0.25 on [10,44], 0.247351 at dr=0.125 on [10,44], 0.20503 at dr=0.25 on
  [8,44] with `bandLo`=11, and 0.251687 at dr=0.125 on [8,44]. Refining the
  radial mesh makes a single-exponential fit of the outer band worse, by about
  half, on both domains. Nothing in this document explains that, and no run is
  declared for it here.
* **Criterion A is untouched in both directions.** Its band, its gate, its
  guards and its verdict are the ones committed at `6218c2d`, measured on the
  domain they were declared on, and no diagnostic in this section touches them.

### The obstacle: refining dr degrades the outer band's fit, and what the logs already settle

D5 was void because the outer band's worst logarithmic residual reached
0.251687. That guard is now the obstacle to completing the factorial, so it is
diagnosed here from the logs in hand before any further grid is declared. Only
the **guard's own quantity** is used, the per-ring `log_residual`; no ratio and
no median of the void grid is read.

#### The residual oscillates with radius, and the period is counted in cells

| grid | outer-band `log_residual`, ring by ring |
|---|---|
| D4, dr=0.25, 8 rings | 0.1808 0.1872 0.1905 0.1934 0.2050 0.2039 0.2001 0.1914 |
| D5, dr=0.125, 16 rings | 0.1736 0.2028 0.2259 0.2397 **0.2517** 0.2368 0.2121 0.1787 0.1777 0.1917 0.2075 0.2126 0.2031 0.1769 0.1734 0.1689 |

| | D4, dr=0.25 | D5, dr=0.125 |
|---|---:|---:|
| median | 0.1924 | 0.2030 |
| max, the guard | 0.2050 | **0.2517** |
| spread, max - min | 0.0242 | 0.0828 |

**The median rises by 5.5 % while the max rises by 22.8 %.** The fit does not
degrade uniformly; its dispersion across rings explodes. D5 shows why: local
maxima at r = 19.5625 and 20.4375, local minima at 20.0625 and 20.9375, so the
period is **0.88 peak to peak and 0.875 trough to trough, which is 7.0 cells at
dr=0.125**. D4's eight rings span one trough at 19.125, one maximum at 20.125
and a decline to 20.875, a period near **2.0, which is 8 cells at dr=0.25**.

Counted in cells the period is the same on both grids; counted in radius it
halves with dr. At dr=0.25 a period of 0.88 would be sampled **3.5 times**,
below Nyquist, so the smooth profile of the coarse grid is what aliasing of this
structure looks like and not evidence that it is absent.

**The confound, declared.** D4 carries `bandLo`=11 and D5 carries 12, so this is
not a clean pair in dr, and the period on the coarse grid rests on eight rings
covering about one period. The clean pair exists in this document — 0.1637 at
nr=136 against 0.247351 at nr=272 on [10, 44], same nt, same `bandLo` — but only
its two maxima were recorded and those logs no longer exist, so the distribution
cannot be recovered. **The 7-cell period is measured on D5 and merely suggested
by D4. It is not established, and that is what D6 is for.**

#### Hypotheses, and which the existing logs settle without a new run

* **The shorter time step: settled, excluded, wrong sign.** Refining dr shortens
  dt by about 14 %, which E1 establishes. A shorter step lowers temporal
  truncation error, and the 24 sample times are fixed and identical on every
  grid, so it cannot make a fit of sampled log-amplitude worse. The direct
  comparison agrees: D4 has the **longer** step, 0.0137596 against 0.0120219,
  and the **lower** residual median.
* **The ring count: settled as a contributor, but it misnames the mechanism.**
  The guard is a maximum over rings and dr=0.125 doubles them from 8 to 16.
  Subsampling D5's outer band back to 8 rings at D4's spacing gives a maximum of
  0.2517 in one phase and 0.2397 in the other, so the breach survives the ring
  count in one phase and comes within 1 % of it in the other. The extra rings do
  not add noise to a flat profile; they resolve a structure.
* **Vertical resolution: settled, excluded as the dr mechanism.** The cells per
  vertical wavelength fall outwards because dz = r dθ, which is why the outer
  band has always been the worst of the three, and refining nt improves it,
  0.1637 then 0.1470 then 0.1406. But dr does not enter dz at all, so vertical
  resolution cannot be what dr refinement spoils.
* **The single-exponential model: partly settled, and structurally asymmetric.**
  The residual is a **maximum absolute deviation**, not an RMS, so one sample
  sets it. In the outer band it runs 0.17 to 0.25 in log units, a 19 to 29 %
  departure at the worst sample. And the outer band's gain, about 15, never
  reaches the window's upper end of e^3.0 = 20.09, so its fit runs to the end of
  the run untruncated while the inner bands' windows close early. The outer band
  is therefore fitted over a different and longer portion of its evolution than
  the other two, at every dr, by construction.
* **The outer radial boundary: not settled.** Moving r_out from 26 to 44 once
  took this residual from 0.4166 to 0.1470, so the boundary matters greatly.
  Whether it interacts with dr is untouched and needs a grid.
* **Floor and repair activity inside the bands: not settled, and not
  instrumented.** `floors_in_bands` per band cell per step rises by about 1.5
  from D4 to D5. Floors are a non-smooth perturbation of the amplitude series
  and would show as scatter rather than as a periodic structure. The log
  aggregates the three bands into one counter, so this cannot be resolved per
  band without a per-band counter, which is an output-only change and is not
  made here.

### D6 — declared before being launched

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 576 --time 300 --tolerance 0.15 --verbose
```

dr from 0.125 to 0.0625 on [8, 44], nt=318 and every other option held at D5's
values. One question: **is the period of the residual oscillation anchored to the
mesh or to the radius?** Nothing else about this grid is declared readable.

**This run is a guard diagnostic and not a measurement of the physics, and that
is declared here before it is launched.** Its residual guard is **expected** to
breach: it stood at 0.2517 at twice this dr. The breach is the subject of study,
not an accident, so it does not prevent the declared reading. **No median of
this grid is read whatever its verdict** — not the inner band's, not the
middle's, not the outer's — the branches of `fd744c5` are not evaluated on it,
the crest is not located, and no reading of criterion A is taken from it. The
0.25 bound is **not** relaxed, no band is narrowed, the run is not shortened and
the fit window is not changed. D6 exists to characterise a guard, and a guard
characterised is a guard kept.

#### How the period is measured, fixed here so no freedom is left afterwards

Over the **32 rings of r = [19,21]**, a ring is a local maximum when its
`log_residual` exceeds both neighbours and a local minimum when it is below
both. The period is the **mean spacing between consecutive local maxima** and,
separately, the mean spacing between consecutive local minima. Both must fall in
the same window for a branch to be taken. The oscillation is held to exist only
if its peak-to-trough amplitude is at least **0.02** in log residual. D5's is
0.0828, four times that floor, and 0.0242 is the entire range of the coarse
grid's eight rings, so a structure under 0.02 would be smaller than anything
either grid has resolved and is treated as absent.

#### Branches, disjoint, fixed here before measurement

* **A — anchored to the mesh.** Period **0.44 +- 0.08**, that is 7 cells at
  dr=0.0625, both from maxima and from minima. The oscillation is an artefact of
  the radial discretisation, the degradation of the fit under dr refinement is a
  **real numerical pathology**, and the response is to find and fix it in the
  scheme. It is **not** to relax the guard: a scheme that cannot fit its own
  solution at fine dr is the thing at fault.
* **B — anchored to the radius.** Period **0.88 +- 0.08**, unchanged from D5,
  both from maxima and from minima. The structure is physical, or at least
  anchored in the setup rather than the mesh, every grid coarser than dr=0.125
  aliased it, and the 0.25 bound was therefore calibrated on aliased data. The
  response is a fit model or a band placement that accounts for it, declared in
  advance as always — and **not** a relaxed bound, a narrowed band or a
  shortened run, which stay refused.
* **C — neither.** The two period estimates fall outside both windows, or they
  fall in different windows, or the amplitude is under 0.02 so there is no
  oscillation to measure. Declared in advance as a distinct outcome: no
  attribution is made, the single-structure picture of this section is wrong, and
  the diagnosis is rewritten before anything else is run.

#### Guards, and the one failure that would stop even this reading

The residual guard is expected to breach and the reading survives it. **Every
other guard of point 1 of `315a3fb` remains a veto on the reading itself**, and
this distinction is the point of the paragraph: an evolution that is not
trustworthy could manufacture a spurious oscillation, so if the per-cell
normalised ∇·B exceeds 1.0e-11, or a mass or energy residual exceeds 1e-10, or
any floor, repair or ceiling appears in the core, or any band reports
`missing` > 0, then **the residual profile is not read either** and D6 yields
nothing.

**The divergence is the risk, and it is quantified before the run.** D5 read
7.76891e-12 at dr=0.125 on this domain, 77.7 % of the bound. The calibrated
factor for a halving of dr is 1.101, which puts D6 near **8.6e-12, 86 % of the
bound**; the calibration is known to under-predict at full duration, by about
10 % in D2's case, which would put it near **9.4e-12, 94 %**. So D6 probably
holds this guard and holds it with little margin, and there is a material chance
it does not and the three hours buy nothing readable. That is stated here rather
than discovered afterwards.

#### Cost

s_r/dr = 16.117 against s_θ/dθ = 25.030, so `dt_cfl` is predicted at
**0.009721**, a factor 1.237 shorter than D5's, with about 30,885 steps. With
twice D5's cells that is 4,561.69 s x 2 x 1.237, near **11,300 s, about 3 h 10**
at ten threads on the current machine. The run is light on memory and bound by
the processor alone, so a machine twice as fast halves it.

#### First attempt interrupted, nothing read

The first launch of D6 was killed by a restart of the machine before the run
finished, and **no reading of any kind was taken from it**. The interrupted log
is kept beside the others under the ignored output directory, renamed so the
relaunch cannot overwrite it, and the evidence that it reached no fitting stage
is this: its 279 lines hold one `linear_theory` header, one `grid` header, 128
`ring` lines and 128 `seed` lines, all of which are written **before** the
evolution begins, and then 21 `@invariant` samples out of the 24 the run takes,
the last at t=262.5 of 300. Not one per-ring fit, not one `log_residual`, not
one band summary, not the `dt_cfl` and `steps` line, and not the final verdict
line was ever written, because all of those are emitted only after the last
sample. The `column_ratio=1` on the first line is the analytic linear-theory
check made at construction, not a measured ratio.

So there is nothing to apply the rule to and nothing to discard: the rule of
`295e0a8` stands untouched and is applied to the relaunch, which repeats the
same command with the same binary, the same options and ten threads.

### D6 — result: void by the divergence guard, and the residual profile unread

The relaunch ran to completion in **3 h 06 min 40 s** and exited 1. Its log is
complete: 128 ring headers, 128 seed lines, 24 invariant samples, 96 per-ring
fits, three group lines, 32 diagnostic rings and the full budget block.

**The rule of `295e0a8` vetoes the reading, and this is the outcome it named in
advance.** The per-cell normalised divergence reached

| | value | bound | fraction of bound |
|---|---:|---:|---:|
| `div_cell_relative` | **1.35942e-11** | 1.0e-11 | **136 %** |

so the one guard the declaration singled out as the risk is the one that
failed. The declaration is explicit about what follows: *"if the per-cell
normalised ∇·B exceeds 1.0e-11 ... then the residual profile is not read either
and D6 yields nothing."* It is not read. **The radial period is not measured,
and no branch is taken — not A, not B, and not C either**, because C was a
reading, the reading of a profile that was found and deliberately left
unexamined, and not a label for a grid that never earned one. No median, no
ratio, no criterion error and no crest of this grid is read, exactly as the
declaration required whatever the verdict. This is the second grid in a row to
be voided and the second to be left unread, and the discipline is the point:
the rule was committed before the run precisely so that three hours of
machine time could not buy a reading the grid had not earned.

#### What is recorded: the guards and the mesh

| guard | D6 | bound | held? |
|---|---:|---:|:--|
| `div_cell_relative` | 1.35942e-11 | < 1.0e-11 | **no** |
| `mass_residual` | -1.25986e-14 | < 1e-10 | yes |
| `energy_residual` | 1.12054e-16 | < 1e-10 | yes |
| core floors / repairs | 0 / 0 over 35,356 cells | 0 | yes |
| ceilings `rho,W,sigma` | 0, 0, 0 | 0 | yes |
| rings fitted, each band | 32 / 32, `missing`=0 | 0 missing | yes |
| worst log residual, outer | 0.388742 | < 0.25 | no, as predicted |

The last row is the guard's own scalar, the maximum over the band, and it
is recorded here for the same reason D5's 0.251687 was: a void grid still
reports whether each guard held. It is **not** the profile. The 32 values
behind it were not examined, their maxima and minima were not located, and
no spacing was computed from them, so nothing in this record can be turned
into the period D6 was declared to measure.

Mesh and budget quantities: grid 576x318 on [8,44], dθ=0.00440252, 128 rings,
`floors_in_bands`=203,482 and `repairs_in_bands`=202,398, surface 103,148 cells
with floor and repair energies at 4.11623e-10 and 9.02317e-10 of M0, core
35,356 cells untouched. The global-scale divergence is **1.37536e-12 against
D5's 1.39196e-12**, that is flat to 1.2 %, while the per-cell form rose by 75 %:
the two measures disagree on this refinement, which is the whole reason the
enforced bound was moved to the per-cell form.

#### The divergence prediction was wrong a second time, and the calibration is worse than imprecise

The declaration predicted **8.6e-12, or 9.4e-12 at the pessimistic end**. The
measurement is 1.35942e-11, which is **1.45 to 1.58 times the predicted value**
and on the far side of the bound. The factor 1.101 per halving of dr, carried
over from the global-scale form, is not merely too small here:

| pair | change | `div_cell_relative` | factor |
|---|---|---:|---:|
| D4 → D5 | dr 0.25 → 0.125 (also `bandLo` 11 → 12) | 8.5553e-12 → 7.76891e-12 | **0.908** |
| D5 → D6 | dr 0.125 → 0.0625 | 7.76891e-12 → 1.35942e-11 | **1.750** |

One halving lowers it and the next raises it by three quarters. A single
multiplicative factor cannot describe both, so the calibration should not be
used to predict this guard again; the D4 → D5 pair also carries the `bandLo`
confound of E2, which is exactly the reason it cannot be used to rescue the
factor. **This is the second erratum I owe on this quantity, after E2.** The
committed text of `295e0a8` stands as it was written, since it was written
before the run, and the correction belongs in the `## Errata` section as a
dated entry whenever these results are committed.

#### An instrumentation gap this run exposed

`dt_cfl` and `steps` are **absent from the log**. The conservation and counter
check throws on the divergence bound, and the dt accounting added in `45ef3ce`
is printed after it, so the instrumentation that exists to separate the dr and
rin effects on the step is lost on exactly the runs that fail a conservation
guard. D5 kept its dt line only because a residual breach sets the verdict flag
instead of throwing. The predicted `dt_cfl`=0.009721 with about 30,885 steps is
therefore **unconfirmed**; the only support is indirect, the wall clock landing
at 11,200 s against the 11,300 s predicted from it, 0.9 % apart. Moving the dt
line above the conservation check is an output-only change and is not made
here.

#### What the void leaves open

The question D6 was declared to answer — whether the period of the residual
oscillation is anchored to the mesh or to the radius — is **still open, and no
grid in hand can answer it**, since D5's profile is the only one resolved above
Nyquist and D5 is void and unread too. What D6 adds is a hard new fact about
the cost of asking: at dr=0.0625 on [8,44] the per-cell divergence no longer
fits inside its bound, so this domain cannot simply be refined further. Nothing
is launched, no bound is relaxed, and the next step is not chosen here.

### The obstacle re-diagnosed: every band degrades, and both guards are maxima

D6 left two anomalies on the table: the per-cell divergence falls from D4 to D5
and then rises by three quarters from D5 to D6, while the global-scale form
stays flat, and the fit of the outer band degrades under every refinement of
dr. This section settles what the existing logs can settle about both, before
anything else is declared. No median, ratio, criterion error or crest of D5 or
of D6 is used; the quantities below are guard scalars, mesh quantities, the
per-sample invariant lines, and the parameters of the setup itself.

#### Where the divergence peak cannot be, from the measure and the setup alone

* **Not at either radial boundary.** The field envelope is
  `smoothstep(r, bandLo-2, bandLo) × (1 - smoothstep(r, bandHi, bandHi+2))`, so
  with bandLo=12 and bandHi=24 the field is **exactly zero** for r ≤ 10 and for
  r ≥ 26. The relative measure skips any corner whose field scale is zero, and
  skips in addition any corner below 1e-3 of the peak cell scale. The peak
  therefore lies strictly inside **r ∈ (10, 26)**, which is 2 M from the inner
  boundary at r=8 and 18 M from the outer boundary at r=44.
* **Not near a pole, because there is no pole in the domain.** The wedge is
  θ ∈ [π/2 ± 0.7]; `northAxis_` and `southAxis_` are both false, so neither
  axis is a boundary of this grid. The θ boundaries are ordinary ones at 0.7 rad
  from the equator, and the field vanishes there too: the latitude taper is
  `smoothstep(ρ, 0.03, 0.12)` on the analytic density, so the atmosphere is
  field free by construction, 22,340 of D5's 91,584 cells.
* **Not caused directly by floors or repairs.** `recover()` writes back only
  indices 0 to 4 of the state, `for(int d=0;d<5;++d) states[i][d]=next[d];`,
  and its own comment is explicit: fixed D, S, B, only the energy equation is
  repaired. **B is never touched by the limiter.** One indirect route survives,
  since S is rewritten and feeds the induction flux at the next step, but the
  core records **zero floors and zero repairs** on all three grids and the
  atmosphere, which carries the bulk of the activity, has no field. The only
  overlap between limiter activity and field-bearing cells is the surface shell.
* **And the floor budget does not follow the divergence.** Over the last
  quarter `added_E/M0` grows by 1.10 to 1.20 while the per-cell divergence grows
  by 1.45 to 3.33. Over the third quarter the floor budget grew by 2.26 to 2.83.
  Floor activity **decelerates** while the divergence runs away.

#### What the logs do localise is the time, not the place

The `@invariant` lines carry the running maximum at each of the 24 samples.

| | t=150 | t=225 | t=300 | last quarter |
|---|---:|---:|---:|---:|
| D4, dr=0.25 | 4.456e-12 | 5.911e-12 | 8.555e-12 | **×1.45** |
| D5, dr=0.125 | 3.507e-12 | 3.986e-12 | 7.769e-12 | **×1.95** |
| D6, dr=0.0625 | 3.946e-12 | 4.082e-12 | 1.359e-11 | **×3.33** |

**At t=225 D5 and D6 agree to 2 %**, 3.986e-12 against 4.082e-12. The whole dr
dependence of this guard is created in the **final 75 M**. That is the sharpest
localisation the logs permit and it is temporal. In space they permit none:
`peakCellRelative_` is a running maximum over every corner and every step and
**no index is recorded anywhere**, and these runs wrote no snapshot.

#### The outer band is the only band whose fit window reaches that interval

The fit window is the gain in [e^0.6, e^3.0]. Taking s from `s_pred*t_end` ring
by ring on D6's mesh:

| band | window | beyond t=225 | late samples |
|---|---|---:|---:|
| inner [13,15] | [38, 190] M | **0 %** | 0 |
| gap (15,16) | [45, 224] M | 1 % | 0 |
| middle [16,18] | [52, 261] M | 17 % | 2 |
| gap (18,19) | [60, 297] M | 30 % | 5 |
| outer [19,21] | [69, 300] M | **32 %** | 6 |

The outer band's gain tops out near e^2.4 to e^2.9, below the e^3.0 that would
close its window, so it is fitted to t_end while the inner band's window shuts
at 190 M. The ordering of the three bands' guard residuals follows this ordering
of exposure on all three grids.

#### The observation that refutes the temporal coincidence as a cause

| | inner | middle | outer |
|---|---:|---:|---:|
| D4, dr=0.25 | 0.0551664 | 0.102554 | 0.205030 |
| D5, dr=0.125 | 0.0783128 | 0.112548 | 0.251687 |
| D6, dr=0.0625 | 0.143588 | 0.192232 | 0.388742 |
| **D4 → D6** | **×2.60** | ×1.87 | ×1.90 |

**Every band degrades under refinement of dr, and the band that degrades most is
the inner one, whose exposure to the late phase is exactly zero.** The late
divergence runaway therefore cannot be the cause of the fit degradation under dr
refinement. The obstacle was misnamed in the previous section: it is not that
the outer band degrades, it is that **all three bands degrade in roughly the
same proportion and the outer band is merely the one nearest its bound**.

#### The common cause that remains, and why it is not settled

The likeliest common cause is not that either anomaly feeds the other. It is
that **both guarded quantities are maxima whose number of samples grows as
1/dr**. The residual guard is a maximum over the rings of a band, 8 of them at
dr=0.25 and 32 at dr=0.0625. The divergence guard is a maximum over corners,
four times as many at each halving, with a running maximum over time on top. A
maximum over N draws from one fixed distribution grows with N without anything
physical degrading at all.

The previous section had already measured half of this without naming it: **the
median residual rises by 5.5 % while the maximum rises by 22.8 %**, which is the
signature of a lengthening tail rather than a shifting distribution.

What weakens it, recorded here rather than left out: subsampling D5's outer band
back to D4's 8 rings still gave a maximum of 0.2517 in one phase, so the breach
survives the ring count in one phase out of two. The hypothesis is the best one
available and it is **not established**. For the divergence it cannot even be
tested with the logs in hand, which report a maximum and never a distribution.

### D7 — declared before being launched

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 288 --time 300 --tolerance 0.15 --verbose
```

**Exactly D5's command on exactly D5's grid**, dr=0.125, with the divergence
instrumented. Refining dr further is excluded: D6 showed what it costs and this
run exists to understand that cost, not to repeat it.

Two additions, both **output only**, to be verified before launch by the
protocol used for the time-step accounting: five configurations identical
character for character apart from the new lines, and CTest 20 of 20.

1. At each invariant sample, **the position of the corner holding the running
   maximum**: its radius, colatitude, proper height, the analytic density there,
   the region of the audit's own split (core, surface, atmosphere), and whether
   it falls inside a ramp of the field envelope.
2. At each invariant sample, the **quantiles** of the per-corner relative
   divergence over the corners the measure admits: median, 90th, 99th, 99.9th
   percentile, and the maximum, with the number of admitted corners.

**The enforced bound stays the maximum at 1.0e-11, unchanged.** Reporting
quantiles beside it is not relaxing it, and no band is narrowed, no run
shortened and no fit window touched.

Choosing D5's grid is not incidental: it is **reproducible bit for bit**, which
gives this run a built-in counter-test.

#### The reading rule, fixed here so no freedom is left afterwards

**Identity control, first.** The 24 values of `div_cell_relative`, the `dt_cfl`
and `steps` line, the three `worst_log_residual` values and every `fit` line
must be **identical to D5's, character for character**. If a single one differs,
the instrumentation changed the arithmetic: **D7 is void, nothing whatever is
read**, and the instrumentation is corrected before anything else is run. This
is the counter-test that must fail if the change is not output only.

**Inherited discipline.** D7 reproduces D5 exactly, so **D7's medians are D5's
medians, which are void and unread**. No median, no ratio, no criterion error
and no crest of this grid is read, whatever the outcome; the branches of
`fd744c5` are not evaluated on it and no reading of criterion A is taken from
it. The residual guard will breach at 0.251687 exactly as D5's did: expected,
declared, and without effect on the two readings below. **Every other guard
remains a veto on those readings**: if the per-cell ∇·B exceeds 1.0e-11, or a
mass or energy residual exceeds 1e-10, or any floor, repair or ceiling appears
in the core, or any band reports `missing` > 0, then nothing is read.

**Question 1 — where.** Let (r\*, θ\*) be the position of the running maximum at
t=300, and ρ\* the analytic density there.

* **A — envelope edge.** r\* < 12.0 or r\* > 24.0. The peak sits in a ramp of the
  confinement envelope, not in the measured bands; there is no spatial
  co-location with any band; and the response is to resolve or widen the ramps,
  declared separately when it comes. No bound is relaxed.
* **B — in the band, outside the full-strength field.** 12.0 ≤ r\* ≤ 24.0 and
  ρ\* < 0.12. The peak sits on the latitude taper, where limiter activity and
  field coexist, so the indirect route through S becomes the leading candidate
  and the next test is a floor counter per region and per step, declared
  separately.
* **C — in the full-strength field.** 12.0 ≤ r\* ≤ 24.0 and ρ\* ≥ 0.12. Record
  r\*: **if it lies in [19,21]** the spatial co-location with the worst band is
  established, and if it does not, the coincidence with that band is temporal
  only.
* **D — the envelope argument is wrong.** r\* ≤ 10 or r\* ≥ 26, which the measure
  is supposed to make impossible. The diagnosis of this section is rewritten
  before anything else is run.

**Question 2 — a tail, or the whole distribution.** Between t=225 and t=300,
within this one run:

* **E — tail event.** The maximum rises by **1.5× or more** while the 99th
  percentile rises by **1.2× or less**. The runaway is a few corners, the guard
  is sampling an extreme, and the dr dependence of the maximum is consistent
  with extreme-value inflation.
* **F — whole-distribution drift.** The median, the 90th and the 99th
  percentiles **all** rise by 1.5× or more, and in the same proportion as the
  maximum to within 30 %. This is a global loss of cancellation and
  extreme-value inflation is excluded as the explanation.
* **G — neither.** Any other combination: recorded as such, no attribution made,
  and the single-mechanism picture of this section is wrong.

#### Cost

D5 was timed at **4,561.69 s, 1 h 16 min** at ten threads, and D7 is the same
grid for the same duration. Sorting 91,584 doubles 24 times is a matter of
milliseconds. The rebuild and the identity pass over the five short
configurations add about five minutes.

### D7 — result: identity confirmed, the peak localised, branches B and G taken

Launched at ten threads on the binary at `44df202` against the declaration at
`ad8549c`, finished in **4,567.14 s**, 0.12 % above the 4,561.69 s announced.
Exit code 1, `verdict=fail`, which is D5's own failure and was declared in
advance: see the inherited discipline below.

#### The identity control passed, and more than it asked for

| item the rule names | count | result |
|---|---|---|
| `div_cell_relative` | 25 | identical, character for character |
| `dt_cfl` and `steps` line | 1 | identical: `dt_cfl=0.0120219 steps=24960 dt_mean=0.0120192` |
| `worst_log_residual` | 3 | identical: 0.0783128, 0.112548, 0.251687 |
| `fit` lines | 48 | identical |

The rule names **24** values of `div_cell_relative`; the log carries **25**, the
24 invariant samples plus the final summary line. All 25 were compared, which is
the named set and one value more.

The control was then extended beyond what the rule asks, on the whole log: every
line of D7 outside the 48 new ones and the wall-clock line is **identical to
D5's, line for line**, with a single difference, and that difference is a
**permutation**: `dt_cfl` now precedes the conservation audit instead of
following it. That is commit `c144861`, declared as output only and verified on
five configurations before D7 was launched. No value differs anywhere in the
run.

**The counter-test therefore failed as it was required to fail.** The
instrumentation at `44df202` changed no arithmetic: the same 288x318 grid,
stepped 24,960 times, produced the same numbers it produced before the
diagnostics existed.

#### The guards, before any reading

| guard | bound | D7 | verdict |
|---|---|---|---|
| per-cell ∇·B, relative | < 1.0e-11 | 7.76891e-12 | pass, 77.7 % of the bound |
| mass residual | < 1e-10 | 1.49254e-14 | pass |
| energy residual | < 1e-10 | 9.68821e-17 | pass |
| core floors, repairs | 0 | 0, 0 | pass |
| ceilings ρ, W, σ | 0 | 0, 0, 0 | pass |
| `missing`, each of three bands | 0 | 0, 0, 0 | pass |

**No veto fired, so both readings are taken.** The worst log residual of the
outer band stands at 0.251687 against a 0.25 limit: that breach was written into
the declaration, with its exact value, as D5's known failure, and the rule gives
it no effect on these two readings.

**Inherited discipline, honoured.** D7 reproduces D5 bit for bit, so D7's
medians *are* D5's medians, which are void and unread. No median, no ratio, no
criterion error and no crest of this grid is read here; the branches of `fd744c5`
are not evaluated on it; no reading of criterion A is taken from it. The values
are in the log and they are not read.

#### Question 1 — where: branch **B**

The running maximum occupied exactly two corners over the whole run.

| interval | r | θ | z | ρ | region | envelope | ramp | i, j |
|---|---|---|---|---|---|---|---|---|
| t = 12.5 → 250 | 18.25 | 2.04627 | −8.67818 | 0.0794051 | surface | 1 | no | 82, 267 |
| t = 262.5 → 300 | 19.625 | 2.01985 | −8.81338 | 0.0924897 | surface | 1 | no | 93, 261 |

At t=300, therefore, **r\* = 19.625, θ\* = 2.01985, ρ\* = 0.0924897**.

* **A is excluded.** r\* is neither below 12.0 nor above 24.0, and the instrument
  states it directly: `envelope=1 ramp=no`. The peak is not in a radial ramp of
  the confinement envelope.
* **B is taken.** 12.0 ≤ 19.625 ≤ 24.0 and 0.0924897 < 0.12.
* **C is excluded.** ρ\* < 0.12.
* **D is excluded.** 10 < 19.625 < 26. The confinement argument of the preceding
  section holds and no diagnosis is rewritten on this account.

The branches are disjoint and exactly one is taken: **B, in the band, outside
the full-strength field.** The peak sits on the latitude taper, as B describes.
That taper is `smoothstep(ρ, 0.03, 0.12)`, so at ρ\* = 0.0924897 the field is at
**0.7768 of full strength** — inside the ramp, near its top, not past it.

Two observations recorded as facts and not as branch outcomes, since the rule
asks for neither under B:

* r\* = 19.625 **lies inside [19,21]**, the outer band, the band carrying the
  worst log residual. The rule asks for this record under C only. Noted here
  because it is on the same line; it is a position, not an attribution.
* The corner that held the maximum for the first 250 M, r = 18.25, lies in the
  diagnostic gap (18,19), which enters no median, no guard and no gate.

Both corners sit below the equator, θ\* being 0.449 rad from it, in the surface
region of the audit's own density split, at a proper height of about 8.8. There
is no pole in this wedge and neither corner is near its θ boundary.

#### Question 2 — a tail, or the whole distribution: branch **G**

Between t=225 and t=300, within this one run:

| statistic | t = 225 | t = 300 | factor |
|---|---|---|---|
| median | 4.52972e-15 | 5.24022e-15 | ×1.157 |
| 90th percentile | 1.76505e-14 | 2.20837e-14 | ×1.251 |
| 99th percentile | 1.46632e-13 | 2.10159e-13 | ×1.433 |
| 99.9th percentile | 2.26099e-12 | 3.57972e-12 | ×1.583 |
| maximum | 3.51772e-12 | 7.76891e-12 | ×2.209 |
| admitted corners | 67,589 | 76,444 | ×1.131 |

* **E is excluded.** Its first condition is met, the maximum rising ×2.209
  against a 1.5 threshold, but its second is not: the 99th percentile rises
  ×1.433, well above the 1.2 ceiling E sets. This is not a tail event by the
  test written down for it.
* **F is excluded.** F requires median, 90th and 99th percentiles **all** to
  rise ×1.5 or more. None of the three does: ×1.157, ×1.251, ×1.433.
* **G is taken.** Neither combination holds.

**G is recorded as such, and no attribution is made.** Per G, the
single-mechanism picture of the preceding section — both guards being maxima,
with extreme-value inflation as the common cause — **is wrong**, and that
section owes an erratum.

The shape is recorded without being explained, because it is what the log says
and refusing to write it down would be a worse failure than refusing to account
for it: growth over the final 75 M is **monotone increasing in quantile order**,
1.157, 1.251, 1.433, 1.583, 2.209, with no plateau and no step. Every part of
the distribution rises; the higher the quantile, the faster. At t=300 the
maximum stands at 2.17 times the 99.9th percentile, so it is an outlier even
against the top 0.1 % of 76,444 corners, while the body of the distribution has
moved too. Neither of the two mechanisms this document had written down
describes that, and the rule forbids inventing a third here.

#### What D7 settles and what it does not

It settles three things. The instrumentation at `44df202` is output only on a
full production run and not merely on five short configurations. The peak of the
per-cell divergence is **inside the measured radial range**, in the surface
region, on the latitude taper, at r = 19.625 at the end of the run — a position
this document had been unable to name from any existing log or snapshot. And the
growth of that peak over the final 75 M is neither a pure tail event nor a
uniform drift, by the thresholds fixed before the measurement.

It settles nothing about criterion A. D7's medians are D5's, void and unread,
and this run was never a measurement of growth rates.

It does not explain the dr dependence of the maximum, 1.35942e-11 at dr=0.0625
against 7.76891e-12 at dr=0.125. Question 2 was deliberately written to compare
times **within one run**, not grids across runs, so no inference about the dr
scaling may be drawn from G. The corner count rising ×1.131 inside this run is
recorded for the same reason and carries no attribution either.

It does not locate D6's peak. D6 ran on a binary predating this instrumentation,
and D6 is void in any case.

**What B commits to next**, declared separately before it is run: a floor and
repair counter per region and per step. The audit already shows that counter has
something to count exactly where the peak sits — the core reports zero floors
and zero repairs, while the surface region reports 137,346 floors and 46,924
repairs over the run — and this document has already established that `recover()`
writes back only state indices 0 to 4, so the limiter never touches B directly.
Any route from limiter activity to ∇·B must pass through S, which is what B
names as the leading candidate and what that counter is meant to expose.

### D8 — declared before being launched

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 144 --time 300 --tolerance 0.15 --bandlo 11 --verbose
```

**Exactly D4's command on exactly D4's grid**, nr=144, dr=0.25. E4 removed the
only explanation this document had for the growth of the per-cell ∇·B, and
branch B of D7 named what to measure next: the peak sits on the latitude taper,
in the surface region, where floor activity and field coexist, and the limiter
can reach ∇·B only through S. D8 measures that route.

**Why D4's command and not D3's.** The grid nr=144 is shared by D3, which ran
with `bandLo`=12, and D4, which ran with `bandLo`=11. D4 is chosen for one
reason: **its log is on disk and complete**, so the identity control below can
be run character for character instead of against scalars quoted in this
document. The cost of that choice is that D8 inherits the `bandLo` confound E2
is about, so **no comparison of D8's counters against D7's is made** — and none
is needed, because all three questions below are internal to this single run.

#### The three additions, all output only

Verified before launch by the protocol used for the time-step accounting and for
the divergence instrumentation: five configurations identical character for
character apart from the new lines, and CTest 20 of 20.

1. **One line per time step**, `@limiter_step`, carrying for each of the three
   audit regions — core, surface, atmosphere, split by the analytic density
   exactly as `audit()` splits them — the floors and the repairs that fired in
   that step alone, obtained by differencing the per-cell counters the solver
   already keeps. Per step rather than per sample because a sample interval of
   this run holds about 900 steps, and a co-movement test over 24 points is not
   a test.
2. **The momentum those operations rewrite**, in the same line and by the same
   three regions. Two separate accumulators, because the two must not be
   conflated: `rdS` is the momentum change made by the energy repair itself, at
   the point where it is applied, and `dS` is the momentum change made at the
   state writeback, which covers the floors and the repair together. The
   comment in `recover()` states that the repair holds D, S and B fixed; `rdS`
   measures that claim rather than assuming it, and is expected to be zero.
   Both are the Euclidean norm of the change in the three coordinate components
   of the densitised momentum, weighted by cell volume as the energy accounting
   already is. **It is a coordinate-component norm and not an invariant**; it is
   fit to be compared with itself across regions and times, which is all the
   rule below asks of it, and it is not to be quoted as a physical momentum.
3. **The instantaneous divergence peak and its position**, in the same line.
   `trackDivergence()` already computes both at every step and keeps only the
   running maximum; the value and the corner are now also retained as they are,
   so this costs no extra sweep. Plus one `@limiter_bands` line per band at the
   end of the run, giving the surface floors, repairs and momentum per surface
   cell inside each band's radial range.

**No bound is relaxed, no band narrowed, no run shortened and no fit window
touched.** The enforced per-cell ∇·B bound stays the maximum at 1.0e-11 and the
residual limit stays 0.25.

#### The reading rule, fixed here so no freedom is left afterwards

**Identity control, first.** D8 must reproduce D4. The 25 `div_cell_relative`
values, the `dt_cfl` and `steps` line, the three `worst_log_residual` values and
all 24 `fit` lines must be **identical to D4's, character for character**, and
so must every other line of the run outside the new ones and the wall-clock
line. **One permutation is expected and allowed**: D4 ran before `c144861`, so
its `dt_cfl` line follows the conservation audit instead of preceding it. That
move was declared output only and verified on five configurations and again on a
full run by D7. **Any difference in any value voids D8: nothing whatever is
read**, and the instrumentation is corrected before anything else is run. This
is the counter-test that must fail if the additions are not output only.

**Inherited discipline.** D8 reproduces D4 exactly, so **D8's medians are D4's
medians**, which were read under D4's own rule and are already recorded in this
document. No median, no ratio, no criterion error and no crest is read again
here, and **no reading of criterion A is taken from D8** in either direction.
Its only readings are the three below. Every guard remains a veto on them: if
the per-cell ∇·B exceeds 1.0e-11, or a mass or energy residual exceeds 1e-10,
or any floor, repair or ceiling appears in the core, or any band reports
`missing` > 0, then nothing is read. D4 held all of them, so a breach here would
be a failure of the identity control first.

Three definitions used by every question below. **The third quarter** is
t ∈ [150, 225) and **the final quarter** is t ∈ [225, 300], the window D7
measured. **m** is the mean over the steps of a quarter of the instantaneous
per-corner relative ∇·B peak, and **f** is the surface floor count of a quarter
divided by its number of steps. Write g_div = m(final)/m(third) and
g_floor = f(final)/f(third).

**Question 3 — does surface floor activity follow ∇·B in time?** Taken as a
decision tree, so exactly one branch applies.

* **H — it tracks.** g_div ≥ 1.2 and g_floor ≥ 1.2 and the two agree to within a
  factor 1.5, that is 1/1.5 ≤ g_floor/g_div ≤ 1.5. Floor activity and divergence
  grow together and the indirect route through S survives in time.
* **I — the divergence grows without the floors.** g_div ≥ 1.2 and
  g_floor ≤ 1.0. Surface floor activity is **not** the driver in time, and the
  route through S is refuted on the temporal axis whatever Question 4 says.
* **J — the floors grow without the divergence.** g_div < 1.2 and
  g_floor ≥ 1.2. On this grid the divergence does not grow over the window at
  all, so D7's temporal finding does not carry to dr=0.25 and that fact is the
  reading.
* **K — neither grows.** g_div < 1.2 and g_floor < 1.2. The window holds no
  growth to compare; reported with both numbers, no attribution.
* **L — any other combination.** Both grow but out of proportion, or g_floor
  falls between 1.0 and 1.2. Recorded as such, no attribution made.

**Question 4 — does surface floor activity follow ∇·B in space?** Over the steps
of the final quarter in which the surface floor increment is non-zero, let φ be
the fraction in which the surface cell carrying the largest floor increment of
that step lies within **|Δr| ≤ 1.0 and |Δθ| ≤ 0.05 rad** of the corner holding
the instantaneous divergence peak. The thresholds are **physical, not in cells**,
deliberately: the whole obstacle is a dr dependence, and a threshold in cells
would change meaning with the mesh. At dr=0.25 they are 4 cells radially and
about 11 in θ, against a band 2 wide in r and a wedge 1.4 rad across.

* **M — co-located.** φ ≥ 0.5.
* **N — not co-located.** φ ≤ 0.1. The peak is in the surface region, as D7
  showed, but not where the floors fire, and proximity of region is not
  proximity of place.
* **O — intermediate.** 0.1 < φ < 0.5. Recorded as such, no attribution.
* **Inapplicable** if fewer than 20 steps of the final quarter have a non-zero
  surface floor increment: the count is reported, no branch is taken, and no
  attribution is made.

**Question 5 — does surface floor activity follow the residuals in space?** The
residuals are measured once per ring over a fit window and have no time series,
so the only axis on which they can be followed is radius, where they rise
outward: D4 reported 0.0551664, 0.102554 and 0.20503 for the inner, middle and
outer band. Let s be the surface floor count per surface cell over the whole run
inside a band's radial range, from the `@limiter_bands` lines.

* **P — it follows.** s_outer > s_middle > s_inner strictly, and
  s_outer/s_inner ≥ 1.5. Floor activity rises outward in the same order as the
  residual, and the two are spatially consistent on this grid.
* **Q — it opposes.** s_outer < s_middle < s_inner strictly. Floor activity
  falls outward while the residual rises, which refutes floor activity as the
  spatial explanation of the residual gradient.
* **R — flat or non-monotone.** Anything else, including a monotone rise with
  s_outer/s_inner < 1.5. Recorded as such, no attribution made.

If s_inner = 0 the ratio is reported as unbounded and counts as ≥ 1.5; the
strict ordering must still hold on its own for P to be taken.

**What no branch of any of the three questions may do.** None of them relaxes a
bound, reads a median, narrows a band, shortens a run or touches a fit window.
Branches I, N and Q are refutations and are to be recorded as readily as H, M
and P: the point of writing them down now is that a route this document has
called "the leading candidate" can be killed by its own test.

#### Cost

D4 was timed at **2,036.23 s, 34 min** at ten threads, on 45,792 cells and
21,816 steps. The additions sweep the cells once more per step, about 1.0e9 cell
visits over the run, and write about 21,800 lines, some 6 MB. Expect
**2,100 to 2,300 s, 35 to 39 min**. The rebuild and the identity pass over the
five short configurations add about five minutes.

### D8 — result: identity confirmed, and a rule that cannot answer its own questions

Launched at ten threads on the binary at `6e40e41` against the declaration at
`cf04663`, finished in **2,106.42 s**, inside the declared 2,100 to 2,300 s and
3.4 % above D4's 2,036.23 s. Exit code 0, `verdict=pass`.

#### The identity control passed

| item the rule names | count | result |
|---|---|---|
| `div_cell_relative` | 25 | identical, character for character |
| `dt_cfl` and `steps` line | 1 | identical: `dt_cfl=0.0137596 steps=21816 dt_mean=0.0137514` |
| `worst_log_residual` | 3 | identical: 0.0551664, 0.102554, 0.20503 |
| `fit` lines | 24 | identical |

Extended to the whole log, as D7's control was: strip the 21,816 `@limiter_step`
lines, the 3 `@limiter_bands` lines, the 48 `@div_peak` and `@div_quantiles`
lines and the wall-clock line, and **132 lines remain on each side, identical,
with one line moved** — the `dt_cfl` permutation the declaration named in
advance as expected and allowed, because D4 predates `c144861`. Nothing else
differs anywhere in the run. The `@div_*` lines are additions relative to D4 as
well, from `44df202`, which D7 verified output only on a full run; no value D4
reported has changed.

There are exactly 21,816 `@limiter_step` lines against `steps=21816`, so the
per-step accounting covers every step and no more.

**The counter-test failed as it was required to fail.** The additions at
`6e40e41` changed no arithmetic.

#### The guards, before any reading

| guard | bound | D8 | verdict |
|---|---|---|---|
| per-cell ∇·B, relative | < 1.0e-11 | 8.5553e-12 | pass, 85.6 % of the bound |
| mass residual | < 1e-10 | −1.52259e-14 | pass |
| energy residual | < 1e-10 | 2.01841e-16 | pass |
| core floors, repairs | 0 | 0, 0 | pass |
| ceilings ρ, W, σ | 0 | 0, 0, 0 | pass |
| `missing`, each of three bands | 0 | 0, 0, 0 | pass |
| worst log residual, each band | < 0.25 | 0.0551664, 0.102554, 0.20503 | pass |

No veto fired, so the three readings are taken. **Inherited discipline
honoured**: D8's medians are D4's, read under D4's own rule and already
recorded, and no reading of criterion A is taken here in either direction.

#### Question 3 — time: branch **L**

The third quarter holds 5,454 steps and the final quarter 5,455.

| quantity | third quarter | final quarter | ratio |
|---|---|---|---|
| mean instantaneous per-corner ∇·B peak | 5.21139e-12 | 7.12068e-12 | g_div = **1.3664** |
| surface floors per step | **0** | **0** | g_floor = **0/0** |
| surface floors, total | 0 | 0 | |
| surface repairs, total | 0 | 0 | |

g_div ≥ 1.2, so branches K and J are out. The remaining three tests all compare
g_floor against a number, and **g_floor is 0/0: the rule defines it as
f(final)/f(third) and f(third) is zero, so the expression is undefined and none
of the three evaluates.** Branch L is the declared catch-all for any
combination the four tests do not cover, so **L is taken, and L makes no
attribution.**

**Branch I was not taken, and the reason is worth stating plainly.** I's
description — the divergence grows without the floors — is what the numbers
describe. Its *test* is g_floor ≤ 1.0, and reading 0/0 as 1.0 requires a
convention the rule does not contain. Supplying that convention after seeing
the result, in order to reach a stronger conclusion than the rule licenses,
would be exactly the failure the pre-declaration discipline exists to prevent.
The rule is applied as written: **L, no attribution.**

#### Question 4 — space: **inapplicable**, as the rule foresaw

Steps of the final quarter with a non-zero surface floor increment: **0**,
against the declared threshold of 20. The rule's own clause applies: the count
is reported, no branch is taken, and no attribution is made. **M, N and O are
all untaken.**

#### Question 5 — the residual gradient: branch **R**

| band | surface cells | surface floors | per cell |
|---|---|---|---|
| inner r=[13,15] | 696 | **0** | 0 |
| middle r=[16,18] | 886 | **0** | 0 |
| outer r=[19,21] | 1,236 | **0** | 0 |

P requires s_outer > s_middle > s_inner strictly, which 0 > 0 > 0 fails. Q
requires the strict reverse, which fails for the same reason. **R is taken, and
R makes no attribution.** The clause about s_inner = 0 does not rescue P,
because the declaration states the strict ordering must hold on its own.

**There is no surface floor activity inside any reporting band at any time in
this run.** Not little: none.

#### What the instrumentation recorded, with no attribution attached

These are measurements, not readings of criterion A, and no branch above
licenses an inference from them. They are written down because refusing to
record them would be worse than refusing to explain them, and because the next
declaration has to be built on them.

Surface floor activity exists, and it is confined to the **first tenth of the
run**: 2,129 steps out of 21,816, from t = 1.18 to t = 30.45, carrying all
43,934 surface floors. Where it sits, while it lasts: r from 8.125 to 11.62,
median 8.375, against an inner boundary at r = 8, and θ from 1.058 to 1.238,
north of the equator. The reporting bands begin at r = 13. Its median
separation from the divergence peak over those 2,129 steps is |Δr| = 10.12 and
|Δθ| = 0.80, and **0 of 2,129 steps** fall inside the window Question 4
declared, which is 0 even outside the quarter the question was restricted to.

By eighths of the run:

| t | surface floors | atmosphere floors | surface dS | atmosphere dS | mean ∇·B peak |
|---|---:|---:|---:|---:|---:|
| [0, 37.5) | 43,934 | 22,610 | 3.97e-06 | 1.335e-06 | 2.029e-12 |
| [37.5, 75) | 0 | 42,938 | 0 | 2.148e-06 | 3.388e-12 |
| [75, 112.5) | 0 | 20,378 | 0 | 8.015e-07 | 3.520e-12 |
| [112.5, 150) | 0 | 151,844 | 0 | 1.633e-05 | 3.994e-12 |
| [150, 187.5) | 0 | 175,950 | 0 | 3.625e-05 | 4.867e-12 |
| [187.5, 225) | 0 | 157,660 | 0 | 1.402e-04 | 5.556e-12 |
| [225, 262.5) | 0 | 131,146 | 0 | 2.569e-04 | 5.888e-12 |
| [262.5, 300] | 0 | 89,602 | 0 | 1.518e-04 | 8.352e-12 |

The mean divergence peak rises in every eighth without exception. The momentum
rewritten in the atmosphere is **153 times** the momentum ever rewritten in the
surface over the whole run, 6.0569e-04 against 3.9703e-06, and in the final
eighth it falls by 41 % while the divergence peak rises by 42 %. **No
attribution is made from any of this**, by Q3's branch L, Q4's inapplicability
and Q5's branch R alike.

One claim the instrumentation did settle, because it was built to: the repair
momentum is **6.8e-10 of the writeback momentum** in the atmosphere and of the
same order in the surface. The comment in `recover()` says the energy repair
holds D, S and B fixed; that is now measured and true to round-off. All momentum
the limiter rewrites comes from the floors.

#### Three defects in the rule, and one in the instrument

The rule was applied exactly as committed and returned nothing decided on any
of its three questions. That is a failure of the rule, not of the run, and it
is mine.

1. **It assumed surface floor activity exists in the late phase.** It is
   identically zero after t = 30.45, so both quarters Question 3 compares are
   empty of it.
2. **It assumed surface floor activity exists in the reporting bands.** It is
   identically zero in all three, so Question 5 compares three zeros.
3. **Question 3's ratio is undefined when f(third) = 0**, a case the branch tree
   does not cover, so branch L absorbs it as a catch-all rather than by design.
   A rule whose decisive branch is reached by default has not decided anything.

The instrument was mis-aimed in one way as well. D7's branch B pointed at the
surface, so `@limiter_step` records the **surface** cell carrying the most
floors and no other region's position. The momentum is overwhelmingly rewritten
in the atmosphere, so the one region whose activity grows with the divergence is
the one region whose *position* this instrument never recorded. The spatial
question cannot be asked of it with the output now in hand.

#### What D8 settles and what it does not

It settles that the additions at `6e40e41` are output only on a full production
run, that the energy repair moves no momentum, and that **surface floor activity
is not a candidate for anything after t = 30.45, because it does not exist
after t = 30.45**. That last statement is a measurement, and it is the one
durable result of the run: the route D7's branch B called the leading candidate
cannot operate through the surface region on this grid in the window where the
divergence grows.

It settles nothing about criterion A. D8's medians are D4's, already read.

It decides none of its own three questions, and it does not replace the
explanation E4 withdrew. Whether the atmospheric limiter activity has anything
to do with the divergence is **not answered here and must not be read from the
table above**; it requires a new declaration, with the atmosphere's position
instrumented and with thresholds that do not assume activity where this run
shows none.

### D9 — declared before being launched

```
grmhd_s7_mri_torus --measure --nt 318 --rin 8 --rout 44 --nr 288 --time 300 --tolerance 0.15 --verbose
```

**Exactly D7's command on exactly D7's grid**, nr=288, dr=0.125, with the floor
maximum of every region instrumented. D8 refuted the surface as a candidate on
its own grid and left the atmosphere, which rewrote 153 times more momentum,
with no position recorded. E5 records both the refutation and the defect. D9
puts to the atmosphere the two questions D8 could only put to the surface, on a
finer grid, and it fixes the rule defects E5 names before asking anything.

**Why D7's grid.** Its log is complete on disk, so the identity control runs
character for character; it is the grid on which the divergence growth was
measured quantile by quantile, so the time axis of Question 6 is comparable
with a measurement already published; and it carries no `bandLo` confound,
unlike D8. The cost is that dr=0.125 doubles the step count against D8.

#### What is instrumented, all output only

Verified before launch by the five-configuration protocol after a clean
rebuild, and CTest 20 of 20, at `8e3a91c`. Per time step, under `--verbose`:

* floors and repairs for each of the three audit regions, and **the momentum
  those operations rewrite** for each, as two separate accumulators so that the
  repair's own contribution is never conflated with the writeback's — already
  present since `6e40e41`;
* **the position of the floor maximum of each region**, its floor count, and its
  separation from the instantaneous divergence peak in radius and colatitude, in
  physical units — new at `8e3a91c`;
* the instantaneous divergence peak and its corner.

**The enforced bound stays the maximum at 1.0e-11 and the residual limit stays
0.25.** No band is narrowed, no run shortened, no fit window touched.

#### The reading rule, fixed here so no freedom is left afterwards

**Identity control, first.** D9 must reproduce D7. The 25 `div_cell_relative`
values, the `dt_cfl` and `steps` line, the three `worst_log_residual` values and
all 48 `fit` lines must be **identical to D7's, character for character**, and
so must every other line outside the new line types and the wall-clock line.
**No permutation is expected or allowed this time**: D7 ran after `c144861`, so
its `dt_cfl` line already sits where this binary puts it, and the control is
therefore stricter than D8's. Any difference in any value voids D9 and
**nothing whatever is read**.

**Core cross-check, second.** The audit asserts zero floors and repairs in the
core. The core's floor maximum must therefore read `core_f=0` and
`core_r=core_th=-1` at **every one of the roughly 24,960 steps**. A single step
where it does not contradicts the audit's own counter, and then D9 is void and
the disagreement is diagnosed before anything else is run. This is a new
counter-test that the earlier instrumentation could not perform.

**Inherited discipline.** D9 reproduces D7, which reproduces D5, and **D5 was
void by the guard declared for it**. So D9's medians are D5's medians, which are
void and unread: no median, no ratio, no criterion error and no crest is read,
and **no reading of criterion A is taken from D9** in either direction. The
residual guard will breach at 0.251687 exactly as D5's and D7's did: expected,
declared, and without effect on the readings below. Every other guard remains a
veto on them: per-cell ∇·B above 1.0e-11, a mass or energy residual above 1e-10,
any floor, repair or ceiling in the core, or any band with `missing` > 0, and
nothing is read.

##### How a zero or an undefined ratio is read

E5 records that the D8 rule reached its decisive branch by default because it
had assumed its quantities were non-zero. This clause removes that failure mode
for **every ratio defined below, without exception**. Each ratio has the form
x(final)/x(third). Before it is formed, the two values are inspected and one of
four cases is recorded:

* **both zero** — x(third) = 0 and x(final) = 0. The ratio is **not formed**.
  It is read as **did not grow**, and this is a positive finding rather than an
  inapplicability: a quantity absent from both windows cannot follow anything
  in them.
* **appears** — x(third) = 0 and x(final) > 0. The ratio is reported as
  unbounded and read as **grew**. An unbounded ratio can satisfy no bounded
  proportion test, so wherever a proportion is required it counts as failing it.
* **disappears** — x(third) > 0 and x(final) = 0. The ratio is 0 and read as
  **did not grow**.
* **both positive** — the ratio is formed and used as written.

**No branch below may be reached by default.** Each question's branches are
exhaustive over these four cases crossed with the declared thresholds, and every
case is mapped to a branch here rather than left to a catch-all.

##### Question 6 — does the atmosphere follow the divergence in time?

The third quarter is t ∈ [150, 225) and the final quarter t ∈ [225, 300], the
windows D7 and D8 used. Let **m** be the mean over the steps of a quarter of the
instantaneous per-corner relative ∇·B peak, **a** the atmosphere floor count of
a quarter divided by its number of steps, and **p** the atmosphere writeback
momentum of a quarter divided by its number of steps. Write
g_div = m(final)/m(third), g_atmf = a(final)/a(third) and
g_atmp = p(final)/p(third).

**g_atmp selects the branch, and g_atmf is recorded beside it without selecting
anything.** The reason is a measurement, not a preference: D8 established that
the energy repair moves 6.8e-10 of the momentum the writeback moves, so the
floors move all of it, and momentum is the only quantity by which limiter
activity can reach the field at all. A count of floors says how often; the
momentum says how much. The divergence is strictly positive at every step, so
g_div is always in the **both positive** case.

* **S — the atmosphere tracks the divergence.** g_div ≥ 1.2, g_atmp ≥ 1.2, and
  the two agree to within a factor 1.5, that is 1/1.5 ≤ g_atmp/g_div ≤ 1.5.
* **T — it grows, out of proportion.** g_div ≥ 1.2 and g_atmp ≥ 1.2 but outside
  that factor. The **appears** case lands here, since an unbounded ratio fails
  every bounded proportion test.
* **U — the divergence grows and the atmosphere does not.** g_div ≥ 1.2 and
  g_atmp ≤ 1.0. The **both zero** and **disappears** cases land here, both being
  read as did not grow. This is a refutation on the temporal axis and is to be
  recorded as readily as S.
* **W — the atmosphere rises weakly.** g_div ≥ 1.2 and 1.0 < g_atmp < 1.2. A
  rise below the threshold set for growth; recorded as such, no attribution.
* **V — the divergence does not grow.** g_div < 1.2. Then this grid shows no
  late growth to follow, which contradicts the quantile measurement published
  for D7 on this same grid, and the disagreement is the reading; all three
  ratios are reported and no attribution is made.

Exactly one of S, T, U, W, V applies to every possible pair of values.

##### Question 7 — does the atmosphere follow the divergence in space?

Over the steps of the final quarter, let φ be the fraction in which the
atmosphere's floor maximum lies within **|Δr| ≤ 1.0 and |Δθ| ≤ 0.05 rad** of
the corner holding the instantaneous divergence peak, counted over the steps in
which the atmosphere floor increment is non-zero. The thresholds are physical
and are the ones Question 4 of D8 used, so the two runs are comparable. At
dr=0.125 they are 8 cells radially and about 11 in θ.

* **X — co-located.** φ ≥ 0.5.
* **Y — not co-located.** φ ≤ 0.1.
* **Z — intermediate.** 0.1 < φ < 0.5. Recorded as such, no attribution.

**The zero case is declared here and is not an inapplicability.** If no step of
the final quarter has a non-zero atmosphere floor increment, **branch Y is
taken**, because an activity that never fires in the window cannot be
co-located with anything in it. D8's Question 4 declared inapplicability in this
situation and thereby decided nothing; that is the defect E5 records and this
clause is its correction. The count of contributing steps is reported in every
case, and where it is below 20 the branch is recorded with that count beside it
and is not used to overturn a measurement taken on a larger sample.

##### Recorded without a branch

Three quantities are written down and no branch depends on them, so that a
future declaration can be built on measurement rather than on assumption: the
first and last step carrying surface floor activity, to see whether D8's cutoff
at t = 30.45 is a property of the solution or of dr=0.25; the eight-interval
table of floors, momentum and mean divergence peak by region; and the ratio of
repair momentum to writeback momentum per region, which D8 measured at 6.8e-10
and which should hold here.

**Nothing in this rule relaxes a bound, reads a median, narrows a band,
shortens a run or touches a fit window.**

#### Cost

D7 was timed at **4,567.14 s** at ten threads on 91,584 cells and 24,960 steps.
D8 added 70.19 s to D4 for 1.0e9 per-step cell visits; this grid needs 2.29e9,
so expect about 161 s for the sweep, plus the second output line, about 13 MB
of log in all. Expect **4,750 to 5,000 s, 79 to 83 min**. The clean rebuild and
the five-configuration pass add about eight minutes and are already spent.

### D9 — result: the atmosphere grows out of proportion and sits nowhere near the peak

Launched at ten threads on the binary at `8e3a91c` against the declaration at
`755229a`, finished in **4,550.01 s**, which is **below** D7's own 4,567.14 s on
the same grid and below the 4,750 to 5,000 s declared. The declaration
extrapolated the per-step sweep linearly from D8 and overestimated it by about
200 s; the sweep costs nothing measurable against run-to-run variation. Exit
code 1, `verdict=fail`, which is D5's failure inherited and declared.

#### The identity control passed, in the strictest form yet

| item the rule names | count | result |
|---|---|---|
| `div_cell_relative` | 25 | identical, character for character |
| `dt_cfl` and `steps` line | 1 | identical: `dt_cfl=0.0120219 steps=24960 dt_mean=0.0120192` |
| `worst_log_residual` | 3 | identical: 0.0783128, 0.112548, 0.251687 |
| `fit` lines | 48 | identical |

Extended to the whole log: strip the 24,960 `@limiter_step` lines, the 24,960
`@limiter_pos` lines, the 3 `@limiter_bands` lines and the wall-clock line, and
**276 lines remain on each side, identical line for line, with no permutation
whatever**. The declaration said none would be allowed, because D7 ran after
`c144861`, and none was needed. The 24 `@div_peak` and 24 `@div_quantiles` lines
are inside those 276 and are identical too, since D7 carries them as well.

There are 24,960 lines of each new per-step type against `steps=24960`: one each
per step, no more.

#### The core cross-check passed

The audit asserts `core cells=17682 floors=0 repairs=0`. The per-step counter,
which reaches that conclusion by an independent route, agrees at **every one of
the 24,960 steps**: the core floor maximum reads `core_f=0` and
`core_r=core_th=-1` on all of them, the core floor and repair increments are
zero on all of them, and the core writeback momentum over the whole run is
exactly 0. This counter-test did not exist before `8e3a91c`.

#### The guards, before any reading

| guard | bound | D9 | verdict |
|---|---|---|---|
| per-cell ∇·B, relative | < 1.0e-11 | 7.76891e-12 | pass, 77.7 % of the bound |
| mass residual | < 1e-10 | 1.49254e-14 | pass |
| energy residual | < 1e-10 | 9.68821e-17 | pass |
| core floors, repairs | 0 | 0, 0 | pass, and cross-checked above |
| ceilings ρ, W, σ | 0 | 0, 0, 0 | pass |
| `missing`, each of three bands | 0 | 0, 0, 0 | pass |

No veto fired, so both readings are taken. The outer band's residual stands at
0.251687 against 0.25: declared in advance with its exact value, and without
effect on the readings. **D9's medians are D5's, void by the guard declared for
D5 and unread; no reading of criterion A is taken here.**

#### Question 6 — time: branch **T**

Third quarter 6,240 steps, final quarter 6,241. All three quantities fall in the
**both positive** case, so no zero clause applies.

| quantity | third quarter | final quarter | ratio |
|---|---|---|---|
| mean instantaneous ∇·B peak | 3.75089e-12 | 5.6702e-12 | g_div = **1.5117** |
| atmosphere momentum per step | 2.66475e-08 | 1.53419e-07 | g_atmp = **5.7573** |
| atmosphere floors per step | 189.763 | 236.480 | g_atmf = 1.2462 |

g_div ≥ 1.2 and g_atmp ≥ 1.2, so the atmosphere grows and branches U, W and V
are out. The proportion test fails: g_atmp/g_div = **3.8085**, against a window
of [0.6667, 1.5000]. **Branch T is taken: it grows, out of proportion.** T makes
no attribution.

**The two possible selectors disagree, and the declaration's choice decided the
branch.** g_atmf/g_div = 0.824 lies inside the factor-1.5 window, so had the
**floor count** been the selector, branch **S** would have been taken and this
section would read that the atmosphere tracks the divergence. The rule named the
momentum as selector before the run, with a measured reason — the repair moves
6.8e-10 of what the writeback moves, so the floors move all of it and momentum
is the only route to the field — and that choice stands. Switching selectors now
to reach the more satisfying branch would be the failure the discipline exists
to prevent.

The arithmetic behind the disagreement is worth recording, since it is a
measurement and not an interpretation: **the momentum rewritten per floor event
rises ×4.62**, from 1.40425e-10 in the third quarter to 6.48762e-10 in the
final. The atmosphere fires only a quarter more often; each firing moves four
and a half times more momentum.

#### Question 7 — space: branch **Y**

Over the final quarter, **6,241 of 6,241 steps** carry a non-zero atmosphere
floor increment, so the zero clause is not reached and the sample is as large as
it can be.

| | value |
|---|---|
| steps within |Δr| ≤ 1.0 and |Δθ| ≤ 0.05 rad | **0 of 6,241** |
| φ | **0.0000** |
| median separation | |Δr| = 12.69, |Δθ| = 1.147 rad |

φ ≤ 0.1, so **branch Y is taken: not co-located.** It is not a marginal Y. The
two features sit at opposite ends of the domain:

| | radius, final quarter | colatitude, final quarter |
|---|---|---|
| atmosphere floor maximum | median 32.31, quartiles 29.06 to 34.81 | 0.873 at every step |
| divergence peak | median 19.62, range 18.25 to 19.62 | median 2.02 |

θ = 0.873 is the **first cell row of the wedge**, against a lower limit of about
0.8686: the atmosphere's floor maximum sits on the θ boundary, at large radius,
in the northern half. The divergence peak sits at r ≈ 19.6 in the southern half.
Their colatitude separation of 1.147 rad is 82 % of the 1.4 rad wedge. They are
in opposite hemispheres.

#### Recorded without a branch, as declared

**The surface activity window is grid dependent.** D8 at dr=0.25 found surface
floor activity from t = 1.18 to t = 30.45. Here at dr=0.125 it runs from
**t = 2.85 to t = 81.16**, over 4,544 steps, carrying all 137,346 surface floors
and sitting at r from 8.062 to 10.19 against an inner boundary at r = 8. The
cutoff is therefore **not a fixed property of the solution**: it moved by a
factor 2.67 in time when dr was halved. D8's statement that surface activity
does not exist after t = 30.45 was true of D8's grid and is not true of this
one. It remains true that surface activity never enters a reporting band — the
three `@limiter_bands` lines read zero again, 0 of 1,392 cells, 0 of 1,778, 0
of 2,476 — and that it ends long before the quarters Question 6 compares.

| t | surface floors | atmosphere floors | atm per step | surface dS | atmosphere dS | mean ∇·B peak |
|---|---:|---:|---:|---:|---:|---:|
| [0, 37.5) | 124,292 | 0 | 0.0 | 5.765e-06 | 0 | 1.927e-12 |
| [37.5, 75) | 12,988 | 6,640 | 2.1 | 3.217e-07 | 1.263e-07 | 2.887e-12 |
| [75, 112.5) | 66 | 125,236 | 40.1 | 1.813e-09 | 2.016e-06 | 3.248e-12 |
| [112.5, 150) | 0 | 101,388 | 32.5 | 0 | 2.588e-06 | 3.240e-12 |
| [150, 187.5) | 0 | 558,004 | 178.8 | 0 | 3.869e-05 | 3.667e-12 |
| [187.5, 225) | 0 | 626,116 | 200.7 | 0 | 1.276e-04 | 3.834e-12 |
| [225, 262.5) | 0 | 767,666 | 246.0 | 0 | 4.994e-04 | 4.290e-12 |
| [262.5, 300] | 0 | 708,204 | 226.9 | 0 | 4.581e-04 | 7.050e-12 |

The two regions hand over: the surface is active while the atmosphere is silent,
the atmosphere takes over around t = 75, and nothing in the core ever fires.

**The repair moves no momentum, on a second grid.** Writeback against repair:
atmosphere 1.1285e-03 against 7.41648e-13, ratio **6.57e-10**; surface
6.0881e-06 against 5.23476e-16, ratio **8.6e-11**; core 0 against 0. D8 measured
6.8e-10 in the atmosphere and the declaration said it should hold here. It does.

#### What D9 settles and what it does not

It settles four things. The additions at `8e3a91c` are output only on a full
production run, by the strictest identity control run so far. The audit's core
counter is confirmed step by step by an independent route. The energy repair
moves no momentum on either grid tested. And **atmospheric limiter activity is
not co-located with the divergence peak**: not weakly, but 0 of 6,241 steps,
with the two features in opposite hemispheres at opposite radii.

It settles that the atmosphere's momentum injection grows, strongly, and
**out of proportion** to the divergence: ×5.76 against ×1.51 over the same
window, driven mainly by a ×4.62 rise in momentum per floor event rather than by
more events. Branch T attaches no attribution to that, and none is made here.

It settles nothing about criterion A. D9's medians are D5's, void and unread.

**The divergence growth remains unexplained, for the third time.** E4 withdrew
extreme-value inflation; D8 refuted the surface region as a candidate on its own
grid; D9 refutes spatial co-location with the atmosphere, which was the only
remaining region with activity. What survives of a limiter route is narrow and
must be stated precisely: branch Y refutes **co-location**, not every possible
mechanism — a non-local one, in which momentum injected at the wedge boundary at
r ≈ 32 propagates to a divergence peak at r ≈ 19.6 in the other hemisphere, is
not tested by either question and is not claimed here. Testing it needs a
declaration that measures transport, not coincidence, and that declaration must
be written before anything else is run.

### D10 — declared before being launched: is the divergence growth accumulated round-off?

Every step of D1 to D9 has treated the per-cell normalised ∇·B as a guard and
never asked what produces it. Constrained transport holds ∇·B at zero
identically in exact arithmetic, so whatever the guard measures is a floating
point residue. The question this declaration opens is whether that residue is
**accumulated round-off**, which is unavoidable and whose magnitude is set by
the machine epsilon and the number of steps, or a **systematic discretisation
defect**, which would be a real fault. The two have opposite consequences for
the guard, so the question has to be settled before the guard's margin can be
interpreted at all.

#### What the committed logs already say, with no new run

The published runs supply two grids. D4 and D8 are the same run, `nr=144`,
`dr=0.25`, 21,816 steps; D5, D7 and D9 are the same run, `nr=288`, `dr=0.125`,
24,960 steps. D6 is void by its own rule and nothing of it is read here. Fitting
`div ~ N^p` to the 24 `@div_quantiles` samples against the step number N gives:

| | q50 | q90 | q99 | q999 | max |
|---|---|---|---|---|---|
| grid A, p | +0.455 | +0.442 | +0.203 | +0.332 | +0.443 |
| grid A, R² | 0.993 | 0.946 | 0.781 | 0.787 | 0.863 |
| grid B, p | +0.377 | +0.288 | +0.136 | +0.289 | +0.366 |
| grid B, R² | 0.995 | 0.841 | 0.606 | 0.845 | 0.736 |

The median is the only quantile the fit describes well, at R² ≥ 0.993 on both
grids, and it gives an exponent near one half. Taking instead the 23 local
log-log slopes between consecutive samples, which assumes no global power law at
all, the median's slope averages **0.441 ± 0.039** on grid A and
**0.406 ± 0.043** on grid B, scattering over the whole run with no trend: within
1.5 and 2.2 standard errors of the 0.5 a random walk of independent per-step
round-off would give. A coherent accumulation would give 1.0 and is excluded by
these numbers.

An earlier fit of the **per-step instantaneous maximum** over the second half of
each run returned p = 0.95 and p = 1.14, which would have looked like coherent
accumulation. That fit is not used: the instantaneous maximum is an extreme of
about 40,000 to 76,000 corners and jumps by factors between neighbouring steps,
and the quantile samples above show the body of the distribution keeping a
constant slope of about 0.42 through the same window. The late steepening is in
the extreme, not in the process.

The two grids agree far more closely than their difference in mesh would
suggest. At the same physical time t = 300, with the admitted corner count
rising by a factor 1.938:

| | q50 | q90 | q99 | q999 | max | corners |
|---|---|---|---|---|---|---|
| grid A | 5.3639e-15 | 2.2988e-14 | 2.0266e-13 | 3.2849e-12 | 8.5323e-12 | 39,445 |
| grid B | 5.2402e-15 | 2.2084e-14 | 2.1016e-13 | 3.5797e-12 | 7.7689e-12 | 76,444 |
| B/A | 0.977 | 0.961 | 1.037 | 1.090 | 0.911 | 1.938 |

Halving `dr` leaves the whole distribution of the normalised per-corner
divergence within 9 % of itself, and lowers the maximum by 9 % while doubling
the number of draws. This is what a quantity set by round-off per step and
normalised by the local field would do, and it is not what a mesh-driven
truncation defect would do, since that scales with a power of `dr`.

The magnitudes are of the right order. With ε = 2.2204e-16:

| | ε√N | measured q50 | ratio | εN | measured max | ratio |
|---|---|---|---|---|---|---|
| grid A | 3.28e-14 | 5.364e-15 | 0.164 | 4.844e-12 | 8.532e-12 | 1.761 |
| grid B | 3.51e-14 | 5.240e-15 | 0.149 | 5.542e-12 | 7.769e-12 | 1.402 |

The median sits about a sixth of ε√N, the maximum about 1.4 to 1.8 times εN.
Both are the order round-off predicts, and the second is the number that matters
for the guard: **the guard is comparing a quantity of order εN against a fixed
bound of 1.0e-11, and εN reaches 1.0e-11 at about N = 45,000 steps.**

#### What those logs cannot settle, and why a new run is needed

Three things block a conclusion. First, the two grids differ by only 14 % in
step count, because E1 recorded that halving `dr` did not halve `dt`: N = 21,816
against 24,960. Separating a dependence on N from a dependence on `dr` across
two points that close is not possible. Second, agreement in magnitude is
necessary for round-off but not sufficient: a systematic defect whose size
happens to track the field normalisation would look the same. Third, and
decisively, nothing above distinguishes a *realisation* of a random process from
a *deterministic* function of the solution. That is the discriminating property,
and a short run can test it directly.

#### The test, which changes no line of code

Round-off is seeded by the last bits of the data. A perturbation applied at the
level of those bits re-randomises the whole subsequent round-off pattern while
leaving the physical problem identical to fifteen digits. The torus is in the
**linear** MRI regime over the window tested, so such a perturbation is
amplified only by the mode's own gain and stays far below any physical scale: it
cannot decorrelate the solution. Therefore:

- if the divergence field is accumulated round-off, the two runs are two
  independent realisations of the same process — the distribution of the
  residue is reproduced, the particular corner that holds the maximum is not;
- if it is a systematic defect, the defect is a function of a solution that has
  not changed, so both the location and the value of the peak are reproduced to
  many digits.

The perturbation is applied **through an existing option, with no code change at
all**: the MRI seed amplitude is moved from `3e-06` to `3.000000000000003e-06`.
Those are two distinct doubles 7 ULPs apart, a relative separation of 9.88e-16.
The seeded radial velocity and radial field have zero background in this setup,
so the change survives into the state rather than being lost when added to a
larger number; that this happened is checked by a premise guard below rather
than assumed. No bound is touched, no tolerance is widened, nothing is removed
from the physics, and the binary is the one already built at `8e3a91c`.

The configuration is the smallest that keeps the production regime. The measured
rings always span r ∈ [13, 21], and the seeded state must be the exact channel
eigenvector there, so the field envelope has to be at full strength across that
whole span; with the option constraint `rOut > rIn + 10` this forces
r ∈ [11, 23] with `bandlo 13 bandhi 21`. The mesh keeps `dr = 0.25`, equal to
grid A's, and `dtheta = 0.00440252`, equal to **both** production grids':

```
OMP_NUM_THREADS=10 grmhd_s7_mri_torus --rin 11 --rout 23 --nr 48 --nt 318 \
    --time 50 --bandlo 13 --bandhi 21 --verbose --seed <S>
```

run twice, with `<S>` = `3e-06` for run P0 and `3.000000000000003e-06` for run
P1, and nothing else different.

**Declared scope limit.** t = 50 reaches a gain of about e^0.9, so D10 probes the
early linear phase only. It can say what the residue *is* in that phase; it
cannot speak to the late-time steepening of the extreme that grid A and grid B
show after t ≈ 250, and no claim about that will be made from it.

#### The reading rule, fixed here so no freedom is left afterwards

Quantities, all read from the two logs and from nothing else. `peak(k)` is the
corner `i=,j=` on the `@div_peak` line of sample k, `max(k)` and `q50(k)` the
corresponding fields of `@div_quantiles`, and `m` the final `div_cell_relative`
of the audit.

- **κ** = the fraction of the 24 samples at which `peak(k)` is the same corner
  in P0 and in P1.
- **δ** = |m(P1) − m(P0)| / m(P0).
- **ρ** = |q50(24,P1) − q50(24,P0)| / q50(24,P0).
- **p_s** = the mean of the 23 local log-log slopes of q50 against N in P0,
  computed exactly as the two production grids were above.

**Premise guards, tested before any branch and able to void the run.**

1. If the two logs are identical once the wall-clock line is removed, the
  perturbation was lost in rounding and never reached the state. Branch **V1**:
  void, and the test must be redesigned with a perturbation that survives.
2. If `max_gain` on any of the three bands differs between P0 and P1 by more
  than 1e-6 relative, the solution itself decorrelated and the premise of the
  test fails. Branch **V2**: void.
3. If `max(24,P0)` or `q50(24,P0)` is zero, no ratio can be formed. Branch
  **Z**: the configuration carries no divergence at all, which is recorded as a
  finding in its own right and not as an inapplicability. No ratio is formed in
  this case, and the branches below are not reached.

**Branches, exclusive, every one named and none reached by default.**

- **R** — κ ≤ 0.25 and ρ ≤ 0.05 and δ ≥ 0.05. The body of the distribution is
  reproduced while the identity and the value of the peak are not. Reading: the
  residue is a realisation of a process seeded at round-off, consistent with
  accumulated round-off and inconsistent with a defect pinned to the solution.
- **D** — κ ≥ 0.75 and δ ≤ 1e-6. Both the location and the value of the peak
  survive a perturbation of the last bits. Reading: the residue is a
  deterministic function of the discretisation, which is the signature of a
  systematic defect, and criterion A's divergence guard is measuring that
  defect.
- **M** — κ ≥ 0.75 and δ > 1e-6. The corner is pinned but its value is not.
  Reading: the location is set by the scheme while the magnitude is round-off;
  both ingredients are present and neither hypothesis holds alone.
- **W** — κ ≤ 0.25 and ρ > 0.05. The distribution itself moved by more than 5 %
  under a perturbation of 1e-15. Reading: neither hypothesis predicts this, and
  the quantity is not reproducible at the level the guard assumes.
- **X** — anything else, in particular 0.25 < κ < 0.75. Reading: inconclusive,
  recorded as such, no attribution and no second test invented afterwards.

**Cross-check on representativeness, with its own declared window.** If
p_s ∈ [0.30, 0.70], the small configuration accumulates as the two production
grids do and the branch taken above transfers to them. If p_s falls outside that
window, the small configuration is in a different regime, the branch is recorded
for the small configuration only, and the transfer is not claimed. This
cross-check cannot change which branch is taken; it can only limit where the
branch applies.

**What no branch may be used for.** Whatever D10 returns, the per-cell bound of
1.0e-11 is not relaxed, no tolerance is widened, and no term is removed from the
physics. Branch R would mean the guard is measuring an unavoidable residue whose
size is predictable, which changes how its margin is *read* and what has to be
reported alongside it; it would not make the bound negotiable.

#### Cost

A probe at t = 5 on this exact configuration, without `--verbose`, took 9.03 s
for 288 steps. Scaling to t = 50 gives about 90 s, and the per-step verbose
output cost nothing measurable in D9, so 90 to 130 s per run is declared, 180 to
260 s for the pair, inside the five-minute budget. The D9 declaration
overestimated its own cost by about 200 s by extrapolating linearly from a
smaller grid, so this estimate is given as a range and is not a threshold on
anything.

### D10 — result: the body of the field is round-off, the maximum the guard reads is not

Both runs completed at ten threads on the binary at `8e3a91c` against the
declaration at `5db13a7`, in **83.98 s** and **89.51 s**, 173.5 s for the pair,
just under the 180 to 260 s declared. `verdict=pass` on both. Identical
`dt_cfl=0.0175347 steps=2856 dt_mean=0.017507`, 5,877 lines each.

#### The premise guards

**Guard 1 passed: the perturbation reached the state.** With the wall-clock line
removed, **5,683 of 5,876 lines differ** — 2,817 `@limiter_step`, 2,817
`@limiter_pos`, all 24 `@div_quantiles`, 23 of 24 `@invariant`, the seed echo and
the audit line. Branch V1 is not reached.

**Guard 2 did not fire, but it could not have.** `max_gain` reads
**2.18871 / 1.8269 / 1.58762** on inner, middle and outer in *both* runs,
identical on every printed digit. The guard as declared tests a relative
difference against 1e-6, and the output carries six significant digits, so the
threshold is finer than the instrument: agreement to all printed digits bounds
the difference only at about 5e-6. This is a defect of the rule and is recorded
as erratum E6. The premise it was meant to establish is established anyway, and
far more tightly, by three facts the rule did not anticipate:

- the floor and repair counts are **integers and identical**: core 0 and 0,
  surface 1,462 and 214, atmosphere 194 and 0, in both runs. Threshold
  crossings that discrete cannot agree exactly across a decorrelated solution;
- `added_E/M0 = 5.58439e-11` and `boundary_E/M0 = 0.000220283` agree on every
  printed digit, while `mass_residual` (-9.03717e-15 against -9.73727e-15) and
  `energy_residual` do not, which is the expected signature: the solution
  integrals agree, the round-off residues do not;
- the run's own `max_gain = 2.18871` **bounds** the amplification of the seed
  perturbation. A relative 9.88e-16 applied to the mode can reach at most
  2.2e-15 relative over this window. The premise is not assumed, it is bounded
  by a measurement.

**Guard 3 not reached:** `max(24,P0) = 2.09072e-12` and
`q50(24,P0) = 2.18526e-15`, both non-zero, so branch Z does not apply and the
ratios are formed as written.

#### The quantities of the rule

| | value | |
|---|---|---|
| **κ** | **24 / 24 = 1.0000** | the peak corner is the same in P0 and P1 at every sample |
| **δ** | **1.2914e-04** | m(P0) = 2.09072e-12, m(P1) = 2.09099e-12 |
| **ρ** | **7.7382e-03** | q50 = 2.18526e-15 against 2.16835e-15 |
| **p_s** | **0.40596 ± 0.04065** | inside the declared window [0.30, 0.70] |

κ ≥ 0.75 and δ > 1e-6. **Branch M is taken: the corner is pinned and its value
is not.** Branch R is excluded by κ, branch D by δ, branch W by κ, and X is not
reached. M's declared reading is that the location is set by the scheme while
the magnitude carries round-off, that both ingredients are present, and that
neither hypothesis holds alone.

#### What κ = 1 actually means, which is stronger than the rule asked

The declaration aimed κ at the `@div_peak` line. That line reports the corner of
the **running maximum**, which by construction changes rarely, so κ = 1 would
have been nearly automatic and the test as written was weaker than intended.
This too is recorded as E6. The instrument added at `8e3a91c` happens to carry
the **instantaneous** peak position per step, which lets the stronger version be
measured, and it gives the same answer in a far more demanding form:

- the instantaneous peak sits at the **same (r, θ) at all 2,856 steps of both
  runs**, 2,856 / 2,856;
- over the whole run there is **exactly one** peak corner in each run:
  `i=30 j=261`, r = 18.5, θ = 2.01985, z = -8.30824, ρ = 0.104821,
  `region=surface envelope=1 ramp=no`;
- `set_t` tracks `t` at every sample, so the running maximum is reset
  continuously: the corner is not a record set once and kept, it is growing;
- `div_now` does not decrease at **2,736 of 2,855** steps in P0 and 2,738 in P1,
  95.8 % monotone;
- the two runs' instantaneous peak values differ by a median 4.247e-04, q90
  6.612e-04, worst 9.107e-04.

The same question put to D9, which has 24,960 steps on a grid with half the
radial spacing, gives the same picture: **four distinct peak corners in 24,960
steps**, r = 18.25 for 69.3 % of them, r = 19.625 for 26.9 %, r = 17.625 for
1.6 %, r = 29 for 2.2 %, and `div_now` monotone at 83.7 %.

And the colatitude is the same cell. Both grids use `nt=318` over a wedge of
1.4 rad, so their θ corners coincide; D10's single corner and D9's late-time
corner are **both j = 261, θ = 2.01985**, while their radial indices differ
(i = 30 at dr = 0.25, i = 93 at dr = 0.125). The feature is pinned to one
colatitude, 25.7° below the equator, at full envelope strength, in the surface
layer, and not in a ramp — so it is neither a domain-boundary artefact nor an
envelope artefact.

#### The body of the distribution is round-off, and that part is settled

The cross-check passed and the exponent is now measured on three independent
configurations, the small one twice:

| configuration | mean local slope of q50 against N |
|---|---|
| D10 P0, nr=48, 2,856 steps | 0.40596 ± 0.04065 |
| D10 P1, nr=48, 2,856 steps | 0.40052 ± 0.03241 |
| grid B, nr=288, 24,960 steps | 0.40605 ± 0.04288 |
| grid A, nr=144, 21,816 steps | 0.44062 ± 0.03917 |

All four lie in [0.40, 0.45], and all four are within two standard errors of the
0.5 an independent per-step random walk gives and more than twelve from the 1.0
coherent accumulation gives. Together with the cross-grid result in the
declaration — the whole distribution within 9 % of itself when `dr` is halved
and the corner count doubles — and with ρ = 7.7e-03, which says a perturbation
of the last bits moves the median by about one per cent, the conclusion for the
body of the field is firm: **it is accumulated round-off, at ε√N to within a
factor six, and nothing else.**

#### What D10 settles about the guard, which is the uncomfortable part

The guard reads `div_cell_relative`, the running maximum. D10 shows that this is
**not** the quantity just described. The two differ by three orders of
magnitude — q50 = 2.19e-15 against max = 2.09e-12 — and they behave differently
under the same test: the median moves by 7.7e-03 under a last-bit perturbation,
the maximum by 1.3e-04, sixty times less, and the maximum's position does not
move at all.

So the hypothesis under test splits in two, and the honest answer is split:

- for the **body** of the per-corner divergence, simple round-off accumulation
  is **confirmed**;
- for the **maximum**, which is the only part the guard reads, it is
  **refuted**. The maximum is one localised corner, growing monotonically,
  reproducible to four digits under a perturbation that re-randomises every
  round-off decision in the run.

Three consequences follow, and none of them is a relaxation.

**The margin cannot be read as noise.** Grid B's 7.76891e-12 is 77.7 % of the
bound, and it is not a draw from a distribution that might come out lower next
time. It is a monotone, nearly deterministic quantity. The guard scalar E3
records for `nr=576` is 1.35942e-11, already past the bound. A monotone
deterministic quantity that has crossed once on a finer grid will cross again,
and no finer grid can be expected to come back under it.

**The bound stays where it is.** The declaration fixed in advance that no branch
could be used to relax 1.0e-11, widen a tolerance or remove a term, and branch M
is not grounds to. What changes is an obligation of reporting, not of
tolerance: the guard's value must from now on be quoted together with the
position of the corner holding it and with the median beside it, because
"7.8e-12 of accumulated round-off" and "7.8e-12 at one fixed growing corner at
θ = 2.02" are different facts and only the second is true.

**The next test is cheap and well aimed.** The feature is identified, present
from the first steps, and on a grid that runs in 84 s. Whatever it is can be
settled by a declaration aimed at that corner, with no long run at all. That
declaration has not been written and nothing about the cause is claimed here.

#### What D10 says about the outer band, and what it does not

The outer band r = [19,21] is the measurement's actual blocker:
`worst_log_residual = 0.251687` against 0.25 on grid B. D10 cannot address it
directly — its own outer band reaches `max_gain = 1.58762`, below the e^0.6
threshold, so no ring there is fitted.

What the position data do show is a co-location in radius, recorded as a fact
and not as an explanation. The D9 peak **migrates outward with time**: r = 18.25
for most of the run, then r = 19.625 for 26.9 % of steps and for the whole final
quarter — **inside the failing band**. This is the first monitored defect found
inside that band; D8 refuted the surface limiter as a co-located source and D9
refuted the atmosphere.

It is not evidence of a cause. The two scales are incommensurate, 2e-12 of
normalised divergence against a 25 % deviation of a fitted growth rate, and
D10's rule licenses no such claim. What it does identify is a test that needs no
run at all: the outer band's failure is a *fit* residual on ring-by-ring growth
rates, and whether that residual tracks the per-ring divergence can be asked of
the logs already on disk, across the rings of all three bands. That is the next
thing to declare.

#### Limits of D10, as declared in advance

The window reaches a gain of about e^0.78 on the inner band, so this is the
early linear phase. The late-time steepening of the extreme that grids A and B
show after t ≈ 250 is outside D10's reach and nothing here speaks to it. Branch
M attaches no cause to the pinned corner, and none is attached.

### D11 — declared before being launched: what the pinned corner is, and whether it reaches the outer band

D10 localised the divergence guard's quantity to one corner that is fixed,
monotone and nearly deterministic. This declaration names the candidate causes,
fixes what each one predicts, and commits the tests before they are run. It also
declares, with its own rule, a correlation that needs no run at all.

#### What the existing logs already pin down, before any hypothesis

Two facts come from logs already committed and are not themselves at issue here.

**The peak is always inside the latitude taper's window.** The field's latitude
confinement is `latitudeTaper(r,θ) = smoothstep(torus.density(r,θ), 0.03, 0.12)`,
and `@div_peak` prints the analytic density at the peak corner. Across the four
runs that carry the line — D7, D8, D9 and both D10 runs — **120 of 120 samples**
have that density inside [0.03, 0.12], spanning only 0.0794 to 0.1048, the upper
part of the window. Every one reads `region=surface envelope=1 ramp=no`, so the
radial envelope is at full strength and the corner is not in a radial ramp. D8
places one sample at θ = 1.14375, north of the equator, against θ = 2.01985 and
2.04627 for the others: the feature is not confined to one hemisphere, which is
the taper's symmetry and not the mesh's.

**The peak is built in, not evolved.** In D10 the instantaneous peak reads
1.09649e-12 at step 1, against 2.09072e-12 at step 2,856. The initial state
already carries about 5,000 ε at that corner, and the whole evolution multiplies
it by 1.9. Whatever the evolution does to it, it did not create it.

#### The candidate causes, ranked, with what each predicts

**H1 — the latitude taper of the vector potential.** `potential()` returns
`lat * value`, so both stored components pick up terms in the taper's gradient:
`B^r ∝ ∂_θ(lat·V)` and `B^θ ∝ -∂_r(lat·V)`. Those terms must cancel in the
divergence, since mixed partials commute, and the cancellation is of quantities
far larger than the result. On this account the corner's position is set by the
**density contour**, not by a colatitude: θ ≈ 2.02 at r ≈ 18.5 to 19.6 is simply
where ρ ≈ 0.08 to 0.105 crosses the measured radii, and the peak sits above the
window's midpoint of 0.075 because the cancelling terms scale with both the
taper's slope and the field strength, whose product peaks there. Ranked first:
it is the only candidate consistent with all 120 samples, with both hemispheres,
and with the defect being present at step 1.

**H2 — the two-face averaging in `at()` widens the stencil.** The initial field
is stored at cell centres as the mean of the curl over the two faces, so the
divergence stencil differences values of the potential two cells apart rather
than one. This is not a rival of H1 but the mechanism by which H1 would act:
it says the cancellation is over a wider stencil, so it is worse where the
potential varies fastest, which is the taper band. Ranked with H1 and not
separable from it by these tests.

**H3 — the C¹ kink of `smoothstep` at the ends of its window.** `t²(3-2t)` has a
jump in its second derivative at ρ = 0.03 and ρ = 0.12. The peak sits at 0.079
to 0.105, interior to the window, so a kink is not where the peak is; but 0.105
is near 0.12 and a kink two or three cells away could still feed it. Ranked
third, and only partly separable.

**H4 — the Hermite potential table in r.** Rejected as the cause of this corner:
the table is radial only, the feature is pinned in density and appears at two
different radial indices on two grids, and every sample reads `ramp=no` with the
envelope at unity.

**H5 — metric or mesh geometry at that colatitude.** Rejected: Kerr has nothing
distinguished 25.7° below the equator, the mesh has no boundary there — j = 261
of 318, with the equator at j = 159 — and the feature also appears 24.6° above
the equator, which no index-based account predicts.

**H6 — the edge EMF and the evolution.** It owns the factor 1.9 of growth and
therefore owns the fact that the quantity **crosses the bound on finer grids**,
but not the 1.09649e-12 present at step 1. Secondary for the corner's existence
and primary for its trend; D11 does not test it.

#### T1 — refinement in θ, which has never been varied

Three grids at `nt` = 212, 318 and 424, the middle one being D10's P0 already
measured. `dθ` is 1.4/`nt`, so this is the first test of the θ mesh: D4 against
D9 varied `nr` at fixed `nt`, and E3 recorded that the guard scalar went 8.5e-12,
7.8e-12, then 1.36e-11 at `nr` = 144, 288, 576, which is not monotone and leaves
θ untested.

```
OMP_NUM_THREADS=10 grmhd_s7_mri_torus --rin 11 --rout 23 --nr 48 --nt <NT> \
    --time 50 --bandlo 13 --bandhi 21 --verbose
```

Read: `div_cell_relative` from the audit, and the peak corner's density and
position from the last `@div_peak`.

Fit `rel ~ dθ^a` on the three points by least squares in log-log. Branches:

- **A1** — a ≥ 0.5 and the fit's R² ≥ 0.9. The peak converges away under θ
  refinement at first order or better. Reading: a mesh-conditioning effect of
  the taper band, which is what H1 with H2 predicts.
- **A2** — |a| < 0.5. The peak is essentially independent of dθ. Reading: not a
  θ-resolution effect; H1 survives only if the taper's width in cells is not
  what matters, and the declaration says so rather than claiming support.
- **A3** — a ≤ -0.5. The peak grows as θ is refined. Reading: refinement makes
  it worse, matching D6's behaviour under radial refinement, and the quantity
  cannot be brought under the bound by refining.
- **A4** — none of the above, in particular R² < 0.9 with a ≥ 0.5.
  Inconclusive; the three points do not support a power law and no exponent is
  quoted.

If any of the three runs throws before its audit, its `div_cell_relative` does
not exist, no fit is made, and branch **A0** is recorded: void for want of a
point. The already-measured P0 counts as its point and is not re-run.

#### T2 — shifting the mesh under the taper

One run at `--wedge 0.71` with `nt` unchanged, which moves every θ corner and
changes `dθ` from 1.4/318 to 1.42/318.

```
OMP_NUM_THREADS=10 grmhd_s7_mri_torus --rin 11 --rout 23 --nr 48 --nt 318 \
    --time 50 --bandlo 13 --bandhi 21 --wedge 0.71 --verbose
```

This separates a cause tied to the density contour from one tied to a cell
index. Read the last `@div_peak`: its `rho`, its `theta`, and the index j
implied by `(theta - (pi/2 - 0.71)) / (1.42/318)`.

- **B1** — ρ inside [0.03, 0.12] and j ≠ 261. The corner follows the density
  contour and not the mesh index. Reading: the location is set by the taper,
  which is H1's central prediction.
- **B2** — j = 261 and ρ outside [0.03, 0.12]. The corner follows the index.
  Reading: H1 is refuted as to the location and an index-based cause must be
  sought, against H5's rejection above.
- **B3** — ρ inside [0.03, 0.12] and j = 261. Both hold at once and the test
  does not separate them; recorded as not separating, with no support claimed
  for either.
- **B4** — ρ outside [0.03, 0.12]. Neither account holds and the result is
  recorded as refuting H1's location claim without supplying a replacement.

If the run throws before its audit, branch **B0**: void.

#### T3 — the outer band against the divergence, on logs already on disk

No run. The outer band is the measurement's blocker, at
`worst_log_residual = 0.251687` on r = [19,21] in D9. Its worst ring is
r = 19.5625 and D9's final-quarter divergence corner is r = 19.625, which is
that cell's own outer face. Whether that is more than a coincidence is asked of
the 48 fitted rings of D9 and of D8's fitted rings, in both cases over all three
bands together.

Quantities, per run. `r_peak` is the peak radius holding the largest number of
steps, and `r_late` the one holding the final quarter, both from `@limiter_pos`
where it exists and from `@div_peak` otherwise; both are reported. For each
fitted ring, `res` is its `log_residual` and `d` is |r_ring − r_peak|.

- **c_d** = Pearson correlation of `res` against `d`.
- **c_r** = Pearson correlation of `res` against `r_ring`, the control.
- **n_adj** = whether the worst-residual ring is within one cell of `r_peak` or
  of `r_late`.

**The control decides whether anything is claimed.** The residual has a strong
monotone radial trend in these runs, so a correlation with distance to a peak
that happens to lie at large radius could be that trend alone. Branches:

- **C1** — c_d ≤ -0.5 and |c_d| > |c_r| + 0.1. The residual rises towards the
  peak by more than the radial trend accounts for. Reading: a co-location worth
  a declared test of its own, still not a cause.
- **C2** — |c_d| ≤ |c_r| + 0.1. The radial trend accounts for the apparent
  co-location. Reading: **no co-location is claimed**, and the adjacency of the
  worst ring to the peak corner is recorded as a single coincidence.
- **C3** — c_d ≥ 0.5 and |c_d| > |c_r| + 0.1. The residual falls towards the
  peak. Reading: the opposite of the conjecture, recorded as such.
- **C4** — anything else. Inconclusive.

Undefined cases, named rather than discovered: if a run has fewer than three
fitted rings, or if `res` is constant so that the correlation is 0/0, branch
**C0** is recorded for that run and no coefficient is quoted. D8's fitted ring
count is not known at the time of writing and may take C0.

#### What no branch may be used for

The per-cell bound stays at 1.0e-11, no tolerance is widened, and no term is
removed from the physics. If T1 takes A1, that identifies a convergent
conditioning error and says the mesh can be chosen to respect the bound; it does
not license changing the bound. If T1 takes A3, the bound is being crossed by
refinement and the construction has to be changed, not the bound. T3 can at most
promote a coincidence to a co-location; it cannot attribute the outer band's
failure to anything, and this declaration makes no such attribution available.

#### Cost

From D10's measured 83.98 s at `nt` = 318, and with the step count scaling as
1/dθ so that cost scales as `nt`², `nt` = 212 is about 37 s and `nt` = 424 about
150 s; T2 is about 83 s. Three runs, about 270 s in all, each well inside five
minutes. T3 costs nothing. The two previous declarations misjudged their own
cost in opposite directions, so these are given as estimates and no threshold
depends on them.

### D11 — result: the corner follows the taper's density contour, and refining θ makes it worse

Three runs on the binary at `8e3a91c` against the declaration at `c4837ee`, at
ten threads: 45.16 s, 159.10 s and 89.09 s, 293.4 s in all, each inside five
minutes and close to the 37, 150 and 83 s declared. All three read
`verdict=pass`. No branch is void: every run reached its audit.

#### T1 — refinement in θ: branch **A3**

| `nt` | dθ | steps | `div_cell_relative` | peak ρ | peak θ | j | step-1 value |
|---|---|---|---|---|---|---|---|
| 212 | 0.00660377 | 2,088 | 1.1846e-12 | 0.0939574 | 1.12174 | 38 | 4.66597e-13 |
| 318 | 0.00440252 | 2,856 | 2.09072e-12 | 0.104821 | 2.01985 | 261 | 1.09649e-12 |
| 424 | 0.00330189 | 3,648 | 2.42434e-12 | 0.0796163 | 2.04297 | 355 | 9.47586e-13 |

The fit gives **a = −1.0573 with R² = 0.9486**. a ≤ −0.5, so **branch A3 is
taken: the peak grows as θ is refined**, close to 1/dθ. This is the branch the
declaration called the alarming one.

**The exponent conflates dθ with the step count, and the declaration failed to
see it.** The CFL step is proportional to dθ, so refining θ raises N in
proportion — 2,088, 2,856, 3,648 — and with three points the two variables are
collinear and cannot be separated. The defect is recorded as erratum E7. The
branch survives it, and the bound is worth stating because it is what makes the
branch safe: if the **entire** rise were the body's N^0.41 accumulation measured
in D10, a factor 1.76 in N would give 1.257, while the observed rise over the
factor-2 refinement is 2.047. Removing the largest N contribution the data
permit leaves 1.628, an effective exponent of **−0.703**, still past the −0.5
that A3 requires. A3 is taken on the rule as written and is not reversed by its
own confound.

The step-1 value, which carries no N at all, is recorded without a branch: it
rises by 2.031 between `nt` = 212 and 424, an exponent of −1.022 over the same
factor-2 refinement, but non-monotonically, falling by 0.86 from `nt` = 318 to
424. The N-free probe therefore agrees with A3 between the extremes and does not
support a clean power law across the middle.

The peak's density stays in the taper window at all three resolutions, 0.0940,
0.1048 and 0.0796, and the hemisphere alternates — north at `nt` = 212, south at
318 and 424 — while j takes 38, 261 and 355. Nothing is pinned but the density.

#### T2 — shifting the mesh under the taper: branch **B1**

At `--wedge 0.71`, dθ becomes 0.00446541 and every θ corner moves. The peak
reads r = 19, θ = 2.0352, **ρ = 0.0849493**, `region=surface envelope=1 ramp=no`,
with `div_cell_relative = 1.9673e-12`. The implied index is **j = 263.000**,
exactly three cells from the baseline's 261, and the colatitude has moved by
0.0153 rad while the density stayed inside [0.03, 0.12].

ρ is in the window and j ≠ 261, so **branch B1 is taken: the corner follows the
density contour and not the mesh index.** This is H1's central prediction and it
is confirmed by measurement rather than by argument. It also refutes H5 by
measurement: no account in which a cell index or a distinguished colatitude sets
the location survives a test in which the mesh moved and the density did not.

Taken with T1, the two tests say different things about the same corner and both
are needed. **Where** it sits is set by the taper's density contour. **How large**
it is gets worse as the θ mesh is refined. Those are consistent: a cancellation
error in a band of fixed physical width is sampled by more cells as dθ falls,
and the error per corner does not fall with it.

#### T3 — the outer band against the divergence: branch **C2**, on both grids

| | D9, `nr`=288 | D8 = D4, `nr`=144 |
|---|---|---|
| fitted rings | 48 | 24 |
| r_peak / r_late | 18.25 / 19.625 | 18.5 / 20 |
| worst ring | r = 19.5625, 0.251687 | r = 20.125, 0.20503 |
| distance from r_late | 0.0625 = **0.50 cells** | 0.125 = **0.50 cells** |
| c_d, residual against distance to peak | −0.4635 | −0.5639 |
| **c_r, residual against radius, control** | **+0.8579** | **+0.9019** |
| branch | **C2** | **C2** |

The control wins on both grids and wins decisively: the residual's correlation
with radius alone, +0.86 and +0.90, is far stronger than its correlation with
distance to the divergence corner, −0.46 and −0.56. **No co-location is
claimed.** The monotone radial trend in the residual — the fitted ratio drifts
from 1.043 at r = 14.2 to 0.847 at r = 20.9 — accounts for the apparent
proximity, and the conjecture that the outer band fails near the divergence peak
is not supported by the rings taken together.

What the rule requires recording, and what it did not anticipate: the
worst-residual ring is **half a cell** from the late-time divergence corner on
**both** grids, 0.0625 against dr = 0.125 and 0.125 against dr = 0.25. Half a
cell is exactly the offset between a cell centre and its own face, so on each
grid independently the worst-residual cell's outer face **is** the divergence
corner. The declaration provided for recording "a single coincidence" and there
are two, each exact. This is not grounds to override C2: the control was
declared in advance precisely so that a striking detail could not be promoted
over the global pattern, and the global pattern says radius. It is grounds to
declare a different test — one that compares a ring's residual with the
divergence at that ring rather than with a distance, which no log currently
carries — and that test has not been written.

#### What D11 settles, and what follows for the bound

**The cause's location is settled.** The divergence guard's quantity sits where
the latitude taper of the vector potential is in transition, on the density
contour ρ ≈ 0.08 to 0.105, in whichever hemisphere and at whatever cell index the
mesh happens to put it. Across D7, D8, D9, both D10 runs and the four
configurations here, that is now 168 of 168 samples inside a window the taper
alone defines, with the mesh moved under it once and the θ resolution changed
twice. H1 stands; H5 is refuted by measurement; H4 was rejected on the record;
H2 is H1's mechanism and is not separated from it by these tests; H3 is neither
supported nor excluded, the peak's density staying interior to the window at
0.0796 to 0.1048 while the nearer kink sits at 0.12.

**The direction of the error is settled and it is the wrong one.** Refining θ
makes it worse, at between dθ^-0.70 and dθ^-1.06. E3 already recorded that
refining r is not monotone, 8.5e-12, 7.8e-12 then 1.36e-11 at `nr` = 144, 288,
576, with the last past the bound. There is therefore **no refinement path to
the bound in either mesh direction**, and the declaration fixed in advance what
that means: the construction has to change, not the bound. The per-cell limit
stays at 1.0e-11.

**What is not settled.** No mechanism is demonstrated. H1 says the taper's
gradient enters both stored components and must cancel in the divergence, and
every positional fact agrees with it, but agreement of position is not a
demonstration of arithmetic. Separating H1 from H2, and testing H3, requires
reading the initial state's divergence against the taper's own derivatives, and
that is a measurement of the construction rather than of a run. D11 also says
nothing about the outer band: C2 withdraws the only candidate it had, and the
blocker stands exactly where D9 left it.

### D12 — declared before being launched: the corner potentials are shared, and what that must do

D11 left H1's location confirmed and its arithmetic undemonstrated. The
arithmetic is now identified, by reading the code and the mesh rather than by
running anything, and this declaration fixes what the repair must achieve before
the repair is written.

#### The mechanism, stated so that the rule can be falsified

The initial field is built in `ModeTorus::at(r,θ)`, which is handed a cell centre
by the solver and reconstructs that cell's four corner coordinates as
`r ± .5·dr`, `θ ± .5·dth`. The divergence stencil is the exact algebraic adjoint
of that construction: expanding the corner divergence over the four surrounding
cells leaves the mixed difference of the potential with coefficients +1 and -1
on each of the same four values, so it cancels identically in exact arithmetic.
It does not cancel in floating point, for two reasons measured on D10's own
grid.

**The spacings disagree.** `ModeTorus::dth` is `2·halfWedge/nt` while the
solver's `dy_` is `(g.tmax − g.tmin)/nt`, and those are different doubles:
0.0044025157232704401414 against 0.0044025157232704410087, a relative gap of
1.970e-16, because `(π/2 + 0.7) − (π/2 − 0.7)` does not round to `2 × 0.7`. The
radial spacings happen to agree exactly, both being 0.25 on this grid.

**The same corner is evaluated twice, differently.** A corner interior in θ is
reached as the upper corner of one cell and the lower corner of the next, by two
different floating-point expressions. On D10's grid **178 of the 319 θ corners
receive two distinct doubles**, and the largest discrepancy of all 319 falls on
**j = 261**, a relative gap of 4.397e-16 — the corner D10 found the divergence
peak on.

The amplification follows from the construction. A face field is a difference of
two corner potentials divided by dθ, so a coordinate inconsistency δθ enters it
with relative weight **δθ/dθ**. With δθ ≈ ε·θ ≈ 4.4e-16 and dθ = 4.4e-3 that is
1.0e-13, and the taper band multiplies it further because |∂_θA| is largest
there. Two predictions of D11 fall out without being fitted to it: the peak must
sit where the taper is in transition, which is branch B1; and the relative
divergence must scale as **1/dθ**, which is the −1.0573 of branch A3.

#### The repair

Three changes, and nothing else.

1. `ModeTorus::dr` and `dth` are taken from `g` itself, as `(g.rmax − g.rmin)/nr`
   and `(g.tmax − g.tmin)/nt`, the solver's own expressions, so the two meshes
   share one corner lattice bit for bit.
2. The potential is evaluated **once per corner** into a shared
   `(nr+1) × (nt+1)` table on that lattice, including the latitude taper exactly
   as it is.
3. `at(r,θ)` recovers the cell indices when it is given one of the solver's cell
   centres — tested by exact equality against the centre the solver builds — and
   assembles the two radial face fields and the two θ face fields as single
   differences of shared table entries, then averages each opposite pair to the
   centre. Given any other point it falls back to the present per-point
   evaluation unchanged, so the ring builder, the divergence scale and the seed
   eigenvector check keep their current behaviour.

**What is not touched:** the torus solution, the vector potential, the latitude
taper and its window, the radial envelope, the seed, the eigenvector algebra,
every bound and every tolerance. The repair changes only which floating-point
value of a corner coordinate is used, and how many times it is computed.

**A consequence to state in advance.** Change 1 moves every cell centre by up to
a relative 2e-16. Numbers from past runs are therefore not bit-reproducible with
the repaired binary, and the identity-control protocol of D8 to D10 does not
apply to this change: it is not output-only and is not claimed to be. The
verification below replaces it.

#### The reading rule, with what is held fixed beside each quantity

E7 requires naming what is held fixed while each quantity varies. Runs use
D10's configuration exactly — `--rin 11 --rout 23 --nr 48 --time 50 --bandlo 13
--bandhi 21 --verbose`, ten threads — with `nt` taking 212, 318 and 424, so that
against D11's three runs **everything is held fixed except the repair itself**.

Quantities, per `nt`: `d1` the first `div_now` of `@limiter_pos`, `dN` the last,
`m` the audit's `div_cell_relative`, and the last `@div_peak`'s ρ, θ and region.
Baselines are D11's and D10's numbers for the same `nt`, which are committed:
`d1` = 4.66597e-13, 1.09649e-12, 9.47586e-13 and `m` = 1.1846e-12, 2.09072e-12,
2.42434e-12 for `nt` = 212, 318, 424. `a` is the exponent of `m` against dθ
fitted over the three, exactly as T1 fitted it.

**Guards, able to void the result.**

- **G1** — `max_gain` on all three bands at `nt` = 318 must agree with D10 P0's
  2.18871, 1.8269 and 1.58762 on every printed digit. A change in a printed
  digit means the repair moved the solution and not only its round-off, and the
  result is void: branch **V**, and the repair is reverted rather than
  reinterpreted. Six printed digits bound the agreement at about 5e-6, which E6
  says to state rather than to pretend; a 1e-13 change in the initial field
  cannot reach 5e-6 in a growth rate, so this guard is loose on purpose and
  catches only a gross error.
- **G2** — CTest must be 20 of 20 after `cmake --build build --clean-first`. Any
  failure voids the result: branch **V**.
- **G3** — if any of the three runs throws before its audit, its quantities do
  not exist and branch **V0** is recorded for want of a point.

**Branches, exclusive, none reached by default.**

- **R1** — `d1`(318) ≤ 1e-14 **and** |a| < 0.5. The built-in divergence is at
  the round-off floor and the 1/dθ scaling is gone. Reading: the mechanism above
  is demonstrated and was the whole of the effect.
- **R2** — `d1`(318) ≤ 1.09649e-13, that is a fall of at least ten, but one of
  R1's two conditions fails. Reading: the mechanism is demonstrated and is most
  of the effect, with a remainder that is named and not explained away.
- **R3** — 1.09649e-13 < `d1`(318) ≤ 1.09649e-12. Reading: the mechanism is real
  but minor, and H1's arithmetic is not demonstrated; the repair is kept only if
  G1 and G2 pass, and the search continues.
- **R4** — `d1`(318) > 1.09649e-12. Reading: the repair made it worse and is
  reverted.
- **R5** — `d1`(318) ≤ 1e-14 and |a| ≥ 0.5 with the fitted exponent now
  **positive**, a ≥ 0.5. Reading: the floor is reached and what remains
  converges under refinement, which is a stronger outcome than R1; recorded
  separately so that R1 is not read as covering it.

Zero and undefined cases, named: if `d1`(318) is exactly 0 the ratio to the
baseline is undefined, and branch **R0** records that the initial divergence
vanishes identically, which is a finding and not an inapplicability; no ratio is
formed. If the fit of `a` has R² < 0.9 no exponent is quoted and the |a|
conditions are read as failed rather than as satisfied.

**Position, recorded without a branch.** The peak's ρ, θ and region are reported
for each `nt`. The declaration makes no prediction about them: once the built-in
error is removed the remaining peak is whatever the evolution produces, and
D10 showed the evolution multiplies rather than creates. No branch turns on
position, so nothing here can be read as confirming H1 a second time.

#### What no branch may be used for

The per-cell bound stays at 1.0e-11. R1, R2 or R5 would mean the guard's margin
is no longer consumed by a construction defect; none of them licenses relaxing
the bound, widening a tolerance, or removing a term. R3 and R4 revert or retain
the repair on the evidence and change nothing else.

#### Cost

D11 measured 45.16, 83.98 and 159.10 s for `nt` = 212, 318 and 424, so about
288 s for the three, each inside five minutes. The clean rebuild and CTest are
additional and are not a run against the rule.

### D12 — result: the initial field is divergence free to round-off, branch **R2**

Three runs against the declaration at `f157626`, on D10's configuration with only
`nt` varying: 41.49 s, 86.47 s and 155.25 s, each inside five minutes and within
a few per cent of D11's own times for the same grids, so the shared corner table
costs nothing measurable.

#### The guards

**G1 passed.** `max_gain` at `nt` = 318 reads **2.18871 / 1.8269 / 1.58762** on
inner, middle and outer — identical to D10 P0 on every printed digit. Six digits
bound the agreement at about 5e-6, which is what E6 requires be said rather than
glossed; the guard was declared loose on purpose and catches only a gross error.

**G2 passed.** `cmake --build build --clean-first` rebuilt all 78 targets and
CTest returned **20 of 20** in 158.15 s. The only warning is the pre-existing
C4456 on the shadowed `w`, unchanged from before the repair.

**G3 not reached:** all three runs completed their audit.

#### The quantities

| `nt` | `d1` before | `d1` after | fall | `m` before | `m` after | fall |
|---|---|---|---|---|---|---|
| 212 | 4.66597e-13 | **6.32624e-16** | ×737.6 | 1.1846e-12 | 1.54005e-14 | ×76.9 |
| 318 | 1.09649e-12 | **7.50346e-16** | ×1461.3 | 2.09072e-12 | 1.87127e-14 | ×111.7 |
| 424 | 9.47586e-13 | **6.28485e-16** | ×1507.7 | 2.42434e-12 | 2.38384e-14 | ×101.7 |

`d1`(318) = 7.50346e-16 ≤ 1e-14, and the exponent of `m` against dθ is
**−0.6205** with R² = 0.9746, so |a| ≥ 0.5 and R1's second condition fails. R5
needs a positive exponent and does not apply; R3, R4 and R0 are excluded by the
value of `d1`. **Branch R2 is taken: the mechanism is demonstrated and is most
of the effect, with a remainder that is named below and not explained away.**

**The built-in divergence is now at the round-off floor, and the 1/dθ scaling of
it is gone.** The three `d1` values are 6.33e-16, 7.50e-16 and 6.28e-16 — about
3 ε each, with no trend whatever: fitted against dθ they give an exponent of
−0.0188 at R² = 0.0042, which is no dependence at all. Before the repair the
same three were 4.67e-13, 1.10e-12 and 9.48e-13. The initial field is
divergence free to machine round-off by construction, which is what the repair
had to achieve.

This also closes H1's arithmetic, which D11 could only leave open. The
declaration predicted, from the mesh and the code alone and before the repair
was written, that the error would enter a face field with relative weight
δθ/dθ. Removing a 4.4e-16 coordinate inconsistency removed a 1.1e-12 divergence
and left 7.5e-16: that is the predicted mechanism, at the predicted size, with
the predicted dθ dependence destroyed along with it.

#### The remainder, named

`m`, the running maximum over the whole run, falls by only 77 to 112 and keeps a
dθ exponent of −0.6205. It now sits at 1.5e-14 to 2.4e-14, which is **400 to 700
times below the 1.0e-11 bound** instead of consuming 12 to 24 % of it. The
remainder is therefore small, but it is still there and still worsens under θ
refinement, and it is a **different object** from what D10 and D11 studied:

| `nt` | peak r | peak θ | ρ | region | envelope | `set_t` |
|---|---|---|---|---|---|---|
| 212 | 15.25 | 1.69627 | 0.7159 | core | 1 | 47.69 |
| 318 | 12 | 0.989664 | 0 | atmosphere | 0.5, inner ramp | 49.23 |
| 424 | 20.5 | 1.49155 | 0.32599 | core | 1 | 43.57 |

Not one of the three is in the taper window, where 168 of 168 samples sat
before. Two are in the **core** at ρ = 0.72 and 0.33, one is in a field-free
atmosphere corner on the inner radial ramp. `set_t` no longer tracks `t`, so the
maximum is set once late and not continuously beaten: the corner is no longer
growing monotonically and no longer pinned. The pinned, monotone, deterministic
feature D10 characterised **no longer exists**. What remains is a wandering
maximum of the evolution's own round-off, and D11's hypotheses say nothing about
it. Any claim about it needs its own declaration.

#### What this changes and what it does not

The per-cell bound stays at 1.0e-11, as the declaration fixed in advance. The
guard's margin is no longer consumed by a construction defect, and the
reporting obligation D10 imposed is now cheap to meet: the guard reads 1.9e-14
with its corner in the core, not 7.8e-12 at a fixed growing corner in the taper.
E3's record that radial refinement is not monotone, and D11's A3 that θ
refinement makes things worse, were both measurements of the defect repaired
here; neither is retracted as a record, and whether either survives on the
repaired code is unmeasured on the production grids.

**Past runs are not reproducible with this binary**, as declared: taking both
spacings from the grid moves every cell centre by up to a relative 2e-16. D1 to
D11 stand as records of the code they ran on, and their command lines no longer
reproduce their numbers bit for bit.

#### What the repair cannot do: the outer band

It cannot touch it, and the reason is quantitative rather than cautious. The
repair alters the initial field by a relative 1e-13 at most. The MRI gain over
these windows is at most about 20, so the solution changes by at most 1e-11
relative. The outer band fails by a **fit residual of 0.251687 against 0.25** —
a 25 % quantity. Twelve orders of magnitude separate the perturbation from the
thing that would have to move. G1 is the direct evidence: all three band gains
are unchanged on every printed digit, and a quantity that does not move at 1e-6
does not move at 0.25.

D11's T3 had already decoupled the two by measurement, taking branch C2 on both
grids with the control at +0.86 and +0.90 against −0.46 and −0.56. The repair
removes the divergence defect; the outer band is untouched and stands exactly
where D9 left it.

### D13 — declared before being launched: is the outer band a solver defect or a reference defect?

D12 closed the divergence question and showed, quantitatively, that it cannot be
the outer band's cause: the repair moves the initial field by a relative 1e-13
and the outer band fails by a 25 % quantity, and D11's T3 had already decoupled
the two by measurement. One failure is left in the whole of criterion A, and it
is the one this declaration addresses.

#### The question, and what the failing quantity actually is

The gate fails in exactly one place: the outer band, r in [19,21], on
`worst_log_residual` = 0.251687 against the 0.25 fixed before any measurement.
Every other band and every other guard passes.

`log_residual` is the largest absolute deviation of ln(amplitude/amplitude(0))
from its least-squares straight line, taken over the samples whose gain lies in
the window [e^0.6, e^3.0], with at least five such samples required. It
therefore measures **departure from a single exponential**, in natural-log
units. It does **not** measure disagreement with the predicted rate: that is
`ratio`, read separately, and the outer band passes it. 0.25 in ln is 28 % in
amplitude.

So the question is: is the outer band's departure from exponential growth a
defect of the **solver** — the mode is under-resolved there and what grows is
not the mode — or a defect of the **reference** — the local Newtonian WKB
prediction, and the diagnostic built on it, are not sharp enough at those radii
to be held to 0.25? The two readings have different and non-interchangeable
remedies, and only one of them is a bug in the code.

#### Why no correlation can answer it, and why this is E7's shape again

Over D9's 48 fitted rings every per-ring diagnostic correlates strongly with
`log_residual`, and all of them correlate with each other, because all of them
are monotone functions of radius:

| diagnostic | corr. with `log_residual` | corr. with `ratio` | r=13.06 → 20.94 |
|---|---|---|---|
| `beta` | +0.873 | −0.934 | 55.3 → 218.6 |
| `r` | +0.858 | −0.921 | — |
| `kH` | +0.855 | −0.917 | 9.90 → 19.22 |
| `cells_per_lambda` | −0.822 | +0.887 | 62.6 → 39.1 |
| `Omega`, `v_A`, `q`, `s_pred/Omega` | 0.75 to 0.82 | 0.81 to 0.89 | — |

Those figures are exploratory, carry no verdict and support no branch here.
They are quoted for one purpose: to show that the largest coefficient in that
table is not evidence of anything. Radius is a single axis and every candidate
rides on it, so choosing the biggest correlation would be exactly the defect
E5, E6 and E7 share — declaring a quantity without checking what else moves
when it moves. The answer has to come from moving one candidate while holding
radius fixed.

#### Why neither candidate is favoured a priori

The code already records the opposition, in the comment above the middle-band
criterion: with a fixed proper wavelength and a uniform theta mesh the cells per
vertical wavelength **decrease** outwards, because dz = r dtheta, while the
reference's own systematics, of order v_phi² and 1/kH, both **improve**
outwards. Across the measured radii `cells_per_lambda` falls by a factor 1.60
and `kH` rises by a factor 1.94. The residual worsens outwards. Each candidate
therefore has to explain the sign separately, and the gradient alone favours
neither.

#### The design: three knobs at fixed radius, with two matched arms

The four runs are the reference and one leg per knob. Every leg keeps the same
domain, the same radial resolution, the same reporting bands, the same end
time, the same sample count and the same seed, so the ring radii are identical
in all four and radius is held fixed by construction.

| leg | `--nt` | `--lambda` | `--kappa` | `cells_per_lambda` | `kH` | `beta` | `s_pred/Omega` | ring half-height |
|---|---|---|---|---|---|---|---|---|
| **R** reference | 318 | 3.6 | 1.0 | 1 | 1 | 1 | 0.7494 | 1.8 |
| **N** mesh | 212 | 3.6 | 1.0 | ×2/3 | ×1 | ×1 | 0.7494 | 1.8 |
| **L** wavelength | 318 | 2.4 | 1.0 | ×2/3 | ×3/2 | ×9/4 | 0.7494 | 1.2 |
| **K** amplitude | 318 | 3.6 | 0.666667 | ×1 | ×1 | ×9/4 | ≈0.6925 | 1.8 |

The factors are exact, not approximate. `cells_per_lambda` = lambda /
(sqrt(sigma) dtheta), so it is proportional to lambda and to 1/dtheta, and
318/212 = 3/2 exactly while 2.4/3.6 = 2/3 exactly: **the N and L legs lower the
cells per vertical wavelength by the same factor at every radius.** `kH` = k H
with H the torus's own density scale height, so kH is proportional to 1/lambda
and is untouched by `--nt` and by `--kappa`. The field normalisation sets
v_A = target Omega radialBand(r) / k, so K = k v_A = target Omega radialBand(r)
is independent of lambda: `s_pred/Omega` is **exactly** the same in R, N and L,
and moves only in the K leg. v_A is proportional to target/k, hence to
target lambda, so beta, which goes as 1/v_A², rises by (3/2)² = 9/4 in the L leg
and by the same 9/4 in the K leg, with `--kappa 0.666667` chosen for exactly
that match.

The design is therefore a matched three-arm decomposition at fixed radius:

- **N − R** is the pure cells-per-wavelength effect, at fixed kH, beta and
  prediction.
- **K − R** is the pure beta effect, at fixed cells per wavelength and fixed kH.
- **L − R** carries the same cells-per-wavelength change as N and the same beta
  change as K, plus whatever lambda alone carries. So
  **H = (L − R) − (N − R) − (K − R)** isolates that remainder by subtraction.

What lambda alone carries is kH **and** the ring's own averaging height, because
the diagnostic sets `halfHeight = lambda/2`: the L leg narrows the proper height
over which v_A is averaged and the projection is taken from 1.8 to 1.2. The L
leg **cannot separate those two**, and this is stated now rather than discovered
later. It does not blur the question asked, because both are properties of the
**reference and its diagnostic**, not of the solver's mesh: the dichotomy
survives, and only the follow-up inside the reference branch needs the
half-height exposed as an option of its own, which would be a separate
declaration.

One further coupling, listed because E7 requires it: `--seed` is an absolute
amplitude, so the seed relative to v_A rises by 3/2 in the L leg **and** by 3/2
in the K leg. Being common to both with the same factor, it cancels from H to
the extent it acts linearly, and it is a candidate reading inside the K branch,
where it is named.

#### What is held fixed, and what moves with each knob

Held fixed in all four legs: `--rin 11 --rout 23 --nr 48 --bandlo 13 --bandhi 21`
and the default `--wedge 0.7`, hence identical ring radii, identical torus,
identical latitude taper and identical radial envelope; `--time 150`,
`--samples 24`, `--seed 3e-6`, `--tolerance 0.5`, `--verbose --measure`; the
same binary, built from the commit this declaration is part of;
`OMP_NUM_THREADS=10`.

The thread count is a wall-clock choice and not a physics choice: the
parallelisation is documented, in the header comment of
`grmhd/FiniteVolumeMHD.cpp`, to give results unchanged bit for bit at any thread
count, every threaded loop writing one distinct index and no loop reducing into
a shared accumulator. That property is relied upon and not re-measured here; it
is held fixed across the four legs regardless, so it cannot confound any
comparison between them.

`--nt` 318 → 212 moves, besides `cells_per_lambda`: dtheta by 3/2, the CFL step
by about 3/2, the step count by about 2/3, the cell count by 2/3, and the number
of probe cells per ring by 2/3. It does **not** move lambda, k, kH, v_A, beta,
`s_pred`, Omega, q, the torus, the taper, the envelope, the ring radii or the
averaging height.

`--lambda` 3.6 → 2.4 moves k by 3/2, `cells_per_lambda` by 2/3, kH by 3/2, v_A
by 2/3, beta by 9/4, the seed relative to v_A by 3/2, the averaging height by
2/3 and the probe cells per ring by about 2/3. It does **not** move dtheta, the
CFL step, the step count, `s_pred/Omega`, K/Omega, Omega, q, the torus, the
taper, the envelope or the ring radii.

`--kappa` 1.0 → 0.666667 moves v_A by 2/3, K/Omega by 2/3, beta by 9/4,
`s_pred/Omega` to about 0.6925 of Omega, hence by about 0.924, and the seed
relative to v_A by 3/2. It does **not** move dtheta, lambda, k, kH,
`cells_per_lambda`, the CFL step, the step count, the averaging height, Omega,
q, the torus, the taper, the envelope or the ring radii. It additionally moves
the prediction off the stationary point of s(K): K/Omega = 1 sits at the maximum
of the growth rate, where the spread of the local prediction over a ring is
second order, so **the witness is predicted to widen in this leg**, and that
prediction is recorded here before the run.

#### The quantities, and the window confound

For band b and leg X, all read from printed output:

- `Rb(X)` = the band's `worst_log_residual`.
- `Gb(X)` = the band's `max_gain`.
- `Wb(X)` = ln `Gb(X)` − 0.6, the ln-length of the fit window, undefined if it
  is not positive.
- **`rho_b(X)` = `Rb(X)` / `Wb(X)`**, the residual as a fraction of the window
  it was measured over.

The normalisation is not cosmetic and is declared now because it decides
readings later. `log_residual` is a maximum deviation accumulated over a window
whose length differs between legs: a leg that lowers the growth rate, or damps
the mode, shortens the window and lowers the raw residual for a reason that has
nothing to do with the shape of the growth. On this grid at t=150 the outer band
is expected to reach about ln G = 1.26 in the reference leg, so the window is
about 0.66 in ln and short compared with the production run's: **the absolute
residual on this grid is not comparable to D9's 0.251687, and no branch below
compares it to 0.25.** Every branch reads differences between legs that share
the budget.

The declared quantities are then

- Delta_X = `rho_outer(X)` − `rho_outer(R)` for X in {N, L, K};
- delta_X = `Router(X)` − `Router(R)`, the same comparison unnormalised;
- **H = Delta_L − Delta_N − Delta_K**, the remainder lambda alone carries.

**The detection floor is f = 0.10, fixed here, before the measurement.** It is
a judgement and is declared as one, not an error bar: `rho` is a ratio of a
maximum over about a dozen samples to a window length, and D10 measured that an
extreme over many samples jumps between neighbouring steps while quantiles keep
a constant slope. f = 0.10 is a tenth of the window and is the smallest change
that could not be produced by the maximum landing on a different sample. Any
|Delta| or |H| below f is reported as **unmoved** and supports no branch.

#### The witness: `spread/Omega`

For each band, the ring carrying the band's worst residual is identified from
the `fit r=` lines, and that ring's own `ring r=` line gives
`spread/Omega=[lo,hi]` and `s_pred/Omega`. The witness is

**`w_b(X)` = (hi − lo) / (2 `s_pred/Omega`)**,

the half-width of the local prediction across that very ring, as a fraction of
the prediction itself. It is the reference's own uncertainty, caused by the
vertical stratification of v_A alone, over the height the diagnostic averages.

`rho` and `w` are directly comparable, and the reason is dimensional. A ring
whose true local rate varies by Delta_s across its vertical extent produces,
over a window of duration T, a ln-amplitude spread of order Delta_s T; the
window's ln-length is W = s T; so Delta_s T / W = Delta_s / s. Both `rho` and
`w` are therefore the same dimensionless thing: a fractional departure per unit
of ln growth.

#### The branches

Evaluated strictly in the order written, first match taken, so they are disjoint
by construction. Zero and undefined are distinguished everywhere, and every case
including the all-quiet one has its own named branch, so none is reached by
default.

**V0 — the experiment is void.** `rho_outer(R)` is undefined, because the
reference leg's outer band has `max_gain` at or below e^0.6 and so has no fit
window, or the outer band has `missing` above 0, or the reference run throws
before its band summary. Nothing is read, because every quantity is referred to
R. The budget is re-declared and the legs are rerun; no branch is available and
none is taken.

**V1 — one leg is void.** For a leg other than R: the run throws before its band
summary, or the seeded state fails the channel eigenvector check, or
`quartic_residual` is not below 1e-14, or a band has `missing` above 0 where the
reference leg had `missing` = 0 — with one exception, the N leg losing its outer
window, which is S1b and not void. A void leg contributes no Delta and the
branches below are read on what remains. If two or more legs are void, V1 is the
result and no further branch is taken.

**S1b — solver defect: the mesh destroys the mode.** `Gouter(N)` is at or below
e^0.6, or the N leg's outer band has `missing` above 0, while the reference leg's
outer band is fully fitted. Delta_N is then **undefined, which is not zero**.
Reading: at about 26 cells per vertical wavelength the outer band no longer
carries a single exponentially growing mode at all. That is the strongest form
of the under-resolution reading and it is a **solver defect**. Remedy named in
advance: cells per vertical wavelength — theta resolution, or a mesh that does
not let the count fall with radius. Not the threshold.

**S3 — reference defect: the prediction is not sharp to the gate's tolerance.**
`rho_outer(R)` is at or below `w_outer(R)`. Read before the knob legs because it
is a statement about the reference run alone: the measured departure from
exponential growth is no larger than the spread the reference itself predicts
across the very ring the residual is read on. Reading: the gate compares a
measurement against a prediction that is not itself sharp at that level, which
is a **reference defect**. If a knob branch below would also have been taken it
is recorded alongside and its remedy still applies: S3 does not excuse a solver
defect, it says only that the gate as written cannot see one at this sharpness.

**S7 — the window confound dominates.** Applied as a precondition to S1, S1c,
S2, S2b, S4 and S6: whichever of them matches, the deciding leg's delta_X and
Delta_X must agree in sign, and in H's case the unnormalised and normalised
subtractions must agree in sign. If they do not, S7 is taken instead of that
branch. Reading: the raw residual and the window-normalised residual disagree,
so what moved is the window's length and not the growth's shape. Nothing is
concluded about the solver or the reference, and the normalisation is
re-declared before any rerun.

**S1 — solver defect: under-resolution.** Delta_N is at or above +f and exceeds
1.5 times the larger of |H| and |Delta_K|. Reading: coarsening the theta mesh at
fixed kH, fixed beta and fixed prediction worsens the departure from exponential
growth, and nothing else these knobs move accounts for it. **Solver defect**,
remedy as S1b. Subject to control C1 below.

**S1c — coarsening improves it.** Delta_N is at or below −f and |Delta_N|
exceeds 1.5 times the larger of |H| and |Delta_K|. Reading: a coarser mesh
removing the departure is not under-resolution; it points at short-wavelength
contamination of the measured projection rather than at a missing mode. Recorded
as a finding needing its own declaration, with the projection's own filtering as
the named follow-up. No threshold moves.

**S2 — reference defect: WKB validity or the averaging height.** H is at or
below −f and |H| exceeds 1.5 times the larger of |Delta_N| and |Delta_K|.
Reading: raising kH by 3/2 and narrowing the averaging height by 2/3, with the
cells per wavelength and beta changes already removed by subtraction, lowers the
departure from exponential growth. The residual is set by the reference's own
validity, or by the proper height over which the diagnostic averages it, and not
by the mesh. **Reference defect.** The L leg cannot separate those two, because
`halfHeight = lambda/2` ties them in the code; both are reference-side
quantities, which is why the question asked still gets its answer, and the
follow-up that separates them needs the half-height exposed as its own option
and a declaration of its own. Never the threshold.

**S2b — the reference moves the wrong way.** H is at or above +f and |H| exceeds
1.5 times the larger of |Delta_N| and |Delta_K|. Reading: the departure worsens
as the reference's validity improves and as the averaging height narrows, which
refutes the WKB-validity account in the direction that account predicts.
Recorded as a finding needing its own declaration; no threshold moves.

**S4 — the field amplitude.** |Delta_K| is at or above f and exceeds 1.5 times
the larger of |Delta_N| and |H|. Reading: the residual is set by the field
strength relative to pressure, or by the seed relative to v_A, which rises by
3/2 in this leg; neither is a mesh property nor a WKB-validity property. The two
are not separated by this design and both are named. Whether the witness
`w_outer` widened with it, as this declaration predicts it should, is reported
on the same line, and if `rho` tracks `w` across this leg that is recorded as
support for S3's reading. A finding needing its own declaration, and explicitly
**not** a licence to touch the threshold.

**S6 — comparable terms, inconclusive.** At least one of |Delta_N|, |Delta_K|,
|H| is at or above f, and the largest is within a factor 1.5 of the second
largest. Reading: a four-run design cannot rank effects of comparable size. The
measured sizes are recorded, and the next design adds the opposite arms — `--nt`
up, `--lambda` up, `--kappa` up — rather than reinterpreting these four.

**S5 — nothing these knobs carry.** All of |Delta_N|, |Delta_L|, |Delta_K| and
|H| are below f, and S3 did not match. Reading: at fixed radius the outer band's
residual is not a function of cells per vertical wavelength, of kH, of the
averaging height or of beta. The cause is then something only radius carries
that no knob here moves: position in the torus, the field envelope's geometry,
or the distance to the outer radial boundary. The follow-up is named in advance
— move the domain and the envelope together, `--rin --rout --bandlo --bandhi`,
so that the same radii sit at a different distance from the boundary — and no
threshold moves.

#### The control that must fail

**C1.** The inner band sits at about 62.6 cells per vertical wavelength against
the outer band's 39.1, so it is the best-resolved of the three. If S1 or S1b is
taken while |Delta_inner| is at or above |Delta_outer|, the under-resolution
reading is **contradicted by its own control**: a mesh effect cannot be at least
as large where the mesh is least stretched. The branch is then recorded as
contradicted and no solver defect is claimed. The inner and middle bands are
otherwise reported as internal controls and bear no branch of their own.

The test's standing counter-test is unchanged and continues to apply: a band
with no unstable ring must show `max_gain` below 1.5, and a wavenumber above the
MRI cut-off must not grow.

#### The guards, as vetoes

They void a leg or the experiment; they never supply a reading.

**G1.** Every leg must reach its three band summary lines and its `audit()`. A
leg that throws first is void by V1, the reference leg by V0.

**G2.** `audit()` must pass in all four legs: the per-cell normalised divergence
below 1.0e-11, the mass and energy residuals below 1e-10, and zero floors,
repairs and ceilings in the core. It throws otherwise, which is V1 or V0.

**G3.** The seeded state must pass the channel eigenvector check in all four
legs, otherwise the leg measured a different initial condition than the one
declared.

**G4.** `linear_theory quartic_residual` must be below 1e-14 in all four legs:
the reference's own algebra, checked before anything is read from it.

**G5.** A band whose `max_gain` is at or below e^0.6 has no window and its `rho`
is **undefined, not zero**. For the outer band in the N leg that is S1b; in the
reference leg it is V0; anywhere else it voids that band in that leg, which is
reported, and the band contributes no Delta.

#### What no branch may do

No branch may raise the 0.25 residual threshold, widen the 1.0e-11 divergence
bound, loosen `--tolerance`, drop a reporting band, move a band's radii to avoid
the failure, shorten the gain window, lower `--samples` below 24, or remove any
term from the solver or from the reference. A solver defect is fixed in the
solver. A reference defect is fixed by making the reference better — a reference
that cannot predict a ring to 25 % is improved, not accommodated — and the gate
keeps its number either way. If the reference turns out to be the limit, the
improvement is a separate declaration and the gate stays as it is until that
improvement is measured.

#### The budget

The CFL step is fixed by the geometry, so `--lambda` and `--kappa` do not change
the cost: R, L and K run at nt=318 and N at nt=212. D12 measured 86.47 s and
41.49 s for those two grids at t=50, and the cost is linear in the end time, so
about 260 s each for R, L and K and about 125 s for N — each leg inside five
minutes, about 905 s for the four, run one after another.

## Errata

Corrections to statements already committed in this document. The original
sections are **not rewritten**: a reader who cites them must be able to see what
they said when they were written, and what was later found to be wrong. Each
entry is dated, names the commit it corrects, and says what the correction does
and does not overturn.

### E1 — 1 December 2026. D2's claim that halving dr leaves the time step unchanged

**Corrects** the D2 section committed at `938423e`, in "What D2 does not
settle", which reads:

> It says nothing about the time step. dr = 0.125 is still well above
> r dθ = 0.044 at r = 10, so the CFL bound stays angular and dt should be
> unchanged. The cost ratio of 2.225 against a cell count ratio of 2 is
> consistent with that once the new diagnostic's own overhead is counted, but
> it is indirect.

**That is wrong, in both of its parts.** The comparison it makes is not between
dr and r dθ. The CFL bound is

```
dt = 0.4 / (s_r/dr + s_θ/dθ)
```

so what matters is whether the **radial term s_r/dr** is small beside the
angular term s_θ/dθ, not whether dr is large beside r dθ. The two face speeds
are not equal: s_r is of order unity, the radial light-crossing speed near the
inner boundary, while s_θ is of order alpha/sqrt(g_θθ), some twenty times
smaller at these radii. Comparing the mesh spacings alone silently assumes
s_r = s_θ.

**The measurement.** Two admissible grids of the [8, 44] geometry at dr=0.25
pin the two speeds, D4's nt=318 at `dt_cfl=0.0137596` and the nt=46
verification run at `dt_cfl=0.052288`, which is

```
grmhd_s7_mri_torus --rin 8 --rout 44 --nr 144 --nt 46 --time 20 --verbose
```

and whose only role here is to supply a second dθ on the same geometry, dt_cfl
being fixed at construction and independent of the end time. Solving the bound
for both gives
**s_r = 1.0073 and s_θ = 0.0551** for that geometry. The radial term is then
**14 % of the bound at dr=0.25 and 24 % at dr=0.125**, so halving dr shortens
the step by a predicted factor **1.139**. D5's own `dt_cfl=0.0120219`
corroborates it at 1.144, the remaining 0.6 % being the innermost face radius
moving from 8.125 to 8.0625 with dr. The same system closed on the [10, 44]
geometry, whose nt=46 bound is 0.0572821, under monotonicity of both face
speeds in r_in, puts **D2's own step about 14 % shorter at nr=272 than at
nr=136**.

The second part of the quoted passage fails with the first. A cost ratio of
2.225 against a cell ratio of 2 was read as consistent with an unchanged step;
with the step 14 % shorter the step count rises by the same 14 %, so cells and
steps together predict a ratio near 2.28, and the measured 2.225 is consistent
with **that** instead. The arithmetic never supported the conclusion it was
offered for.

**What this overturns, and what it does not.** D2's reading of candidate (c)
stands: its inner-band median moved 0.01960 against a declared threshold of
0.01, and that reading is not touched here. What is overturned is the **ground
D2 gave for dismissing a time-step confound**. D2 therefore carried a confound
of its own, of the same order as the one D3 recorded and bounded, and unlike D3
it did not bound it. **D2's verdict is not re-read on that account** — re-reading
it needs an admissible grid, and D5, which would have supplied one, is void.
The honest statement is that candidate (c) is implicated by a grid whose
time-step confound was asserted away rather than bounded, and that this is a
weaker result than D2's section claims.

**Why this was not visible to D2.** The test printed neither dt nor the step
count when D2 was run. That debt was recorded twice, by D3 and by D2 itself, and
paid at `45ef3ce`; this erratum is the first thing the new output bought.

### E2 — 1 December 2026. The divergence revision written into the D4 section

**Corrects** the last bullet of "What D4 does not settle" in the same working
set as this erratum, which estimated D5's per-cell ∇·B at about 9.4e-12, 94 % of
its bound, and concluded that D5 stood at risk on two guards rather than one.

**The measurement was 7.76891e-12, 77.7 % of the bound, and that guard was
never close.** The estimate was 17 % high. Its error is named where it was made
and is repeated here because it is the same class of mistake as E1: a factor
measured for one change, the 1.101 for a halving of dr at constant domain, was
carried across a second change, `bandLo` = 11 against 12, for which it was never
calibrated. The calibration section had already recorded this class of failure
once, when a drift measured at t_end = 20 M was carried to 300 M.

The bullet is left standing in the D4 section rather than edited, because it was
written before D5 ran and the value of the record is that it shows what was
expected. **No bound was relaxed on the strength of the wrong estimate, and
none is relaxed now that it is known to be wrong.**

### E3 — 1 December 2026. The divergence prediction written into the D6 declaration

**Corrects** the last paragraph of "Guards, and the one failure that would stop
even this reading" in `295e0a8`, which put D6's per-cell ∇·B near 8.6e-12, 86 %
of its bound, near 9.4e-12 or 94 % at the pessimistic end, and concluded that
"D6 probably holds this guard and holds it with little margin".

**The measurement was 1.35942e-11, 136 % of the bound. The guard did not hold,
and D6 is void and unread because of it.** The estimate was low by a factor 1.45
to 1.58.

**What this overturns is the factor, not only the number.** E2 diagnosed the
1.101 per halving of dr as a factor carried outside its calibration; E3 is the
measurement that shows the factor itself is unusable on this quantity, because
the two pairs now available disagree in direction:

| pair | change | per-cell ∇·B | factor |
|---|---|---:|---:|
| D4 → D5 | dr 0.25 → 0.125, and `bandLo` 11 → 12 | 8.5553e-12 → 7.76891e-12 | 0.908 |
| D5 → D6 | dr 0.125 → 0.0625 | 7.76891e-12 → 1.35942e-11 | 1.750 |

One halving lowers the quantity and the next raises it by three quarters. No
single multiplicative factor fits both, so **the 1.101 is not to be used to
predict this guard again**, and a prediction of it now requires a mechanism
rather than a scaling. The D4 → D5 pair cannot rescue the factor either, since
it carries the `bandLo` confound that E2 is about.

**What it does not overturn.** The declaration's qualitative warning was right
where its number was wrong: it said in advance that there was a material chance
the guard would fail and that the run would then buy nothing readable, and that
is what happened. No bound was relaxed to accommodate the wrong estimate and
none is relaxed now that it is known to be wrong. D6's reading rule was applied
exactly as committed, which is why the grid yields nothing rather than a
weakened reading. The paragraph is left standing in the D6 declaration rather
than edited, for the same reason as E2: it was written before the run, and its
value as a record is that it shows what was expected.

### E4 — 1 December 2026. The extreme-value inflation hypothesis is withdrawn

**Corrects** "The common cause that remains, and why it is not settled" in
`ad8549c`, and the inference carried in the heading of the section it closes,
which read:

> The likeliest common cause is not that either anomaly feeds the other. It is
> that **both guarded quantities are maxima whose number of samples grows as
> 1/dr**. [...] A maximum over N draws from one fixed distribution grows with N
> without anything physical degrading at all.

**D7 measured the distribution that paragraph assumed to be fixed, and it is
not fixed.** Over the final 75 M of D5's own grid, with the sample count rising
only ×1.131:

| statistic of the per-corner relative ∇·B | t=225 → t=300 |
|---|---:|
| median | ×1.157 |
| 90th percentile | ×1.251 |
| 99th percentile | ×1.433 |
| 99.9th percentile | ×1.583 |
| maximum | ×2.209 |

A maximum drawn from a fixed distribution leaves the median, the 90th and the
99th percentile where they were. All three move, and they move monotonically in
quantile order. **The premise is false as written, so the hypothesis built on it
is withdrawn** and is not to be used again to explain the growth of the
divergence guard. D7's reading rule, committed at `ad8549c` before the run,
named this outcome branch G and required exactly this withdrawal.

**What this overturns.** The claim that one mechanism accounts for both
anomalies, and the claim that the growth of the per-cell ∇·B maximum needs no
physical degradation behind it. The body of the distribution is moving, which
means something in the solution is changing, and no mechanism for it is named in
this document. The section is left standing rather than rewritten, for the same
reason as E2 and E3: it was the best reading of the logs available when it was
written, and the record of what it concluded is what makes D7 worth having run.

**What it does not overturn, stated precisely because the temptation is to
overreach.** Three things survive untouched.

1. **Both guarded quantities are in fact maxima**, and their sample counts do
   grow as 1/dr. That is arithmetic about the measure, not a hypothesis, and E4
   withdraws the inference from it, not the fact.
2. **The dr axis is untested.** D7 compares two times inside one grid, never two
   grids, and its reading rule was written that way on purpose. Whether the
   dr dependence of the maximum — 8.5553e-12, 7.76891e-12, 1.35942e-11 across
   D4, D5 and D6 — owes anything to sample count remains unmeasured. E4 removes
   the only explanation this document had offered for it and puts nothing in its
   place.
3. **The residual half keeps exactly the evidence it had, and no more.** The
   supporting observation in that paragraph, the median residual rising 5.5 %
   against the maximum rising 22.8 %, concerns the fit residual, not ∇·B, and
   D7 read no residual of any band: its medians are D5's, void and unread. The
   subsampling counter-observation recorded in the same paragraph, 0.2517 in one
   phase out of two, also stands. So the residual guard's degradation under dr
   refinement is neither explained nor refuted here; it is where `ad8549c` left
   it, minus the common cause that was supposed to join it to the divergence.

**No bound is relaxed by this withdrawal.** The per-cell ∇·B bound stays at
1.0e-11 and the residual limit at 0.25. Withdrawing an explanation that would
have made a breach benign makes the bounds matter more, not less.

### E5 — 1 December 2026. The D8 reading rule and the region it failed to instrument

**Corrects** "The reading rule, fixed here so no freedom is left afterwards" and
"The three additions, all output only" in the D8 declaration at `cf04663`. The
rule was applied exactly as committed and **decided none of its three
questions**. The run is sound, the identity control passed, and every guard
held; what failed is the rule, and the instrument it was written against.

**Three defects in the rule.** Each is an assumption the rule made about the
answer before measuring it.

1. **It assumed surface floor activity exists in the late phase.** Question 3
   compares the third and final quarters of the run. Surface floor activity is
   identically zero after t = 30.45, so both windows are empty of the quantity
   the question is about.
2. **It assumed surface floor activity exists in the reporting bands.** Question
   5 ranks the three bands by surface floors per surface cell. All three are
   exactly zero: 0 of 696 cells, 0 of 886, 0 of 1,236. Ranking three zeros
   decides nothing, and branch R absorbed it.
3. **Question 3's ratio is undefined in the case that occurred.** The rule writes
   g_floor = f(final)/f(third) and then tests it against 1.0 and 1.2. With
   f(third) = 0 the expression is undefined and none of the four tests
   evaluates, so the catch-all branch L was reached **by default rather than by
   design**. A decisive branch arrived at by default has decided nothing.

The three share one cause: **thresholds were fixed before the measurement, as
the protocol requires, but they were fixed on the assumption that the quantity
would be non-zero.** Fixing a threshold in advance does not protect a rule that
has already assumed the shape of its answer. Every rule declared after this one
must state what is read when a count is zero and what is read when a ratio is
undefined, for every ratio it defines.

**One defect in the instrument**, at `6e40e41`. Branch B of D7 placed the
divergence peak in the surface region, so `@limiter_step` records the position
of the surface cell carrying the most floors of each step, and of no other
region. The momentum rewritten in the atmosphere is 153 times the momentum ever
rewritten in the surface over the whole of D8, 6.0569e-04 against 3.9703e-06.
**The one region whose activity grows with the divergence is the one region
whose position was never recorded**, so the spatial question cannot be put to it
from this output at all. The per-region counts and momenta are right; only the
positions are missing, and only for two regions out of three.

**What this does not overturn.** Four things stand.

* **The identity control did its work.** D8 reproduced D4 on 132 lines with one
  declared permutation, which is what established that the additions change no
  arithmetic. That part of the rule was well made.
* **Question 4's inapplicability clause worked as designed.** It foresaw that
  the active-step count might be too small and said in advance what to do: report
  the count, take no branch, attribute nothing. It reported zero and did exactly
  that. The lesson of defects 1 to 3 is that the other two questions needed the
  same clause and did not have it.
* **The measurement stands and is the run's durable result.** Surface floor
  activity exists only from t = 1.18 to t = 30.45, carries all 43,934 surface
  floors, and sits at r from 8.125 to 11.62 against an inner boundary at r = 8,
  never inside a reporting band, with median separation |Δr| = 10.12 from the
  divergence peak and 0 of 2,129 steps inside Question 4's window. **Surface
  floor activity is refuted as a candidate after t = 30.45 because it does not
  exist after t = 30.45.** That is a measurement, not a branch, and no defect
  above touches it.
* **The repair moves no momentum.** 6.8e-10 of the writeback momentum, which
  confirms by measurement the comment in `recover()` that the energy repair
  holds D, S and B fixed.

**No bound is relaxed and no reading is recovered.** Questions 3 and 5 stay
undecided, branch L and branch R stay as recorded, and nothing in the tables of
the D8 section is promoted to an attribution by this erratum. The declaration is
left standing rather than rewritten, for the same reason as E2, E3 and E4: it
was committed before the run, and what it assumed is part of the record.

### E6 — 1 December 2026. Two defects of the D10 reading rule

The D10 declaration at `5db13a7` carries two faults. Branch M is unaffected by
either, which is stated first so that what follows is not read as a repair of
the result.

**The premise guard's threshold was finer than the instrument.** Guard 2 voids
the run if `max_gain` differs between the two runs by more than 1e-6 relative.
The run prints `max_gain` at six significant digits, so agreement on every
printed digit bounds the difference only at about 5e-6. The guard could not have
distinguished its own threshold and therefore could not have fired as written.
It happens not to matter: the premise is established instead by the identical
integer floor and repair counts, by `added_E/M0` and `boundary_E/M0` agreeing on
every digit while the round-off residues do not, and above all by the measured
`max_gain = 2.18871` bounding the amplification of a 9.88e-16 perturbation to
2.2e-15. A threshold must be stated against the precision of the quantity that
will be compared to it, and this one was not.

**κ was aimed at the running maximum, not at the peak.** The rule defines κ on
the corner reported by `@div_peak`, which is the corner of the *running*
maximum. That corner changes only when the record is beaten, so κ = 1 was close
to automatic and the test as written was far weaker than the text around it
claims. The intended quantity was the instantaneous peak, which `@limiter_pos`
has carried since `8e3a91c`; measured there, the answer is the same and much
stronger, 2,856 of 2,856 steps in both runs and exactly one corner per run. That
the stronger measurement was available is luck, not design — the instrument was
added for a different question, the atmosphere's co-location in D9. This is the
second time in three measurements that a rule has been aimed at the wrong line
of output; E5 recorded the first. The lesson recorded here is narrower than E5's
and more mechanical: a rule that names a quantity must name the **line** it is
read from and state what that line reports, because `@div_peak` and
`@limiter_pos` differ by exactly the distinction the test depended on.

**Nothing is recovered and no branch moves.** κ = 1.0000 and δ = 1.2914e-04 on
both the declared and the intended reading, so branch M stands by the rule as
committed. The declaration is left standing rather than rewritten, for the same
reason as E2, E3, E4 and E5: it was committed before the run, and what it got
wrong is part of the record.

### E7 — 1 December 2026. The D11 reading rule made its two variables collinear

The D11 declaration at `c4837ee` fits the relative divergence against dθ over
three resolutions and reads a power-law exponent from it. The time step is set
by the CFL condition and is proportional to dθ, so refining θ raises the step
count in the same proportion: 2,088, 2,856 and 3,648 for `nt` = 212, 318 and
424. D10 had already established, and this document already records, that the
divergence accumulates with the step count. The declared fit therefore measures
dθ and N together, and with three collinear points it cannot separate them. The
rule should have held N fixed, which on this solver means shortening `--time` as
`nt` rises, or should have read the step-1 value, which carries no N at all and
was available in the same logs.

**The branch does not move and is not rescued by argument.** Branch A3 requires
an exponent at or below −0.5. The fit gives −1.0573. Attributing to N the
largest share the data permit, the whole of D10's N^0.41, removes a factor 1.257
from an observed 2.047 and leaves an effective exponent of −0.703, still past the
threshold. A3 stands on the rule as committed, and would stand on the corrected
rule as well.

This is the third rule in four measurements with a defect of its own: E5
recorded an instrument aimed at the wrong region, E6 a threshold finer than its
instrument's precision and a quantity read from the wrong line, and this one a
fit whose regressors are not independent. The three are different mistakes with
one shape: each declared a quantity without checking what else moves when it
moves. The practice that would have caught all three is to write down, beside
each declared quantity, what is held fixed while it varies — and that is now
part of what a declaration in this document has to contain.

**The declaration is left standing rather than rewritten**, for the same reason
as E2, E3, E4, E5 and E6: it was committed before the runs, and what it got
wrong is part of the record.
