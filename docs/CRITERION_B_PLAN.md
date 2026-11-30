# Criterion B — plan for the comparison with Porth et al. 2019

Criterion A is a measurement against an **analytic** reference: the linear
growth rate of an identified MRI mode, declared valid on the domain [10, 44]
in `S5_S7_VALIDATION.md`. Criterion B is a measurement against the
**community**: the metrics of the EHT GRMHD code comparison project, Porth et
al. 2019, ApJS 243, 26, [arXiv:1904.04923](https://arxiv.org/abs/1904.04923).
It is the highest validation standard reachable for this solver, and it is a
different kind of test: there is no closed-form answer, only the spread of
nine independently written codes on one problem.

This document fixes the problem, the staged plan, and **each stage's reading
rule before the stage is run**. It launches nothing.

## The problem, as the paper specifies it

Values below are quoted from the paper's text. Where a value is not stated
there, this document says so rather than filling it in.

| Item | Value |
|---|---|
| Spacetime | Kerr, dimensionless spin **a = 0.9375** |
| Torus | constant angular momentum l = u_φ u^t, **r_in = 6 M**, density maximum **r_max = 12 M** |
| Equation of state | ideal gas, adiabatic index **Γ̂ = 4/3** |
| Density normalisation | **not stated in the paper's text** |
| Initial field | A_φ ∝ max(ρ/ρ_max − 0.2, 0), added to the stationary solution; **no prefactor given** |
| Field strength | set so that **2 p_max / (B²)_max = 100**, with *global* maxima that need not coincide |
| β convention | β := 2p / B² |
| Perturbation | thermal pressure p\* = p (1 + X_p), **X_p uniform on [−0.02, 0.02]**, described in the text as white noise of amplitude 4 % |
| Random seed | **not stated** |
| Coordinates | standard spherical **Kerr-Schild**, logarithmically stretched, internals left to each code |
| Domain guideline | r ∈ [r_h, 50], θ ∈ [0, π], φ ∈ [0, 2π] |
| Resolutions | **96³, 128³, 192³** as the three suggested rounds |
| Floors, guideline only | ρ_fl = 10⁻⁵ r^(−3/2), p_fl = (1/3)·10⁻⁷ r^(−5/2) |
| Averaging window | **t ∈ [5000, 10000] M**, snapshot at t = 10000 M |
| Total run length | **not stated**; accretion starts near t ≈ 300 M and the flow is chaotic after 2000 M |

For a = 0.9375 the horizon sits at **r_h = 1.3480 M**.

**The comparison quantities**, all evaluated at the outer horizon with a
cadence of 1 M or less:

* Ṁ = ∫∫ ρ u^r √−g dθ dφ
* Φ_BH = ½ ∫∫ |\*F^{rt}| √−g dθ dφ
* L̇ = ∫∫ T^r_φ √−g dθ dφ and Ė = ∫∫ (−T^r_t) √−g dθ dφ
* φ := Φ_BH / √Ṁ, the MAD parameter, with φ_max ≈ 15 for this spin and
  H/R ≈ 0.3; all the paper's runs are SANE, φ ~ 0.5–6
* shell averages ⟨q⟩(r,t) over θ ∈ [π/3, 2π/3], **without density weighting**,
  then time-averaged over t ∈ [5000, 10000] M
* an emission proxy j = ρ³ p^(−2) exp(−C (ρ²/(B p²))^(1/3)) with C = 0.2,
  integrated from r_h to 50 M

One published anchor, BHAC at N_θ = 192: Ṁ_peak = 0.825, ⟨Ṁ⟩ = 0.238 ± 0.042,
⟨Φ_BH/√Ṁ⟩ = 0.773 ± 0.107, the error being the standard deviation over the
window. The paper's convergence statement is a **critical proper grid spacing
Δθ_p = 0.0125–0.25** at the density maximum in the midplane, below which the
accretion rates and horizon-penetrating fluxes tend to the same answer; and at
high resolution the spherical-grid codes still differ by **12 % on ⟨L̇⟩ and
40 % on ⟨Ė⟩** between the highest and the lowest.

**To verify before use as a gate.** The MRI quality-factor thresholds
Q^(z) ≥ 10 and Q^(φ) ≥ 20–25, and the quality-factor formula itself, come from
a machine summary of a section that could not be read verbatim. They are
recorded here as *unverified* and must be checked against the paper before any
of them is turned into a threshold.

**A normalisation trap, recorded now.** φ = Φ_BH/√Ṁ carries different factors
of √(4π) across the literature. The convention must be matched to the paper's
own definitions above before any number is compared, or BHS will appear to
disagree by a constant factor for a purely bookkeeping reason.

## The structural blocker: criterion B cannot be done in 2D

This is not a cost problem, it is a physics one. **Cowling's anti-dynamo
theorem forbids sustaining MRI turbulence in axisymmetry**: it necessarily
decays. The paper itself records the consequence, noting that one participating
code needs an added mean-field dynamo term to run 2D axisymmetric simulations
for long durations, "not possible without this term since the MRI dies away in
2D". The deliverables of criterion B are time averages over
t ∈ [5000, 10000] M of a **saturated turbulent** state. In 2D that state does
not exist at those times.

Therefore criterion B requires the φ direction. That is the gate, and no
amount of hardware substitutes for it.

## Cost, measured rather than guessed

From Run 4 of criterion A: 72,080 cells, t_end = 300 M, **4,396.86 s on ten
threads**, two solvers evolving at once since the measurement differences the
seeded run against an unseeded twin. With the time step taken as half the
smallest cell, 0.0264 M at r = 10, that is about 22,700 steps and
**3.27e9 cell-updates, hence about 7.45e5 cell-updates per second on ten
threads**, or 7.4e4 per core-second.

**That figure rests on an assumed CFL factor of 0.5, which was not read from
the code.** Stage B0 below replaces it with a measurement, and no hardware
decision should be taken before it does.

For the paper's highest round, 192³ on a logarithmic Kerr-Schild grid from
r_h = 1.348 to 50:

| | 96³ | 128³ | 192³ |
|---|---:|---:|---:|
| cells | 884,736 | 2,097,152 | 7,077,888 |
| smallest cell | 0.0441 M | 0.0331 M | 0.0221 M |
| steps for 10,000 M | 4.5e5 | 6.1e5 | 9.1e5 |
| cell-updates | 4.0e11 | 1.3e12 | **6.4e12** |
| at the measured throughput | 6.2 days | 20 days | **100 days** |

Memory is **not** the constraint: 192³ needs 2.3 to 4.5 GB for 40 to 80
doubles per cell, so a few tens of GB covers the field arrays, the
Runge-Kutta stages and the flux buffers. **Throughput is the whole problem.**
Finishing 192³ in a day requires about **100 times** the measured throughput;
in six hours, 400 times.

## Hardware, sized but not yet needed

The 100x is reachable two ways.

* **One high-end data-centre GPU**, A100-80GB or H100 class. Published GRMHD
  codes on such a card run in the 1e8 to 1e9 cell-update per second range, so
  192³ to 10,000 M lands in hours rather than months, and the 96³ and 128³
  rounds become cheap enough to repeat.
  **The decisive detail is FP64.** This solver is written in `double`
  throughout. Data-centre cards run FP64 at half rate; current consumer cards
  run it at a small fraction, so a consumer card that looks competitive on
  memory bandwidth can be an order of magnitude slower here. If profiling
  shows the kernels are bandwidth-bound rather than FP64-bound, a consumer card
  returns to the table; that is a measurement, not an assumption.
* **A CPU allocation of order a thousand cores**, if the solver scales past the
  ten threads it has been measured on. The current 7.4e4 cell-updates per
  core-second is also low for a CPU GRMHD code, so part of the 100x may be
  available from the existing code before any rental.

**Nothing should be rented yet.** The blocking item is the φ direction and a
horizon-penetrating logarithmic grid, neither of which exists in the solver
today. The right moment to rent is when stage B3 passes, and the sizing above
exists so that the decision is ready rather than improvised.

## Staged plan, with each stage's reading rule fixed in advance

Each stage changes one thing, each one **adds** capability, and the reading
rule below is to be committed before the stage is run, as `315a3fb` and
`fc7f9fe` were for criterion A.

**B0 — measure the solver, no new physics, no long run.** Instrument a step
counter and a cell-update counter and print them beside `seconds=`.
*Reading rule.* If the true step count differs from the 22,700 assumed above
by more than 20 %, **every cost figure in this document is recomputed before
any hardware is discussed**. Minutes of work; it removes the only estimate the
cost table rests on.

**B1 — reproduce the paper's initial data exactly, in 2D, without evolving
turbulence.** The torus at a = 0.9375 with r_in = 6, r_max = 12, Γ̂ = 4/3, and
the field normalised to 2 p_max/(B²)_max = 100. BHS already has
`grmhd_s4_torus` and `docs/S4_FISHBONE_MONCRIEF.md`, so this reuses machinery
that exists.
*Reading rule, three declared gates.* (i) **What is stationary must stay
stationary**: without the field, the relative drift of the equatorial density
maximum stays under 1e-3 over 100 M at the production resolution. (ii) The
field normalisation reproduces 2 p_max/(B²)_max = 100 to within 1 %. (iii)
Relative ∇·B under 1e-12, the same guard as everywhere else in this
repository. Failing any of the three **stops the plan here**; an equilibrium
that is not reproduced makes every later comparison meaningless.

**B2 — carry criterion A's measurement onto the paper's torus. A bridge, not a
deliverable.** Measure the linear growth rate of an identified mode on the
a = 0.9375, r_in = 6, r_max = 12 equilibrium with the machinery criterion A
validated.
*Declared in advance:* this is **not** criterion B and cannot become it. The
paper publishes no linear-growth number, and Cowling forbids the saturated
phase in 2D. Its only purpose is that when 3D arrives, the equilibrium is
already known to be right.
*Reading rule.* The guards of point 1 of `315a3fb` unchanged, with the band and
the tolerance declared in their own commit before the run. If the measurement
fails on this torus while passing on the BHS torus, the difference is in the
equilibrium and must be found **before** B3.

**B3 — write the φ direction.** The deliverable here is not a physical number
but two identities.
*Reading rule.* (i) Run with **N_φ = 1 and periodic φ, the 3D code must
reproduce every number of criterion A bit for bit** — not approximately: the
φ terms must vanish identically, so any difference in the last printed digit
is a bug, and B4 does not start. (ii) Relative ∇·B under 1e-12 in 3D, which is
where constrained transport is genuinely tested rather than trivially
satisfied. (iii) A non-axisymmetric m = 1 linear mode grows at its predicted
rate within the tolerance criterion A used. Each of the three is a gate, not a
diagnostic.

**B4 — criterion B proper.** The three rounds 96³, 128³, 192³ to t = 10,000 M,
with Ṁ, Φ_BH, L̇ and Ė at the horizon at cadence ≤ 1 M, and the shell averages
over the paper's window.
*Reading rule, fixed before the runs.* The deliverable is **agreement with the
published spread, not with any single code**. (i) BHS lands inside the range of
the paper's table for ⟨Ṁ⟩ and ⟨Φ_BH/√Ṁ⟩ at comparable N_θ. (ii) φ stays in the
SANE range 0.5–6, far below φ_max ≈ 15; a MAD result on a SANE setup is a
failure, not a discovery. (iii) Agreement improves with resolution, as the
paper reports. (iv) The proper spacing at the density maximum reaches the
paper's critical Δθ_p = 0.0125–0.25; **a run that fails (iv) is under-resolved
and is not read as a comparison at all**, by the same logic that excluded the
nt=212 grid from criterion A. (v) The ⟨L̇⟩ and ⟨Ė⟩ figures are reported but
carry **no pass threshold**, the paper's own codes differing by 12 % and 40 %
on them; they are diagnostics.

## Methods refused here in advance

These are the shortcuts that would make criterion B look reachable by removing
realism. They are refused now, in writing, so that they cannot be adopted later
under schedule pressure.

* **No artificial dynamo term to keep 2D MRI alive.** It substitutes a model
  for the physics being tested, and the comparison is defined on the real one.
* **No shortening below the paper's window.** The averages are over
  t ∈ [5000, 10000] M; the flow is chaotic only after 2000 M, so a shorter run
  measures a transient and reports it as a saturated state.
* **No stopping at 96³ and calling it the comparison.** The paper's own
  convergence criterion is the proper spacing at the density maximum, and
  agreement is reported to improve with resolution.
* **No inner boundary outside the horizon.** Ṁ and Φ_BH are evaluated *at the
  horizon*: they are the deliverables, so a non-penetrating inner boundary does
  not approximate the measurement, it removes it.
* **No replacing the 4 % broadband pressure noise with a clean eigenmode
  seed.** The saturated state depends on the seed being broadband; a single
  seeded mode is criterion A's method and belongs to criterion A.
* **No loosening of the existing guards.** Relative ∇·B under 1e-12, closed
  mass and energy budgets, and zero floors in the core carry over unchanged
  from criterion A.
