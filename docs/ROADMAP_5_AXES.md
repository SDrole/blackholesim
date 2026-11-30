# blackholesim - Complete roadmap (5 axes of scientific realism)

Reference document of the roadmap. Decided on 2026-08-25.
Complements `SESSION_LOG_AND_ROADMAP.md` (which keeps the session history and
the polarisation/ingestion architecture audit).

**Major change of scope (2026-08-25)**: item 5 moves from
"ingestion of public snapshots" to "**develop our own self-consistent
GRMHD solver**", separate from the ray tracer, building on the existing
open source methods and references. The iharm HDF5 ingestion remains under
development - it becomes the exchange format between our solver and
blackholesim, AND the means of validating our solver against established
codes.

---

## The 5 axes

| # | Axis | Dependencies | Effort |
|---|---|---|---|
| 1 | Time variability + interstellar scattering | none | low |
| 2 | Electron temperature (R-high/R-low) | PlasmaState (done) | low |
| 3 | Real synchrotron at 230 GHz | axis 2 | medium |
| 4 | Full polarisation I,Q,U,V + Faraday | axis 3 + a real B field | high |
| 5 | In-house self-consistent GRMHD solver | - (long parallel track) | very high |

## Cross-cutting building blocks

| Block | Role | State |
|---|---|---|
| `PlasmaState` | single plasma → rendering interface (CPU + CUDA) | done |
| iharm HDF5 reader | public snapshots + output of our solver | to do |
| iharm HDF5 writer | output of our GRMHD solver | to do (axis 5) |
| Validation against `ipole` | validates the polarised radiative transfer | to do (axis 4) |
| GRMHD validation | validates our solver (test cases + Porth 2019) | to do (axis 5) |

---

## Recommended order of execution

Principle: axis 5 is the long track (months); axes 1-4 are gains over
weeks. We advance both **in parallel** rather than in series, and we
place early the blocks that unblock the validation of the others.

**Phase A - fast rendering gains (independent of GRMHD)**
1. Axis 1: variability + interstellar scattering (the cheapest, self-contained).
2. Axis 2: `Theta_e` through the R-high/R-low prescription (populates the field
   already reserved in `PlasmaState`).
3. Axis 3: 230 GHz synchrotron, Stokes I only, Pandya coefficients.

**Phase B - real magnetic field (unblocks the polarisation)**
4. iharm HDF5 reader + `sampleGRMHDSnapshot` backend → load **public**
   snapshots: a first real B field, and a reference for validating
   our own solver later.
5. Axis 4: full polarisation on those public snapshots, validated against
   `ipole` on the **same** physical source.

**Phase C - in-house GRMHD solver (can be started in parallel right now)**
6. Axis 5: see the detailed strategy below. Our snapshots progressively
   replace the public snapshots once validated.

Rationale: Phase B gives a real B field well before our solver
is ready - so axis 4 does not wait for axis 5. And having public
snapshots **before** finishing our solver is what makes its validation
possible (a direct comparison on the same problem).

---

## AXIS 5 - GRMHD solver strategy

### Architecture constraint (fixed)

```
[ grmhd/ separate solver ]  ->  HDF5 snapshots (iharm format)  ->  [ blackholesim ]
   standalone executable         standard exchange format           ray tracer + transfer
```

No direct coupling: the solver does not know about the ray tracer, the ray
tracer knows only about the file format. This makes it possible to validate each
independently, and to keep consuming public snapshots.

### Licensing strategy (verified 2026-08-25)

| Code | Licence | Possible use |
|---|---|---|
| Athena++ | BSD-3 | code adaptation OK (with attribution) |
| KHARMA | BSD-3 | code adaptation OK (with attribution) |
| iharm3D | BSD-3 (AFD-Illinois org; **LICENSE file to be reconfirmed**) | probably OK |
| BHAC | **GPL v3** | copying its code would make blackholesim GPL |

**Key principle**: the *equations and numerical methods* published in the
articles are not subject to copyright - taking inspiration from them imposes
no obligation. Only the *copying of source code* is concerned. Therefore:
reading BHAC to understand = free; copying its lines = GPL contamination.
Prefer Athena++/KHARMA/iharm3D if we want to adapt real code.

### Blocks to build, in order

> **Split revised on 2026-08-25.** The initial version mixed hydrodynamics and
> MHD: it tested the inversion "at high magnetisation" (S2) whereas the
> B field only arrived at S5, and proposed the Komissarov shock tubes
> (which are **SRMHD**) for a core announced as hydrodynamic (S3). The split below
> cleanly separates hydro → GR hydro → MHD → GRMHD.
>
> Important point: the **hydrodynamic** U→P inversion (S2) and the
> **magnetised** inversion (S5) are NOT the same block up to one term - they are two
> different algorithms, the second markedly harder (it is the one of Noble et
> al. 2006, where codes really break).

**S0 DONE + S1 DONE AND CONSOLIDATED (2026-08-25)** - `grmhd/`: `Grid.hpp`,
`Coordinates.hpp` (MKS), `KerrSchild.hpp/.cpp`, `LinAlg.hpp`, `tests_s1.cpp`,
`tests_s1_consolidation.cpp`. CMake targets `grmhd_tests` and
`grmhd_s1_consolidation`. Still open: the HDF5 backend (firm constraint
above), the writing of a fluid state (nothing to write as long as there is no
fluid).

**S1 consolidation results - the geometry is locked:**

*Block A - differentiation scheme of the Christoffels (validated against an
independent oracle: COMPLEX STEP differentiation `Im[f(x+ih)]/h`, exact to
machine precision because it involves no subtraction and hence no catastrophic
cancellation).*
- Central differences vs complex step: `d_r g` 7.6e-11, `d_theta g` 1.6e-10.
- Sweep of the step `h` over 10 decades: the classic V curve, empirical
  optimum at `h ~ 1e-4` (8.5e-12). The production `h=1e-6` is ~10x above
  the optimum, hence **inside the plateau** - validated, not on a flank.
- **Proximity of the polar axis - NO mesh constraint.**
  See below: the two previous versions of this diagnosis were
  wrong, corrected after an external peer review.

*Block B - cross-validation against the Boyer-Lindquist ray tracer* (an
INDEPENDENT oracle: canonical Hamiltonian formalism, production code already
validated by the conservation of Carter's constant). `src/Metric.cpp` and `src/Geodesic.cpp`
are linked directly into the test target.
- KS/BL agreement on `(r, theta)` at λ=20: **1.5e-12** over 5 geodesics
  (spins 0 / 0.5 / 0.9 / 0.998; equatorial and inclined; including one close to
  the horizon). Since `r` and `theta` are coordinates SHARED between BL and KS, the
  comparison is direct - no transformation in the test, hence no
  risk of an error introduced by the test itself.
- KS invariants (E, Lz, nullity): 4.6e-11. Carter on the BL side: 3.4e-15.
- **Convergence: observed order +4.04** in the truncation regime
  (dl 0.8 → 0.4), then degradation towards the ~1e-12 floor imposed by the
  numerical differentiation of the Christoffels. Consistent with RK4.

> **Second methodological pitfall (same family as the T3 tautology).** The
> convergence test was first sized starting from dl=0.02: the deviation
> there was already ~1e-12, that is the numerical floor. The measured "orders"
> oscillated (+2.7 / -2.2 / +2.3) - **we were measuring rounding noise
> while believing we were measuring a convergence**. Corrected by starting from
> markedly coarser steps and by evaluating the order only on the pairs whose two
> errors clearly exceed the floor.
>
> Rule to apply systematically: **a convergence test is valid
> only in the regime where the truncation error dominates** - this must be
> checked explicitly, not assumed.

> **Third pitfall, the most instructive - diagnosis A3 wrong TWICE,
> corrected by an external peer review of commit `5cb2915`.**
>
> I had claimed that a "non-analytic reflection" of `|sin theta|` when
> crossing the axis degraded `d_theta g`, and I had drawn from it a mesh
> constraint `theta >= 1e-2 rad`. **Both claims are wrong.**
>
> *Analytic refutation*: in `metricFromTrig`, `st` enters ONLY through
> `s2 = st*st` and `ct` only through `ct*ct`. The square erases the absolute value -
> `(|sin theta|)^2 = sin^2 theta` exactly. The components of g are therefore functions
> of `sin^2 theta`/`cos^2 theta`, **even and analytic** around θ=0: `g(-theta)=g(theta)`
> is the correct continuation, not a spurious reflection. (The `1e-14` floor
> only activates for θ<1e-14, never in the tested range.)
> Verified numerically: `A3a` gives **exactly 0.000e+00**.
>
> *Real origin of the artefact*: since g is even, `d_theta g` is ODD and therefore
> `-> 0` on the axis. My test was normalising a rounding error that does NOT
> vanish by a reference that vanishes proportionally to θ. Measurements at r=4, a=0.9:
>
> | θ | absolute err | rel/\|d_θ g\| | rel/max\|g\| | \|d_θ g_ref\| |
> |---|---|---|---|---|
> | 1e-7 | 3.5e-10 | **1.05e-4** | 2.1e-11 | 3.4e-6 |
> | 1e-3 | 5.6e-10 | 1.67e-8 | 3.3e-11 | 3.4e-2 |
> | 1e-1 | 5.7e-10 | **1.70e-10** | 3.4e-11 | 3.34 |
>
> The absolute error and the error relative to `max|g|` (a non-vanishing scale,
> dimensionally homogeneous) are **flat over 6 decades**. Only the badly
> conditioned ratio explodes, exactly as 1/θ.
>
> *What actually matters* - the Christoffels, the only ones used by the
> solver: relative error **6.2e-13 at θ=1e-5**, better than far from the axis
> (2.9e-11 at θ=0.5), because `max|Gamma|` grows as 1/θ and the large components are
> computed with good relative precision.
>
> **Conclusion: no polar mesh constraint. The scheme is reliable
> down to at least 1e-5 rad from the axis.**
>
> Rule added: **choose a normalisation scale that does not vanish
> where the measurement is made** - otherwise one diagnoses the conditioning of one's own
> error metric, not the code. And a methodological corollary: two successive
> errors on the same point went through my own tests; the
> external review remains indispensable.

**S0 - Infrastructure and output**
Directory `grmhd/`, separate CMake target, grid structures, state-writing
interface. *Done first deliberately*: being able to dump and
inspect is the main debugging tool for everything that follows.
*Dependency note*: HDF5 is not installed locally (absent from winget;
conda is the way). At S0-S1 there is no fluid state to write - a
binary/CSV backend without dependencies first.

> **FIRM CONSTRAINT (decided 2026-08-25)** - the **iharm HDF5 writer must
> be operational at the latest DURING S3**, before significant fluid
> states are accumulated, and **necessarily before starting S4**.
> Reason: not to postpone this technical debt to a moment when the solver
> is already complex - changing the output format on a mature code costs
> much more, and without standard writing one can neither inspect
> seriously, nor compare with reference codes, nor feed
> blackholesim. This constraint overrides any temptation to "we will see at
> S5".

**S1 - Metric and coordinates (Kerr-Schild)**
Important difference with the existing code: the ray tracer uses
Boyer-Lindquist (singular at the horizon). A GRMHD solver needs
**Kerr-Schild** (horizon-penetrating) + the MKS transformation (logarithmic mesh in
r, concentration in θ towards the equatorial plane).
Deliverables: `g_munu`, `g^munu`, `sqrt(-g)`, Christoffel symbols.
*Tests*: `g.g^-1 = I`; `sqrt(-g)` against the analytic formula `Sigma sin theta` (a validation
independent of the covariant metric); symmetry of Γ; stationarity +
axisymmetry; regularity at the horizon (finite components at `r_+`,
unlike BL); **conservation of the Killing quantities `p_t`, `p_phi` and
of the null character along integrated geodesics** (the real test of the
connection).

> **Methodological pitfall met and corrected (2026-08-25).** The initial
> version announced the metric compatibility `nabla_lambda g_munu = 0` as "the real
> test of the connection". That is **wrong**: by substituting the definition of Γ,
> one obtains identically `d_lambda g_munu - d_lambda g_munu = 0` - the relation is an
> **algebraic tautology**, true even with completely wrong metric
> derivatives. It only detects a transcription mistake in the
> formula for Γ itself.
>
> The symptom that gave the problem away: the test returned 8e-16 (machine
> precision) where numerical differentiation imposes a floor of ~1e-9.
> **A test better than its theoretical limit does not test what one believes.**
> Kept as T3 (it retains some value: detecting a typo in
> Γ), but the real test is now T8 (geodesics), which returns 1e-13 to 1e-11
> - dominated by real numerical errors, the signature of a genuine test.
>
> General rule to apply to the following stages: **be suspicious of a test that
> passes too well**, and check algebraically that it is not satisfied by
> construction.

**S2 DONE AND VALIDATED (2026-08-25)** - `grmhd/EOS.hpp`, `grmhd/Fluid.hpp/.cpp`,
`grmhd/tests_s2.cpp`, target `grmhd_s2_tests`. **145,036 cases tested, 0 failures.**

*Locked conventions* (designed to survive S4/S5):
- Primitives `P = (rho, u, utilde^i)` - HARM convention: `u` = internal energy
  density (not the pressure); `utilde^i` = velocity relative to the normal observer.
  **Decisive choice**: `utilde^i` is UNCONSTRAINED, so `W = sqrt(1+gamma_ij utilde^i utilde^j)`
  makes a superluminal velocity structurally impossible. Flat space:
  `utilde^i = W v^i`.
- Conserved `U = (D, S_i, tau)` (Valencia): `D = rho W`, `S_i = rho h W^2 v_i`,
  `tau = rho h W^2 - p - D`. The `-D` preserves precision in the Newtonian limit.
- **Densitisation NOT stored**: a common factor which cancels exactly
  in the inversion; applied by the flux solver (S3/S4).
  `ConservedState` will not have to change.
  **Two conventions coexist, do not confuse them** (verified):
  Valencia - the one of our definitions - densitises by **√(γ)** (determinant of
  the 3-metric): `D = sqrt(gamma) rho W`, `S_i = sqrt(gamma) rho h W^2 v_i`, `tau = sqrt(gamma)(rho h W^2 - p) - D`;
  HARM uses the coordinate projections `T^t_nu` and densitises by
  **√(-g) = α √(γ)**. Both coincide for `D`, but writing "√(-g)" for the
  Valencia form is an error.
- **Lapse and shift do NOT appear in the definitions of `D`, `S_i`, `tau`**
  (post-peer-review correction): these are local Eulerian projections
  of the energy-momentum tensor, with an algebraic form unchanged in curved
  space. α and β^i enter the **fluxes** (`F^i = alpha(...) - beta^i U`), the
  **source terms** (metric derivatives), and the primitive ↔ four-velocity
  relation (`u^t = W/alpha`, `u^i = utilde^i - W beta^i/alpha`).
- Γ-law EOS isolated behind `IdealGasEOS` (pressure, enthalpy, c_s²).
- *Will change at S4*: `W = 1/sqrt(1 - gamma_ij v^i v^j)` (the 3-metric replaces
  `delta_ij`), indices raised/lowered by `gamma_ij`, and α/β^i in the fluxes + sources -
  structures unchanged. *At S5*: addition of `B^i` + Maxwell terms (adding
  fields); the magnetised inversion is a DIFFERENT algorithm, not a
  touch-up.

*Inversion*: 1D in pressure, explicit bracketing checked BEFORE iterating,
safeguarded Newton (rtsafe: switches to bisection if it leaves the bracket or
makes insufficient progress → convergence guaranteed by the bisection, speed by
Newton). Complete status returned (convergence, iterations, residual, failure
reason, W, resort to bisection). **No corrective floor**: inadmissible
states are reported, never repaired - the floor policy is
an explicit decision of S3.

*Three numerical bugs found and fixed during the validation*:
1. **Scale of the convergence criterion.** The residual `f` is a PRESSURE;
   I was normalising it by `max(|p|, tau, D)`. For ρ=1e6 and u=1e-8 that tolerated
   `|f| <= 1e-8` whereas the root is `p ~ 3.3e-9` - the admitted error
   exceeded the quantity sought. The fluid at rest, although exactly
   solvable, came out with an error of 8e-4. → criterion RELATIVE to `p`.
2. **Catastrophic cancellation in `u`.** The naive form
   `u = rho(h-1-p/rho)` subtracts terms all containing the rest mass.
   Algebraically exact rewriting: `u = [tau - D(W-1)]/W^2 - p(1-1/W^2)`.
   At rest (W=1): `u = tau` EXACTLY, `D` no longer enters. The
   "fluid at rest" test went from 8e-4 to **0.000e+00**.
3. **Rounding model of the "cold" threshold.** The error on `D(W-1)` is not
   `eps D(W-1)`: since `1-v^2 ~ 1/W^2`, the ABSOLUTE rounding of `v^2` becomes a
   relative error `~eps W^2` on `W`, hence a contribution `~0.5 eps D W` which
   DOMINATES. Ignoring it underestimated the threshold by a factor of ~80 and caused
   438 valid states to be rejected.

*Badly conditioned domain - DOCUMENTED, not masked*: the derived error
bound is `du/u ~ 0.5 eps (kappa + 2W^2)` with `kappa = rho W^2/u`. Checked on 5000 cases against
a `long double` oracle: observed/predicted ratio **max 5.25**. Practical
consequence: `u` loses digits when `u/rho` is small AND `W` large
(e.g. `u/rho=1e-8`, `W=100` → ~4 digits left). **Inherent to the
conservative formulation** (u is a difference of large terms), not an
algorithmic defect - to be kept in mind for the floor policy of S3.

*Non-fatal diagnostic `coldAtMachinePrecision`* (added after the peer review of
`0eb4627`): when `u` falls below the resolution floor, the recovery
**succeeds** (`converged=true`, `failure=None`, `u=0` = best representable
state) but raises this flag, DISTINCT from `RecoveryFailure`. Without it,
S3 could not distinguish a genuinely cold fluid from a state whose internal
energy has fallen below the floor - which would contradict the rule "conditioning
limits are reported, not masked". 2759 cases reported out of the 145,036
tested. The criterion concerns the RESULT (`u` below the
floor) and not the code branch taken: a genuinely cold fluid
whose rounding makes `f(0)` slightly positive goes through the normal iteration and
comes out with `u ~ 1e-17` - the same loss of information, hence the same report.

*Indistinguishability DEMONSTRATED, not assumed* (block D of the tests): for
`delta/rho <~ 1e-18`, the conserved state `U(u=delta)` is **bit for bit identical** to `U(u=0)`
(deviations measured in ULP: 9335 → 93 → 1 → 0 as δ/ρ goes from 1e-12 to 1e-18).
No algorithm can therefore recover which of the two was the initial state:
this is an INFORMATION limit in the conservative representation, not a
limit of our inversion. Documented as such rather than pretending to settle it.

> **Fourth methodological pitfall**: my first conditioning model
> (`0.5 eps kappa` alone) predicted bounds BELOW machine ε for hot
> fluids (κ → 0) - a bound that no computation can respect, hence
> observed/predicted ratios of 3.6e6 on perfectly healthy cases. The term
> `2W^2` was missing, which survives when κ → 0. **A theoretical error bound must always
> be confronted with the machine floor before being used as a criterion.**

**S2 - Primitives ↔ conserved, relativistic HYDRODYNAMICS (no B field) - specification**
`P->U` analytic; `U->P` by 1D root finding - docile compared with the
magnetised case.
*Test*: round trip `P->U->P` over a wide domain, **high Lorentz
factors** (no magnetisation here: it does not exist yet). A pure
unit test, no simulation.

**S3 DONE AND VALIDATED (2026-08-25)** - `grmhd/Flux.hpp/.cpp`,
`Riemann.hpp/.cpp`, `Solver1D.hpp/.cpp`, `ExactRiemannSRHD.hpp/.cpp`,
`Hdf5Writer.hpp/.cpp`, `tests_s3.cpp`, target `grmhd_s3_tests`.
**44 tests, 0 failures.**

*Independently replaceable blocks*: flux | reconstruction (PCM / PLM-minmod
/ PLM-MC) | Riemann (HLLE) | CFL | update | floors | boundary conditions. Changing
reconstruction or solver = changing an enum.

*Key results*:
- **Fluxes** derived from the energy-momentum tensor (not copied); the identity
  `F_tau = (tau+p)v == S^x - D v^x`, coming from two distinct derivations, is
  verified to 7.2e-16.
- **Relativistic characteristics**: the complete formula with transverse
  velocities, validated against the algebraic oracle `(v+-c_s)/(1+-v c_s)` to
  3.3e-16 in the case without transverse velocity, causality `|lambda|<1` over 1815 states.
  Explicit counter-example: at `vx=0.9, vt=0.3`, the naive `v+c_s = 1.4752` is
  **superluminal** whereas `lambda^+ = 0.9613`.
- **Global conservation** (periodic, 76 steps): `DSum D = 2.2e-16`,
  `DSum tau = 0.0`, `DSum S_x = 2.7e-15` - exact telescoping, a single face flux
  shared by the two adjacent cells.
- **Smooth convergence** (PLM-MC + SSPRK2): L1 = 1.49e-6 → 3.69e-7 → 8.55e-8
  → 2.03e-8 for nx = 50→400, **observed order 2.01 / 2.11 / 2.08**.
- **Independent EXACT Riemann oracle** (exact waves + a root on p*,
  no algebra shared with the numerical solver). Validated by the
  Rankine-Hugoniot relations (2.4e-11 at the strongest shock) AND by comparison with
  the literature: MM1 `p*=1.4477 v*=0.7140`, MM2 `p*=18.597 v*=0.9604`.
- **Shock tubes**: L1 decreasing with resolution on all 3 problems;
  PLM 5.5x more accurate than PCM (1.80e-1 → 3.25e-2).
- **Lorentz boost**: the scalars `rho`, `u` invariant (2.8e-15 / 6.9e-15),
  `u^mu u_mu = -1` to 1.1e-16, `p*` invariant under a boost of the problem (5.1e-15) and
  `v*` following the relativistic addition (2.2e-16).
- **Floors: 0 on ALL tests** (smooth and shock tubes), 0 recovery
  failures, 0 `coldAtMachinePrecision`. No test passes thanks to
  repairs.
- **HDF5 operational** (roadmap debt settled): writing + re-reading
  verified, exact round trip at 0.0.

> **Fifth pitfall - I reproduced exactly the S1-A3 error.**
> The check of the Rankine-Hugoniot relations normalised the residual by
> `|mom1|`. But at a strong shock, `mom = rho h W^2 v(v-Vs) + p` is the sum of two
> terms ~900 and ~1000 which compensate to give ~1: three digits
> lost by cancellation, and dividing by that tiny result amplified
> the rounding by a factor of ~1000 (8.3e-9 displayed).
> Decisive discriminating test: recomputing the check in `long double` changed
> **nothing** (8.27e-9 identical) - so the problem was not
> the arithmetic of the test but its NORMALISATION. Normalising by the scale
> of the terms actually summed: 8.3e-12. The rule "do not normalise by a
> quantity that collapses where the measurement is made" must be applied
> systematically, including when one believes one has already internalised it.

*Real bug found in the oracle*: the sign of the rarefaction branch was
inverted on BOTH wave families (`p*` came out at 1e8 instead of ~1.45).
Corrected by starting again from the Riemann invariants: left family `(u-c)`
implies `dv/dp < 0`, right family `(u+c)` implies `dv/dp > 0`. The agreement with the
published values of MM1/MM2 confirms the correction.

*Post-peer-review corrections of commit `c0e028c`* (5 points):
1. **Conservation contract on `U`.** `recoverPrimitives` systematically
   resynchronised `cons[i] = P->U`, injecting at every substage the rounding
   of a round trip into the EVOLVED variable. From now on `U` is rewritten only
   if `P` was **actually modified** by an explicit policy; backed by a
   `conservativeResyncs` counter. Tests D6/D7: **0 resynchronisations** on
   all healthy problems, `U` bit-for-bit intact.
   *Contract in case of a recovery failure*: an explicit `Abort` policy by
   default (the step is marked as failed, `solver.ok()` becomes false and
   `advanceTo` stops) - a failure on a clean SRHD problem signals a real
   defect; continuing on an old primitive would produce a plausible and wrong result.
   `FallbackToPrevious` remains available, explicitly
   labelled NON-CONSERVATIVE, for the future GRMHD use where a few failures in
   the jet region are inevitable.
2. **Oracle: the word "exact" is now justified.** The RK4 quadrature
   (fixed N=2000) was replaced by the **closed form**, obtained by
   analytically integrating the rarefaction invariant for a Γ-law - the derivation done
   in the code (`h = (Gamma-1)/(Gamma-1-c_s^2)` then `dp/(rho h c_s) = 2 dc_s/(Gamma-1-c_s^2)`,
   hence `(1+v)/(1-v) = [(1+v_K)/(1-v_K)] exp(2 sign [g(c_s)-g(c_K)])`).
   The quadrature is kept as an **independent cross-check**:
   it converges towards the closed form at **order 3.99** then plateaus at ~1e-15
   (machine precision), which establishes that the closed form IS the exact limit
   of the integration. The velocity guard is instrumented:
   **0 activations**.
3. **Complete HDF5 round trip**: re-reading of ALL the written datasets
   (`RHO, UU, U1, U2, U3, x`) + attributes (`t, gam, nx`) **and** of the
   provenance attributes (`bhsim_stage, metric, absent_fields`), which carry
   the information "this is not a complete iharm snapshot". Deviation **0.0**.
4. **Portable HDF5**: no user path anywhere in the repository any more.
   `find_package(HDF5)` first, then hints derived from the ENVIRONMENT
   (`CONDA_PREFIX`, directory of the `python` on the PATH), with the override
   `-DHDF5_ROOT=<prefix>` always possible. If HDF5 is absent, the target
   builds without the serialisation tests (`BHSIM_HAVE_HDF5` undefined,
   stubs that fail explicitly) rather than blocking the whole project.
5. **`reconstructionFallbacks` instrumented**, distinct from the ρ/u floors, the
   recovery failures and `coldAtMachinePrecision`. Displayed on the shock
   tubes: **0** everywhere - the figure comes from the instrumentation, not from an
   assertion.

*Post-peer-review corrections of commit `757cb7b`* (the `Abort` contract):
The review noted that the `Abort` policy **did not honour its contract**. Verified
on the code: (a) `step()` set `ok_ = false` but continued to the second
SSPRK2 stage and executed `t_ += dt`; (b) `computeRHS()` did not apply the
policy at all - it started again from `prim_[i]`, a **stale** primitive, hence
built fluxes on a non-recovered state, exactly what `Abort` claims
to forbid; (c) `initialize()` reset neither `ok_` nor the counters,
so that a solver that had failed contaminated the following test.

Corrections:
1. **A single policy point**: `recoverWithPolicy()`. Every U→P conversion
   of the solver goes through it - two variants of the contract can no longer exist.
2. **Transactional step**. `step()` photographs `(U, P)` on entry and
   **restores that exact pair** in case of abandonment. A rollback rather than a state
   half advanced, for three reasons: a partially updated state with
   `t_` unchanged corresponds to no physical time; the rollback makes
   the standard response possible (retry with a smaller `dt`); and it is the
   very semantics of "Abort" - the step happened, or it did not.
3. **`StepResult` returned** (`ok`, `failure`, `failedCell`, `failedStage`):
   the caller decides without inspecting the internal state.
4. **`initialize()` resets** `t_`, `ok_` and the counters.
5. **Complete conversion before any flux** in `computeRHS()`: under `Abort`,
   the failure interrupts before a single flux is built.

*Discriminating power of the new tests - measured, not postulated.* The old
behaviour was **temporarily reintroduced** and the suite rerun:
- `D8c`, `D8g` (advance of time) → **FAIL**, as expected.
- `D8d` ("state restored") → **passed anyway**. It tested nothing: an
  inadmissible conserved state injected before the step is rejected at stage 1,
  hence **before** any mutation of `cons_`; "the state is intact" is there true
  by accident. The test was renamed to say what it actually covers
  (early failure) and **no longer to claim** to test the rollback.
- Hence **`D8h`**, which injects a **fault** (and not a state) at **stage 2**,
  the only place where the rollback has an observable effect - stage 1 having already
  written into all the physical cells. That state is unreachable by state
  injection, since stage 1 would reject it: hence an explicit test
  seam `injectRecoveryFaultForTest(stage, cell)`, going through the
  **same** policy path as a real failure. `D8h` includes a
  counter-check (`D8h0`) proving that a healthy step does modify the state, without
  which "identical state" would be trivially true.
  Measurements: old code `max|dU| = 7.889e-04`, `max|dP| = 7.850e-04` → **FAIL**;
  current code `max|dU| = max|dP| = 0.000e+00` (**bit for bit** equality).

*Result of the forced failure paths*: `Abort` → step reported as failed, cause
`E <= |S|`, cell and stage reported, `t` unchanged, **0** non-conservative
resynchronisations, `advanceTo` returns **0 steps**. `FallbackToPrevious` → the step
continues, `recoveryFailures = 3` and `conservativeResyncs = 2` **counted**,
never silent.

---

### Pre-S4 hardening pass (after a Fable 5 red team on `baf73d8`)

**1. `KerrSchild::christoffel()` - silent failure (pre-S4 BLOCKER).**
The function filled Γ with zeros and returned `void`: the caller could
not distinguish "flat space" from "inversion impossible". Harmless at S1 (Γ
is only used there for tests), **dangerous at S4** where Γ will feed the GRHD
source terms - Γ = 0 would produce a plausible and wrong evolution there, with no symptom.
The signature became `[[nodiscard]] bool`, and the 5 call sites were audited and corrected.
In both geodesic integrators, a failure **interrupts** the integration:
continuing with Γ = 0 would give a flat-space straight line, hence perfectly
conserved invariants - a test that would pass for the wrong reason.
Tests H1a-H1e: valid point unchanged; ring singularity (r=0, θ=π/2),
r = NaN and r = infinity → **failure reported**; Γ reset to zero; failure path proved
reachable.

**2. Semantics of the diagnostics - two meanings, never mixed.**
`step()` restored U and P but not `FloorCounters`. Decision: the counters
describe the **accepted evolution**, so they are part of the transaction and
are restored with the state - that is the only semantics that makes an
assertion of the type "0 floors on this problem" verifiable. The information is not lost:
it goes into `rejectedTelemetry()`, **never cancelled**, which answers "why
did this step fail?". The two sets are disjoint by construction.
Test D11 (a fault at stage 2 **after** a real floor at stage 1) - with a
counter-check proving that the injection does produce that floor.
*First version of the test defective*: after a healthy step, all the densities
were already floored, so no floor triggered any more at the rejected step;
the check was verifying the wrong step. Corrected by the explicit injection of a
low-density cell. Discriminating power measured: without restoration of the
counters, **D8e2 and D11e fail**.

**3. Domain of the Riemann oracle - two defects, one of them unreported.**

*(a) Vacuum formation (reported).* An exact criterion derived from the Riemann invariant
already used by the rarefaction branch, hence consistent by construction:
`artanh(v_R) - artanh(v_L) >= g(c_L) + g(c_R)`, with
`g(c) = (2/sqrt(Gamma-1)) artanh(c/sqrt(Gamma-1))`. **Independent check**: when `c -> 0`,
`g(c) -> 2c/(Gamma-1)` and the criterion gives back `v_R - v_L >= 2(c_L+c_R)/(Gamma-1)`, the
classic condition of Toro section 4.6 - verified numerically (I1, deviation 8.3e-07).
Before the hardening the oracle returned `ok=true` with a **residual of ~1e-15** and a
`p*` two orders above the initial pressures for two states that
are **moving apart**. From now on `ok=false`, `VacuumFormed`. The threshold is sharp and
measured: `p*` decreases continuously down to **1.58e-12** at 0.99 v_crit.
The vacuum is **detected and rejected, not solved** - a complete vacuum solver remains
to be decided (proposal below).

*(b) Unsigned mass flux - a defect missed by the red team.* `shockBranch`
computed `j = sqrt[(p_2-p_1)/(h_1/rho_1 - h_2/rho_2)]`, hence the **modulus** of the proper
mass flux, and used it as such in the momentum jump relation. The sign of
the family never entered: the formula of the **right** wave was applied to
both. Consequence: **every two-shock problem was wrong**, with the appearance
of correctness. A convention-free detection oracle: a symmetric head-on
collision imposes `v* = 0` exactly - the oracle returned **`v* ~ +0.60`** with
a residual of 1e-16. Invisible until then because MM1/MM2 and Sod have a left
wave which is a **rarefaction**: the left shock branch was never
exercised. Fix: `js = sign j`. After the correction, the four symmetric
collisions give `v* = +0.000e+00` **exactly**, the shock branch is
symmetric **to the bit** (J3: 0.000e+00), and MM1/MM2 are **unchanged**.
Side effect: a **false negative** also disappears (a non-vacuum double
rarefaction `L=(1,1,-0.5)`, `R=(1,1,+0.5)`, which the oracle refused to solve).
A bracketing guard was added: a bound where the evaluation **failed** no longer
constitutes a sign change (the 1e300 sentinel manufactured a false
bracket).

**4. Convergence on an ACOUSTIC mode.** The existing smooth test transports a
**contact** mode (p and v uniform): it exercises neither the pressure nor the
acoustic coupling. A low-amplitude relativistic sound wave on a background at rest was
added, with a linearised solution derived on the spot. **Independence**:
`c_s = sqrt(Gamma p_0/(rho_0 h_0))` is written in the test, `characteristicSpeeds()` is
never the oracle of its own speed (their agreement is reported separately as a
plain diagnostic: deviation **0.00e+00**). Amplitude choice **justified, not
empirical**: the linearisation error grows as `A^2 k c_s t` (steepening),
the discretisation error as `A/N^2`; their ratio is `~A N^2`, hence `A = 1e-6`
for `N <= 256` - the asymptotic regime is indeed that of the discretisation.
Counter-check K1: the error against a **motionless** profile is 7000x
larger, so the wave really propagated at `c_s`.
Measured orders: **1.909 / 2.024 / 2.051**.

**5. Instrumented guards.** `characteristicSpeeds()` now counts its
four clamps (`cs2Clamped`, `discNegative`, `denomDegenerate`, `lambdaClamped`).
They remain in place as release protection, but one can now
**demonstrate** - and not assert - that they never act in validation:
**0 / 0 / 0 / 0** over the whole S3 suite, and 0 for the rarefaction clamp of
the oracle.

**6. Domain of the Kerr parameters.** `horizonOuter/Inner` applied
`d > 0 ? d : 0`, silently transforming a **naked singularity** (|a| > M)
into an extremal case - that is, returning a horizon that does not exist.
Explicit domain: `M > 0` and `|a| <= M`. The **extremal case |a| = M remains supported**
(`r+ = r- = M` exactly, verified). The form to prefer is `horizons(rPlus, rMinus)`
which returns a status; the convenience forms return **NaN** outside the domain -
a sentinel that propagates, rather than a plausible value. Analytic
verification `r+ + r- = 2M` and `r+ r- = a^2`.

**7. `initialize()` also resets** `rejected_`, `faultStage_`,
`faultCell_`, `curStage_`: "a brand-new simulation" is literally true.

*Non-regression*: S0/S1 24, S1 consolidation 12, S2 20 (145,036 cases), S3 91 -
**147 assertions, 0 failures**. Ray tracer 640x360: Carter drift
**1.95819e-07**, bit-identical to `baf73d8`.

*Pending decision - vacuum solver.* Implementing the vacuum solution is
feasible and well sourced (left rarefaction down to p=0, vacuum region, right
rarefaction; no contact discontinuity) but it is not a simple
extension: the sampling changes structure. **Deliberately not
implemented** - to be decided before S4 depending on whether the GRHD tests will need it.

---

*Assumed and documented weaknesses*:
- HLLE is **diffusive on contact discontinuities** (no intermediate
  wave) - visible on the shock tubes, a deliberate baseline choice.
  HLLC will be added without touching the rest (the interface is provided for).
- MM3 (with an initial velocity) has markedly higher L1 norms: the contact
  there is badly resolved by HLLE, and the solution contains a fine structure that
  800 cells do not capture.
- The HDF5 writer is **1D and minimal**; absent fields documented as such
  (`B1..B3`, metric/FMKS/spin), with the attribute `bhsim_stage="S3-SRHD-flat"` so
  that a reader never confuses it with a GRMHD snapshot.
- A positivity guard exists in the RECONSTRUCTION (a local fallback to
  1st order if the extrapolation makes ρ or u negative) - that is a decision of
  the reconstruction block, distinct from the physical floors, and it did not
  trigger on any test.

**S3 - SRHD solver in flat space + shock tubes - specification**
PLM reconstruction (minmod/MC), HLL Riemann solver, SSP RK2/RK3
integrator. Pure hydrodynamics, flat metric.
*Tests*: relativistic Riemann problems of **Marti & Muller 1994**
(exact analytic solution - NOT Komissarov, which is magnetised).
*Architecture point*: write the solver **agnostic of the metric**
from here on (flat space = one choice of metric among others). Otherwise the
SRMHD tests of S5 will require a second code path.
*Floors*: minimal positivity floors (ρ, p > 0) will appear
naturally from this stage in strong rarefactions. That is normal and
inevitable - S6 remains the *systematic* block, not the first floor.

**S4 - TWO HYDRODYNAMIC CRITERIA VALIDATED ON CPU (2026-11-24) - GRHD in Kerr-Schild, no B field**

- **Bondi-Michel validated in spherical symmetry** on Schwarzschild in
  ingoing Kerr-Schild. The CTest target evolves the transsonic accretion
  through the horizon up to `t = 500 M`, that is 4.39 fluid crossing
  times. At 512 cells, relative L1 errors of `rho, p, u^r` of
  `1.54e-5 / 2.62e-5 / 4.26e-6` and a maximum rate error of `4.20e-4`
  over all the cells. The five measurements converge at orders 1.86 to
  1.98 over 128 → 256 → 512 cells. Removing one contribution from the
  momentum source raises the rate error to 5.79 % at 256 cells.
  [Conventions, results and commands](S4_BONDI_MICHEL.md)
- **Fishbone-Moncrief torus validated in axisymmetry** around Kerr at
  `a/M = 0.9375`. The density and pressure errors decrease in the core and
  near the surface over three grids. At 120x72, after one orbit, the density
  drift is 0.36 % in the core and 0.99 % in the surface layer. At
  80x48, it reaches 1.27 % and 2.68 % respectively after four orbits.
  A 10 % reduction of the radial centrifugal term raises the density error
  in the core to 68 % in one orbit. The measurements cover a torus surrounded by a
  numerical atmosphere in a domain exterior to the axes and to the horizon.
  The thermal corrections touch the dilute layer. The HDF5 export
  of curved states remains open.
  [Protocol, floors, figure and CPU commands](S4_FISHBONE_MONCRIEF.md)

**S5 - Complete addition of magnetism (SRMHD → GRMHD)**
Four distinct sub-blocks:
1. GRMHD variables (adding `B^i` to the primitives, and the Maxwell term to the
   energy-momentum tensor).
2. **Magnetised inversion** `U->P` - the hard block (Noble et al. 2006).
   *Test*: round trip at **high magnetisation** AND high Lorentz
   factor (this is where that test belongs, not at S2).
3. Induction equation + **constrained transport** FLUX-CT (Toth 2000).
   *Test*: `div B` stays at the level of machine precision over thousands
   of steps. A non-negotiable invariant, monitored permanently.
4. *Ensemble tests*: the **SRMHD shock tube suite of Komissarov** (in
   flat space - free if S3 is properly metric-agnostic).

**State verified on CPU on 24 November 2026.** The four sub-blocks pass.
The independent table of 900 states reaches σ=4.9x10^7 at W~70. The maximum error
of the primitives is 1.97e-7. Switching off FLUX-CT raises the discrete divergence from
2.00e-14 to 6.27e-2 in 2,048 steps. The oblique translation converges at orders
2.23 and 2.13. The tubes use the corrected states of Komissarov and several
published plateaux. The compound wave keeps a validation by self-convergence.
The magnetised Schwarzschild equilibrium evolves over three grids and the tensor
projection in Kerr is tested on both sides of the horizon.
[Oracles, thresholds, limits and commands](S5_S7_VALIDATION.md)

**S6 - Floors, ceilings, boundary conditions (systematic treatment)**
Density/internal energy floors, magnetisation σ ceiling and Lorentz
factor ceiling; free outflow in r, polar axis, periodicity in φ.
This is not physics but it is **indispensable**: without it, NaNs are
guaranteed in the jet/funnel region. Every code in the field has them.
*Diagnostic*: floor activation counters - a floor that
triggers massively signals a physical problem upstream.

**State verified on CPU.** The four limits are exercised, with counters and a
budget of the corrections. The axisymmetric domain covers the axes and the excision.
The periodic joint in φ separately passes a transport on a Kerr ring
during 1.25 turns. The L1 density error goes from 7.29e-3 to 2.15e-3 then
6.09e-4 over 48, 96 and 192 cells. The global 3D domain with CT and
pole crossing by non-axisymmetric modes remains open.
[Boundary and recovery tests](S5_S7_VALIDATION.md)

**S7 - Magnetised torus + MRI, then community validation**
Fishbone-Moncrief torus + weak poloidal loop → MRI turbulence.
*Tests*:
- **Linear growth rate of the MRI against the analytic prediction**
  (quantitative, not visual).
- Then the metrics of **Porth et al. 2019** (comparison of 9 codes:
  Athena++, BHAC, iharm3D, KORAL, H-AMR...): accretion rate, magnetic
  flux at the horizon, time series. The highest validation standard
  accessible.

**S7 in progress.** The Kerr torus with a poloidal loop evolves on CPU up to
T/8 at 48x32, 96x64 and 192x128. At 96x64, the thermal input is
8.83e-7 M₀ c². The interventions are distributed between the surface and
the atmosphere. The core counts zero local interventions. Doubling the energy of
each repair nevertheless changes its density by 2.90e-5 in relative norm.
At half an orbit on that grid, the core keeps zero direct thermal deposit,
its field differs by 1.42 % between the two policies and the atmospheric
density by 21.8 %.
The median Q_θ reaches 1.68 on the finest grid. The MRI rate measured in
a local periodic column reaches 0.74925 Ω against 0.75 Ω analytically.

**S7 criterion A is declared valid on the domain r ∈ [10, 44], on 30 November
2026, on three admissible grids, nt=318, 424 and 530.** It was first measured on
r ∈ [10, 26], where the pre-declared rate threshold was met at nt=424 while the
target still returned `fail` on the outer band's residual guard. That failure
was diagnosed as the outer radial boundary, and the diagnosis was confirmed by
moving the boundary to r = 44. The [10, 26] grid is kept as the counter-test
that must fail, and it still fails. The β~100 loop undergoes its own field, hence its wavelength, hence its
cost. `grmhd_s7_mri_torus` chooses both: a vertical field in a radial band
built from a potential, normalised so that K/Ω = k v_A/Ω is constant over the
band, and a seed equal to the exact eigenvector of the local channel mode. This
derivation of the eigenvector gives s = 0.75 Ω and dv_φ/dv_r = 1 exactly in
the parameters of the already validated local column, and the four components
actually written on the mesh reproduce the eigenvector to 4e-8 on
the velocities and 1.3e-3 on the fields.

Two methodological choices imposed themselves. Adding a vertical field to a
Fishbone-Moncrief equilibrium leaves a magnetic pressure gradient in
1/β: the torus responds with dv ~ 8e-4, that is 250 times the usable seed, and that
is not an exponential. The measurement therefore goes through **paired runs**,
an unseeded twin evolved with the same timesteps, which is subtracted
cell by cell. And since Ω varies by 12 % over two mass units
in radius, the fit is done **ring by ring**: a wide band mixes
different rates and its late slope drifts towards the fastest ring.

| Band | 19.5 / 16.1 / 13.6 cells per λ | 39.0 / 32.1 / 27.3 | 58.5 / 48.2 / 40.9 | 78.0 / 64.2 / 54.6 |
|---|---:|---:|---:|---:|
| r = 13 to 15 | 0.8325 | 1.0376 | 1.0525 | **1.0594** |
| r = 16 to 18 | not measurable | 0.7022 | 0.8473 | **0.8919** |
| r = 19 to 21 | no growth | not measurable | 0.2748 | **0.3984** |

Median ratio s_measured/s_predicted, grids 64x106 to 64x424, 300 M of evolution.
The threshold had been fixed before measurement at 0.15 on the middle band at the
finest grid. At nt=318 it returned 0.1527, that is 0.003 too much; **at nt=424 it
returns 0.1081 and the threshold is met**, without the threshold or the band having been
touched, and on a fourth grid already named at commit `ed9239c` before
it was computed. **The target nevertheless returns `fail`**, on a distinct and
also pre-declared guard: the maximum logarithmic residual of each band must
stay under 0.25, and the outer band gives 0.4166. S7 is not declared
validated, and the obstacle has changed in nature.

Still on [10, 26], the inner band gives a 5.9 % deviation from the local dispersion relation
evaluated on the rotation law of the torus, residuals 0.033 to 0.082. It is no longer
announced as converged: it is still drifting by +0.7 % at the last
refinement. The middle one is 10.8 % **below** the prediction when the inner one is
5.9 % **above**: the announced error budget, v_φ² and 1/kH, bounds both
in modulus but predicts no sign.

Vertical resolution is not the only control variable: at nt=424 the
outer band has 54.6 cells per wavelength, more than the inner band
at nt=212 where it already returned 1.0376, and it stays at 0.398. The
second variable is the elapsed time in Ω⁻¹, which is 5.4 inside and 2.9
outside. The two runs that were to prove it directly both fail
on the same inner radial boundary, placed outside the horizon at r = 10: `--time 600`
**aborts at t = 572.9 M**, and `--time 540` completes but leaves the linear
regime, with 266,660 floors in the core against zero at 300 M. The default
setup holds 300 M and degrades between 300 and 460 M; any longer
measurement requires `--rin 1.2`, with nr=172 so as not to degrade dr in the process.
That second variable turned out not to be the one: on [10, 44] the outer band
recovers at the **same** elapsed time in Ω⁻¹, so what was missing was not growth
time but an outer boundary far enough away.

**The same measurement on r ∈ [10, 44], dr unchanged at 0.25 so nr=136.** Only
the outer boundary moves. At strictly equal mesh the outer band goes from
0.2748 to 0.8818 at nt=318, and its maximum logarithmic residual now falls at
every refinement instead of rising.

| Band | 58.5 / 48.2 / 40.9 cells per λ | 78.0 / 64.2 / 54.6 | 97.5 / 80.3 / 68.2 |
|---|---:|---:|---:|
| r = 13 to 15 | 1.0481 | 1.0530 | **1.0558** |
| r = 16 to 18 | 0.9543 | 0.9729 | **0.98156** |
| r = 19 to 21 | 0.8818 | 0.9339 | **0.9591** |

Median ratio s_measured/s_predicted, grids 136x318, 136x424 and 136x530, 300 M
of evolution. The declared gate, the deviation of the middle band from 1 at the
finest grid, reads **0.0184 against 0.15**, and every guard holds at nt=530:
residuals 0.0647 / 0.0750 / 0.1406 against 0.25, `missing` = 0 in the three
bands, relative ∇·B of 6.33e-13 against 1e-12, zero floors, zero repairs and
zero ceilings in the core. The declared grid nt=212 was **excluded** by the
residual guard, 0.2697, and the guard was not relaxed to recover it; the
sequence was extended upwards to nt=530 instead, declared with its full reading
rule before it was launched. The three-point fit returns an observed order
p = 2.002 and a limit A = 0.9969, inside a window 0.0046 wide written down in
advance — a confirmation and not a measurement, three points fixing three
parameters. **The inner band is not resolution-converged**: its deviation grows
at every refinement, 0.0480, 0.0530, 0.0558, and the same pattern appears on
both domains. Criterion A is declared on the pre-declared band r = 16 to 18 and
no further.

Counter-tests: beyond the cutoff √(2q)Ω, at K/Ω = 2.4, the maximum gain is
**exactly 1.000** in all three bands; with a zero field, 1.005; and dividing the
seed by ten changes the rate by 7e-4 Ω for a threshold of 0.02 Ω. Budgets closed,
on the four grids, to 2.6e-15 at most on the mass and 1.4e-16 at most on
the energy, zero floors in the core, zero density floors and zero Lorentz
or magnetisation ceilings. The `density` counter of `MHDLimits.cpp` is a
floor at 1e-9, not a ceiling.

Still open: the inner band's resolution drift and the disturbance launched
from inside r ≤ 12, the monotone drift inside the outer band, the absence of any
guard on the spread of the ratios inside a band,
the full relativistic dispersion relation in the comoving frame, the
diagnostics at the horizon and the Porth series, the HDF5 export of curved
states, and 3D without which sustained turbulence is forbidden by
Cowling.
[Masks, regional budgets, sensitivity, resolution and criterion A](S5_S7_VALIDATION.md)

### 2D first, but 3D mandatory eventually

Develop and validate in **2D axisymmetry** (far cheaper, most
of the tests work). But a fundamental physical limit: **Cowling's
anti-dynamo theorem** forbids sustaining MRI turbulence in
axisymmetry - it necessarily decays. 2D serves for development and
validation; sustained turbulence requires 3D. Not to be confused
with a bug on the day the 2D turbulence dies out: that is expected.

### When do snapshots become usable by blackholesim?

- **After S4**: GR hydrodynamic snapshots (density, velocity) **without a B field** -
  already usable by the current thermal/Planck path of the rendering.
- **After S5-S7**: magnetised snapshots → real synchrotron and
  polarisation.

Writing the HDF5 format from S0 onwards also makes it possible to connect blackholesim
very early to intermediate data, if only to check the consistency
visually.

---

## The anti-"it runs but the physics is wrong" protocol

The real risk is not the crash - it is a code that produces a plausible
and wrong image. Rules:

1. **No block advances without passing its test.** No "we will see
   later", that is how one accumulates bugs that compensate each other.
2. **Analytic solutions wherever they exist**: Bondi/Michel, MRI growth
   rate, shock tubes. These are truths independent of the
   code, not self-confirmations.
3. **Invariants monitored permanently at runtime** - exactly like
   the verification of Carter's constant already present in the ray
   tracer (a good in-house precedent): conservation of mass/energy/angular
   momentum, `div B`, floor activation counters (a floor that
   triggers massively signals a physical problem upstream).
4. **Convergence tests**: on refining the grid, the error must decrease
   at the expected order. A bug often goes unnoticed at a single resolution.
5. **"What is stationary must stay stationary"** - the most sensitive bug
   detector of the lot.
6. **Comparison with published results** on the same problem (Porth 2019).
7. **Never accept visual plausibility as validation.** "It
   looks like a black hole" proves nothing. This session has already produced
   two real physical bugs (double counting of the g⁴ beaming, CUDA
   luminance calibration) which gave perfectly plausible images.

---

## Real scale of the undertaking (honestly)

iharm3D is ~10,000 lines of C; a minimal but correct 2D GRMHD solver
represents several thousand lines **plus** most of the time spent in
validation. Count in **months** of part-time work, not in weeks.
The difficulty is not writing the equations - it is obtaining a scheme that is
stable (U→P inversion, floors, CT) and proving that it is right.

It is an assumed objective (challenge + adaptability), not the shortest
path to beautiful images: axes 1-4 with public snapshots give a
much better result/effort ratio in the short term. Both tracks
advance in parallel, precisely for that reason.

---

## Verified references

- Porth et al. 2019, *EHT GRMHD Code Comparison Project* - https://arxiv.org/abs/1904.04923
- Noble et al. 2006 (U→P inversion) - the standard reference of the field
- Toth 2000 (constrained transport / FLUX-CT)
- Komissarov (SRMHD shock tube suite)
- Athena++ - https://arxiv.org/pdf/2005.06651 (BSD-3)
- KHARMA - https://github.com/AFD-Illinois/kharma (BSD-3)
- iharm3D - https://github.com/AFD-Illinois/iharm3d
- BHAC - https://bhac.science (GPL v3)
- Pandya et al. 2016 (synchrotron) - https://arxiv.org/abs/1602.08749
- ipole - https://github.com/AFD-Illinois/ipole (BSD-3)
- EHT polarised code comparison - https://arxiv.org/html/2303.12004
