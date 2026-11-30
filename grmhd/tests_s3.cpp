// -----------------------------------------------------------------------------
// S3 - Validation of the 1D SRHD solver in flat space.
//
// A deliberate order: each brick is tested ALONE before being composed, so
// that a failure points to a single culprit.
//   A. physical fluxes       (before any reconstruction/evolution)
//   B. characteristic speeds
//   C. HLLE in isolation
//   D. discrete global conservation
//   E. convergence on a SMOOTH solution (before the shocks)
//   F. shock tubes vs the EXACT Riemann oracle
//   G. invariance under a Lorentz boost
//   H. HDF5 (write + read back)
// -----------------------------------------------------------------------------
#include "Solver1D.hpp"
#include "Riemann.hpp"
#include "Flux.hpp"
#include "ExactRiemannSRHD.hpp"
#include "Hdf5Writer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

using namespace grmhd;

namespace {

int g_failures = 0;
int g_tests = 0;

void report(const char* name, double err, double tol) {
    const bool ok = (err <= tol) && std::isfinite(err);
    ++g_tests;
    std::printf("  [%s] %-52s  err = %.3e  (tol %.1e)\n",
                ok ? "OK  " : "FAIL", name, err, tol);
    if (!ok) ++g_failures;
}
void reportBool(const char* name, bool ok, const char* detail = "") {
    ++g_tests;
    std::printf("  [%s] %-52s  %s\n", ok ? "OK  " : "FAIL", name, detail);
    if (!ok) ++g_failures;
}

PrimitiveState mkPrim(double rho, double u, double vx, double vy = 0.0, double vz = 0.0) {
    PrimitiveState P; P.rho = rho; P.u = u;
    const double v2 = vx*vx + vy*vy + vz*vz;
    const double W = 1.0 / std::sqrt(1.0 - v2);
    P.utilde[0] = W * vx; P.utilde[1] = W * vy; P.utilde[2] = W * vz;
    return P;
}

// =============================================================================
//  A - PHYSICAL FLUXES (tested BEFORE reconstruction and Riemann)
// =============================================================================
void testPhysicalFlux() {
    const IdealGasEOS eos(5.0 / 3.0);

    // A1 - fluid at rest: only F_{S_x} = p must be non-zero.
    {
        const PrimitiveState P = mkPrim(2.0, 1.5, 0.0);
        const FluidVars f = makeFluidVars(P, eos);
        const ConservedState U = primitiveToConserved(P, eos);
        double F[5]; physicalFlux(f, U, 0, F);
        const double p = eos.pressure(P.rho, P.u);
        double worst = 0.0;
        worst = std::max(worst, std::fabs(F[0]));            // no mass flux
        worst = std::max(worst, std::fabs(F[1] - p) / p);    // = pressure
        worst = std::max(worst, std::fabs(F[2]));
        worst = std::max(worst, std::fabs(F[3]));
        worst = std::max(worst, std::fabs(F[4]));            // no energy flux
        report("A1 fluid at rest: F = (0, p, 0, 0, 0)", worst, 1e-15);
    }

    // A2 - uniform advection: the mass flux must equal exactly D·v.
    {
        double worst = 0.0;
        for (double v : {0.1, 0.5, 0.9, 0.99}) {
            const PrimitiveState P = mkPrim(1.3, 0.7, v);
            const FluidVars f = makeFluidVars(P, eos);
            const ConservedState U = primitiveToConserved(P, eos);
            double F[5]; physicalFlux(f, U, 0, F);
            worst = std::max(worst, std::fabs(F[0] - U.D * v) / std::fabs(U.D * v));
        }
        report("A2 advection: F_D = D v exactly", worst, 1e-15);
    }

    // A3 - transverse momentum: F_{S_y} = S_y v^x (no off-diagonal pressure
    // term) and S_y is indeed transported.
    {
        double worst = 0.0;
        for (double vy : {0.0, 0.3, 0.6}) {
            const PrimitiveState P = mkPrim(1.0, 1.0, 0.4, vy);
            const FluidVars f = makeFluidVars(P, eos);
            const ConservedState U = primitiveToConserved(P, eos);
            double F[5]; physicalFlux(f, U, 0, F);
            const double expect = U.S[1] * f.v[0];
            const double sc = std::max(std::fabs(expect), 1e-30);
            worst = std::max(worst, std::fabs(F[2] - expect) / sc);
        }
        report("A3 transverse: F_{S_y} = S_y v^x (no off-diagonal p)", worst, 1e-15);
    }

    // A4 - INDEPENDENT FLUX IDENTITY: F_tau = S^x - D v^x must equal
    // (tau + p) v^x. The two writings come from different derivations (see the
    // header of Flux.hpp): their agreement validates the derivation.
    {
        double worst = 0.0;
        for (double v : {0.05, 0.5, 0.95}) {
            for (double uu : {0.01, 1.0, 100.0}) {
                const PrimitiveState P = mkPrim(1.0, uu, v);
                const FluidVars f = makeFluidVars(P, eos);
                const ConservedState U = primitiveToConserved(P, eos);
                double F[5]; physicalFlux(f, U, 0, F);
                const double alt = U.S[0] - U.D * f.v[0];
                worst = std::max(worst, std::fabs(F[4] - alt) / std::max(std::fabs(alt), 1e-30));
            }
        }
        report("A4 identity F_tau: (tau+p)v == S^x - D v^x", worst, 1e-13);
    }

    // A5 — Newtonian limit: F_{S_x} -> rho v² + p  when v << 1.
    {
        std::printf("       Newtonian limit of the momentum flux:\n");
        double worstRatio = 0.0;
        for (double v : {1e-3, 1e-2, 1e-1}) {
            const PrimitiveState P = mkPrim(1.0, 1e-4, v);
            const FluidVars f = makeFluidVars(P, eos);
            const ConservedState U = primitiveToConserved(P, eos);
            double F[5]; physicalFlux(f, U, 0, F);
            const double p = eos.pressure(P.rho, P.u);
            const double newton = P.rho * v * v + p;
            const double rel = std::fabs(F[1] - newton) / newton;
            std::printf("         v = %-8.0e  F_Sx = %.8e  newtonian = %.8e  discrepancy/v^2 = %.3f\n",
                        v, F[1], newton, rel / (v * v));
            worstRatio = std::max(worstRatio, rel / (v * v));
        }
        report("A5 Newtonian limit: discrepancy of order v^2 (bounded ratio)", worstRatio, 50.0);
    }
}

// =============================================================================
//  B - CHARACTERISTIC SPEEDS
// =============================================================================
void testCharacteristics() {
    const IdealGasEOS eos(4.0 / 3.0);

    // B1 — limit v -> 0: lambda_pm -> ± c_s.
    {
        double worst = 0.0;
        for (double uu : {0.1, 1.0, 10.0}) {
            const PrimitiveState P = mkPrim(1.0, uu, 0.0);
            const FluidVars f = makeFluidVars(P, eos);
            const SignalSpeeds s = characteristicSpeeds(f, 0);
            const double cs = std::sqrt(f.cs2);
            worst = std::max(worst, std::fabs(s.lambdaPlus - cs) / cs);
            worst = std::max(worst, std::fabs(s.lambdaMinus + cs) / cs);
        }
        report("B1 v->0: lambda_pm = +/- c_s", worst, 1e-14);
    }

    // B2 - limit c_s -> 0 (cold fluid): pure advection with the fluid.
    {
        double worst = 0.0;
        for (double v : {0.0, 0.3, 0.9}) {
            PrimitiveState P = mkPrim(1.0, 0.0, v);   // u = 0 => c_s = 0
            const FluidVars f = makeFluidVars(P, eos);
            const SignalSpeeds s = characteristicSpeeds(f, 0);
            worst = std::max(worst, std::fabs(s.lambdaPlus - v));
            worst = std::max(worst, std::fabs(s.lambdaMinus - v));
            worst = std::max(worst, std::fabs(s.lambda0 - v));
        }
        report("B2 c_s->0: pure advection (lambda = v)", worst, 1e-15);
    }

    // B3 - INDEPENDENT IDENTITY: with no transverse velocity, the general
    // formula must reduce EXACTLY to the relativistic addition of velocities
    // (v +/- c_s)/(1 +/- v c_s). That is a distinct algebraic oracle.
    {
        double worst = 0.0;
        for (double v : {-0.95, -0.5, 0.0, 0.3, 0.7, 0.99}) {
            for (double uu : {0.01, 1.0, 50.0}) {
                const PrimitiveState P = mkPrim(1.0, uu, v);
                const FluidVars f = makeFluidVars(P, eos);
                const SignalSpeeds s = characteristicSpeeds(f, 0);
                const double cs = std::sqrt(f.cs2);
                const double refP = (v + cs) / (1.0 + v * cs);
                const double refM = (v - cs) / (1.0 - v * cs);
                worst = std::max(worst, std::fabs(s.lambdaPlus - refP));
                worst = std::max(worst, std::fabs(s.lambdaMinus - refM));
            }
        }
        report("B3 no transverse == relativistic addition (algebraic oracle)", worst, 1e-13);
    }

    // B4 - CAUSALITY: |lambda| < 1 over a wide sweep WITH a transverse
    // component. This is where "v +/- c_s" would fail grossly.
    {
        double worstAbs = 0.0;
        int n = 0;
        for (double vx = -0.95; vx <= 0.95; vx += 0.05) {
            for (double vt = 0.0; vt <= 0.9; vt += 0.05) {
                if (vx * vx + vt * vt >= 0.999) continue;
                for (double uu : {0.01, 1.0, 100.0}) {
                    const PrimitiveState P = mkPrim(1.0, uu, vx, vt);
                    const FluidVars f = makeFluidVars(P, eos);
                    const SignalSpeeds s = characteristicSpeeds(f, 0);
                    worstAbs = std::max(worstAbs, std::max(std::fabs(s.lambdaPlus),
                                                            std::fabs(s.lambdaMinus)));
                    ++n;
                }
            }
        }
        std::printf("       causality verified on %d states (with transverse velocity)\n", n);
        reportBool("B4 |lambda| < 1 everywhere (causality)", worstAbs < 1.0);

        // Explicit counter-example: shows that v+c_s would violate causality.
        const PrimitiveState P = mkPrim(1.0, 100.0, 0.9, 0.3);
        const FluidVars f = makeFluidVars(P, eos);
        const SignalSpeeds s = characteristicSpeeds(f, 0);
        const double naive = f.v[0] + std::sqrt(f.cs2);
        std::printf("       counter-example (vx=0.9, vt=0.3, c_s=%.4f):\n"
                    "         naive v+c_s = %.4f  %s   |  correct lambda+ = %.4f\n",
                    std::sqrt(f.cs2), naive,
                    (naive >= 1.0 ? "(SUPERLUMINAL!)" : "(subluminal but wrong)"),
                    s.lambdaPlus);
    }
}

// =============================================================================
//  C - HLLE IN ISOLATION
// =============================================================================
void testHLLE() {
    const IdealGasEOS eos(5.0 / 3.0);

    // C1 - consistency: left == right => numerical flux == physical flux.
    {
        double worst = 0.0;
        for (double v : {-0.8, -0.2, 0.0, 0.4, 0.9}) {
            const PrimitiveState P = mkPrim(1.7, 2.3, v, 0.2);
            RiemannInput in;
            in.fL = in.fR = makeFluidVars(P, eos);
            in.uL = in.uR = primitiveToConserved(P, eos);
            double Fn[5], Fp[5];
            hlleFlux(in, 0, Fn);
            physicalFlux(in.fL, in.uL, 0, Fp);
            for (int k = 0; k < 5; ++k) {
                const double sc = std::max(std::fabs(Fp[k]), 1e-30);
                worst = std::max(worst, std::fabs(Fn[k] - Fp[k]) / sc);
            }
        }
        report("C1 consistency: F_HLLE(U,U) == F_phys(U)", worst, 1e-15);
    }

    // C2 - supersonic: if every wave travels towards +x, the flux is exactly
    // the LEFT upwind flux (and symmetrically).
    {
        const PrimitiveState PL = mkPrim(1.0, 0.01, 0.99);
        const PrimitiveState PR = mkPrim(1.2, 0.01, 0.98);
        RiemannInput in;
        in.fL = makeFluidVars(PL, eos); in.fR = makeFluidVars(PR, eos);
        in.uL = primitiveToConserved(PL, eos); in.uR = primitiveToConserved(PR, eos);
        double Fn[5], Fp[5];
        hlleFlux(in, 0, Fn);
        physicalFlux(in.fL, in.uL, 0, Fp);
        double worst = 0.0;
        for (int k = 0; k < 5; ++k)
            worst = std::max(worst, std::fabs(Fn[k] - Fp[k]) / std::max(std::fabs(Fp[k]), 1e-30));
        report("C2 supersonic to the right: flux = exact left upwind", worst, 1e-15);
    }

    // C3 - symmetry: swapping left/right and the sign of v must change the
    // sign of the mass/energy fluxes and keep that of the momentum flux.
    {
        const PrimitiveState PL = mkPrim(1.0, 1.0,  0.3);
        const PrimitiveState PR = mkPrim(0.5, 0.4, -0.2);
        RiemannInput a, b;
        a.fL = makeFluidVars(PL, eos); a.fR = makeFluidVars(PR, eos);
        a.uL = primitiveToConserved(PL, eos); a.uR = primitiveToConserved(PR, eos);
        // Mirror state: we swap L<->R and reverse the velocities.
        const PrimitiveState mL = mkPrim(0.5, 0.4,  0.2);
        const PrimitiveState mR = mkPrim(1.0, 1.0, -0.3);
        b.fL = makeFluidVars(mL, eos); b.fR = makeFluidVars(mR, eos);
        b.uL = primitiveToConserved(mL, eos); b.uR = primitiveToConserved(mR, eos);
        double Fa[5], Fb[5];
        hlleFlux(a, 0, Fa); hlleFlux(b, 0, Fb);
        double worst = 0.0;
        worst = std::max(worst, std::fabs(Fa[0] + Fb[0]) / std::max(std::fabs(Fa[0]), 1e-30));
        worst = std::max(worst, std::fabs(Fa[1] - Fb[1]) / std::max(std::fabs(Fa[1]), 1e-30));
        worst = std::max(worst, std::fabs(Fa[4] + Fb[4]) / std::max(std::fabs(Fa[4]), 1e-30));
        report("C3 mirror symmetry of the fluxes", worst, 1e-13);
    }

    // C4 - finiteness over extreme regimes.
    {
        bool allFinite = true;
        for (double v : {0.999, -0.999}) {
            for (double uu : {1e-8, 1e6}) {
                const PrimitiveState PL = mkPrim(1e-4, uu, v);
                const PrimitiveState PR = mkPrim(1e4, uu * 1e-3, -v);
                RiemannInput in;
                in.fL = makeFluidVars(PL, eos); in.fR = makeFluidVars(PR, eos);
                in.uL = primitiveToConserved(PL, eos); in.uR = primitiveToConserved(PR, eos);
                double F[5]; hlleFlux(in, 0, F);
                for (int k = 0; k < 5; ++k) if (!std::isfinite(F[k])) allFinite = false;
            }
        }
        reportBool("C4 finite flux in extreme relativistic regimes", allFinite);
    }
}

// =============================================================================
//  D - DISCRETE GLOBAL CONSERVATION
// =============================================================================
// A test designed to FAIL if two adjacent cells did not use exactly the same
// face flux: on a periodic domain, the sum of the conserved variables must
// telescope up to rounding.
void testGlobalConservation() {
    Solver1DConfig cfg;
    cfg.nx = 128; cfg.xmin = 0.0; cfg.xmax = 1.0;
    cfg.cfl = 0.4; cfg.gamma = 5.0 / 3.0;
    cfg.recon = Reconstruction::PLM_MC;
    cfg.bc = BoundaryCondition::Periodic;
    cfg.floors.enabled = true;

    Solver1D s(cfg);
    s.initialize([](double x) {
        // A smooth but strongly non-trivial profile (gradients of rho, u, v).
        const double rho = 1.0 + 0.5 * std::sin(2.0 * M_PI * x);
        const double u   = 1.0 + 0.3 * std::cos(4.0 * M_PI * x);
        const double v   = 0.2 * std::sin(2.0 * M_PI * x);
        return mkPrim(rho, u, v);
    });

    double D0, S0[3], T0;
    s.globalSums(D0, S0, T0);
    const int nsteps = s.advanceTo(0.3);
    double D1, S1[3], T1;
    s.globalSums(D1, S1, T1);

    const double eD = std::fabs(D1 - D0) / std::fabs(D0);
    const double eS = std::fabs(S1[0] - S0[0]) / std::max(std::fabs(S0[0]), 1e-30);
    const double eT = std::fabs(T1 - T0) / std::fabs(T0);
    std::printf("       periodic domain, %d steps: dSum(D)=%.3e dSum(Sx)=%.3e dSum(tau)=%.3e\n",
                nsteps, eD, eS, eT);
    std::printf("       floors: rho=%lld u=%lld | coldAtMachinePrec=%lld | recoveryFail=%lld\n",
                s.counters().rhoFloored, s.counters().uFloored,
                s.counters().coldAtMachinePrecision, s.counters().recoveryFailures);

    report("D1 conservation of sum(D) (periodic)", eD, 1e-12);
    report("D2 conservation of sum(tau) (periodic)", eT, 1e-12);
    reportBool("D3 no floor needed on a smooth problem",
               s.counters().totalFloors() == 0);
    reportBool("D4 no recovery failure", s.counters().recoveryFailures == 0);
    reportBool("D5 no reconstruction fallback (instrumented)",
               s.counters().reconstructionFallbacks == 0);
    reportBool("D6 no U<-P resynchronisation (the scheme stays conservative)",
               s.counters().conservativeResyncs == 0);
    std::printf("       reconstructionFallbacks=%lld  conservativeResyncs=%lld\n",
                s.counters().reconstructionFallbacks, s.counters().conservativeResyncs);
}

// D7 - CONSERVATION CONTRACT: a normal recovery must NOT touch U.
// A discriminating test: we compare U bitwise before/after a call to the
// primitive recovery. Any P->U resynchronisation would inject the rounding
// error of the round trip and would make this test fail.
void testConservationContract() {
    Solver1DConfig cfg;
    cfg.nx = 64; cfg.xmin = 0.0; cfg.xmax = 1.0;
    cfg.cfl = 0.4; cfg.gamma = 5.0 / 3.0;
    cfg.recon = Reconstruction::PLM_MC;
    cfg.bc = BoundaryCondition::Periodic;

    Solver1D s(cfg);
    s.initialize([](double x) {
        return mkPrim(1.0 + 0.4 * std::sin(2.0 * M_PI * x),
                      1.0 + 0.2 * std::cos(2.0 * M_PI * x),
                      0.25 * std::sin(2.0 * M_PI * x));
    });

    s.step(0.2 * s.dx());
    s.step(0.2 * s.dx());

    // Bitwise verification of the CONTRACT: the cells where no correction took
    // place must not have undergone a spurious round trip. We test it through
    // the counter: zero resynchronisation => U intact by construction.
    reportBool("D7a no resynchronisation on a healthy problem",
               s.counters().conservativeResyncs == 0);

    // Direct comparison: we redo a recovery on a FROZEN state and check that U
    // comes out BITWISE IDENTICAL.
    Solver1D t(cfg);
    t.initialize([](double x) {
        return mkPrim(1.0 + 0.4 * std::sin(2.0 * M_PI * x), 1.0, 0.1);
    });
    const std::vector<ConservedState> u0 = t.conserved();
    t.step(0.2 * t.dx());
    const std::vector<ConservedState> u1 = t.conserved();
    // Reapplying a zero-duration step must change nothing at all.
    t.step(0.0);
    const std::vector<ConservedState>& u2 = t.conserved();
    bool bitIdentical = true;
    for (int i = Solver1D::NG; i < Solver1D::NG + cfg.nx; ++i) {
        if (u2[i].D != u1[i].D || u2[i].tau != u1[i].tau ||
            u2[i].S[0] != u1[i].S[0]) bitIdentical = false;
    }
    (void)u0;
    reportBool("D7b a zero-duration step leaves U bitwise identical", bitIdentical);
    reportBool("D7c no recovery failure (Abort policy active)", t.ok());
}

// =============================================================================
//  D8/D9 - RECOVERY FAILURE PATHS, GENUINELY FORCED
// =============================================================================
// The preceding tests have 0 recovery failures: they can therefore prove
// NOTHING about this branch. We inject here an inadmissible conserved state
// (|S| > E, rejected by S2 with EnergyBelowMomentum) in order to exercise the
// contract.
//
// DISCRIMINATING POWER - verified empirically, not postulated.
// The former behaviour (no rollback; `t_ += dt` despite the failure) was
// reintroduced temporarily and the suite rerun. Measured result:
//   * D8c and D8g FAIL  -> they do test the advance of the time;
//   * D8d PASSED ANYWAY -> it tested NOTHING.
// Reason: an inadmissible conserved state injected before the step is rejected
// at stage 1 already, hence BEFORE `cons_` has been touched; "the state is
// intact" is then true by accident, rollback or no rollback. The rollback has
// an observable effect only at stage 2, when `cons_` already carries the stage
// 1 update - a state that cannot be reached by state injection since stage 1
// would reject it. Hence D8h, which injects a FAULT (and not a state) at stage
// 2. D8d is kept as coverage of the "early failure" case, but its label says
// explicitly that it does not test the rollback.
//
// Measurements with the former behaviour reintroduced:
//   D8c, D8g          -> FAIL
//   D8h2, D8h3, D8h4  -> FAIL, with max|dU| = 7.889e-04, max|dP| = 7.850e-04
// With the current code: max|dU| = max|dP| = 0.000e+00 (bitwise equality).

ConservedState inadmissibleState() {
    // E = tau + D = 2, |S| = 100 >> E: no velocity < c can produce this state.
    // S2 rejects it for EnergyBelowMomentum.
    ConservedState U;
    U.D = 1.0; U.tau = 1.0;
    U.S[0] = 100.0; U.S[1] = 0.0; U.S[2] = 0.0;
    return U;
}

Solver1DConfig failCfg(RecoveryFailurePolicy pol) {
    Solver1DConfig cfg;
    cfg.nx = 32; cfg.xmin = 0.0; cfg.xmax = 1.0;
    cfg.cfl = 0.4; cfg.gamma = 5.0 / 3.0;
    cfg.recon = Reconstruction::PLM_MC;
    cfg.bc = BoundaryCondition::Periodic;
    cfg.recoveryPolicy = pol;
    return cfg;
}

void testForcedRecoveryFailureAbort() {
    Solver1D s(failCfg(RecoveryFailurePolicy::Abort));
    s.initialize([](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); });

    // A healthy step first, so as to start from a non-trivial state.
    const double dt = 0.2 * s.dx();
    const StepResult first = s.step(dt);
    reportBool("D8a a healthy step succeeds before injection", first.ok && s.ok());

    const double tBefore = s.time();
    const int victim = Solver1D::NG + 7;
    s.injectConservedForTest(victim, inadmissibleState());

    // Snapshot of the WHOLE state just after the injection.
    const std::vector<ConservedState> snapshot = s.conserved();
    const long long recFailBefore = s.counters().recoveryFailures;

    const StepResult r = s.step(dt);

    reportBool("D8b the step is reported as failed", !r.ok && !s.ok());
    reportBool("D8c the time has NOT advanced",
               s.time() == tBefore);

    // ROLLBACK: the whole state must be identical to the snapshot, including
    // the HEALTHY cells. With the former code, the first SSPRK2 stage had
    // already modified them -> this test failed.
    bool identical = true;
    const std::vector<ConservedState>& now = s.conserved();
    for (size_t i = 0; i < snapshot.size(); ++i) {
        if (now[i].D != snapshot[i].D || now[i].tau != snapshot[i].tau ||
            now[i].S[0] != snapshot[i].S[0]) { identical = false; break; }
    }
    // CAREFUL: this test is NOT discriminating (see the section header) - the
    // failure occurs at stage 1, before any mutation. The rollback is tested by
    // D8h.
    reportBool("D8d state intact (early failure, stage 1 -- NOT discriminating)", identical);
    // The "accepted evolution" counter is RESTORED by the rollback; it is the
    // telemetry of the rejected attempts that carries the failure. The two
    // meanings are disjoint.
    reportBool("D8e the failure is tallied (rejected telemetry)",
               s.rejectedTelemetry().during.recoveryFailures > 0
               && s.rejectedTelemetry().rejectedSteps == 1);
    reportBool("D8e2 'accepted' counters restored by the rollback",
               s.counters().recoveryFailures == recFailBefore);
    reportBool("D8f no non-conservative resynchronisation under Abort",
               s.counters().conservativeResyncs == 0);
    std::printf("       Abort: failure='%s' cell=%d stage=%d | t unchanged=%.17g\n",
                toString(r.failure), r.failedCell, r.failedStage, s.time());

    // advanceTo must not "swallow" the failure either.
    const double tBefore2 = s.time();
    const int nsteps = s.advanceTo(s.time() + 10.0 * dt);
    reportBool("D8g advanceTo stops immediately and does not advance the time",
               nsteps == 0 && s.time() == tBefore2);
}

// D8h - THE rollback test. The fault is injected at STAGE 2, hence after stage
// 1 has already written into ALL the physical cells. Without a rollback, the
// state observed after the failure is the intermediate Euler state - visibly
// different from the initial state.
void testAbortRollbackAtStage2() {
    Solver1D s(failCfg(RecoveryFailurePolicy::Abort));
    s.initialize([](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); });

    const double dt = 0.2 * s.dx();
    s.step(dt);   // a healthy step

    const double tBefore = s.time();
    const std::vector<ConservedState> before = s.conserved();
    const std::vector<PrimitiveState> beforeP = s.primitives();

    // Prior control: without the fault, this step really would modify the
    // state. Without this control, "the state is identical" could be trivially
    // true because nothing evolves.
    {
        Solver1D ref(failCfg(RecoveryFailurePolicy::Abort));
        ref.initialize([](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); });
        ref.step(dt);
        const std::vector<ConservedState> a = ref.conserved();
        ref.step(dt);
        const std::vector<ConservedState> b = ref.conserved();
        double maxDiff = 0.0;
        for (size_t i = 0; i < a.size(); ++i)
            maxDiff = std::max(maxDiff, std::fabs(a[i].tau - b[i].tau));
        reportBool("D8h0 control: a healthy step does modify the state", maxDiff > 1e-12);
    }

    s.injectRecoveryFaultForTest(2, Solver1D::NG + 11);
    const StepResult r = s.step(dt);

    reportBool("D8h1 the failure is indeed detected at STAGE 2",
               !r.ok && r.failedStage == 2 && r.failedCell == Solver1D::NG + 11);
    reportBool("D8h2 the time has not advanced", s.time() == tBefore);

    // Bitwise comparison: the rollback restores the exact snapshot, it does not
    // "recompute" a neighbouring state.
    double maxDU = 0.0, maxDP = 0.0;
    const std::vector<ConservedState>& nowU = s.conserved();
    const std::vector<PrimitiveState>& nowP = s.primitives();
    for (size_t i = 0; i < before.size(); ++i) {
        maxDU = std::max(maxDU, std::fabs(nowU[i].D   - before[i].D));
        maxDU = std::max(maxDU, std::fabs(nowU[i].tau - before[i].tau));
        maxDU = std::max(maxDU, std::fabs(nowU[i].S[0] - before[i].S[0]));
        maxDP = std::max(maxDP, std::fabs(nowP[i].rho - beforeP[i].rho));
        maxDP = std::max(maxDP, std::fabs(nowP[i].u   - beforeP[i].u));
    }
    reportBool("D8h3 U restored identically (bitwise)", maxDU == 0.0);
    reportBool("D8h4 P restored identically (bitwise)", maxDP == 0.0);
    std::printf("       Rollback stage 2: max|dU|=%.3e  max|dP|=%.3e  t unchanged=%.17g\n",
                maxDU, maxDP, s.time());
}

// D11 - TRANSACTIONALITY OF THE DIAGNOSTICS.
// A scenario required by the review: a diagnostic event is produced at STAGE 1
// (floors that genuinely trigger), THEN a fault is injected at STAGE 2. After
// the rollback, the state AND the "accepted evolution" diagnostics must match
// the documented contract exactly; the stage 1 event must not have survived in
// `counters()`, but must not have been LOST either -- it belongs to
// `rejectedTelemetry()`.
void testDiagnosticsAreTransactional() {
    Solver1DConfig cfg = failCfg(RecoveryFailurePolicy::Abort);
    // A deliberately HIGH floor: guarantees that floors trigger at every
    // stage. Without that the test would be meaningless.
    cfg.floors.enabled = true;
    cfg.floors.rhoMin  = 0.9;    // initial density ~1 +- 0.2 -> floors guaranteed
    cfg.floors.uMin    = 1e-15;

    auto ic = [](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); };

    // A LOW DENSITY cell injected expressly so that floors trigger at STAGE 1
    // of the step that will then be abandoned.
    // (Admissible state: E = tau + D > |S| = 0, the recovery succeeds; it is
    // the FLOOR that must act, not a failure.)
    auto lowDensityCell = []() {
        ConservedState U;
        U.D = 1e-6; U.tau = 1e-8;
        U.S[0] = U.S[1] = U.S[2] = 0.0;
        return U;
    };
    const int floorCell = Solver1D::NG + 4;
    const int faultCell = Solver1D::NG + 9;

    // COUNTER-CONTROL, on a separate solver: the SAME injection, WITHOUT a
    // fault, must genuinely produce floors. Without that, "no floor in the
    // telemetry" would be trivially true and the test would prove nothing.
    {
        Solver1D ctrl(cfg);
        ctrl.initialize(ic);
        ctrl.step(0.2 * ctrl.dx());
        const long long before = ctrl.counters().totalFloors();
        ctrl.injectConservedForTest(floorCell, lowDensityCell());
        const StepResult cr = ctrl.step(0.2 * ctrl.dx());
        reportBool("D11a control: the injection does produce floors at stage 1",
                   cr.ok && ctrl.counters().totalFloors() > before);
    }

    Solver1D s(cfg);
    s.initialize(ic);
    s.step(0.2 * s.dx());

    const double dt = 0.2 * s.dx();

    // The injection must precede the SNAPSHOT: it is the state at the start of
    // the step that is authoritative, and it is that one the rollback must
    // restore.
    s.injectConservedForTest(floorCell, lowDensityCell());

    const double tBefore = s.time();
    const std::vector<ConservedState> u0 = s.conserved();
    const std::vector<PrimitiveState> p0 = s.primitives();
    const FloorCounters c0 = s.counters();
    const long long rejected0 = s.rejectedTelemetry().rejectedSteps;

    // Stage 1 will run ENTIRELY (floors included) before the stage 2 fault
    // abandons the step.
    s.injectRecoveryFaultForTest(2, faultCell);
    const StepResult r = s.step(dt);

    reportBool("D11b failure correctly reported at stage 2",
               !r.ok && r.failedStage == 2 && r.failedCell == faultCell);
    reportBool("D11c the time has not advanced", s.time() == tBefore);

    // State: bitwise.
    double maxDU = 0.0;
    const std::vector<ConservedState>& nowU = s.conserved();
    const std::vector<PrimitiveState>& nowP = s.primitives();
    for (size_t i = 0; i < u0.size(); ++i) {
        maxDU = std::max(maxDU, std::fabs(nowU[i].D   - u0[i].D));
        maxDU = std::max(maxDU, std::fabs(nowU[i].tau - u0[i].tau));
        maxDU = std::max(maxDU, std::fabs(nowP[i].rho - p0[i].rho));
    }
    reportBool("D11d state restored identically", maxDU == 0.0);

    // "Accepted evolution" diagnostics: restored identically, including the
    // floors produced by stage 1 of the abandoned attempt.
    const FloorCounters& c1 = s.counters();
    const bool countersRestored =
        c1.rhoFloored == c0.rhoFloored && c1.uFloored == c0.uFloored &&
        c1.recoveryFailures == c0.recoveryFailures &&
        c1.conservativeResyncs == c0.conservativeResyncs &&
        c1.reconstructionFallbacks == c0.reconstructionFallbacks &&
        c1.coldAtMachinePrecision == c0.coldAtMachinePrecision;
    reportBool("D11e 'accepted' diagnostics restored by the rollback", countersRestored);

    // ...but NOT lost: the rejected attempt captured them.
    const RejectedAttemptTelemetry& tel = s.rejectedTelemetry();
    reportBool("D11f the rejected attempt is counted",
               tel.rejectedSteps == rejected0 + 1);
    reportBool("D11g the stage 1 floors are kept in the telemetry",
               tel.during.totalFloors() > 0);
    reportBool("D11h the recovery failure is in the telemetry, not in 'accepted'",
               tel.during.recoveryFailures > 0);
    std::printf("       Accepted: floors=%lld recFail=%lld | Rejected: steps=%lld floors=%lld recFail=%lld\n",
                c1.totalFloors(), c1.recoveryFailures,
                tel.rejectedSteps, tel.during.totalFloors(), tel.during.recoveryFailures);
}

void testForcedRecoveryFailureFallback() {
    Solver1D s(failCfg(RecoveryFailurePolicy::FallbackToPrevious));
    s.initialize([](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); });

    const double dt = 0.2 * s.dx();
    s.step(dt);
    const double tBefore = s.time();
    s.injectConservedForTest(Solver1D::NG + 7, inadmissibleState());

    const StepResult r = s.step(dt);

    reportBool("D9a under Fallback, the step carries on", r.ok && s.ok());
    reportBool("D9b the time has advanced", s.time() > tBefore);
    reportBool("D9c the failure is counted", s.counters().recoveryFailures > 0);
    reportBool("D9d the non-conservation is tallied",
               s.counters().conservativeResyncs > 0);
    std::printf("       Fallback : recoveryFailures=%lld  conservativeResyncs=%lld  t=%.6g\n",
                s.counters().recoveryFailures, s.counters().conservativeResyncs, s.time());
}

// D10 - a reinitialisation must make the object genuinely new.
void testReinitializationClearsState() {
    Solver1D s(failCfg(RecoveryFailurePolicy::Abort));
    s.initialize([](double x) { return mkPrim(1.0, 1.0, 0.1 * std::sin(x)); });
    s.injectConservedForTest(Solver1D::NG + 3, inadmissibleState());
    s.step(0.2 * s.dx());
    const bool brokenBefore = !s.ok() && s.rejectedTelemetry().during.recoveryFailures > 0;

    // Fresh initialisation of the SAME object.
    s.initialize([](double x) { return mkPrim(1.0 + 0.1 * std::sin(2.0 * M_PI * x), 1.0, 0.05); });

    reportBool("D10a the solver was indeed failed before reinitialisation", brokenBefore);
    reportBool("D10b initialize() resets ok_ to true", s.ok());
    reportBool("D10c initialize() resets the counters to zero",
               s.counters().recoveryFailures == 0
               && s.counters().totalFloors() == 0
               && s.counters().conservativeResyncs == 0
               && s.counters().reconstructionFallbacks == 0
               && s.counters().coldAtMachinePrecision == 0);
    reportBool("D10c2 initialize() resets the rejected telemetry to zero",
               s.rejectedTelemetry().rejectedSteps == 0
               && s.rejectedTelemetry().during.recoveryFailures == 0);
    reportBool("D10d initialize() resets the time to zero", s.time() == 0.0);
    // And the solver must start again normally.
    const StepResult r = s.step(0.2 * s.dx());
    reportBool("D10e the reinitialised solver advances normally", r.ok && s.ok());
}

// =============================================================================
//  E - CONVERGENCE ON A SMOOTH SOLUTION (before the shocks)
// =============================================================================
// Advection of a weak density perturbation on a uniform background: the exact
// solution is the initial profile translated by v*t.
// The lesson of S1 applied: we show the RAW errors and we measure the order
// only where the error is clearly above the rounding floor.
void testSmoothConvergence() {
    const double v0 = 0.2, tEnd = 0.5;
    const double amp = 1e-3;   // weak => stays in the linear/smooth regime

    std::printf("       advection of a smooth perturbation (v=%.2f, t=%.2f, amp=%.0e):\n",
                v0, tEnd, amp);
    std::printf("         %-6s %-12s %-12s %-12s %s\n", "nx", "L1", "L2", "Linf", "L1 order");

    double prevL1 = 0.0;
    double bestOrder = 0.0;
    bool measuredAboveFloor = false;

    for (int nx : {50, 100, 200, 400}) {
        Solver1DConfig cfg;
        cfg.nx = nx; cfg.xmin = 0.0; cfg.xmax = 1.0;
        cfg.cfl = 0.4; cfg.gamma = 5.0 / 3.0;
        cfg.recon = Reconstruction::PLM_MC;
        cfg.bc = BoundaryCondition::Periodic;

        auto profile = [&](double x) {
            return 1.0 + amp * std::sin(2.0 * M_PI * x);
        };
        Solver1D s(cfg);
        s.initialize([&](double x) { return mkPrim(profile(x), 1.0, v0); });
        s.advanceTo(tEnd);

        double l1 = 0.0, l2 = 0.0, linf = 0.0;
        for (int i = 0; i < nx; ++i) {
            const double x = s.xc(Solver1D::NG + i);
            double xs = x - v0 * tEnd;
            xs -= std::floor(xs);                     // periodicite
            const double exact = profile(xs);
            const double e = std::fabs(s.primitives()[Solver1D::NG + i].rho - exact);
            l1 += e; l2 += e * e; linf = std::max(linf, e);
        }
        l1 /= nx; l2 = std::sqrt(l2 / nx);

        double order = 0.0;
        if (prevL1 > 0.0) order = std::log2(prevL1 / l1);
        std::printf("         %-6d %-12.4e %-12.4e %-12.4e %s%.2f\n",
                    nx, l1, l2, linf, prevL1 > 0.0 ? "" : "   -  ", order);
        // Estimated rounding floor: amp * eps * (number of operations) ~ 1e-3*1e-13
        if (prevL1 > 1e-13 && l1 > 1e-13) {
            bestOrder = std::max(bestOrder, order);
            measuredAboveFloor = true;
        }
        prevL1 = l1;
    }
    reportBool("E1 measurement performed above the rounding floor", measuredAboveFloor);
    report("E2 PLM+SSPRK2 convergence order >= 1.7", bestOrder >= 1.7 ? 0.0 : 1.0, 1e-15);
    std::printf("       -> max order observed: %.2f (expected ~2 for PLM/MC on a smooth solution;\n"
                "          the limiter clips the extrema, which slightly degrades the order)\n",
                bestOrder);
}

// =============================================================================
//  F - SHOCK TUBES vs THE EXACT RIEMANN ORACLE
// =============================================================================

// F0 - the ORACLE itself must be verified before serving as a reference: the
// Rankine-Hugoniot relations must hold across the computed shock.
void testExactSolverJumpConditions() {
    const double g = 5.0 / 3.0;
    std::printf("       verification of the jump relations of the oracle (RH):\n");
    double worst = 0.0;
    for (double pPost : {2.0, 10.0, 1000.0}) {
        RiemannState pre; pre.rho = 1.0; pre.p = 1.0; pre.v = 0.0;
        const ShockResult s = shockBranch(pre, pPost, g, +1);
        if (!s.ok) { worst = 1.0; continue; }

        // EVALUATION IN LONG DOUBLE - but on the values (Vs, vPost, rhoPost)
        // computed in double by the oracle. This choice is deliberate and makes
        // it possible to DISCRIMINATE two possible causes of a non-zero
        // residual:
        //   * if the residual stays large in long double -> the oracle is wrong;
        //   * if it collapses                            -> it was the
        //     arithmetic of the TEST that was badly conditioned (the fluxes
        //     relative to the shock involve (v - Vs) and W², strongly amplified
        //     when Vs -> 1), not the solution.
        // Velocities close to 1 make 1-Vs² catastrophically sensitive: at
        // Vs = 0.999393, a relative error eps on Vs becomes ~1.6e-13 on
        // (1-Vs), then is amplified further by W² ~ 800 in the fluxes.
        using LD = long double;
        const LD gl = static_cast<LD>(g);
        auto W = [](LD v) { return 1.0L / sqrtl(1.0L - v * v); };
        auto hOf = [&](LD rho, LD p) { return 1.0L + gl / (gl - 1.0L) * p / rho; };
        const LD Vs = static_cast<LD>(s.shockSpeed);
        const LD r1 = static_cast<LD>(pre.rho), p1 = static_cast<LD>(pre.p), v1 = static_cast<LD>(pre.v);
        const LD r2 = static_cast<LD>(s.rhoPost), p2 = static_cast<LD>(pPost), v2 = static_cast<LD>(s.vPost);

        const LD m1 = r1 * W(v1) * (v1 - Vs);
        const LD m2 = r2 * W(v2) * (v2 - Vs);
        const LD mom1 = r1 * hOf(r1, p1) * W(v1) * W(v1) * v1 * (v1 - Vs) + p1;
        const LD mom2 = r2 * hOf(r2, p2) * W(v2) * W(v2) * v2 * (v2 - Vs) + p2;
        const LD en1 = r1 * hOf(r1, p1) * W(v1) * W(v1) * (v1 - Vs) + p1 * Vs;
        const LD en2 = r2 * hOf(r2, p2) * W(v2) * W(v2) * (v2 - Vs) + p2 * Vs;

        // NORMALISATION - by the scale of the SUMMED TERMS, not by the result.
        // The same trap as in S1-A3, and I reproduced it: the first version
        // divided by |mom1|. But at a strong shock, mom2 = ρhW²v(v-Vs) + p is
        // the sum of two terms of order ~900 and ~1000 that cancel to give ~1:
        // three significant digits are lost to cancellation, and dividing by
        // that tiny result amplifies the rounding just as much. We therefore
        // normalise by the max of the terms actually added, which is the only
        // scale that does not collapse where we are measuring.
        const LD momScale = fmaxl(fabsl(r2 * hOf(r2, p2) * W(v2) * W(v2) * v2 * (v2 - Vs)),
                                   fmaxl(fabsl(p2), fabsl(mom1)));
        const LD enScale  = fmaxl(fabsl(r2 * hOf(r2, p2) * W(v2) * W(v2) * (v2 - Vs)),
                                   fmaxl(fabsl(p2 * Vs), fabsl(en1)));
        const LD mScale   = fmaxl(fabsl(m1), fabsl(m2));

        const double eM = static_cast<double>(fabsl(m1 - m2) / fmaxl(mScale, 1e-30L));
        const double eP = static_cast<double>(fabsl(mom1 - mom2) / fmaxl(momScale, 1e-30L));
        const double eE = static_cast<double>(fabsl(en1 - en2) / fmaxl(enScale, 1e-30L));
        const double Ws2 = 1.0 / (1.0 - s.shockSpeed * s.shockSpeed);
        std::printf("         p_post=%-8.0f Vs=%.6f Ws^2=%.3e  RH: mass %.2e  momentum %.2e  energy %.2e\n",
                    pPost, s.shockSpeed, Ws2, eM, eP, eE);
        worst = std::max(worst, std::max(eM, std::max(eP, eE)));
    }
    report("F0 oracle: Rankine-Hugoniot relations verified", worst, 1e-10);
}

// F0b - CONVERGENCE OF THE ORACLE ITSELF.
// A requirement of the review: do not call a result "exact" when its own error
// has not been quantified. Two INDEPENDENT formulations of the rarefaction
// branch are compared:
//   * the CLOSED form (derived analytically, used by the solver);
//   * an RK4 quadrature with N steps, refined from 250 to 8000.
// If the closed form is correct, the discrepancy must decrease as O(N^-4) and
// tend to machine precision - which JUSTIFIES the word "exact" for the closed
// form, while quantifying what the former version was worth at N=2000.
void testOracleSelfConvergence() {
    const double g = 5.0 / 3.0;
    RiemannState pre{10.0, 13.33, 0.0};
    const double pTarget = 1.4476857;   // ~p* of the MM1 problem

    resetRarefactionClampHits();
    std::printf("       convergence of the RK4 quadrature towards the CLOSED form:\n");
    std::printf("         %-8s %-16s %s\n", "N", "|v_RK4 - v_close|", "ordre");
    const double vClose = rarefactionVelocityAnalytic(pre, pTarget, g, -1);
    double prev = 0.0;
    double bestOrder = 0.0;
    for (int N : {250, 500, 1000, 2000, 4000, 8000}) {
        const double vN = rarefactionVelocityRK4(pre, pTarget, g, -1, N);
        const double e = std::fabs(vN - vClose);
        double order = 0.0;
        if (prev > 0.0 && e > 0.0) order = std::log2(prev / e);
        std::printf("         %-8d %-16.4e %s%.2f\n", N, e, prev > 0.0 ? "" : "  -  ", order);
        if (prev > 1e-15 && e > 1e-15) bestOrder = std::max(bestOrder, order);
        prev = e;
    }
    std::printf("       -> v (closed form) = %.16f\n", vClose);
    reportBool("F0b the quadrature converges to the closed form (order >= 3)",
               bestOrder >= 3.0);
    std::printf("          max order observed: %.2f - the CLOSED form is therefore the\n"
                "          exact limit of the integration; it is the one the solver uses,\n"
                "          with no residual quadrature error.\n", bestOrder);

    // Impact on the quantities ACTUALLY used afterwards (p*, v*).
    const RiemannState L{10.0, 13.33, 0.0}, R{1.0, 1e-6, 0.0};
    const ExactRiemannSolution sol = solveExactRiemannSRHD(L, R, g);
    std::printf("       -> p* = %.15e   v* = %.15e   (residual %.2e, %d iterations)\n",
                sol.pStar, sol.vStar, sol.residual, sol.iterations);

    reportBool("F0c the velocity guard of the oracle never triggered",
               rarefactionClampHits() == 0,
               rarefactionClampHits() == 0 ? "0 triggers" : "the clamp acted (!)");
}

struct ShockTubeResult {
    double l1rho, l1p, l1v;
    long long floors, coldFlags, recoveryFails, reconFallbacks, resyncs;
    bool solverOk;
    int steps;
};

ShockTubeResult runShockTube(const char* label,
                             const RiemannState& L, const RiemannState& R,
                             double gamma, double tEnd, int nx,
                             Reconstruction recon, double cfl, bool verbose) {
    Solver1DConfig cfg;
    cfg.nx = nx; cfg.xmin = -0.5; cfg.xmax = 0.5;
    cfg.cfl = cfl; cfg.gamma = gamma;
    cfg.recon = recon;
    cfg.bc = BoundaryCondition::Outflow;

    const IdealGasEOS eos(gamma);
    Solver1D s(cfg);
    s.initialize([&](double x) {
        const RiemannState& K = (x < 0.0) ? L : R;
        return mkPrim(K.rho, eos.internalEnergy(K.rho, K.p), K.v);
    });
    const int steps = s.advanceTo(tEnd);

    const ExactRiemannSolution sol = solveExactRiemannSRHD(L, R, gamma);

    ShockTubeResult res{};
    res.steps = steps;
    double l1r = 0.0, l1p = 0.0, l1v = 0.0;
    for (int i = 0; i < nx; ++i) {
        const double x = s.xc(Solver1D::NG + i);
        const double xi = x / tEnd;
        const RiemannState ex = sampleExactRiemannSRHD(sol, L, R, gamma, xi);
        const PrimitiveState& P = s.primitives()[Solver1D::NG + i];
        const double W = lorentzFactor(P);
        const double vnum = P.utilde[0] / W;
        const double pnum = eos.pressure(P.rho, P.u);
        l1r += std::fabs(P.rho - ex.rho);
        l1p += std::fabs(pnum - ex.p);
        l1v += std::fabs(vnum - ex.v);
    }
    res.l1rho = l1r / nx; res.l1p = l1p / nx; res.l1v = l1v / nx;
    res.floors = s.counters().totalFloors();
    res.coldFlags = s.counters().coldAtMachinePrecision;
    res.recoveryFails = s.counters().recoveryFailures;
    res.reconFallbacks = s.counters().reconstructionFallbacks;
    res.resyncs = s.counters().conservativeResyncs;
    res.solverOk = s.ok();

    if (verbose) {
        std::printf("         %-22s nx=%-4d t=%.2f CFL=%.2f | L1: rho %.3e  p %.3e  v %.3e\n",
                    label, nx, tEnd, cfl, res.l1rho, res.l1p, res.l1v);
        std::printf("           p*=%.6e v*=%.6e | steps=%d | floors=%lld coldFlag=%lld recFail=%lld\n",
                    sol.pStar, sol.vStar, steps, res.floors, res.coldFlags, res.recoveryFails);
        std::printf("           reconFallbacks=%lld  Uresyncs=%lld  solverOk=%s\n",
                    res.reconFallbacks, res.resyncs, res.solverOk ? "yes" : "NO");
    }
    return res;
}

void testShockTubes() {
    // Classic SRHD problems (Marti & Muller family). Initial conditions,
    // times, resolution and CFL explicitly recorded.
    struct TubeCfg { const char* name; RiemannState L, R; double g, tEnd; };
    const TubeCfg tubes[] = {
        // Problem 1: moderate relativistic shock.
        {"MM1 moderate shock",  {10.0, 13.33, 0.0}, {1.0, 1e-6, 0.0}, 5.0/3.0, 0.35},
        // Problem 2: strong relativistic blast wave (p_L/p_R = 1e5).
        {"MM2 strong blast", {1.0, 1000.0, 0.0}, {1.0, 0.01,  0.0}, 5.0/3.0, 0.35},
        // Problem with a non-zero initial velocity (contact + shock).
        {"MM3 with initial v",{1.0, 1.0, 0.5},   {1.0, 10.0, 0.0}, 4.0/3.0, 0.30},
    };

    std::printf("       shock tubes, comparison with the EXACT oracle:\n");
    bool allOk = true;
    long long totalFloors = 0, totalRecFail = 0, totalFallbacks = 0, totalResyncs = 0;
    bool allSolversOk = true;

    for (const TubeCfg& t : tubes) {
        // Resolution convergence study: the L1 error must decrease.
        double prevL1 = 0.0;
        bool decreasing = true;
        for (int nx : {200, 400, 800}) {
            const ShockTubeResult r = runShockTube(t.name, t.L, t.R, t.g, t.tEnd, nx,
                                                   Reconstruction::PLM_MC, 0.4, nx == 800);
            totalFloors += r.floors;
            totalRecFail += r.recoveryFails;
            totalFallbacks += r.reconFallbacks;
            totalResyncs += r.resyncs;
            if (!r.solverOk) allSolversOk = false;
            if (prevL1 > 0.0 && r.l1rho > prevL1) decreasing = false;
            prevL1 = r.l1rho;
            if (!std::isfinite(r.l1rho)) allOk = false;
        }
        if (!decreasing) allOk = false;
        std::printf("           -> L1(rho) decreasing with the resolution: %s\n",
                    decreasing ? "YES" : "NO");
    }
    reportBool("F1 shock tubes: finite and decreasing errors", allOk);
    reportBool("F2 no recovery failure on the tubes", totalRecFail == 0);
    reportBool("F2b every solver finishes without abandoning", allSolversOk);
    std::printf("       -> total over all tubes/resolutions: floors=%lld  "
                "reconFallbacks=%lld  Uresyncs=%lld\n",
                totalFloors, totalFallbacks, totalResyncs);

    // F3 - the FIRST ORDER mode must work: it is the diagnostic tool that
    // distinguishes "bug in the Riemann solver" from "oscillation of the
    // second-order reconstruction".
    const TubeCfg& t = tubes[0];
    const ShockTubeResult pcm = runShockTube("PCM (1st order)", t.L, t.R, t.g, t.tEnd, 400,
                                             Reconstruction::PiecewiseConstant, 0.4, true);
    const ShockTubeResult plm = runShockTube("PLM/MC (2nd order)", t.L, t.R, t.g, t.tEnd, 400,
                                             Reconstruction::PLM_MC, 0.4, true);
    reportBool("F3 1st order mode available and stable",
               std::isfinite(pcm.l1rho) && pcm.recoveryFails == 0);
    reportBool("F4 PLM more accurate than PCM (L1 rho)", plm.l1rho < pcm.l1rho);
    std::printf("       -> L1(rho) : PCM %.4e  vs  PLM %.4e  (gain x%.2f)\n",
                pcm.l1rho, plm.l1rho, pcm.l1rho / std::max(plm.l1rho, 1e-30));
}

// =============================================================================
//  G - INVARIANCE UNDER A LORENTZ BOOST
// =============================================================================
// Aim: to detect a HIDDEN frame dependence in the
// primitive/conserved/flux relations.
//
// A cell-by-cell comparison at identical coordinate time has NO relativistic
// meaning (simultaneity is not invariant, and the boosted domain does not
// correspond to the same event). We therefore test what IS invariant: the
// SCALARS of the fluid.
//
// Method: we take a state, we boost it, and we check that the reconstructed
// scalars (rho, u, p, and the norm u^mu u_mu = -1) are identical. That tests
// exactly the chain primitives -> conserved -> primitives under a change of
// frame, which is what could hide a bias.
void testLorentzBoostInvariance() {
    const IdealGasEOS eos(4.0 / 3.0);
    std::printf("       invariance of the fluid scalars under a boost:\n");
    double worstRho = 0.0, worstU = 0.0, worstNorm = 0.0;

    for (double vb : {0.0, 0.3, 0.7, 0.95, 0.99}) {
        // State at rest in its own frame.
        const double rho0 = 2.5, u0 = 1.7;
        // Boost: in the new frame the fluid has velocity vb.
        const PrimitiveState P = mkPrim(rho0, u0, vb);
        const ConservedState U = primitiveToConserved(P, eos);

        PrimitiveState back; RecoveryStatus st;
        const bool ok = conservedToPrimitive(U, eos, back, st);
        if (!ok) { worstRho = 1.0; continue; }

        // rho and u are SCALARS: invariant by construction, they must be
        // recovered whatever the velocity of the frame.
        worstRho = std::max(worstRho, std::fabs(back.rho - rho0) / rho0);
        worstU   = std::max(worstU,   std::fabs(back.u - u0) / u0);

        // Normalisation of the four-velocity: u^mu u_mu = -1 exactly.
        const double W = lorentzFactor(back);
        const double norm = -W * W + back.utilde[0] * back.utilde[0]
                                    + back.utilde[1] * back.utilde[1]
                                    + back.utilde[2] * back.utilde[2];
        worstNorm = std::max(worstNorm, std::fabs(norm + 1.0));

        std::printf("         v_boost=%.2f  W=%.4f  err(rho)=%.2e err(u)=%.2e |u.u+1|=%.2e\n",
                    vb, W, std::fabs(back.rho - rho0) / rho0,
                    std::fabs(back.u - u0) / u0, std::fabs(norm + 1.0));
    }
    report("G1 rho invariant under a boost (scalar)", worstRho, 1e-12);
    report("G2 u invariant under a boost (scalar)", worstU, 1e-10);
    report("G3 normalisation u^mu u_mu = -1", worstNorm, 1e-13);

    // G4 - invariance of the PHYSICAL PROBLEM: a shock tube and the same tube
    // seen from a boosted frame must have exact solutions related by the
    // velocity transformation. We compare the EXACT SOLUTIONS (oracle), which
    // tests the relativistic consistency of our formulation without requiring
    // a cell-by-cell correspondence.
    {
        const double g = 5.0 / 3.0, vb = 0.4;
        RiemannState L{10.0, 13.33, 0.0}, R{1.0, 1e-6, 0.0};
        auto boost = [&](double v) { return (v + vb) / (1.0 + v * vb); };
        RiemannState Lb = L, Rb = R;
        Lb.v = boost(L.v); Rb.v = boost(R.v);

        const ExactRiemannSolution s0 = solveExactRiemannSRHD(L, R, g);
        const ExactRiemannSolution sb = solveExactRiemannSRHD(Lb, Rb, g);

        // The contact pressure is a SCALAR: identical in both frames. The
        // contact velocity transforms by relativistic addition.
        const double ep = std::fabs(sb.pStar - s0.pStar) / s0.pStar;
        const double evExpected = boost(s0.vStar);
        const double ev = std::fabs(sb.vStar - evExpected);
        std::printf("         boost of the problem (vb=%.2f): p* invariant to %.2e,\n"
                    "           v* follows the relativistic addition to %.2e\n", vb, ep, ev);
        report("G4a p* invariant under a boost of the problem", ep, 1e-9);
        report("G4b v* follows the relativistic addition", ev, 1e-9);
    }
}

// =============================================================================
//  H — HDF5
// =============================================================================
void testHDF5() {
    Solver1DConfig cfg;
    cfg.nx = 64; cfg.xmin = 0.0; cfg.xmax = 1.0;
    cfg.gamma = 5.0 / 3.0;
    cfg.bc = BoundaryCondition::Periodic;
    Solver1D s(cfg);
    s.initialize([](double x) { return mkPrim(1.0 + 0.2 * std::sin(2.0 * M_PI * x), 1.0, 0.1); });
    s.advanceTo(0.05);

    const std::string path = "grmhd_s3_snapshot.h5";
    const bool wrote = writeSnapshotHDF5(s, path);
    reportBool("H1 HDF5 write", wrote);
    if (!wrote) return;

    // A writer that is not read back is not a tested writer - and reading back
    // only some fields tests only those. We read back EVERYTHING written.
    SnapshotContents c;
    const bool read = readSnapshotHDF5(path, c);
    reportBool("H2 HDF5 read back", read);
    if (!read) return;

    reportBool("H3 consistent dimensions",
               c.nx == cfg.nx && (int)c.rho.size() == cfg.nx
               && (int)c.x.size() == cfg.nx && (int)c.u2.size() == cfg.nx
               && (int)c.u3.size() == cfg.nx);

    // Round trip on ALL the datasets: RHO, UU, U1, U2, U3 and x.
    double worst = 0.0;
    for (int i = 0; i < cfg.nx; ++i) {
        const PrimitiveState& P = s.primitives()[Solver1D::NG + i];
        auto rel = [](double a, double b) {
            return std::fabs(a - b) / std::max(std::fabs(b), 1e-300);
        };
        worst = std::max(worst, rel(c.rho[i], P.rho));
        worst = std::max(worst, rel(c.uu[i],  P.u));
        worst = std::max(worst, std::fabs(c.u1[i] - P.utilde[0]));
        worst = std::max(worst, std::fabs(c.u2[i] - P.utilde[1]));
        worst = std::max(worst, std::fabs(c.u3[i] - P.utilde[2]));
        worst = std::max(worst, std::fabs(c.x[i] - s.xc(Solver1D::NG + i)));
    }
    report("H4 round trip of ALL the datasets (RHO,UU,U1,U2,U3,x)", worst, 1e-15);
    report("H5 time serialised", std::fabs(c.t - s.time()) / s.time(), 1e-15);
    report("H6 gamma serialised", std::fabs(c.gam - cfg.gamma) / cfg.gamma, 1e-15);

    // The provenance attributes must survive: they are what prevents this file
    // from being mistaken for a real iharm snapshot.
    const bool attrsOk = (c.stage == "S3-SRHD-flat")
                      && (c.metric == "minkowski-cartesian-1d")
                      && (c.absentFields.find("B1") != std::string::npos);
    reportBool("H7 provenance attributes preserved", attrsOk);
    std::printf("       -> bhsim_stage='%s'  metric='%s'\n", c.stage.c_str(), c.metric.c_str());
    std::printf("          absent_fields='%s'\n", c.absentFields.c_str());
    std::printf("       -> NAMES/CONVENTIONS preparing for iharm (prims/RHO, UU, U1..U3),\n"
                "          which is NOT a complete iharm snapshot compatibility:\n"
                "          B1..B3, the FMKS metric/grid and the spin are missing, and the\n"
                "          geometry is 1D Cartesian. These gaps are declared in the file\n"
                "          itself, not only in the documentation.\n");
}

}  // namespace

// =============================================================================
//  PRE-S4 HARDENING
// =============================================================================

// --- Analytic helpers, WRITTEN HERE and not imported from the solver --------
// The principle of the suite is that an oracle must share nothing with what it
// validates. These three functions are therefore rewritten from the
// definition, without calling makeFluidVars() or characteristicSpeeds().
double refEnthalpy(double rho, double p, double g) { return 1.0 + g * p / ((g - 1.0) * rho); }
double refSoundSpeed(double rho, double p, double g) {
    return std::sqrt(g * p / (rho * refEnthalpy(rho, p, g)));
}
double refRiemannG(double c, double g) {
    const double a = std::sqrt(g - 1.0);
    return (2.0 / a) * std::atanh(c / a);
}

// --- I : DOMAIN OF THE RIEMANN ORACLE --------------------------------------
void testRiemannVacuumDomain() {
    const double g = 5.0 / 3.0;

    // I1 - The vacuum criterion, checked against its NEWTONIAN LIMIT.
    // When c -> 0, g(c) -> 2c/(G-1) and artanh(v) -> v, so the relativistic
    // criterion must give back  v_R - v_L >= 2(c_L + c_R)/(G-1)  (Toro §4.6).
    // This is a verification INDEPENDENT of the formula: it comes from another
    // theory, not from a rereading of the same algebra.
    {
        double worst = 0.0;
        for (double p0 : {1e-10, 1e-8, 1e-6}) {
            const double c = refSoundSpeed(1.0, p0, g);
            const double relat = 2.0 * refRiemannG(c, g);   // right-hand side
            const double newt  = 4.0 * c / (g - 1.0);       // 2(c_L+c_R)/(G-1)
            worst = std::max(worst, std::fabs(relat - newt) / newt);
        }
        report("I1 vacuum criterion -> Newtonian limit of Toro", worst, 1e-6);
    }

    // I2 - The THRESHOLD is sharp and the solver is correct JUST BELOW IT.
    // We approach the threshold from below: p* must tend to 0 continuously (the
    // two rarefactions barely meet), and symmetry must impose v* = 0.
    {
        const double p0 = 0.01;
        const double c = refSoundSpeed(1.0, p0, g);
        const double vCrit = std::tanh(refRiemannG(c, g));   // symmetric threshold
        bool belowOk = true;
        double lastP = 1e300;
        for (double f : {0.5, 0.8, 0.95, 0.99}) {
            const double v = f * vCrit;
            RiemannState L{1.0, p0, -v}, R{1.0, p0, +v};
            const ExactRiemannSolution s = solveExactRiemannSRHD(L, R, g);
            if (!s.ok || std::fabs(s.vStar) > 1e-12 || !(s.pStar < lastP)) belowOk = false;
            lastP = s.pStar;
        }
        reportBool("I2 below the threshold: solved, v*=0, p* decreasing towards 0", belowOk);
        std::printf("       (symmetric v_crit = %.6f; p* at 0.99*v_crit = %.3e)\n", vCrit, lastP);
    }

    // I3 - ADVERSARIAL: strongly diverging states -> EXPLICIT FAILURE.
    // This is the point of the review: the oracle must say "outside the
    // domain", never return a false solution. Before being hardened it
    // returned ok=true with a residual ~1e-15 and a p* two orders ABOVE the
    // initial pressures, for two states that are RECEDING from each other.
    {
        struct Case { const char* label; RiemannState L, R; };
        const Case cases[] = {
            {"double rarefaction v=+-0.5, p=0.01", {1.0, 0.01, -0.5}, {1.0, 0.01, 0.5}},
            {"double rarefaction v=+-0.9, p=0.01", {1.0, 0.01, -0.9}, {1.0, 0.01, 0.9}},
            {"ultra-relativistic v=+-0.999",    {1.0, 1.0,  -0.999}, {1.0, 1.0, 0.999}},
            {"minute pressure p=1e-6",         {1.0, 1e-6, -0.9}, {1.0, 1e-6, 0.9}},
            {"asymmetric",                    {2.0, 0.02, -0.8}, {0.5, 0.005, 0.7}},
        };
        bool allRejected = true, allFlagged = true, allDetected = true;
        for (const Case& c : cases) {
            if (!riemannVacuumForms(c.L, c.R, g)) allDetected = false;
            const ExactRiemannSolution s = solveExactRiemannSRHD(c.L, c.R, g);
            if (s.ok) { allRejected = false; std::printf("       (%s : WRONGLY ACCEPTED p*=%.3e)\n", c.label, s.pStar); }
            if (s.failure != RiemannFailure::VacuumFormed) allFlagged = false;
        }
        reportBool("I3a vacuum formation detected by the criterion", allDetected);
        reportBool("I3b the oracle refuses to solve (ok=false)", allRejected);
        reportBool("I3c explicit cause = VacuumFormed", allFlagged);
    }

    // I4 — Invalid inputs rejected, with no silent NaN.
    {
        bool ok = true;
        const RiemannState good{1.0, 1.0, 0.0};
        const RiemannState bad[] = {
            {-1.0, 1.0, 0.0},                                   // rho < 0
            {1.0, 1.0, 1.5},                                    // |v| > 1
            {std::numeric_limits<double>::quiet_NaN(), 1.0, 0.0},
        };
        for (const RiemannState& b : bad) {
            const ExactRiemannSolution s = solveExactRiemannSRHD(b, good, g);
            if (s.ok || s.failure != RiemannFailure::InvalidInput) ok = false;
        }
        reportBool("I4 invalid inputs -> InvalidInput", ok);
    }
}

// --- J: SYMMETRY OF THE ORACLE (reveals the unsigned mass flux bug) ---------
// A symmetric head-on collision imposes v* = 0 EXACTLY, by symmetry of the
// problem. No sign convention enters that statement: it is a
// convention-free oracle, hence a test that cannot be "tuned".
void testRiemannMirrorSymmetry() {
    const double g = 5.0 / 3.0;

    double worstV = 0.0;
    bool allOk = true;
    for (double v : {0.2, 0.5, 0.9}) {
        for (double p0 : {0.01, 1.0, 100.0}) {
            RiemannState L{1.0, p0, +v}, R{1.0, p0, -v};   // COLLISION
            const ExactRiemannSolution s = solveExactRiemannSRHD(L, R, g);
            if (!s.ok) { allOk = false; continue; }
            worstV = std::max(worstV, std::fabs(s.vStar));
            // The post-shock density must also be symmetric.
            worstV = std::max(worstV, std::fabs(s.rhoStarL - s.rhoStarR)
                                      / std::max(s.rhoStarL, 1e-30));
        }
    }
    reportBool("J1 every symmetric collision is solved", allOk);
    // DISCRIMINATING: with the UNSIGNED mass flux, v* was ~+0.60 instead of 0
    // (residual 1e-16: the oracle was confident AND wrong).
    report("J2 symmetric collision -> v* = 0 and rho*_L = rho*_R", worstV, 1e-12);

    // J3 - mirror symmetry of the shock branch itself:
    //   shockBranch((rho,p,-v), p2, -1).vPost  ==  -shockBranch((rho,p,+v), p2, +1).vPost
    double worstS = 0.0;
    for (double v : {0.0, 0.3, 0.5, 0.9}) {
        for (double p2 : {0.5, 2.0, 50.0}) {
            const ShockResult a = shockBranch({1.0, 0.1, -v}, p2, g, -1);
            const ShockResult b = shockBranch({1.0, 0.1, +v}, p2, g, +1);
            if (a.ok != b.ok) { worstS = 1.0; continue; }
            if (!a.ok) continue;
            worstS = std::max(worstS, std::fabs(a.vPost + b.vPost));
            worstS = std::max(worstS, std::fabs(a.shockSpeed + b.shockSpeed));
            worstS = std::max(worstS, std::fabs(a.rhoPost - b.rhoPost));
        }
    }
    report("J3 shock branch: left/right mirror symmetry", worstS, 1e-14);

    // J4 - NON-REGRESSION: the published values do not move.
    // These problems exercise only the RIGHT branch (their left wave is a
    // rarefaction): that is precisely why they did not reveal the defect.
    {
        const ExactRiemannSolution mm1 =
            solveExactRiemannSRHD({10.0, 13.33, 0.0}, {1.0, 1e-6, 0.0}, g);
        const ExactRiemannSolution mm2 =
            solveExactRiemannSRHD({1.0, 1000.0, 0.0}, {1.0, 0.01, 0.0}, g);
        double w = 0.0;
        w = std::max(w, std::fabs(mm1.pStar - 1.4477) / 1.4477);
        w = std::max(w, std::fabs(mm1.vStar - 0.7140) / 0.7140);
        w = std::max(w, std::fabs(mm2.pStar - 18.597) / 18.597);
        w = std::max(w, std::fabs(mm2.vStar - 0.9604) / 0.9604);
        report("J4 MM1/MM2 unchanged vs the published values", w, 1e-4);
    }
}

// --- K: CONVERGENCE ON AN ACOUSTIC MODE -------------------------------------
// The existing smooth test transports a CONTACT mode (p and v uniform): it
// exercises neither the pressure nor the acoustic coupling. We therefore add a
// relativistic SOUND wave of small amplitude.
//
// LINEARISED SOLUTION (derived here, not imported). On a background at rest
// (rho0, p0, v=0), under an isentropic perturbation  dp = (G p0/rho0) drho:
//   continuity : d_t drho + rho0 d_x dv = 0
//   momentum   : rho0 h0 d_t dv + d_x dp = 0
// hence  d_tt drho = c_s^2 d_xx drho  with  c_s^2 = G p0 /(rho0 h0).
// For a wave travelling towards +x:  dv = c_s drho/rho0.
//
// INDEPENDENCE: c_s is computed here by G p0/(rho0 h0), NOT through
// characteristicSpeeds() -- the oracle must not supply its own speed.
void testAcousticConvergence() {
    const double g = 4.0 / 3.0;          // relativistic gas
    const double rho0 = 1.0, p0 = 1.0;
    const double h0 = refEnthalpy(rho0, p0, g);
    const double cs = std::sqrt(g * p0 / (rho0 * h0));
    const double A  = 1e-6;              // amplitude: see the justification below

    // The background must be clearly relativistic, otherwise we test very little.
    reportBool("K0 relativistic sound speed (c_s > 0.4 c)", cs > 0.4);

    auto init = [&](double x) {
        const double sx = std::sin(2.0 * M_PI * x);
        const double rho = rho0 * (1.0 + A * sx);
        const double p   = p0   * (1.0 + g * A * sx);
        const double v   = cs * A * sx;
        return mkPrim(rho, p / (g - 1.0), v);
    };
    // Linearised solution at time t: the same profile translated by c_s t.
    auto exactRho = [&](double x, double t) {
        return rho0 * (1.0 + A * std::sin(2.0 * M_PI * (x - cs * t)));
    };

    // Duration: 0.2 period. The LINEARISATION error grows like
    // A^2 * k * c_s * t (steepening of the simple wave); the DISCRETISATION
    // error like A/N^2. Their ratio is ~A N^2, so we need A << 1/N^2. With
    // N <= 256 and A = 1e-6: a linearisation floor of ~1.3e-12, far below the
    // expected discretisation error (~1e-11 at N=256). The asymptotic regime is
    // therefore indeed that of the DISCRETISATION -- that is the condition for
    // the measured order to mean anything.
    const double tEnd = 0.2 / cs;

    const int Ns[] = {32, 64, 128, 256};
    double errs[4] = {0, 0, 0, 0};
    double errStatic = 0.0;
    long long clampsBefore = characteristicClampCounters().total();

    for (int k = 0; k < 4; ++k) {
        Solver1DConfig cfg;
        cfg.nx = Ns[k]; cfg.xmin = 0.0; cfg.xmax = 1.0;
        cfg.cfl = 0.4; cfg.gamma = g;
        cfg.recon = Reconstruction::PLM_MC;
        cfg.bc = BoundaryCondition::Periodic;
        cfg.floors.enabled = false;
        cfg.recoveryPolicy = RecoveryFailurePolicy::Abort;

        Solver1D s(cfg);
        s.initialize(init);
        s.advanceTo(tEnd);
        if (!s.ok()) { errs[k] = 1e30; continue; }

        double l1 = 0.0, l1static = 0.0;
        for (int i = Solver1D::NG; i < Solver1D::NG + cfg.nx; ++i) {
            const double x = s.xc(i);
            l1       += std::fabs(s.primitives()[i].rho - exactRho(x, tEnd));
            l1static += std::fabs(s.primitives()[i].rho - exactRho(x, 0.0));
        }
        errs[k] = l1 / cfg.nx;
        if (k == 3) errStatic = l1static / cfg.nx;
    }

    // COUNTER-CONTROL: the wave must REALLY have moved at c_s. If we compare
    // with the initial profile (a motionless wave), the error must be MUCH
    // larger. Without this control, a solution that does not move would pass.
    reportBool("K1 the wave has propagated (vs a motionless profile)",
               errStatic > 20.0 * errs[3]);
    std::printf("       (L1 vs the acoustic solution = %.3e; vs a motionless profile = %.3e)\n",
                errs[3], errStatic);

    double worstOrder = 1e30;
    for (int k = 0; k < 3; ++k) {
        const double order = std::log(errs[k] / errs[k + 1]) / std::log(2.0);
        worstOrder = std::min(worstOrder, order);
        std::printf("       N=%3d -> %3d : L1 = %.4e -> %.4e   ordre = %.3f\n",
                    Ns[k], Ns[k + 1], errs[k], errs[k + 1], order);
    }
    reportBool("K2 order >= 1.8 on ALL the refinements (acoustic mode)",
               worstOrder >= 1.8);

    // The acoustic mode must trigger NO guard.
    reportBool("K3 no characteristic clamp on the acoustic wave",
               characteristicClampCounters().total() == clampsBefore);

    // CONSISTENCY (diagnostic, NOT an oracle): the analytic sound speed and the
    // solver's lambda_+ at rest must coincide. Reported separately so that it
    // is clear this is not what validates the convergence above.
    {
        const FluidVars f = makeFluidVars(mkPrim(rho0, p0 / (g - 1.0), 0.0), IdealGasEOS(g));
        const SignalSpeeds sp = characteristicSpeeds(f, 0);
        std::printf("       (diagnostic: analytic c_s = %.10f, solver lambda+ = %.10f, diff = %.2e)\n",
                    cs, sp.lambdaPlus, std::fabs(cs - sp.lambdaPlus));
    }
}

// --- L: the guards mask nothing in the scientific tests ---------------------

void testClampsNeverFire() {
    const CharacteristicClampCounters& c = characteristicClampCounters();
    std::printf("       cs2Clamped=%lld discNegative=%lld denomDegenerate=%lld lambdaClamped=%lld\n",
                c.cs2Clamped, c.discNegative, c.denomDegenerate, c.lambdaClamped);
    reportBool("L1 no guard of characteristicSpeeds acted", c.total() == 0);
    std::printf("       rarefaction clamp of the oracle: %lld\n", rarefactionClampHits());
    reportBool("L2 no velocity clamp in the rarefaction oracle",
               rarefactionClampHits() == 0);
}

int main() {
    std::printf("=====================================================================\n");
    std::printf("  S3 : 1D SRHD solver in flat space (Minkowski)\n");
    std::printf("=====================================================================\n");

    std::printf("\n  A -- physical fluxes (before any reconstruction)\n");
    testPhysicalFlux();
    std::printf("\n  B -- relativistic characteristic speeds\n");
    testCharacteristics();
    std::printf("\n  C -- HLLE Riemann solver in isolation\n");
    testHLLE();
    std::printf("\n  D -- discrete global conservation and the contract on U\n");
    testGlobalConservation();
    testConservationContract();
    std::printf("\n  D8/D9/D10 -- failure paths GENUINELY forced\n");
    testForcedRecoveryFailureAbort();
    testAbortRollbackAtStage2();
    testDiagnosticsAreTransactional();
    testForcedRecoveryFailureFallback();
    testReinitializationClearsState();
    std::printf("\n  E -- convergence on a SMOOTH solution\n");
    testSmoothConvergence();
    std::printf("\n  F -- shock tubes vs the EXACT Riemann oracle\n");
    testExactSolverJumpConditions();
    testOracleSelfConvergence();
    testShockTubes();
    std::printf("\n  G -- invariance under a Lorentz boost\n");
    testLorentzBoostInvariance();
    std::printf("\n  H -- serialisation HDF5\n");
    testHDF5();
    std::printf("\n  I -- domain of the Riemann oracle (vacuum)\n");
    testRiemannVacuumDomain();
    std::printf("\n  J -- symmetry of the oracle (signed mass flux)\n");
    testRiemannMirrorSymmetry();
    std::printf("\n  K -- convergence on an ACOUSTIC MODE\n");
    testAcousticConvergence();
    std::printf("\n  L -- the guards did not act\n");
    testClampsNeverFire();

    std::printf("---------------------------------------------------------------------\n");
    std::printf("  %d tests executed.\n", g_tests);
    if (g_failures == 0)
        std::printf("  S3 VALIDATED -- reference SRHD solver established.\n");
    else
        std::printf("  %d FAILURE(S) -- S3 NOT validated.\n", g_failures);
    std::printf("=====================================================================\n");
    return g_failures == 0 ? 0 : 1;
}
