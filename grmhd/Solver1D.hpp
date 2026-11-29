#pragma once
#include <vector>
#include <string>
#include "Fluid.hpp"
#include "EOS.hpp"
#include "Flux.hpp"

namespace grmhd {

// -----------------------------------------------------------------------------
// S3 - Conservative 1D SRHD solver in flat space (Minkowski).
//
// A deliberate split into independently replaceable bricks:
//   state/EOS (S2) | fluxes (Flux.hpp) | reconstruction | Riemann (Riemann.hpp)
//   | CFL | conservative update | floors | boundary conditions
// None of these bricks calls another one directly and hard-wired: the solver
// orchestrates them. Changing the reconstruction or the Riemann solver must
// touch only one enum.
// -----------------------------------------------------------------------------

enum class Reconstruction {
    PiecewiseConstant,   // 1st order - indispensable for DIAGNOSIS: if a shock
                          // tube fails with PLM and passes with PCM, it is the
                          // reconstruction (or its limiter) that is at fault,
                          // not the Riemann solver.
    PLM_MinMod,
    PLM_MC
};

enum class BoundaryCondition {
    Outflow,     // copy of the edge cell (zero gradient)
    Periodic
};

// --- Floor policy: an EXPLICIT and accounted layer --------------------------
// S2 deliberately refuses to repair an unphysical state. S3 is the place where
// a floor policy may exist - but it must be identifiable, measurable, and
// JUSTIFIED. A test that passes only because thousands of cells have been
// "repaired" is not a test that passes.
struct FloorPolicy {
    bool   enabled = true;
    double rhoMin  = 1e-13;
    double uMin    = 1e-15;
};

struct FloorCounters {
    long long rhoFloored = 0;
    long long uFloored   = 0;
    long long coldAtMachinePrecision = 0;
    long long recoveryFailures       = 0;
    // Local fallback to 1st order when the PLM extrapolation would produce a
    // negative ρ or u. This is a decision of the RECONSTRUCTION brick,
    // distinct from the physical floors - hence a separate counter. Claiming
    // "it is zero" has value only if it is instrumented.
    long long reconstructionFallbacks = 0;
    // Number of times U had to be resynchronised from P (hence where the
    // scheme ceased to be strictly conservative on that cell).
    long long conservativeResyncs = 0;
    double minRhoBeforeFloor = 1e300;   // extrema AVANT correction
    double minUBeforeFloor   = 1e300;

    void reset() { *this = FloorCounters{}; }
    long long totalFloors() const { return rhoFloored + uFloored; }
};

// --- SEMANTICS OF THE DIAGNOSTICS -------------------------------------------
// Two distinct meanings, deliberately NOT mixed:
//
//  * `counters()` - ACCEPTED EVOLUTION. Describes exclusively the trajectory
//    the solver actually kept. These counters are snapshotted at the start of
//    the step and RESTORED by the rollback, exactly like U and P: after an
//    abandoned step, the state AND its diagnostic correspond to the same
//    instant. This is the only semantics that makes an assertion of the kind
//    "0 floors on this problem" checkable: otherwise a floor that occurred in
//    a discarded attempt would contaminate the record of a trajectory that
//    never underwent it.
//
//  * `rejectedTelemetry()` - REJECTED ATTEMPTS. Never cancelled. This is the
//    diagnostic information ("why did this step fail?"), which is precisely
//    what would be lost if it were restored along with the state.
//
// The two are disjoint by construction: an event counts in one or in the
// other, never in both.
struct RejectedAttemptTelemetry {
    long long rejectedSteps = 0;      // number of abandoned steps
    FloorCounters during{};           // events that occurred DURING those steps
    void reset() { *this = RejectedAttemptTelemetry{}; }
};

// --- Contract on failure of the primitive recovery --------------------------
// S2 deliberately refused to repair; S3 must therefore CHOOSE a policy and own
// it. Two options, each suited to a different use:
//
//  * Abort (DEFAULT, and the right choice for scientific validation):
//    a recovery failure on a clean SRHD problem signals a real problem
//    (scheme, CFL, initial condition). Carrying on with an old primitive
//    would produce a result of correct appearance but wrong, and would mask
//    the cause. The step is marked as failed and the test must fail.
//
//  * FallbackToPrevious: a NON-CONSERVATIVE repair (we restart from the
//    previous primitive and resynchronise U). Counted, never silent.
//    Reserved for future use in GRMHD production, where the very highly
//    magnetised jet regions make a few failures unavoidable and where
//    stopping the simulation is not an option - it is incidentally what the
//    codes of the field do (floors + resume), but always while accounting for
//    the cells concerned.
enum class RecoveryFailurePolicy {
    Abort,
    FallbackToPrevious
};

// Result of a time step. Returned explicitly rather than signalled by a single
// global flag: the caller must be able to decide (stop, retry with a smaller
// dt, diagnose) without inspecting the internal state.
struct StepResult {
    bool ok = true;
    RecoveryFailure failure = RecoveryFailure::None;
    int  failedCell = -1;       // index WITH ghosts, -1 if none
    int  failedStage = -1;      // 1 or 2 (SSPRK2 stage), -1 if none
};

// --- Configuration d'une simulation 1D ---------------------------------------
struct Solver1DConfig {
    int    nx      = 200;
    double xmin    = 0.0;
    double xmax    = 1.0;
    double cfl     = 0.4;
    double gamma   = 5.0 / 3.0;
    Reconstruction     recon = Reconstruction::PLM_MC;
    BoundaryCondition  bc    = BoundaryCondition::Outflow;
    FloorPolicy        floors{};
    RecoveryFailurePolicy recoveryPolicy = RecoveryFailurePolicy::Abort;
};

// -----------------------------------------------------------------------------
// Solver. Stores primitives AND conserved variables; the conserved ones are
// authoritative (they are what is evolved), the primitives are reconstructed
// at each stage.
// -----------------------------------------------------------------------------
class Solver1D {
public:
    explicit Solver1D(const Solver1DConfig& cfg);

    static constexpr int NG = 2;   // 2 ghosts suffisent pour PLM

    int    nx()   const { return cfg_.nx; }
    int    total() const { return cfg_.nx + 2 * NG; }
    double dx()   const { return dx_; }
    double time() const { return t_; }
    const Solver1DConfig& config() const { return cfg_; }
    // Diagnostics of the ACCEPTED EVOLUTION (restored by the rollback).
    const FloorCounters&  counters() const { return counters_; }
    FloorCounters& mutableCounters() { return counters_; }
    // Diagnostics of the REJECTED ATTEMPTS (never restored).
    const RejectedAttemptTelemetry& rejectedTelemetry() const { return rejected_; }

    // False as soon as a recovery failure has occurred under the Abort policy.
    // A scientific test MUST check it rather than read a result produced by a
    // repair.
    bool ok() const { return ok_; }

    // Centre of cell i (index WITH ghosts).
    double xc(int i) const { return cfg_.xmin + (i - NG + 0.5) * dx_; }

    // Initialisation from a function x -> primitives.
    // A reinitialisation must make the object GENUINELY new: time, failure
    // diagnostic AND counters. Otherwise a solver that had failed would keep
    // `ok_ == false` and polluted counters, and the next test would silently
    // inherit the state of the previous one.
    template <typename Fn>
    void initialize(Fn&& f) {
        for (int i = 0; i < total(); ++i) prim_[i] = f(xc(i));
        applyBoundaryPrimitives();
        for (int i = 0; i < total(); ++i)
            cons_[i] = primitiveToConserved(prim_[i], eos_);
        t_ = 0.0;
        ok_ = true;
        counters_.reset();
        rejected_.reset();
        // The TEST seams are part of the state: "fresh simulation" must be
        // literally true, otherwise an injected fault would survive the
        // reinitialisation and contaminate the next scenario.
        faultStage_ = 0;
        faultCell_  = -1;
        curStage_   = 0;
    }

    // RESERVED FOR THE TESTS: injects an arbitrary conserved state in order to
    // exercise the recovery failure paths, which are otherwise unreachable on
    // healthy problems. No use in production.
    void injectConservedForTest(int i, const ConservedState& U) { cons_[i] = U; }

    // RESERVED FOR THE TESTS: forces a recovery failure at a chosen STAGE.
    //
    // Why this seam is necessary. An inadmissible conserved state injected
    // before the step is rejected at stage 1 already, that is, BEFORE `cons_`
    // has been modified: a test "the state is intact after an Abort" then
    // passes even if the rollback is removed entirely - it tests nothing. The
    // rollback has an OBSERVABLE effect only if the failure occurs at stage 2,
    // when `cons_` already carries the stage 1 update. But stage 2 cannot be
    // reached by state injection, since stage 1 would reject that state. Hence
    // an explicit fault injection, the only honest way to make the test
    // discriminating.
    //
    // stage = 0 disables it; cell is an index WITH ghosts.
    void injectRecoveryFaultForTest(int stage, int cell) {
        faultStage_ = stage;
        faultCell_  = cell;
    }

    // CFL time step based on the signal speed ACTUALLY computed
    // (max |λ±| over the domain), not on an empirical estimate.
    double computeTimeStep() const;

    // One SSPRK2 step (strong-stability Heun):
    //   U^(1) = U^n + dt L(U^n)
    //   U^{n+1} = ½U^n + ½(U^(1) + dt L(U^(1)))
    //
    // TRANSACTIONAL under the Abort policy: if a U→P conversion fails at any
    // stage, no flux is computed from a stale state, `U` and `P` are RESTORED
    // as they were at the start of the step, and `t_` does not advance.
    // Justification of the rollback rather than a partially updated state:
    //   * consistency - a half-advanced state with an unchanged `t_`
    //     corresponds to NO physical time;
    //   * it makes the standard response to a failed step possible: retry
    //     with a smaller dt, which a destroyed state would forbid;
    //   * it is the semantics of "Abort": the step took place, or it did not.
    StepResult step(double dt);

    // Advances up to tEnd (last step truncated to land exactly on it).
    // Returns the number of steps performed.
    int advanceTo(double tEnd, int maxSteps = 2000000);

    const std::vector<PrimitiveState>& primitives() const { return prim_; }
    const std::vector<ConservedState>& conserved()  const { return cons_; }
    const IdealGasEOS& eos() const { return eos_; }

    // Global sums of the conserved variables over the PHYSICAL cells only.
    void globalSums(double& sumD, double sumS[3], double& sumTau) const;

private:
    void applyBoundaryPrimitives();
    void applyBoundaryConserved();

    // THE SINGLE POINT where the recovery policy is applied - every U→P
    // conversion of the solver goes through here, so that no two variants of
    // the contract can diverge.
    // Returns false if the caller must ABANDON (Abort + failure).
    bool recoverWithPolicy(int cell, const ConservedState& U, const PrimitiveState& fallback,
                           PrimitiveState& out, RecoveryStatus& st, bool& usedFallback);

    // L(U): -(F_{i+1/2} - F_{i-1/2})/dx, written into rhs.
    // Returns false under Abort if a conversion fails: NO flux is computed
    // then (a fortiori none from a stale primitive).
    bool computeRHS(const std::vector<ConservedState>& cons,
                    std::vector<std::array<double, 5>>& rhs, StepResult& res);
    // Rebuilds primitives from conserved variables, applies floors, counts.
    bool recoverPrimitives(std::vector<ConservedState>& cons, StepResult& res);

    Solver1DConfig cfg_;
    IdealGasEOS    eos_;
    double dx_ = 0.0;
    double t_  = 0.0;
    std::vector<PrimitiveState> prim_;
    std::vector<ConservedState> cons_;
    // Transfers to `rejected_` the events that occurred during an abandoned
    // attempt, then lets the caller restore `counters_`.
    void recordRejectedAttempt(const FloorCounters& before);

    FloorCounters counters_;
    RejectedAttemptTelemetry rejected_;
    bool ok_ = true;

    // Injection de faute (tests uniquement) — cf. injectRecoveryFaultForTest.
    int faultStage_ = 0;
    int faultCell_  = -1;
    int curStage_   = 0;   // SSPRK2 stage currently executing

};

}  // namespace grmhd
