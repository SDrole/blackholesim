#include "Solver1D.hpp"
#include "Reconstruction.hpp"
#include "Riemann.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace grmhd {

namespace {

// --- Limiteurs de pente ------------------------------------------------------
double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::fabs(a) < std::fabs(b)) ? a : b;
}

}  // namespace

Solver1D::Solver1D(const Solver1DConfig& cfg)
    : cfg_(cfg), eos_(cfg.gamma) {
    dx_ = (cfg_.xmax - cfg_.xmin) / cfg_.nx;
    prim_.resize(total());
    cons_.resize(total());
}

void Solver1D::applyBoundaryPrimitives() {
    const int n = cfg_.nx;
    if (cfg_.bc == BoundaryCondition::Periodic) {
        for (int g = 0; g < NG; ++g) {
            prim_[g]              = prim_[n + g];
            prim_[NG + n + g]     = prim_[NG + g];
        }
    } else {  // Outflow : gradient nul
        for (int g = 0; g < NG; ++g) {
            prim_[g]          = prim_[NG];
            prim_[NG + n + g] = prim_[NG + n - 1];
        }
    }
}

void Solver1D::applyBoundaryConserved() {
    const int n = cfg_.nx;
    if (cfg_.bc == BoundaryCondition::Periodic) {
        for (int g = 0; g < NG; ++g) {
            cons_[g]          = cons_[n + g];
            cons_[NG + n + g] = cons_[NG + g];
        }
    } else {
        for (int g = 0; g < NG; ++g) {
            cons_[g]          = cons_[NG];
            cons_[NG + n + g] = cons_[NG + n - 1];
        }
    }
}

double Solver1D::computeTimeStep() const {
    double maxSpeed = 0.0;
    for (int i = NG; i < NG + cfg_.nx; ++i) {
        const FluidVars f = makeFluidVars(prim_[i], eos_);
        const SignalSpeeds s = characteristicSpeeds(f, 0);
        maxSpeed = std::max(maxSpeed, std::max(std::fabs(s.lambdaMinus),
                                                std::fabs(s.lambdaPlus)));
    }
    // Floor: avoids an infinite dt for a state strictly at rest and cold.
    maxSpeed = std::max(maxSpeed, 1e-10);
    return cfg_.cfl * dx_ / maxSpeed;
}

// THE SINGLE PLACE where the recovery policy is applied.
// Every U->P conversion in the solver goes through here: there must not be two
// implementations of the contract that can drift apart. That is exactly what
// had happened once, when computeRHS restarted from a stale primitive even
// under the Abort policy, bypassing the advertised contract.
bool Solver1D::recoverWithPolicy(int cell, const ConservedState& U, const PrimitiveState& fallback,
                                 PrimitiveState& out, RecoveryStatus& st,
                                 bool& usedFallback) {
    usedFallback = false;

    // Fault injection, for tests only. Placed HERE and nowhere else: an
    // injected fault must follow exactly the same policy path as a real
    // failure, otherwise the test would validate a path that does not exist.
    const bool forced = (faultStage_ != 0 && faultStage_ == curStage_ && faultCell_ == cell);

    const bool ok = forced ? false : conservedToPrimitive(U, eos_, out, st);
    if (forced) st.failure = RecoveryFailure::NoConvergence;
    if (st.coldAtMachinePrecision) ++counters_.coldAtMachinePrecision;
    if (ok) return true;

    ++counters_.recoveryFailures;
    if (cfg_.recoveryPolicy == RecoveryFailurePolicy::Abort) return false;

    // FallbackToPrevious ONLY: a non-conservative repair, deliberately so.
    out = fallback;
    usedFallback = true;
    return true;
}

bool Solver1D::computeRHS(const std::vector<ConservedState>& cons,
                          std::vector<std::array<double, 5>>& rhs, StepResult& res) {
    const int nTot = total();

    // 1) Local primitives, with the conserved variables as the authority.
    // EVERYTHING is converted before any flux is computed: under Abort a
    // failure stops here, so no flux can ever be built on a state that was
    // not recovered.
    static thread_local std::vector<PrimitiveState> P;
    static thread_local std::vector<FluidVars> FV;
    P.resize(nTot); FV.resize(nTot);
    for (int i = 0; i < nTot; ++i) {
        RecoveryStatus st;
        PrimitiveState p;
        bool usedFallback = false;
        if (!recoverWithPolicy(i, cons[i], prim_[i], p, st, usedFallback)) {
            res.ok = false;
            res.failure = st.failure;
            res.failedCell = i;
            return false;
        }
        P[i] = p;
        FV[i] = makeFluidVars(P[i], eos_);
    }

    // 2) Reconstruction aux faces + flux de Riemann.
    // ONE evaluation per face, shared by the two adjacent cells: this is what
    // makes the scheme conservative to round-off.
    static thread_local std::vector<std::array<double, 5>> faceFlux;
    faceFlux.resize(nTot + 1);

    auto reconstructPair = [&](int i, PrimitiveState& left, PrimitiveState& right) {
        // Face between i and i+1: left state extrapolated from i, right
        // state extrapolated from i+1.
        if (cfg_.recon == Reconstruction::PiecewiseConstant) {
            left = P[i]; right = P[i + 1];
            return;
        }
        auto lim = (cfg_.recon == Reconstruction::PLM_MinMod) ? minmod : mcLimiter;
        auto slope = [&](int j, double PrimitiveState::* /*unused*/) { (void)j; return 0.0; };
        (void)slope;

        // Component-wise limited slope, on the PRIMITIVES. Reconstructing
        // primitives avoids producing inadmissible conserved states, unlike a
        // reconstruction of the conserved variables.
        auto doSlope = [&](double a, double b) { return lim(a, b); };

        auto recon1 = [&](int j, double vm, double v0, double vp, double& lo, double& hi) {
            const double s = doSlope(v0 - vm, vp - v0);
            lo = v0 + 0.5 * s;    // extrapolated to the right face of j
            hi = v0 - 0.5 * s;    // extrapolated to the left face of j
            (void)j;
        };

        double lo, hi;
        recon1(i, P[i-1].rho, P[i].rho, P[i+1].rho, lo, hi);   left.rho  = lo;
        recon1(i, P[i-1].u,   P[i].u,   P[i+1].u,   lo, hi);   left.u    = lo;
        for (int k = 0; k < 3; ++k) {
            recon1(i, P[i-1].utilde[k], P[i].utilde[k], P[i+1].utilde[k], lo, hi);
            left.utilde[k] = lo;
        }
        recon1(i+1, P[i].rho, P[i+1].rho, P[i+2].rho, lo, hi); right.rho = hi;
        recon1(i+1, P[i].u,   P[i+1].u,   P[i+2].u,   lo, hi); right.u   = hi;
        for (int k = 0; k < 3; ++k) {
            recon1(i+1, P[i].utilde[k], P[i+1].utilde[k], P[i+2].utilde[k], lo, hi);
            right.utilde[k] = hi;
        }

        // Positivity guard of the RECONSTRUCTION, distinct from the physical
        // floors: if the extrapolation produces a negative rho or u, drop
        // locally to first order. This is standard practice and it stays a
        // decision of the reconstruction stage, not a floor hidden inside the
        // physical state.
        if (left.rho  <= 0.0 || left.u  < 0.0) { left  = P[i];     ++counters_.reconstructionFallbacks; }
        if (right.rho <= 0.0 || right.u < 0.0) { right = P[i + 1]; ++counters_.reconstructionFallbacks; }
    };

    const int loFace = (cfg_.recon == Reconstruction::PiecewiseConstant) ? NG - 1 : NG - 1;
    const int hiFace = NG + cfg_.nx;
    for (int i = loFace; i < hiFace; ++i) {
        PrimitiveState pl = P[i], pr = P[i + 1];
        if (cfg_.recon != Reconstruction::PiecewiseConstant && i >= 1 && i + 2 < nTot)
            reconstructPair(i, pl, pr);

        RiemannInput in;
        in.fL = makeFluidVars(pl, eos_);
        in.fR = makeFluidVars(pr, eos_);
        in.uL = primitiveToConserved(pl, eos_);
        in.uR = primitiveToConserved(pr, eos_);
        hlleFlux(in, 0, faceFlux[i + 1].data());   // flux of the face between i and i+1
    }

    // 3) Divergence: every cell uses EXACTLY the same flux array as its
    // neighbour, so the global sums telescope exactly.
    rhs.assign(nTot, {0.0, 0.0, 0.0, 0.0, 0.0});
    const double invdx = 1.0 / dx_;
    for (int i = NG; i < NG + cfg_.nx; ++i)
        for (int k = 0; k < 5; ++k)
            rhs[i][k] = -(faceFlux[i + 1][k] - faceFlux[i][k]) * invdx;
    return true;
}

bool Solver1D::recoverPrimitives(std::vector<ConservedState>& cons, StepResult& res) {
    for (int i = NG; i < NG + cfg_.nx; ++i) {
        RecoveryStatus st;
        PrimitiveState p;
        // `modified` records whether the primitive was REALLY changed by an
        // explicit policy. That is the only condition under which U may be
        // rewritten, as required by the conservation contract.
        bool modified = false;
        bool usedFallback = false;

        if (!recoverWithPolicy(i, cons[i], prim_[i], p, st, usedFallback)) {
            res.ok = false;
            res.failure = st.failure;
            res.failedCell = i;
            return false;               // Abort: no state is invented
        }
        if (usedFallback) modified = true;   // NON-CONSERVATIVE repair

        // --- FLOORS: explicit layer, applied AFTER the recovery ------------
        if (cfg_.floors.enabled) {
            counters_.minRhoBeforeFloor = std::min(counters_.minRhoBeforeFloor, p.rho);
            counters_.minUBeforeFloor   = std::min(counters_.minUBeforeFloor, p.u);
            if (p.rho < cfg_.floors.rhoMin) {
                p.rho = cfg_.floors.rhoMin; ++counters_.rhoFloored; modified = true;
            }
            if (p.u < cfg_.floors.uMin) {
                p.u = cfg_.floors.uMin; ++counters_.uFloored; modified = true;
            }
        }

        prim_[i] = p;

        // --- CONTRAT DE CONSERVATION ----------------------------------------
        // U is the variable EVOLVED by the finite-volume scheme and is the
        // authority. As long as the recovery succeeds and no policy has
        // changed P, U must stay EXACTLY as the conservative update produced
        // it, not as a P->U->P round trip.
        //
        // An earlier version resynchronised unconditionally
        // (`cons[i] = primitiveToConserved(p, eos_)`), which injected the
        // round-trip round-off into the conserved variable at every substage
        // and weakened the very conservation property the whole scheme is
        // supposed to guarantee.
        //
        // So resynchronise ONLY when P really changed, in which case
        // conservation is locally broken by construction, and that is
        // accounted for.
        if (modified) {
            cons[i] = primitiveToConserved(p, eos_);
            ++counters_.conservativeResyncs;
        }
    }
    return true;
}

void Solver1D::recordRejectedAttempt(const FloorCounters& before) {
    ++rejected_.rejectedSteps;
    FloorCounters& d = rejected_.during;
    d.rhoFloored              += counters_.rhoFloored              - before.rhoFloored;
    d.uFloored                += counters_.uFloored                - before.uFloored;
    d.coldAtMachinePrecision  += counters_.coldAtMachinePrecision  - before.coldAtMachinePrecision;
    d.recoveryFailures        += counters_.recoveryFailures        - before.recoveryFailures;
    d.reconstructionFallbacks += counters_.reconstructionFallbacks - before.reconstructionFallbacks;
    d.conservativeResyncs     += counters_.conservativeResyncs     - before.conservativeResyncs;
    // Extrema: a minimum cannot be subtracted, it is propagated.
    d.minRhoBeforeFloor = std::min(d.minRhoBeforeFloor, counters_.minRhoBeforeFloor);
    d.minUBeforeFloor   = std::min(d.minUBeforeFloor,   counters_.minUBeforeFloor);
}

StepResult Solver1D::step(double dt) {
    StepResult res;
    const int nTot = total();
    std::vector<std::array<double, 5>> rhs;

    // TRANSACTIONAL SNAPSHOT: U and P at the start of the step. On abort
    // this exact pair is restored. A half-advanced state with an unchanged
    // `t_` would correspond to no physical time at all, and would make a
    // retry with a smaller dt impossible.
    const std::vector<ConservedState> u0 = cons_;
    const std::vector<PrimitiveState> p0 = prim_;
    // The DIAGNOSTICS are part of the transaction just as the state is: a
    // floor that fired inside an abandoned attempt does not belong to the
    // accepted trajectory. It is not lost either, it goes to the telemetry of
    // rejected attempts, which is never rolled back.
    const FloorCounters c0 = counters_;
    auto rollback = [&]() {
        cons_ = u0;
        prim_ = p0;
        recordRejectedAttempt(c0);
        counters_ = c0;
    };

    auto addRHS = [&](std::vector<ConservedState>& dst,
                      const std::vector<ConservedState>& src,
                      const std::vector<std::array<double, 5>>& r, double a) {
        for (int i = NG; i < NG + cfg_.nx; ++i) {
            dst[i].D    = src[i].D    + a * r[i][0];
            dst[i].S[0] = src[i].S[0] + a * r[i][1];
            dst[i].S[1] = src[i].S[1] + a * r[i][2];
            dst[i].S[2] = src[i].S[2] + a * r[i][3];
            dst[i].tau  = src[i].tau  + a * r[i][4];
        }
    };

    // --- Stage 1 -------------------------------------------------------------
    curStage_ = 1;
    applyBoundaryConserved();
    if (!computeRHS(cons_, rhs, res)) { res.failedStage = 1; ok_ = false; rollback(); return res; }
    std::vector<ConservedState> u1 = cons_;
    addRHS(u1, u0, rhs, dt);
    cons_ = u1;
    if (!recoverPrimitives(cons_, res)) { res.failedStage = 1; ok_ = false; rollback(); return res; }
    applyBoundaryPrimitives();
    applyBoundaryConserved();

    // --- Stage 2 (SSP average) -----------------------------------------------
    curStage_ = 2;
    if (!computeRHS(cons_, rhs, res)) { res.failedStage = 2; ok_ = false; rollback(); return res; }
    std::vector<ConservedState> u2 = cons_;
    addRHS(u2, cons_, rhs, dt);
    for (int i = NG; i < NG + cfg_.nx; ++i) {
        cons_[i].D    = 0.5 * (u0[i].D    + u2[i].D);
        cons_[i].S[0] = 0.5 * (u0[i].S[0] + u2[i].S[0]);
        cons_[i].S[1] = 0.5 * (u0[i].S[1] + u2[i].S[1]);
        cons_[i].S[2] = 0.5 * (u0[i].S[2] + u2[i].S[2]);
        cons_[i].tau  = 0.5 * (u0[i].tau  + u2[i].tau);
    }
    if (!recoverPrimitives(cons_, res)) { res.failedStage = 2; ok_ = false; rollback(); return res; }
    applyBoundaryPrimitives();
    applyBoundaryConserved();

    // Time advances ONLY if the step ran to completion.
    t_ += dt;
    (void)nTot;
    return res;
}

int Solver1D::advanceTo(double tEnd, int maxSteps) {
    int n = 0;
    while (t_ < tEnd && n < maxSteps) {
        double dt = computeTimeStep();
        if (t_ + dt > tEnd) dt = tEnd - t_;
        if (dt <= 0.0) break;
        const StepResult r = step(dt);
        // An abandoned step is NOT a step: neither counted, nor followed by
        // another. State and time stayed as they were at the start of the step
        // (rollback).
        if (!r.ok) break;
        ++n;
    }
    return n;
}

void Solver1D::globalSums(double& sumD, double sumS[3], double& sumTau) const {
    sumD = 0.0; sumTau = 0.0;
    sumS[0] = sumS[1] = sumS[2] = 0.0;
    for (int i = NG; i < NG + cfg_.nx; ++i) {
        sumD   += cons_[i].D;
        sumTau += cons_[i].tau;
        for (int k = 0; k < 3; ++k) sumS[k] += cons_[i].S[k];
    }
    sumD *= dx_; sumTau *= dx_;
    for (int k = 0; k < 3; ++k) sumS[k] *= dx_;
}

}  // namespace grmhd
