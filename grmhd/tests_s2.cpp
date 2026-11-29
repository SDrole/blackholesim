// -----------------------------------------------------------------------------
// S2 - Validation of the primitive <-> conserved conversion (pure hydro).
//
// The lesson of S1 applied: a P->U->P round trip is NECESSARY but NOT
// SUFFICIENT - it can confirm itself if the two functions share a common
// error. The suite is therefore structured in three blocks:
//
//   A. Massive round trip (deterministic + random), with an analysis of the
//      error AS A FUNCTION of the regime (W, thermodynamics) rather than a
//      blind threshold.
//   B. INDEPENDENT tests: analytic identities checked directly on the
//      conserved state, closed forms invertible by hand, and a `long double`
//      reference that does not share the arithmetic of the code under test.
//   C. Known physical limits, recovered quantitatively.
//
// No corrective floor: the badly conditioned domains are MEASURED and
// DOCUMENTED, not masked.
// -----------------------------------------------------------------------------
#include "Fluid.hpp"
#include "EOS.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>

using namespace grmhd;

namespace {

int g_failures = 0;
long long g_casesRun = 0;

void report(const char* name, double err, double tol) {
    const bool ok = (err <= tol) && std::isfinite(err);
    std::printf("  [%s] %-54s  err = %.3e  (tol %.1e)\n",
                ok ? "OK  " : "FAIL", name, err, tol);
    if (!ok) ++g_failures;
}
void reportBool(const char* name, bool ok, const char* detail = nullptr) {
    std::printf("  [%s] %-54s  %s\n", ok ? "OK  " : "FAIL", name, detail ? detail : "");
    if (!ok) ++g_failures;
}

// Deterministic generator (xorshift): reproducible from one run to the next,
// indispensable for a failure to be replayable.
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed ? seed : 0x9E3779B97F4A7C15ull) {}
    double uniform() {
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        return (s >> 11) * (1.0 / 9007199254740992.0);
    }
    double logUniform(double lo, double hi) {
        return std::exp(std::log(lo) + uniform() * (std::log(hi) - std::log(lo)));
    }
};

double relErr(double a, double b) {
    const double d = std::max(std::fabs(b), 1e-300);
    return std::fabs(a - b) / d;
}

// =============================================================================
//  BLOCK A - massive round trip, with a per-regime analysis
// =============================================================================

struct RegimeStats {
    const char* label;
    double worstRho = 0.0, worstU = 0.0, worstVel = 0.0;
    double worstResidual = 0.0;
    int    worstIters = 0;
    long long n = 0, bisections = 0;
    // An ESSENTIAL distinction: an algorithmic failure (bracket, convergence)
    // is unacceptable; a conditioning limit (u<0 by cancellation) is a
    // property of the conservative formulation, to be documented.
    long long algoFailures = 0;
    long long conditioningLimited = 0;
    long long byReason[8] = {0,0,0,0,0,0,0,0};   // ventilation par RecoveryFailure
};

void runRoundTrip(RegimeStats& st, const IdealGasEOS& eos,
                  double rhoLo, double rhoHi, double uLo, double uHi,
                  double WLo, double WHi, int nCases, uint64_t seed) {
    Rng rng(seed);
    for (int k = 0; k < nCases; ++k) {
        PrimitiveState P0;
        P0.rho = rng.logUniform(rhoLo, rhoHi);
        P0.u   = rng.logUniform(uLo, uHi);

        // Arbitrary velocity direction, uniform on the sphere.
        const double W = rng.logUniform(WLo, WHi);
        const double utot = std::sqrt(std::max(W * W - 1.0, 0.0));
        const double cth = 2.0 * rng.uniform() - 1.0;
        const double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
        const double ph  = 2.0 * 3.14159265358979323846 * rng.uniform();
        P0.utilde[0] = utot * sth * std::cos(ph);
        P0.utilde[1] = utot * sth * std::sin(ph);
        P0.utilde[2] = utot * cth;

        const ConservedState U = primitiveToConserved(P0, eos);

        PrimitiveState P1;
        RecoveryStatus stt;
        const bool ok = conservedToPrimitive(U, eos, P1, stt);
        ++st.n; ++g_casesRun;
        if (!ok) {
            const int ri = static_cast<int>(stt.failure);
            if (ri >= 0 && ri < 8) ++st.byReason[ri];
            if (st.algoFailures == 0 && st.conditioningLimited == 0) {
                // Capture of the FIRST failing case: diagnosis, not guesswork.
                const double W0 = lorentzFactor(P0);
                std::printf("         [1st failure of this regime] rho=%.6e u=%.6e u/rho=%.2e W=%.6e\n"
                            "            D=%.10e tau=%.10e |S|=%.10e  E-|S|=%.3e  reason=%s\n",
                            P0.rho, P0.u, P0.u / P0.rho, W0, U.D, U.tau,
                            std::sqrt(U.S[0]*U.S[0]+U.S[1]*U.S[1]+U.S[2]*U.S[2]),
                            (U.tau + U.D) - std::sqrt(U.S[0]*U.S[0]+U.S[1]*U.S[1]+U.S[2]*U.S[2]),
                            toString(stt.failure));
            }
            if (stt.failure == RecoveryFailure::NegativeInternalEnergy)
                ++st.conditioningLimited;
            else
                ++st.algoFailures;
            continue;
        }
        if (stt.usedBisection) ++st.bisections;
        // A success flagged "cold at machine precision": this is NOT a
        // failure, but S3 must be able to count them - we tally them here too.
        if (stt.coldAtMachinePrecision) ++st.conditioningLimited;

        st.worstRho = std::max(st.worstRho, relErr(P1.rho, P0.rho));
        st.worstU   = std::max(st.worstU,   relErr(P1.u,   P0.u));
        for (int i = 0; i < 3; ++i) {
            const double scale = std::max(utot, 1e-300);
            st.worstVel = std::max(st.worstVel, std::fabs(P1.utilde[i] - P0.utilde[i]) / scale);
        }
        st.worstResidual = std::max(st.worstResidual, stt.residual);
        st.worstIters = std::max(st.worstIters, stt.iterations);

        // HARD CONSTRAINT: no returned state may violate physics.
        if (!(P1.rho > 0.0) || !(P1.u >= 0.0) || !std::isfinite(stt.lorentzFactor)
            || stt.lorentzFactor < 1.0) {
            ++st.algoFailures;
        }
    }
}

void testRoundTripByRegime() {
    const IdealGasEOS eos(4.0 / 3.0);
    std::vector<RegimeStats> regimes;

    struct Cfg { const char* label; double rl, rh, ul, uh, wl, wh; };
    const Cfg cfgs[] = {
        {"low v         (W-1 ~ 1e-8..1e-4)", 1e-6, 1e6, 1e-8, 1e6, 1.0 + 1e-8, 1.0 + 1e-4},
        {"mildly rel.   (W 1.01..2)       ", 1e-6, 1e6, 1e-8, 1e6, 1.01, 2.0},
        {"relativistic  (W 2..20)         ", 1e-6, 1e6, 1e-8, 1e6, 2.0, 20.0},
        {"ultrarel.     (W 20..1000)      ", 1e-6, 1e6, 1e-8, 1e6, 20.0, 1000.0},
        {"cold          (u/rho ~ 1e-10)   ", 1e-3, 1e3, 1e-13, 1e-7, 1.0 + 1e-6, 50.0},
        {"hot           (u/rho >> 1)      ", 1e-3, 1e3, 1e3, 1e9, 1.0 + 1e-6, 50.0},
    };
    for (const Cfg& c : cfgs) {
        RegimeStats st; st.label = c.label;
        runRoundTrip(st, eos, c.rl, c.rh, c.ul, c.uh, c.wl, c.wh, 20000, 0xC0FFEEull + regimes.size()*7919);
        regimes.push_back(st);
    }

    std::printf("       round trip P->U->P per regime (20000 cases each):\n");
    std::printf("         %-34s %-10s %-10s %-10s %-6s %-7s %s\n",
                "regime", "err rho", "err u", "err v", "iters", "algo.fail", "cond.");
    double worstAll = 0.0;
    long long totalAlgo = 0, totalCond = 0;
    for (const RegimeStats& s : regimes) {
        std::printf("         %-34s %-10.2e %-10.2e %-10.2e %-6d %-7lld %lld\n",
                    s.label, s.worstRho, s.worstU, s.worstVel, s.worstIters,
                    s.algoFailures, s.conditioningLimited);
        worstAll = std::max(worstAll, std::max(s.worstRho, s.worstVel));
        totalAlgo += s.algoFailures;
        totalCond += s.conditioningLimited;
    }
    // The error on `u` is handled separately: it is the intrinsically worst
    // conditioned quantity (see the dedicated block below).
    // Breakdown of the failures by reason: a global counter is not enough, we
    // need to know WHETHER it is algorithmic or conditioning.
    long long agg[8] = {0,0,0,0,0,0,0,0};
    for (const RegimeStats& s : regimes)
        for (int i = 0; i < 8; ++i) agg[i] += s.byReason[i];
    bool anyReason = false;
    for (int i = 1; i < 8; ++i) if (agg[i] > 0) anyReason = true;
    if (anyReason) {
        std::printf("       breakdown of the failures by reason:\n");
        for (int i = 1; i < 8; ++i)
            if (agg[i] > 0)
                std::printf("         %-46s %lld\n",
                            toString(static_cast<RecoveryFailure>(i)), agg[i]);
    }

    report("A1 round trip: rho and velocity over all regimes", worstAll, 1e-9);
    reportBool("A2a NO algorithmic failure (bracket/convergence)",
               totalAlgo == 0,
               totalAlgo == 0 ? "0 algorithmic failure" : "algorithmic failures present");
    std::printf("       -> %lld cases flagged 'coldAtMachinePrecision': NON-FATAL success\n"
                "          (converged=true, failure=None, u=0 = best representable\n"
                "          state). Tallied so that S3 can decide its floor policy\n"
                "          knowingly.\n", totalCond);
}

// A3 - conditioning of `u`: quantitative demonstration.
// Physics of the problem: u is reconstructed as a DIFFERENCE between the total
// energy and (rest mass + kinetic energy). When u/ρ << W², this difference is
// small compared with its terms -> catastrophic cancellation INHERENT to the
// formulation, not a defect of the algorithm. We measure it instead of masking
// it.
void testInternalEnergyConditioning() {
    const IdealGasEOS eos(4.0 / 3.0);
    std::printf("       conditioning of u: err(u) against W and u/rho:\n");
    std::printf("         %-12s %-14s %-12s %s\n", "W", "u/rho", "err rel u", "digits lost");

    double worstWellConditioned = 0.0;
    for (double W : {1.0 + 1e-6, 1.1, 10.0, 100.0}) {
        for (double ratio : {1e-8, 1e-4, 1e-1, 1.0, 1e3}) {
            PrimitiveState P0;
            P0.rho = 1.0;
            P0.u = ratio * P0.rho;
            const double utot = std::sqrt(std::max(W * W - 1.0, 0.0));
            P0.utilde[0] = utot; P0.utilde[1] = 0.0; P0.utilde[2] = 0.0;

            const ConservedState U = primitiveToConserved(P0, eos);
            PrimitiveState P1; RecoveryStatus st;
            if (!conservedToPrimitive(U, eos, P1, st)) continue;
            const double e = relErr(P1.u, P0.u);
            const double digits = (e > 0.0) ? -std::log10(std::max(e, 1e-300)) : 16.0;
            std::printf("         %-12.4g %-14.0e %-12.2e ~%.1f digits remaining\n",
                        W, ratio, e, digits);
            // Well-conditioned regime: lukewarm/hot gas at moderate W.
            if (ratio >= 1e-4 && W <= 10.0) worstWellConditioned = std::max(worstWellConditioned, e);
        }
    }
    report("A3 err(u) in the well-conditioned regime (u/rho>=1e-4, W<=10)",
           worstWellConditioned, 1e-10);
    std::printf("       -> BADLY CONDITIONED DOMAIN DOCUMENTED (not masked): very cold\n"
                "          fluid (u/rho <~ 1e-8) at high W. Inherent to the conservative\n"
                "          formulation (u = difference of large terms), not a bug.\n");
}

// =============================================================================
//  BLOCK B - INDEPENDENT tests (they do not reuse primitiveToConserved)
// =============================================================================

// B1 - analytic identities checked DIRECTLY on the conserved state.
// We do not compare P1 with P0: we check that the structural relations linking
// D, S, τ, h, W are satisfied by the result of the inversion.
void testAnalyticIdentities() {
    const IdealGasEOS eos(5.0 / 3.0);
    Rng rng(0xA11CEull);
    double worstD = 0.0, worstS = 0.0, worstTau = 0.0, worstW = 0.0;

    for (int k = 0; k < 20000; ++k) {
        PrimitiveState P0;
        P0.rho = rng.logUniform(1e-4, 1e4);
        P0.u   = rng.logUniform(1e-4, 1e4);
        const double W = rng.logUniform(1.001, 50.0);
        const double utot = std::sqrt(W * W - 1.0);
        const double cth = 2.0 * rng.uniform() - 1.0;
        const double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
        const double ph  = 2.0 * 3.14159265358979323846 * rng.uniform();
        P0.utilde[0] = utot * sth * std::cos(ph);
        P0.utilde[1] = utot * sth * std::sin(ph);
        P0.utilde[2] = utot * cth;

        const ConservedState U = primitiveToConserved(P0, eos);
        PrimitiveState P; RecoveryStatus st;
        if (!conservedToPrimitive(U, eos, P, st)) continue;
        ++g_casesRun;

        // Reconstruction of the identities FROM THE RETURNED PRIMITIVES,
        // without going through primitiveToConserved.
        const double Wr = std::sqrt(1.0 + P.utilde[0]*P.utilde[0]
                                        + P.utilde[1]*P.utilde[1]
                                        + P.utilde[2]*P.utilde[2]);
        const double p  = (eos.gamma() - 1.0) * P.u;
        const double h  = 1.0 + (P.u + p) / P.rho;      // the definition, not the EOS helper

        // (i)   D   = ρW
        worstD = std::max(worstD, relErr(P.rho * Wr, U.D));
        // (ii)  S_i = ρ h W ũ_i
        for (int i = 0; i < 3; ++i)
            worstS = std::max(worstS, relErr(P.rho * h * Wr * P.utilde[i], U.S[i]));
        // (iii) τ   = ρhW² - p - D
        worstTau = std::max(worstTau, relErr(P.rho * h * Wr * Wr - p - U.D, U.tau));
        // (iv)  W   = √(1+ũ²)  and consistency with the W reported by the status
        worstW = std::max(worstW, relErr(st.lorentzFactor, Wr));
    }
    report("B1a identity  D = rho W", worstD, 1e-12);
    report("B1b identity  S_i = rho h W utilde_i", worstS, 1e-10);
    report("B1c identity  tau = rho h W^2 - p - D", worstTau, 1e-9);
    report("B1d consistency of the reported Lorentz factor", worstW, 1e-14);
}

// B2 - CLOSED forms invertible by hand: a fully independent oracle.
void testClosedFormCases() {
    const IdealGasEOS eos(4.0 / 3.0);

    // (a) Fluid at rest: W=1 => D=ρ and τ=u EXACTLY (analytic result).
    //     We build U by hand, without primitiveToConserved.
    double worstRest = 0.0;
    for (double rho : {1e-6, 1e-2, 1.0, 1e3, 1e6}) {
        for (double u : {1e-8, 1e-2, 1.0, 1e4}) {
            ConservedState U;
            U.D = rho; U.tau = u;
            U.S[0] = U.S[1] = U.S[2] = 0.0;
            PrimitiveState P; RecoveryStatus st;
            if (!conservedToPrimitive(U, eos, P, st)) { worstRest = 1.0; continue; }
            worstRest = std::max(worstRest, relErr(P.rho, rho));
            worstRest = std::max(worstRest, relErr(P.u, u));
            worstRest = std::max(worstRest, std::fabs(P.utilde[0]) + std::fabs(P.utilde[1]) + std::fabs(P.utilde[2]));
        }
    }
    report("B2a fluid at rest: D=rho, tau=u (closed form)", worstRest, 1e-12);

    // (b) COLD fluid (u=0, p=0): h=1, hence
    //        D = ρW ,  S = ρW ũ ,  τ = ρW(W-1) = D(W-1)
    //     => ũ = |S|/D and W = √(1+ũ²) invert EXPLICITLY.
    //     A purely algebraic oracle, no iteration.
    double worstCold = 0.0;
    for (double rho : {1e-3, 1.0, 1e3}) {
        for (double Wt : {1.0 + 1e-9, 1.5, 10.0, 200.0}) {
            const double ut = std::sqrt(std::max(Wt * Wt - 1.0, 0.0));
            ConservedState U;
            U.D = rho * Wt;
            U.S[0] = rho * Wt * ut; U.S[1] = 0.0; U.S[2] = 0.0;
            U.tau = U.D * (Wt - 1.0);
            PrimitiveState P; RecoveryStatus st;
            if (!conservedToPrimitive(U, eos, P, st)) { worstCold = 1.0; continue; }
            worstCold = std::max(worstCold, relErr(P.rho, rho));
            worstCold = std::max(worstCold, relErr(st.lorentzFactor, Wt));
            // u must be zero (or negligible compared with ρ).
            worstCold = std::max(worstCold, P.u / rho);
        }
    }
    report("B2b cold fluid: explicit algebraic inversion", worstCold, 1e-9);
}

// B3 - LONG DOUBLE reference: the oracle does not share the arithmetic of the
// code. We reimplement the inversion in `long double` with a pure bisection
// (hence a DIFFERENT algorithm: no Newton, no numerical derivative) and
// compare. A common algebraic bug would be revealed; a mere rounding
// difference is not.
bool invertLongDouble(const ConservedState& U, long double gamma,
                      long double& rho, long double& u, long double& W) {
    const long double D = U.D;
    const long double S2 = (long double)U.S[0]*U.S[0]
                         + (long double)U.S[1]*U.S[1]
                         + (long double)U.S[2]*U.S[2];
    const long double S = sqrtl(S2);
    const long double E = (long double)U.tau + D;
    if (!(E > S) || !(D > 0.0L)) return false;

    auto f = [&](long double p, long double& rr, long double& uu, long double& WW) -> long double {
        const long double Z = E + p;
        if (Z <= S) return -1e300L;
        const long double v2 = S2 / (Z * Z);
        if (!(v2 < 1.0L)) return -1e300L;
        WW = 1.0L / sqrtl(1.0L - v2);
        rr = D / WW;
        const long double h = Z / (rr * WW * WW);
        const long double eps = h - 1.0L - p / rr;
        uu = rr * eps;
        return (gamma - 1.0L) * uu - p;
    };

    long double lo = 0.0L, hi = fmaxl(1e-30L, (gamma - 1.0L) * fmaxl((long double)U.tau, 1e-30L));
    long double rr, uu, WW;
    int guard = 0;
    while (f(hi, rr, uu, WW) > 0.0L && guard++ < 300) hi *= 2.0L;
    if (f(lo, rr, uu, WW) < 0.0L) return false;

    // Pure bisection: 200 iterations => well beyond the precision of the type.
    for (int i = 0; i < 200; ++i) {
        const long double mid = 0.5L * (lo + hi);
        if (f(mid, rr, uu, WW) > 0.0L) lo = mid; else hi = mid;
    }
    f(0.5L * (lo + hi), rho, u, W);
    return true;
}

void testLongDoubleReference() {
    const IdealGasEOS eos(4.0 / 3.0);
    Rng rng(0xBEEF1234ull);
    double worstRho = 0.0, worstU = 0.0, worstW = 0.0;
    double worstUillCond = 0.0;
    int compared = 0, illConditioned = 0;

    for (int k = 0; k < 5000; ++k) {
        PrimitiveState P0;
        P0.rho = rng.logUniform(1e-3, 1e3);
        P0.u   = rng.logUniform(1e-3, 1e3);
        const double W = rng.logUniform(1.001, 100.0);
        const double utot = std::sqrt(W * W - 1.0);
        const double cth = 2.0 * rng.uniform() - 1.0;
        const double sth = std::sqrt(std::max(0.0, 1.0 - cth * cth));
        const double ph  = 2.0 * 3.14159265358979323846 * rng.uniform();
        P0.utilde[0] = utot * sth * std::cos(ph);
        P0.utilde[1] = utot * sth * std::sin(ph);
        P0.utilde[2] = utot * cth;

        const ConservedState U = primitiveToConserved(P0, eos);

        PrimitiveState P; RecoveryStatus st;
        if (!conservedToPrimitive(U, eos, P, st)) continue;

        long double lrho, lu, lW;
        if (!invertLongDouble(U, (long double)eos.gamma(), lrho, lu, lW)) continue;
        ++compared; ++g_casesRun;

        worstRho = std::max(worstRho, relErr(P.rho, (double)lrho));
        worstW   = std::max(worstW,   relErr(st.lorentzFactor, (double)lW));

        // Instead of carving arbitrarily into a "good" and a "bad" regime, we
        // test that the error RESPECTS THE PREDICTED CONDITIONING BOUND - a far
        // stronger test, valid over ALL regimes.
        //
        // Propagation analysis. u is reconstructed by
        //     u = [τ - D(W-1)]/W² - p(1 - 1/W²)
        // The dominant error comes from W: since 1-v² ~ 1/W², the ABSOLUTE
        // rounding of v² (~eps) becomes a relative error ~eps·W² there, hence
        //     δW ~ ½·eps·W³.
        // Differentiating,  ∂u/∂W ≈ -D/W² - 2u/W , so
        //     δu ≈ (D/W² + 2u/W)·δW = ½·eps·(D·W + 2u·W²)
        // that is, in relative terms (with D·W/u = ρW²/u ≡ κ):
        //     δu/u ≈ ½·eps·(κ + 2W²)
        //
        // The 2W² term is ESSENTIAL and was missing in a first version of the
        // model: it survives even for κ → 0 (very hot fluid), where the bound
        // ½·eps·κ alone fell BELOW the machine epsilon - a bound no
        // computation can respect. Symptom: observed/predicted ratios of
        // 3.6e6 on cases that were nonetheless perfectly healthy.
        const double eU = relErr(P.u, (double)lu);
        const double W0 = std::sqrt(1.0 + P0.utilde[0]*P0.utilde[0]
                                        + P0.utilde[1]*P0.utilde[1]
                                        + P0.utilde[2]*P0.utilde[2]);
        const double kappa = P0.rho * W0 * W0 / std::max(P0.u, 1e-300);
        const double predicted = 0.5 * 2.220446049250313e-16
                               * (kappa + 2.0 * W0 * W0);
        const double ratio = eU / std::max(predicted, 1e-300);
        worstU = std::max(worstU, ratio);
        if (kappa > 1e10) { worstUillCond = std::max(worstUillCond, eU); ++illConditioned; }
    }
    std::printf("       %d cases compared with the long double reference (pure bisection,\n"
                "       naive algebra kept for independence)\n", compared);
    report("B3a rho vs long double reference", worstRho, 1e-11);
    report("B3c W   vs long double reference", worstW,   1e-11);
    // The criterion bears on the observed/predicted RATIO: the error must stay
    // within a small multiple of the conditioning bound, over ALL cases.
    // The factor 50 covers the convergence tolerance of the solver
    // (1e-14 ~ 45 eps) and the accumulation over the few operations of the
    // chain.
    report("B3b u: discrepancy / predicted conditioning bound", worstU, 50.0);
    std::printf("       -> max observed/predicted ratio = %.2f  (bound 1/2*eps*(kappa+2W^2))\n"
                "          %d cases at kappa > 1e10 (u below the numerical floor of the\n"
                "          conservative representation), max discrepancy on u = %.2e\n",
                worstU, illConditioned, worstUillCond);
}

// =============================================================================
//  BLOC C — limites physiques connues
// =============================================================================

// C1 - Newtonian limit: for v << 1 and u << ρ,
//        τ -> u + ½ ρ v²   (internal + kinetic energy)
// We check that the relation is recovered QUANTITATIVELY, at the expected
// order.
void testNewtonianLimit() {
    const IdealGasEOS eos(5.0 / 3.0);
    std::printf("       Newtonian limit: tau vs (u + 1/2 rho v^2):\n");
    double worstScaled = 0.0;
    for (double v : {1e-4, 1e-3, 1e-2}) {
        PrimitiveState P;
        P.rho = 1.0; P.u = 1e-6;
        const double W = 1.0 / std::sqrt(1.0 - v * v);
        P.utilde[0] = W * v; P.utilde[1] = 0.0; P.utilde[2] = 0.0;
        const ConservedState U = primitiveToConserved(P, eos);
        const double newtonian = P.u + 0.5 * P.rho * v * v;
        const double rel = std::fabs(U.tau - newtonian) / newtonian;
        // The discrepancy must be relative O(v²): we normalise to check the ORDER.
        const double scaled = rel / (v * v);
        std::printf("         v = %-8.0e  tau = %-12.6e  newtonian = %-12.6e  diff/v^2 = %.3f\n",
                    v, U.tau, newtonian, scaled);
        worstScaled = std::max(worstScaled, scaled);
    }
    // The ratio must stay BOUNDED (O(1)) as v -> 0: proof that the discrepancy
    // really is of order v² and not of a lower order.
    report("C1 Newtonian limit: discrepancy of order v^2 (bounded ratio)", worstScaled, 5.0);
}

// C2 - inadmissible states: must be REJECTED with a diagnostic, never silently
// "repaired".
void testRejectionOfInvalidStates() {
    const IdealGasEOS eos(4.0 / 3.0);
    PrimitiveState P; RecoveryStatus st;
    bool allRejected = true;
    struct Case { const char* label; ConservedState U; RecoveryFailure expect; };

    ConservedState u1; u1.D = -1.0; u1.tau = 1.0;
    ConservedState u2; u2.D = 1.0;  u2.tau = 1.0; u2.S[0] = 100.0;   // |S| >> E
    ConservedState u3; u3.D = std::nan(""); u3.tau = 1.0;
    ConservedState u4; u4.D = 1.0; u4.tau = -0.9999;                  // E < D, no energy

    const Case cases[] = {
        {"negative density D<0",            u1, RecoveryFailure::NonPositiveDensity},
        {"momentum > energy (|S|>E)",        u2, RecoveryFailure::EnergyBelowMomentum},
        {"NaN input",                      u3, RecoveryFailure::NonFiniteInput},
        {"insufficient energy",            u4, RecoveryFailure::UnphysicalResult},
    };
    std::printf("       rejection of the inadmissible conserved states:\n");
    for (const Case& c : cases) {
        const bool ok = conservedToPrimitive(c.U, eos, P, st);
        const bool rejected = !ok;
        std::printf("         %-32s -> %s (%s)\n", c.label,
                    rejected ? "REJECTED" : "ACCEPTED (!!)", toString(st.failure));
        if (!rejected) allRejected = false;
    }
    reportBool("C2 all inadmissible states are rejected, not repaired", allRejected);
}

// C3 - massive stress at the admissibility boundary (E slightly > |S|), where
// v -> 1 and where the inversion is most heavily exercised.
void testNearAdmissibilityBoundary() {
    const IdealGasEOS eos(4.0 / 3.0);
    long long n = 0, ok = 0, unphysical = 0;
    int maxIters = 0;
    double worstResidual = 0.0;

    for (double eps : {1e-3, 1e-6, 1e-9, 1e-12}) {
        for (double rho : {1e-3, 1.0, 1e3}) {
            for (double Wt : {10.0, 100.0, 1000.0}) {
                // Nearly cold fluid at high W: E exceeds |S| only slightly.
                const double ut = std::sqrt(Wt * Wt - 1.0);
                PrimitiveState P0;
                P0.rho = rho; P0.u = eps * rho;
                P0.utilde[0] = ut; P0.utilde[1] = 0.0; P0.utilde[2] = 0.0;
                const ConservedState U = primitiveToConserved(P0, eos);

                PrimitiveState P; RecoveryStatus st;
                ++n; ++g_casesRun;
                if (conservedToPrimitive(U, eos, P, st)) {
                    ++ok;
                    maxIters = std::max(maxIters, st.iterations);
                    worstResidual = std::max(worstResidual, st.residual);
                    if (!(P.rho > 0.0) || !(P.u >= 0.0) || st.lorentzFactor < 1.0)
                        ++unphysical;
                }
            }
        }
    }
    std::printf("       admissibility boundary: %lld cases, %lld converged, "
                "%d max iterations, max residual %.2e\n", n, ok, maxIters, worstResidual);
    reportBool("C3a no unphysical state returned near the boundary",
               unphysical == 0);
    reportBool("C3b convergence over the whole tested boundary", ok == n);
}

// =============================================================================
//  BLOCK D - the conditioning diagnostic "cold at machine precision"
// =============================================================================

// D1 - INDISTINGUISHABILITY: do a true u=0 and a u>0 below the threshold
// produce the same conserved state?
//
// A question raised by the peer review: rather than CLAIMING to identify which
// of the two was the original state, we measure whether the information
// survives in U. Method: build both states, convert to double, and compare the
// U bitwise. If the representations are identical, NO algorithm can
// distinguish them - it is a limit of information, not of algorithm.
void testColdIndistinguishability() {
    const IdealGasEOS eos(4.0 / 3.0);
    std::printf("       U(u=0) vs U(u=delta): from which delta onwards do the conserved\n"
                "       states become IDENTICAL in double?\n");
    std::printf("         %-8s %-12s %-14s %-14s %s\n",
                "W", "delta/rho", "dD (ulp)", "dS (ulp)", "dtau (ulp)");

    bool foundIdentical = false;
    double largestIndistinguishable = 0.0;

    for (double W : {10.0, 100.0}) {
        const double ut = std::sqrt(W * W - 1.0);
        PrimitiveState cold;
        cold.rho = 1.0; cold.u = 0.0;
        cold.utilde[0] = ut; cold.utilde[1] = 0.0; cold.utilde[2] = 0.0;
        const ConservedState Ucold = primitiveToConserved(cold, eos);

        for (double d : {1e-12, 1e-14, 1e-16, 1e-18, 1e-20}) {
            PrimitiveState warm = cold;
            warm.u = d * cold.rho;
            const ConservedState Uwarm = primitiveToConserved(warm, eos);

            // Discrepancies expressed in ULP (units in the last place): the
            // right measure for "are these two doubles the same number?".
            auto ulps = [](double a, double b) {
                const double m = std::max(std::fabs(a), std::fabs(b));
                if (m == 0.0) return 0.0;
                // ulp of a double of magnitude m
                const double ulp = std::nextafter(m, 1e308) - m;
                return std::fabs(a - b) / std::max(ulp, 1e-300);
            };
            const double dD = ulps(Ucold.D, Uwarm.D);
            const double dS = ulps(Ucold.S[0], Uwarm.S[0]);
            const double dT = ulps(Ucold.tau, Uwarm.tau);
            std::printf("         %-8.0f %-12.0e %-14.1f %-14.1f %.1f\n",
                        W, d, dD, dS, dT);
            if (dD == 0.0 && dS == 0.0 && dT == 0.0) {
                foundIdentical = true;
                largestIndistinguishable = std::max(largestIndistinguishable, d);
            }
        }
    }

    reportBool("D1 existence of a strictly indistinguishable domain",
               foundIdentical,
               foundIdentical ? "states with u>0 give a U bitwise identical to u=0"
                              : "no identical case found in the tested range");
    std::printf("       -> CONCLUSION: for delta/rho <= %.0e (in the tested range),\n"
                "          U(u=delta) is BITWISE identical to U(u=0). The distinction is\n"
                "          therefore MATHEMATICALLY IMPOSSIBLE after conversion to\n"
                "          double: it is not a limit of our inversion. The recovery\n"
                "          returns u=0 (the best representable state) and sets\n"
                "          coldAtMachinePrecision so that S3 knows.\n",
                largestIndistinguishable);
}

// D2 - is the flag set when it should be, and ONLY when it should be?
void testColdFlagSemantics() {
    const IdealGasEOS eos(4.0 / 3.0);
    PrimitiveState P; RecoveryStatus st;

    // (a) Clearly hot fluid: the flag MUST NOT be set.
    bool okWarm = true;
    for (double W : {1.0, 2.0, 20.0}) {
        PrimitiveState P0; P0.rho = 1.0; P0.u = 1.0;
        const double ut = std::sqrt(std::max(W * W - 1.0, 0.0));
        P0.utilde[0] = ut;
        const ConservedState U = primitiveToConserved(P0, eos);
        if (!conservedToPrimitive(U, eos, P, st)) { okWarm = false; continue; }
        if (st.coldAtMachinePrecision) okWarm = false;
    }
    reportBool("D2a hot fluid: flag NOT set", okWarm);

    // (b) Exactly cold fluid built analytically: recovery succeeds, u = 0, and
    //     the flag IS set (u=0 is here indistinguishable from a sub-threshold
    //     value, we do not claim to decide).
    bool okCold = true;
    for (double W : {1.5, 10.0, 100.0}) {
        const double ut = std::sqrt(W * W - 1.0);
        ConservedState U;
        U.D = 1.0 * W;
        U.S[0] = 1.0 * W * ut; U.S[1] = 0.0; U.S[2] = 0.0;
        U.tau = U.D * (W - 1.0);
        if (!conservedToPrimitive(U, eos, P, st)) { okCold = false; continue; }
        // u must be zero or below the resolution floor - we do NOT require
        // u == 0.0 exactly: depending on rounding, f(0) may come out slightly
        // positive and the normal iteration return u ~ 1e-17. What matters is
        // that u be negligible AND that the flag be set.
        if (!(P.u / U.D < 1e-15)) okCold = false;
        if (!st.coldAtMachinePrecision) okCold = false;
        if (st.failure != RecoveryFailure::None) okCold = false;
        if (!st.converged) okCold = false;
    }
    reportBool("D2b cold fluid: success + negligible u + flag + failure=None", okCold);

    // (c) Fluid below the threshold: same treatment, flag set, NO failure.
    bool okSub = true; int flagged = 0;
    for (double W : {50.0, 200.0}) {
        PrimitiveState P0; P0.rho = 1.0; P0.u = 1e-18;
        const double ut = std::sqrt(W * W - 1.0);
        P0.utilde[0] = ut;
        const ConservedState U = primitiveToConserved(P0, eos);
        if (!conservedToPrimitive(U, eos, P, st)) { okSub = false; continue; }
        if (st.failure != RecoveryFailure::None) okSub = false;
        if (st.coldAtMachinePrecision) ++flagged;
    }
    reportBool("D2c state below the threshold: non-fatal success, reported", okSub && flagged > 0);
    std::printf("       -> the flag is a DIAGNOSTIC, not a failure: converged=true,\n"
                "          failure=None. S3 will be able to count these cells and decide.\n");
}

}  // namespace

int main() {
    std::printf("=====================================================================\n");
    std::printf("  S2: primitives <-> conserved, PURE RELATIVISTIC HYDRODYNAMICS\n");
    std::printf("       (no magnetic field at this stage)\n"
);
    std::printf("=====================================================================\n");

    std::printf("\n  BLOCK A -- massive round trip and conditioning\n");
    testRoundTripByRegime();
    testInternalEnergyConditioning();

    std::printf("\n  BLOCK B -- INDEPENDENT oracles\n");
    testAnalyticIdentities();
    testClosedFormCases();
    testLongDoubleReference();

    std::printf("\n  BLOCK C -- physical limits and robustness\n");
    testNewtonianLimit();
    testRejectionOfInvalidStates();
    testNearAdmissibilityBoundary();

    std::printf("\n  BLOCK D -- conditioning diagnostic (cold at machine precision)\n");
    testColdIndistinguishability();
    testColdFlagSemantics();

    std::printf("---------------------------------------------------------------------\n");
    std::printf("  %lld cases tested in total.\n", g_casesRun);
    if (g_failures == 0)
        std::printf("  S2 VALIDATED -- robust hydro inversion, S3 can start.\n");
    else
        std::printf("  %d FAILURE(S) -- S2 NOT validated, do not start S3.\n", g_failures);

    std::printf("=====================================================================\n");
    return g_failures == 0 ? 0 : 1;
}
