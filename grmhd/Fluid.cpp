#include "Fluid.hpp"

#include <algorithm>
#include <cmath>

namespace grmhd {

const char* toString(RecoveryFailure f) {
    switch (f) {
        case RecoveryFailure::None:               return "none";
        case RecoveryFailure::NonFiniteInput:     return "non-finite input (NaN/Inf)";
        case RecoveryFailure::NonPositiveDensity: return "D <= 0";
        case RecoveryFailure::EnergyBelowMomentum:return "E <= |S| (inadmissible conserved state)";
        case RecoveryFailure::BracketFailed:      return "unable to bracket the root";
        case RecoveryFailure::NoConvergence:      return "no convergence";
        case RecoveryFailure::UnphysicalResult:   return "result outside the physical domain";
        case RecoveryFailure::NegativeInternalEnergy: return "u < 0 (conditioning limit)";
    }
    return "unknown";
}

double lorentzFactor(const PrimitiveState& P) {
    const double u2 = P.utilde[0]*P.utilde[0] + P.utilde[1]*P.utilde[1] + P.utilde[2]*P.utilde[2];
    return std::sqrt(1.0 + u2);
}

// =============================================================================
//  P -> U   (analytique)
// =============================================================================
ConservedState primitiveToConserved(const PrimitiveState& P, const IdealGasEOS& eos) {
    ConservedState U;
    const double W = lorentzFactor(P);
    const double p = eos.pressure(P.rho, P.u);
    const double h = eos.specificEnthalpy(P.rho, P.u);
    const double rhohW2 = P.rho * h * W * W;

    U.D = P.rho * W;
    // S_i = ρ h W² v_i, and v_i = ũ_i / W  (flat space: indices raised/lowered
    // by δ_ij) => S_i = ρ h W ũ_i.
    for (int i = 0; i < 3; ++i) U.S[i] = P.rho * h * W * P.utilde[i];
    U.tau = rhohW2 - p - U.D;
    return U;
}

// =============================================================================
//  U -> P   (1D inversion in pressure, bracketed + safeguarded Newton)
// =============================================================================
namespace {

// Evaluates the candidate primitive state for a trial pressure p, and returns
// the residual f(p) = p_EOS(ρ(p), u(p)) - p whose root we seek.
//
// Reconstruction chain (Valencia):
//     Z   = E + p        with E = τ + D          (= ρ h W²)
//     v²  = S²/Z²
//     W   = 1/√(1-v²)
//     ρ   = D/W
//     u   = [τ - D(W-1)]/W² - p(1 - 1/W²)   (conditioned form, see below)
struct Trial {
    double rho, u, W, v2, f;
    bool valid;
};

Trial evaluate(double p, double D, double S2, double tau, const IdealGasEOS& eos) {
    Trial t{};
    t.valid = false;

    const double E = tau + D;
    const double Z = E + p;
    if (!(Z > 0.0)) return t;

    const double S = std::sqrt(S2);
    if (Z <= S) return t;                       // impliquerait v >= 1

    t.v2 = S2 / (Z * Z);
    if (!(t.v2 < 1.0)) return t;

    t.W = 1.0 / std::sqrt(1.0 - t.v2);
    if (!std::isfinite(t.W) || t.W < 1.0) return t;

    t.rho = D / t.W;
    if (!(t.rho > 0.0)) return t;

    // INTERNAL ENERGY - form rewritten for conditioning.
    //
    // The naive form u = ρ(h - 1 - p/ρ) with h = Z/(ρW²) subtracts terms that
    // all contain the rest mass: for ρ=1e6 and u=1e-8, u is lost in the
    // rounding of ρ. Algebraically exact rewriting:
    //
    //   u = ρh - ρ - p = (E+p)/W² - D/W - p ,  then E = τ + D  gives
    //   u = [τ - D(W-1)]/W² - p(1 - 1/W²)
    //
    // At rest (W=1): u = τ EXACTLY - the rest mass no longer enters at all.
    // All that remains is the cancellation τ - D(W-1), which is the
    // irreducible physical content (energy beyond mass + kinetic).
    t.u = (tau - D * (t.W - 1.0)) / (t.W * t.W) - p * (1.0 - 1.0 / (t.W * t.W));

    t.f = eos.pressure(t.rho, t.u) - p;
    t.valid = std::isfinite(t.f);
    return t;
}

// Derivative df/dp by a relative central difference. We stay with finite
// differences rather than an analytic derivative: the derivative serves ONLY
// to accelerate Newton, never to decide convergence (guaranteed by the
// bisection). A slightly imprecise derivative costs at worst one iteration,
// it cannot produce a wrong result.
double dfdp(double p, double D, double S2, double tau, const IdealGasEOS& eos) {
    const double dp = 1e-8 * std::max(std::fabs(p), 1e-10);
    const Trial a = evaluate(p + dp, D, S2, tau, eos);
    const Trial b = evaluate(p - dp, D, S2, tau, eos);
    if (!a.valid || !b.valid) return 0.0;
    return (a.f - b.f) / (2.0 * dp);
}

}  // namespace

bool conservedToPrimitive(const ConservedState& U, const IdealGasEOS& eos,
                          PrimitiveState& P, RecoveryStatus& status) {
    status = RecoveryStatus{};

    // --- 1. Validation of the conserved state --------------------------------
    if (!std::isfinite(U.D) || !std::isfinite(U.tau) ||
        !std::isfinite(U.S[0]) || !std::isfinite(U.S[1]) || !std::isfinite(U.S[2])) {
        status.failure = RecoveryFailure::NonFiniteInput;
        return false;
    }
    if (!(U.D > 0.0)) {
        status.failure = RecoveryFailure::NonPositiveDensity;
        return false;
    }

    const double S2 = U.S[0]*U.S[0] + U.S[1]*U.S[1] + U.S[2]*U.S[2];
    const double S  = std::sqrt(S2);
    const double E  = U.tau + U.D;

    // Admissibility: E > |S| is equivalent to v < 1 for the physical solution.
    // A state violating this condition IS NOT repairable - we report it.
    if (!(E > S)) {
        status.failure = RecoveryFailure::EnergyBelowMomentum;
        return false;
    }

    // --- 2. Bracketing of the root -------------------------------------------
    // Lower bound: p >= 0 (positive pressure). The case p = 0 corresponds to
    // a cold fluid, where the root IS at p = 0: we accept it as a closed
    // bracket rather than excluding it with an arbitrary epsilon.
    double plo = 0.0;
    Trial tlo = evaluate(plo, U.D, S2, U.tau, eos);
    if (!tlo.valid) {
        status.failure = RecoveryFailure::BracketFailed;
        return false;
    }

    // Threshold "f(0) is zero up to rounding" - NOT to be tested by `== 0.0`:
    // for a cold fluid, f(0) is typically ~1e-17 and may be slightly
    // negative, which would reject a perfectly valid state.
    //
    // The correct scale is that of the ROUNDING FLOOR of f, not that of the
    // total energy. With the rewritten form, the only remaining cancellation
    // is τ - D(W-1), divided by W²; f = (Γ-1)u inherits it. Using E here (as
    // an earlier version did) overestimated the threshold by a factor D/u and
    // triggered the "cold" path on lukewarm fluids, returning u = 0 - hence a
    // relative error of exactly 1.0.
    // Estimate of the rounding floor of BOTH terms of [τ - D(W-1)]:
    //   * τ  : error ~ eps·|τ|;
    //   * D(W-1): CAREFUL, the error is NOT eps·D(W-1). W itself carries a
    //     relative error ~eps, so (W-1) carries an ABSOLUTE error ~eps·W, and
    //     the product an error ~eps·D·W. When W→1 the term D(W-1) tends to 0
    //     but its error stays ~eps·D: taking D(W-1) as the scale (earlier
    //     version) made the threshold too tight and rejected perfectly valid
    //     cold fluids.
    //   * AND ABOVE ALL the amplification by W: 1-v² is ~1/W², so the
    //     ABSOLUTE rounding of v² (~eps) becomes a RELATIVE error ~eps·W²
    //     there. W inherits a relative error ~½·eps·W², i.e. an absolute
    //     error ~½·eps·W³. The term D·W then carries an error ~½·eps·D·W³,
    //     which after division by W² leaves ~½·eps·D·W. For W~18 and D~1e4,
    //     this term is 1.9e-11 and DOMINATES the two previous ones by several
    //     orders: ignoring it (my earlier versions) underestimated the
    //     threshold by a factor ~80 and rejected states whose u is simply
    //     below the numerical floor of the conservative representation.
    const double eps = 2.220446049250313e-16;
    const double errScale = (std::fabs(U.tau) + U.D * tlo.W) / (tlo.W * tlo.W)
                          + 0.5 * U.D * tlo.W;
    const double coldTol = 16.0 * eps * (eos.gamma() - 1.0) * errScale;

    // The "cold" shortcut must apply ONLY if f(0) <= 0, that is, when the
    // bracket [0, p_hi] CANNOT be formed. If f(0) > 0, even weakly, the
    // bracket is valid: we iterate normally and recover all the precision
    // that the double allows. An earlier version forced u = 0 as soon as
    // |f(0)| <= coldTol, including for f(0) > 0, which threw away genuinely
    // available information (detected by comparing with the long double
    // oracle: a ratio discrepancy of 3.6e6 at the conditioning bound).
    if (tlo.f <= 0.0) {
        if (tlo.f >= -coldTol) {              // zero up to rounding -> cold
            P.rho = tlo.rho;
            P.u = 0.0;
            const double Z = E + plo;
            for (int i = 0; i < 3; ++i) P.utilde[i] = tlo.W * U.S[i] / Z;
            status.converged = true;
            status.residual = std::fabs(tlo.f);
            status.lorentzFactor = tlo.W;
            // Success, BUT we report that u = 0 is here the best representable
            // state and not necessarily the original state: the distinction
            // "genuinely cold fluid" / "u > 0 below the floor" is not
            // recoverable from U (see Fluid.hpp and the block D tests).
            // Non-fatal - it is for S3 to decide what to do with it.
            status.coldAtMachinePrecision = true;
            return true;
        }
        // Clearly negative: no positive pressure works, the conserved state
        // carries less energy than mass + motion.
        status.failure = RecoveryFailure::UnphysicalResult;
        status.residual = std::fabs(tlo.f);
        return false;
    }

    // Upper bound: geometric expansion until the sign changes.
    // f(p) -> (Γ-1)τ - p -> -∞ as p -> ∞, so the bound always exists for an
    // admissible state.
    double phi = std::max(1e-10, (eos.gamma() - 1.0) * std::max(U.tau, 1e-30));
    Trial thi = evaluate(phi, U.D, S2, U.tau, eos);
    int expand = 0;
    while ((!thi.valid || thi.f > 0.0) && expand < 200) {
        phi *= 2.0;
        thi = evaluate(phi, U.D, S2, U.tau, eos);
        ++expand;
    }
    if (!thi.valid || thi.f > 0.0) {
        status.failure = RecoveryFailure::BracketFailed;
        status.iterations = expand;
        return false;
    }

    // --- 3. SAFEGUARDED Newton (rtsafe) --------------------------------------
    // Maintained invariant: f(plo) > 0 > f(phi). The bisection guarantees
    // convergence, Newton provides the speed. If Newton leaves the bracket or
    // makes too little progress, we bisect - hence divergence is impossible.
    double p = 0.5 * (plo + phi);
    double dpOld = std::fabs(phi - plo);
    double dp = dpOld;
    Trial t = evaluate(p, U.D, S2, U.tau, eos);
    if (!t.valid) { p = plo; t = tlo; }

    // The residual f is a PRESSURE: its natural scale is p itself, NEVER the
    // mass density D nor the total energy. An earlier version normalised by
    // max(|p|, τ, D): for ρ=1e6 and u=1e-8, that tolerated |f| ≤ 1e-8 while
    // the root is p ≈ 3.3e-9 - the admitted error exceeded the quantity
    // sought, and the fluid at rest (a case that is nonetheless exactly
    // solvable) came out with 8e-4 of error. Criterion RELATIVE to p.
    const int maxIter = 200;
    const double tolRel = 1e-14;
    int it = 0;
    for (; it < maxIter; ++it) {
        const double d = dfdp(p, U.D, S2, U.tau, eos);

        const bool newtonOutOfRange =
            ((p - phi) * d - t.f) * ((p - plo) * d - t.f) > 0.0;
        const bool newtonTooSlow = std::fabs(2.0 * t.f) > std::fabs(dpOld * d);

        dpOld = dp;
        if (newtonOutOfRange || newtonTooSlow || d == 0.0) {
            dp = 0.5 * (phi - plo);
            p = plo + dp;
            status.usedBisection = true;
        } else {
            dp = t.f / d;
            p = p - dp;
        }

        Trial tn = evaluate(p, U.D, S2, U.tau, eos);
        if (!tn.valid) {                       // safe fallback: pure bisection
            dp = 0.5 * (phi - plo);
            p = plo + dp;
            tn = evaluate(p, U.D, S2, U.tau, eos);
            status.usedBisection = true;
            if (!tn.valid) {
                status.failure = RecoveryFailure::NoConvergence;
                status.iterations = it + 1;
                return false;
            }
        }
        t = tn;

        // Convergence RELATIVE to the pressure itself (see the comment above).
        const double pScale = std::max(std::fabs(p), 1e-300);
        if (std::fabs(t.f) <= tolRel * pScale || std::fabs(dp) <= tolRel * pScale) {
            ++it;
            break;
        }

        if (t.f > 0.0) plo = p; else phi = p;
    }

    status.iterations = it;
    status.residual = std::fabs(t.f);

    if (it >= maxIter) {
        status.failure = RecoveryFailure::NoConvergence;
        return false;
    }

    // --- 4. Check of the physical domain of the result -----------------------
    // NO correction here: we check and we report. If a floor has to apply,
    // that will be an explicit decision of the solver at S3.
    if (!(t.rho > 0.0) || !(t.v2 < 1.0) || !std::isfinite(t.W) || t.W < 1.0) {
        status.failure = RecoveryFailure::UnphysicalResult;
        status.lorentzFactor = t.W;
        return false;
    }
    if (!(t.u >= 0.0)) {
        // u is reconstructed as a DIFFERENCE between the total energy and
        // (rest mass + kinetic). When u/ρ << W², this difference is tiny
        // compared with its terms and rounding can make it slightly negative.
        // This is a CONDITIONING limit of the conservative formulation, not a
        // failure of the algorithm - we report it DISTINCTLY so that S3 can
        // apply its floor policy knowingly. No correction is made here.
        status.failure = RecoveryFailure::NegativeInternalEnergy;
        status.lorentzFactor = t.W;
        return false;
    }

    P.rho = t.rho;
    P.u   = t.u;
    const double Z = E + p;
    // v^i = S^i/Z, then ũ^i = W v^i.
    for (int i = 0; i < 3; ++i) P.utilde[i] = t.W * U.S[i] / Z;

    status.converged = true;
    status.lorentzFactor = t.W;

    // Conditioning diagnostic - a criterion carried by the RESULT, not by the
    // branch taken. A genuinely cold fluid may, depending on rounding, give a
    // slightly positive f(0): it then goes through the normal iteration and
    // comes out with u ~ 1e-17 instead of 0. In both cases u is below the
    // resolution floor and the information "truly cold or below threshold?"
    // is lost in the same way. We therefore report as soon as u is not
    // resolvable, whatever the path.

    if (t.u <= 16.0 * eps * (eos.gamma() - 1.0) * errScale)
        status.coldAtMachinePrecision = true;

    return true;
}

}  // namespace grmhd
