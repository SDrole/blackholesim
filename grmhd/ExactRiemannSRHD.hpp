#pragma once

namespace grmhd {

// -----------------------------------------------------------------------------
// INDEPENDENT ORACLE - EXACT solution of the 1D SRHD Riemann problem
// (ideal Γ-law gas, purely normal velocities).
//
// Role: to provide a reference truth for validating the numerical solver,
// WITHOUT sharing either its algebra or its algorithm. The numerical solver
// does finite volumes + HLLE + PLM; this oracle does exact waves + a root
// search on the contact pressure. No common code apart from the trivial EOS.
//
// Structure of the solution (classical): two non-linear waves (shock or
// rarefaction) separated by a contact discontinuity. We look for p* such that
// the velocity behind the left wave equals the one behind the right wave:
//        v_L(p*) = v_R(p*)
//
// * RAREFACTION: CLOSED form, obtained by analytic integration of
//        dv/(1-v²) = sign · dp/(ρ h c_s)
//   along the isentrope. For a Γ-law one shows (detailed derivation in the
//   .cpp) that dp/(ρhc_s) = 2 dc_s/(Γ-1-c_s²), hence
//        (1+v)/(1-v) = [(1+v_K)/(1-v_K)] · exp(2·sign·[g(c_s) - g(c_K)])
//        g(c) = (1/√(Γ-1)) · ln[(√(Γ-1)+c)/(√(Γ-1)-c)]
//   This form is exact to machine precision: the word "EXACT" is therefore
//   justified, with no residual quadrature error.
//   A parameterisable RK4 variant is kept ONLY as an independent
//   cross-check (two distinct derivations must converge towards each other
//   - convergence study in the tests).
//
// * SHOCK: relativistic Rankine-Hugoniot conditions through the Taub
//   adiabat. SIGNED MASS FLUX: the proper mass flux j = ±√[(p₂-p₁)/
//   (h₁/ρ₁ - h₂/ρ₂)] carries the sign of the FAMILY (- on the left, + on the
//   right). Taking only its modulus amounts to applying the jump relation of
//   the right wave to both families - the error is invisible on a classical
//   shock tube (whose left wave is a rarefaction) but makes any two-shock
//   problem WRONG. Non-regression test: a symmetric head-on collision must
//   give v* = 0 EXACTLY.
//        h² - h_K² = (h/ρ + h_K/ρ_K)(p - p_K)
//   solved for h (hence ρ), then proper mass flux and post-shock velocity.
//   The jump relations are VERIFIED NUMERICALLY in the tests
//   (continuity of ρWu^x, T^xx, T^{0x} across the shock): if a formula were
//   mis-transcribed, the test fails. The oracle does not self-certify.
// -----------------------------------------------------------------------------

struct RiemannState {
    double rho = 0.0;
    double p   = 0.0;
    double v   = 0.0;    // normal velocity (x)

};

// Cause of failure. `ok == false` must always come with a cause: an oracle
// that fails without saying why is as unusable as an oracle that lies.
enum class RiemannFailure {
    None = 0,
    InvalidInput,      // ρ ≤ 0, p < 0, |v| ≥ 1, non-finite input
    VacuumFormed,      // outside the domain: double rarefaction creating vacuum
    NoBracket,         // impossible to bracket the root
    NotConverged       // bracketed but not solved to the tolerance
};

const char* toString(RiemannFailure f);

struct ExactRiemannSolution {
    bool   ok      = false;
    RiemannFailure failure = RiemannFailure::None;
    double pStar   = 0.0;   // pressure at the contact
    double vStar   = 0.0;   // velocity of the contact
    double rhoStarL = 0.0;  // density to the left of the contact
    double rhoStarR = 0.0;  // density to the right of the contact
    int    iterations = 0;
    double residual = 0.0;
};

// -----------------------------------------------------------------------------
// DOMAIN OF VALIDITY of solveExactRiemannSRHD
// -----------------------------------------------------------------------------
// COVERED: rarefaction/shock on the left × rarefaction/shock on the right, as
// long as an intermediate region of STRICTLY POSITIVE pressure exists.
//
// NOT COVERED: VACUUM formation. Two states receding fast enough that the two
// rarefaction fans can no longer meet create a region of vacuum between them;
// the structure of the solution changes (there is no longer a contact
// discontinuity) and the equation v_L(p*) = v_R(p*) has no root any more.
// This case is DETECTED and REJECTED (`ok=false`, `VacuumFormed`), never
// approximated.
//
// VACUUM CRITERION (exact, derived from the Riemann invariant used above, so
// consistent with the rarefaction branch by construction). Integrating
//   artanh(v) = artanh(v_K) + sign·[g(c_s) - g(c_K)]
// down to c_s → 0 (zero pressure), the left state reaches at most
//   v_L^vac = tanh[artanh(v_L) + g(c_L)]     (it accelerates towards +x)
// and the right state at least
//   v_R^vac = tanh[artanh(v_R) - g(c_R)]     (it accelerates towards -x)
// The fans still meet as long as v_L^vac > v_R^vac. Vacuum therefore appears
// iff
//        artanh(v_R) - artanh(v_L)  ≥  g(c_L) + g(c_R)
// where g(c) = (2/√(Γ-1))·artanh(c/√(Γ-1)).
//
// INDEPENDENT CHECK - Newtonian limit. When c → 0,
// g(c) = (2/√(Γ-1))·artanh(c/√(Γ-1)) → 2c/(Γ-1), and artanh(v) → v, so the
// criterion gives back  v_R - v_L ≥ 2(c_L + c_R)/(Γ-1): exactly the classical
// vacuum condition (Toro, "Riemann Solvers and Numerical Methods", §4.6).
// This limit is VERIFIED NUMERICALLY in the tests, it is not merely asserted
// here.
// -----------------------------------------------------------------------------

// True if (L, R) forms vacuum. Exposed so that it can be tested independently
// of the solver (and so that the Newtonian limit is checkable).
bool riemannVacuumForms(const RiemannState& L, const RiemannState& R, double gamma);

// Solves the Riemann problem. gamma = adiabatic index.
ExactRiemannSolution solveExactRiemannSRHD(const RiemannState& L,
                                           const RiemannState& R,
                                           double gamma);

// Samples the self-similar solution at the point xi = (x - x0)/t.
// Returns the exact state (rho, p, v) there.
RiemannState sampleExactRiemannSRHD(const ExactRiemannSolution& sol,
                                    const RiemannState& L, const RiemannState& R,
                                    double gamma, double xi);

// Exposed for the tests that verify the jump relations:
// post-shock state and shock speed, for a wave propagating into the state
// `pre` towards a pressure `pPost`. `sign` = -1 for the left wave, +1 right.
struct ShockResult {
    bool ok = false;
    double rhoPost = 0.0, vPost = 0.0, shockSpeed = 0.0;
};
ShockResult shockBranch(const RiemannState& pre, double pPost, double gamma, int sign);

// --- Exposed for the convergence study of the oracle itself -----------------
// Closed form (the one actually used by the solver).
double rarefactionVelocityAnalytic(const RiemannState& pre, double pPost,
                                   double gamma, int sign);
// RK4 quadrature with N steps - serves ONLY to check that the closed form is
// indeed the limit of the numerical integration as N -> ∞.
double rarefactionVelocityRK4(const RiemannState& pre, double pPost,
                              double gamma, int sign, int N);
// Counter of velocity-guard triggers inside the quadrature.
// Must stay at 0: no test may pass thanks to a clamp.

long long rarefactionClampHits();
void resetRarefactionClampHits();

}  // namespace grmhd
