// -----------------------------------------------------------------------------
// S1 - CONSOLIDATION before building the whole solver on this geometry.
//
// Two blocks:
//
//  A. VERIFICATION OF THE DIFFERENTIATION SCHEME of the Christoffel symbols
//     The S1 tests validated the *consequences* (geodesics). Here we validate
//     the *computation of the derivatives itself*, against an independent
//     reference at machine precision: COMPLEX-STEP differentiation
//     f'(x) = Im[f(x+ih)]/h + O(h²).
//     Unlike finite differences, it performs no subtraction of nearby values:
//     no catastrophic cancellation, so we can take h = 1e-200 and obtain the
//     exact derivative up to rounding errors. It is an oracle genuinely
//     independent of the scheme under test.
//
//  B. CROSS VALIDATION Kerr-Schild ↔ Boyer-Lindquist
//     The BL ray tracer of blackholesim (src/Metric.cpp, src/Geodesic.cpp) is
//     an INDEPENDENT implementation, already validated in production by the
//     conservation of the Carter constant (~1e-8). We use it as an external
//     oracle: the same physical geodesics, two formalisms (canonical
//     Hamiltonian in BL vs the geodesic equation with Christoffel symbols in
//     KS), and we require the discrepancy to CONVERGE at the order of the
//     scheme as the step decreases.
//
//     Transformation BL -> KS (same r and θ; only t and φ differ):
//        dt_KS = dt_BL + (2Mr/Δ) dr ,  dφ_KS = dφ_BL + (a/Δ) dr
//     hence for a contravariant vector:
//        p^t_KS = p^t_BL + (2Mr/Δ) p^r ,  p^φ_KS = p^φ_BL + (a/Δ) p^r
//        p^r and p^θ are UNCHANGED  -> directly comparable, with no
//        transformation, which removes any risk of a conversion error in the
//        test itself.
//     Δ → 0 at the horizon: the transformation is singular there (that is the
//     very reason for KS), so BL can serve as an oracle only outside.
// -----------------------------------------------------------------------------
#include "KerrSchild.hpp"
#include "Coordinates.hpp"

#include "Metric.hpp"      // bhsim::Kerr        (oracle BL)
#include "Geodesic.hpp"    // bhsim::geodesicRHS (oracle BL)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

using namespace grmhd;

namespace {

int g_failures = 0;

void report(const char* name, double err, double tol) {
    const bool ok = (err <= tol) && std::isfinite(err);
    std::printf("  [%s] %-52s  err = %.3e  (tol %.1e)\n",
                ok ? "OK  " : "FAIL", name, err, tol);
    if (!ok) ++g_failures;
}

// =============================================================================
//  BLOCK A - differentiation scheme
// =============================================================================

using cplx = std::complex<double>;

// Derivatives ∂_r g_μν and ∂_θ g_μν by complex step (exact reference).
void metricDerivComplexStep(double r, double theta, double M, double a,
                            double dgdr[4][4], double dgdth[4][4]) {
    const double h = 1e-200;   // no risk of cancellation: no subtraction

    {   // ∂/∂r : r -> r + ih
        cplx gc[4][4];
        const cplx rr(r, h);
        const cplx st(std::sin(theta), 0.0), ct(std::cos(theta), 0.0);
        metricFromTrig<cplx>(rr, st, ct, cplx(M, 0.0), cplx(a, 0.0), gc);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                dgdr[i][j] = gc[i][j].imag() / h;
    }
    {   // ∂/∂θ: θ -> θ + ih, propagated analytically through complex sin/cos
        cplx gc[4][4];
        const cplx th(theta, h);
        const cplx st = std::sin(th), ct = std::cos(th);
        metricFromTrig<cplx>(cplx(r, 0.0), st, ct, cplx(M, 0.0), cplx(a, 0.0), gc);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                dgdth[i][j] = gc[i][j].imag() / h;
    }
}

// A1 - the centred finite differences of the module vs the complex step.
// Validates the computation of the derivatives DIRECTLY, not only its
// consequences.
void testDerivativesVsComplexStep() {
    double worstR = 0.0, worstT = 0.0;
    const double spins[]  = {0.0, 0.5, 0.9, 0.998};
    const double radii[]  = {1.2, 2.0, 5.0, 20.0, 200.0};
    // We stay a reasonable distance from the axis: see A3 for its treatment.
    const double thetas[] = {0.25, 0.8, kPi / 2.0, 2.3, kPi - 0.25};

    for (double a : spins) {
        KerrSchild ks(1.0, a);
        for (double r : radii) {
            for (double th : thetas) {
                double dg[4][4][4];
                ks.metricDerivatives(r, th, dg);

                double refR[4][4], refT[4][4];
                metricDerivComplexStep(r, th, 1.0, a, refR, refT);

                double scale = 0.0;
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        scale = std::max(scale, std::max(std::fabs(refR[i][j]),
                                                          std::fabs(refT[i][j])));
                scale = std::max(scale, 1e-30);

                for (int i = 0; i < 4; ++i) {
                    for (int j = 0; j < 4; ++j) {
                        worstR = std::max(worstR, std::fabs(dg[1][i][j] - refR[i][j]) / scale);
                        worstT = std::max(worstT, std::fabs(dg[2][i][j] - refT[i][j]) / scale);
                    }
                }
            }
        }
    }
    // Centred differences O(h²) with h~1e-6 => ~1e-12 expected, plus rounding.
    report("A1a d_r g: finite differences vs complex step", worstR, 1e-8);
    report("A1b d_th g: finite differences vs complex step", worstT, 1e-8);
}

// A2 - sensitivity of Γ to the step h: a sweep over several decades.
// Must exhibit the classical V curve (truncation O(h²) decreasing, rounding
// O(eps/h) increasing) with a plateau around the optimum ~eps^(1/3).
// The aim is to VERIFY that the chosen h (1e-6) lies in the plateau, not to
// obtain a magic number.
void testStepSensitivity() {
    const double r = 4.0, th = 1.0, a = 0.9;
    double refR[4][4], refT[4][4];
    metricDerivComplexStep(r, th, 1.0, a, refR, refT);

    std::printf("       sweep of the step h (derivative d_r g, spin 0.9, r=4, th=1):\n");
    double bestErr = 1e30; double bestH = 0.0;
    double errAtProduction = 0.0;
    for (double h = 1e-2; h > 1e-12; h *= 0.1) {
        double gp[4][4], gm[4][4];
        KerrSchild ks(1.0, a);
        ks.metricCovariant(r + h, th, gp);
        ks.metricCovariant(r - h, th, gm);
        double worst = 0.0, scale = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                scale = std::max(scale, std::fabs(refR[i][j]));
        scale = std::max(scale, 1e-30);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                worst = std::max(worst, std::fabs((gp[i][j] - gm[i][j]) / (2.0 * h) - refR[i][j]) / scale);
        std::printf("         h = %.0e  ->  err = %.3e\n", h, worst);
        if (worst < bestErr) { bestErr = worst; bestH = h; }
        // production h: 1e-6 * max(|r|,1) = 4e-6 here; we record 1e-6.
        if (std::fabs(h - 1e-6) < 1e-18) errAtProduction = worst;
    }
    std::printf("       empirical optimum: h = %.0e (err %.2e); production h = 1e-6\n",
                bestH, bestErr);
    // Requirement: the production h must be within ~3 orders of magnitude of
    // the optimum - that is, in the plateau, not on a flank.
    report("A2 production h inside the plateau of the sweep",
           errAtProduction / std::max(bestErr, 1e-30), 1e3);
}

// A3 - behaviour near the polar axis.
//
// INITIAL DIAGNOSIS WRONG, CORRECTED AFTER PEER REVIEW (2026-08-25).
// The first version claimed that crossing the axis through θ-h caused a
// "non-analytic reflection" through |sinθ|, and deduced from it a mesh
// constraint θ ≥ 1e-2 rad. That is WRONG, for two reasons:
//
//  (1) In metricFromTrig, `st` appears ONLY through `s2 = st*st`, and `ct`
//      only through `ct*ct`. The square erases the absolute value:
//          (|sin θ|)² = sin²θ  exactly.
//      The components of g are therefore functions of sin²θ and cos²θ, i.e.
//      EVEN and analytic functions of θ around 0. Crossing the axis produces
//      no reflection: g(-θ) = g(θ) is the right continuation.
//      (The 1e-14 floor only activates for θ < 1e-14 anyway.)
//
//  (2) Since g is even, ∂_θ g is ODD, so ∂_θ g → 0 on the axis. The former
//      test normalised the absolute error by max|∂_θ g_ref| - a reference that
//      vanishes. The "degradation" observed was therefore only a problem of
//      CONDITIONING OF THE DIAGNOSTIC, not of the scheme.
//
// This test now measures the three quantities separately so that the data
// decides: absolute error, error relative to the vanishing reference (badly
// conditioned), and error relative to a metric scale that does NOT vanish
// (max|g|, dimensionally homogeneous since θ is dimensionless). Then it tests
// what really matters for the solver: the Christoffel symbols.
void testAxisProximity() {
    const double a = 0.9, r = 4.0;
    KerrSchild ks(1.0, a);

    // --- A3a: is g EVEN around the axis? (refutes the reflection) -----------
    double worstParity = 0.0;
    for (double th : {1e-7, 1e-5, 1e-3, 1e-2, 0.1}) {
        double gp[4][4], gm[4][4];
        ks.metricCovariant(r, th, gp);
        ks.metricCovariant(r, -th, gm);
        double scale = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) scale = std::max(scale, std::fabs(gp[i][j]));
        scale = std::max(scale, 1e-30);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                worstParity = std::max(worstParity, std::fabs(gp[i][j] - gm[i][j]) / scale);
    }
    report("A3a g(-theta) == g(theta): no reflection at the axis", worstParity, 1e-15);

    // --- A3b: the three error metrics, side by side -------------------------
    std::printf("       d_th g near the axis -- three normalisations:\n");
    std::printf("         %-10s %-12s %-14s %-14s %s\n",
                "theta", "|err| abs", "rel/|d_th g|", "rel/max|g|", "max|d_th g_ref|");
    double worstAbs = 0.0, worstVsG = 0.0;
    for (double th : {1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1}) {
        double dg[4][4][4];
        ks.metricDerivatives(r, th, dg);
        double refR[4][4], refT[4][4];
        metricDerivComplexStep(r, th, 1.0, a, refR, refT);
        double gg[4][4];
        ks.metricCovariant(r, th, gg);

        double absErr = 0.0, refScale = 0.0, gScale = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) {
                absErr   = std::max(absErr, std::fabs(dg[2][i][j] - refT[i][j]));
                refScale = std::max(refScale, std::fabs(refT[i][j]));
                gScale   = std::max(gScale, std::fabs(gg[i][j]));
            }
        const double relRef = absErr / std::max(refScale, 1e-300);
        const double relG   = absErr / std::max(gScale, 1e-300);
        std::printf("         %-10.0e %-12.3e %-14.3e %-14.3e %.3e\n",
                    th, absErr, relRef, relG, refScale);
        worstAbs = std::max(worstAbs, absErr);
        worstVsG = std::max(worstVsG, relG);
    }
    // VERDICT expected if the objection is correct: |err| abs and rel/max|g|
    // stay ~flat over 6 decades, while rel/|d_th g| blows up because its
    // denominator tends to 0.
    report("A3b ABSOLUTE error of d_th g bounded up to the axis", worstAbs, 1e-7);
    report("A3c error relative to max|g| (non-vanishing scale)", worstVsG, 1e-9);

    // --- A3d: what really matters for the solver, the Christoffel symbols ---
    // Γ ~ g⁻¹ ∂g, and g^{φφ} ~ 1/(Σ sin²θ) diverges on the axis: THAT is where
    // a real conditioning problem would arise, not in ∂g. We compare the Γ
    // from the finite differences with those from the complex step (exact).
    std::printf("       relative error on the Christoffel symbols near the axis:\n");
    double worstGamma = 0.0;
    for (double th : {1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 0.5}) {
        Metric4 m;
        if (!ks.metricAt(r, th, m)) continue;

        double refR[4][4], refT[4][4];
        metricDerivComplexStep(r, th, 1.0, a, refR, refT);
        double dgRef[4][4][4] = {};
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) { dgRef[1][i][j] = refR[i][j]; dgRef[2][i][j] = refT[i][j]; }

        double Gref[4][4][4];
        for (int l = 0; l < 4; ++l)
            for (int mu = 0; mu < 4; ++mu)
                for (int nu = 0; nu < 4; ++nu) {
                    double s = 0.0;
                    for (int sg = 0; sg < 4; ++sg)
                        s += m.ginv[l][sg] * (dgRef[mu][sg][nu] + dgRef[nu][sg][mu] - dgRef[sg][mu][nu]);
                    Gref[l][mu][nu] = 0.5 * s;
                }

        double Gfd[4][4][4];
        if (!ks.christoffel(r, th, Gfd)) continue;

        double err = 0.0, scale = 0.0;
        for (int l = 0; l < 4; ++l)
            for (int mu = 0; mu < 4; ++mu)
                for (int nu = 0; nu < 4; ++nu) {
                    err   = std::max(err, std::fabs(Gfd[l][mu][nu] - Gref[l][mu][nu]));
                    scale = std::max(scale, std::fabs(Gref[l][mu][nu]));
                }
        const double rel = err / std::max(scale, 1e-300);
        std::printf("         theta = %-8.0e  err_rel(Gamma) = %.3e   (max|Gamma| = %.3e)\n",
                    th, rel, scale);
        worstGamma = std::max(worstGamma, rel);
    }
    report("A3d Christoffels: relative error bounded up to 1e-5 rad", worstGamma, 1e-8);
}

// =============================================================================
//  BLOCK B - cross validation KS <-> BL
// =============================================================================

struct GeoIC {
    double a;          // spin
    double r0, th0;    // position initiale
    double pr, pth;    // composantes contravariantes p^r, p^θ
    double pphi;       // p^φ (en KS)
    const char* label;
};

// Integrates in KS with the geodesic equation + Christoffel symbols (NEW
// code), fixed RK4 step. Returns the final state and the invariant drifts.
struct KSResult { double r, th, pr, pth; double dE, dL, dNull; bool ok; };

KSResult integrateKS(const KerrSchild& ks, const GeoIC& ic, double dl, int nsteps) {
    KSResult out{};
    double x[4] = {0.0, ic.r0, ic.th0, 0.0};
    double p[4] = {0.0, ic.pr, ic.pth, ic.pphi};

    Metric4 m;
    if (!ks.metricAt(x[1], x[2], m)) { out.ok = false; return out; }
    // p^t from the null condition g_μν p^μ p^ν = 0.
    const double A = m.g[0][0];
    double B = 0.0, C = 0.0;
    for (int i = 1; i < 4; ++i) B += m.g[0][i] * p[i];
    for (int i = 1; i < 4; ++i)
        for (int j = 1; j < 4; ++j) C += m.g[i][j] * p[i] * p[j];
    const double disc = B * B - A * C;
    if (disc < 0.0) { out.ok = false; return out; }
    p[0] = (-B - std::sqrt(disc)) / A;

    auto cov = [&](const double xx[4], const double pp[4], int lo) {
        Metric4 mm; ks.metricAt(xx[1], xx[2], mm);
        double v = 0.0; for (int i = 0; i < 4; ++i) v += mm.g[lo][i] * pp[i];
        return v;
    };
    auto nrm = [&](const double xx[4], const double pp[4]) {
        Metric4 mm; ks.metricAt(xx[1], xx[2], mm);
        double v = 0.0;
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) v += mm.g[i][j] * pp[i] * pp[j];
        return v;
    };

    const double E0 = cov(x, p, 0), L0 = cov(x, p, 3);
    double pScale = 0.0;
    for (int i = 0; i < 4; ++i) pScale = std::max(pScale, std::fabs(p[i]));
    const double nullScale = std::max(pScale * pScale, 1e-30);

    // A failure of christoffel() must make the integration FAIL: carrying on
    // with Gamma = 0 amounts to integrating in flat space, where the
    // invariants are conserved trivially -- the test would pass for the wrong
    // reason.
    bool gammaOk = true;
    auto rhs = [&](const double xx[4], const double pp[4], double dx[4], double dp[4]) {
        double G[4][4][4];
        if (!ks.christoffel(xx[1], xx[2], G)) gammaOk = false;
        for (int i = 0; i < 4; ++i) dx[i] = pp[i];
        for (int l = 0; l < 4; ++l) {
            double acc = 0.0;
            for (int aa = 0; aa < 4; ++aa)
                for (int bb = 0; bb < 4; ++bb)
                    acc -= G[l][aa][bb] * pp[aa] * pp[bb];
            dp[l] = acc;
        }
    };

    for (int s = 0; s < nsteps; ++s) {
        double k1x[4],k1p[4],k2x[4],k2p[4],k3x[4],k3p[4],k4x[4],k4p[4],tx[4],tp[4];
        rhs(x,p,k1x,k1p);
        for (int i=0;i<4;++i){tx[i]=x[i]+0.5*dl*k1x[i];tp[i]=p[i]+0.5*dl*k1p[i];}
        rhs(tx,tp,k2x,k2p);
        for (int i=0;i<4;++i){tx[i]=x[i]+0.5*dl*k2x[i];tp[i]=p[i]+0.5*dl*k2p[i];}
        rhs(tx,tp,k3x,k3p);
        for (int i=0;i<4;++i){tx[i]=x[i]+dl*k3x[i];tp[i]=p[i]+dl*k3p[i];}
        rhs(tx,tp,k4x,k4p);
        for (int i=0;i<4;++i){
            x[i]+=(dl/6.0)*(k1x[i]+2.0*k2x[i]+2.0*k3x[i]+k4x[i]);
            p[i]+=(dl/6.0)*(k1p[i]+2.0*k2p[i]+2.0*k3p[i]+k4p[i]);
        }
        out.dE = std::max(out.dE, std::fabs(cov(x,p,0)-E0)/std::max(std::fabs(E0),1e-30));
        out.dL = std::max(out.dL, std::fabs(cov(x,p,3)-L0)/std::max(std::fabs(L0),1e-30));
        out.dNull = std::max(out.dNull, std::fabs(nrm(x,p))/nullScale);
        if (!gammaOk) { out.ok = false; return out; }
    }
    out.r = x[1]; out.th = x[2]; out.pr = p[1]; out.pth = p[2];
    out.ok = true;
    return out;
}

// Integrates the SAME physical geodesic with the BL code of blackholesim
// (canonical Hamiltonian formalism, a fully independent implementation).
struct BLResult { double r, th, pr, pth; double dK; bool ok; };

BLResult integrateBL(const GeoIC& ic, double dl, int nsteps) {
    BLResult out{};
    const double M = 1.0, a = ic.a;
    const bhsim::Kerr bh(M, a);

    // KS -> BL conversion of the four-momentum (r, θ unchanged).
    const double r = ic.r0, th = ic.th0;
    const double Delta = r * r - 2.0 * M * r + a * a;
    if (std::fabs(Delta) < 1e-12) { out.ok = false; return out; }

    // p^φ_BL = p^φ_KS - (a/Δ) p^r   (p^r, p^θ identiques)
    const double pphiBL = ic.pphi - (a / Delta) * ic.pr;

    // p^t_BL from the null condition in the BL metric.
    const double st = std::sin(th), ct = std::cos(th);
    const double Sigma = r * r + a * a * ct * ct;
    const double s2 = st * st;
    // Covariant BL metric.
    const double gtt = -(1.0 - 2.0 * M * r / Sigma);
    const double gtp = -2.0 * M * a * r * s2 / Sigma;
    const double grr = Sigma / Delta;
    const double gthth = Sigma;
    const double gpp = s2 * (r * r + a * a + 2.0 * M * a * a * r * s2 / Sigma);

    const double A = gtt;
    const double B = gtp * pphiBL;
    const double C = grr * ic.pr * ic.pr + gthth * ic.pth * ic.pth + gpp * pphiBL * pphiBL;
    const double disc = B * B - A * C;
    if (disc < 0.0) { out.ok = false; return out; }
    const double ptBL = (-B - std::sqrt(disc)) / A;

    // Constants of motion (covariant) expected by the bhsim code.
    const double p_t   = gtt * ptBL + gtp * pphiBL;
    const double p_phi = gtp * ptBL + gpp * pphiBL;
    const double p_r   = grr * ic.pr;
    const double p_th  = gthth * ic.pth;

    bhsim::Constants c;
    c.E  = -p_t;
    c.Lz = p_phi;
    c.Q  = p_th * p_th + ct * ct * (c.Lz * c.Lz / std::max(s2, 1e-300) - a * a * c.E * c.E);
    const double LmaE = c.Lz - a * c.E;
    c.K = c.Q + LmaE * LmaE;

    bhsim::State y;
    y.r = r; y.theta = th; y.phi = 0.0; y.pr = p_r; y.pth = p_th;

    const double K0 = c.K;
    auto f = [&](const bhsim::State& s) { return bhsim::geodesicRHS(s, bh, c); };

    // CAREFUL: the bhsim code normalises E = 1 by internal convention in the
    // renderer, but geodesicRHS uses c.E as such - so we keep our physical
    // values. The affine parameter is the same (dx/dλ = g^{μν}p_ν).
    for (int s = 0; s < nsteps; ++s) {
        // Fixed-step RK4 (the same as on the KS side) to make the convergence
        // comparison meaningful: two fourth-order schemes on the same λ.
        const bhsim::State k1 = f(y);
        bhsim::State t2 = y + (0.5 * dl) * k1; const bhsim::State k2 = f(t2);
        bhsim::State t3 = y + (0.5 * dl) * k2; const bhsim::State k3 = f(t3);
        bhsim::State t4 = y + dl * k3;         const bhsim::State k4 = f(t4);
        y = y + (dl / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);

        const double drift = std::fabs(bhsim::carterK(y, bh, c) - K0) / (std::fabs(K0) + 1e-30);
        out.dK = std::max(out.dK, drift);
    }

    // Reconversion into contravariant components to compare with KS.
    const double ctF = std::cos(y.theta), stF = std::sin(y.theta);
    const double SigmaF = y.r * y.r + a * a * ctF * ctF;
    const double DeltaF = y.r * y.r - 2.0 * M * y.r + a * a;
    out.r = y.r; out.th = y.theta;
    out.pr  = (DeltaF / SigmaF) * y.pr;    // p^r = g^rr p_r  en BL
    out.pth = y.pth / SigmaF;              // p^θ = g^θθ p_θ
    (void)stF;
    out.ok = true;
    return out;
}

// B1 - direct comparison + B2 convergence.
void testCrossValidationKSvsBL() {
    const GeoIC ics[] = {
        {0.0,  20.0, kPi / 2.0, -0.35,  0.00,  0.010, "a=0    equatorial"},
        {0.5,  20.0, 1.10,      -0.35,  0.03,  0.008, "a=0.5  inclined"},
        {0.9,  15.0, kPi / 2.0, -0.30,  0.00,  0.012, "a=0.9  equatorial"},
        {0.9,  12.0, 0.90,      -0.40,  0.04,  0.006, "a=0.9  inclined"},
        {0.998, 8.0, kPi / 2.0, -0.25,  0.00,  0.015, "a=0.998 near horizon"},
    };

    std::printf("       comparison KS (Christoffels) vs BL (bhsim Hamiltonian):\n");
    double worstDiff = 0.0, worstCarter = 0.0, worstKSinv = 0.0;

    for (const GeoIC& ic : ics) {
        KerrSchild ks(1.0, ic.a);
        const double dl = 0.01;
        const int n = 2000;   // λ_final = 20

        const KSResult rk = integrateKS(ks, ic, dl, n);
        const BLResult rb = integrateBL(ic, dl, n);
        if (!rk.ok || !rb.ok) { worstDiff = 1e30; continue; }

        // r and θ are coordinates SHARED between BL and KS: a direct
        // comparison, with no transformation at all (hence no risk of an error
        // introduced by the test itself).
        const double er  = std::fabs(rk.r - rb.r) / std::max(std::fabs(rb.r), 1e-30);
        const double eth = std::fabs(rk.th - rb.th);
        const double epr = std::fabs(rk.pr - rb.pr) / std::max(std::fabs(rb.pr), 1e-30);

        std::printf("         %-24s r: %.3e  th: %.3e  p^r: %.3e  | Carter(BL) %.2e\n",
                    ic.label, er, eth, epr, rb.dK);
        worstDiff = std::max(worstDiff, std::max(er, eth));
        worstCarter = std::max(worstCarter, rb.dK);
        worstKSinv = std::max(worstKSinv, std::max(rk.dE, std::max(rk.dL, rk.dNull)));
    }

    report("B1a agreement KS vs BL on (r, theta) at lambda=20", worstDiff, 1e-6);
    report("B1b KS invariants (E, Lz, nullity) along the path", worstKSinv, 1e-8);
    report("B1c Carter conserved on the BL side (oracle sanity)", worstCarter, 1e-8);
}

// B2 - CONVERGENCE: this is the decisive test. Halving the step, the KS↔BL
// discrepancy must fall by a factor ~16 (two RK4 schemes, order 4), down to
// the floor imposed by the numerical differentiation of the Christoffel
// symbols. Bitwise equality is neither expected nor required: it is the LAW of
// decay that proves the two implementations converge towards the same physical
// solution.
void testConvergenceOrder() {
    const GeoIC ic = {0.9, 15.0, 1.05, -0.30, 0.03, 0.010, "convergence"};
    KerrSchild ks(1.0, ic.a);

    // SIZING OF THE TEST: a measurement of the convergence order only makes
    // sense in the regime where the TRUNCATION error dominates. A first
    // attempt started from dl=0.02: the discrepancy there was already ~1e-12,
    // that is, the numerical floor (Christoffel symbols by finite differences
    // + accumulated rounding), and the measured "orders" oscillated
    // (+2.7 / -2.2 / +2.3) - we were measuring noise. We therefore start from
    // markedly coarser steps, and we evaluate the order only on the pairs
    // whose two errors are clearly above the floor.
    constexpr double kFloor = 1e-11;   // observed numerical floor

    std::printf("       convergence of the KS<->BL discrepancy (lambda_final = 10 fixed):\n");
    double prevErr = 0.0, prevDl = 0.0;
    double bestOrder = 0.0;
    bool measuredInTruncationRegime = false;

    for (int k = 0; k < 7; ++k) {
        const double dl = 0.8 / std::pow(2.0, k);
        const int n = static_cast<int>(std::lround(10.0 / dl));
        const KSResult rk = integrateKS(ks, ic, dl, n);
        const BLResult rb = integrateBL(ic, dl, n);
        if (!rk.ok || !rb.ok) continue;
        const double e = std::fabs(rk.r - rb.r) + std::fabs(rk.th - rb.th);

        std::printf("         dl = %.5f  discrepancy = %.3e", dl, e);
        if (k > 0 && prevErr > 0.0 && e > 0.0) {
            const double order = std::log2(prevErr / e);
            const bool bothAboveFloor = (e > 100.0 * kFloor) && (prevErr > 100.0 * kFloor);
            std::printf("   order = %+.2f %s", order,
                        bothAboveFloor ? "(truncation regime)" : "(floor reached)");
            if (bothAboveFloor) {
                bestOrder = std::max(bestOrder, order);
                measuredInTruncationRegime = true;
            }
        }
        std::printf("\n");
        prevErr = e; prevDl = dl;
    }
    (void)prevDl;

    report("B2a measurement performed in the truncation regime",
           measuredInTruncationRegime ? 0.0 : 1.0, 1e-15);
    report("B2b observed convergence order >= 3",
           (bestOrder >= 3.0) ? 0.0 : 1.0, 1e-15);
    std::printf("       (max order observed away from the floor: %.2f; the final plateau\n"
                "        at ~1e-12 comes from the differentiation floor of the\n"
                "        Christoffel symbols, which is expected and not a failure)\n", bestOrder);
}

}  // namespace

int main() {
    std::printf("=====================================================================\n");
    std::printf("  S1 CONSOLIDATION: differentiation scheme + KS <-> BL crossing\n");
    std::printf("=====================================================================\n");
    std::printf("\n  BLOCK A -- verification of the differentiation scheme\n");
    testDerivativesVsComplexStep();
    testStepSensitivity();
    testAxisProximity();

    std::printf("\n  BLOCK B -- cross validation against the Boyer-Lindquist oracle\n");
    testCrossValidationKSvsBL();
    testConvergenceOrder();

    std::printf("---------------------------------------------------------------------\n");
    if (g_failures == 0)
        std::printf("  S1 CONSOLIDATION VALIDATED -- the geometry is locked, S2 can start.\n");
    else
        std::printf("  %d FAILURE(S) -- geometry NOT locked, do not start S2.\n", g_failures);

    std::printf("=====================================================================\n");
    return g_failures == 0 ? 0 : 1;
}
