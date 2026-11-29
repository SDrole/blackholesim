// -----------------------------------------------------------------------------
// S1 - Validation suite for the Kerr-Schild metric and the MKS coordinates.
//
// Guiding principle of the roadmap: no block advances without passing its
// test, and every test must confront the code with an INDEPENDENT truth
// (closed analytic formula, mathematical identity), never with itself.
//
// T1  g·g⁻¹ = I                      -> validates the 4x4 inverter
// T2  √-g == Σ sinθ                  -> validates the covariant metric against
//                                       a closed analytic result
// T3  ∇_λ g_μν = 0                   -> THE test of the connection (metric
//                                       compatibility): if the Christoffels
//                                       are wrong, this reveals it
// T4  Γ^λ_μν = Γ^λ_νμ                -> symmetry of the lower indices
// T5  ∂_t g = ∂_φ g = 0              -> stationarity + axisymmetry
// T6  regularity at the horizon     -> finite components at r₊ (which
//                                       Boyer-Lindquist does NOT allow)
// T7  MKS <-> KS round trip + Jacobians against finite differences
// -----------------------------------------------------------------------------
#include "KerrSchild.hpp"
#include "Coordinates.hpp"
#include "Grid.hpp"
#include "LinAlg.hpp"

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <limits>

using namespace grmhd;

namespace {

int g_failures = 0;

void report(const char* name, double err, double tol) {
    const bool ok = (err <= tol) && std::isfinite(err);
    std::printf("  [%s] %-46s  err = %.3e  (tol %.1e)\n",
                ok ? "OK  " : "FAIL", name, err, tol);
    if (!ok) ++g_failures;
}

// Sampling points covering the useful domain: from inside the horizon out to
// the far field, at several latitudes, for several spins (including a=0
// Schwarzschild and a near-extremal case).
struct SamplePoint { double a, r, theta; };

std::vector<SamplePoint> samplePoints() {
    std::vector<SamplePoint> pts;
    const double spins[]  = {0.0, 0.5, 0.9, 0.998};
    const double radii[]  = {1.05, 1.5, 2.0, 4.0, 10.0, 50.0, 500.0};
    const double thetas[] = {0.05, 0.3, 1.0, kPi / 2.0, 2.2, kPi - 0.05};
    for (double a : spins)
        for (double r : radii)
            for (double th : thetas)
                pts.push_back({a, r, th});
    return pts;
}

// --- T1 : g · g⁻¹ = I --------------------------------------------------------
void testInverse() {
    double worst = 0.0;
    for (const auto& p : samplePoints()) {
        KerrSchild ks(1.0, p.a);
        Metric4 m;
        if (!ks.metricAt(p.r, p.theta, m)) { worst = 1.0; continue; }
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                double s = 0.0;
                for (int k = 0; k < 4; ++k) s += m.g[i][k] * m.ginv[k][j];
                const double target = (i == j) ? 1.0 : 0.0;
                worst = std::max(worst, std::fabs(s - target));
            }
        }
    }
    report("T1 metric inverse  g*ginv = I", worst, 1e-10);
}

// --- T2 : √-g vs analytic formula Σ sinθ -------------------------------------
// The most important test of the covariant metric: Σ sinθ is a known closed
// result, completely independent of our determinant implementation.
void testSqrtNegG() {
    double worst = 0.0;
    for (const auto& p : samplePoints()) {
        KerrSchild ks(1.0, p.a);
        Metric4 m;
        if (!ks.metricAt(p.r, p.theta, m)) { worst = 1.0; continue; }
        const double ref = ks.sqrtNegGAnalytic(p.r, p.theta);
        worst = std::max(worst, std::fabs(m.sqrtNegG - ref) / std::max(ref, 1e-30));
    }
    report("T2 sqrt(-g) vs Sigma*sin(theta)", worst, 1e-12);
}

// --- T3 : metric compatibility ∇_λ g_μν = 0 ----------------------------------
// ∇_λ g_μν = ∂_λ g_μν - Γ^σ_λμ g_σν - Γ^σ_λν g_μσ  must be zero.
// This is THE test of the connection: an error in the Christoffels
// (transcription, indices, sign) shows up here and nowhere else.
// Normalised by the local scale of the metric so as to stay dimensionless.
void testMetricCompatibility() {
    double worst = 0.0;
    for (const auto& p : samplePoints()) {
        KerrSchild ks(1.0, p.a);
        Metric4 m;
        if (!ks.metricAt(p.r, p.theta, m)) { worst = 1.0; continue; }
        double dg[4][4][4], G[4][4][4];
        ks.metricDerivatives(p.r, p.theta, dg);
        if (!ks.christoffel(p.r, p.theta, G)) { worst = 1.0; continue; }

        double scale = 0.0;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                scale = std::max(scale, std::fabs(m.g[i][j]));
        scale = std::max(scale, 1e-30);

        for (int l = 0; l < 4; ++l) {
            for (int mu = 0; mu < 4; ++mu) {
                for (int nu = 0; nu < 4; ++nu) {
                    double cov = dg[l][mu][nu];
                    for (int s = 0; s < 4; ++s)
                        cov -= G[s][l][mu] * m.g[s][nu] + G[s][l][nu] * m.g[mu][s];
                    // Local scale: the ∂_θ derivatives carry an extra
                    // factor ~Σ, so we normalise by max|g| and by the
                    // radius in order to compare comparable quantities.
                    worst = std::max(worst, std::fabs(cov) / (scale * std::max(p.r, 1.0)));
                }
            }
        }
    }
    // Tolerance set by the centred numerical differentiation (O(h²) with
    // h = 1e-6 relative): ~1e-9 is the attainable floor, not machine
    // precision.
    report("T3 metric compatibility  grad_g = 0", worst, 1e-7);
}

// --- T4 : symmetry of Γ in the lower indices ---------------------------------
void testChristoffelSymmetry() {
    double worst = 0.0;
    for (const auto& p : samplePoints()) {
        KerrSchild ks(1.0, p.a);
        double G[4][4][4];
        if (!ks.christoffel(p.r, p.theta, G)) { worst = 1.0; continue; }
        for (int l = 0; l < 4; ++l)
            for (int mu = 0; mu < 4; ++mu)
                for (int nu = 0; nu < 4; ++nu)
                    worst = std::max(worst, std::fabs(G[l][mu][nu] - G[l][nu][mu]));
    }
    report("T4 symmetry Gamma^l_{mu nu} = Gamma^l_{nu mu}", worst, 1e-14);
}

// --- T5 : stationarity and axisymmetry ---------------------------------------
// Kerr in Kerr-Schild depends neither on t nor on φ. A structural invariant:
// if these derivatives were not zero, everything else would be suspect.
void testStationaryAxisymmetric() {
    double worst = 0.0;
    for (const auto& p : samplePoints()) {
        KerrSchild ks(1.0, p.a);
        double dg[4][4][4];
        ks.metricDerivatives(p.r, p.theta, dg);
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                worst = std::max(worst,
                                 std::max(std::fabs(dg[0][i][j]), std::fabs(dg[3][i][j])));
    }
    report("T5 stationary + axisymmetric (d_t g = d_phi g = 0)", worst, 1e-16);
}

// --- T6 : regularity at the horizon ------------------------------------------
// The whole point of Kerr-Schild: at r = r₊, every component stays finite.
// In Boyer-Lindquist, g_rr = Σ/Δ diverges (Δ → 0) - we check that
// explicitly in order to document the contrast.
void testHorizonRegularity() {
    double worstKS = 0.0;
    double blDivergence = 0.0;
    const double spins[] = {0.0, 0.5, 0.9, 0.998};
    for (double a : spins) {
        KerrSchild ks(1.0, a);
        const double rp = ks.horizonOuter();
        for (double f : {0.90, 0.99, 1.0, 1.01, 1.10}) {
            const double r = rp * f;
            Metric4 m;
            if (!ks.metricAt(r, 1.0, m)) { worstKS = 1e30; continue; }
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    if (!std::isfinite(m.g[i][j]) || !std::isfinite(m.ginv[i][j]))
                        worstKS = 1e30;
                    else
                        worstKS = std::max(worstKS, std::fabs(m.g[i][j]));
        }
        // Contraste Boyer-Lindquist : g_rr = Sigma/Delta a r = r+ (Delta -> 0)
        const double ct = std::cos(1.0);
        const double Sigma = rp * rp + a * a * ct * ct;
        const double Delta = rp * rp - 2.0 * rp + a * a;
        blDivergence = std::max(blDivergence, Sigma / std::max(std::fabs(Delta), 1e-300));
    }
    // We test that KS stays bounded (values O(10), not O(1e30)).
    report("T6 KS regular at the horizon (finite components)", worstKS < 1e6 ? 0.0 : 1.0, 1e-15);
    std::printf("       (contraste : en Boyer-Lindquist, g_rr ~ %.2e a r+)\n", blDivergence);
}

// --- T7 : MKS coordinates ----------------------------------------------------
void testCoordinates() {
    ModifiedKerrSchild c(0.3);

    // Aller-retour r <-> x1 et theta <-> x2.
    double worstR = 0.0, worstT = 0.0;
    for (double r : {1.05, 2.0, 10.0, 100.0, 1000.0}) {
        const double back = c.rOf(c.x1Of(r));
        worstR = std::max(worstR, std::fabs(back - r) / r);
    }
    for (double x2 = 0.001; x2 < 0.999; x2 += 0.037) {
        const double th = c.thetaOf(x2);
        const double back = c.x2Of(th);
        worstT = std::max(worstT, std::fabs(back - x2));
    }
    report("T7a round trip r <-> x1", worstR, 1e-14);
    report("T7b round trip theta <-> x2", worstT, 1e-12);

    // Analytic Jacobians against finite differences.
    double worstJ1 = 0.0, worstJ2 = 0.0;
    const double h = 1e-6;
    for (double x1 = -0.5; x1 < 6.0; x1 += 0.31) {
        const double fd = (c.rOf(x1 + h) - c.rOf(x1 - h)) / (2.0 * h);
        worstJ1 = std::max(worstJ1, std::fabs(fd - c.drdx1(x1)) / std::fabs(fd));
    }
    for (double x2 = 0.05; x2 < 0.95; x2 += 0.043) {
        const double fd = (c.thetaOf(x2 + h) - c.thetaOf(x2 - h)) / (2.0 * h);
        worstJ2 = std::max(worstJ2, std::fabs(fd - c.dthetadx2(x2)) / std::fabs(fd));
    }
    report("T7c Jacobian dr/dx1 vs finite differences", worstJ1, 1e-8);
    report("T7d Jacobian dtheta/dx2 vs finite differences", worstJ2, 1e-8);

    // Monotonicity of theta(x2): indispensable for the mesh to be valid
    // (no cell folding).
    double minSlope = 1e30;
    for (double x2 = 0.0; x2 <= 1.0; x2 += 0.001)
        minSlope = std::min(minSlope, c.dthetadx2(x2));
    report("T7e theta mesh monotone (dtheta/dx2 > 0)", minSlope > 0.0 ? 0.0 : 1.0, 1e-15);
}

// --- T8 : the REAL Christoffel test - conservation along the geodesics -------
//
// METHODOLOGICAL WARNING: T3 (metric compatibility) is in fact an algebraic
// TAUTOLOGY. Substituting the definition of Γ into ∇_λ g_μν gives identically
// ∂_λ g_μν - ∂_λ g_μν = 0, whatever the correctness of the `dg` derivatives.
// T3 therefore catches a transcription mistake in the FORMULA for Γ, but
// would be blind to an error in metricDerivatives or in the metric itself.
// That is exactly the "the code runs but the physics is wrong" trap - hence
// this test.
//
// The real test: integrate the geodesic equation
//     dx^μ/dλ = p^μ ,  dp^μ/dλ = -Γ^μ_αβ p^α p^β
// and check invariants that do NOT appear in the construction of Γ:
//   * p_t = g_tμ p^μ conserved     (Kerr-Schild is stationary -> ∂_t Killing)
//   * p_φ = g_φμ p^μ conserved     (axisymmetric -> ∂_φ Killing)
//   * g_μν p^μ p^ν = 0 preserved   (null character of the photon)
// If the Christoffels or the metric derivatives are wrong, these three
// quantities drift. Same spirit as the Carter constant check already in
// place in the ray tracer.
void testGeodesicConservation() {
    double worstE = 0.0, worstL = 0.0, worstNull = 0.0;

    struct Start { double a, r, theta, pr, pth; };
    const Start starts[] = {
        {0.0,  8.0, kPi / 2.0, -0.3,  0.05},
        {0.5,  8.0, 1.1,       -0.4,  0.10},
        {0.9,  6.0, kPi / 2.0, -0.2, -0.08},
        {0.9, 12.0, 0.8,       -0.5,  0.03},
        {0.998, 5.0, kPi / 2.0, -0.25, 0.06},
    };

    for (const Start& s : starts) {
        KerrSchild ks(1.0, s.a);

        // Build a NULL p^μ: choose p^r, p^θ, p^φ then solve
        // g_μν p^μ p^ν = 0 for p^t (root of the quadratic equation).
        double x[4] = {0.0, s.r, s.theta, 0.0};
        double p[4] = {0.0, s.pr, s.pth, 0.01};

        Metric4 m;
        if (!ks.metricAt(x[1], x[2], m)) { worstE = 1e30; continue; }

        // A (p^t)² + 2B p^t + C = 0
        const double A = m.g[0][0];
        double B = 0.0, C = 0.0;
        for (int i = 1; i < 4; ++i) B += m.g[0][i] * p[i];
        for (int i = 1; i < 4; ++i)
            for (int j = 1; j < 4; ++j)
                C += m.g[i][j] * p[i] * p[j];
        const double disc = B * B - A * C;
        if (disc < 0.0) { worstE = 1e30; continue; }
        p[0] = (-B - std::sqrt(disc)) / A;   // future-directed root

        auto covariant = [&](const double xx[4], const double pp[4], int lower) {
            Metric4 mm;
            ks.metricAt(xx[1], xx[2], mm);
            double v = 0.0;
            for (int i = 0; i < 4; ++i) v += mm.g[lower][i] * pp[i];
            return v;
        };
        auto nullNorm = [&](const double xx[4], const double pp[4]) {
            Metric4 mm;
            ks.metricAt(xx[1], xx[2], mm);
            double v = 0.0;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    v += mm.g[i][j] * pp[i] * pp[j];
            return v;
        };

        const double E0 = covariant(x, p, 0);
        const double L0 = covariant(x, p, 3);
        // Reference scale used to normalise the null character.
        double pScale = 0.0;
        for (int i = 0; i < 4; ++i) pScale = std::max(pScale, std::fabs(p[i]));
        const double nullScale = std::max(pScale * pScale, 1e-30);

        // RK4 sur (x, p).
        // A christoffel() failure must INTERRUPT the integration: integrating
        // with Gamma = 0 would give a flat-space straight line, hence perfectly
        // conserved invariants -- a test that would pass for the wrong reason.
        bool gammaOk = true;
        auto rhs = [&](const double xx[4], const double pp[4],
                       double dx[4], double dp[4]) {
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

        const double dl = 0.002;
        const int nsteps = 3000;
        for (int step = 0; step < nsteps; ++step) {
            // Stop if the ray dives too close to the singularity or escapes.
            if (x[1] < 0.5 || x[1] > 200.0) break;
            if (!gammaOk) { worstE = worstL = worstNull = 1e30; break; }

            double k1x[4], k1p[4], k2x[4], k2p[4], k3x[4], k3p[4], k4x[4], k4p[4];
            double tx[4], tp[4];

            rhs(x, p, k1x, k1p);
            for (int i = 0; i < 4; ++i) { tx[i] = x[i] + 0.5*dl*k1x[i]; tp[i] = p[i] + 0.5*dl*k1p[i]; }
            rhs(tx, tp, k2x, k2p);
            for (int i = 0; i < 4; ++i) { tx[i] = x[i] + 0.5*dl*k2x[i]; tp[i] = p[i] + 0.5*dl*k2p[i]; }
            rhs(tx, tp, k3x, k3p);
            for (int i = 0; i < 4; ++i) { tx[i] = x[i] + dl*k3x[i]; tp[i] = p[i] + dl*k3p[i]; }
            rhs(tx, tp, k4x, k4p);

            for (int i = 0; i < 4; ++i) {
                x[i] += (dl / 6.0) * (k1x[i] + 2.0*k2x[i] + 2.0*k3x[i] + k4x[i]);
                p[i] += (dl / 6.0) * (k1p[i] + 2.0*k2p[i] + 2.0*k3p[i] + k4p[i]);
            }

            const double E = covariant(x, p, 0);
            const double L = covariant(x, p, 3);
            worstE = std::max(worstE, std::fabs(E - E0) / std::max(std::fabs(E0), 1e-30));
            worstL = std::max(worstL, std::fabs(L - L0) / std::max(std::fabs(L0), 1e-30));
            worstNull = std::max(worstNull, std::fabs(nullNorm(x, p)) / nullScale);
        }
    }

    // Tolerances: dominated by the RK4 error (fixed step) and by the numerical
    // differentiation of the Christoffels, not by machine precision.
    report("T8a conservation of p_t (Killing d_t) along the geodesics", worstE, 1e-8);
    report("T8b conservation of p_phi (Killing d_phi)", worstL, 1e-8);
    report("T8c null character g_munu p^mu p^nu = 0 preserved", worstNull, 1e-8);
}

// --- S0 : grid sanity --------------------------------------------------------
void testGrid() {
    KerrSchild ks(1.0, 0.9);
    const double rp = ks.horizonOuter();
    // Inner boundary INSIDE the horizon (standard practice).
    Grid g = Grid::makeSpherical(64, 32, 16, 0.8 * rp, 100.0, 0.3);

    double worst = 0.0;
    // The cell centres must be strictly increasing and must cover the
    // requested domain.
    const double r0 = g.rOf(Grid::NG);
    const double rN = g.rOf(Grid::NG + g.n1 - 1);
    worst = std::max(worst, (r0 > 0.8 * rp && r0 < 100.0) ? 0.0 : 1.0);
    worst = std::max(worst, (rN > r0 && rN < 100.0) ? 0.0 : 1.0);

    // theta must stay inside ]0, pi[ on every physical cell.
    for (int j = Grid::NG; j < Grid::NG + g.n2; ++j) {
        const double th = g.thetaOf(j);
        if (!(th > 0.0 && th < kPi)) worst = 1.0;
    }

    // Indexing: uniqueness over a sample.
    const std::size_t a = g.idx(3, 4, 5), b = g.idx(3, 4, 6), c2 = g.idx(4, 4, 5);
    if (a == b || a == c2) worst = 1.0;

    report("S0 MKS grid (bounds, valid theta, indexing)", worst, 1e-15);
    std::printf("       (r_inner = %.4f, r+ = %.4f  -> boundary INSIDE the horizon)\n", r0, rp);
}

// =============================================================================
// DURCISSEMENT PRE-S4
// =============================================================================

void reportBool(const char* name, bool ok, const char* detail = "") {
    std::printf("  [%s] %-46s %s\n", ok ? "OK  " : "FAIL", name, detail);
    if (!ok) ++g_failures;
}

// --- H1 : christoffel() reports its failure ----------------------------------
// BEFORE: christoffel() filled Gamma with zeros and returned void. The
// caller could not distinguish "flat space" from "inversion impossible".
// At S4 this Gamma will feed the GRHD source terms: Gamma = 0 would produce a
// perfectly plausible and wrong evolution, with no symptom at all.
void testChristoffelFailureContract() {
    std::printf("\n  H1 -- failure contract of christoffel()\n");
    KerrSchild ks(1.0, 0.9);

    // (a) Valid point: the result must be UNCHANGED (non-regression).
    double G[4][4][4];
    const bool okValid = ks.christoffel(6.0, kPi / 3.0, G);
    double maxG = 0.0;
    for (int l = 0; l < 4; ++l)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                maxG = std::max(maxG, std::fabs(G[l][i][j]));
    reportBool("H1a valid KS point -> success", okValid);
    reportBool("H1b Gamma non-trivial at a valid point", maxG > 1e-6);

    // (b) Entrees volontairement singulieres/invalides.
    // r=0, theta=pi/2 : Sigma = r^2 + a^2 cos^2(theta) = 0 -> singularite
    // singularity, the metric is not invertible.
    struct Bad { const char* label; double r, th; };
    const Bad bad[] = {
        {"singularite annulaire (r=0, th=pi/2)", 0.0, kPi / 2.0},
        {"r not finite (NaN)",  std::numeric_limits<double>::quiet_NaN(), 1.0},
        {"r infini",          std::numeric_limits<double>::infinity(),  1.0},
    };
    bool allDetected = true, allZeroed = true;
    for (const Bad& b : bad) {
        double Gb[4][4][4];
        for (int l = 0; l < 4; ++l)
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j) Gb[l][i][j] = 12345.0;   // sentinelle
        const bool ok = ks.christoffel(b.r, b.th, Gb);
        if (ok) {
            // Tolerated: if the inversion SUCCEEDS the contract is not violated
            // -- but then Gamma must be finite, not noise.
            for (int l = 0; l < 4; ++l)
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        if (!std::isfinite(Gb[l][i][j])) allDetected = false;
            std::printf("       (%s : inversion succeeded, Gamma finite)\n", b.label);
        } else {
            for (int l = 0; l < 4; ++l)
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j)
                        if (Gb[l][i][j] != 0.0) allZeroed = false;
            std::printf("       (%s : FAILURE reported)\n", b.label);
        }
    }
    reportBool("H1c no invalid input returns finite noise", allDetected);
    reportBool("H1d Gamma reset to zero when the failure is reported", allZeroed);

    // (c) DISCRIMINATING POWER: with the old contract (void) it was IMPOSSIBLE
    // to write H1c/H1d. This test checks that the failure channel really exists,
    // that is, that at least one input of the domain triggers it.
    double Gs[4][4][4];
    const bool sing = ks.christoffel(0.0, kPi / 2.0, Gs);
    reportBool("H1e the failure path is REALLY reachable", !sing);
}

// --- H2 : validity domain of the Kerr parameters -----------------------------
void testKerrParameterDomain() {
    std::printf("\n  H2 -- domain of the Kerr parameters\n");

    // Cas ADMIS.
    struct Good { const char* label; double M, a; };
    const Good good[] = {
        {"Schwarzschild a=0",   1.0, 0.0},
        {"sous-extremal a=0.9", 1.0, 0.9},
        {"EXTREMAL a=M",        1.0, 1.0},
        {"EXTREMAL a=-M",       1.0, -1.0},
        {"masse != 1",          3.0, 2.4},
    };
    bool allGood = true, extremalOk = true;
    for (const Good& g : good) {
        KerrSchild ks(g.M, g.a);
        double rp = 0.0, rm = 0.0;
        const bool ok = ks.horizons(rp, rm);
        if (!ok || !ks.parametersValid()) allGood = false;
        // Analytic verification: r+ + r- = 2M and r+ * r- = a^2.
        if (ok) {
            if (std::fabs(rp + rm - 2.0 * g.M) > 1e-14 * g.M) allGood = false;
            if (std::fabs(rp * rm - g.a * g.a) > 1e-13 * std::max(g.a * g.a, 1.0)) allGood = false;
        }
    }
    reportBool("H2a admissible cases accepted (r+ + r- = 2M, r+ r- = a^2)", allGood);

    // The extremal case must stay SUPPORTED and give r+ = r- = M exactly.
    {
        KerrSchild ks(1.0, 1.0);
        double rp = 0.0, rm = 0.0;
        const bool ok = ks.horizons(rp, rm);
        extremalOk = ok && (rp == 1.0) && (rm == 1.0);
        std::printf("       (extremal a=M : r+ = %.17g, r- = %.17g)\n", rp, rm);
    }
    reportBool("H2b extremal case |a|=M supported, r+ = r- = M", extremalOk);

    // Cas REJETES.
    struct Bad { const char* label; double M, a; };
    const Bad bad[] = {
        {"singularite nue a>M",  1.0,  1.5},
        {"singularite nue a<-M", 1.0, -1.5},
        {"M = 0",                0.0,  0.0},
        {"M < 0",               -1.0,  0.0},
        {"M not finite",           std::numeric_limits<double>::quiet_NaN(), 0.0},
    };
    bool allRejected = true, allNaN = true;
    for (const Bad& b : bad) {
        KerrSchild ks(b.M, b.a);
        double rp = 0.0, rm = 0.0;
        if (ks.parametersValid() || ks.horizons(rp, rm)) {
            allRejected = false;
            std::printf("       (%s : ACCEPTE A TORT)\n", b.label);
        }
        // The convenience forms must return NaN, not a plausible value.
        if (!std::isnan(ks.horizonOuter()) || !std::isnan(ks.horizonInner()))
            allNaN = false;
    }
    reportBool("H2c M<=0 or |a|>M explicitly rejected", allRejected);
    // DISCRIMINATING: with the old clamp `d > 0 ? d : 0`, a=1.5 silently
    // returned r+ = M = 1 -- a horizon that does not exist.
    reportBool("H2d outside the domain -> NaN, not a plausible horizon", allNaN);
}

}  // namespace

int main() {
    std::printf("=====================================================================\n");
    std::printf("  GRMHD S0-S1 : MKS grid + Kerr-Schild metric\n");
    std::printf("=====================================================================\n");

    testInverse();
    testSqrtNegG();
    testMetricCompatibility();
    testChristoffelSymmetry();
    testStationaryAxisymmetric();
    testHorizonRegularity();
    testGeodesicConservation();
    testCoordinates();
    testGrid();
    testChristoffelFailureContract();
    testKerrParameterDomain();

    std::printf("---------------------------------------------------------------------\n");
    if (g_failures == 0) {
        std::printf("  ALL TESTS PASS -- S0/S1 validated, S2 can start.\n");
    } else {
        std::printf("  %d TEST(S) FAILED -- do not move on to S2.\n", g_failures);
    }
    std::printf("=====================================================================\n");
    return g_failures == 0 ? 0 : 1;
}
