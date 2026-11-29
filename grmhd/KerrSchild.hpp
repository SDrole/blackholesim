#pragma once

namespace grmhd {

// -----------------------------------------------------------------------------
// Kerr metric in spherical KERR-SCHILD coordinates (t, r, θ, φ).
//
// WHY Kerr-Schild and not Boyer-Lindquist (used by the ray tracer):
// BL is singular at the horizon (g_rr → ∞ as Δ → 0), which forbids evolving
// a fluid through the horizon. Kerr-Schild is regular everywhere except on
// the physical ring singularity: it is the standard form of the GRMHD solvers
// (HARM, iharm3D, Athena++, BHAC…), which place
// their inner boundary INSIDE the horizon.
//
// Signature convention: (-, +, +, +). Geometrised units G = c = 1.
// Indices : 0 = t, 1 = r, 2 = θ, 3 = φ.
//
// Σ = r² + a²cos²θ ,  Δ = r² - 2Mr + a²
//
// Composantes covariantes non nulles :
//   g_tt = -(1 - 2Mr/Σ)          g_tr = 2Mr/Σ
//   g_tφ = -2Mar sin²θ/Σ         g_rr = 1 + 2Mr/Σ
//   g_rφ = -a sin²θ (1 + 2Mr/Σ)  g_θθ = Σ
//   g_φφ = sin²θ [Σ + a² sin²θ (1 + 2Mr/Σ)]
//
// Exact analytic result used as an independent test: √-g = Σ sinθ.
// -----------------------------------------------------------------------------

struct Metric4 {
    double g[4][4]    = {};   // covariant   g_μν
    double ginv[4][4] = {};   // contravariant g^μν
    double sqrtNegG   = 0.0;  // √(-det g)
};

// Core of the metric, templated on the scalar type and parameterised by
// (sinθ, cosθ) rather than by θ. Two reasons:
//   * the floor on |sinθ| (coordinate singularity on the axis) stays the
//     caller's responsibility, which keeps this core purely analytic;
//   * it becomes instantiable on std::complex, which enables
//     COMPLEX-STEP DIFFERENTIATION  f'(x) ≈ Im[f(x+ih)]/h  - exact to machine
//     precision (no subtraction, hence no catastrophic cancellation), used as
//     an independent reference to validate the finite-difference scheme of the
//     Christoffel symbols.
template <typename T>
void metricFromTrig(const T& r, const T& st, const T& ct,
                    const T& M, const T& a, T g[4][4]) {
    const T s2 = st * st;
    const T Sigma = r * r + a * a * ct * ct;
    const T twoMrOverSigma = T(2.0) * M * r / Sigma;

    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            g[i][j] = T(0.0);

    g[0][0] = -(T(1.0) - twoMrOverSigma);
    g[0][1] = twoMrOverSigma;
    g[1][0] = g[0][1];
    g[0][3] = -twoMrOverSigma * a * s2;
    g[3][0] = g[0][3];

    g[1][1] = T(1.0) + twoMrOverSigma;
    g[1][3] = -a * s2 * (T(1.0) + twoMrOverSigma);
    g[3][1] = g[1][3];

    g[2][2] = Sigma;

    g[3][3] = s2 * (Sigma + a * a * s2 * (T(1.0) + twoMrOverSigma));
}

class KerrSchild {
public:
    KerrSchild(double M = 1.0, double a = 0.0) : M_(M), a_(a) {}

    double mass() const { return M_; }
    double spin() const { return a_; }

    // ADMITTED DOMAIN: M > 0 and |a| <= M. The extremal case |a| = M is
    // ADMITTED (r+ = r- = M); |a| > M is a naked singularity, so REJECTED.
    bool parametersValid() const;

    // Rayons des horizons : r± = M ± √(M² - a²).
    // Returns false outside the domain, rather than silently returning the
    // extremal case for a naked singularity. The form to prefer.
    bool horizons(double& rPlus, double& rMinus) const;

    // Convenience forms. Outside the domain they return NaN - a sentinel that
    // propagates and breaks any comparison, instead of a plausible value.
    // Checking parametersValid() beforehand remains good practice.
    double horizonOuter() const;
    double horizonInner() const;

    // Covariant metric alone (analytic).
    void metricCovariant(double r, double theta, double g[4][4]) const;

    // Full metric: covariant + inverse (numerical) + √-g.
    // The inverse is computed by Gauss-Jordan rather than by a closed-form
    // analytic expression: less risk of a transcription error, and the test
    // g·g⁻¹ = I then really validates the inverter.
    bool metricAt(double r, double theta, Metric4& out) const;

    // √-g from the analytic formula Σ sinθ (validation reference).
    double sqrtNegGAnalytic(double r, double theta) const;

    // Christoffel symbols Γ^λ_μν by numerical differentiation of the metric
    // - the standard approach of the HARM codes: more robust than
    // transcribing the analytic expressions by hand (long and easily wrong),
    // and the truncation error stays far below the errors of the
    // hydrodynamic scheme.
    //   Γ^λ_μν = ½ g^λσ (∂_μ g_σν + ∂_ν g_σμ - ∂_σ g_μν)
    // Kerr in KS is stationary and axisymmetric: ∂_t g = ∂_φ g = 0, only the
    // derivatives ∂_r and ∂_θ are non-zero.
    // Returns FALSE if the metric could not be inverted at (r, θ); Γ is then
    // set to zero but the caller MUST test the return value. A silent Γ = 0
    // is flat space: at S4 it would feed the GRHD source terms and
    // would produce a plausible and wrong evolution.

    [[nodiscard]] bool christoffel(double r, double theta, double Gamma[4][4][4]) const;

    // Derivatives ∂_λ g_μν (numerical). Exposed for the metric compatibility
    // test ∇_λ g_μν = 0.

    void metricDerivatives(double r, double theta, double dg[4][4][4]) const;

private:
    double M_;
    double a_;
};

}  // namespace grmhd
