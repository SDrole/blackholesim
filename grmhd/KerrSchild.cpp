#include "KerrSchild.hpp"
#include "LinAlg.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace grmhd {

bool KerrSchild::parametersValid() const {
    // ADMISSIBLE KERR DOMAIN: M > 0 and |a| <= M.
    //  * M <= 0 is not a black hole.
    //  * |a| > M is a NAKED SINGULARITY: no horizon any more, M² - a² < 0.
    //    The clamp `d > 0 ? d : 0` silently turned that case into the
    //    extremal case, that is, returned a horizon that does not exist.
    //  * |a| = M (extremal) is ADMITTED and not degenerate here: d = 0
    //    exactly, r+ = r- = M. A legitimate physical limit, not rejected.
    if (!std::isfinite(M_) || !std::isfinite(a_)) return false;
    if (!(M_ > 0.0)) return false;
    return std::fabs(a_) <= M_;
}

bool KerrSchild::horizons(double& rPlus, double& rMinus) const {
    if (!parametersValid()) { rPlus = rMinus = 0.0; return false; }
    const double d = M_ * M_ - a_ * a_;
    // d >= 0 is GUARANTEED here by parametersValid(): the max(...,0) no longer
    // corrects an invalid input, it only absorbs a rounding -0.0 at the exact
    // extremal case.
    const double s = std::sqrt(std::max(d, 0.0));
    rPlus  = M_ + s;
    rMinus = M_ - s;
    return true;
}

double KerrSchild::horizonOuter() const {
    double rp = 0.0, rm = 0.0;
    return horizons(rp, rm) ? rp : std::numeric_limits<double>::quiet_NaN();
}

double KerrSchild::horizonInner() const {
    double rp = 0.0, rm = 0.0;
    return horizons(rp, rm) ? rm : std::numeric_limits<double>::quiet_NaN();
}

void KerrSchild::metricCovariant(double r, double theta, double g[4][4]) const {
    const double ct = std::cos(theta);
    // Floor on sinθ: the polar axis is a COORDINATE singularity (not a
    // physical one). GRMHD codes offset their grid so as never to evaluate
    // exactly on the axis; this floor is a safety net.
    const double st = std::max(std::fabs(std::sin(theta)), 1e-14);
    metricFromTrig<double>(r, st, ct, M_, a_, g);
}

double KerrSchild::sqrtNegGAnalytic(double r, double theta) const {
    const double ct = std::cos(theta);
    const double st = std::max(std::fabs(std::sin(theta)), 1e-14);
    const double Sigma = r * r + a_ * a_ * ct * ct;
    return Sigma * st;
}

bool KerrSchild::metricAt(double r, double theta, Metric4& out) const {
    metricCovariant(r, theta, out.g);
    if (!invert4x4(out.g, out.ginv)) return false;
    const double det = det4x4(out.g);
    if (!(det < 0.0)) return false;          // signature (-,+,+,+) => det < 0
    out.sqrtNegG = std::sqrt(-det);
    return true;
}

void KerrSchild::metricDerivatives(double r, double theta, double dg[4][4][4]) const {
    for (int l = 0; l < 4; ++l)
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                dg[l][i][j] = 0.0;

    // Stationary (∂_t = 0) and axisymmetric (∂_φ = 0): nothing to compute
    // for λ = 0 and λ = 3. This is also a checkable invariant of the model.

    // Differentiation step: proportional to the local scale, bounded from
    // below. Order-2 central differences => error O(h²) ~ 1e-11 relative.
    const double hr = 1e-6 * std::max(std::fabs(r), 1.0);
    const double ht = 1e-6;

    double gp[4][4], gm[4][4];

    metricCovariant(r + hr, theta, gp);
    metricCovariant(r - hr, theta, gm);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            dg[1][i][j] = (gp[i][j] - gm[i][j]) / (2.0 * hr);

    metricCovariant(r, theta + ht, gp);
    metricCovariant(r, theta - ht, gm);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            dg[2][i][j] = (gp[i][j] - gm[i][j]) / (2.0 * ht);
}

bool KerrSchild::christoffel(double r, double theta, double Gamma[4][4][4]) const {
    Metric4 m;
    if (!metricAt(r, theta, m)) {
        // Γ = 0 is FILLED then REPORTED. The filling avoids leaving
        // uninitialised bytes on exit; the `false` is the real contract.
        // Not reporting it would be dangerous at S4: Γ will feed the GRHD
        // source terms, and Γ = 0 (flat space) would produce a plausible but
        // wrong evolution, with no symptom at all.
        for (int l = 0; l < 4; ++l)
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    Gamma[l][i][j] = 0.0;
        return false;
    }

    double dg[4][4][4];
    metricDerivatives(r, theta, dg);

    // Γ^λ_μν = ½ g^λσ (∂_μ g_σν + ∂_ν g_σμ - ∂_σ g_μν)
    for (int l = 0; l < 4; ++l) {
        for (int mu = 0; mu < 4; ++mu) {
            for (int nu = mu; nu < 4; ++nu) {   // symmetric in (μ,ν)
                double sum = 0.0;
                for (int s = 0; s < 4; ++s) {
                    sum += m.ginv[l][s] * (dg[mu][s][nu] + dg[nu][s][mu] - dg[s][mu][nu]);
                }
                Gamma[l][mu][nu] = 0.5 * sum;
                Gamma[l][nu][mu] = Gamma[l][mu][nu];
            }
        }
    }
    return true;
}

}  // namespace grmhd
