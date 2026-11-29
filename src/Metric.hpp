#pragma once

namespace bhsim {

// -----------------------------------------------------------------------------
// Kerr geometry (rotating black hole), Boyer-Lindquist coordinates.
//
//   Σ = r² + a²cos²θ ,   Δ = r² - 2Mr + a²
//   ds² = -(1 - 2Mr/Σ)dt² - (4Mar sin²θ/Σ) dt dφ + (Σ/Δ)dr² + Σ dθ²
//         + (r² + a² + 2Ma²r sin²θ/Σ) sin²θ dφ²
//
// a = J/M is the specific angular momentum (a length). a = 0 gives back
// Schwarzschild. This class provides the geometric quantities, the orbital
// quantities of the disc (prograde equatorial circular orbits),
// the complete redshift factor (gravitational + Doppler + frame-dragging)
// and the relativistic Page-Thorne flux (Novikov-Thorne model).
// -----------------------------------------------------------------------------
class Kerr {
public:
    Kerr(double M = 1.0, double a = 0.0) : M_(M), a_(a) {}

    double mass() const { return M_; }
    double spin() const { return a_; }              // a (longueur)
    double spinStar() const { return a_ / M_; }     // a/M ∈ [0,1)

    double delta(double r) const { return r * r - 2.0 * M_ * r + a_ * a_; }
    double sigma(double r, double cosTheta) const { return r * r + a_ * a_ * cosTheta * cosTheta; }

    // --- ZAMO tetrad (Zero Angular Momentum Observer / Bardeen's locally
    // non-rotating observer) at (r, θ). Exact orthonormal frame carried by the
    // zero-angular-momentum observer, dragged at ω = -g_tφ/g_φφ:
    //   e_(t) = (∂_t + ω ∂_φ)/α ,  e_(r) = √(Δ/Σ) ∂_r ,
    //   e_(θ) = ∂_θ/√Σ ,           e_(φ) = ∂_φ/√g_φφ
    // with the lapse α = √(ΣΔ/A) and A = (r²+a²)² - a²Δ sin²θ.
    struct ZamoFrame {
        double sigma, delta, A;     // Σ, Δ, A
        double lapse, omega;        // α = √(ΣΔ/A) ,  ω = 2Mar/A
        double gphiphi;             // g_φφ = A sin²θ / Σ
        double sinTheta, cosTheta;
    };
    ZamoFrame zamo(double r, double theta) const;

    double horizonOuter() const;   // r+ = M + sqrt(M² - a²)
    double horizonInner() const;   // r- = M - sqrt(M² - a²)
    double ergosphereEquator() const { return 2.0 * M_; }
    double iscoPrograde() const;   // innermost stable orbit (Bardeen formula)

    // Prograde equatorial circular orbit (geodesic of the disc matter).
    double orbitalOmega(double r) const;   // Ω = dφ/dt
    double orbitalUt(double r) const;      // u^t = dt/dτ

    // Redshift factor g = ν_obs/ν_em for a disc element (prograde circular
    // orbit at r) seen by the camera's ZAMO observer, of lapse α_obs and
    // dragging ω_obs (defaults α=1, ω=0 = observer at infinity).
    // The photon has a Killing energy E = 1 and an axial angular momentum Lz
    // (both conserved). Includes gravity, Doppler and frame dragging at
    // emission AND at reception:  g = (1 - ω_obs Lz) / [α_obs u^t (1 - Ω Lz)].
    double diskRedshift(double r, double Lz,
                        double alphaObs = 1.0, double omegaObs = 0.0) const;

    // Page-Thorne radiative flux (dimensionless form, >= 0, zero at the ISCO).
    // Novikov-Thorne relativistic thin-disc model.
    double pageThorneFlux(double r) const;

private:
    double M_;
    double a_;
};

}  // namespace bhsim
