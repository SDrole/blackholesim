#include "Camera.hpp"
#include <algorithm>
#include <cmath>

namespace bhsim {

Camera::Camera(const Config& cfg, const Kerr& bh)
    : bh_(bh), rObs_(cfg.cameraDistance), width_(cfg.width), height_(cfg.height) {
    // Inclination given above the equatorial plane -> polar angle θ_obs.
    thetaObs_ = (90.0 - cfg.cameraInclination) * kPi / 180.0;
    halfWidth_  = cfg.imageHalfWidth;
    halfHeight_ = halfWidth_ * (static_cast<double>(height_) / static_cast<double>(width_));

    // ZAMO tetrad of the camera: lapse α and dragging ω at (r_obs, θ_obs).
    const Kerr::ZamoFrame z = bh_.zamo(rObs_, thetaObs_);
    obsLapse_ = z.lapse;
    obsOmega_ = z.omega;
}

Photon Camera::generateRay(int i, int j, double offX, double offY) const {
    const double a = bh_.spin();

    // Plan image : α horizontal (droite +), β vertical (haut +), en M.
    const double alpha = (2.0 * (i + offX) / width_  - 1.0) * halfWidth_;
    const double beta  = (1.0 - 2.0 * (j + offY) / height_) * halfHeight_;

    // Exact ZAMO tetrad at the camera point (r_obs, θ_obs).
    const Kerr::ZamoFrame z = bh_.zamo(rObs_, thetaObs_);

    // Pinhole camera (focal length = r_obs) mounted on the ZAMO, aimed at the
    // centre: ingoing radial direction -e_r, image axes aligned on (e_θ, e_φ).
    // Unit viewing direction n̂ in the orthonormal frame (e_r, e_θ, e_φ).
    const double xh = alpha / rObs_;     // tan de l'angle image horizontal
    const double yv = beta  / rObs_;     // tan de l'angle image vertical
    double nr = -1.0, nth = yv, nph = -xh;            // β -> +e_θ , α -> -e_φ
    const double inv = 1.0 / std::sqrt(nr * nr + nth * nth + nph * nph);
    nr *= inv; nth *= inv; nph *= inv;                // |n̂| = 1

    // Quadrivecteur impulsion local du photon : p^(a) = E_loc (1, n̂). Passage
    // ZAMO frame -> coordinates: Lz = √g_φφ n_φ E_loc, E = (α + ω√g_φφ n_φ)E_loc,
    // p_θ = √Σ n_θ E_loc, p_r = √(Σ/Δ) n_r E_loc. We normalise E = 1 (Killing
    // energy) by setting E_loc = 1/Ẽ, which rescales the whole covector p_μ by
    // 1/Ẽ (the null geodesic is unchanged: H = 0 preserved).
    const double sqrtGpp = std::sqrt(z.gphiphi);
    const double Etilde  = z.lapse + z.omega * sqrtGpp * nph;     // E pour E_loc = 1

    Constants c;
    c.E  = 1.0;
    c.Lz = (sqrtGpp * nph) / Etilde;

    State s;
    s.r     = rObs_;
    s.theta = thetaObs_;
    s.phi   = 0.0;
    s.pr    = std::sqrt(z.sigma / z.delta) * nr / Etilde;   // entrant (n_r < 0)
    s.pth   = std::sqrt(z.sigma)           * nth / Etilde;  // p_θ

    // Carter constant Q (photon, μ = 0) and K of the Killing tensor, consistent
    // with carterK(): Q = p_θ² + cos²θ ( Lz²/sin²θ - a²E² ).
    c.Q = s.pth * s.pth
        + z.cosTheta * z.cosTheta
          * (c.Lz * c.Lz / (z.sinTheta * z.sinTheta) - a * a * c.E * c.E);
    const double LmaE = c.Lz - a * c.E;
    c.K = c.Q + LmaE * LmaE;

    return { s, c };
}

}  // namespace bhsim
