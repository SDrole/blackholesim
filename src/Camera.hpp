#pragma once
#include "Geodesic.hpp"
#include "Metric.hpp"
#include "Config.hpp"

namespace bhsim {

// Initial photon: canonical state + constants of motion.
struct Photon {
    State     state;
    Constants constants;
};

// -----------------------------------------------------------------------------
// Camera = ZAMO observer (Zero Angular Momentum Observer, locally non-
// rotating) at a FINITE distance (r_obs, θ_obs). On its exact orthonormal
// tetrad we mount a pinhole camera (focal length = r_obs) aimed at the centre
// incoming -e_r); the image axes align with the local vectors: β -> +e_θ
// (up), α -> -e_φ (right). Each pixel (α, β) defines a unit viewing direction
// n̂ in the local frame, hence the photon momentum four-vector
// p^(a) = E_loc (1, n̂), transformed into Boyer-Lindquist coordinates by the
// tetrad. From it we get EXACTLY the conserved constants (E, Lz, Q), with the
// normalisation E = 1 (Killing energy):
//   Lz = √g_φφ n_φ E_loc ,   E = (α + ω √g_φφ n_φ) E_loc ,   p_θ = √Σ n_θ E_loc ...
// At r_obs -> ∞ (α->1, ω->0), this scheme gives back the Bardeen relations
// (Lz = -α sinθ_obs, Q = β² + (α²-a²)cos²θ_obs): an exact extension to finite distance.
// -----------------------------------------------------------------------------
class Camera {
public:
    Camera(const Config& cfg, const Kerr& bh);

    // Photon for pixel (i, j). (offX, offY) ∈ [0,1): sub-pixel offset.
    Photon generateRay(int i, int j, double offX = 0.5, double offY = 0.5) const;

    double observerRadius() const { return rObs_; }
    double observerLapse()  const { return obsLapse_; }   // α of the ZAMO tetrad (camera)
    double observerOmega()  const { return obsOmega_; }   // ω (frame dragging) at the camera

private:
    Kerr   bh_;
    double rObs_, thetaObs_;
    int    width_, height_;
    double halfWidth_, halfHeight_;
    double obsLapse_ = 1.0, obsOmega_ = 0.0;   // ZAMO tetrad at (r_obs, θ_obs)
};

}  // namespace bhsim
