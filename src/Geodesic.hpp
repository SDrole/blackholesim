#pragma once
#include <cmath>
#include "Metric.hpp"

namespace bhsim {

// -----------------------------------------------------------------------------
// Canonical state of a photon in Boyer-Lindquist coordinates.
// We integrate the Hamilton equations coming from the super-Hamiltonian
//   H = ½ g^{μν} p_μ p_ν = 0   (null geodesic).
// Since t and φ are cyclic, p_t = -E and p_φ = Lz are conserved: we propagate
// only (r, θ, φ, p_r, p_θ). The turning points (where p_r, p_θ change
// sign) are crossed with no square-root ambiguity.
// -----------------------------------------------------------------------------
struct State {
    double r     = 0.0;
    double theta = 0.0;
    double phi   = 0.0;
    double pr    = 0.0;   // p_r
    double pth   = 0.0;   // p_θ
};

// Constants of motion (computed from the initial conditions).
struct Constants {
    double E  = 1.0;   // energy (normalised to 1)
    double Lz = 0.0;   // axial angular momentum = p_φ
    double Q  = 0.0;   // Carter constant (zero for an equatorial orbit)
    double K  = 0.0;   // K = Q + (Lz - aE)²  (constant of the Killing tensor)
};

// --- State seen as a 5-component vector (for the integrator) ----------------
inline State operator+(const State& a, const State& b) {
    return {a.r + b.r, a.theta + b.theta, a.phi + b.phi, a.pr + b.pr, a.pth + b.pth};
}
inline State operator-(const State& a, const State& b) {
    return {a.r - b.r, a.theta - b.theta, a.phi - b.phi, a.pr - b.pr, a.pth - b.pth};
}
inline State operator*(double s, const State& a) {
    return {s * a.r, s * a.theta, s * a.phi, s * a.pr, s * a.pth};
}
inline State operator*(const State& a, double s) { return s * a; }

// Weighted error norm (Hairer-style step control: atol + rtol|y|).
// Indispensable here because r ~ 1000 coexists with angles ~ 1.
inline double scaledErrorNorm(const State& e, const State& y, double atol, double rtol) {
    auto w = [&](double ei, double yi) {
        const double sc = atol + rtol * std::fabs(yi);
        const double q = ei / sc;
        return q * q;
    };
    const double s = w(e.r, y.r) + w(e.theta, y.theta) + w(e.phi, y.phi)
                   + w(e.pr, y.pr) + w(e.pth, y.pth);
    return std::sqrt(s / 5.0);
}

// Right-hand side of the Hamilton equations: dState/dλ.
State geodesicRHS(const State& s, const Kerr& bh, const Constants& c);

// Carter constant K recomputed from the current state (in order to check
// its conservation along the integration).
double carterK(const State& s, const Kerr& bh, const Constants& c);

}  // namespace bhsim
