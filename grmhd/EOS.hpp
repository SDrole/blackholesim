#pragma once
#include <cmath>

namespace grmhd {

// -----------------------------------------------------------------------------
// Equation of state - ISOLATED behind a minimal interface.
//
// Rationale: do not scatter Γ and the thermodynamic relations through the
// solver. Everything that assumes "ideal gas" must go through here, so
// that a change of EOS (Mignone & McKinney / Synge, at S5+ should the need
// arise) stays local.
//
// HARM convention: the primitive thermodynamic variable is the INTERNAL
// ENERGY DENSITY `u` (and not the pressure). ε = u/ρ is the specific
// internal energy, h = 1 + ε + p/ρ the specific enthalpy.
//
// Γ-law: p = (Γ-1) u.
// -----------------------------------------------------------------------------
class IdealGasEOS {
public:
    explicit IdealGasEOS(double gamma = 4.0 / 3.0) : gamma_(gamma) {}

    double gamma() const { return gamma_; }

    // p(ρ, u) = (Γ-1) u   - independent of ρ for a Γ-law.
    double pressure(double /*rho*/, double u) const { return (gamma_ - 1.0) * u; }

    // u(ρ, p): inverse of the previous one.
    double internalEnergy(double /*rho*/, double p) const { return p / (gamma_ - 1.0); }

    // Specific enthalpy h = 1 + ε + p/ρ = 1 + Γ u / ρ  (for a Γ-law).
    double specificEnthalpy(double rho, double u) const {
        return 1.0 + gamma_ * u / rho;
    }

    // Sound speed squared, relativistic form: c_s² = Γ p / (ρ h).
    // Not used at S2 (no fluxes), but defined here so that S3 finds it in
    // the right place rather than reinventing it in the solver.
    double soundSpeed2(double rho, double u) const {
        const double p = pressure(rho, u);
        const double h = specificEnthalpy(rho, u);
        return (h > 0.0) ? (gamma_ * p / (rho * h)) : 0.0;
    }

private:
    double gamma_;
};

}  // namespace grmhd
