#pragma once
#include "Fluid.hpp"
#include "EOS.hpp"

namespace grmhd {

// -----------------------------------------------------------------------------
// S3 - 1D SRHD physical fluxes and characteristic speeds.
//
// Minkowski space (α=1, β^i=0, γ_ij=δ_ij), but NONE of these formulas assumes
// flatness in its structure: they are written as functions of
// (ρ, u, v^i, p, W), so that S4 will only have to supply γ_ij/α/β^i to
// generalise them without rewriting the interface.
//
// ---- DERIVATION OF THE FLUXES (not copied from another code) ---------------
// Energy-momentum tensor of a perfect fluid:
//     T^{μν} = ρ h u^μ u^ν + p g^{μν}
//
// Our conserved variables (S2, Eulerian projections, not densitised):
//     D   = ρW ,   S_i = ρhW² v_i ,   τ = ρhW² - p - D
//
// Flux in the x direction:
//   * mass    : the flux of D is ρW v^x                   -> F_D = D v^x
//   * momentum: T^x_i = ρh u^x u_i + p δ^x_i
//               = ρhW² v^x v_i + p δ^x_i                   -> F_{S_i} = S_i v^x + p δ^x_i
//   * energy  : the Eulerian energy density is E = ρhW² - p = τ + D,
//               its flux is S^x = ρhW² v^x. The flux of τ = E - D is therefore
//               S^x - D v^x = (ρhW² - ρW) v^x = (τ + p) v^x
//               -> F_τ = (τ + p) v^x   [both writings are identical,
//                                        verified in the tests]
//
// Consistency check against S2: at rest (v=0, W=1) we have D=ρ, S_i=0,
// τ=u, and ALL the fluxes vanish except F_{S_x} = p. That is exactly the
// pushing pressure - explicitly tested.
// -----------------------------------------------------------------------------

// "Working" primitive variables of the solver: we handle v^i (and not ũ^i)
// in the fluxes because it is v^i that appears naturally in T^{μν}.
// The conversion ũ^i <-> v^i is local and exact: v^i = ũ^i / W.
struct FluidVars {
    double rho = 0.0;
    double u   = 0.0;      // internal energy density
    double v[3] = {0.0, 0.0, 0.0};
    double p   = 0.0;
    double W   = 1.0;
    double h   = 1.0;      // specific enthalpy
    double cs2 = 0.0;      // sound speed squared
};

// Builds the working variables from the S2 primitives.
FluidVars makeFluidVars(const PrimitiveState& P, const IdealGasEOS& eos);

// Physical flux in the `dir` direction (0=x, 1=y, 2=z).
// Order of the components: (D, S_x, S_y, S_z, tau).
void physicalFlux(const FluidVars& f, const ConservedState& U, int dir,
                  double F[5]);

// -----------------------------------------------------------------------------
// RELATIVISTIC CHARACTERISTIC SPEEDS
//
// v ± c_s is WRONG in relativity. Two distinct reasons:
//   1. the composition of velocities is not Galilean;
//   2. in the presence of TRANSVERSE velocities, the eigenvalues depend on
//      the full v² and not only on v^x - a point that a mere
//      "relativistic addition" substitution would miss.
//
// Eigenvalues of the 1D SRHD system (Valencia formulation):
//     λ_0 = v^x                                   (multiplicity 3, material
//                                                  waves / contact)
//     λ_± = [ v^x(1-c_s²) ± c_s √( (1-v²)[1 - v²c_s² - (v^x)²(1-c_s²)] ) ]
//           / (1 - v² c_s²)
// with v² = δ_ij v^i v^j.
//
// PROVENANCE AND VERIFICATION: standard formulation of the SRHD system in
// Eulerian coordinates (see Font, Living Rev. Relativity; Marti & Muller).
// Rather than trusting the transcription, the tests check:
//   * v -> 0        =>  λ_± -> ± c_s
//   * c_s -> 0      =>  λ_± -> v^x  (pure advection with the fluid)
//   * v_transverse = 0 => reduces to the relativistic addition
//                         (v^x ± c_s)/(1 ± v^x c_s)   [identity demonstrated
//                         algebraically in the tests]
//   * |λ| < 1 everywhere (causality) over a wide sweep
// -----------------------------------------------------------------------------
struct SignalSpeeds {
    double lambdaMinus = 0.0;
    double lambdaPlus  = 0.0;
    double lambda0     = 0.0;
};

SignalSpeeds characteristicSpeeds(const FluidVars& f, int dir);

// --- Instrumentation of the GUARDS of characteristicSpeeds ------------------
// These clamps are legitimate in production (they stop a NaN propagating from
// a state already outside the domain), but in VALIDATION they could mask an
// unphysical state and make a test pass for the wrong reason.
// We therefore count them, in order to DEMONSTRATE - and not assert - that
// they never trigger in the scientific tests.
struct CharacteristicClampCounters {
    long long cs2Clamped     = 0;   // c_s² clamped into [0,1]
    long long discNegative   = 0;   // radicand < 0 -> root forced to 0
    long long denomDegenerate = 0;  // 1 - v²c_s² ~ 0 (requires v² = c_s² = 1)
    long long lambdaClamped  = 0;   // |λ| > 1 clamped into [-1,1]
    long long total() const {
        return cs2Clamped + discNegative + denomDegenerate + lambdaClamped;
    }
};
const CharacteristicClampCounters& characteristicClampCounters();
void resetCharacteristicClampCounters();

}  // namespace grmhd
