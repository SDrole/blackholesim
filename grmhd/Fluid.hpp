#pragma once
#include "EOS.hpp"

namespace grmhd {

// -----------------------------------------------------------------------------
// S2 - Fluid variables and primitive <-> conserved conversion.
//      PURE RELATIVISTIC HYDRODYNAMICS: no magnetic field at this stage.
//
// ---- PRIMITIVE VARIABLES (HARM/iharm convention) ---------------------------
//   ρ      rest-mass density
//   u      INTERNAL ENERGY DENSITY (not the pressure - HARM convention)
//   ũ^i    velocity relative to the normal observer
//
// The choice of ũ^i rather than v^i is deliberate and determines the
// robustness of the whole inversion: ũ^i is subject to NO constraint, whereas
// v^i would require v² < 1. The Lorentz factor is reconstructed from
//        W = √(1 + γ_ij ũ^i ũ^j)
// which is ≥ 1 by construction: a superluminal velocity is STRUCTURALLY
// impossible, it cannot be produced by an iteration that goes astray.
// In flat space (S2), γ_ij = δ_ij and ũ^i = W v^i.
//
// ---- CONSERVED VARIABLES ("Valencia" formulation) --------------------------
//   D    = ρ W                  mass density in the lab frame
//   S_i  = ρ h W² v_i           momentum density
//   τ    = ρ h W² - p - D       energy density MINUS the rest mass
//
// The "- D" is essential: without it, in the non-relativistic limit, the
// (small) internal energy would be drowned in the (large) mass energy and
// lost to catastrophic cancellation.
//
// ---- DENSITISATION: DELIBERATELY ABSENT from the stored representation -----
// The variables above are the NON-densitised Eulerian projections.
// The volume factor is a multiplier common to every component: it CANCELS
// EXACTLY in the inversion (D, S_i, τ appear homogeneously there). Including
// it here would add no information and would weigh down the validation of S2.
// It will be applied by the flux solver (S3/S4), where it has its geometric
// meaning, the conservation law reading
//        ∂_t(√γ U) + ∂_i(√γ F^i) = √γ S.
// The ConservedState structure will NOT have to change for that.
//
// MIND THE FACTOR, TWO CONVENTIONS COEXIST IN THE LITERATURE:
//   * Valencia (the one of our definitions) densitises by **√γ**
//     (determinant of the 3-metric):
//         D = √γ ρW ,  S_i = √γ ρhW²v_i ,  τ = √γ(ρhW² - p) - D
//   * HARM uses the COORDINATE projections T^t_ν and densitises by
//     **√-g = α√γ**.
//   The two coincide for D (√-g·ρu^t = α√γ·ρW/α = √γ·ρW), but they really are
//   two distinct conventions: do not write √-g for the Valencia form.
//
// ---- WHAT WILL CHANGE AT S4 / S5 -------------------------------------------
// S4 (curved metric). An important point, checked against the standard 3+1
//   formulation: the DEFINITIONS of D, S_i, τ above involve NEITHER lapse NOR
//   shift - they are local Eulerian projections of the energy-momentum
//   tensor, and their algebraic forms stay identical.
//   What really changes:
//     - W = 1/√(1 - γ_ij v^i v^j)   : the 3-metric replaces δ_ij;
//     - indices are raised/lowered by γ_ij and no longer by δ_ij;
//     - α and β^i enter the FLUXES (F^i = α(...) - β^i U) and the SOURCE
//       TERMS (derivatives of the metric);
//     - α and β^i also enter the relation between the primitive ũ^i and the
//       coordinate four-velocity:  u^t = W/α ,  u^i = ũ^i - W β^i/α.
//   The STRUCTURES are unchanged; only the conversion functions become
//   metric-dependent.
//   (An earlier version of this comment claimed that "S_i/τ involve lapse and
//    shift" - that was wrong and would have propagated a mistaken convention
//    all the way to S4.)
// S5 (magnetised): addition of B^i to the primitives and of the Maxwell terms
//   to the energy-momentum tensor -> extension by ADDING fields. The
//   magnetised inversion is a DIFFERENT algorithm (markedly harder, Noble et
//   al. 2006), not a touch-up of this one.
// -----------------------------------------------------------------------------

struct PrimitiveState {
    double rho = 0.0;        // rest-mass density
    double u   = 0.0;        // internal energy density
    double utilde[3] = {0.0, 0.0, 0.0};   // ũ^i (sans contrainte)
};

struct ConservedState {
    double D   = 0.0;        // ρW
    double S[3] = {0.0, 0.0, 0.0};        // ρhW²v_i
    double tau = 0.0;        // ρhW² - p - D
};

// --- Diagnostic of the inversion --------------------------------------------
// An explicit requirement: S3 must be able to COUNT and DIAGNOSE the failures
// of primitive recovery, not merely observe that "it worked".
enum class RecoveryFailure {
    None = 0,
    NonFiniteInput,        // NaN/Inf in the conserved state
    NonPositiveDensity,    // D <= 0
    EnergyBelowMomentum,   // E = τ+D <= |S|: inadmissible conserved state (v >= 1)
    BracketFailed,         // impossible d'encadrer la racine
    NoConvergence,         // iterations exhausted
    UnphysicalResult,      // solution found but outside the physical domain
    NegativeInternalEnergy // u < 0 by cancellation: a CONDITIONING limit,
                            // distinct from an algorithmic failure (see S3:
                            // it is for the floor policy to decide)
};

struct RecoveryStatus {
    bool converged = false;
    int  iterations = 0;
    double residual = 0.0;             // |f(p)| final
    RecoveryFailure failure = RecoveryFailure::None;

    // Diagnostics useful to the solver (S3) for spotting the limiting zones.
    double lorentzFactor = 0.0;
    bool   usedBisection = false;      // the guard had to step in

    // NON-FATAL DIAGNOSTIC, distinct from RecoveryFailure.
    //
    // True when the inversion returned u = 0 because the conserved state is
    // INDISTINGUISHABLE from an exactly cold fluid at the available precision.
    // The recovery succeeds (converged = true, failure = None): u = 0 is the
    // best representable state. But the information "was this a true u = 0, or
    // a u > 0 that fell below the conditioning floor?" is definitively lost
    // - see the indistinguishability demonstration in tests_s2.cpp (block D).
    //
    // This flag exists so that S3 can COUNT these events and decide its floor
    // policy knowingly, instead of letting them pass silently for ordinary
    // cold fluids.
    bool coldAtMachinePrecision = false;
};

const char* toString(RecoveryFailure f);

// --- Conversions -------------------------------------------------------------

// P -> U: entirely analytic, no iteration.
ConservedState primitiveToConserved(const PrimitiveState& P, const IdealGasEOS& eos);

// U -> P: 1D inversion in pressure, bracketed and protected.
//
// Strategy (requirement: do not trust a bare Newton):
//   * prior validation of the admissibility of the conserved state;
//   * explicit bracket [p_lo, p_hi] with a check of the sign change BEFORE
//     iterating;
//   * SAFEGUARDED Newton ("rtsafe"): at each step, if Newton leaves the
//     bracket or does not shrink the interval enough, we fall back on a
//     bisection. Convergence is therefore guaranteed by the bisection, speed
//     by Newton;
//   * NO corrective floor: an inadmissible state is REPORTED, never silently
//     turned into a valid state. The floors will be an explicit policy of the
//     solver at S3, not a cosmetic touch here.
//
// On failure, `P` is left unchanged and `status.failure` gives the reason.
bool conservedToPrimitive(const ConservedState& U, const IdealGasEOS& eos,
                          PrimitiveState& P, RecoveryStatus& status);

// Lorentz factor associated with primitives (flat space: W = √(1+ũ²)).

double lorentzFactor(const PrimitiveState& P);

}  // namespace grmhd
