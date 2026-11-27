#pragma once
#include "Flux.hpp"

namespace grmhd {

// -----------------------------------------------------------------------------
// Approximate Riemann solver, with an interface designed to be replaceable.
//
// Baseline choice: HLLE. Preferring a well validated HLLE over an HLLC
// introduced too early is a deliberate decision:
//   * robust on strong shocks, with very few pathological branches;
//   * generalises naturally to GRHD and then GRMHD;
//   * an excellent reference point for telling a PHYSICS BUG apart from a
//     mere lack of resolution. An HLLC that "works better" would hide that
//     distinction exactly when it is most needed.
// Known and accepted cost: HLLE is diffusive on contact discontinuities,
// since it does not restore the intermediate wave. This shows up on the shock
// tubes and is NOT a bug; it is measured in the tests.
//
// The interface takes the RECONSTRUCTED left and right states and returns the
// face flux. Adding HLLC or HLLD later means adding a function with the same
// signature, without touching the rest of the solver.
// -----------------------------------------------------------------------------

struct RiemannInput {
    FluidVars      fL, fR;    // working variables on either side
    ConservedState uL, uR;    // the matching conserved states
};

// HLLE numerical flux along direction `dir`.
//   a_L = min(0, lambda-_L, lambda-_R) ,  a_R = max(0, lambda+_L, lambda+_R)
//   F = (a_R F_L - a_L F_R + a_R a_L (U_R - U_L)) / (a_R - a_L)
// The supersonic cases (a_L >= 0 or a_R <= 0) return the upwind flux directly,
// which guarantees F(U,U) = F_phys(U) exactly (tested).
void hlleFlux(const RiemannInput& in, int dir, double F[5]);

// States in an orthonormal spatial frame. At the face, velocities and fluxes
// become scale * (v or F) - shift * (1 or U).
void hlleFluxInFrame(const RiemannInput& in, int dir, double scale, double shift,
                     double F[5]);

}  // namespace grmhd
