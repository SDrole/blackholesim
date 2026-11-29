#pragma once

namespace bhsim {

// -----------------------------------------------------------------------------
// Local plasma state at a point of spacetime - the common interface between
// the current procedural backend (stylised MHD texture, see Renderer.cpp) and
// a future GRMHD backend (ingestion of real snapshots in iharm HDF5 format).
// See docs/SESSION_LOG_AND_ROADMAP.md for the full plan (Track A/B).
//
// All quantities are in geometrised units (G = c = 1), consistent with the
// rest of the engine. A future GRMHD backend will populate these same fields
// by interpolation in a data cube instead of computing them analytically -
// the rest of the pipeline (synchrotron, polarised transfer) depends only on
// this structure, never on the source of the data.
// -----------------------------------------------------------------------------
struct PlasmaState {
    double rho     = 0.0;   // density (here: relative opacity factor, dimensionless)
    double Theta_e = 0.0;   // dimensionless electron temperature kT_e/(m_e c²)
                             // - not populated before step 2 (R-high/R-low prescription)

    // Fluid four-velocity (contravariant, Boyer-Lindquist coordinates
    // locales) : u^t, u^r, u^theta, u^phi.
    double u4[4] = {0.0, 0.0, 0.0, 0.0};

    // Magnetic field four-vector (contravariant, same frame). In the
    // current procedural backend this is a TOY field (toroidal, aligned with
    // the flow, arbitrary magnitude) - not a real GRMHD output. Not used
    // before steps 3-4 (synchrotron coefficients / polarisation).
    double B4[4] = {0.0, 0.0, 0.0, 0.0};

    bool valid = false;   // outside the plasma torus / density below the floor
};

}  // namespace bhsim
