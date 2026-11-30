#pragma once
#include <string>
#include "Solver1D.hpp"

namespace grmhd {

// -----------------------------------------------------------------------------
// Minimal HDF5 writer - a roadmap debt falling due at S3.
//
// Goal at this stage: that the serialisation INFRASTRUCTURE works and is
// tested, not to produce a complete GRMHD snapshot (which would make no
// sense: there is neither a magnetic field nor a curved metric before S5/S4).
//
// ---- ORIENTATION TOWARDS THE iharm/HARM CONTRACT ---------------------------------
// The dataset names follow the iharm convention (`prims/RHO`, `prims/UU`,
// `prims/U1..U3`) so that the S4 reader does not have to handle two schemas.
//
// FIELDS DELIBERATELY ABSENT AT THIS STAGE - documented as absent rather
// than invented with dummy values (rule: do not fabricate data):
//   * `prims/B1..B3`  : no magnetic field before S5.
//   * metric / FMKS grid, spin `a`, lapse, shift: Minkowski space here,
//     there is no curved metric to write.
//   * `t` is written, but it is a Minkowski time, not a Kerr-Schild
//     coordinate time.
// The attribute `bhsim_stage` = "S3-SRHD-flat" explicitly marks the level of
// completeness of the file, so that a reader never confuses it with a real
// GRMHD snapshot.
// -----------------------------------------------------------------------------

// Writes the current state of the solver. Returns false on HDF5 failure.
bool writeSnapshotHDF5(const Solver1D& solver, const std::string& path);

// Content read back - COVERS EVERY dataset and attribute actually written.
// A round trip that reads back only part of the fields does not test the
// writer: it tests the fields one thought of reading back.
struct SnapshotContents {
    std::vector<double> x, rho, uu, u1, u2, u3;
    double t = 0.0;
    double gam = 0.0;
    int nx = 0;
    std::string stage;          // bhsim_stage
    std::string metric;         // metric
    std::string absentFields;   // absent_fields
};

bool readSnapshotHDF5(const std::string& path, SnapshotContents& out);

}  // namespace grmhd
