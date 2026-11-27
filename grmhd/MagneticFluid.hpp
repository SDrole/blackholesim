#pragma once
#include "Fluid.hpp"
#include <array>

namespace grmhd {
// Eulerian orthonormal frame, c=1, magnetic 4pi absorbed, no densitization.
using Field = std::array<double,3>;
struct MagneticPrimitive {
    PrimitiveState fluid;
    Field B{};
};
struct MagneticConserved {
    ConservedState fluid;
    Field B{};
};
// Failure leaves the output unchanged. No atmosphere or floors at this layer.
bool magneticConserved(const MagneticPrimitive&, const IdealGasEOS&, MagneticConserved&);
bool magneticPrimitive(const MagneticConserved&, const IdealGasEOS&, MagneticPrimitive&, RecoveryStatus&);
// Flux of (D,S1,S2,S3,tau,B1,B2,B3) through a Cartesian unit normal.
std::array<double,8> magneticFlux(const MagneticPrimitive&, const MagneticConserved&,
                                  const IdealGasEOS&, int dir);
}
