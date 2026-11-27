#include "Riemann.hpp"

#include <algorithm>
#include <cmath>

namespace grmhd {

void hlleFlux(const RiemannInput& in, int dir, double F[5]) {
    hlleFluxInFrame(in, dir, 1.0, 0.0, F);
}

void hlleFluxInFrame(const RiemannInput& in, int dir, double scale, double shift,
                     double F[5]) {
    const SignalSpeeds sL = characteristicSpeeds(in.fL, dir);
    const SignalSpeeds sR = characteristicSpeeds(in.fR, dir);

    const double aL = std::min(0.0, scale * std::min(sL.lambdaMinus, sR.lambdaMinus) - shift);
    const double aR = std::max(0.0, scale * std::max(sL.lambdaPlus,  sR.lambdaPlus) - shift);

    double FL[5], FR[5];
    physicalFlux(in.fL, in.uL, dir, FL);
    physicalFlux(in.fR, in.uR, dir, FR);
    const double UL[5] = {in.uL.D, in.uL.S[0], in.uL.S[1], in.uL.S[2], in.uL.tau};
    const double UR[5] = {in.uR.D, in.uR.S[0], in.uR.S[1], in.uR.S[2], in.uR.tau};
    if (scale != 1.0 || shift != 0.0) {
        for (int k = 0; k < 5; ++k) {
            FL[k] = scale * FL[k] - shift * UL[k];
            FR[k] = scale * FR[k] - shift * UR[k];
        }
    }

    // Supersonic cases: pure upwind flux. Needed for
    // F(U,U) == F_phys(U) EXACTLY, and not merely to round-off.
    if (aL >= 0.0) { for (int k = 0; k < 5; ++k) F[k] = FL[k]; return; }
    if (aR <= 0.0) { for (int k = 0; k < 5; ++k) F[k] = FR[k]; return; }

    const double inv = 1.0 / (aR - aL);
    for (int k = 0; k < 5; ++k)
        F[k] = (aR * FL[k] - aL * FR[k] + aR * aL * (UR[k] - UL[k])) * inv;
}

}  // namespace grmhd
