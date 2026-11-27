#pragma once

#include "Fluid.hpp"
#include "KerrSchild.hpp"

#include <array>
#include <functional>
#include <vector>

namespace grmhd {

struct RadialGRHDConfig {
    int cells = 0;
    double innerRadius = 0.0;
    double outerRadius = 0.0;
    double mass = 1.0;
    double gamma = 4.0 / 3.0;
    double cfl = 0.4;
};

struct RadialGRHDDiagnostics {
    // Step count and mass balance refer to committed steps. Recovery and
    // reconstruction counters include attempted stages, even on failure.
    int steps = 0;
    long long recoveryFailures = 0;
    long long coldRecoveries = 0;
    long long reconstructionFallbacks = 0;
    double integratedMassChange = 0.0;  // net influx per unit solid angle
    RecoveryFailure lastRecoveryFailure = RecoveryFailure::None;
    int failedCell = -1;
    int failedStage = 0;
};

// Spherical symmetry on fixed Schwarzschild in ingoing Kerr-Schild coordinates.
// The inner face lies inside the horizon. The outer reservoir is prescribed
// through ghost primitives. There are no physical floors or recovery repairs.
class RadialGRHD {
public:
    using Profile = std::function<PrimitiveState(double)>;

    RadialGRHD(const RadialGRHDConfig& config, const Profile& initial,
               const Profile& outerReservoir);

    [[nodiscard]] bool advanceTo(double endTime);
    double radius(int cell) const;
    double time() const { return time_; }
    double massPerSteradian() const;
    const std::vector<PrimitiveState>& primitives() const { return primitives_; }
    const RadialGRHDDiagnostics& diagnostics() const { return diagnostics_; }

    // Validation seam. Leave the Valencia energy source intact and suppress
    // only the T^rr * partial_r(g_rr) contribution to radial momentum.
    void omitRadialStressSourceForTest() { omitRadialStress_ = true; }

private:
    using State = std::array<double, 3>;
    struct Geometry {
        Metric4 metric;
        double radialScale = 0.0;
        double lapse = 0.0;
        double shift = 0.0;
        double weight = 0.0;
        double lapseDerivative = 0.0;
        double shiftDerivative = 0.0;
        double radialDerivative[4][4] = {};
    };

    Geometry geometryAt(const KerrSchild& metric, double r, bool withDerivatives) const;
    State source(const PrimitiveState& p, const Geometry& g) const;
    double rhs(const std::vector<PrimitiveState>& p, std::vector<State>& result);
    bool recover(const std::vector<State>& states, std::vector<PrimitiveState>& p, int stage);
    bool step(double dt);

    RadialGRHDConfig config_;
    IdealGasEOS eos_;
    double dr_ = 0.0;
    double maxDt_ = 0.0;
    double time_ = 0.0;
    bool omitRadialStress_ = false;
    RadialGRHDDiagnostics diagnostics_;
    std::vector<Geometry> centers_, faces_;
    std::array<PrimitiveState, 2> outerGhosts_;
    std::vector<PrimitiveState> primitives_;
    std::vector<State> conserved_;
};

}  // namespace grmhd
