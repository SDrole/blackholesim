#include "RadialGRHD.hpp"

#include "Reconstruction.hpp"
#include "Riemann.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace grmhd {
namespace {

constexpr double equator = 1.57079632679489661923;
enum Component { mass, momentum, energy };

PrimitiveState orthonormal(PrimitiveState p, double radialScale) {
    p.utilde[0] *= radialScale;
    return p;
}

PrimitiveState sphericalSample(const RadialGRHD::Profile& profile, double radius) {
    const auto p = profile(radius);
    if (!(p.rho > 0.0) || !std::isfinite(p.rho) || !(p.u >= 0.0) ||
        !std::isfinite(p.u) || !std::isfinite(p.utilde[0]) ||
        p.utilde[1] != 0.0 || p.utilde[2] != 0.0) {
        throw std::invalid_argument("Invalid spherical primitive sample");
    }
    return p;
}

}  // namespace

RadialGRHD::RadialGRHD(const RadialGRHDConfig& config, const Profile& initial,
                       const Profile& outerReservoir)
    : config_(config), eos_(config.gamma) {
    const KerrSchild metric(config.mass, 0.0);
    if (!metric.parametersValid() || config.cells < 2 ||
        !(config.innerRadius > 0.0 && config.innerRadius < metric.horizonOuter()) ||
        !(config.outerRadius > metric.horizonOuter()) || !std::isfinite(config.outerRadius) ||
        !(config.gamma > 1.0 && config.gamma <= 2.0) || !(config.cfl > 0.0 && config.cfl <= 1.0)) {
        throw std::invalid_argument("Invalid radial GRHD configuration");
    }

    dr_ = (config.outerRadius - config.innerRadius) / config.cells;
    double lightSpeed = 0.0;
    for (int i = 0; i <= config.cells; ++i) {
        const auto g = geometryAt(metric, config.innerRadius + i * dr_, false);
        lightSpeed = std::max(lightSpeed, g.lapse / g.radialScale + std::abs(g.shift));
        faces_.push_back(g);
    }
    maxDt_ = config.cfl * dr_ / lightSpeed;

    for (int i = 0; i < config.cells; ++i) {
        const auto g = geometryAt(metric, radius(i), true);
        const auto p = sphericalSample(initial, radius(i));
        const auto u = primitiveToConserved(orthonormal(p, g.radialScale), eos_);
        centers_.push_back(g);
        primitives_.push_back(p);
        conserved_.push_back({g.weight * u.D, g.weight * g.radialScale * u.S[0],
                              g.weight * u.tau});
    }
    for (int j = 0; j < 2; ++j)
        outerGhosts_[j] = sphericalSample(outerReservoir, radius(config.cells + j));
}

RadialGRHD::Geometry RadialGRHD::geometryAt(const KerrSchild& metric, double r,
                                           bool withDerivatives) const {
    Geometry g;
    if (!metric.metricAt(r, equator, g.metric))
        throw std::runtime_error("Unable to construct radial Kerr-Schild metric");
    const double grr = g.metric.g[1][1];
    g.radialScale = std::sqrt(grr);
    g.lapse = 1.0 / std::sqrt(-g.metric.ginv[0][0]);
    g.shift = g.metric.g[0][1] / grr;
    // At the equator sqrt(-g) is its value per unit solid angle.
    g.weight = g.metric.sqrtNegG / g.lapse;
    if (!(g.weight > 0.0) || !std::isfinite(g.weight))
        throw std::runtime_error("Invalid radial Kerr-Schild volume");
    if (withDerivatives) {
        double derivatives[4][4][4];
        metric.metricDerivatives(r, equator, derivatives);
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                if (!std::isfinite(derivatives[1][a][b]))
                    throw std::runtime_error("Invalid radial metric derivative");
                g.radialDerivative[a][b] = derivatives[1][a][b];
            }
        }
        // Schwarzschild KS: alpha = 1/sqrt(g_rr), beta^r = g_tr/g_rr.
        g.lapseDerivative = -0.5 * g.lapse * derivatives[1][1][1] / grr;
        g.shiftDerivative = (derivatives[1][0][1] - g.shift * derivatives[1][1][1]) / grr;
    }
    return g;
}

double RadialGRHD::radius(int cell) const {
    return config_.innerRadius + (cell + 0.5) * dr_;
}

double RadialGRHD::massPerSteradian() const {
    double total = 0.0;
    for (const auto& u : conserved_) total += u[mass];
    return total * dr_;
}

RadialGRHD::State RadialGRHD::source(const PrimitiveState& p, const Geometry& g) const {
    const auto f = makeFluidVars(orthonormal(p, g.radialScale), eos_);
    const double ut = f.W / g.lapse;
    const double ur = p.utilde[0] - g.shift * ut;
    const double rhoh = p.rho * f.h;
    const double transport = ur / ut;
    const auto& inv = g.metric.ginv;
    const auto& dg = g.radialDerivative;

    // sqrt(-g) T^{ab} partial_r(g_ab)/2. Angular pressure remains in
    // spherical symmetry, even though u^theta = u^phi = 0.
    const double radialStress = (rhoh * ur * ur + f.p * inv[1][1]) * dg[1][1];
    const double otherStress = (rhoh * ut * ut + f.p * inv[0][0]) * dg[0][0]
                             + 2.0 * (rhoh * ut * ur + f.p * inv[0][1]) * dg[0][1]
                             + f.p * (inv[2][2] * dg[2][2] + inv[3][3] * dg[3][3]);
    const double factor = 0.5 * g.metric.sqrtNegG;
    const double fullMomentum = factor * (otherStress + radialStress);

    // The stationary Killing energy is alpha*(tau+D) - beta^r*S_r.
    // Its source vanishes. Applying the product rule to its flux gives
    // the Eulerian energy source below (the mass source is zero).
    const double E = rhoh * f.W * f.W - f.p;
    const double Sr = rhoh * f.W * p.utilde[0] * g.metric.g[1][1];
    const double energyFlux = g.weight * ((E + f.p) * transport + g.shift * f.p);
    const double momentumFlux = g.weight * (Sr * transport + g.lapse * f.p);
    const double energySource = (g.shift * fullMomentum - g.lapseDerivative * energyFlux
                                + g.shiftDerivative * momentumFlux) / g.lapse;
    return {0.0, omitRadialStress_ ? factor * otherStress : fullMomentum, energySource};
}

double RadialGRHD::rhs(const std::vector<PrimitiveState>& p, std::vector<State>& result) {
    const int n = config_.cells;
    auto sample = [&](int i) -> const PrimitiveState& {
        if (i < 0) return p.front();
        if (i >= n) return outerGhosts_[i - n];
        return p[i];
    };
    auto reconstruct = [&](int i, double side) {
        // Both sound characteristics leave the domain at the inner face.
        // Use a one-sided slope in its upwind (first physical) cell.
        if (i < 0) return p.front();
        const auto& left = sample(i - 1);
        const auto& center = sample(i);
        const auto& right = sample(i + 1);
        auto edge = [i, side](double l, double c, double r) {
            const double slope = i == 0 ? r - c : mcLimiter(c - l, r - c);
            return c + side * 0.5 * slope;
        };
        PrimitiveState reconstructed = center;
        reconstructed.rho = edge(left.rho, center.rho, right.rho);
        reconstructed.u = edge(left.u, center.u, right.u);
        reconstructed.utilde[0] = edge(left.utilde[0], center.utilde[0], right.utilde[0]);
        if (!(reconstructed.rho > 0.0 && reconstructed.u >= 0.0)) {
            ++diagnostics_.reconstructionFallbacks;
            return center;
        }
        return reconstructed;
    };

    std::vector<State> flux(n + 1);
    for (int i = 0; i <= n; ++i) {
        const auto& g = faces_[i];
        const auto left = orthonormal(reconstruct(i - 1, 1.0), g.radialScale);
        const auto right = orthonormal(reconstruct(i, -1.0), g.radialScale);
        const RiemannInput input{makeFluidVars(left, eos_), makeFluidVars(right, eos_),
                                 primitiveToConserved(left, eos_), primitiveToConserved(right, eos_)};
        double f[5];
        hlleFluxInFrame(input, 0, g.lapse / g.radialScale, g.shift, f);
        flux[i] = {g.weight * f[0], g.weight * g.radialScale * f[1], g.weight * f[4]};
    }
    for (int i = 0; i < n; ++i) {
        result[i] = source(p[i], centers_[i]);
        for (int k = 0; k < 3; ++k)
            result[i][k] -= (flux[i + 1][k] - flux[i][k]) / dr_;
    }
    return flux.front()[mass] - flux.back()[mass];
}

bool RadialGRHD::recover(const std::vector<State>& states, std::vector<PrimitiveState>& p,
                         int stage) {
    for (int i = 0; i < config_.cells; ++i) {
        const auto& g = centers_[i];
        const auto& state = states[i];
        ConservedState local;
        local.D = state[mass] / g.weight;
        local.S[0] = state[momentum] / (g.weight * g.radialScale);
        local.tau = state[energy] / g.weight;
        RecoveryStatus status;
        if (!conservedToPrimitive(local, eos_, p[i], status)) {
            ++diagnostics_.recoveryFailures;
            diagnostics_.lastRecoveryFailure = status.failure;
            diagnostics_.failedCell = i;
            diagnostics_.failedStage = stage;
            return false;
        }
        if (status.coldAtMachinePrecision) ++diagnostics_.coldRecoveries;
        p[i].utilde[0] /= g.radialScale;
    }
    return true;
}

bool RadialGRHD::step(double dt) {
    const int n = config_.cells;
    std::vector<State> stage(n), derivative(n);
    std::vector<PrimitiveState> candidate(n);
    const double massRate0 = rhs(primitives_, derivative);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k)
            stage[i][k] = conserved_[i][k] + dt * derivative[i][k];
    if (!recover(stage, candidate, 1)) return false;

    const double massRate1 = rhs(candidate, derivative);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k)
            stage[i][k] = 0.5 * (conserved_[i][k] + stage[i][k] + dt * derivative[i][k]);
    if (!recover(stage, candidate, 2)) return false;

    conserved_.swap(stage);
    primitives_.swap(candidate);
    time_ += dt;
    ++diagnostics_.steps;
    diagnostics_.integratedMassChange += 0.5 * dt * (massRate0 + massRate1);
    return true;
}

bool RadialGRHD::advanceTo(double endTime) {
    if (!std::isfinite(endTime) || endTime < time_)
        throw std::invalid_argument("Invalid radial GRHD end time");
    while (time_ < endTime) {
        const double dt = std::min(maxDt_, endTime - time_);
        if (time_ + dt == time_ || !step(dt)) return false;
    }
    return true;
}

}  // namespace grmhd
