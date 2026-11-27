#include "RadialGRHD.hpp"
#include "LiveDiagnostics.hpp"
#include "Flux.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double gamma = 4.0 / 3.0;
constexpr double sonicRadius = 8.0;
constexpr double innerRadius = 1.6;
constexpr double outerRadius = 20.0;
constexpr int endTime = 500;

template <typename Function>
double bisect(double low, double high, Function f) {
    double fLow = f(low);
    const double fHigh = f(high);
    if (!std::isfinite(fLow) || !std::isfinite(fHigh))
        throw std::runtime_error("Nonfinite Michel bracket");
    if (fLow == 0.0) return low;
    if (fHigh == 0.0) return high;
    if ((fLow < 0.0) == (fHigh < 0.0))
        throw std::runtime_error("No Michel root in the selected branch");
    for (int i = 0; i < 80; ++i) {
        const double mid = low + 0.5 * (high - low);
        const double value = f(mid);
        if (value == 0.0 || mid == low || mid == high) return mid;
        if ((value < 0.0) == (fLow < 0.0)) {
            low = mid;
            fLow = value;
        } else {
            high = mid;
        }
    }
    return low + 0.5 * (high - low);
}

// Stationary first integrals in areal radius, with M=1 and rho_s=1.
// No calls to the production metric, EOS, flux, source or inversion.
struct Michel {
    struct Sample {
        grmhd::PrimitiveState primitive;
        double ur;
        double ut;
    };

    const double sonicUr2 = 1.0 / (2.0 * sonicRadius);
    const double sonicSoundSpeed2 = 1.0 / (2.0 * sonicRadius - 3.0);
    const double sonicEnthalpy = (gamma - 1.0) / (gamma - 1.0 - sonicSoundSpeed2);
    const double polytropicK = (sonicEnthalpy - 1.0) * (gamma - 1.0) / gamma;
    const double massFlux = sonicRadius * sonicRadius * std::sqrt(sonicUr2);
    const double bernoulli2 = sonicEnthalpy * sonicEnthalpy * (1.0 - 3.0 * sonicUr2);

    Sample at(double r) const {
        const double b = 2.0 / r;
        const double f = 1.0 - b;
        const double fluxAtR = massFlux / (r * r);
        auto enthalpy = [&](double rho) {
            return 1.0 + (sonicEnthalpy - 1.0) * std::pow(rho, gamma - 1.0);
        };
        auto residual = [&](double rho) {
            const double q = fluxAtR / rho;
            const double h = enthalpy(rho);
            return h * h * (f + q * q) - bernoulli2;
        };
        double rho = 1.0;
        if (r != sonicRadius) {
            if (f > 0.0) {
                // Split at the minimum of h^2(f+q^2). The lower density
                // root is supersonic, the upper density root is subsonic.
                const double minimum = bisect(1e-6, 1e3, [&](double density) {
                    const double q = fluxAtR / density;
                    const double h = enthalpy(density);
                    const double cs2 = (gamma - 1.0) * (h - 1.0) / h;
                    return cs2 * (f + q * q) - q * q;
                });
                rho = r < sonicRadius ? bisect(1e-6, minimum, residual)
                                     : bisect(minimum, 1e3, residual);
            } else {
                // Inside the horizon there is one admissible root, before
                // f+q^2 reaches zero. The residual is monotone there.
                const double upper = f < 0.0 ? std::min(1e3, fluxAtR / std::sqrt(-f)) : 1e3;
                rho = bisect(1e-6, upper, residual);
            }
        }
        const double q = fluxAtR / rho;
        // Ingoing KS u^t, rationalized to stay regular at r=2.
        const double ut = (1.0 + (1.0 + b) * q * q) / (std::sqrt(f + q * q) + b * q);
        grmhd::PrimitiveState p;
        p.rho = rho;
        p.u = polytropicK * std::pow(rho, gamma) / (gamma - 1.0);
        p.utilde[0] = -q + b / (1.0 + b) * ut;
        return {p, -q, ut};
    }
};

double referenceTransit(const Michel& exact) {
    constexpr int samples = 1024;
    const double dr = (outerRadius - innerRadius) / samples;
    double transit = 0.0;
    for (int i = 0; i < samples; ++i) {
        const auto p = exact.at(innerRadius + (i + 0.5) * dr);
        transit += p.ut / (-p.ur) * dr;
    }
    return transit;
}

bool checkReference(const Michel& exact) {
    double maxBernoulli = 0.0;
    double maxNorm = 0.0;
    double maxFlux = 0.0;
    for (double r : {innerRadius, 2.0, 7.999, sonicRadius, 8.001, outerRadius}) {
        const auto s = exact.at(r);
        const double b = 2.0 / r;
        const double energy = (1.0 - b) * s.ut - b * s.ur;
        const double h = 1.0 + gamma * s.primitive.u / s.primitive.rho;
        const double norm = (b - 1.0) * s.ut * s.ut + 2.0 * b * s.ut * s.ur
                            + (1.0 + b) * s.ur * s.ur;
        maxBernoulli = std::max(maxBernoulli, std::abs(h * energy / std::sqrt(exact.bernoulli2) - 1.0));
        maxNorm = std::max(maxNorm, std::abs(norm + 1.0));
        maxFlux = std::max(maxFlux, std::abs(-r * r * s.primitive.rho * s.ur / exact.massFlux - 1.0));
    }
    auto sonicIndicator = [&](double r) {
        const auto s = exact.at(r);
        const double h = 1.0 + gamma * s.primitive.u / s.primitive.rho;
        const double q2 = s.ur * s.ur;
        return q2 / (1.0 - 2.0 / r + q2) - (gamma - 1.0) * (h - 1.0) / h;
    };
    const double transit = referenceTransit(exact);
    std::cout << "Michel: Mdot=" << 4.0 * pi * exact.massFlux << " transit=" << transit
              << " Bernoulli_err=" << maxBernoulli << " norm_err=" << maxNorm
              << " Mdot_err=" << maxFlux << '\n';
    return maxBernoulli < 1e-12 && maxNorm < 1e-12 && maxFlux < 1e-12 &&
           sonicIndicator(7.999) > 0.0 && sonicIndicator(8.001) < 0.0 &&
           std::abs(sonicIndicator(sonicRadius)) < 1e-12 && transit < endTime;
}

struct Errors {
    double density = 0.0, pressure = 0.0, radialVelocity = 0.0;
    double rateError = 0.0, rateSpread = 0.0;
    double minRho = std::numeric_limits<double>::infinity();
    double minU = std::numeric_limits<double>::infinity();
    int measured = 0;
};

Errors measure(const grmhd::RadialGRHD& solver, const Michel& exact,
               const std::vector<Michel::Sample>& reference) {
    Errors err;
    double minRate = std::numeric_limits<double>::infinity();
    double maxRate = -minRate;
    for (int i = 0; i < static_cast<int>(reference.size()); ++i) {
        const auto& numerical = solver.primitives()[i];
        const auto& analytic = reference[i];
        const double r = solver.radius(i);
        const double b = 2.0 / r;
        const double uTilde = numerical.utilde[0];
        const double W = std::sqrt(1.0 + (1.0 + b) * uTilde * uTilde);
        const double ur = uTilde - b * W / std::sqrt(1.0 + b);
        const double rate = -r * r * numerical.rho * ur / exact.massFlux;
        err.minRho = std::min(err.minRho, numerical.rho);
        err.minU = std::min(err.minU, numerical.u);

        ++err.measured;
        err.density += std::abs(numerical.rho / analytic.primitive.rho - 1.0);
        // p=(gamma-1)*u, so the two relative errors coincide.
        err.pressure += std::abs(numerical.u / analytic.primitive.u - 1.0);
        err.radialVelocity += std::abs(ur / analytic.ur - 1.0);
        minRate = std::min(minRate, rate);
        maxRate = std::max(maxRate, rate);
        err.rateError = std::max(err.rateError, std::abs(rate - 1.0));
    }
    err.density /= err.measured;
    err.pressure /= err.measured;
    err.radialVelocity /= err.measured;
    err.rateSpread = maxRate - minRate;
    return err;
}

struct Result {
    Errors final, peak;
    double massBalance = 0.0;
    bool clean = false;
};

Result run(const Michel& exact, int n, bool omitSource) {
    grmhd::resetCharacteristicClampCounters();
    const auto profile = [&](double r) { return exact.at(r).primitive; };
    grmhd::RadialGRHD solver({n, innerRadius, outerRadius, 1.0, gamma}, profile, profile);
    if (omitSource) solver.omitRadialStressSourceForTest();
    const double initialMass = solver.massPerSteradian();
    std::vector<Michel::Sample> reference;
    for (int i = 0; i < n; ++i) reference.push_back(exact.at(solver.radius(i)));

    Result result;
    bool complete = true;
    for (int t = 0; t <= endTime; t += 25) {
        if (!solver.advanceTo(t)) {
            complete = false;
            break;
        }
        const auto err = measure(solver, exact, reference);
        if (grmhd_test::liveDiagnostics()) {
            std::cout<<"@step grid="<<n<<" x="<<t<<" end="<<endTime<<" axis=M"
                     <<" rho_L1="<<err.density<<" p_L1="<<err.pressure<<" ur_L1="<<err.radialVelocity
                     <<" Mdot_Linf="<<err.rateError<<" Mdot_spread="<<err.rateSpread
                     <<" min_rho="<<err.minRho<<" min_u="<<err.minU<<" steps="<<solver.diagnostics().steps<<'\n';
        }
        result.final = err;
        result.peak.density = std::max(result.peak.density, err.density);
        result.peak.pressure = std::max(result.peak.pressure, err.pressure);
        result.peak.radialVelocity = std::max(result.peak.radialVelocity, err.radialVelocity);
        result.peak.rateError = std::max(result.peak.rateError, err.rateError);
        result.peak.rateSpread = std::max(result.peak.rateSpread, err.rateSpread);
        result.peak.minRho = std::min(result.peak.minRho, err.minRho);
        result.peak.minU = std::min(result.peak.minU, err.minU);
    }
    const auto& d = solver.diagnostics();
    const auto clamps = grmhd::characteristicClampCounters().total();
    result.massBalance = std::abs(solver.massPerSteradian() - initialMass -
                                  d.integratedMassChange) / initialMass;
    result.clean = complete && solver.time() == endTime && result.massBalance < 1e-11 &&
                   d.recoveryFailures == 0 && d.coldRecoveries == 0 &&
                   d.reconstructionFallbacks == 0 && clamps == 0 &&
                   result.peak.minRho > 0.0 && result.peak.minU > 0.0;
    std::cout << (omitSource ? "omitted" : "full") << " N=" << n
              << " t=" << solver.time() << " steps=" << d.steps
              << " cells_measured=" << result.final.measured << '\n';
    auto print = [](const char* label, const Errors& e) {
        std::cout << "  " << label << " L1(rho,p,ur)=" << e.density << ',' << e.pressure << ','
                  << e.radialVelocity << " Mdot_Linf=" << e.rateError
                  << " Mdot_spread=" << e.rateSpread << '\n';
    };
    print("final", result.final);
    print("peak ", result.peak);
    std::cout << "  mass_budget=" << result.massBalance
              << " min(rho,u)=" << result.peak.minRho << ',' << result.peak.minU
              << " floors(rho,u)=0,0 (absent)"
              << " recovery_failures=" << d.recoveryFailures << " cold=" << d.coldRecoveries
              << " reconstruction_fallbacks=" << d.reconstructionFallbacks
              << " characteristic_clamps=" << clamps << '\n';
    if (d.recoveryFailures != 0)
        std::cout << "  recovery failed: stage=" << d.failedStage << " cell=" << d.failedCell
                  << " reason=" << grmhd::toString(d.lastRecoveryFailure) << '\n';
    return result;
}

constexpr double rateTolerance = 1e-2;

bool stationary(const Errors& e) {
    return e.density < 1e-3 && e.pressure < 1e-3 && e.radialVelocity < 1e-3 &&
           e.rateError < rateTolerance && e.rateSpread < rateTolerance;
}

bool converges(const Errors& coarse, const Errors& fine) {
    auto order = [](double a, double b) { return std::log2(a / b); };
    const double rho = order(coarse.density, fine.density);
    const double p = order(coarse.pressure, fine.pressure);
    const double ur = order(coarse.radialVelocity, fine.radialVelocity);
    const double rate = order(coarse.rateError, fine.rateError);
    const double spread = order(coarse.rateSpread, fine.rateSpread);
    std::cout << "observed orders (rho,p,ur,Mdot_Linf,Mdot_spread)="
              << rho << ',' << p << ',' << ur << ',' << rate << ',' << spread << '\n';
    return rho > 1.5 && p > 1.5 && ur > 1.5 && rate > 1.5 && spread > 1.5;
}

}  // namespace

int main(int argc, char** argv) {
    const bool control = argc == 2 && std::string_view(argv[1]) == "--counter-control";
    if (argc != 1 && !control) {
        std::cerr << "Usage: grmhd_s4_bondi [--counter-control]\n";
        return 2;
    }
    try {
        std::cout << std::scientific << std::setprecision(8);
        const Michel exact;
        if (!checkReference(exact)) {
            std::cerr << "Michel reference failed its invariant or sonic checks\n";
            return 1;
        }
        if (control) {
            const auto wrong = run(exact, 256, true);
            const bool detected = wrong.clean && !stationary(wrong.final) &&
                                  wrong.final.rateError > rateTolerance &&
                                  wrong.peak.rateSpread > rateTolerance;
            std::cout << "Momentum source omission " << (detected ? "detected" : "not detected") << '\n';
            return detected ? 0 : 1;
        }
        const auto coarse = run(exact, 128, false);
        const auto medium = run(exact, 256, false);
        const auto fine = run(exact, 512, false);
        const bool coarseToMedium = converges(coarse.final, medium.final);
        const bool mediumToFine = converges(medium.final, fine.final);
        const bool ok = coarse.clean && medium.clean && fine.clean &&
                        stationary(coarse.peak) && stationary(medium.peak) && stationary(fine.peak) &&
                        coarseToMedium && mediumToFine;
        std::cout << "Bondi-Michel " << (ok ? "PASS" : "FAIL") << '\n';
        return ok ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
