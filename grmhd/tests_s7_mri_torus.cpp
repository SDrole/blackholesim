// S7 criterion A: linear MRI growth rate of an identified mode on the Kerr torus.
//
// The existing poloidal-loop setup fixes the field, hence the MRI wavelength,
// hence the mesh cost. Here the field and the mode are CHOSEN instead:
//
//   * a vertical field confined to a radial band of the Fishbone-Moncrief
//     torus, built from an azimuthal vector potential so that the discrete
//     curl is divergence free to round-off, and normalised so that
//     K = k v_A is a prescribed multiple of the local orbital frequency;
//   * the exact local channel-mode eigenvector, seeded with its magnetic part
//     also taken from a vector potential;
//   * a least-squares fit of ln|amplitude| of the projection of the radial
//     velocity perturbation on cos(k z), performed INDEPENDENTLY IN EACH
//     RADIAL RING. Rings are the natural unit: Omega varies by more than ten
//     percent across two mass units of radius, so a radially wide band mixes
//     different growth rates and its late-time slope drifts towards the
//     fastest ring instead of measuring any of them.
//
// The perturbation is extracted by a PAIRED RUN. Adding a vertical field to
// the Fishbone-Moncrief equilibrium leaves a radial magnetic pressure
// gradient of order 1/beta, and the torus answers with a readjustment whose
// velocity is of order c_s/beta, around 8e-4 here. That is far above any
// usable seed amplitude and it is not an exponential, so subtracting the
// initial state is not enough: a measurement built that way fits noise. Two
// identical runs are evolved instead, one seeded and one not, and every
// diagnostic uses their cell-by-cell difference at the same time. The
// readjustment cancels, and the run with the seed divided by ten verifies
// that what is left is linear in the seed.
//
// The analytic reference is the local dispersion relation
//     s^4 + s^2 (kappa^2 + 2 K^2) + K^2 (K^2 - 2 q Omega^2) = 0
// evaluated with the rotation law of the torus itself: Omega(r) from the
// constant-l Fishbone-Moncrief solution, q = -dlnOmega/dlnr, and
// kappa^2 = (4 - 2q) Omega^2. The eigenvector is derived from the same
// relation and is checked against the already validated local column
// (q = 3/2, K/Omega = sqrt(15)/4, s = 3/4 Omega) at start-up.
//
// Approximations, all documented in docs/S5_S7_VALIDATION.md: WKB locality
// (error of order 1/kH), non-relativistic local dynamics (order v_phi^2),
// vertical stratification inside a ring, and a radial inner boundary that
// lies outside the horizon in the default domain.

#include "FiniteVolumeMHD.hpp"
#include "LiveDiagnostics.hpp"
#include "TorusReference.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <limits>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace grmhd;
using namespace grmhd_test;

namespace {

const KerrSchild kerr(1, spin);

// --- geometry of the meridional wedge ---------------------------------------
double sigmaOf(double r, double th) {
    const double c = std::cos(th);
    return r * r + spin * spin * c * c;
}
// sqrt(gamma) = Sigma sin(theta) sqrt(1 + 2r/Sigma) in ingoing Kerr-Schild.
double sqrtGamma(double r, double th) {
    const double s = sigmaOf(r, th);
    return s * std::sin(th) * std::sqrt(1 + 2 * r / s);
}
// Proper distance from the equator along a meridian, positive northwards.
double properHeight(double r, double th) {
    const int n = 32;
    const double h = (pi / 2 - th) / n;
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        const double a = th + i * h, m = a + 0.5 * h, b = a + h;
        sum += h / 6 * (std::sqrt(sigmaOf(r, a)) + 4 * std::sqrt(sigmaOf(r, m)) +
                        std::sqrt(sigmaOf(r, b)));
    }
    return sum;
}
// Radial leg A of the orthonormal coframe, read through the public frame API
// so that no metric convention is duplicated here.
double radialLeg(double r, double th) {
    MagneticPrimitive unit;
    unit.B = {1, 0, 0};
    return KerrMHDPoint(kerr, r, th, false).local(unit).B[0];
}
double smoothstep(double x, double lo, double hi) {
    if (!(hi > lo)) throw std::invalid_argument("Invalid taper window");
    if (x <= lo) return 0;
    if (x >= hi) return 1;
    const double t = (x - lo) / (hi - lo);
    return t * t * (3 - 2 * t);
}
// Comoving field squared and its orthonormal components, from an orthonormal
// primitive. Same algebra as KerrMHDPoint::source.
double comovingField(const MagneticPrimitive& local, double b[3]) {
    double bu = 0, b2 = 0;
    for (int i = 0; i < 3; ++i) {
        bu += local.B[i] * local.fluid.utilde[i];
        b2 += local.B[i] * local.B[i];
    }
    const double w = lorentzFactor(local.fluid);
    for (int i = 0; i < 3; ++i) b[i] = (local.B[i] + bu * local.fluid.utilde[i]) / w;
    return (b2 + bu * bu) / (w * w);
}

// --- local linear theory -----------------------------------------------------
struct Mode {
    double omega = 0, q = 0, kappa2 = 0, va = 0, K = 0, s = 0, ratioU = 0;
};
// Largest real root in s of the axisymmetric vertical-field MRI relation.
// Returns zero for a stable wavenumber.
double growthRate(double kappa2, double K, double q, double omega) {
    const double b = kappa2 + 2 * K * K;
    const double c = K * K * (K * K - 2 * q * omega * omega);
    const double disc = b * b - 4 * c;
    if (!(disc >= 0)) return 0;
    const double x = 0.5 * (std::sqrt(disc) - b);
    return x > 0 ? std::sqrt(x) : 0;
}
double quarticResidual(double s, double kappa2, double K, double q, double omega) {
    return std::pow(s, 4) + s * s * (kappa2 + 2 * K * K) +
           K * K * (K * K - 2 * q * omega * omega);
}
// Eigenvector ratio delta_v_phi / delta_v_r of the growing channel mode.
double azimuthalRatio(const Mode& m) {
    if (!(m.s > 0)) return 0;
    return m.omega * m.s * (m.q * m.K * m.K / (m.s * m.s) - (2 - m.q)) /
           (m.s * m.s + m.K * m.K);
}
// The dispersion solver and the eigenvector must reproduce the local column
// that grmhd_s7_mri_column validates independently against Hawley & Balbus.
void checkLinearTheory() {
    Mode c;
    c.omega = 1;
    c.q = 1.5;
    c.kappa2 = 1;
    c.K = std::sqrt(15.) / 4;
    c.s = growthRate(c.kappa2, c.K, c.q, c.omega);
    c.ratioU = azimuthalRatio(c);
    const double residual = std::abs(quarticResidual(c.s, c.kappa2, c.K, c.q, c.omega));
    std::cout << "linear_theory column_s=" << c.s << " column_ratio=" << c.ratioU
              << " quartic_residual=" << residual << "\n";
    if (!(std::abs(c.s - 0.75) < 1e-12 && std::abs(c.ratioU - 1) < 1e-12 &&
          residual < 1e-14))
        throw std::runtime_error("Local MRI dispersion relation or eigenvector wrong");
}

// --- initial data ------------------------------------------------------------
struct ModeTorus {
    Torus torus;
    AxisGrid g;
    double dr, dth;
    double target, wavelength, k, seed;
    double bandLo, bandHi;              // full-strength radial extent of the field
    double tableLo = 4, tableHi = 34, tableStep = 2e-3;
    std::vector<double> potentialTable;
    // The potential at every corner of the solver's own lattice, evaluated once
    // each. Sharing it is what makes the initial field divergence free to
    // round-off rather than to a coordinate inconsistency.
    //
    // The corner divergence stencil is the exact algebraic adjoint of the curl
    // taken in at(): expanded over the four cells around a corner it leaves the
    // mixed difference of this potential with coefficients +1 and -1 on each of
    // the same four values, so it cancels identically in exact arithmetic. It
    // only cancels in floating point if each of those four values is the SAME
    // double in all the cells that reach it. Reconstructing a cell's corners
    // from its own centre does not give that: a corner interior in theta is
    // reached as the upper corner of one cell and the lower corner of the next,
    // by two different expressions, and on the grid of D10 178 of the 319 theta
    // corners came out as two distinct doubles. A face field is a difference of
    // two corner potentials divided by dth, so a coordinate inconsistency
    // delta_theta enters it with relative weight delta_theta/dth: at eps*theta
    // over 4.4e-3 that is 1e-13, which is five hundred times the rounding floor
    // and grows as 1/dth under refinement. See the D12 section of
    // docs/S5_S7_VALIDATION.md.
    std::vector<double> cornerPotential;

    ModeTorus(int nr, int nt, double rIn, double rOut, double halfWedge,
              double kappaTarget, double lambda, double amplitude,
              double lo, double hi)
        : g{nr, nt, rIn, rOut, pi / 2 - halfWedge, pi / 2 + halfWedge, spin},
          // Taken from g, which the solver owns too, so that both compute every
          // corner coordinate by the same expression. 2*halfWedge/nt and
          // (g.tmax-g.tmin)/nt are NOT the same double: the difference of the
          // two wedge limits does not round to twice the half wedge, and on the
          // grid of D10 they differ by a relative 1.97e-16.
          dr((g.rmax - g.rmin) / nr), dth((g.tmax - g.tmin) / nt),
          target(kappaTarget), wavelength(lambda), k(2 * pi / lambda),
          seed(amplitude), bandLo(lo), bandHi(hi) {
        const int n = static_cast<int>((tableHi - tableLo) / tableStep) + 1;
        potentialTable.assign(n, 0.0);
        for (int i = 1; i < n; ++i)
            potentialTable[i] = potentialTable[i - 1] +
                0.5 * tableStep * (fieldSlope(tableLo + (i - 1) * tableStep) +
                                   fieldSlope(tableLo + i * tableStep));
        // Once the table the potential reads from exists, and not before.
        cornerPotential.resize(static_cast<size_t>(g.nr + 1) *
                               static_cast<size_t>(g.nt + 1));
        for (int q = 0; q <= g.nt; ++q)
            for (int p = 0; p <= g.nr; ++p)
                cornerPotential[cornerIndex(p, q)] =
                    potential(g.rmin + p * dr, g.tmin + q * dth);
    }

    size_t cornerIndex(int p, int q) const {
        return static_cast<size_t>(p) +
               static_cast<size_t>(q) * static_cast<size_t>(g.nr + 1);
    }

    double omegaAt(double r) const { return torus.angularVelocity(Circular(r, pi / 2)); }
    double shearAt(double r) const {
        const double e = 1e-4;
        return -(std::log(omegaAt(r * (1 + e))) - std::log(omegaAt(r * (1 - e)))) / (2 * e);
    }
    // Radial confinement of the field: unity on [bandLo, bandHi], vanishing
    // two mass units outside, so every measured ring sees an unwindowed field.
    double radialBand(double r) const {
        return smoothstep(r, bandLo - 2, bandLo) * (1 - smoothstep(r, bandHi, bandHi + 2));
    }
    // Eulerian vertical field at the equator giving v_A = target*Omega/k.
    double equatorialField(double r) const {
        const auto p = torus(r, pi / 2);
        const double inertia = p.rho + gammaGas * p.u;
        const double va = target * omegaAt(r) / k;
        if (!(va > 0) || !(va < 1)) return 0;
        const double b = va * std::sqrt(inertia / (1 - va * va));
        MagneticPrimitive bg;
        bg.fluid = p;
        const double w = lorentzFactor(KerrMHDPoint(kerr, r, pi / 2, false).local(bg).fluid);
        return w * b * radialBand(r);
    }
    // dF/dr such that the equatorial orthonormal theta component is exactly
    // -equatorialField(r).
    double fieldSlope(double r) const {
        return equatorialField(r) * r * std::sqrt(1 + 2 / r);
    }
    double fieldPotential(double r) const {
        if (r <= tableLo) return potentialTable.front();
        if (r >= tableHi) return potentialTable.back();
        const double x = (r - tableLo) / tableStep;
        const int i = static_cast<int>(x);
        const double f = x - i;
        // Cubic Hermite with the exact slopes: a kink in A_phi would show up
        // as noise in B.
        const double p0 = potentialTable[i], p1 = potentialTable[i + 1];
        const double m0 = fieldSlope(tableLo + i * tableStep) * tableStep;
        const double m1 = fieldSlope(tableLo + (i + 1) * tableStep) * tableStep;
        const double f2 = f * f, f3 = f2 * f;
        return (2 * f3 - 3 * f2 + 1) * p0 + (f3 - 2 * f2 + f) * m0 +
               (-2 * f3 + 3 * f2) * p1 + (f3 - f2) * m1;
    }
    Mode modeAt(double r) const {
        Mode m;
        m.omega = omegaAt(r);
        m.q = shearAt(r);
        m.kappa2 = (4 - 2 * m.q) * m.omega * m.omega;
        m.va = target * m.omega * radialBand(r) / k;
        m.K = k * m.va;
        m.s = growthRate(m.kappa2, m.K, m.q, m.omega);
        m.ratioU = azimuthalRatio(m);
        return m;
    }
    // Amplitude of the seeded radial field: delta_B_r = -that * sin(k z).
    double seedFieldAmplitude(double r) const {
        const Mode m = modeAt(r);
        if (!(m.s > 0)) return 0;
        return seed * k * equatorialField(r) / m.s;
    }
    // Latitude confinement, even about the equator so that the equatorial
    // field stays exactly vertical and the atmosphere stays field free.
    double latitudeTaper(double r, double th) const {
        return smoothstep(torus.density(r, th), 0.03, 0.12);
    }
    double potential(double r, double th) const {
        if (th < 1e-8 || pi - th < 1e-8) return 0;
        const double lat = latitudeTaper(r, th);
        if (lat <= 0) return 0;
        const double st = std::sin(th);
        double value = fieldPotential(r) * st * st;
        const double amp = seedFieldAmplitude(r);
        if (amp != 0) {
            const double c = sqrtGamma(r, th) /
                             (radialLeg(r, th) * std::sqrt(sigmaOf(r, th)));
            value -= c * amp * std::cos(k * properHeight(r, th)) / k;
        }
        return lat * value;
    }
    MagneticPrimitive at(double r, double th) const {
        const KerrMHDPoint frame(kerr, r, th, false);
        MagneticPrimitive p;
        p.fluid = torus(r, th);
        // Index of the cell whose centre this is, or -1 for any other point.
        // The solver builds a centre as (rmin + i*dx) + dx/2 with its own dx,
        // which dr and dth now reproduce exactly, so the test is equality and
        // not a tolerance: a point that is a cell centre matches bit for bit,
        // and a point that is not cannot match by accident.
        int ci = -1, cj = -1;
        if (!cornerPotential.empty()) {
            const long long p0 = std::llround((r - g.rmin) / dr - .5);
            const long long q0 = std::llround((th - g.tmin) / dth - .5);
            if (p0 >= 0 && p0 < g.nr && q0 >= 0 && q0 < g.nt &&
                r == (g.rmin + p0 * dr) + dr / 2 &&
                th == (g.tmin + q0 * dth) + dth / 2) {
                ci = static_cast<int>(p0);
                cj = static_cast<int>(q0);
            }
        }
        // Shared corner values at a cell centre; the original per-point
        // evaluation anywhere else, so the ring builder, the divergence scale
        // and the seed eigenvector check are unaffected.
        const double ll = ci >= 0 ? cornerPotential[cornerIndex(ci, cj)]
                                  : potential(r - .5 * dr, th - .5 * dth);
        const double lr = ci >= 0 ? cornerPotential[cornerIndex(ci + 1, cj)]
                                  : potential(r + .5 * dr, th - .5 * dth);
        const double ul = ci >= 0 ? cornerPotential[cornerIndex(ci, cj + 1)]
                                  : potential(r - .5 * dr, th + .5 * dth);
        const double ur = ci >= 0 ? cornerPotential[cornerIndex(ci + 1, cj + 1)]
                                  : potential(r + .5 * dr, th + .5 * dth);
        const double w = sqrtGamma(r, th);
        // The four face fields, each one single difference of two shared corner
        // values, which is exactly what the constrained transport stencil
        // differences back; then each opposite pair averaged to the centre.
        const double xLo = (ul - ll) / (dth * w), xHi = (ur - lr) / (dth * w);
        const double yLo = -(lr - ll) / (dr * w), yHi = -(ur - ul) / (dr * w);
        p.B = {.5 * (xLo + xHi), .5 * (yLo + yHi), 0};
        auto local = frame.local(p);
        const double env = radialBand(r) * latitudeTaper(r, th);
        if (env > 0) {
            const Mode m = modeAt(r);
            const double z = properHeight(r, th);
            const double c = std::cos(k * z), sn = std::sin(k * z);
            // The eigenvector is a perturbation of the orthonormal velocity v,
            // while the primitive is utilde = W v. Inverting
            //   dv_i = du_i/W - u_i (u.du)/W^3
            // exactly to first order gives du = W (dv + u (u.dv)); seeding
            // utilde directly would miss the second term and get dv_r wrong by
            // eleven per cent and dv_phi by sixteen at these radii.
            const double w = lorentzFactor(local.fluid);
            const double u[3] = {local.fluid.utilde[0], local.fluid.utilde[1],
                                 local.fluid.utilde[2]};
            const double dv[3] = {seed * env * c, 0, seed * m.ratioU * env * c};
            const double dot = u[0] * dv[0] + u[1] * dv[1] + u[2] * dv[2];
            for (int i = 0; i < 3; ++i)
                local.fluid.utilde[i] = u[i] + w * (dv[i] + u[i] * dot);
            if (m.s > 0) {
                const double bAmp = seed * k * equatorialField(r) / m.s;
                // e_phi of this coframe carries a radial leg H, so the seeded
                // radial field already contributes (H/A) dB_r to the
                // orthonormal azimuthal component. Remove it, so that what is
                // written is the eigenvector itself.
                MagneticPrimitive unit;
                unit.B = {1, 0, 0};
                const auto leg = frame.local(unit).B;
                local.B[2] -= bAmp * (m.ratioU - m.q * m.omega / m.s) * env * sn;
                local.B[2] += leg[2] / leg[0] * bAmp * env * sn;
            }
        }
        return frame.fromLocal(local);
    }
    double radius(int i) const { return g.rmin + (i + .5) * dr; }
    double colatitude(int j) const { return g.tmin + (j + .5) * dth; }
};

// --- measurement, one independent fit per radial ring ------------------------
struct Probe {
    int j;
    KerrMHDPoint frame;
    double weight, cosz, sinz;
};
struct Ring {
    int index = 0;
    double r = 0;
    Mode design;
    double va = 0, bz = 0, scaleHeight = 0;
    double sPred = 0, spreadLo = 0, spreadHi = 0;
    std::vector<Probe> probes;
    std::vector<double> times, amplitude, magnetic;
    double slope = 0, residual = 0, gain = 0, dBdv = 0;
    bool fitted = false;
};

// Proper height at which the analytic torus density falls to a tenth of its
// equatorial value: the scale that sets the WKB quality k*H of the ring.
double densityScaleHeight(const Torus& torus, double r) {
    const double mid = torus.density(r, pi / 2);
    if (!(mid > 0)) return 0;
    for (int i = 1; i < 800; ++i) {
        const double th = pi / 2 - i * 0.002;
        if (th <= 0) break;
        if (torus.density(r, th) < 0.1 * mid) return properHeight(r, th);
    }
    return properHeight(r, pi / 2 - 1.6);
}

void buildRing(Ring& ring, const ModeTorus& setup, const FiniteVolumeMHD& run,
               double halfHeight) {
    double vaSum = 0, bzSum = 0, total = 0;
    ring.spreadLo = 1e300;
    ring.r = setup.radius(ring.index);
    for (int j = 0; j < setup.g.nt; ++j) {
        const double th = setup.colatitude(j), z = properHeight(ring.r, th);
        if (std::abs(z) > halfHeight) continue;
        const KerrMHDPoint frame(kerr, ring.r, th, false);
        const auto local = frame.local(run.cell(ring.index, j));
        double b[3];
        const double b2 = comovingField(local, b);
        const double inertia = local.fluid.rho + gammaGas * local.fluid.u + b2;
        const double va = std::abs(b[1]) / std::sqrt(inertia);
        const double weight = frame.weight() * setup.dr * setup.dth;
        ring.probes.push_back({j, frame, weight, std::cos(setup.k * z),
                               std::sin(setup.k * z)});
        vaSum += weight * va;
        bzSum += weight * std::abs(local.B[1]);
        total += weight;
    }
    if (ring.probes.size() < 4) throw std::runtime_error("Measurement ring too thin");
    ring.va = vaSum / total;
    ring.bz = bzSum / total;
    ring.scaleHeight = densityScaleHeight(setup.torus, ring.r);
    ring.design = setup.modeAt(ring.r);
    ring.sPred = growthRate(ring.design.kappa2, setup.k * ring.va, ring.design.q,
                            ring.design.omega);
    // Spread of the local prediction over the ring, caused by the vertical
    // stratification of v_A alone. K/Omega = 1 sits at the maximum of s(K),
    // where this spread is second order.
    for (const auto& probe : ring.probes) {
        const auto local = probe.frame.local(run.cell(ring.index, probe.j));
        double b[3];
        const double b2 = comovingField(local, b);
        const double inertia = local.fluid.rho + gammaGas * local.fluid.u + b2;
        const double s = growthRate(ring.design.kappa2,
                                    setup.k * std::abs(b[1]) / std::sqrt(inertia),
                                    ring.design.q, ring.design.omega);
        ring.spreadLo = std::min(ring.spreadLo, s);
        ring.spreadHi = std::max(ring.spreadHi, s);
    }
}

// Instantaneous least-squares amplitude of the cos(k z) component of the
// radial velocity perturbation, and of the sin(k z) component of the radial
// field perturbation. The perturbation is the difference between the seeded
// run and its unseeded twin at the same time, so the magnetic readjustment of
// the torus cancels instead of being fitted.
void sample(Ring& ring, const FiniteVolumeMHD& run, const FiniteVolumeMHD& twin,
            double time) {
    double numV = 0, denV = 0, numB = 0, denB = 0;
    for (const auto& probe : ring.probes) {
        const auto local = probe.frame.local(run.cell(ring.index, probe.j));
        const auto base = probe.frame.local(twin.cell(ring.index, probe.j));
        const double v = local.fluid.utilde[0] / lorentzFactor(local.fluid) -
                         base.fluid.utilde[0] / lorentzFactor(base.fluid);
        numV += probe.weight * v * probe.cosz;
        denV += probe.weight * probe.cosz * probe.cosz;
        numB += probe.weight * (local.B[0] - base.B[0]) * probe.sinz;
        denB += probe.weight * probe.sinz * probe.sinz;
    }
    ring.times.push_back(time);
    ring.amplitude.push_back(denV > 0 ? numV / denV : 0);
    ring.magnetic.push_back(denB > 0 ? numB / denB : 0);
}

// Verify at t=0 that what was actually written on the mesh is the claimed
// channel eigenvector, and not merely something with the right growth rate.
// The four projections are compared with
//     dv_r   = A cos(kz)
//     dv_phi = A (U/V) cos(kz)
//     dB_r   = -A (k B_z / s) sin(kz)
//     dB_phi = -A (k B_z / s) (U/V - q Omega / s) sin(kz)
// The tolerance covers the discrete projection over a finite number of cells
// per wavelength and the slowly varying prefactor of the seed potential.
bool checkSeededEigenvector(const Ring& ring, const FiniteVolumeMHD& run,
                            const FiniteVolumeMHD& twin, double k, double seed,
                            double tolerance, bool report) {
    double num[4] = {0, 0, 0, 0}, den[2] = {0, 0};
    for (const auto& probe : ring.probes) {
        const auto a = probe.frame.local(run.cell(ring.index, probe.j));
        const auto b = probe.frame.local(twin.cell(ring.index, probe.j));
        const double wa = lorentzFactor(a.fluid), wb = lorentzFactor(b.fluid);
        num[0] += probe.weight * (a.fluid.utilde[0] / wa - b.fluid.utilde[0] / wb) * probe.cosz;
        num[1] += probe.weight * (a.fluid.utilde[2] / wa - b.fluid.utilde[2] / wb) * probe.cosz;
        num[2] += probe.weight * (a.B[0] - b.B[0]) * probe.sinz;
        num[3] += probe.weight * (a.B[2] - b.B[2]) * probe.sinz;
        den[0] += probe.weight * probe.cosz * probe.cosz;
        den[1] += probe.weight * probe.sinz * probe.sinz;
    }
    const Mode& m = ring.design;
    const double magnetic = -seed * k * ring.bz / ring.sPred;
    const double expected[4] = {seed, seed * m.ratioU, magnetic,
                                magnetic * (m.ratioU - m.q * m.omega / ring.sPred)};
    bool ok = true;
    std::ostringstream out;
    out << "seed r=" << ring.r;
    static const char* labels[4] = {"dv_r", "dv_phi", "dB_r", "dB_phi"};
    for (int i = 0; i < 4; ++i) {
        const double measured = num[i] / den[i < 2 ? 0 : 1];
        const double error = std::abs(measured - expected[i]) / std::abs(expected[i]);
        out << ' ' << labels[i] << '=' << measured << '/' << expected[i]
            << " (" << error << ')';
        if (!(error < tolerance)) ok = false;
    }
    if (report || !ok) std::cout << out.str() << (ok ? "\n" : " MISMATCH\n");
    return ok;
}

// Fit ln(amplitude/amplitude(0)) over the samples whose gain lies in the
// window fixed before any measurement. A sign change means the projection no
// longer tracks a single growing mode and is a failure, not a fit.
constexpr double kGainLo = 0.6, kGainHi = 3.0;
constexpr int kMinSamples = 5;

bool fitGrowth(Ring& ring) {
    const double first = ring.amplitude.front();
    if (!(std::abs(first) > 0)) return false;
    std::vector<double> t, y;
    for (size_t i = 0; i < ring.amplitude.size(); ++i) {
        const double ratio = ring.amplitude[i] / first;
        ring.gain = std::max(ring.gain, std::abs(ratio));
        if (!(ratio >= std::exp(kGainLo) && ratio <= std::exp(kGainHi))) continue;
        t.push_back(ring.times[i]);
        y.push_back(std::log(ratio));
        ring.dBdv = ring.magnetic[i] / ring.amplitude[i];
    }
    if (static_cast<int>(t.size()) < kMinSamples) return false;
    double tm = 0, ym = 0;
    for (size_t i = 0; i < t.size(); ++i) { tm += t[i]; ym += y[i]; }
    tm /= t.size();
    ym /= t.size();
    double sxy = 0, sxx = 0;
    for (size_t i = 0; i < t.size(); ++i) {
        sxy += (t[i] - tm) * (y[i] - ym);
        sxx += (t[i] - tm) * (t[i] - tm);
    }
    if (!(sxx > 0)) return false;
    ring.slope = sxy / sxx;
    const double intercept = ym - ring.slope * tm;
    for (size_t i = 0; i < t.size(); ++i)
        ring.residual = std::max(ring.residual,
                                 std::abs(y[i] - (intercept + ring.slope * t[i])));
    ring.fitted = true;
    return true;
}

double median(std::vector<double> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v.size() % 2 ? v[v.size() / 2]
                        : 0.5 * (v[v.size() / 2 - 1] + v[v.size() / 2]);
}

// --- regional budgets, identical masks to grmhd_s7_loop ----------------------
struct Region {
    long long cells = 0, floors = 0, repairs = 0;
    double floorEnergy = 0, repairEnergy = 0;
};
constexpr const char* regionNames[] = {"core", "surface", "atmosphere"};

// Upper quantile of an already sorted sample, nearest rank. Reported beside the
// maximum because a bound on a maximum cannot be interpreted without it: a
// maximum that grows while the body of the distribution stands still is a tail
// event, and a maximum that grows with the whole distribution is something
// else. Neither this function nor its callers change the enforced bound, which
// stays the maximum.
double quantileOfSorted(const std::vector<double>& v, double q) {
    if (v.empty()) return 0;
    const auto n = static_cast<double>(v.size());
    auto k = static_cast<std::size_t>(q * n);
    if (k >= v.size()) k = v.size() - 1;
    return v[k];
}

// Scale against which the discrete divergence must be read. The diagnostic in
// FiniteVolumeMHD differences the densitised field and divides by the mesh
// spacing, so its absolute value grows like 1/(dr dtheta) at fixed field: the
// 1e-10 bound inherited from grmhd_s7_loop is resolution dependent and cannot
// be carried to a finer mesh unchanged. The scale below makes the test
// resolution independent, so that it keeps checking what it is meant to
// check, namely that the divergence stays at accumulated round-off.
double divergenceScale(const ModeTorus& setup, const FiniteVolumeMHD& run) {
    double scale = 0;
    for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
        const double w = sqrtGamma(setup.radius(i), setup.colatitude(j));
        const auto& b = run.cell(i, j).B;
        scale = std::max(scale, std::max(w * std::abs(b[0]) / setup.dr,
                                         w * std::abs(b[1]) / setup.dth));
    }
    return scale;
}

// Diagnostics only: neither function below touches the evolution. They answer
// the two questions the end-of-run audit cannot. First, WHEN an invariant
// breaks: a run that reports its counters only at the end can say that
// contamination appeared somewhere inside a 160 M interval, which is not
// actionable. Second, WHERE in radius the limiter fires: a horizon-penetrating
// domain legitimately floors the funnel, and the measurement is only void if
// that activity reaches the measured bands.
struct CoreCounts {
    long long floors = 0, repairs = 0;
};

CoreCounts coreCounts(const ModeTorus& setup, const FiniteVolumeMHD& run) {
    CoreCounts c{};
    for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
        // Same core mask as audit(): the analytic density, so that the regions
        // never move with the solution.
        if (setup.torus.density(setup.radius(i), setup.colatitude(j)) < .2) continue;
        const auto& e = run.thermalCounts(i, j);
        c.floors += e.floors;
        c.repairs += e.repairs;
    }
    return c;
}

void limiterExtent(const ModeTorus& setup, const FiniteVolumeMHD& run,
                   double measureLo, double measureHi) {
    long long floors = 0, repairs = 0, floorsInner = 0, floorsBands = 0,
              repairsBands = 0;
    double rMin = 0, rMax = 0;
    for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
        const auto& e = run.thermalCounts(i, j);
        if (e.floors == 0 && e.repairs == 0) continue;
        const double r = setup.radius(i);
        floors += e.floors;
        repairs += e.repairs;
        if (r < 4) floorsInner += e.floors;
        if (r >= measureLo && r <= measureHi) {
            floorsBands += e.floors;
            repairsBands += e.repairs;
        }
        if (rMin == 0 || r < rMin) rMin = r;
        if (r > rMax) rMax = r;
    }
    std::cout << "@limiter_radial floors=" << floors << " repairs=" << repairs
              << " r_min=" << rMin << " r_max=" << rMax
              << " floors_below_r4=" << floorsInner
              << " floors_in_bands=" << floorsBands
              << " repairs_in_bands=" << repairsBands << "\n";
}

// Output only: one line per time step, for the D8 question of
// docs/S5_S7_VALIDATION.md. The three regions are the analytic-density split
// audit() uses, so they never move with the solution, and the whole
// measurement is a difference of the per-cell counters the solver already
// keeps: nothing here is fed back into the evolution. Per step rather than per
// sample because a sample interval of the production runs holds of order a
// thousand steps, and a co-movement test over 24 points is not a test.
void limiterStep(const ModeTorus& setup, const FiniteVolumeMHD& run,
                 long long stepIndex, const std::vector<unsigned char>& regionOf,
                 std::vector<long long>& prevFloors, std::vector<long long>& prevRepairs,
                 std::vector<double>& prevLimiterMom, std::vector<double>& prevRepairMom) {
    long long df[3] = {0, 0, 0}, dq[3] = {0, 0, 0};
    double dS[3] = {0, 0, 0}, rS[3] = {0, 0, 0};
    // One argmax per region instead of the surface alone. E5 of
    // docs/S5_S7_VALIDATION.md records why: the surface was instrumented
    // because D7 pointed there, and the atmosphere, which rewrites two orders
    // of magnitude more momentum, had no position recorded at all.
    long long topFloors[3] = {0, 0, 0};
    int topI[3] = {-1, -1, -1}, topJ[3] = {-1, -1, -1};
    for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
        const int k = j * setup.g.nr + i;
        const auto& e = run.thermalCounts(i, j);
        const long long f = e.floors - prevFloors[k];
        const long long q = e.repairs - prevRepairs[k];
        const double m = e.limiterMomentum - prevLimiterMom[k];
        const double w = e.repairMomentum - prevRepairMom[k];
        prevFloors[k] = e.floors;
        prevRepairs[k] = e.repairs;
        prevLimiterMom[k] = e.limiterMomentum;
        prevRepairMom[k] = e.repairMomentum;
        const int z = regionOf[k];
        df[z] += f;
        dq[z] += q;
        dS[z] += m;
        rS[z] += w;
        // The cell carrying the most floors of this step in its own region.
        // Ties keep the lowest index, which is the order this loop visits them
        // in, and the comparison is the one the surface-only version made, so
        // the surface fields below are unchanged.
        if (f > topFloors[z]) {topFloors[z] = f; topI[z] = i; topJ[z] = j;}
    }
    const int di = run.cellRelativeNowI(), dj = run.cellRelativeNowJ();
    // The divergence sits on a corner and the floors in a cell centre, so the
    // two radii differ by half a cell by construction. Both are written in
    // physical units, and the D8 thresholds are physical too: a threshold in
    // cells would change meaning with the mesh, and the mesh is the variable
    // the whole obstacle is about.
    const double divR = di >= 0 ? setup.g.rmin + di * setup.dr : -1;
    const double divTh = dj >= 0 ? setup.g.tmin + dj * setup.dth : -1;
    double topR[3], topTh[3];
    for (int z = 0; z < 3; ++z) {
        topR[z] = topI[z] >= 0 ? setup.radius(topI[z]) : -1;
        topTh[z] = topJ[z] >= 0 ? setup.colatitude(topJ[z]) : -1;
    }
    std::cout << "@limiter_step t=" << run.time() << " step=" << stepIndex
              << " core_f=" << df[0] << " core_r=" << dq[0]
              << " surf_f=" << df[1] << " surf_r=" << dq[1]
              << " atm_f=" << df[2] << " atm_r=" << dq[2]
              << " core_dS=" << dS[0] << " surf_dS=" << dS[1] << " atm_dS=" << dS[2]
              << " core_rdS=" << rS[0] << " surf_rdS=" << rS[1] << " atm_rdS=" << rS[2]
              << " surf_top_r=" << topR[1] << " surf_top_th=" << topTh[1]
              << " surf_top_f=" << topFloors[1]
              << " div_now=" << run.cellRelativeDivergenceNow()
              << " div_r=" << divR << " div_th=" << divTh;
    if (topI[1] >= 0 && di >= 0 && dj >= 0)
        std::cout << " d_r=" << std::abs(topR[1] - divR)
                  << " d_th=" << std::abs(topTh[1] - divTh);
    else
        std::cout << " d_r=-1 d_th=-1";
    std::cout << '\n';
    // A second line rather than more fields on the first, so that the line type
    // above stays byte for byte what it was and the five-configuration protocol
    // keeps its exact meaning: every line that existed before is identical, and
    // the only change is an added line type. The surface fields are therefore
    // deliberately duplicated here, so that all three regions can be read the
    // same way by one rule.
    std::cout << "@limiter_pos t=" << run.time() << " step=" << stepIndex;
    for (int z = 0; z < 3; ++z) {
        const bool have = topI[z] >= 0 && topJ[z] >= 0;
        const bool pair = have && di >= 0 && dj >= 0;
        std::cout << ' ' << regionNames[z] << "_r=" << topR[z]
                  << ' ' << regionNames[z] << "_th=" << topTh[z]
                  << ' ' << regionNames[z] << "_f=" << topFloors[z]
                  << ' ' << regionNames[z] << "_dr="
                  << (pair ? std::abs(topR[z] - divR) : -1.0)
                  << ' ' << regionNames[z] << "_dth="
                  << (pair ? std::abs(topTh[z] - divTh) : -1.0);
    }
    std::cout << " div_r=" << divR << " div_th=" << divTh
              << " div_now=" << run.cellRelativeDivergenceNow() << '\n';
}

void audit(const ModeTorus& setup, const FiniteVolumeMHD& run, double mass0,
           double energy0, const LimitCounts& start, double divScale) {
    std::array<Region, 3> zones{};
    for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
        const double rho = setup.torus.density(setup.radius(i), setup.colatitude(j));
        auto& z = zones[rho >= .2 ? 0 : (rho > 1e-6 ? 1 : 2)];
        const auto& e = run.thermalCounts(i, j);
        ++z.cells;
        z.floors += e.floors;
        z.repairs += e.repairs;
        z.floorEnergy += e.floorEnergy;
        z.repairEnergy += e.repairEnergy;
    }
    const auto totals = run.counts();
    double thermal = 0;
    long long floors = 0, repairs = 0;
    for (int i = 0; i < 3; ++i) {
        const auto& z = zones[i];
        floors += z.floors;
        repairs += z.repairs;
        thermal += z.floorEnergy + z.repairEnergy;
        std::cout << regionNames[i] << " cells=" << z.cells << " floors=" << z.floors
                  << " repairs=" << z.repairs << " floor_E/M0=" << z.floorEnergy / mass0
                  << " repair_E/M0=" << z.repairEnergy / mass0 << "\n";
    }
    const double massResidual = (run.mass() - mass0 - run.boundaryMass() -
                                 (totals.massAdded - start.massAdded)) / mass0;
    const double energyResidual = (run.energy() - energy0 - run.boundaryEnergy() -
                                   (totals.energyAdded - start.energyAdded)) / mass0;
    // The field-free counter-test has no scale at all; there the absolute
    // divergence is identically zero and the ratio must not become 0/0.
    const double relativeDivergence = divScale > 0
        ? run.peakDivergence() / divScale
        : run.peakDivergence();
    std::cout << "div=" << run.peakDivergence()
              << " div_relative=" << relativeDivergence
              << " mass_residual=" << massResidual
              << " energy_residual=" << energyResidual
              << " added_E/M0=" << totals.energyAdded / mass0
              << " boundary_E/M0=" << run.boundaryEnergy() / mass0
              << " rho,W,sigma=" << totals.density << ',' << totals.lorentz << ','
              << totals.sigma
              // Printed beside the global-scale form, not in its place: every
              // value already recorded in the documentation stays comparable.
              // The enforced bound below is still the old one in this commit.
              << " div_cell_relative=" << run.peakCellRelativeDivergence() << "\n";
    // The enforced div B bound is the per-cell normalised measure at 1.0e-11,
    // declared in docs/S5_S7_VALIDATION.md with its calibration before any
    // grid was read against it. The global-scale form above stays printed, so
    // every value already recorded keeps its meaning, but it cannot carry a
    // bound across a change of dr: it doubles when dr halves, for a purely
    // arithmetic reason, and that is measured in the same section.
    if (!(std::abs(massResidual) < 1e-10 && std::abs(energyResidual) < 1e-10 &&
          run.peakCellRelativeDivergence() < 1e-11 && floors == totals.energy &&
          repairs == totals.energyRecovery))
        throw std::runtime_error("Torus conservation or counter budget failed");
    if (!(totals.density || totals.sigma || totals.lorentz) &&
        std::abs(totals.energyAdded - thermal) > 1e-12 * mass0)
        throw std::runtime_error("Incomplete thermal energy partition");
}

struct Options {
    // Domain of the measurement. The inner radius dominates the CFL step
    // through alpha/sqrt(g_theta theta), and the polar funnel contributes
    // nothing but floor activity, so the default is a meridional patch around
    // the equator. Both choices are bounded by control runs: --rin 1.2
    // --rout 44 restores the domain of grmhd_s7_loop, whose inner boundary
    // lies inside the horizon, and --wedge 1.5708 restores the full
    // pole-to-pole wedge with its axis boundary conditions.
    int nr = 64, nt = 46, samples = 24;
    double rIn = 10, rOut = 26, time = 150, wedge = 0.7;
    // With the paired difference the readjustment is no longer an additive
    // offset, so the seed only has to stay linear: at the default end time the
    // innermost ring gains about e^5, which keeps the perturbation under five
    // per cent of v_A, and the fit window itself stays near one per cent. The
    // run with the seed divided by ten checks that this is indeed linear.
    double kappa = 1.0, wavelength = 3.6, seed = 3e-6;
    double bandLo = 12, bandHi = 24;
    double measureLo = 13, measureHi = 21;
    // Threshold on the median ratio of the middle group. The default is the
    // REGRESSION GUARD of the short CTest target, which runs at about nine
    // cells per vertical wavelength and is not expected to be accurate. The
    // physical threshold, 0.15, is fixed before measurement and applies to the
    // finest long run only; it is passed explicitly with --tolerance 0.15.
    double tolerance = 0.5;
    // The growth rate is only asserted when --measure is given. The short
    // CTest targets run at about nine cells per vertical wavelength, where the
    // mode is numerically damped out of existence; asserting a rate there
    // would mean either a meaningless threshold or a test that fails for
    // reasons that have nothing to do with the physics. They guard the
    // machinery instead: linear theory, the seeded eigenvector, the
    // conservation and floor budgets, the divergence, and the stability
    // counter-test, which is one-sided and therefore valid at any resolution.
    bool design = false, verbose = false, measure = false;
};

// Reporting groups. The middle group carries the quantitative threshold: it is
// the compromise between relativistic corrections (worse inwards) and WKB
// locality plus available growth time (worse outwards).
struct Group {
    double rLo, rHi;
    const char* name;
};
const Group kGroups[] = {{13, 15, "inner"}, {16, 18, "middle"}, {19, 21, "outer"}};

// Output only: surface floor activity per surface cell inside each reporting
// band. Radius is the only axis on which the fit residual can be followed,
// because the residual is measured once per ring over a gain window and has no
// time series at all. Restricted to the surface region, since that is the
// region the D8 question asks about, and reported per cell so that bands of
// unequal surface area can be compared.
void limiterBands(const ModeTorus& setup, const FiniteVolumeMHD& run) {
    for (const auto& g : kGroups) {
        long long cells = 0, floors = 0, repairs = 0;
        double mom = 0;
        for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
            const double r = setup.radius(i);
            if (r < g.rLo || r > g.rHi) continue;
            const double rho = setup.torus.density(r, setup.colatitude(j));
            if (!(rho > 1e-6 && rho < .2)) continue;
            const auto& e = run.thermalCounts(i, j);
            ++cells;
            floors += e.floors;
            repairs += e.repairs;
            mom += e.limiterMomentum;
        }
        std::cout << "@limiter_bands band=" << g.name
                  << " r=[" << g.rLo << ',' << g.rHi << ']'
                  << " surf_cells=" << cells << " surf_f=" << floors
                  << " surf_r=" << repairs
                  << " f_per_cell=" << (cells ? double(floors) / double(cells) : 0.0)
                  << " dS_per_cell=" << (cells ? mom / double(cells) : 0.0)
                  << '\n';
    }
}

int run(const Options& opt) {
    checkLinearTheory();
    ModeTorus setup(opt.nr, opt.nt, opt.rIn, opt.rOut, opt.wedge, opt.kappa,
                    opt.wavelength, opt.seed, opt.bandLo, opt.bandHi);
    ModeTorus background(opt.nr, opt.nt, opt.rIn, opt.rOut, opt.wedge, opt.kappa,
                         opt.wavelength, 0.0, opt.bandLo, opt.bandHi);
    const MHDLimits limits{true, 1e-7, 1e-9, 100, 50};
    auto profile = [&](double r, double th) { return setup.at(r, th); };
    auto plain = [&](double r, double th) { return background.at(r, th); };
    FiniteVolumeMHD solver(setup.g, gammaGas, profile, limits);
    FiniteVolumeMHD twin(background.g, gammaGas, plain, limits);
    const double m0 = solver.mass(), e0 = solver.energy();
    const auto counts0 = solver.counts();
    const double halfHeight = 0.5 * opt.wavelength;
    const double divScale = divergenceScale(setup, solver);

    std::vector<Ring> rings;
    for (int i = 0; i < opt.nr; ++i) {
        const double r = setup.radius(i);
        if (r < opt.measureLo || r > opt.measureHi) continue;
        Ring ring;
        ring.index = i;
        buildRing(ring, setup, solver, halfHeight);
        rings.push_back(std::move(ring));
    }
    if (rings.size() < 6) throw std::runtime_error("Too few measurement rings");

    std::cout << std::setprecision(6)
              << "grid=" << opt.nr << 'x' << opt.nt << " domain=[" << opt.rIn << ','
              << opt.rOut << "] wedge=" << opt.wedge
              << " dtheta=" << setup.dth << " K/Omega_target=" << opt.kappa
              << " lambda=" << opt.wavelength << " k=" << setup.k
              << " seed=" << opt.seed << " t_end=" << opt.time
              << " rings=" << rings.size() << "\n";
    for (const auto& ring : rings) {
        const double cells = opt.wavelength /
            (std::sqrt(sigmaOf(ring.r, pi / 2)) * setup.dth);
        if (!opt.verbose && ring.index % 4) continue;
        std::cout << "ring r=" << ring.r << " cells_per_lambda=" << cells
                  << " Omega=" << ring.design.omega << " q=" << ring.design.q
                  << " kappa2/Omega2=" << ring.design.kappa2 /
                     (ring.design.omega * ring.design.omega)
                  << " v_A=" << ring.va
                  << " K/Omega=" << setup.k * ring.va / ring.design.omega
                  << " s_pred/Omega=" << ring.sPred / ring.design.omega
                  << " spread/Omega=[" << ring.spreadLo / ring.design.omega << ','
                  << ring.spreadHi / ring.design.omega << ']'
                  << " kH=" << setup.k * ring.scaleHeight
                  << " beta=" << (ring.bz > 0
                     ? 2 * (gammaGas - 1) * setup.torus(ring.r, pi / 2).u /
                       (ring.bz * ring.bz)
                     : std::numeric_limits<double>::infinity())
                  << " s_pred*t_end=" << ring.sPred * opt.time
                  << " cells=" << ring.probes.size() << "\n";
    }
    // The seeded state must be the eigenvector itself. A wrong relative phase
    // or amplitude would still grow at roughly the right rate after the
    // transient dies, so this is checked directly rather than inferred.
    // The magnetic part of the seed comes from a discrete curl, so its error is
    // second order in the cell phase k*dz = 2*pi/(cells per wavelength): about
    // 4e-4 at forty cells and 5e-2 at nine. A flat tolerance would therefore
    // either pass nothing on a coarse mesh or nothing useful on a fine one. The
    // bound below follows that order, which also checks it: a sign error or a
    // wrong amplitude is of order unity, far above it at every resolution.
    int eigenFailures = 0;
    for (const auto& ring : rings) {
        if (!(ring.sPred > 0)) continue;
        const double phase = setup.k * std::sqrt(sigmaOf(ring.r, pi / 2)) * setup.dth;
        const double tolerance = 0.002 + 0.15 * phase * phase;
        if (!checkSeededEigenvector(ring, solver, twin, setup.k, opt.seed, tolerance,
                                    opt.verbose || opt.design))
            ++eigenFailures;
    }
    if (eigenFailures)
        throw std::runtime_error("Seeded state is not the channel eigenvector in " +
                                 std::to_string(eigenFailures) + " rings");
    if (opt.design) return 0;

    const auto wall = std::chrono::steady_clock::now();
    for (auto& ring : rings) sample(ring, solver, twin, 0);
    // Time step accounting, reported on a line of its own below. The CFL bound
    // evaluates the angular term at the INNERMOST radius, so a run that moves
    // rin shortens the step as well as moving the boundary, and a run that
    // refines nt shortens it too. Without dt and the step count in the log the
    // two effects cannot be separated after the fact, which is what forced the
    // D3 and D2 diagnostics of docs/S5_S7_VALIDATION.md to bound the confound
    // instead of measuring it.
    long long stepsTaken = 0;
    // Output only, and built once: the region mask is the analytic density, so
    // evaluating it per cell per step would cost far more than the measurement
    // it feeds. The per-cell counters are seeded from their current values
    // rather than from zero, because the constructor runs one recovery before
    // t=0 and the first step must report an increment, not a total.
    std::vector<unsigned char> regionOf;
    std::vector<long long> prevFloors, prevRepairs;
    std::vector<double> prevLimiterMom, prevRepairMom;
    if (opt.verbose) {
        const int n = setup.g.nr * setup.g.nt;
        regionOf.resize(static_cast<std::size_t>(n));
        prevFloors.assign(static_cast<std::size_t>(n), 0);
        prevRepairs.assign(static_cast<std::size_t>(n), 0);
        prevLimiterMom.assign(static_cast<std::size_t>(n), 0.0);
        prevRepairMom.assign(static_cast<std::size_t>(n), 0.0);
        for (int j = 0; j < setup.g.nt; ++j) for (int i = 0; i < setup.g.nr; ++i) {
            const int k = j * setup.g.nr + i;
            const double rho = setup.torus.density(setup.radius(i), setup.colatitude(j));
            regionOf[k] = static_cast<unsigned char>(rho >= .2 ? 0 : (rho > 1e-6 ? 1 : 2));
            const auto& e = solver.thermalCounts(i, j);
            prevFloors[k] = e.floors;
            prevRepairs[k] = e.repairs;
            prevLimiterMom[k] = e.limiterMomentum;
            prevRepairMom[k] = e.repairMomentum;
        }
    }
    for (int step = 1; step <= opt.samples; ++step) {
        const double end = opt.time * step / opt.samples;
        // The twin must follow the same time steps, otherwise the difference
        // would also contain the mismatch between two time discretisations.
        while (solver.time() < end) {
            const double dt = std::min(end - solver.time(), solver.maxDt());
            solver.step(dt);
            twin.step(dt);
            ++stepsTaken;
            if (opt.verbose)
                limiterStep(setup, solver, stepsTaken, regionOf, prevFloors,
                            prevRepairs, prevLimiterMom, prevRepairMom);
        }
        for (auto& ring : rings) sample(ring, solver, twin, solver.time());
        if (opt.verbose) {
            // One line per sample, so that a precondition failure carries the
            // time at which it first appeared.
            const auto core = coreCounts(setup, solver);
            const auto now = solver.counts();
            std::cout << "@invariant t=" << solver.time()
                      << " core_floors=" << core.floors
                      << " core_repairs=" << core.repairs
                      << " rho=" << now.density
                      << " W=" << now.lorentz
                      << " sigma=" << now.sigma
                      << " added_E/M0=" << (now.energyAdded - counts0.energyAdded) / m0
                      << " div_relative="
                      << (divScale > 0 ? solver.peakDivergence() / divScale
                                       : solver.peakDivergence())
                      << " div_cell_relative=" << solver.peakCellRelativeDivergence()
                      << '\n' << std::flush;
            // WHERE the running maximum above was reached, and the whole
            // instantaneous distribution it is a maximum of. Both are output
            // only: the bound enforced by audit() is untouched, and so is every
            // value any earlier run reported. r and theta are the corner, which
            // sits on a cell interface, not a cell centre. The max on the
            // quantile line is the INSTANTANEOUS peak of this sample, while
            // div_cell_relative above is the running maximum over the whole run
            // so far, so the two agree only on the sample that last raised it.
            const int pi_ = solver.peakCellRelativeI();
            const int pj_ = solver.peakCellRelativeJ();
            if (pi_ >= 0 && pj_ >= 0) {
                const double pr = setup.g.rmin + pi_ * setup.dr;
                const double pth = setup.g.tmin + pj_ * setup.dth;
                const double prho = setup.torus.density(pr, pth);
                const double envelope = setup.radialBand(pr);
                std::cout << "@div_peak t=" << solver.time()
                          << " r=" << pr << " theta=" << pth
                          << " z=" << properHeight(pr, pth)
                          << " rho=" << prho
                          << " region="
                          << regionNames[prho >= .2 ? 0 : (prho > 1e-6 ? 1 : 2)]
                          << " envelope=" << envelope
                          << " ramp="
                          << (envelope <= 0 ? "outside"
                              : (envelope >= 1 ? "no"
                                 : (pr < setup.bandLo ? "inner" : "outer")))
                          << " i=" << pi_ << " j=" << pj_
                          << " set_t=" << solver.peakCellRelativeTime() << '\n';
            }
            std::vector<double> spread = solver.cellRelativeDivergences();
            std::sort(spread.begin(), spread.end());
            std::cout << "@div_quantiles t=" << solver.time()
                      << " corners=" << spread.size()
                      << " q50=" << quantileOfSorted(spread, 0.50)
                      << " q90=" << quantileOfSorted(spread, 0.90)
                      << " q99=" << quantileOfSorted(spread, 0.99)
                      << " q999=" << quantileOfSorted(spread, 0.999)
                      << " max=" << (spread.empty() ? 0.0 : spread.back())
                      << '\n' << std::flush;
        }
        if (liveDiagnostics()) {
            std::ostringstream line;
            line << "@step grid=" << opt.nr << 'x' << opt.nt << " x=" << solver.time()
                 << " end=" << opt.time << " axis=t/M div=" << solver.peakDivergence();
            for (const auto& g : kGroups) {
                double gain = 0;
                for (const auto& ring : rings)
                    if (ring.r >= g.rLo && ring.r <= g.rHi && ring.amplitude.front() != 0)
                        gain = std::max(gain, std::abs(ring.amplitude.back() /
                                                       ring.amplitude.front()));
                line << ' ' << g.name << "_gain=" << gain;
            }
            std::cout << line.str() << '\n' << std::flush;
        }
    }
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - wall).count();

    bool ok = true;
    std::vector<double> groupRatio(std::size(kGroups), 0.0);
    for (size_t gi = 0; gi < std::size(kGroups); ++gi) {
        const auto& g = kGroups[gi];
        std::vector<double> ratios, measured, predicted;
        int required = 0, missing = 0, unstable = 0;
        double worstResidual = 0, maxGain = 0;
        for (auto& ring : rings) {
            if (ring.r < g.rLo || ring.r > g.rHi) continue;
            fitGrowth(ring);
            maxGain = std::max(maxGain, ring.gain);
            if (!(ring.sPred > 0)) continue;
            ++unstable;
            // A ring is required to yield a fit only when the prediction says
            // the window is reachable in the available time.
            const bool reachable = ring.sPred * opt.time >= kGainHi * 0.55;
            if (reachable) ++required;
            if (!ring.fitted) {
                if (reachable) ++missing;
                continue;
            }
            ratios.push_back(ring.slope / ring.sPred);
            measured.push_back(ring.slope / ring.design.omega);
            predicted.push_back(ring.sPred / ring.design.omega);
            worstResidual = std::max(worstResidual, ring.residual);
            if (opt.verbose)
                std::cout << "  fit r=" << ring.r << " s/Omega=" << ring.slope / ring.design.omega
                          << " pred=" << ring.sPred / ring.design.omega
                          << " ratio=" << ring.slope / ring.sPred
                          << " log_residual=" << ring.residual
                          << " dBdv=" << ring.dBdv
                          << " dBdv_expected=" << -setup.k * ring.bz / ring.sPred << "\n";
        }
        groupRatio[gi] = median(ratios);
        std::cout << "group " << g.name << " r=[" << g.rLo << ',' << g.rHi << ']'
                  << " unstable_rings=" << unstable << " fitted=" << ratios.size()
                  << " required=" << required << " missing=" << missing
                  << " max_gain=" << maxGain;
        if (unstable == 0) {
            std::cout << " expected=stable\n";
            // Counter-test: a wavenumber above the MRI cut-off must not grow.
            if (!(maxGain < 1.5)) {
                std::cout << "  stable control failed\n";
                ok = false;
            }
            continue;
        }
        std::cout << " s_measured/Omega=" << median(measured)
                  << " s_pred/Omega=" << median(predicted)
                  << " median_ratio=" << groupRatio[gi]
                  << " worst_log_residual=" << worstResidual << "\n";
        if (opt.measure) {
            if (missing > 0) ok = false;
            if (!ratios.empty() && worstResidual > 0.25) ok = false;
        }
    }
    // Diagnostic rings. Inside [measureLo, measureHi] there are radii that fall
    // in no reporting group, the gaps r in (15,16) and (18,19). They are built
    // like every other ring and are fitted here for SHAPE ONLY: they enter no
    // group median, no residual guard and no gate, so the verdict below is
    // exactly what it was before this block existed. They answer one question:
    // whether the deviation from the prediction is one smooth function of
    // radius or a property of each band taken separately.
    if (opt.verbose) {
        for (auto& ring : rings) {
            bool inGroup = false;
            for (const auto& g : kGroups)
                if (ring.r >= g.rLo && ring.r <= g.rHi) inGroup = true;
            if (inGroup || !(ring.sPred > 0)) continue;
            const bool fitted = fitGrowth(ring);
            std::cout << "  diag r=" << ring.r;
            if (!fitted) {
                std::cout << " no_fit gain=" << ring.gain << " (diagnostic only)\n";
                continue;
            }
            std::cout << " s/Omega=" << ring.slope / ring.design.omega
                      << " pred=" << ring.sPred / ring.design.omega
                      << " ratio=" << ring.slope / ring.sPred
                      << " log_residual=" << ring.residual
                      << " dBdv=" << ring.dBdv
                      << " dBdv_expected=" << -setup.k * ring.bz / ring.sPred
                      << " (diagnostic only)\n";
        }
    }
    // Quantitative criterion on the middle group only. No ordering is asserted
    // across groups: with a fixed proper wavelength and a uniform theta mesh
    // the cells per wavelength DECREASE outwards (dz = r dtheta) while the
    // physical systematics, order v_phi^2 and 1/kH, both IMPROVE outwards.
    // The two effects oppose each other, so the radial ordering of the total
    // error is not predictable and must not be turned into an assertion. The
    // numerical part is separated instead by the convergence study, which
    // repeats this measurement at three theta resolutions.
    const double innerError = std::abs(groupRatio[0] - 1);
    const double middleError = std::abs(groupRatio[1] - 1);
    const double outerError = std::abs(groupRatio[2] - 1);
    if (groupRatio[1] != 0) {
        std::cout << "criterion middle_error=" << middleError
                  << " tolerance=" << opt.tolerance << " inner_error=" << innerError
                  << " outer_error=" << outerError << "\n";
        if (opt.measure && !(middleError < opt.tolerance)) ok = false;
    }
    // dt_cfl is the bound itself, fixed at construction by the geometry and
    // therefore constant through the run; dt_mean is the step actually taken,
    // shorter only because the last substep before each sample is clipped to
    // land on the sample time exactly.
    //
    // Printed BEFORE audit(), and that position is the point. audit() throws
    // when a conservation or counter budget fails, so while this line stood
    // after it, a grid that breached the divergence bound lost the very
    // accounting needed to interpret it: D6 of docs/S5_S7_VALIDATION.md threw
    // on that bound, and its time step is unconfirmed as a result. The step
    // and the step count are properties of the geometry and of the loop that
    // just ran, both settled before any budget is examined, so nothing about
    // them depends on the audit passing.
    std::cout << "dt_cfl=" << solver.maxDt() << " steps=" << stepsTaken
              << " dt_mean=" << (stepsTaken ? solver.time() / double(stepsTaken) : 0.0)
              << "\n";
    if (opt.verbose) limiterExtent(setup, solver, opt.measureLo, opt.measureHi);
    if (opt.verbose) limiterBands(setup, solver);
    audit(setup, solver, m0, e0, counts0, divScale);
    std::cout << "seconds=" << seconds << " verdict=" << (ok ? "pass" : "fail") << "\n";
    return ok ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        Options opt;
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + a);
                return argv[++i];
            };
            if (a == "--nt") opt.nt = std::stoi(value());
            else if (a == "--nr") opt.nr = std::stoi(value());
            else if (a == "--time") opt.time = std::stod(value());
            else if (a == "--kappa") opt.kappa = std::stod(value());
            else if (a == "--seed") opt.seed = std::stod(value());
            else if (a == "--lambda") opt.wavelength = std::stod(value());
            else if (a == "--samples") opt.samples = std::stoi(value());
            else if (a == "--rin") opt.rIn = std::stod(value());
            else if (a == "--rout") opt.rOut = std::stod(value());
            else if (a == "--wedge") opt.wedge = std::stod(value());
            else if (a == "--tolerance") opt.tolerance = std::stod(value());
            // The radial extent over which the vertical field is at full
            // strength. Exposing it only ADDS a knob: the defaults stay 12 and
            // 24, so every run recorded in docs/S5_S7_VALIDATION.md remains
            // reproducible with the command line printed there.
            else if (a == "--bandlo") opt.bandLo = std::stod(value());
            else if (a == "--bandhi") opt.bandHi = std::stod(value());
            else if (a == "--design") opt.design = true;
            else if (a == "--verbose") opt.verbose = true;
            else if (a == "--measure") opt.measure = true;
            else throw std::invalid_argument("Unknown option " + a);
        }
        if (!(opt.nr >= 24 && opt.nt >= 32 && opt.time > 0 && opt.samples >= 8 &&
              opt.kappa >= 0 && opt.wavelength > 0 && opt.seed > 0 &&
              opt.rIn > 1 && opt.rOut > opt.rIn + 10 && opt.tolerance > 0 &&
              opt.wedge > 0.2 && opt.wedge <= pi / 2 + 1e-4))
            throw std::invalid_argument("Option out of range");
        // The field envelope ramps up over [bandLo-2, bandLo] and down over
        // [bandHi, bandHi+2], and it must vanish AT both radial boundaries:
        // a field clipped by the boundary would leave a non-zero normal field
        // there, which is a different perturbation and not a narrower band.
        // The defaults satisfy this as an equality on the default domain.
        if (!(opt.bandLo >= opt.rIn + 2 - 1e-9 && opt.bandHi <= opt.rOut - 2 + 1e-9 &&
              opt.bandHi >= opt.bandLo + 4))
            throw std::invalid_argument(
                "The field envelope [bandLo-2, bandHi+2] must fit inside [rin, rout]");
        // A rounded 1.5708 on the command line must still mean the exact
        // pole-to-pole wedge, where the axis boundary conditions apply.
        opt.wedge = std::min(opt.wedge, pi / 2);
        return run(opt);
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
