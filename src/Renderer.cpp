#include "Renderer.hpp"
#include "Geodesic.hpp"
#include "Integrator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>

namespace bhsim {

namespace {

constexpr double kDiskGain = 5.0;   // brightness gain of the disc (HDR, before tone mapping)

// --- Black-body radiation: Planck law integrated against the CIE 1931 CMFs ---
//
// Multi-lobe analytic approximation of the CIE 1931 colour matching functions
// (Wyman, Sloan & Shirley, JCGT 2013): g(λ;μ,σ1,σ2) = exp(-½t²) with
// t = (λ-μ)/σ, σ = σ1 if λ<μ otherwise σ2; λ in nanometres.
double gaussLobe(double l, double mu, double s1, double s2) {
    const double t = (l - mu) / (l < mu ? s1 : s2);
    return std::exp(-0.5 * t * t);
}
double cieX(double l) {
    return 1.056 * gaussLobe(l, 599.8, 37.9, 31.0)
         + 0.362 * gaussLobe(l, 442.0, 16.0, 26.7)
         - 0.065 * gaussLobe(l, 501.1, 20.4, 26.2);
}
double cieY(double l) {
    return 0.821 * gaussLobe(l, 568.8, 46.9, 40.5)
         + 0.286 * gaussLobe(l, 530.9, 16.3, 31.1);
}
double cieZ(double l) {
    return 1.217 * gaussLobe(l, 437.0, 11.8, 36.0)
         + 0.681 * gaussLobe(l, 459.0, 26.0, 13.8);
}

// Planck spectral radiance (arbitrary scale): B_λ ∝ λ⁻⁵ / (e^{c2/λT} - 1).
double planckRad(double lam_nm, double T) {
    constexpr double c2 = 1.43877e7;            // hc/k_B en nm·K
    const double x = c2 / (lam_nm * T);
    if (x > 700.0) return 0.0;                  // avoids the overflow of exp
    const double l2 = lam_nm * lam_nm;
    return 1.0 / (l2 * l2 * lam_nm * std::expm1(x));
}

// XYZ tristimulus (CIE 1931) of the black body at T: integration over the visible.
Vec3 planckXYZ(double T) {
    double X = 0.0, Y = 0.0, Z = 0.0;
    constexpr double lo = 360.0, hi = 830.0, d = 5.0;
    for (double l = lo; l <= hi; l += d) {
        const double b = planckRad(l, T);
        X += b * cieX(l); Y += b * cieY(l); Z += b * cieZ(l);
    }
    return Vec3(X, Y, Z) * d;
}

// XYZ (illuminant D65) -> linear sRGB.
Vec3 xyzToLinSRGB(const Vec3& c) {
    return Vec3( 3.2406 * c.x - 1.5372 * c.y - 0.4986 * c.z,
                -0.9689 * c.x + 1.8758 * c.y + 0.0415 * c.z,
                 0.0557 * c.x - 0.2040 * c.y + 1.0570 * c.z);
}

double hash2(int a, int b) {
    uint32_t x = static_cast<uint32_t>(a) * 374761393u
               + static_cast<uint32_t>(b) * 668265263u;
    x = (x ^ (x >> 13)) * 1274126177u;
    x ^= x >> 16;
    return (x & 0xFFFFFFu) / static_cast<double>(0x1000000);
}

// --- 3D gradient Perlin noise (Ken Perlin, "improved noise" 2002) ------------
// Used to texture the disc: plasma turbulence, filaments. The permutation
// table is fixed (deterministic); the noise is C¹, values in ~[-1,1].
struct Perlin3D {
    std::array<int, 512> p;
    Perlin3D() {
        std::array<int, 256> perm;
        for (int i = 0; i < 256; ++i) perm[i] = i;
        // Deterministic mixing (LCG) - reproducible from one run to the next.
        uint32_t s = 1234567u;
        for (int i = 255; i > 0; --i) {
            s = s * 1664525u + 1013904223u;
            const int j = static_cast<int>(s % static_cast<uint32_t>(i + 1));
            std::swap(perm[i], perm[j]);
        }
        for (int i = 0; i < 512; ++i) p[i] = perm[i & 255];
    }
    static double fade(double t) { return t * t * t * (t * (t * 6.0 - 15.0) + 10.0); }
    static double grad(int h, double x, double y, double z) {
        const int hh = h & 15;
        const double u = hh < 8 ? x : y;
        const double v = hh < 4 ? y : (hh == 12 || hh == 14 ? x : z);
        return ((hh & 1) ? -u : u) + ((hh & 2) ? -v : v);
    }
    double noise(double x, double y, double z) const {
        const int X = static_cast<int>(std::floor(x)) & 255;
        const int Y = static_cast<int>(std::floor(y)) & 255;
        const int Z = static_cast<int>(std::floor(z)) & 255;
        x -= std::floor(x); y -= std::floor(y); z -= std::floor(z);
        const double u = fade(x), v = fade(y), w = fade(z);
        const int A  = p[X] + Y,   AA = p[A] + Z,  AB = p[A + 1] + Z;
        const int B  = p[X + 1] + Y, BA = p[B] + Z, BB = p[B + 1] + Z;
        auto L = [](double t, double a, double b) { return a + t * (b - a); };
        return L(w,
            L(v, L(u, grad(p[AA],   x,   y,   z),   grad(p[BA],   x-1, y,   z)),
                 L(u, grad(p[AB],   x,   y-1, z),   grad(p[BB],   x-1, y-1, z))),
            L(v, L(u, grad(p[AA+1], x,   y,   z-1), grad(p[BA+1], x-1, y,   z-1)),
                 L(u, grad(p[AB+1], x,   y-1, z-1), grad(p[BB+1], x-1, y-1, z-1))));
    }
};

const Perlin3D& perlin() { static const Perlin3D inst; return inst; }

// Fractal noise (fBm): sum of Perlin octaves, frequency ×lacunarity and
// amplitude ×gain at each octave. Returns a value ~[-1,1].
double fbm(double x, double y, double z, int octaves, double lacunarity, double gain) {
    double sum = 0.0, amp = 1.0, norm = 0.0, freq = 1.0;
    const Perlin3D& pn = perlin();
    for (int o = 0; o < octaves; ++o) {
        sum  += amp * pn.noise(x * freq, y * freq, z * freq);
        norm += amp;
        amp  *= gain;
        freq *= lacunarity;
    }
    return norm > 0.0 ? sum / norm : 0.0;
}

// Colour (linear sRGB) of a star whose spectral type is drawn at random
// according to the initial mass function (power law: rare hot/blue O,B,A;
// numerous cool/red K,M). u ∈ [0,1) selects the type.
Vec3 spectralColor(double u) {
    // Approximate relative frequencies (main sequence of the solar neighbourhood).
    // O/B/A/F/G/K/M cumulated - dominated by K and M.
    struct SC { double cum; Vec3 rgb; };
    static const SC table[] = {
        { 0.0003, Vec3(0.62, 0.74, 1.00) },  // O — bleu
        { 0.0100, Vec3(0.70, 0.80, 1.00) },  // B — bleu-blanc
        { 0.0700, Vec3(0.86, 0.91, 1.00) },  // A — blanc
        { 0.1700, Vec3(1.00, 0.98, 0.92) },  // F — blanc-jaune
        { 0.2900, Vec3(1.00, 0.95, 0.80) },  // G — jaune (Soleil)
        { 0.5000, Vec3(1.00, 0.84, 0.62) },  // K — orange
        { 1.0000, Vec3(1.00, 0.70, 0.50) },  // M — rouge
    };
    for (const SC& s : table) if (u < s.cum) return s.rgb;
    return table[6].rgb;
}

}  // namespace

Renderer::Renderer(const Config& cfg)
    : cfg_(cfg), bh_(cfg.M, cfg.M * cfg.spin), camera_(cfg, bh_) {
    isco_  = bh_.iscoPrograde();
    rPlus_ = bh_.horizonOuter();
    rObs_  = cfg.cameraDistance;
    obsLapse_ = camera_.observerLapse();   // ZAMO tetrad of the camera (finite distance)
    obsOmega_ = camera_.observerOmega();
    animTime_    = cfg_.time;              // initial animation state (still image)
    animAzimuth_ = cfg_.cameraAzimuth;

    // Normalisation of the Page-Thorne flux profile (peak over [ISCO, edge]) and
    // peak radius (reference for the angular rotation speed of the texture).
    diskShapeMax_ = 1e-30;
    diskPeakR_ = isco_ * 1.5;
    const int N = 4000;
    for (int k = 0; k <= N; ++k) {
        const double r = isco_ * 1.0001 + (cfg_.diskOuter - isco_ * 1.0001) * k / N;
        const double f = bh_.pageThorneFlux(r);
        if (f > diskShapeMax_) { diskShapeMax_ = f; diskPeakR_ = r; }
    }

    // Temperature -> physical linear sRGB colour table (Planck law integrated
    // against the CIE 1931 CMFs). We normalise by the luminance Y of the black
    // body at the peak temperature of the disc: a pixel at the peak (g = 1)
    // therefore has Y = 1, hotter zones (Doppler beaming) exceed 1 -> HDR
    // handled by ACES.
    const int NL = 2048;
    lutInvStep_ = NL / (lutTmax_ - lutTmin_);
    const Vec3 xyzRef = planckXYZ(cfg_.diskTempScaleK);
    const double invYref = (xyzRef.y > 1e-30) ? (1.0 / xyzRef.y) : 1.0;
    tempLUT_.resize(NL + 1);
    for (int k = 0; k <= NL; ++k) {
        const double T = lutTmin_ + (lutTmax_ - lutTmin_) * k / NL;
        Vec3 rgb = xyzToLinSRGB(planckXYZ(T) * invYref);
        rgb.x = std::max(0.0, rgb.x);            // out-of-gamut clamp (saturated colours)
        rgb.y = std::max(0.0, rgb.y);
        rgb.z = std::max(0.0, rgb.z);
        tempLUT_[k] = rgb;
    }

    // Optional loading of an equirectangular star map (24-bit BMP).
    // Decoded into linear sRGB (inverse gamma 2.2) to stay consistent with the
    // HDR pipeline; failing that, we fall back on the procedural star field.
    if (!cfg_.starTexturePath.empty()) {
        std::ifstream f(cfg_.starTexturePath, std::ios::binary);
        if (f) {
            uint8_t hdr[54];
            f.read(reinterpret_cast<char*>(hdr), 54);
            if (f && hdr[0] == 'B' && hdr[1] == 'M') {
                auto u32 = [&](int o) {
                    return static_cast<uint32_t>(hdr[o]) | (static_cast<uint32_t>(hdr[o+1]) << 8)
                         | (static_cast<uint32_t>(hdr[o+2]) << 16) | (static_cast<uint32_t>(hdr[o+3]) << 24);
                };
                const uint32_t off = u32(10);
                const int w = static_cast<int>(u32(18));
                const int h = static_cast<int>(u32(22));
                const uint16_t bpp = static_cast<uint16_t>(hdr[28] | (hdr[29] << 8));
                if (w > 0 && h > 0 && bpp == 24) {
                    f.seekg(off, std::ios::beg);
                    const int rowSize = (w * 3 + 3) & ~3;
                    std::vector<uint8_t> row(rowSize);
                    skyTex_.assign(static_cast<size_t>(w) * h * 3, 0.0f);
                    skyW_ = w; skyH_ = h;
                    for (int j = 0; j < h; ++j) {
                        f.read(reinterpret_cast<char*>(row.data()), rowSize);
                        if (!f) { skyTex_.clear(); skyW_ = skyH_ = 0; break; }
                        const int jj = h - 1 - j;             // BMP : bas -> haut
                        for (int i = 0; i < w; ++i) {
                            const double b = row[i*3+0] / 255.0;
                            const double g = row[i*3+1] / 255.0;
                            const double r = row[i*3+2] / 255.0;
                            const size_t idx = (static_cast<size_t>(jj) * w + i) * 3;
                            skyTex_[idx+0] = static_cast<float>(std::pow(r, 2.2));
                            skyTex_[idx+1] = static_cast<float>(std::pow(g, 2.2));
                            skyTex_[idx+2] = static_cast<float>(std::pow(b, 2.2));
                        }
                    }
                    skyLoaded_ = !skyTex_.empty();
                }
            }
        }
        if (!skyLoaded_)
            std::fprintf(stderr, "  [sky] texture '%s' unreadable -> procedural stars\n",
                         cfg_.starTexturePath.c_str());
    }
}

Vec3 Renderer::planckColor(double T) const {
    const double t = std::clamp(T, lutTmin_, lutTmax_);
    const double f = (t - lutTmin_) * lutInvStep_;
    int k = static_cast<int>(f);
    const int last = static_cast<int>(tempLUT_.size()) - 1;
    if (k >= last) return tempLUT_[last];
    if (k < 0)     k = 0;
    return lerp(tempLUT_[k], tempLUT_[k + 1], f - k);
}

// Plasma modulation at the equatorial point (r, φ). The pattern co-rotates at
// the relativistic Keplerian angular speed Ω(r) = √M/(r^{3/2}+a√M): we
// evaluate it in the co-moving frame φ_co = φ - Ω(r)·t. Combines a 3D fBm
// turbulence (filaments) and logarithmic spiral arms. Returns a factor >= 0
// with expectation ~1 (1 = the original homogeneous disc).
double Renderer::diskTexture(double r, double phi) const {
    const double Omega = bh_.orbitalOmega(r);
    const double phiCo = phi - Omega * animTime_;

    // Co-moving Cartesian coordinates (automatic continuity in φ). The
    // differential shear (Ω depends on r) naturally stretches the filaments
    // into arcs: a spiral structure emerging from the Novikov-Thorne disc.
    const double fr = cfg_.diskNoiseFreq;
    const double nx = r * std::cos(phiCo) * fr;
    const double ny = r * std::sin(phiCo) * fr;
    // Radial strata + temporal drift (filaments that form/dissipate, beyond
    // the mere rigid co-rotation).
    const double nz = std::log(std::max(r, 1e-3)) * 1.3 + cfg_.diskNoiseEvolution * animTime_;

    double turb = fbm(nx, ny, nz, cfg_.diskNoiseOctaves,
                      cfg_.diskNoiseLacunarity, cfg_.diskNoiseGain);   // ~[-1,1]
    turb = std::pow(std::fabs(turb), 0.7) * (turb < 0.0 ? -1.0 : 1.0); // contraste des filaments

    // Bras spiraux logarithmiques : r = r0 e^{(φ_co)/pitch}  ->  motif en
    // cos(m φ_co - (m/pitch) ln r).
    double arms = 0.0;
    if (cfg_.diskSpiralArms > 0) {
        const double s = std::cos(cfg_.diskSpiralArms * phiCo
                                  - (cfg_.diskSpiralArms / cfg_.diskSpiralPitch) * std::log(std::max(r, 1e-3)));
        arms = cfg_.diskSpiralStrength * (0.5 * (s + 1.0) - 0.5);   // ∈ [-strength/2, +strength/2]
    }

    const double f = 1.0 + cfg_.diskNoiseStrength * turb + arms;
    return std::max(0.05, f);   // never fully black (floor of tenuous plasma)
}

// Volumetric density of the disc: a geometrically thick torus (and no longer
// an infinitely thin plane). Radial envelope (rise at the ISCO, cut-off at the
// edge) × Gaussian vertical profile of half-thickness H(r) = 0.05 r
// (H/r = 5%, the standard order of magnitude of a relativistic thin disc) ×
// turbulence/spiral arms (diskTexture, reused as such as a density factor -
// it is the plasma density that varies, not the temperature).
double Renderer::diskDensity(double r, double sinTheta, double cosTheta, double phi) const {
    (void)sinTheta;
    if (r <= isco_ || r >= cfg_.diskOuter) return 0.0;

    const double H = cfg_.diskScaleHeightRatio * r;
    const double z = r * cosTheta;
    const double vert = std::exp(-(z * z) / (2.0 * H * H));

    const double inner = std::clamp((r - isco_) / (0.5 * isco_), 0.0, 1.0);
    const double outer = std::clamp((cfg_.diskOuter - r) / 4.0, 0.0, 1.0);
    const double rad = inner * outer * std::sqrt(isco_ / r);

    return vert * rad * diskTexture(r, phi);
}

// Procedural backend of the PlasmaState interface (see Plasma.hpp). Pure
// plumbing: rho takes diskDensity() as such (same validity threshold 1e-4 as
// the former inline test in traceRay), zero new physics.
//
// The four-velocity u^mu is that of an exact equatorial circular Keplerian
// orbit (Ω(r) and u^t already computed elsewhere in Metric.cpp, used here as
// such - not a new approximation). The B field, on the other hand, is a TOY
// (toroidal, aligned with the flow, arbitrary magnitude): no real GRMHD
// backend feeds it yet, so B4 is not used by the current rendering pipeline
// (reserved for steps 3-4: synchrotron coefficients / polarisation, see
// docs/SESSION_LOG_AND_ROADMAP.md).
PlasmaState Renderer::sampleProceduralPlasma(double r, double sinTheta, double cosTheta, double phi) const {
    PlasmaState ps;
    ps.rho = diskDensity(r, sinTheta, cosTheta, phi);
    ps.valid = ps.rho > 1e-4;
    if (!ps.valid) return ps;

    const double Omega = bh_.orbitalOmega(r);
    const double ut = bh_.orbitalUt(r);
    ps.u4[0] = ut;
    ps.u4[1] = 0.0;
    ps.u4[2] = 0.0;
    ps.u4[3] = Omega * ut;

    ps.B4[0] = 0.0;
    ps.B4[1] = 0.0;
    ps.B4[2] = 0.0;
    ps.B4[3] = Omega * ut;   // toy field, same direction as the flow

    ps.Theta_e = 0.0;        // not populated before step 2 (R-beta prescription)

    return ps;
}

// Source function of the radiative transfer: Page-Thorne black body at the
// perceived temperature T_obs = g·T_em. The bolometric beaming
// (Stefan-Boltzmann L ∝ T_obs⁴, relativistic invariance of I_ν/ν³) is ALREADY
// carried by the planckColor LUT (Planck integral, which grows as ~T⁴): do
// NOT multiply by an extra g⁴ here (bug fixed - the initial version, copied
// from the explicit factor of the CUDA kernel which uses an uncalibrated RGB
// Planck, counted the beaming twice and saturated everything to white).
Vec3 Renderer::diskSource(double r, double Lz, double& gOut) const {
    const double rel = std::clamp(bh_.pageThorneFlux(r) / diskShapeMax_, 0.0, 1.0);
    const double Tem = cfg_.diskTempScaleK * std::pow(rel, 0.25);

    double g = bh_.diskRedshift(r, Lz, obsLapse_, obsOmega_);
    g = std::clamp(g, 0.02, 8.0);                       // garde-fou (faisceau tangent)
    gOut = g;

    return planckColor(g * Tem) * (kDiskGain * cfg_.diskExposure);
}

// Kerr pseudo-Cartesian position (oblate spheroidal): serves only to measure
// the geometric length ds of a ray segment for the radiative transfer (optical
// depth dτ = χ ds); it does not alter the geodesic in BL.
static Vec3 kerrCartesian(double r, double sinTheta, double cosTheta, double phi, double a) {
    const double R = std::sqrt(r * r + a * a);
    return Vec3(R * sinTheta * std::cos(phi), R * sinTheta * std::sin(phi), r * cosTheta);
}

// Sky colour for the escape direction d̂ (already rotated by the camera
// azimuth). Samples the equirectangular texture if loaded, otherwise generates
// a procedural power-law star field (spectral types O..M). In both cases the
// gravitational distortion (Einstein ring) is preserved, because d̂ is the
// direction actually integrated along the geodesic.
Vec3 Renderer::skyColor(const Vec3& d) const {
    const double phi   = std::atan2(d.y, d.x);
    const double theta = std::acos(std::clamp(d.z, -1.0, 1.0));

    if (skyLoaded_) {
        double u = phi / (2.0 * kPi) + 0.5;            // [0,1)
        u -= std::floor(u);
        const double v = std::clamp(theta / kPi, 0.0, 1.0);
        const int ix = std::min(skyW_ - 1, static_cast<int>(u * skyW_));
        const int iy = std::min(skyH_ - 1, static_cast<int>(v * skyH_));
        const size_t idx = (static_cast<size_t>(iy) * skyW_ + ix) * 3;
        return Vec3(skyTex_[idx+0], skyTex_[idx+1], skyTex_[idx+2]);
    }

    // Tenuous galactic background (dark blue gradient with latitude).
    const double t = 0.5 * (d.z + 1.0);
    Vec3 col = lerp(Vec3(0.018, 0.020, 0.030), Vec3(0.002, 0.002, 0.010), t);

    // Angular cells: at most one star per cell, magnitude drawn from a power
    // law (m = u^p: many dull ones, a few very bright).
    const double cell = 0.045;
    const int cu = static_cast<int>(std::floor(phi / cell));
    const int cv = static_cast<int>(std::floor(theta / cell));

    if (hash2(cu, cv) < cfg_.starDensity) {
        const double bx = hash2(cu * 7 + 1, cv * 3 + 5);
        const double by = hash2(cu * 13 + 2, cv * 17 + 9);
        const double du = phi   - (cu + bx) * cell;
        const double dv = theta - (cv + by) * cell;
        const double sigma = 0.005;
        const double inten = std::exp(-(du * du + dv * dv) / (2.0 * sigma * sigma));
        // Power law of brightness (high exponent -> tail of bright ones).
        const double mag = std::pow(hash2(cu * 5 + 3, cv * 11 + 7), 7.0);
        const double bright = (0.25 + 6.0 * mag) * inten * cfg_.starBrightness;
        const Vec3 sc = spectralColor(hash2(cu + 99, cv - 13));
        col += sc * bright;
    }
    return col;
}

// Backward tracing of a ray: RKF45 geodesic integration (unchanged) + at each
// accepted step that crosses the torus of the disc, radiative transfer
// dI/dλ = j - χI solved over the segment (front-to-back composition). The
// photon CROSSES the volume without stopping at the first contact: we
// accumulate the emission until optical saturation (trans -> 0) or exit from
// the scene. Replaces the former infinitely thin disc model (a single crossing
// of the equatorial plane) with a geometrically thick torus, consistent with
// the expected "luminous gas" look rather than a flatly painted ring.
Renderer::Sample Renderer::traceRay(const Photon& photon) const {
    State y = photon.state;
    const Constants c = photon.constants;
    const double K0 = c.K;
    const double a  = bh_.spin();

    auto f = [this, &c](const State& s) { return geodesicRHS(s, bh_, c); };

    StepControl ctl;
    ctl.hMin = cfg_.stepMin;
    ctl.hMax = cfg_.stepMax;

    const double rStop = rPlus_ * (1.0 + cfg_.horizonMargin);
    const double atol = cfg_.tolerance, rtol = cfg_.tolerance;
    const double kAbs = cfg_.diskOpacity;               // χ = kAbs · density
    const double marchStep = 0.05;                      // maximum λ step imposed inside the volume

    double h = cfg_.stepInitial;
    double maxDrift = 0.0;
    bool hitDisk = false, fellIn = false, escaped = false;

    // Accumulateurs du transfert radiatif (front-to-back).
    Vec3 Iacc(0.0, 0.0, 0.0);
    double trans = 1.0;                                 // transmittance restante exp(-τ)
    double gRecord = 0.0, bestWeight = 0.0;

    for (int step = 0; step < cfg_.maxSteps; ++step) {
        const double r = y.r;
        // Step bounded by the distance to the horizon: fine near r+, wide far away.
        double hMaxEff = std::clamp(0.3 * (r - rPlus_), cfg_.stepMin, cfg_.stepMax);
        // Refinement of the step in the thin layer of the disc (small |cosθ|) in
        // order to sample the Gaussian vertical profile properly.
        if (cfg_.diskEnabled && r >= isco_ && r <= cfg_.diskOuter && std::fabs(std::cos(y.theta)) < 0.15)
            hMaxEff = std::min(hMaxEff, marchStep);
        if (h > hMaxEff) h = hMaxEff;

        const RKF45Result res = rkf45Step(y, h, f);
        bool accept;
        const double errNorm = scaledErrorNorm(res.err, y, atol, rtol);
        const double factor = proposeStepFactor(errNorm, accept, ctl);

        if (!accept && h > cfg_.stepMin) {
            h = std::clamp(h * factor, cfg_.stepMin, hMaxEff);
            continue;                                  // step rejected: we refine
        }

        const State yNew = res.y;

        // --- Volumetric sample at the middle of the segment ---
        if (cfg_.diskEnabled && trans > 0.003) {
            const double rm  = 0.5 * (y.r + yNew.r);
            const double thm = 0.5 * (y.theta + yNew.theta);
            const double phm = 0.5 * (y.phi + yNew.phi);
            const double sinM = std::max(std::sin(thm), 1e-6), cosM = std::cos(thm);
            const PlasmaState ps = sampleProceduralPlasma(rm, sinM, cosM, phm);

            if (ps.valid) {
                const double dens = ps.rho;
                // Geometric length of the segment (Kerr pseudo-Cartesian).
                const Vec3 p0 = kerrCartesian(y.r,    std::max(std::sin(y.theta), 1e-6),    std::cos(y.theta),    y.phi,    a);
                const Vec3 p1 = kerrCartesian(yNew.r, std::max(std::sin(yNew.theta), 1e-6), std::cos(yNew.theta), yNew.phi, a);
                const double ds = (p1 - p0).norm();

                double g = 0.0;
                const Vec3 S = diskSource(rm, c.Lz, g);   // fonction source j/χ

                // Transfert radiatif : I += trans·S·(1-e^{-dτ}) ; trans·= e^{-dτ}.
                const double dtau = kAbs * dens * ds;
                const double wgt  = trans * (1.0 - std::exp(-dtau));
                Iacc += S * wgt;
                trans *= std::exp(-dtau);

                if (wgt > bestWeight) { bestWeight = wgt; gRecord = g; }
                hitDisk = true;
            }
        }

        // Check of the Carter constant on the new state.
        const double drift = std::fabs(carterK(yNew, bh_, c) - K0) / (std::fabs(K0) + 1e-12);
        maxDrift = std::max(maxDrift, drift);

        y = yNew;
        h = std::clamp(h * factor, cfg_.stepMin, hMaxEff);

        if (trans < 0.003)              { break; }                 // volume optically saturated
        if (y.r <= rStop)               { fellIn  = true; break; }
        if (y.r >= rObs_ && y.pr > 0.0) { escaped = true; break; }
    }

    Sample s;
    s.carterDrift = maxDrift;
    s.g = gRecord;
    s.hit = hitDisk ? Hit::Disk : (fellIn ? Hit::Horizon : Hit::Background);

    Vec3 bg(0.0, 0.0, 0.0);
    if (escaped && trans > 0.0) {
        // Camera azimuth: ZAMO orbit simulated by a rigid rotation of the sky
        // about the spin axis (axisymmetry of Kerr).
        const double phiSky = y.phi + animAzimuth_;
        const double st = std::sin(y.theta), ct = std::cos(y.theta);
        const Vec3 dir(st * std::cos(phiSky), st * std::sin(phiSky), ct);
        bg = skyColor(dir);
    }
    s.color = Iacc + bg * trans;   // residual sky behind the volume, attenuated
    return s;
}

RenderResult Renderer::render() const {
    const int W = cfg_.width, H = cfg_.height;
    RenderResult out;
    out.width = W; out.height = H;
    out.image = Image(W, H);
    out.redshift.assign(static_cast<size_t>(W) * H, 0.0);
    out.hitType.assign(static_cast<size_t>(W) * H, 0);
    out.carterDrift.assign(static_cast<size_t>(W) * H, 0.0);

    const int S = std::max(1, cfg_.samples);
    const double invSS = 1.0 / static_cast<double>(S * S);
    int rowsDone = 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int j = 0; j < H; ++j) {
        for (int i = 0; i < W; ++i) {
            Vec3 color(0.0, 0.0, 0.0);
            Sample center;
            bool haveCenter = false;
            for (int sj = 0; sj < S; ++sj) {
                for (int si = 0; si < S; ++si) {
                    const double ox = (si + 0.5) / S;
                    const double oy = (sj + 0.5) / S;
                    const Sample s = traceRay(camera_.generateRay(i, j, ox, oy));
                    color += s.color;
                    if (!haveCenter) { center = s; haveCenter = true; }
                }
            }
            color = color * (invSS * cfg_.exposure);
            out.image.setPixel(i, j, color.x, color.y, color.z);
            const size_t idx = static_cast<size_t>(j) * W + i;
            out.redshift[idx]    = center.g;
            out.hitType[idx]     = static_cast<int>(center.hit);
            out.carterDrift[idx] = center.carterDrift;
        }

        int done;
#ifdef _OPENMP
#pragma omp critical
#endif
        { ++rowsDone; done = rowsDone; }

        const int stepRows = std::max(1, H / 20);
        if (done % stepRows == 0 || done == H) {
            std::fprintf(stderr, "\r  rendu : %3d %%", static_cast<int>(100.0 * done / H));
            std::fflush(stderr);
        }
    }
    std::fprintf(stderr, "\n");

    // Instrumental response (PSF): applied on the linear HDR, before any tone
    // mapping (see Config::glow* - energy-conserving convolution).

    if (cfg_.glowEnabled)
        out.image.applyPointSpreadFunction(cfg_.glowRadiusFrac, cfg_.glowStrength);

    for (double d : out.carterDrift) out.maxCarterDrift = std::max(out.maxCarterDrift, d);
    return out;
}

}  // namespace bhsim
