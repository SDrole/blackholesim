#pragma once
#include <vector>
#include "Config.hpp"
#include "Metric.hpp"
#include "Camera.hpp"
#include "Image.hpp"
#include "Plasma.hpp"
#include "Vec3.hpp"

namespace bhsim {

enum class Hit { Background = 0, Disk = 1, Horizon = 2 };

// Rendering result: image + scientific matrices.
struct RenderResult {
    Image image;
    std::vector<double> redshift;     // factor g on the disc; 0 otherwise
    std::vector<int>    hitType;      // see enum Hit
    std::vector<double> carterDrift;  // max relative drift of K along the ray
    double maxCarterDrift = 0.0;      // maximum drift over the whole image
    int width = 0, height = 0;
};

// -----------------------------------------------------------------------------
// Kerr rendering engine by backward geodesic tracing (canonical Hamiltonian).
// -----------------------------------------------------------------------------
class Renderer {
public:
    explicit Renderer(const Config& cfg);
    RenderResult render() const;

#ifdef BHSIM_CUDA
    // GPU rendering (CUDA): Kerr RKF45 integrator + Novikov-Thorne disc,
    // parallelised (one thread per pixel). Defined in src/cuda/Renderer.cu.
    // Produces a RenderResult identical to render() (same formulas, double precision).
    RenderResult renderGPU() const;
#endif

    // Animation state: time phase t (Keplerian rotation of the disc) and
    // azimuth of the camera on its ZAMO orbit. To be set before each render().
    void setFrame(double time, double cameraAzimuth) {
        animTime_ = time;
        animAzimuth_ = cameraAzimuth;
    }

private:
    struct Sample {
        Vec3   color;
        double g = 0.0;
        double carterDrift = 0.0;
        Hit    hit = Hit::Background;
    };

    Sample traceRay(const Photon& photon) const;

    // Plasma density (volumetric, dimensionless) at the point (r, θ, φ):
    // radial envelope (ISCO -> edge) × Gaussian vertical profile (half-thickness
    // H(r) = 0.05 r) × turbulence/spiral arms. Zero outside the disc torus.
    double diskDensity(double r, double sinTheta, double cosTheta, double phi) const;

    // Procedural backend of the PlasmaState interface (see Plasma.hpp): it
    // populates rho (= diskDensity), the circular Keplerian orbit four-velocity
    // (exact formulas already used elsewhere in the engine - no new physics)
    // and a toy B field. The single entry point that the tracing loop queries
    // - a future GRMHD backend will implement the same
    // interface without touching the rest of the pipeline.
    PlasmaState sampleProceduralPlasma(double r, double sinTheta, double cosTheta, double phi) const;

    // Radiative transfer source function in (r, Lz): Page-Thorne black body
    // at the perceived temperature g·T_em, amplified by the bolometric beaming g⁴.
    // Also returns g (spectral shift factor) through gOut, for redshift.csv.
    Vec3 diskSource(double r, double Lz, double& gOut) const;

    // Plasma modulation (fBm turbulence + spiral arms) of the disc at the point
    // (r, φ), co-rotated at the relativistic Keplerian speed at time t.
    double diskTexture(double r, double phi) const;

    // Star field for the escape direction d̂: equirectangular texture if
    // loaded, otherwise a procedural power-law field (spectral types).
    Vec3   skyColor(const Vec3& dir) const;

    // Linear sRGB colour (HDR: physical colour + luminance) of a black body at
    // temperature T, by interpolation in the Planck ⊗ CIE 1931 CMF table.
    Vec3   planckColor(double T) const;

    Config cfg_;
    Kerr   bh_;
    Camera camera_;

    // Precomputed quantities.
    double isco_ = 0.0;
    double rPlus_ = 0.0;
    double rObs_ = 0.0;
    double diskShapeMax_ = 1.0;   // normalisation of the Page-Thorne flux
    double obsLapse_ = 1.0;       // ZAMO tetrad of the camera: lapse α
    double obsOmega_ = 0.0;       // ZAMO tetrad of the camera: dragging ω

    // Temperature (K) -> physical linear sRGB colour table (Planck law
    // integrated against the CIE 1931 colour matching functions), normalised
    // to luminance Y = 1 at the peak temperature of the disc.
    std::vector<Vec3> tempLUT_;
    double lutTmin_ = 800.0, lutTmax_ = 40000.0, lutInvStep_ = 0.0;

    // Current animation state (disc rotation + camera orbit).
    double animTime_ = 0.0;
    double animAzimuth_ = 0.0;

    // Reference radius of the texture (flux peak): normalises the rotation.
    double diskPeakR_ = 6.0;

    // Equirectangular background texture (24-bit BMP), if loaded.
    std::vector<float> skyTex_;       // linear RGB, size 3*skyW_*skyH_
    int skyW_ = 0, skyH_ = 0;
    bool skyLoaded_ = false;
};

}  // namespace bhsim
