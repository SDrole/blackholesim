#pragma once
#include <string>

namespace bhsim {

// Portable pi constant (M_PI is not guaranteed by the standard).
inline constexpr double kPi = 3.14159265358979323846;

// -----------------------------------------------------------------------------
// Parameters of the simulation.
// Geometrised units G = c = 1; the mass sets the scale (M = 1 by default).
// The spin is given in units of M: spin = a/M ∈ [0, 1) (a = angular momentum).
// -----------------------------------------------------------------------------
struct Config {
    // --- Image ---
    int width   = 1920;
    int height  = 1080;         // 16:9 Full HD
    int samples = 4;            // anti-aliasing : S x S rayons par pixel (4 -> 16 spp)
    double exposure = 0.6;      // exposition globale avant tone-mapping

    // --- Trou noir (Kerr) ---
    double M    = 1.0;          // masse
    double spin = 0.9;          // a/M  (0 = Schwarzschild, ->1 = extremal)

    // --- Camera (distant observer, image plane in impact parameters) ---
    double cameraDistance    = 1000.0;  // r_obs (grand : relations de Bardeen exactes)
    double cameraInclination = 12.0;    // angle (deg) above the equatorial plane
    double imageHalfWidth    = 26.0;    // demi-largeur du plan image (en M)

    // --- Novikov-Thorne accretion disc (equatorial plane, from ISCO to edge) ---
    bool   diskEnabled    = true;
    double diskOuter      = 22.0;       // bord externe (en M) ; bord interne = ISCO
    double diskTempScaleK = 7000.0;     // temperature (K) at the peak of the profile
    double dopplerExponent = 4.0;       // relativistic amplification (bolometric g^4)

    // --- Exposure / volumetric opacity (plasma contrast) -----------------------
    // The left flank (blueshifted, g^4 beaming) saturates to pure white if the
    // volume stays optically thin. Raising diskOpacity makes the front face
    // optically thick: the emission saturates at the source function and the
    // turbulence filaments become discernible again in the ultra-bright zone.
    double diskExposure = 0.8;          // multiplicateur d'exposition du disque (GPU)
    double diskOpacity  = 1.2;          // χ = diskOpacity · density (1 = former thin render)
    double diskScaleHeightRatio = 0.025; // H(r)/r: geometric half-thickness of the torus

    // --- Chromatic opacity (synchrotron self-absorption, GPU) ------------------
    // A thermal synchrotron plasma does not absorb light in a grey way:
    // self-absorption depends on frequency (stronger towards the blue in the
    // optically thick regime). Simplified approximation with a single spectral
    // index: χ_λ = χ0 · (λref/λ)^diskOpacitySpectralIndex, λref = 546 nm
    // (green). 0 = grey opacity (previous behaviour); the transmittance
    // becomes an RGB vector, not a scalar (true multi-band radiative transfer).
    double diskOpacitySpectralIndex = 2.0;

    // --- Anisotropic MHD turbulence (Keplerian shear, GPU) ---------------------
    // A plasma filament frozen into the magnetic field (Alfven's theorem) is
    // stretched by the differential Keplerian shear S(r) = (3/2)Ω(r): the
    // deformation gradient tensor of a simple shear gives an aspect ratio
    // √(1+(Sτ)²) between the long axis (along the flow, ê_φ) and the short
    // axis (ê_r) after a time τ - it is this physical law, not an ad hoc
    // factor, that drives the azimuthal elongation of the filaments. The
    // transverse coherence is labelled by a poloidal flux label
    // ψ(r) ∝ r^diskFluxPower (the standard form of a weak field threading an
    // accretion torus, see the Fishbone-Moncrief / De Villiers-Hawley tori).
    double diskShearWindup = 4.0;       // pre-existing shear "age" (orbital turns at the peak)
    double diskShearGain   = 1.0;       // strength of the shear -> anisotropy coupling
    double diskFluxPower   = 0.75;      // exponent of the poloidal flux label ψ(r) ∝ r^diskFluxPower

    // --- Plasma texture of the disc (relativistic 3D Perlin noise) -------------
    // The homogeneous disc is modulated by a fractal turbulence (fBm) coupled
    // to the radius r and the angle φ, co-rotated at the relativistic
    // Keplerian speed Ω(r) = √M/(r^{3/2}+a√M) as a function of time t:
    // filaments, spiral arms.
    double diskNoiseStrength = 0.85;    // amplitude de modulation (0 = disque lisse)
    double diskNoiseFreq     = 0.55;    // base spatial frequency of the noise (1/M)
    int    diskNoiseOctaves  = 5;       // fBm octaves (detail of the filaments)
    double diskNoiseLacunarity = 2.15;  // frequency factor between octaves
    double diskNoiseGain     = 0.55;    // amplitude decay between octaves
    int    diskSpiralArms    = 2;       // number of spiral arms (0 = none)
    double diskSpiralPitch   = 2.6;     // serrage logarithmique des bras
    double diskSpiralStrength = 0.45;   // contraste des bras spiraux
    // Time evolution of the noise field (on top of the rigid co-rotation):
    // shifts the fractal phase from frame to frame for a "living" turbulence
    // (filaments that form and dissipate), not merely a rotating one.
    double diskNoiseEvolution = 0.015;  // evolution speed of the noise (per unit of time M)

    // --- Instrumental response (point spread function / PSF) -------------------
    // No real optical system has a Dirac delta PSF: diffraction on a finite
    // aperture and scattering always spread a point source a little (that is
    // why a real photograph of a star, or an EHT/NASA image, shows a halo
    // around very bright zones). We convolve the linear HDR image with a
    // Gaussian kernel BEFORE any tone mapping, and the blend is weighted
    // (weight < 1) so the total energy is conserved - not an arbitrary
    // addition of light in the "cinema" post-processing style.
    bool   glowEnabled    = true;
    double glowRadiusFrac = 0.006;  // standard deviation of the kernel, as a fraction of the image width
    double glowStrength   = 0.12;   // weight of the halo in the blend (0 = disabled, 1 = all blur)

    // --- Background star field -------------------------------------------------
    // If starTexturePath points to an equirectangular 24-bit BMP, it is sampled
    // as the celestial sphere (gravitationally lensed). Otherwise a procedural
    // power-law generator (spectral types O..M) replaces it.
    std::string starTexturePath = "";   // "" = procedural stars (power law)
    double starDensity   = 0.10;        // probability of a star per sky cell
    double starBrightness = 1.0;        // global gain of the star field

    // --- Animation (frame-by-frame video sequence) -----------------------------
    double time         = 0.0;          // phase temporelle (rotation du disque), en M
    double cameraAzimuth = 0.0;         // azimuth of the camera on its ZAMO orbit (rad)
    bool   animate      = false;        // animation mode (driven from the CLI)
    int    animFrames   = 120;          // number of images in the sequence
    double animCameraOrbitDeg = 24.0;   // amplitude of the azimuthal motion over the sequence
    double animDiskTurns = 1.0;         // Keplerian turns of the disc (at the peak radius) over the sequence

    // --- Geodesic integration (adaptive RKF45, canonical Hamiltonian) ---
    double tolerance    = 1e-10;  // tolerances atol = rtol of the step controller (Carter < 1e-6 everywhere)
    double stepInitial  = 1.0;
    double stepMax      = 50.0;   // ceiling on the step (the step is also bounded by ~0.3(r-r+))
    double stepMin      = 1e-6;
    int    maxSteps     = 200000;
    double horizonMargin = 1e-3;  // stop at r+ * (1 + margin)  (avoids Δ -> 0)

    // --- High-order photon rings n>=2,3 (GPU) ----------------------------------
    // A near-critical impact ray makes several turns around the photon sphere
    // before escaping or falling in: it needs (1) a step budget markedly
    // larger than normal (otherwise premature termination - the ray is wrongly
    // classified as "black background" instead of being resolved), (2) a
    // refined integration step throughout the WHOLE corridor of the photon
    // sphere (not only in the plane of the disc) in order to resolve the
    // winding Δφ properly, and (3) a suitable supersampling: the subrings
    // occupy an exponentially thin band of impact parameter (a factor
    // ~e^{-2π} per additional turn, see Gralla & Lupsasca 2020), which a
    // regular SxS grid almost always misses - we detect the pixels straddling
    // a boundary (background/horizon/disc) and supersample those specifically.
    int    gpuMaxSteps        = 1500000; // step budget dedicated to the GPU render (adaptive RKF45)
    double photonRingRadius   = 6.0;     // radius (M) of the refined corridor; covers r_ph for a/M∈[0,1)
    double photonRingStep     = 0.005;   // maximum step imposed inside this corridor
    int    ringSupersample    = 8;       // additional supersampling (ES×ES) on the edge pixels

    // --- Check of the Carter constant ---
    double carterTolerance = 1e-6;  // maximum admissible drift of K along the ray


    // --- Sortie ---
    std::string outputDir = "output";
    bool writeImage    = true;
    bool writeMatrices = true;
};

}  // namespace bhsim
