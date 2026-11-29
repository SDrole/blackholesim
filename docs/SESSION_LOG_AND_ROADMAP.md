# blackholesim - Session log and roadmap

> **SCOPE WIDENED on 2026-08-25** - the active roadmap is
> now **`docs/ROADMAP_5_AXES.md`** (5 explicit axes + in-house GRMHD
> solver). The present document remains the reference for the session
> history and for the polarisation/ingestion architecture audit, but its
> prioritised plan in section 2 is **replaced** by that of ROADMAP_5_AXES.md.
> Notable change: the GRMHD item is no longer "ingestion only" but
> "in-house solver + ingestion as an exchange format and a validation
> reference".

Continuity document: to be re-read at the start of the next session in order to
resume the project without losing context. Covers (1) what was done, (2) the
architecture audit for what comes next (polarisation + GRMHD), (3) the current
state.

---

## 1. What was done in this session

### Toolchain setup (local machine, Windows, no NVIDIA GPU)
- Visual Studio 2026 Build Tools + CMake + Ninja installed through winget.
- Quirk discovered: `vcvars64.bat` only works if `vswhere.exe`
  (`...\Microsoft Visual Studio\Installer`) is already on the PATH before the call.
  Encoded in `build_release.bat` at the root.
- `/arch:AVX2` added (modest gain, ~7%, the CPU rendering is hard to
  vectorise automatically - many branches per ray).

### Rewrite of the CPU disc (Renderer.cpp)
- Old model: infinitely thin flat disc (a single crossing of the equatorial
  plane). Replaced by a **volumetric torus** with front-to-back radiative
  transfer (vertical Gaussian density H(r)=0.05r with adjustable H/r,
  integration `dI = trans.S.(1-e^-dtau)`).
- **Bug found and fixed**: `diskSource()` applied an explicit `g^4` factor
  IN ADDITION to the one already carried natively by the Planck integral
  (`planckColor`, which grows as ~T⁴ through Stefan-Boltzmann) → double
  counting of the relativistic beaming, saturation to white, texture drowned.
  Fix: removal of the explicit g⁴ on the CPU side (the Planck x CIE LUT
  already carries it).
- Addition of a PSF/glow (Gaussian convolution with weighted mixing, energy
  conserved - not an arbitrary "cinema" bloom): `Image::applyPointSpreadFunction`.

### GPU deployment (RunPod, A100 SXM, ~1.59 $/h)
- Repository pushed to a private GitHub remote - the history of an older
  push (June 2026) preserved on the local branch `old-remote-history`.
- Dedicated SSH deploy key (read-only, a single repository) registered through
  `gh api repos/.../keys`.
- `CMakeLists.txt`: `CUDA_ARCHITECTURES` corrected from `89` (RTX 4090) to `80` (A100).
- **RunPod pitfall discovered**: their SSH gateway (`ssh.runpod.io`) requires a
  PTY (`-tt`), which pollutes any binary data stream with
  `ESC[?2004h/l` escape sequences (bracketed paste mode) injected in the middle
  of the stream - including inside a single `base64 -w0` "line".
  Reliable file transfer solution: redirect the SSH output to a
  local file, isolate the payload line by length, then
  `sed -E 's/\x1b\[[0-9;?]*[a-zA-Z]//g' | tr -dc 'A-Za-z0-9+/='` before
  `base64 -d`. Works up to at least the 33 MB tested (raw UHD BMPs).
- `setup_a100.sh` at the root: one-shot script (deps + build + test render).

### Three CUDA features added (`src/cuda/Renderer.cu`)
1. **Anisotropic MHD turbulence** (`dev_mhdDensityFactor`, `dev_shearAspect`):
   noise stretched azimuthally by real Keplerian shear
   S(r)=1.5 Ω(r) - aspect ratio √(1+(S τ)²) (a physical result of the
   deformation tensor of a simple shear, not an ad hoc factor). Transverse
   coherence through the poloidal flux label ψ(r) proportional to r^0.75.
2. **Multi-band radiative transfer** (`dev_opacitySpectrum`): vectorial RGB
   transmittance (chromatic opacity per channel, adjustable spectral index),
   instead of a grey scalar shared between the 3 channels.
3. **High-order photon rings n>=2,3**: refined step corridor throughout
   the photon sphere (not only the plane of the disc), dedicated GPU step
   budget (`gpuMaxSteps`), and **adaptive supersampling** in
   the kernel (detection of a background/disc/horizon edge → targeted
   extra rays). Premature termination bug fixed (a quasi-critical ray that
   exhausted its step budget was wrongly classified as "black background").

### Critical bug found on the first real A100 test
The CUDA colour pipeline (`dev_planckB`/`dev_planckRGB`) had **never been
calibrated in luminance** - unlike the CPU LUT (normalised to Y=1 at the peak),
it returned values ~40x too small at a typical disc temperature
(~7000 K), underexposing the whole GPU rendering. Fix: `p.planckNorm`, calibrated
on the host side so that `B(546nm, diskTempScaleK) = 1`, the same convention as the
CPU. Found and fixed in real conditions (first GPU rendering too dark),
not beforehand - lesson: the CUDA port had never been tested for lack of an
available GPU before this session.

### Quality settings pushed to the maximum (Config.hpp)
`gpuMaxSteps` 600k→1.5M, `photonRingStep` 0.01→0.005, `ringSupersample` 4→8,
`diskShearWindup` 2.5→4.0, `diskOpacitySpectralIndex` 1.5→2.0.

### Deliverables produced
- 3 UHD images (3840x2160, AA=4): spin 0 (Schwarzschild), 0.9, 0.998
  (near-extremal) - raw BMPs + JPEG previews in `output/uhd/`.
  Note: the spin=0.998 rendering is visibly darker than the other
  two - probably real (ISCO at only 1.237M from the horizon at
  1.063M, extreme gravitational redshift on the inner edge), not
  re-examined in detail, to be investigated later if needed.
- 900-frame video, 1280x720, AA=2, spin=0.9, assembled at 60 fps/15 s
  (`blackhole_60fps_15s.mp4` on the pod). Rendering finished in 11,469.6 s
  (3 h 11), Carter constant conserved (maximum drift 1.44e-7).

---

## 2. Architecture audit - next step (polarisation + GRMHD)

Full discussion carried out and settled in this session. Actionable summary:

### Decisions taken
- **Formal rejection** of the option "write our own GRMHD solver" - the
  community has already produced and validated that work (iharm3D, BHAC); an
  in-house solver would bring nothing but numerical risk for zero added value.
- **GRMHD ingestion format retained: iharm HDF5** - the de facto standard of
  the EHT ecosystem, verified: `ipole` reads it natively
  (`AFD-Illinois/ipole`, `model/iharm/model.c`), and a BHAC→iharm converter
  already exists (`AFD-Illinois/EHT-babel`). No format to
  invent.
- **Counter-intuitive but necessary work order**: the GRMHD ingestion
  module (Track B) must precede any serious validation of the
  polarisation (Track A), because comparing our "toy" B field with an
  `ipole` output based on a real GRMHD would validate nothing - the same
  physical source is needed on both sides for a comparison to be meaningful.

### Architecture retained (5 modules, split validated)
```
1. Geometry/geodesics          -> ALREADY EXISTS (Geodesic.cpp, Metric.cpp, Integrator.hpp)
2. Local plasma                -> NEW INTERFACE (the key point, see below)
3. Synchrotron coefficients    -> NEW, a pure function of the plasma state
4. Polarised transfer solver   -> NEW, the main technical risk
5. Observer projection         -> EXTENSION of the existing camera code
```

Central interface (the junction between Track A and Track B, to be designed
once only):
```cpp
struct PlasmaState {
    double rho;         // density (geometrised code units)
    double Theta_e;      // dimensionless electron temperature kT_e/(m_e c^2)
    double u4[4];         // fluid four-velocity (contravariant)
    double B4[4];          // magnetic field four-vector (contravariant)
    bool   valid;
};
// Two interchangeable backends (switch on an enum in CUDA, no device vtable):
//   sampleProcedural(...)     - current model (sheared fBm)
//   sampleGRMHDSnapshot(...)  - interpolation in an iharm HDF5 snapshot
```

### Minimal variables for a GRMHD snapshot (confirmed)
`RHO`, `UU` (internal energy), `U1/U2/U3` (HARM *primitive* velocity - not
directly the components of the four-velocity, the standard reconstruction is
needed), `B1/B2/B3` (primitive magnetic field, same remark) + an FMKS
grid (modified Kerr-Schild, **different** from our current Boyer-Lindquist -
an analytic transformation to implement and test explicitly).

### Technical pitfalls identified (not to be missed)
- **A naive RK4 on the polarised transfer is dangerous**, not just "less
  accurate": these equations are stiff (strong Faraday rotation is possible
  within a single step). The community uses a semi-analytic per-segment
  scheme (Moscibrodzka & Gammie 2018, reused in `ipole`) precisely
  for that reason.
- Reconstruction of the HARM primitives into real four-velocity and B field
  (a classic error in the field if taken at face value).
- Polarisation angle convention (EVPA, IAU) - a historically documented
  source of bugs in several published codes.
- Units of the B field (Gaussian vs Heaviside-Lorentz, a factor √(4 π)).

### Numerical validation target (verified, not invented)
EHT inter-code comparison paper (arXiv:2303.12004): NMSE ~ 0.01-0.02
on Stokes I/Q/U between independent validated codes, up to ~0.12 on V (V
being intrinsically noisier). **No bit-for-bit equality** - that is the
threshold the community itself uses to say "two independent codes
agree".

### Proposed versions (MVP → publication)
1. **Minimal**: real synchrotron formulas (Pandya) in Stokes I only, on
   the procedural backend (toy B field) - tests module 3 in isolation.
2. **Robust**: full I,Q,U,V polarisation with a semi-analytic solver,
   still on the procedural backend - validated by analytic cases + a
   qualitative trend against `ipole`.
3. **Publication standard**: full polarisation + a real GRMHD backend,
   direct comparison with `ipole` on the **same** input snapshot, target
   NMSE ~0.01-0.05 per Stokes parameter.

### Prioritised work plan
1. **DONE** (2026-08-25) - `PlasmaState` interface + procedural backend,
   **CPU AND CUDA**.
   - `src/Plasma.hpp` (new): POD struct shared between host and device.
   - CPU: `Renderer::sampleProceduralPlasma()`, `traceRay` routes the density
     through the interface instead of calling `diskDensity()` directly.
     Verified bit-identical (Carter drift 2.82929e-08 on the reference
     configuration 480x270/AA=1/spin=0.9). Commit `d08df5a`.
   - CUDA: `dev_sampleProceduralPlasma()`, an exact mirror of the CPU, with
     `dev_traceRay` wired to it. Commit `6c74802`. **NOT COMPILED** (no local nvcc)
     - to be built on a GPU before being trusted, in particular the
     execution space of the implicit default constructor of `PlasmaState`.
   - Both backends also populate u^μ (exact circular Keplerian orbit,
     formulas that already exist) and a TOY B4 field (toroidal, not
     used by the pipeline before steps 3-4).

   **Lesson**: the first pass had done only the CPU, leaving the
   GPU path (the one used for the real renderings) outside the interface.
   Keeping CPU and CUDA structurally parallel is not cosmetic - it is exactly
   the CPU/CUDA divergence that produced BOTH physical bugs of this
   session. To be checked systematically at every following step.
2. Synchrotron module (Pandya) in Stokes I only, on the procedural backend.
3. iharm HDF5 ingestion module + GRMHD backend (snapshot source to be
   determined at that point: the EHT theory library - bulk access not
   confirmed, to be rechecked - or running `iharm3D` ourselves on a rented
   GPU as a safety net).
4. Full polarisation (semi-analytic solver) on the GRMHD backend.
5. Comparative validation against `ipole` on a shared snapshot.

### Sources cited (verified by search in this session)
- ipole: https://github.com/AFD-Illinois/ipole (BSD-3-Clause)
- EHT polarised code comparison: https://arxiv.org/html/2303.12004
- Verification of unpolarised transfer (Gold et al. 2020):
  https://eventhorizontelescope.org/publications/verification-radiative-transfer-schemes-eht
- Pandya, Zhang, Chandra & Gammie 2016: https://iopscience.iop.org/article/10.3847/0004-637X/822/1/34
- iharm3D: https://github.com/AFD-Illinois/iharm3d
- EHT-babel (format converter): https://github.com/AFD-Illinois/EHT-babel

---

## 3. Current state / next session

- 900-frame video finished, ffmpeg 60 fps assembly running on the pod
  at the time this document was written.
- **The A100 pod is still running and costs 1.59 $/h - to be stopped as soon as
  the video is retrieved**, unless the next step (section 2) starts
  immediately afterwards.
- Next session: resume at point 1 of the prioritised work plan
  above (`PlasmaState` interface), unless a change of priority is decided
  in the meantime.
