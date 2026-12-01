# Contributing to BlackHoleSim

Thank you for considering a contribution. BlackHoleSim is a small research
code: a Kerr ray tracer (`src/`) and an in-house 2D axisymmetric GRMHD solver
(`grmhd/`). Contributions of every size are welcome, from a typo in the docs to
a new Riemann solver, and so are careful questions about the physics.

Before writing code for anything larger than a small fix, please **open an
issue first** so the approach can be discussed. Issues labelled
`good first issue` are a good place to start.

## Building

You need a C++17 compiler and CMake ≥ 3.18. OpenMP is strongly recommended.
HDF5 and CUDA are optional and detected automatically.

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Ninja is not required; drop `-G Ninja` to use your platform's default
generator.

| Dependency | Status | Notes |
|---|---|---|
| C++17 compiler | required | GCC, Clang and MSVC are used |
| CMake ≥ 3.18 | required | |
| OpenMP | recommended | without it everything runs serially |
| HDF5 (C library) | optional | enables the S3 serialisation tests; pass `-DHDF5_ROOT=<prefix>` if it is not found |
| CUDA toolkit | optional | GPU back end of the renderer; disable with `-DBHSIM_CUDA=OFF` |
| Python 3 with NumPy and Matplotlib | optional | oracles and plotting scripts in `grmhd/`, the Observatory in `tools/observatory/` (Tk) |

On Windows, run the commands above from a Visual Studio x64 developer prompt,
or use `build_release.bat`.

## Running the tests

```bash
ctest --test-dir build -j 2 --output-on-failure
```

The CTest suite takes a few minutes on a laptop. **It must pass before a pull
request is opened.** To run a single test:

```bash
ctest --test-dir build -R grmhd_s5_shocks --output-on-failure
```

The long convergence runs of criterion A (from about 35 minutes to about three
hours each on ten threads, depending on the grid) are **not** part of CTest.
Their exact commands are listed in
[`docs/S5_S7_VALIDATION.md`](docs/S5_S7_VALIDATION.md#reproducing). You do not
need to run them unless your change touches the S7 solver path, and in that
case please say so in the issue first.

Any change to the solver that is meant to be numerically neutral (refactoring,
parallelisation, cleanup) should be checked to give **bit-for-bit identical**
output against the previous commit, serial and OpenMP.

## Repository rules

These rules are strict, because the repository is public and its results are
meant to be checkable.

### Language

Everything committed is in **English**: code, comments, identifiers, Markdown
files, program output and commit messages. Scientific symbols (Σ, θ, ∂, ∇·B,
…) are welcome where they make a formula clearer.

### No personal information

Do not commit anything that identifies a person or a machine: API keys or
tokens, absolute local paths (`C:\Users\…`, `/home/…`), e-mail addresses, user
names, host names. Build scripts and documentation should use relative paths
or environment variables. Check your diff for this before every push.

### No outputs

Do not commit generated files: `output/`, `build/`, logs, CSV files, HDF5
snapshots, images and videos produced by a run. Figures that are part of the
documentation live in `docs/` and are added deliberately, with the command that
produced them. When in doubt, leave the file out and mention it in the pull
request.

### Physical realism first

BlackHoleSim aims at physical realism, not at pretty pictures. No method may be
added that removes realism to look better or to run faster without saying so:
no artificial glow, no tuned colour grading, no hidden smoothing. Every
numerical device (floors, ceilings, limiters, dissipation) must be **measured
and minimised**, and its activity must be counted and reported, as the existing
floor and repair counters are. If a change trades accuracy for speed, the trade
has to be measured and documented.

### Declared reading rules

Validation measurements follow a pre-registration discipline. **Before a
validation run is launched, its reading rule is written down and committed**:
what will be measured, on which grid, the guards that void the run (for
example the `∇·B` bound, the conservation residuals, floor activity in the
core) and how each possible outcome will be read. Only then is the run
launched, and the result is read strictly by that rule, even when it is
disappointing. The `D1`–`D8` sections of
[`docs/S5_S7_VALIDATION.md`](docs/S5_S7_VALIDATION.md) are worked examples.

A run that a guard voids is recorded as void, and its numbers are not read.

### Errata, not rewrites

Published results are not silently edited. When a claim in the documentation
turns out to be wrong, add a **dated erratum** (`E1 — 1 December 2026. …`) to
the Errata section of the document concerned, stating what was claimed, where,
what is correct and how it was found. The original text stays, so the history
of the reasoning stays readable.

## Commits and pull requests

- Commit messages are in English, in the present tense, prefixed with the area
  they touch, for example `S7: reports where the per-cell divergence peaks` or
  `Observatory: displays the build directory relative to the repository root`.
- Keep a pull request to one topic. Describe what changed, how you tested it
  (which CTest tests, which longer runs) and whether outputs are bit-for-bit
  identical.
- Do not reformat files you are not otherwise changing.

## Licence

BlackHoleSim is released under the [BSD 3-Clause License](LICENSE). By
submitting a contribution you agree that it is licensed under the same terms.

If you adapt code from another project, check that its licence is compatible
and credit it in the code and in the pull request. BSD-3 or MIT code (for
example Athena++ or KHARMA) can be adapted with attribution. **GPL code (for
example BHAC) must not be copied**; reading it to understand a method is fine,
since published equations and algorithms are not covered by copyright.
