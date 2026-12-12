# Changelog

This page keeps only high-level release and migration notes.

Detailed per-release changes are maintained on GitHub Releases:

- https://github.com/SpectroscopyMadeEasy/PySME/releases
- https://github.com/SpectroscopyMadeEasy/PySME/tags

## Changelog policy

- Use GitHub Releases as the source of truth for detailed change history (v0.7.x and newer).
- Use the Git tags list for older historical versions.
- Keep this page concise, focused on major milestones and migration notes.

## v1.3.0

Two changes affect default spectra the most. See the
[release notes](https://github.com/SpectroscopyMadeEasy/PySME/releases) and
[](../features/index.md) for all of them.

- Hydrogen lines come from HLINOP, and the broadening mechanisms are convolved
  instead of added. Set `sme.h_line_profile = "legacy"` to
  [restore the earlier profiles](../advance/how-to.md#how-to-restore-the-earlier-hydrogen-line-profiles).
- The first ionization energy of Nb is corrected. Abundances from Nb I lines
  rise by roughly 0.1 to 0.15 dex for 4500 to 6500 K.

New options, off until you enable them:

- dynamical mu-spacing: `sme.mu_dynamic = True`
- spherical RT on the optical-depth scale (needs SMElib 6.13.25):
  `sme.atmo.geom = "SPH"` and `sme.atmo.depth = "TAU"`
- safe NLTE interpolation: `sme.nlte.safe_interpolation = True`
- coherent continuum scattering: `sme.continuum_scattering_mode = 2`; with NLTE
  it also needs safe interpolation and SMElib 6.13.25.

GitHub releases include native Windows x64 wheels for Python 3.12.

In your scripts:

- Set abundances with `sme.abund.A`, `.xh` or `.xm`. The older forms
  `sme.abund["X"]` and `sme["abund X"]` will be retired in a future version.
- Old `.sme` files with a Feather line list, and `.npy` and `.npz` files, need
  `SME_Structure.load(..., allow_pickle=True)`. Use it only for files you trust.
- Python 3.10 is supported in 1.3, the last series that does.

## v1.2.1 and v1.3.0rc3

- Security: loading a `.sme` file no longer runs code named in the file.
  `.npy`, `.npz` and old Feather line lists now need `allow_pickle=True`.

## v1.2.0

- Reworked adaptive synthesis with continuum-opacity caching and
  generation-batched, interval-indexed transfer for plane-parallel and
  spherical atmospheres.
- Reduced memory use for large line lists through float line-state caches and
  incremental parsing of supported large VALD files.
- Corrected historical weak-line pruning, mutable line-range state,
  irregular-grid flux integration, spherical ray ordering, and fixed
  adaptive-transfer capacity behavior.
- Complete synthesis was approximately 19--40x faster in the canonical 10 A
  validation matrix; gains depend on the workload.

Existing scripts generally require no changes. See [](../getting_started/whats_new_v120.md)
for the user overview and [](../advance/synthesis_performance.md) for
optimized-path conditions, numerical differences, and compatibility controls.

## v1.1.1

- Fixed a critical NLTE line-indexing error when SMElib discards transitions
  with unsupported ionization stages. PySME now maps Python line-list indices
  to the compact internal SMElib indices before assigning departure
  coefficients.
- The affected releases are v0.4.151 through v1.1.0. These versions are no
  longer recommended for scientific NLTE synthesis, and affected calculations
  should be rerun with v1.1.1 or later.
- This is a Python-side correctness fix and does not require a new SMElib
  release.

## v1.1.0

- Added optional continuum scattering, strict NLTE fallback handling, improved spherical-atmosphere interpolation, and updated solar-abundance and data-download support.
- PySME v1.1.0 is paired with SMElib v6.13.19.

## Legacy 0.x notes

Historical details for older 0.x releases are available in the tag list.
