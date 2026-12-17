# Changelog

## v1.4.0 - unreleased

Fit values and synthesized spectra are the same as in 1.3.2, except where a fix
below says otherwise.

### Added

- `sme.fitresults.abundances` gives A(X), the abundance used in synthesis, of
  every fitted or derived abundance. `sme.fitresults.values` is unchanged: for
  `"abund X"` it does not include [M/H].
- A compact storage format for NLTE departure coefficient grids, with the
  converter `python -m pysme.nlte_compact SOURCE TARGET [--verify]`. PySME
  reads original and compact grids. Only the grids of version 1.10 of the file
  format (`nlte_*_pysme.grd`) can be converted, not the older `marcs2012_*.grd`.
- Optional radial basis function (RBF) interpolation of model atmospheres
  (`sme.atmo.interp = "RBF"`), as an alternative to the default corner-model
  interpolation. Each query is fit to its 64 nearest grid models (more when
  distances tie) instead of the 8 bracketing corner models. The structure is
  interpolated in log space, and the abundance pattern together with it.
  The height of spherical models is interpolated as the log of its depth
  steps and rebuilt from the depth point where it is closest to 0 (tau_Ross = 1
  in MARCS), so it always decreases with depth, as SMElib requires.
- RBF neighbors are chosen in grid-step units, so an axis with uneven steps
  (e.g. 1 dex [M/H] steps at the metal-poor end of MARCS) still contributes
  several values to each fit. Axes with a single value are left out of the fit.
- RBF queries outside the grid range are reported at INFO level and
  extrapolated; `interp_atmo_grid(..., interpolation_policy="error")` raises
  instead. Queries in a grid cell with missing models are reported at INFO
  level, once per cell. Grid models with non-positive values are reported and
  left out, and grids with several models at one (Teff, log g, [M/H]) point
  are rejected.
- With `sme.atmo.geom = None`, RBF chooses the geometry from the grid models
  around the query, the same models the corner method uses (#44). If all of
  them are spherical, and the spherical models cover the query wherever the
  full grid does, it interpolates the spherical models only, with height and
  radius; otherwise all models in plane-parallel geometry. Outside the grid
  the models the corner method extrapolates from decide, and in a hole without
  any of them the models of the fit.

### Changed

- The default of `sme.atmo.geom` is now `None`: the geometry is chosen from the
  models used in the interpolation, spherical if all of them are spherical and
  plane-parallel otherwise (#44). Where the old default, `"PP"`, worked, the
  interpolated atmosphere is the same in our tests with `marcs2012.sav` and
  `marcs2014.sav`. With `marcs2014.sav`, giants that gave an error are now
  computed in spherical geometry. Set `sme.atmo.geom = "PP"` for the old
  behaviour. Structures loaded from a file keep the geometry saved in them.
  PySME 1.3 reads a structure saved with `None` as `"PP"`. With
  `mu_dynamic = True`, set `geom = "SPH"`: with the automatic choice, a fit of
  log g can stop where the grid changes from spherical to plane-parallel.
- The default download links of the NLTE grids of 17 elements point to compact
  versions of the grids (4.7 GB in total instead of 95 GB), with the original
  grids as a fallback. The departure coefficients of the compact grids differ
  from the originals by at most 6.5e-8 (relative).
- Where the first download addresses of a data file are copies of one file (the
  same `md5`), PySME tests their speed and downloads from the fastest one. The
  wait for each server is limited to about 3 s, and there is no test without
  network access. `data.preferred_mirror` in the configuration file chooses a server
  instead.
- PySME 1.4 requires Python 3.11 or later (Python 3.10 reached end of life in
  October 2026). The tests on Linux and macOS cover Python 3.11 to 3.14, and the
  release workflow builds the Linux and macOS wheels for these versions. The
  native Windows wheel stays at Python 3.12.
- `flex-format` is limited to versions below 0.3. Version 0.2.18, the latest, is
  the only one tested.

### Deprecated

- Reading `sme.abund["X"]` or `sme["abund X"]`, and setting `sme["abund X"]`, now
  give a `FutureWarning`, as setting `sme.abund["X"]` already did. These forms
  read the abundance with [M/H] but set it without. Use `sme.abund.A["X"]`, or
  `sme.abund.pattern["X"]` for the value without [M/H]. Both are on the H=12
  scale, while the old forms follow `sme.abund.type`, which differs for
  structures read from IDL SME files. The old forms will be removed, not before
  1.6.0. The fit parameter names `"abund X"` stay.
- `sme.save(filename, format="fits")` and `format="json"` give a `FutureWarning`.
  `SME_Structure.load` cannot read these files, so only the default `.sme`
  format can be read back.

### Fixed

- With `sme.atmo.geom = None`, the first interpolation replaced `None` by the
  geometry it had chosen, so later ones were restricted to it. A dwarf computed
  after a giant used spherical models extrapolated from giants; a giant after a
  dwarf, or a second synthesis near the boundary, gave an error.
- After `solve`, `sme.atmo` could be left as the atmosphere of the last step of
  the Jacobian, slightly off the returned parameters (13 K in a test). It is now
  the atmosphere of the returned spectrum. Fit results were not affected.
- String records of 10000 bytes or more in NLTE grid files were silently
  truncated when read (the type name `S<size>` was cut to five characters).
- Setting a different grid file for an NLTE element with `sme.nlte.set_nlte` kept
  using the grid read from the old file.
- An NLTE grid whose first grid node has no record could not be read. The size of
  a record is now taken from the header of a compact grid, and from the first
  node that has a record in the original format.

### Internal

- All reading, writing and converting of abundances in the solver is in one place,
  to avoid errors like the NLTE bounds bug fixed in 1.3.1.

## v1.3.2 - 2026-12-11

Bug-fix release. Results change only in the cases below.

### Fixed

- An NLTE element without any line in the current line list was removed from
  `sme.nlte` for good, so it was computed in LTE afterwards, also when its lines
  were back, and the removal was saved with the structure. This also happened
  inside the central-depth line selection (`line_select_method = "cdr"`,
  `update_cdr`), which synthesizes the line list in chunks: central depths could
  be those of LTE. The element now stays in the NLTE setup. If you reused one
  structure with several line lists, check `sme.nlte.elements` in saved files
  and set missing elements again with `sme.nlte.set_nlte`. A CDR cache written
  by an earlier version for an NLTE calculation can hold those LTE depths; delete
  it so that it is computed again. Reported by Henrik Jönsson (#81).
- When one structure was given a new line list, the NLTE level matching of an
  earlier line list could now and then be applied to it, putting departure
  coefficients on the wrong lines.
- After `solve`, derived parameters (`derived_param`) could be left at the values
  of the last step of the Jacobian, one finite-difference step away from the
  returned fit parameters. They are now those of the returned spectrum. The
  fitted values were not affected.

## v1.3.1 - 2026-12-10

Bug-fix release. Synthesized spectra are the same as in 1.3.0 (to about 4e-15 in
normalized flux where the new FFT convolution is used). **Fits of NLTE
abundances can give different results.**

### Fixed

- The automatic bounds of a free abundance of an NLTE element were shifted by
  `-[M/H]` (since 1.0.2). At [M/H] = -2 a fit could not go below [X/Fe] = 0, and
  results stuck at that limit. Fits of NLTE abundances with [M/H] far from 0 that
  end at a bound should be repeated. Reported by Pontus Strand.
- After `solve`, `sme.fitresults.chisq`, `sme.fitresults.residuals` and the
  uncertainties derived from them did not include `sme.telluric`, although the
  fit minimised the residuals with it: with a telluric spectrum set they were
  wrong (reduced chi-square about 10 times too large in a test with a 15 % deep
  telluric line, and the fit uncertainties about 3 times too large). They now
  come from `result.fun` at the returned parameters. Without a telluric spectrum
  the results are unchanged in the cases we tested. Reported by Henrik Jönsson.
- When `least_squares` stops on a trial step that it rejects, `sme.synth`,
  `sme.cont`, `sme.vrad` and `sme.cscale` belonged to that rejected step.
  `solve` now synthesizes once more at the returned parameters in that case.
- A NaN pixel in the observed spectrum no longer adds a zero to
  `sme.fitresults.residuals`, which had one element more than there were fitted
  pixels.
- `ValdFile.save` wrote the abundances in the H=12 format and without [M/H],
  while VALD files, and PySME when reading them, use the SME format with [M/H]
  included. The abundances of a saved line list were wrong when read back.
  Spectra synthesized with PySME were not affected.

### Performance

- `Synthesizer.integrate_flux` convolves the intensities with the macroturbulence
  and rotation kernels by FFT when the kernel has 64 points or more, instead of
  the direct sum of `scipy.ndimage.convolve`. The edges are treated as before
  (`mode="nearest"`). For a 4200 K giant with `vmac = 5`, dynamical mu-spacing
  (30 rays) and 21 segments of 16 Å, a synthesis went from 40 s to 5 s; the
  saving grows with vmac and the number of rays. Syntheses with `vmac = 0` and
  `vsini = 0` do not change. Suggested by Henrik Jönsson (#72).

## v1.3.0 - 2026-12-09

PySME 1.3 is the last release series that supports Python 3.10.

### Security

- Loading a `.sme` file no longer runs code named in the file. PySME now reads
  `.sme` files with its own reader, which builds only a fixed set of data types.
  Do not load `.sme` files from sources you do not trust with earlier versions.
  Details: security advisory GHSA-2fvj-gf2r-jv85,
  https://github.com/SpectroscopyMadeEasy/PySME/security/advisories/GHSA-2fvj-gf2r-jv85
- `.npy`, `.npz` and old `.sme` files with a Feather line list are loaded only
  with `SME_Structure.load(filename, allow_pickle=True)`. Loading them can run
  code, so use this only for files you trust. Feather also needs a final release
  of `pyarrow` 14.0.1 or newer.
- Some values that a user may have stored in a file, for example in `meta`, are
  no longer read back, among them astropy `Time`, `SpectralCoord` and objects of
  other custom types. Such a file is refused with a message naming the type.

### Opt-in features (off by default)

These change results or add calculations. They are off by default, so the
default results do not change. Dynamical mu-spacing and safe NLTE interpolation
are planned as defaults in a later version, and the release notes of that
version will say so. For spherical RT on optical depth and coherent
continuum scattering, no default is decided.

| Feature | Switch |
| --- | --- |
| Dynamical mu-spacing for spherical atmospheres (core rays and grazing rays placed from the atmosphere's depth grid) | `sme.mu_dynamic = True`, number of rays in `sme.nmu_dyn` (default `[15, 15]`) |
| Spherical radiative transfer on the optical-depth scale (needs SMElib 6.13.25) | `sme.atmo.geom = "SPH"` together with `sme.atmo.depth = "TAU"` |
| Safer NLTE grid interpolation: no extrapolation in the stellar parameters, log b along depth, and filling of grid nodes that were not computed (LTE where they cannot be filled) | `sme.nlte.safe_interpolation = True` |
| Coherent continuum scattering together with NLTE (needs SMElib 6.13.25). An unusable departure coefficient or a non-positive thermal opacity stops the synthesis with an error | `sme.continuum_scattering_mode = 2` together with `sme.nlte.safe_interpolation = True` |

### Changed

- `sme.citation()` now lists the code papers first, newest first, followed by
  the atmosphere, abundance, line list, and NLTE references. The formatted
  output is no longer sorted by author. Loading a saved structure that holds the
  old default code references replaces them with the new ones; edited
  `citation_info` text is kept.
- Updated the bundled SMElib to v6.13.25 (via v6.13.21 to v6.13.24).
  Hydrogen lines now come from Paul Barklem's HLINOP/HLINPROF code (SMElib
  submodule `smelib/external/hlinop`; clone PySME with `--recursive`), with
  the broadening mechanisms convolved instead of added. Default spectra change
  for hydrogen lines: in the solar and Arcturus test models H alpha changes by
  0.4-0.5% in normalized flux on average and by at most 2.4%; lines without
  Stehlé tables (Brackett, Balmer n_up > 30) change much more (the equivalent
  width of Br11 in the solar test model goes from 0.93 to 0.44 A, as the
  earlier profiles had areas of 1.7-2.1). `sme.h_line_profile = "legacy"`
  restores the earlier construction. SMElib v6.13.21 corrected the Stehlé
  NALPHA table padding (narrow spurious spikes in H22, H26, H27 and H30) and
  the STARK1 cache key; v6.13.22 also computes hydrogen lines as far from the
  line centre as the other lines (the line-range scan used the deepest layer
  only; default spectra change by at most 7e-4); v6.13.23 adds the optional
  TB09 blending (`h_tb09`, off by default). Continuum-scattering mode 1 is
  deprecated in SMElib.
- SMElib v6.13.24 fixes bugs. The H- bound-free opacity is no longer read past
  the end of its table between 1630.00 and 1643.91 nm. Depending on the build,
  the continuous opacity there was NaN or inaccurate; the 1.3.0rc3 macOS arm64
  wheel gives NaN in this window. Changes can also reach far outside it: in an
  affected macOS arm64 build, some Brackett lines reaching into the window
  were cut short. In a hydrogen-only synthesis of a solar model, the
  normalized flux changes by up to 0.010 at 16450-16700 A and 0.0014 at
  16000-16280 A. A missing or incomplete Fe I or NH continuous-opacity table
  now returns an error instead of silently omitting the opacity or crashing.
  The atomic weights of Yb (170.040 -> 173.040) and Pa (230.040 -> 231.036)
  are corrected, which slightly narrows their lines.
- SMElib v6.13.25 corrects the first ionization energy of Nb to 6.759 eV (NIST:
  6.75885 eV; it was 6.879 eV). Abundances derived from Nb I lines rise by
  roughly 0.1-0.15 dex for 4500-6500 K; Nb II lines are barely affected.
  The contribution functions of rays that turn inside a spherical atmosphere
  (grazing rays) change: layers below the turning point now get zero, with the
  same total on the layers above; spectra and continua are bitwise identical.
  With a non-default hydrogen option, the hydrogen continuum opacity is no
  longer counted twice in a narrow interval (0.01-0.065 A) at each series limit
  n = 1-8. Some calls that used to succeed with wrong or out-of-date input now
  return an error; see the SMElib changelog.
- PySME passes the wavelength medium of the line list (`sme.linelist.medium`)
  to SMElib, so that the hydrogen lines and the continuous opacities use the
  same medium; line lists without a medium are taken as air, as for VALD. The
  bound-free edges of the continuum move to their air wavelengths (the Balmer
  edge from 3647.05 to 3645.96 A).
- The line-information caches (CDR/ALMAX) include the hydrogen-line settings
  in their key; caches written by earlier versions are recomputed.
- The fallback download of SMElib (used only when the bundled library is
  missing) takes the release that matches the `smelib` submodule (v6.13.25)
  from the SpectroscopyMadeEasy/SMElib repository, instead of the latest
  release.
- Test references: the H alpha regression data and the solar and Arcturus
  H alpha templates were regenerated with the new profiles; the previous files
  are kept (`*_legacy*`) and tested with `h_line_profile = "legacy"`. The
  Brackett test reference equivalent widths are 0.444 A (Br11) and 0.650 A
  (Br10), and 0.926 and 1.213 A with the legacy profiles.
- Changed the minimum supported version for pre-built macOS arm64 wheels from
  macOS 14 to macOS 15. PySME 1.2.x remains available for macOS 14 users.
- Strengthened wheel validation with a native SMElib radiative-transfer smoke
  test after installation.
- The release workflow marks GitHub releases for pre-release tags (for
  example `v1.3.0rc1`) as pre-releases. PyPI already treats these versions as
  pre-releases, so `pip install pysme-astro` installs them only with `--pre`.
- After a successful release, the release workflow opens a pull request that
  merges `master` back into `develop`, labelled `ignore-for-release`.

### Added

- Spherical radiative transfer on the optical-depth scale: set
  `sme.atmo.geom = "SPH"` and `sme.atmo.depth = "TAU"`. It needs an SMElib that
  provides `InputModelEx`, and no default changes. Earlier versions, including
  1.3.0rc4, accepted this combination without an error but gave wrong spectra,
  because SMElib treats a `SPH` model as given on the RHOX scale.
- Native Windows x64 wheels (Python 3.12), built and tested in CI and attached
  to GitHub releases. They are not published to PyPI. On Windows, PySME sets the
  C runtime's `LC_CTYPE` to UTF-8 before SMElib opens files, so paths with
  non-ASCII characters work; `PYSME_SMELIB_WINDOWS_UTF8_LOCALE=0` turns this off.
- Added the two PySME papers, Jian et al. (2026) and Wehrhahn et al. (2023), to
  `sme.citation()`.
- Added `h_tb09`, `h_tb09_window` and `h_tb09_file` (off by default; needs
  SMElib >= 6.13.23 and SYNSPEC's `tremblay.dat`, which is not distributed;
  see `h_tb09_file` in the documentation for where to get it):
  the Balmer profiles H10–H22 are blended from Stehlé & Hutcheon to Tremblay
  & Bergeron (2009) between `dlo` and `dhi` dex below each line's last
  tabulated Stehlé density (default 2.0–1.5). The setting is part of the
  line-information cache key.
- Added `h_line_profile` (`"convolved"`, default, or `"legacy"`) for the
  hydrogen line profiles.
- Added `continuum_scattering_mode` with values `0` (Planck source), `1`
  (deprecated continuum-only scattering), and `2` (line-inclusive scattering).
- After a fit with free abundances, the log gives for each of them also A(X) and
  [X/M]; the values in `sme.fitresults`, which exclude [M/H], are unchanged.
- Added a manually dispatched wheel-build path that uploads artifacts for
  validation without publishing to PyPI or creating a GitHub release.
- Added opt-in dynamical mu-spacing for spherical atmospheres
  (`sme.mu_dynamic`, `sme.nmu_dyn`), recomputing grazing-ray limb angles from
  the atmosphere's own depth grid at each synthesis call instead of a fixed
  external mu grid. This removes `logg`-dependent $\chi^2$ discontinuities
  seen with a static mu grid, most noticeably along the red giant branch
  where atmospheric extent varies strongly with surface gravity. The default
  `sme.nmu_dyn = [15, 15]` keeps normalized spectra within about 0.1% of a
  converged calculation across the red giant branch. The total
  ray count in `sme.nmu_dyn` is checked against SMElib's limit of 77, and the
  number of grazing rays against the `ndep - 2` usable depth intervals.

### Deprecated

- Deprecated `h_stark_convolution`; it has no effect, since SMElib v6.13.22
  convolves the Stark profiles of all hydrogen lines computed with HLINOP.
  Setting it to `"convolution"` logs a warning.
- `sme.abund["X"]` and `sme["abund X"]`, reading and writing, will be retired in
  a future version in favor of `sme.abund.A`, `.xh` and `.xm` (or `.pattern`):
  they read A(X) including [M/H] but write the value without it. Fit parameter
  names such as `"abund Ca"` stay.
- Deprecated `continuum_scattering_source` in favor of
  `continuum_scattering_mode`, and deprecated continuum-scattering mode `1` in
  favor of mode `2`.

### Fixed

- The abundances of atmospheres taken from a grid (`sme.atmo.abund`) counted
  [M/H] twice, since the grids store the composition of each model with [M/H]
  already applied: at [M/H] = -1, A(Fe) of a MARCS model read 5.45 instead of
  6.45. [X/M] was zero for every grid model; [X/H] and [X/M] now refer to the
  [M/H] = 0 composition of the grid. Synthetic spectra and fits are unchanged,
  because they use `sme.abund`. An atmosphere embedded in a file saved earlier
  keeps the old values; an atmosphere from a grid is recomputed at the next
  synthesis. Reported by Jess Kocher.
- SMElib reported wrong central depths for hydrogen lines, for example 0.92
  instead of 0.63 for H beta in a 4500 K giant; fixed in SMElib 6.13.25. Spectra
  are unchanged: the default `almax` line selection does not use central
  depths, and the `cdr` selection sets the depth of H I lines to 1.
- `solve(..., derived_param=...)` with an abundance key: a derived He abundance
  was shifted by `-monh` (at `monh = -2`, requesting `A(He) = 10.93` gave
  12.93), so results with a derived He and nonzero `monh` were wrong. The log
  line added `monh` twice to derived values, which hid the He error. For
  elements heavier than He, with the default `H=12` abundance type, only the
  logged value was wrong. The `FutureWarning`
  raised by these assignments is gone.
- With NLTE departure coefficients loaded, `continuum_scattering_mode = 2` gave
  the mode `0` result without a message. It now works together with the safer
  NLTE interpolation (see above); without that switch the spectra are unchanged
  and PySME emits a `UserWarning`.
- Fitting the wavelength of a line (`linelist n wlcent`) gave wrong results
  without a message, also for isolated lines: the finite-difference step was
  0.2 A, wider than the line, and the default step tolerance, which is relative
  to the wavelength itself (1e-6 is 5.5 mA at 5500 A), could end the fit early.
  The step is now 0.001 A, and a fit that includes a line wavelength uses an
  `xtol` of at most 1e-8.
- The synthesis now accepts a line list that is not in wavelength order. It
  sorts the lines for SMElib and keeps the row order of `sme.linelist`, so a
  fitted line can move past its neighbours. Before, this stopped with "Line
  list is not sorted in wavelength ascending order". `update_almax` and
  `update_cdr` do the same.
- `passLineList=False` with `updateLineList` now raises a `ValueError` if the
  new wavelengths change the order of the lines SMElib already holds. SMElib
  accepted this and could drop other lines from the spectrum without a message.
  Pass the whole line list again.
- Updating single lines of a loaded line list
  (`synthesize_spectrum(..., passLineList=False, updateLineList=[...])` or
  `SME_DLL.UpdateLineList`) now works for any line of the list. The line
  indices were cut to 16 bits: a change to a line at index 65536 or above was
  ignored without an error, indices 32768 to 65535 were refused, and so were
  more than 32767 lines at a time. PySME now passes 32-bit indices to SMElib's
  new `UpdateLineList32`, so building PySME needs an SMElib newer than
  v6.13.24. Fitting line parameters with `solve` always sends the whole line
  list and was not affected.
- Converting a downloaded IDL `.sav` atmosphere grid no longer writes a cache
  that PySME 1.2.x cannot read (`Invalid SIGNATURE: b'PK'`). A grid already
  converted by 1.3.0rc1 to rc3 stays unreadable for 1.2.x until its cached file
  is deleted.
- Restore NumPy 1.24+ compatibility in the legacy IDL wrapper and v1 JSON
  persistence, and remove shadowed IDL typecode keys without changing mappings.
- Fix `sme.citation()` failing with `FieldIsMissing` when a line list cites
  `FTa`, `FTb`, `Wcor` or `OBK`. Repaired the damaged `OBK` entry. The other
  three are reports with unknown titles and are now `@misc` entries. Citation
  text already saved with a line list is not updated; read the list again from
  the VALD file.
- Read VALD reference keys that contain a hyphen, such as `BA-J`. They were
  skipped, so `linelist.citation_info` and `sme.citation()` left out the
  corresponding references. Line lists saved with the old citation text keep
  it until they are read again from the VALD file.
- Read VALD reference keys whatever column they start in. PySME skipped the
  first 45 (long format) or 90 (short format) characters of a reference
  string, which dropped leading references, often the `wl:` and `gf:` ones, in
  extracts with energies in eV. Entries separated by single spaces, preceded
  by several spaces, or listing several keys (`gf:BWL,BK`) are now read too.
- Fix the table of atomic weights in `pysme.abund`: a surplus value shifted the
  entries from Ru to Bi by one element, Po had no entry of its own, and Au was
  truncated. Synthetic spectra do not change, because SMElib uses its own
  atomic masses.
- Abundance citations no longer list Loss (2003), the source of that table,
  since the calculation does not use it. Files saved earlier keep the citation
  text stored in them.
- Fix NLTE grid interpolation at and near grid edges (#39). Below the lowest
  node the coefficients were taken from the highest node, and on non-uniform
  axes the bracketing node could be missing from the cache, so values inside
  the grid were extrapolated. Results at interior points with both bracketing
  nodes cached are unchanged by this fix. Added regression tests.
- New option `sme.nlte.safe_interpolation`, off by default so that results do not
  change. It is planned as the default in a later version. With
  `sme.nlte.safe_interpolation = True`:
    - Departure coefficients are not extrapolated in `teff`, `logg`, `monh` or
      the relative abundance. Outside the grid of an element, that element is
      computed in LTE with a warning, and `sme.nlte.strict = True` raises an
      error instead. It stays in `sme.nlte`, so NLTE returns when the grid
      covers the parameters again. 1.2 held the value of the highest node above
      the grid, and 1.3.0rc1 to rc4 extrapolate linearly; either can use
      coefficients the grid does not provide, and the extrapolation can make
      them negative.
    - Along depth, the logarithm of the departure coefficients is interpolated
      linearly, and the edge value is used outside the depth range of a grid
      model. The cubic spline through the coefficients themselves can return
      negative values, also inside the grid (seen for Fe in cool giants).
    - NLTE grids store `b = 1` at every level and depth, or no record at all,
      for nodes where no model was computed (29 to 40 % of the nodes). PySME 1.2
      and 1.3.0rc1 to rc4 interpolate with these values as if they were data,
      which pulls the coefficients towards LTE in proportion to the
      interpolation weight, without a message, while the lines stay flagged as
      NLTE. Such nodes are detected (a node whose coefficients are all exactly 1
      counts as not computed). A missing node with at most 2 missing in a row
      along `teff` or `logg` (`monh` only if neither works) is filled from the
      computed nodes on both sides, by linear interpolation of log b; if both
      directions work, the one with fewer missing nodes is used, and the mean of
      the two if equal. A cell that depends on a node that cannot be filled (3 or
      more missing in a row, or no computed neighbour on one side) is treated as
      outside the grid: LTE with a warning, or an error with
      `sme.nlte.strict = True`.
  Results with the option on differ from those with it off for stars near a grid
  edge or whose interpolation cell contains a node that was not computed (for
  the Ca example at [M/H] = 0, log g 3.5, 7000 K the coefficients differ by up
  to 1 dex), and slightly everywhere in NLTE spectra because of the depth
  interpolation. With the option off the results are identical to 1.3.0rc4 (checked
  on the Ca grid at 125 points, bitwise). Added tests.
- Guard against silently re-interpolating a populated grid atmosphere when an
  absolute abundance pattern changes `sme.monh`; PySME records the
  interpolation metallicity and freezes the existing structure when the
  abundance object is replaced, while raising a clear error for ambiguous
  in-place metallicity mutations.
- Add physical H/He acceptance tests using small real MARCS 2012/2014 grid
  samples, plus mandatory full-grid checks after CI prefetch on Linux/macOS.
  Cover direct extraction, interpolation and SME-file persistence.
- Distinguish legacy atmosphere-grid abundances (linear H and He) from
  modern SME abundances (linear H, logarithmic He), including previously
  converted NumPy caches. Preserve the format when extracting grid models.
- Preserve internal abundance values when copying, saving and reloading
  objects with a non-default display/input format; correct Kurucz output
  normalization for metals.
- Keep the atmosphere-file cache keyed by filename and report the grid's
  stored depth count correctly.
- Preserve logarithmic He in MARCS `.krz` input; accept signed/decimal header
  values and scientific-notation ATLAS abundances. Reconstruct ATLAS atomic
  density after subtracting electron pressure, using the effective metallicity
  and atomic mass unit. This remains an atomic-gas approximation.

Already incorrectly decoded atmosphere files are not repaired automatically;
reload them from their source grids. The separate MARCS text-reader H/He
metallicity correction is deferred.

## v1.2.0 - 2026-09-24

### Performance

- Reworked adaptive synthesis with edge-aware continuum-opacity caching and
  generation-batched, interval-indexed transfer for plane-parallel and
  spherical atmospheres. Complete synthesis was approximately 19--40x faster
  in the canonical 10 A validation matrix; gains vary with line density and
  wavelength coverage.
- Made ALMAX-based line selection the default and reused its immediately
  prepared line-opacity state for the following transfer when safe.
- Reused the resident line list and atmosphere/model during abundance-only
  `solve(...)` iterations while still recomputing abundance-dependent EOS,
  opacity, ALMAX state, and transfer.
- Reduced large-line-list memory through float line-state cache storage with
  double-precision arithmetic and incremental parsing of counted long-format
  VALD `extract stellar` files.

### Correctness

- Removed historical order-dependent second weak-line pruning from the
  optimized path and kept precomputed selected-line masks and physical ranges
  immutable during transfer.
- Corrected fixed-grid physical line ranges, irregular-grid flux integration,
  spherical grazing-ray evaluation order, and contribution-function disk
  integration.
- Invalidated ALMAX metadata on effective abundance changes and recalculated it
  only after the new abundances and ionization state reached SMElib.
- Replaced the historical fixed 400,000-point adaptive-transfer ceiling with
  dynamic capacity sizing for unusually wide, line-rich segments.

### Compatibility

- `sme.transfer_grid_method = "legacy"` retains sequential adaptive transfer
  for compatibility/reference calculations, and
  `sme.line_select_method = "internal"` retains established internal selection.
  User-supplied fixed transfer grids retain the sorted indexed path.
- `sme.continuum_grid = "exact"` retains exact continuum evaluation.
- CDR and optional binned-ALMAX selection now share SMElib's cumulative-bin
  selector, while Python dynamic line-list filtering remains available.
- Clarified that `accrt` is a local line-opacity/support threshold and `accwi`
  is a local adaptive-grid refinement criterion; neither is a global bound on
  final synthesized-spectrum error.

## v1.1.0 - 2026-09-15

### Added

- Added an opt-in continuum-scattering source for plane-parallel and spherical atmospheres; the Planck source remains the default.
- Added the Amarsi & Grevesse (2026) solar abundance pattern as `amarsi2026`.
- Added `sme.nlte.strict` for runs that must stop instead of falling back to LTE when requested NLTE data cannot be applied.
- Added checksum and size validation for downloaded atmosphere and NLTE data.

### Changed

- Interpolate spherical-atmosphere height and radius as a combined logarithmic quantity.
- Build the 3D NLTE hydrogen interpolation grid only when it is first used.
- Pin the bundled SMElib source to v6.13.19.

### Fixed

- Accept VALD-compatible headers that omit the comma after `Vmicro`.
- Fall back to serial CDR line selection when the runtime cannot create worker processes, unless strict line-selection policy is requested.
- Apply progress-bar settings at call time and use the correct Boolean test for disabling progress bars.
- Avoid NumPy shape-assignment warnings in continuum and radial-velocity fitting.
- Close persistence files after failed reads and use a plain Plotly figure outside notebooks.

## v1.0.3 - 2026-09-09

- Added `sme.h_stark_convolution = "convolution"` for Br10 and higher; the default remains `"legacy"`.
- See the [SMElib v6.13.18 documentation](https://github.com/SpectroscopyMadeEasy/SMElib/blob/v6.13.18/docs/brackett_stark_convolution.md).

## 2026-06-26

- Added an opt-in continuum-scattering source treatment for plane-parallel and
  spherical atmospheres using a constant-Eddington-factor moment approximation.
- Fixed the H NLTE abundance-coordinate handling so the standard hydrogen NLTE
  abundance coordinate remains stable during synthesis.
- Fixed free-abundance fitting to use the correct internal abundance-pattern
  scale relative to `[M/H]`.
- Fixed spherical atmosphere interpolation so `height` is interpolated
  consistently with the other atmospheric structure quantities.
- Fixed derived abundance parameter handling in `solve()` so abundance keys are
  parsed consistently, including capitalized forms such as `"Abund Ti"`.
- Improved SMElib robustness:
  - tolerate missing HLINOP warning symbols in older SMElib builds
  - rebuild the DLL object inside multiprocessing worker processes when needed
- Added explicit abundance-scale views and updated documentation around
  `sme.abund.A[...]` and `sme.abund.pattern[...]`.
- Unified line-selection controls around the `line_select_*` interface while
  keeping legacy `cdr_*` pathways available for compatibility.
- Added an experimental `profile_nlte` interface for profile-based NLTE
  corrections. This path is disabled by default and remains experimental.
- Compatibility and deprecations:
  - `dynamic_param` is deprecated in favor of `derived_param`
  - `cdr_database` is deprecated in favor of `line_precompute_database`
  - `linelist_mode="auto"` is deprecated in favor of `linelist_mode="dynamic"`
  - direct abundance assignment through `sme.abund["X"]` is still supported,
    but now emits a warning because it writes the internal pattern rather than
    the final abundance used in synthesis
 
## 2026-02-10

- Added `derived_param` as the preferred name for derived-parameter callbacks in `solve()`.
- Kept backward compatibility with `dynamic_param`:
  - If `dynamic_param` is used, a `DeprecationWarning` is emitted.
  - If both `derived_param` and `dynamic_param` are provided (and differ), `ValueError` is raised.
- Updated internal solver logic and user-facing messages to use the "derived parameter" terminology.
- Added `smelib_lineinfo_mode` passthrough in `solve()` call paths (`_residuals` and `_jacobian`) so fitting runs can use SMElib precomputed line-info modes.
- Updated `linelist_mode` naming:
  - Preferred values are now `"all"` and `"dynamic"`.
  - `"auto"` is kept as a deprecated compatibility alias and maps to `"dynamic"` with a `DeprecationWarning`.
- Added segment-aware optional input `sme.wint` for synthesis transfer grids.
  - Priority is now `sme.wint[segment]` first, then internal cached grids (when enabled), then SMElib adaptive grid generation.
- Updated user docs accordingly (`sme_struct`, `quickstart`, and `how-to`).
