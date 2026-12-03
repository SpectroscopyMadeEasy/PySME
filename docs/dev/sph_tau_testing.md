# Testing SPH+TAU transfer

SPH+TAU uses a native SMElib geometry/depth interface (`InputModelEx`) and
Python dispatch for spherical optical-depth transfer. It is selected
explicitly; no geometry or depth default changes.

## Build and use

Use a PySME build whose bundled SMElib provides the interface, installed as
described for [source builds](../getting_started/installation.md#from-github-source-latest):

```sh
python -c 'from pysme.sme_synth import SME_DLL; d = SME_DLL(); print(d.SMELibraryVersion()); print(d.GetModelInputCapabilities())'
```

The capabilities must include `SPH:TAU`. The Python extension resolves the new
symbols optionally from its linked native library, so an older library can
still import and run the three historical modes. SPH+TAU against an older
library fails explicitly. Merely installing the new Python code cannot add
this capability to a downloaded old native library.

For a grid with optical depths and spherical heights:

```python
sme.atmo.geom = "SPH"
sme.atmo.interp = "TAU"
sme.atmo.depth = "TAU"
```

See [atmosphere configuration](../concepts/atmosphere.md#spherical-transfer-on-optical-depth)
for coordinate conventions and the distinction between interpolation and
transfer. This does not convert a Rosseland depth grid into a monochromatic
one. The native ABI is documented in `smelib/docs/spherical_tau.md`.

## Automated checks

From the repository root in the environment built above:

```sh
python -m pip install 'pytest>=7.2,<9'
python -m pytest -q test/test_sph_tau.py test/test_sph_tau_transfer.py \
    test/test_atmospheres.py test/test_synthesis.py test/test_smelib_thread_safety.py
```

The new tests cover dispatch/capability checks, explicit input combinations,
old/explicit interface equivalence, mode switching, invalid reference opacity,
reference-cache stability with approximate wavelength opacity grids, raw
opacity units, continuum-scattering source consistency, unit NLTE departure
coefficients, and contribution-function sums including grazing rays.
They use the checked-in small atmosphere and two lines, without downloading
an atmosphere or NLTE grid. The existing process-global state isolation test
is expected to xfail; callers must keep complete native workflows serialized.

## Controlled coordinate consistency

```sh
python examples/validate_sph_tau.py --out /path/to/new/results
```

The output directory must not exist. The diagnostic uses the checked-in
`test/testatmo1.krz` thermodynamic profiles, smoothly resampled in log column
mass, with an imposed spherical radius of 1e11 cm and heights from 2.01e9 to
1e7 cm. This artificial geometric structure tests numerical consistency; it
is not a self-consistent MARCS giant model. Input settings are 5750 K,
logg=2.5, solar Asplund2009 abundances, microturbulence 2 km/s, and
`Ionization(0)` to preserve the supplied densities.

The 5000 Angstrom reference extinction is evaluated on an independent
288-layer grid. Its PCHIP interpolation in log mass is integrated on 30001
points to construct one shared TAU mapping. Transfer is then repeated with
24, 48, 96, 192, and 288 layers, with scattering-source mode off and on.
There are 111 fixed wavelengths from 5502.7 to 5503.8 Angstrom, two Fe/Cr
lines, and mu = [1, 0.6, 0.2, 0.05], including grazing rays.

The intensity metric is the maximum absolute RHOX/TAU difference over
wavelength divided by that ray's peak RHOX intensity, then maximized over
rays. Continuum relative errors are reported separately. Dividing a grazing
line difference by its nearly zero continuum gives a misleading measure.
The diagnostic requires the finest-grid intensity metric below 0.001,
continuum relative error below 0.002, and at least a factor 20 improvement
in intensity agreement over the coarsest grid. It saves all spectra and a
JSON report with input and native-library hashes.

## Interpretation and limits

For a local macOS arm64 build (2026-11-28, the same values as in the first
tests on 2026-10-27), the controlled test gave:

| Layers | Maximum intensity metric | Continuum error, source off | Continuum error, source on |
| --- | --- | --- | --- |
| 24 | 0.05697 | 0.05713 | 0.16994 |
| 48 | 0.01805 | 0.02122 | 0.05650 |
| 96 | 0.002092 | 0.002094 | 0.01007 |
| 192 | 0.0006920 | 0.0008253 | 0.003238 |
| 288 | 0.0005565 | 0.0006676 | 0.001703 |

With TAU not selected, a PySME build with this interface was also compared with
the 1.3.0rc4 macOS arm64 wheel. Syntheses with several line-handling options,
NLTE, an abundance fit and H-band cases were bitwise identical. On two
spherical MARCS giants the spectra and continua were bitwise identical. The
contribution functions of core rays are unchanged to round-off. For grazing
rays (those that turn inside the atmosphere) they differ: the previous library
gave nonzero values for layers below the turning point, the new one gives zero
there and the same total above it (checked against a library built from the
unchanged SMElib commit, Teff 4500 K, log g 0.5 and 2.0, [M/H] -0.75, 5170-5172 A,
7 static and 15+15 dynamic rays; differences up to 8 % of the largest value).

These checks validate the coordinate implementation and selected compatibility
paths. They do not establish accuracy throughout MARCS parameter space,
validate line data, or require independently tabulated MARCS RHOX and TAU
spectra to match exactly. Windows/Linux builds still need their CI checks.
The inherited spherical solver returns zero for a grazing path that samples
only one radial layer (two mirrored points); this boundary behavior is
unchanged and should be considered separately when using extremely small mu.
