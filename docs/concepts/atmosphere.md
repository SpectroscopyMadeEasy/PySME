# Atmosphere

PySME needs a model atmosphere to perform the radiative-transfer calculation.
Atmospheres are not included in each distribution; PySME uses the LFS (see [lfs](lfs.md)) to fetch the required model when it is first used.

If you want to provide your own model atmosphere file, it should be present in `~/.sme/atmospheres/`.

Each atmosphere model file describes a grid on which PySME interpolates to the requested stellar parameters.
PySME can extrapolate beyond the grid where the interpolation permits it and issues a warning when it does so.

The atmosphere also contains its own set of stellar parameters, which usually matches the SME structure.
The values can differ when, for example, the atmosphere is embedded and fixed or has not yet been calculated.

The atmopshere object has the following fields:

|Field name|Description|Allowed values or [Unit]|
|:---:|:---:|:---:|
|`teff`|Effective Temperature|[K]|
|`logg`|Surface Gravity|[log(cgs)]|
|`monh`|Metallicity||
|`abund`|The individual abundances (see [abund](#abund))||
|`vsini`|Projected Rotational velocity|[km/s]|
|`vmic`|Microturbulence velocity|[km/s]|
|`vmac`|Macroturbulence velocity|[km/s]|
|`source`|Filename of the atmosphere grid|see [lfs](lfs.md)|
|`depth`|The depth scale to use for calculations.|`RHOX` or `TAU`|
|`interp`|The depth scale to use for interpolation.|`RHOX` or `TAU`|
|`geom`|The geometry of the atmosphere, see [Geometry](#geometry).|`None` (default, automatic), plane-parallel `'PP'` or spherical `'SPH'`|
|`geom_auto`|`True` if `geom` was chosen by the last grid interpolation|Boolean|
|`method`|The method to use for interpolation|`'grid'` for a model grid or `'embedded'` if only a single atmosphere is given|
|`interpolation_monh`|The `[M/H]` coordinate used for the most recent grid interpolation|Float or `None`|
|`rhox`|Mass column at each tabulated depth in the atmosphere|[$\mathrm{g~cm^{-2}}$]|
|`tau`|Continuum optical depth at each tabulated depth in the atmosphere||
|`temp`|Temperature at each tabulated depth in the atmosphere|[K]|
|`xna`|Atomic number density (including atomic components of molecules) at each tabulated depth in the atmosphere.|[$\mathrm{cm^{-3}}$]|
|`xne`|Electron number density at each tabulated depth in the atmosphere|[$\mathrm{cm^{-3}}$]|
|`rho`|Mass density at each tabulated depth in the atmosphere.|[$\mathrm{g~cm^{-3}}$]|
|`height`|Height above or below `radius` at each tabulated depth in a spherical atmosphere.|[cm]|
|`radius`|Stellar radius corresponding to `height` of zero in a spherical atmosphere|[cm]|
|`vturb`|Turbulent velocity used to generate the atmosphere|[km/s]|
|`lonh`|Ratio of mixing length to pressure scale height (`/H) used to generate the atmosphere.||
|`wlstd`|Wavelength for continuum optical depth scale.|Å, Default value: 5000Å|
|`opflag`|Flags that indicate whether to enable various opacity packages during the radiative transfer calculation||

When a grid atmosphere has already been interpolated, PySME records the
metallicity used for that interpolation. If an absolute `sme.abund` object is
then installed with a different `monh` while `atmo.method == "grid"`, assigning
the new `Abund` object freezes the existing structure as `"embedded"` instead
of silently replacing it with a second interpolation. Direct in-place changes
such as `sme.abund.monh = ...` are rejected as ambiguous. Use the public
`sme.monh = ...` setter to explicitly request a new grid interpolation, or
construct a fresh grid atmosphere.

## Geometry

`sme.atmo.geom` chooses which models of the grid are used, and with them the
geometry of the radiative transfer.

|`geom`|Models used from the grid|Radiative transfer|
|:---:|:---:|:---:|
|`None` (default)|all|spherical if every model used in the interpolation is spherical, otherwise plane-parallel|
|`"PP"`|plane-parallel only|plane-parallel|
|`"SPH"`|spherical only|spherical|

With `None` the geometry is chosen again at every interpolation, so it can change
during a fit that crosses from one kind of model to the other. After an
interpolation `sme.atmo.geom` shows the geometry of the model and
`sme.atmo.geom_auto` is `True`. Setting `sme.atmo.geom` yourself fixes it.

With `sme.mu_dynamic = True`, which needs a spherical model, set
`sme.atmo.geom = "SPH"`. Otherwise a fit of log g can stop where the grid changes
from spherical to plane-parallel models.

Not every grid has both kinds of model everywhere. In `marcs2014.sav` the giants
are spherical only, so `"PP"` fails for them, while `"SPH"` extrapolates from the
giants when asked for a dwarf.

The default grid, `marcs2012.sav`, is treated as plane-parallel throughout. Its
models up to log g = 3.5 are in fact the spherical MARCS models with the radius
and height removed. Use `marcs2014.sav` to compute them in spherical geometry.

## Spherical RT on optical depth

```{image} ../_static/features/sph_tau.png
:class: only-light
:alt: A giant synthesized in spherical geometry on the RHOX and on the TAU scale
```

```{image} ../_static/features/sph_tau_dark.png
:class: only-dark
:alt: A giant synthesized in spherical geometry on the RHOX and on the TAU scale
```

With an SMElib build providing `InputModelEx` and the `SPH:TAU` capability,
both spherical and plane-parallel transfer can use a reference optical-depth
coordinate. For example:

```python
sme.atmo.source = "marcs2014.sav"
sme.atmo.geom = "SPH"
sme.atmo.interp = "TAU"
sme.atmo.depth = "TAU"
```

`interp` selects the coordinate for interpolating atmospheric structures;
`depth` selects the coordinate for radiative transfer. They remain independent.
The source must supply `tau` at `wlstd` (5000 Å by default), rather than
Rosseland optical depth or logarithmic optical depth. For a MARCS table with
`lgTau5`, use `tau = 10**lgTau5`. Spherical models also require `radius` and
`height` in cm, with `radius + height > 0` and heights decreasing inward.
The input depth coordinate must increase inward.

Spherical rays retain their geometric path lengths. Transfer integrates
`d(tau)` with wavelength opacity divided by the continuum extinction at
`wlstd`. The reference includes absorption and scattering. Continuum-scattering
source calculations use the same coordinate transformation. The existing
scattering-source option and its defaults are unchanged.

PySME sends SPH+TAU through the new explicit native interface. A library
lacking this capability raises an error; it cannot silently interpret TAU
as RHOX. The three historical geometry/depth combinations retain their old
input interface. Default geometry and file-loader depth choices are unchanged.
See the [SPH+TAU testing guide](../dev/sph_tau_testing.md) for build and
coordinate-consistency checks. Independently tabulated MARCS TAU and RHOX
need not produce identical spectra, because their opacities and radial
column definitions can differ from the controlled transformation used there.

## Atmosphere grids:

- recommended:
  - marcs2012.sav [(Gustafsson et al. 2008)](https://ui.adsabs.harvard.edu/abs/2008A%26A...486..951G)
  - marcs2012p_t0.0.sav
  - marcs2012p_t1.0.sav
  - marcs2012p_t2.0.sav
  - marcs2012s_t1.0.sav
  - marcs2012s_t2.0.sav
  - marcs2012s_t5.0.sav
  - marcs2012t00cooldwarfs.sav
  - marcs2012t01cooldwarfs.sav
  - marcs2012t02cooldwarfs.sav

- deprecated:
  - atlas12.sav
  - atlas9_vmic0.0.sav
  - atlas9_vmic2.0.sav
  - ll_vmic2.0.sav

### Grid plots

`marcs2012.sav`
![](../img/atmosphere/marcs2012_grid.png)

`marcs2012p_t0.0.sav`
![](../img/atmosphere/marcs2012p_t0.0_grid.png)

`marcs2012p_t1.0.sav`
![](../img/atmosphere/marcs2012p_t1.0_grid.png)

`marcs2012p_t2.0.sav`
![](../img/atmosphere/marcs2012p_t2.0_grid.png)

`marcs2012s_t1.0.sav`
![](../img/atmosphere/marcs2012s_t1.0_grid.png)

`marcs2012s_t2.0.sav`
![](../img/atmosphere/marcs2012s_t2.0_grid.png)

`marcs2012s_t5.0.sav`
![](../img/atmosphere/marcs2012s_t5.0_grid.png)

`marcs2012t00cooldwarfs.sav`
![](../img/atmosphere/marcs2012t00cooldwarfs_grid.png)

`marcs2012t01cooldwarfs.sav`
![](../img/atmosphere/marcs2012t01cooldwarfs_grid.png)

`marcs2012t02cooldwarfs.sav`
![](../img/atmosphere/marcs2012t02cooldwarfs_grid.png)

`atlas12.sav`
![](../img/atmosphere/atlas12_grid.png)

`atlas9_vmic0.0.sav`
![](../img/atmosphere/atlas9_vmic0.0_grid.png)

`atlas9_vmic2.0.sav`
![](../img/atmosphere/atlas9_vmic2.0_grid.png)

`ll_vmic2.0.sav`
![](../img/atmosphere/ll_vmic2.0_grid.png)
