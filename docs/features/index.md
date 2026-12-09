# New in PySME 1.3

## At a glance

| Feature | How to switch it on | Default in 1.3 | Will it become the default? |
| --- | --- | --- | --- |
| [Safe NLTE interpolation](#safe-nlte-interpolation) | `sme.nlte.safe_interpolation = True` | off | planned |
| [Dynamical mu-spacing](#dynamical-mu-spacing) | `sme.mu_dynamic = True` | off | planned |
| [Spherical RT on optical depth](#spherical-rt-on-optical-depth) | `sme.atmo.geom = "SPH"` and `sme.atmo.depth = "TAU"` | off | not decided |
| [Coherent continuum scattering](#coherent-continuum-scattering) | `sme.continuum_scattering_mode = 2` (with NLTE also safe interpolation) | off | not decided |
| [Hydrogen line profiles](#hydrogen-line-profiles) | nothing: already the default | **on** | — |

## Safe NLTE interpolation

The NLTE grids contain nodes where no model was computed. By default their fill
values (`b = 1`) are interpolated as if they were data, and departure
coefficients are extrapolated outside the grid. The safe interpolation fills
small holes from the computed neighbours, uses LTE with a warning where it
cannot, never extrapolates, and interpolates log b along depth.

```python
sme.nlte.safe_interpolation = True
```

```{image} ../_static/features/nlte_safe_interpolation.png
:class: only-light
:alt: Computed and filled nodes of the NLTE grids
:target: ../concepts/nlte.html#safe-interpolation-off-by-default
```

```{image} ../_static/features/nlte_safe_interpolation_dark.png
:class: only-dark
:alt: Computed and filled nodes of the NLTE grids
:target: ../concepts/nlte.html#safe-interpolation-off-by-default
```

[How it works](../concepts/nlte.md#safe-interpolation-off-by-default)

## Dynamical mu-spacing

PySME computes the stellar flux from intensities along a set of representative
rays across the disc. By default these are seven fixed rays. In an extended
atmosphere they sample the outer layers too sparsely, which causes errors of
about 1% in the flux. Dynamical mu-spacing uses 30 rays by default and puts more
of them near the limb, at the layers of each model. Contributed by Jess Kocher.

```python
sme.mu_dynamic = True
sme.nmu_dyn = [15, 15]   # core and grazing rays (default)
```

```{image} ../_static/features/mu_dynamic.png
:class: only-light
:alt: 7 fixed and 15 + 15 dynamical rays across the disc of a giant, and the continuum flux error against log g
:target: ../advance/how-to.html#how-to-enable-dynamical-mu-spacing
```

```{image} ../_static/features/mu_dynamic_dark.png
:class: only-dark
:alt: 7 fixed and 15 + 15 dynamical rays across the disc of a giant, and the continuum flux error against log g
:target: ../advance/how-to.html#how-to-enable-dynamical-mu-spacing
```

[How to enable dynamical mu-spacing](../advance/how-to.md#how-to-enable-dynamical-mu-spacing)

## Spherical RT on optical depth

Spherical atmospheres can now be given to the radiative transfer on the optical
depth scale at 5000 Å, as plane-parallel ones already could. It needs SMElib
6.13.25. In the example below the two scales differ by less than 0.05 % of the
continuum.

```python
sme.atmo.geom = "SPH"
sme.atmo.interp = "TAU"
sme.atmo.depth = "TAU"
```

```{image} ../_static/features/sph_tau.png
:class: only-light
:alt: A giant synthesized in spherical geometry on the RHOX and on the TAU scale
:target: ../concepts/atmosphere.html#spherical-rt-on-optical-depth
```

```{image} ../_static/features/sph_tau_dark.png
:class: only-dark
:alt: A giant synthesized in spherical geometry on the RHOX and on the TAU scale
:target: ../concepts/atmosphere.html#spherical-rt-on-optical-depth
```

[Configuration and limits](../concepts/atmosphere.md#spherical-rt-on-optical-depth)

## Coherent continuum scattering

The scattering part of the continuum can be included with a mean intensity that
sees the lines. This matters most where scattering is strong, such as the near
ultraviolet of metal-poor giants. With NLTE departure coefficients it also needs
the [safe NLTE interpolation](#safe-nlte-interpolation).

```python
sme.continuum_scattering_mode = 2
sme.nlte.safe_interpolation = True  # only needed with NLTE
```

```{image} ../_static/features/scattering_mode2.png
:class: only-light
:alt: Ca H and K region of a metal-poor giant with and without coherent scattering
:target: ../advance/how-to.html#how-to-include-coherent-continuum-scattering-in-the-continuum-source
```

```{image} ../_static/features/scattering_mode2_dark.png
:class: only-dark
:alt: Ca H and K region of a metal-poor giant with and without coherent scattering
:target: ../advance/how-to.html#how-to-include-coherent-continuum-scattering-in-the-continuum-source
```

[How to include coherent scattering](../advance/how-to.md#how-to-include-coherent-continuum-scattering-in-the-continuum-source)

## Setting abundances

Read and write abundances through `A` (as used in the synthesis), `xh` ([X/H])
and `xm` ([X/M]):

```python
sme.abund.A["Ca"] = 4.71
sme.abund.xm["Mg"] = 0.40
```

The older forms `sme.abund["X"]` and `sme["abund X"]` will be retired in a future
version.

[How to set abundances](../fundamentals/abund.md)

## Hydrogen line profiles

Hydrogen lines now come from Paul Barklem's HLINOP code with the broadening
mechanisms convolved instead of added. Lines without Stehlé tables change most.

```{image} ../_static/features/hydrogen_br11.png
:class: only-light
:alt: Br 11 in the solar model with the earlier and the new hydrogen line profiles
:target: ../advance/how-to.html#how-to-restore-the-earlier-hydrogen-line-profiles
```

```{image} ../_static/features/hydrogen_br11_dark.png
:class: only-dark
:alt: Br 11 in the solar model with the earlier and the new hydrogen line profiles
:target: ../advance/how-to.html#how-to-restore-the-earlier-hydrogen-line-profiles
```

[What changed and how to restore the earlier profiles](../advance/how-to.md#how-to-restore-the-earlier-hydrogen-line-profiles)

## Other changes that affect results or files

- The first ionization energy of Nb is corrected (6.759 eV instead of
  6.879 eV). Abundances from Nb I lines rise by roughly 0.1–0.15 dex for
  4500–6500 K.
- The atomic weights of Yb (170.040 to 173.040) and Pa (230.040 to 231.036) are
  corrected, which narrows their lines slightly. For Yb II 3694 Å and Yb I
  3988 Å in a solar model with 1 km/s microturbulence, the normalized flux
  changes by at most 0.005.
- Loading a `.sme` file no longer runs code named in the file; some old files
  need `allow_pickle=True`.
- Fitting the wavelength of a line, and synthesis with a line list that is not
  sorted, now work. Updating single lines also works beyond 32767 lines.

## Also new

- Native Windows x64 wheels (Python 3.12), attached to the GitHub releases. See
  [installation](../getting_started/installation.md#native-windows-wheel).

The complete list is in the [release notes](https://github.com/SpectroscopyMadeEasy/PySME/releases).
