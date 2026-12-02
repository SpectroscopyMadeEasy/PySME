# The SME Structure

The SME structure contains all the information necessary to run PySME.  
It is by design similar to the IDL structure of SME, but with a lot of
changes for ease of use. Note that some parameters depend on the number of
segments in the observation. When creating a new structure it is therefore
recommended to define the wavelengths first.

## Stellar Parameters

Stellar parameters describe the star in general and are usually what we want to fit.

- `teff`: The effective temperature of the star in **Kelvin**.
- `logg`: The surface gravity of the star in log (cgs).
- `monh`: The overall metallicity of the star in log₁₀ relative to the individual abundances (see {ref}`abund`).
- `vsini`: The (projected) rotation velocity in km s⁻¹. Describes the rotational broadening.  
  - If `vsini` is non-zero, you should set several values for `mu`.
- `vmic`: The micro-turbulence velocity in km s⁻¹. Describes turbulence on scales **smaller** than the photon mean free path, adding additional line broadening.
- `vmac`: The macro-turbulence velocity in km s⁻¹. Describes turbulence on scales **larger** than the photon mean free path, also contributing to broadening.
- `mu`: Limb-angle values ($\mu = \cos\theta$) at which the radiative-transfer calculation is performed. $\mu = 1$ corresponds to disk center, $0$ to the limb.
  - `mu_dynamic`: If `True`, `mu` is recomputed from the atmosphere's depth grid every time the atmosphere is (re)computed, overwriting whatever `mu` was set to. Requires a spherical (SPH) atmosphere; raises an error at synthesis time for plane-parallel (PP) models. Default `False`, in which case `mu` is used exactly as given.
  - `nmu_dyn`: `[n_non_grazing, n_grazing]` ray counts used when `mu_dynamic` is `True`; ignored (and never validated) when `mu_dynamic` is `False`. Must be two positive integers with a sum of at most 77 (SMElib's `MUSIZE`), and `n_grazing` at most `ndep - 2`, when actually used, or synthesis raises an error. Default `[15, 15]`.

## Radial velocity and Continuum

The radial velocity and continuum shift the continuum
in wavelength and intensity direction respectively.
How to best handle them often depends on the situation
and the quality of the observation data. Therefore
PySME has many options to determine them.

- `cscale`: The polynomial parameters for each segment, that are applied to the synthetic spectrum to match the observation.
    - The polynomial is calculated using the wavelength grid of the observation, shifted so that the first point is 0. I.e. the polynomial is f(wave - wave[0]).
    - This is usually best interpreted as a synthetic-to-observation correction, not automatically as the true observed-spectrum continuum.
- `vrad`: The radial velocity in km/s that was applied to each segment of the synthethized spectrum to match the observation.
- `cscale_flag`: Determines how the continuum is fitted, or if it is fitted at all.
    - none: No continuum correction
    - fix: Use whatever continuum scale has been set, but don't change it.
    - constant: scale everything by a factor
    - linear: First order polynomial, i.e. a straight line
    - quadratic: Second order polynomial
- `cscale_type`: Determines how the correction is estimated.
    - `mask`: fit from continuum-mask pixels
    - `match`: fit by matching synthetic to observation over good pixels
    - `match+mask`: match synthetic to observation over continuum-mask pixels
    - `matchlines` / `matchlines+mask`: line-driven matching variants
    - `spline` / `spline+mask`: spline-based matching variants
- `vrad_flag`: Determines how the radial velocity is fitted, or if it is fitted at all.
    - none: No radial velocity fitting
    - fix: Use the set value for the radial velocity, but don't change it
    - each: Fit each wavelength segment individally
    - whole: Fit the whole spectrum at once


## Spectra

Spectra are given as a list of arrays[^iliffe], where each array represents
one wavelength segment of the spectrum. If there is only one segment,
the list will only have one element. For legacy reasons there is also
an interface to the 'old' system and names (e.g. smod instead of synth)
from IDL SME. It is recommend however to use the new variables.

:wave: The wavelength grid of the observation and/or the synthetic spectrum
:spec: The observed spectrum
:uncs:
    The uncertainties of the observed spectrum. If None will use
    uncertainty 1 for all points.
:mask:
    The pixel mask for the observation, with defination of 0 as bad pixel, 1 as line pixel, 2 as continuum pixel, and 4 as vrad pixel. The masks are additive, i.e., you can set mask value to 5 for line and vrad pixel. Only the good pixels will contribute to the fit, but the synthetic spectrum will still be calculated.
    Note that ``dtype`` of ``sme.mask`` must be int.
:synth: The synthetic spectrum

:wran:
    The first and last wavelength of each segment. You only need
    this if you dont have an observation and dont want to
    specify the exact wavelength grid of the synthetic
    observation. Note that this is not an Illiffe vector.
:wint:
    Optional fixed wavelength grid passed directly to SMElib `Transf` for each segment.
    Accepts the same segment-aware input styles as `wave`:
    `numpy.ndarray` (single segment), `list` of arrays (multi-segment),
    or `Iliffe_vector`.
    If provided, `sme.wint[segment]` is used directly for synthesis.
    If not provided, PySME can reuse an internally cached adaptive grid
    when `reuse_wavelength_grid=True`; otherwise SMElib computes a new
    adaptive grid.
    Supplying `wave` alone does not set this fixed transfer grid.
:sint:
    Line-plus-continuum specific intensities on `wint`, stored per segment
    when `specific_intensities_only=True`.
:cint:
    Continuum specific intensities on `wint`, stored per segment when
    `specific_intensities_only=True`.
:continuum_scattering_mode:
    Integer selecting the continuum source used during synthesis for plane-parallel and spherical atmospheres.
    Mode `0` (the default) uses the Planck source and keeps the historical PySME behavior.
    Mode `1` uses the deprecated continuum-only scattering source.
    Mode `2` is the recommended scattering treatment and includes line opacity and emissivity in the source iteration.
    It has no effect while NLTE departure coefficients are loaded; PySME then warns.
:continuum_scattering_source:
    Deprecated Boolean alias. Setting it to `False` selects mode `0`; setting it to `True` selects mode `1` and emits a deprecation warning.
    New code should set `continuum_scattering_mode`, normally to `2` when scattering is required.


## Abundance

The individal abundances are stored in a seperate Abundance
object, which shares the same metallicity as the overall structure.
For more detailed information see [](abundance).

:abund: The abundance object

## Linelist

The sme structure does contain the whole linelist in the linelist property.
For legacy reasons, it also provides direct access to
the 'species' and 'atomic' arrays. They refer directly to the linelist however.
For more detailed information see [](../fundamentals/linelist.md).

:linelist: The linelist object
:species: Names of the species of each spectral line
:atomic:
    Atomic linelist data with columns "atom_number", "ionization",
    "wlcent", "excit", "gflog", "gamrad", "gamqst", "gamvw"

## Atmosphere

Unlike the linelist the atmosphere is stored in an external file,
that is only referenced by name in the structure.
For more detailed information see [](atmosphere).

:atmo: The atmosphere object

## NLTE

Unlike the linelist, but similar to the atmosphere, the NLTE
parameters are stored in external tables, which are only referenced
by name. For more detailed information see [](nlte).

:nlte: The NLTE object

## Instrument Parameters

PySME can also model instrumental broadening as part of the
spectral synthesis. For this you need to specify the resolution
and the broadening method to use.

:ipres: The resolution of the instrument to simulate
:iptype:
    The broadening profile of the instrument.
    One of "gauss", "sinc", "table"
:ip_x:
    The x points of the instrument profile.
    Only relevant if iptype is 'table'.
:ip_y:
    The y points of the instrument profile.
    Only relevant if iptype is 'table'.

## Fitresults

:fitparameters:
    The fitparameters used for the fitting.
    See [fitparameters](../concepts/fitparameters.md).
:fitresults: The fitresults object. See [fitresults](../concepts/fitresults.md).

## System Information

The sme structure does contain information about the host system.
E.g. which operating system was used. This is mostly for
legacy reasons, and potential debugging information.
For more information see [system_info](../concepts/system_info.md).

:system_info: The system information object. It replaces the idlver object.

## Other Parameters

:gam6: van der Waals scaling factor (usually 1)
:h2broad: flag determing whether to use H2 broadening or not (usually True)
:h_line_profile:
    Hydrogen line profiles. The default `convolved` (SMElib >= 6.13.22)
    convolves the broadening mechanisms (Doppler, Stark, radiative, resonance
    and van der Waals) instead of adding them. `legacy` gives the earlier
    construction of the profiles:

    ```python
    sme.h_line_profile = "legacy"
    ```

    The other corrections in SMElib 6.13.22 (for example the scaling of the
    Stehlé profiles above their last tabulated density) apply in both modes.
    The wavelength medium of the hydrogen lines and the hydrogen continuum is
    taken from `sme.linelist.medium` (`"air"` or `"vac"`); line lists without
    a medium are taken as air (above 2000 Å), as for VALD.
:h_occupation:
    Occupation probabilities of the H I levels (Hummer & Mihalas 1988), off by
    default. When on, each hydrogen line is weakened by the occupation
    probability of its upper level, the tabulated profiles are cut at the
    series limit, and the absorption from dissolved levels (pseudo-continuum
    below the Balmer, Paschen, ... edges) is added to the continuum.
:h_occupation_neutral_scale:
    Scale of the neutral-perturber (hard-sphere) term of the occupation
    probabilities when `h_occupation` is on. `0` (default) keeps only the
    charged-perturber term; `1` is the Hummer & Mihalas (1988) value.
:h_tb09:
    Balmer lines H10–H22: blend the Stehlé & Hutcheon profiles with those of
    Tremblay & Bergeron (2009), which include the non-ideal (Hummer & Mihalas
    critical field) cut and are computed 0.5–1.5 dex beyond Stehlé's last
    tabulated density (the Inglis–Teller limit). Off by default; requires
    SMElib >= 6.13.23 and the TB09 table (`h_tb09_file`). Meant to be
    used with `h_occupation`:

    ```python
    sme.h_occupation = True
    sme.h_tb09 = True
    sme.h_tb09_file = "/path/to/synspec/data/tremblay.dat"
    ```
:h_tb09_window:
    `(dlo, dhi)` in dex below each line's last tabulated Stehlé density: the
    TB09 weight rises smoothly (3t² − 2t³) from 0 at `dlo` to 1 at `dhi`.
    Default `(2.0, 1.5)`, the values that fitted H10–H22 in metal-poor dwarfs
    and DESI turnoff stars best.
:h_tb09_file:
    Path of the TB09 table as distributed with SYNSPEC (`data/tremblay.dat`,
    used unchanged), or `None` for `tremblay.dat` in the SMElib data
    directory. The table is not distributed with PySME: it is `data/tremblay.dat`
    in the [TLUSTY 208 / SYNSPEC 54 package](https://www.as.arizona.edu/~hubeny/tlusty208-package/tl208-s54.tar.gz)
    (12 MB archive), also available from P.-E. Tremblay's
    [model grids](https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/).
    Cite Tremblay & Bergeron (2009, ApJ 696, 1755) when using it.
:h_stark_convolution:
    Deprecated, no effect. SMElib >= 6.13.22 convolves the Stark profiles of
    all lines computed with HLINOP; use `h_line_profile = "legacy"` for the
    earlier profiles.
:accrt:
    Default local line-to-continuum opacity-ratio threshold used to determine
    finite physical line-validity ranges.
    ALMAX line selection also uses this value unless
    `line_select_almax_threshold` is set explicitly; that override is passed to
    the ALMAX/range precomputation. It is not a bound on the error of the final
    synthesized spectrum and does not control wavelength-grid accuracy.
:accwi:
    Threshold for SMElib's adaptive wavelength-grid heuristic. The heuristic
    compares a newly synthesized midpoint intensity with a linear midpoint
    estimate (including a small endpoint-slope term) for the disk-center
    (largest `mu`) ray.
    With precomputed ALMAX/CDR line information it controls only generation-
    batched wavelength refinement and does not change the active line mask.
    It is ignored when a fixed `sme.wint` is supplied and is not a global
    interpolation-error guarantee.
:transfer_grid_method:
    Selects the plane-parallel or spherical adaptive transfer implementation. `batched`
    (default) evaluates complete refinement generations with immutable
    precomputed ALMAX/CDR masks and physical ranges. `legacy` retains the
    sequential RKINTS implementation for compatibility and reference tests.
    It has no effect when a fixed `sme.wint` is supplied.
:continuum_grid:
    Continuum-opacity evaluation mode. `adaptive` (default) uses the
    edge-aware adaptive cache; `exact` evaluates the continuum exactly at
    every query; a positive number selects a fixed edge-aware spacing in A.
:continuum_grid_base_step:
    Nominal adaptive continuum-grid spacing in A (default `1.0`).
:continuum_grid_rtol:
    Local adaptive continuum interpolation tolerance relative to total
    extinction (default `1e-3`). It is not a global flux-error bound.
:continuum_grid_min_step:
    Minimum recursive continuum-grid interval width in A (default `1e-3`).
:version: The version of sme used to create this structure and spectrum
:id:
    The date and time when this structure or the
    last synthetic spectrum was created

[^iliffe]: They are called Illiffe vectors in the code, and they were that in IDL. But they are technically not Illiffe vectors anymore, but just lists of individal numpy arrays.
