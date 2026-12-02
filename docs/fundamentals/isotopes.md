# Isotope mixtures and number ratios

```{admonition} Experimental
Isotope synthesis and fitting require a PySME extension and an SMElib that
provide `SetIsotopologues` and `GetIsotopologueState`.
```

An isotope mixture sets the relative numbers of isotopes within each element.
Changing the mixture holds the total elemental abundances and atmosphere fixed.
For a labelled atomic line PySME uses the isotope's number fraction and mass.
For a molecular line it also corrects the parent population for the
isotopologue's reduced mass and zero-point energy.

For example, in a single layer at 4500 K, the frequency-integrated absorption
of an isolated weak ¹³C¹⁴N or ¹³C¹⁶O line is about 0.025 dex lower than when
only the oscillator strength is scaled by the isotope fractions. For ¹³C¹H the
difference is about 0.003 dex. These values assume a fixed continuum. Line
depths also depend on the width and on transfer through the atmosphere.

## Prepare the line list

Supply a wavelength and oscillator strength for each component, including its
share of any hyperfine splitting. Keep the parent in `species` (e.g. `CN 1`).
The VALD reference field must identify the mass at every site, e.g.
`(13)C(14)N`. An `iso:` citation alone gives no mass number.

`ValdFile` reads the scaling declaration in the file, regardless of its name.

- **Unscaled.** Look for `* oscillator strengths were NOT scaled by the solar isotopic ratios.`
  The file gives intrinsic component strengths and PySME needs no reversal rule.
  For VALD **Extract All** or **Extract Element** by email, put `No isotopic scaling`
  on its own options line, before the wavelength interval. **Extract Stellar**
  lists `isotopic scaling off`. VALD describes solar-fraction scaling for
  molecular isotopologues in its line-list catalogue.
  [Extract All and Element options](https://www.astro.uu.se/valdwiki/presformat_output) ·
  [Extract Stellar options](https://www.astro.uu.se/valdwiki/select_output) ·
  [Molecular data](https://www.astro.uu.se/valdwiki/VALD3linelists#Molecular_data)
- **Scaled.** PySME subtracts the log of the reference fraction from the file
  log gf before applying the requested mixture. It has reversal rules for
  specific CN (`BRW`, `KCN`, `SLRB`, `SLRBB`), CO (`KCO`) and MgH
  (`KMGH`) tags. See the [rules and their accuracy](../advance/isotope_gf.md).
  If you know the original weight, pass it by tag, e.g.
  `ValdFile(path, reference_fractions={"(13)C(14)N": f_ref})`.
  Use the positive **linear weight used in the extraction** (at most one).
  This overrides the rule for every matching tag in that file.
- **Unknown.** A missing or contradictory declaration leaves the basis unknown,
  as does a scaled component with no known weight. Check the extraction or
  obtain intrinsic strengths. Never delete refused lines to get past the
  error. Their absorption would be missing from the model.

## Synthesize two mixtures

Run either example from the repository root. Both use
`test/data/isotopes/ir-reversal.vald` and the PySME atmosphere grid
`marcs2012.sav`. This two-line experiment takes both transitions in the
9359.8–9360.4 Å interval, one from each carbon isotope. All other elements keep
the Asplund et al. (2009, AGSS09) Solar System mixture. `set_ratios` takes the
linear number ratio of the pivot to the named isotope.

```python
import numpy as np
from pysme.isotopes import IsotopeMixture
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure
from pysme.synthesize import synthesize_spectrum

sme = SME_Structure()
sme.teff, sme.logg, sme.monh = 4500, 1.5, 0.0
sme.atmo.source = "marcs2012.sav"
sme["abund C"], sme["abund N"] = 9.0, 8.7
lines = ValdFile("test/data/isotopes/ir-reversal.vald")
wave = np.linspace(9359.8, 9360.4, 301)
sme.linelist = lines[(lines.wlcent >= wave[0]) & (lines.wlcent <= wave[-1])]
sme.wave, sme.wint = [wave], [wave.copy()]
sme.isotopes = IsotopeMixture()

flux = {}
for ratio in (90, 10):
    sme.isotopes.set_ratios("C", pivot=12, ratios={13: ratio})
    synthesize_spectrum(sme)
    flux[ratio] = sme.synth[0].copy()

print(f"Maximum change in normalized flux = {np.max(abs(flux[10] - flux[90])):.6f}")
```

Printed output

```text
Maximum change in normalized flux = 0.016824
```

## Fit carbon abundance and isotope ratio

This example synthesizes a noise-free spectrum with ¹²C/¹³C = 10, assigns
equal pixel uncertainties and fits from a different starting mixture and
abundance. It demonstrates the fitting interface. Using the same model to
generate and fit the spectrum does not test its physical accuracy.

```python
import numpy as np
from pysme.isotopes import IsotopeMixture
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure
from pysme.solve import solve
from pysme.synthesize import synthesize_spectrum

sme = SME_Structure()
sme.teff, sme.logg, sme.monh = 4500, 1.5, 0.0
sme.atmo.source = "marcs2012.sav"
sme["abund C"], sme["abund N"] = 9.0, 8.7
lines = ValdFile("test/data/isotopes/ir-reversal.vald")
wave = np.linspace(9359.8, 9360.4, 301)
sme.linelist = lines[(lines.wlcent >= wave[0]) & (lines.wlcent <= wave[-1])]
sme.wave, sme.wint = [wave], [wave.copy()]
sme.accrt = 1e-10
sme.isotopes = IsotopeMixture()

sme.isotopes.set_ratios("C", pivot=12, ratios={13: 10})
synthesize_spectrum(sme)
sme.spec = [sme.synth[0].copy()]
sme.uncs = [np.full(wave.size, 1e-4)]
sme.mask = [np.ones(wave.size, dtype=int)]
sme.cscale_flag = "none"

name = "logiso C 12/13"
sme["abund C"], sme[name] = 8.98, 1.1
solve(sme, ["abund C", "logiso C 12/13"])
fit = sme.fitresults
ratio, sigma, corr = fit.isotope_ratio(name, formal=True)
print(f"A(C) = {sme['abund C']:.3f}, ratio = {ratio:.3f} +/- {sigma:.3f}")
print(f"Formal error in log ratio = {fit.formal_uncertainties[1]:.5f} dex")
print(f"Correlation = {corr:.3f}, flags = {fit.ratio_flags[name]}")
```

Printed output

```text
A(C) = 9.000, ratio = 10.000 +/- 0.191
Formal error in log ratio = 0.00830 dex
Correlation = -0.999, flags = []
```

## Read the results

`logiso C 12/13` fits the base-10 log ratio *q* in dex. Use one pivot per
element. `isotope_ratio(name)` returns the linear ratio {math}`R=10^q`, its
propagated error and the correlation of *q* with the fitted abundance of that
element (NaN if unavailable). The default error uses `fit_uncertainties`,
scaled by the square root of reduced chi-square. With `formal=True` it uses
the unscaled covariance errors in `formal_uncertainties`. In both cases
{math}`\sigma_R=\ln(10)\,R\,\sigma_q`.

| Entry in `ratio_flags[name]` | Meaning |
| --- | --- |
| `near-singular Jacobian` | The weighted derivatives cannot separate the fitted parameters reliably. |
| `single isotope family` | Only one mass of the element occurs among the selected labels, its abundance is also free, and there is no selected unlabelled atomic line of that element to constrain the abundance. |
| `at bound` | The ratio parameter reached an active fit bound. |
| `within one difference step of bound` | The fitted log ratio lies within one finite-difference step of a bound. |
| `abund C at bound` (or the corresponding element) | The fitted abundance of the ratio's own element reached an active bound. |

A flag leaves the fitted value available and sets its symmetric uncertainty to
NaN. An empty list can still accompany a strong abundance–ratio correlation,
as in the example. A nitrogen abundance at its bound does not appear in the
carbon-ratio flags. Inspect the other fitted parameters and their bounds.
CN line strengths depend on both C and N, and CO on both C and O. Constrain
both abundances with other lines where possible.

## Messages you may see

- **Unknown basis.** For example, `row 2 (CN 1, 9360.85712 A, (12)C(15)N): unknown gf basis: need an unscaled declaration or a verified positive reference weight`.
  Synthesis checks supported components throughout the supplied list, even
  outside the fit mask. Resolve their basis before synthesis.
- **Unsupported label in a ratio fit.** The solver checks lines of the fitted
  element whose centres fall on selected fit pixels. Even a background line
  such as `(12)C(12)C` can stop a carbon fit with `homonuclear`. Keep the
  line in the line list, and fit a different window or mask the pixels
  affected by the blend, including its centre. A ratio that depends on those
  pixels cannot be fitted with this line list; synthesis with a fixed mixture
  still works.
- **Synthesis warning.** For example, `Keeping original gf for unsupported isotope labels: homonuclear=1`.
  Counts are grouped by reason. These lines contribute with their file gf and
  parent mass and population, without responding to the isotope mixture.
- **KCO warning.** A ratio fit reports how many lines on its selected pixels
  used a `KCO` reversal rule. The recovered Kurucz strengths differ from the
  APOGEE DR17 CO strengths by different amounts for each isotopologue.
  [Measured offsets](../advance/isotope_gf.md)

## Scope and limits

`sme.isotopes` defaults to `None`. With a mixture, unlabelled lines keep
their file strengths. The molecular treatment covers fully labelled, neutral
heteronuclear diatomics with tabulated constants. Partial tags such as
`(48)TiO`, homonuclear molecules and polyatomics lack this treatment.
Isotope-specific NLTE (including Li and Ba), D/H, temperatures below 3000 K
and 3D line asymmetries are outside the validation. Component wavelengths,
strengths and completeness depend on the input line list.
[Population model and validation](../advance/isotope_gf.md)
