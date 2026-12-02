# Isotope mixtures and number ratios

A labelled transition can be synthesized with the abundance and mass of its
isotope component. PySME uses the isotope fraction for an atomic component.
For a supported heteronuclear diatomic molecule such as CN, CH or CO, it uses
the product of the two site fractions and a temperature-dependent correction
to the parent molecular population. The atmosphere and elemental abundances
are held fixed when only the isotope mixture changes.

## Line labels and oscillator strengths

Supply a component wavelength, a mass label for every site (for example
`(13)C(14)N`), and the component oscillator strength. Any hyperfine component
strength must already be included. `ValdFile` reads the isotope tag and the
file's declaration about solar isotope scaling. The filename has no role in
deciding the basis.

- For an explicit unscaled declaration, `gflog` is intrinsic.
- For a scaled declaration, the conversion is
  `gflog_intrinsic = gflog - log10(reference_fraction)`. PySME reverses the
  weighting when it has a verified rule for the gf source, species and tag, or
  when you supply the known weight by tag in `ValdFile(..., reference_fractions=...)`.
  The stored `gflog` keeps its file value.
- A missing or contradictory declaration, or a scaled component with no known
  reference weight, leaves the basis unknown. With isotope treatment enabled,
  a supported component with unknown basis raises an error identifying the row.
  Unlabelled rows retain their file strength. Unsupported labels also retain
  their file strength in synthesis, with a warning giving counts by reason.
  Ratio fitting rejects unsupported or unknown-basis labels of the fitted
  element in the selected fit pixels.

## Set a mixture

`sme.isotopes` defaults to `None`. Assigning `IsotopeMixture()` starts from the
AGSS09 Solar System number fractions. `set_ratios` takes linear number ratios
relative to the specified pivot. This example reads the four-line VALD fixture
from the repository root and inspects the first CN component.

```python
from pysme.isotopes import IsotopeMixture
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure

sme = SME_Structure()
sme.linelist = ValdFile("test/data/isotopes/short-all-unscaled.vald")
sme.isotopes = IsotopeMixture()
sme.isotopes.set_ratios("C", pivot=12, ratios={13: 10})
print(sme.linelist.isotope_label[0], sme.linelist.gf_basis[0])
print(f"File log gf {sme.linelist.gflog[0]:.3f}, intrinsic {sme.atomic[0, 4]:.3f}")
print(f"logiso C 12/13 = {sme['logiso C 12/13']:.3f}")
```

```text
(12)C(14)N reference_scaled
File log gf -1.137, intrinsic -1.131
logiso C 12/13 = 1.000
```

## Fit a ratio

Include `logiso <El> <p>/<i>` in the parameter list passed to `solve`.
The fitted value is $q = \log_{10}[N(p)/N(i)]$, in dex. For example,
`["abund C", "logiso C 12/13"]` fits the total carbon abundance and the
carbon isotope ratio together. Use one pivot per element. Include lines of
both isotopes to constrain their ratio independently of the total abundance.

After a fit, `sme.fitresults.isotope_ratio("logiso C 12/13")` returns the
linear ratio $R=10^q$, its propagated uncertainty, and its correlation with
the fitted elemental abundance (NaN if unavailable). The default propagates
the fit uncertainty. Pass `formal=True` to use the unscaled covariance error
from `formal_uncertainties`. Both use $\sigma_R = \ln(10) R\,\sigma_q$.
Inspect `ratio_flags` under the parameter name. A single isotope family, an
ill-conditioned Jacobian, or proximity to a fit bound can leave the symmetric
ratio uncertainty undefined (NaN).

## Line selection and scope

Isotope synthesis and fitting require a PySME extension and SMElib with the
isotopologue setter and state query. The native integration tests also use
`GetIsotopologueDiagnostic`. With a mixture and labelled rows, synthesis
retains the full input list for internal line preparation so a component can
become strong as its fraction changes. In a 1,315-line window with a fixed
501-point wavelength grid, repeat synthesis with the lines already loaded
took 3.22 s with the AGSS09 mixture and 0.43 s with ordinary selection
(medians of three runs). The cost depends on the line list and selection.

The molecular treatment covers fully labelled, supported heteronuclear
diatomics. Homonuclear molecules, polyatomic molecules and partially labelled
components such as `(48)TiO` are outside its scope. Validation does not cover
Li or Ba isotope analysis with NLTE, D/H, temperatures below 3000 K, or
three-dimensional atmosphere effects.
