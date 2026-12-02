# Isotope populations and oscillator strengths

## Population and mass of a component

SMElib supplies the unsplit parent population divided by its partition
function, {math}`n_p/Q_p`, at each atmospheric depth. For a neutral
heteronuclear diatomic, the population factor for a line of isotopologue
{math}`i` is

```{math}
\frac{n_i}{Q_i} = \frac{n_p}{Q_p}\, f\, r^{3/2}\exp(B/T),
\qquad r = \frac{\mu_p}{\mu_i}, \qquad
\mu = \frac{m_1 m_2}{m_1+m_2}.
```

Here {math}`T` is the local temperature and {math}`f` is the product of the
two site number fractions. The free atoms are assumed to have the specified
elemental isotope mixture. PySME uses the principal isotopologue as the mass
reference, e.g. ¹²C¹⁴N for CN and ¹²C¹⁶O for CO. In the harmonic
approximation the difference between the parent and component vibrational
zero-point energies gives

```{math}
\Delta\tilde\nu_{\rm ZPE} = \frac{\omega_{e,p}}{2}\bigl(1-\sqrt{r}\bigr),
\qquad B = \frac{hc}{k_{\rm B}}\,\Delta\tilde\nu_{\rm ZPE}.
```

Use consistent wavenumber units for the parent vibrational constant
{math}`\omega_{e,p}` and for {math}`hc/k_{\rm B}`, so that {math}`B` is in K.
The parent has {math}`r=1` and {math}`B=0`. Lower-level energies must be
relative to each isotopologue's own ground state, with consistent statistical
weights. At fixed free-atom densities the molecular partition functions cancel in
the ratio of the two population factors. SMElib solves the equation of state
for the parent species and applies the correction only to the line opacity.

The reduced mass enters the population factor. The **total** component mass
{math}`m_1+m_2` enters the thermal Doppler width and the relative velocity
used for Anstee–Barklem–O'Mara broadening. For a labelled atom the population
factor is just its isotope fraction, and the broadening uses the nuclide mass.
PySME uses NIST nuclide masses, Barklem & Collet diatomic constants and
AGSS09 Solar System fractions as the default mixture.

## Reversing a scaled VALD oscillator strength

For a declared scaled file, the intrinsic component strength is

```{math}
\log_{10}(gf)_{\rm intrinsic} = \log_{10}(gf)_{\rm file} - \log_{10} f_{\rm ref}.
```

PySME matches the literal `gf:` source token, parent species and mass tag. The
registered weight is the product of the AGSS09 fractions for the named sites.
The table gives the residual in log gf after reversal, relative to the
unscaled extract or the indicated source. Hyperfine component weights stay in gf.

| gf source | Parent | VALD tag | Comparison after reversal (dex) |
| --- | --- | --- | --- |
| `BRW` | CN 1 | `(12)C(14)N` | Within 0.0005 of unscaled lines at 3569 Å. |
| `KCN` | CN 1 | `(12)C(14)N` | Median −0.00017 for 3,905 Kurucz pairs. |
| `SLRB` | CN 1 | `(13)C(14)N` | Median +0.00205 for 116 optical pairs with Sneden et al. (2014). |
| `SLRBB` | CN 1 | `(13)C(14)N` | Median +0.00216 for 40,296 infrared pairs with Sneden et al. (2014). |
| `KCO` | CO 1 | `(12)C(16)O` | Median −0.00013 for 20,777 Kurucz pairs. |
| `KCO` | CO 1 | `(13)C(16)O` | Median +0.00220 for 20,442 Kurucz pairs. |
| `KCO` | CO 1 | `(12)C(18)O` | Median +0.00080 for 20,423 Kurucz pairs. |
| `KMGH` | MgH 1 | `(24)MgH` | Within 0.0005 of unscaled lines at 6556 Å using the Mg fraction alone. |

For `KMGH` only the Mg weight is resolved at the printed precision. Reversal
recovers a gf for `(24)MgH`, but the missing H mass still makes the component
partially labelled. The AGSS09 products for `SLRBB` ¹²C¹⁵N and `KCO` ¹²C¹⁷O
gave median residuals of −0.09001 and −0.00581 dex. Neither has a rule.
Rare `KCN` tags (¹³C¹⁴N, ¹²C¹⁵N) were absent from the comparison. Scaled
OH, CH and C₂ also lack registered rules. A saved `.sme` file retains its
stored basis. Reread the VALD file to apply the rules at import.

**Choice of gf source.** In the 9360–24240 Å comparison, the reversed `KCO`
log gf values were lower than those in APOGEE DR17 (Li et al. 2015) by a
median of 0.096 dex for ¹²C¹⁶O (2,221 common lines), 0.044 dex for ¹³C¹⁶O
(2,219) and 0.041 dex for ¹²C¹⁸O (2,255). These differences between
isotopologues can bias a fitted ratio even when the reversal recovers the
Kurucz strengths. The reversed `KCN` ¹²C¹⁴N log gf values were **higher**
than DR17 by a median of 0.044 dex on 709 common lines.

## Validation

**Synthetic recovery.** PySME generated noise-free CN spectra at 4000, 4500
and 5000 K, log g = 1.5 and ¹²C/¹³C = 3, 10, 30 or 90. Across 24 fits
using two finite-difference steps, the largest error in the recovered log
ratio was 9 × 10⁻⁸ dex. This tests fitting with the same forward model.

**Closed chemical network.** An isotope-resolved conservation calculation
tested the assumed free-atom mixture in 1,040 cases on 40 fixed MARCS
atmospheres (3500–5500 K, log g = 1–4.5, [M/H] = 0 or −1). At depths with
0.01 ≤ τ₅₀₀₀ ≤ 1, the largest absolute differences in log₁₀(*n/Q*) were
0.0011 dex for the five singly substituted species tested and 0.0021 dex for
¹³C¹⁸O. These differences measure the chemical approximation at fixed
atmospheric structure.

**MOOG equivalent widths.** For each isolated H-band CO or CN line, each
code computed its equivalent width with isotope treatment divided by its
equivalent width with fraction-scaled gf alone. Across 53 lines and 183
line–atmosphere–mixture combinations, the largest difference between these
log ratios was 0.00050 dex with isotope-specific dissociation energies in
MOOG. MOOG uses a population formula of the same form, so the comparison
checks its implementation in PySME. For a model giant at 4250 K, MOOG's
absolute equivalent widths of the parent lines were larger than PySME's by
4.9–8.7% for CO and 13.9–17.3% for CN.

There has been no validation against a stellar spectrum with an independently
known isotope ratio.

## Line selection and cost

A component too weak to select at one mixture can become significant at
another. With a mixture and labelled lines, PySME passes the full input list
to SMElib for internal line preparation. In a 1,315-line window at 5750 K
with a fixed 501-point grid, ordinary selection retained 10 lines and the
AGSS09 calculation retained all 1,315. Repeat synthesis with lines already
loaded took 0.43 s and 3.22 s respectively (medians of three runs).
The cost depends on the line list and selection. [Synthesis performance](synthesis_performance.md)
