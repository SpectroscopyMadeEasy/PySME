# NLTE grids

Non Local Thermal Equilibrium (NLTE) calculations are important to accuarately fit certain lines.
PySME supports them using pre-computed grids of NLTE departure coefficients, which need to be created for every element. 
For common elements PySME provides grids (see below) via the LFS (see [](lfs.md)). 
If any of these grids are used, please kindly take care to cite the papers describing the NLTE models and departure coefficient calculations.

```{warning}
PySME versions from v0.4.151 through v1.1.0 contain a line-indexing defect
that can assign NLTE departure coefficients to the wrong transitions when
SMElib discards transitions with unsupported ionization stages. These releases
are no longer recommended for scientific NLTE synthesis. Upgrade to v1.1.1 or
later and rerun affected NLTE calculations.
```

NLTE calculations need to be specified for each element they are supposed to be used for individually using `sme.nlte.set_nlte(el, grid)` (the `grid` can be omitted if there is a grid in lfs).
Similarly they can be disabled for each element using `sme.nlte.remove_nlte(el)`, where sme is your SME structure.
If no element is set to NLTE in the structure PySME will perform
LTE calculations only.

## Fields of NLTE object

- `elements`: The elements for which NLTE has been activated
- `grids`: The grid file that is used for each active element
- `subgrid_size`: A small segment of the NLTE grid will be cached in memory
    to speed up calculations. This sets the size of that cache
    by defining the number of points in each
    axis (rabund, teff, logg, monh).
- `flags`: After synthesis, all lines are flagged according to whether they used NLTE

## Grid interpolation

The grid has 6 dimensions.

- teff: Effective Temperature
- logg: Surface Gravity
- monh: Overall Metallicity
- rabund: relative abundance of that element
- depth: optical depth in the atmosphere
- departure coefficients:
    The NLTE departure coefficients describing how much
    it varies from the LTE calculation

For each grid model, we first interpolate the departure coefficients to the
depth scale of the model atmosphere (see [](atmosphere)). We then perform linear
interpolation to the stellar parameters and the abundance we want to model.

### Safe interpolation (opt-in)

By default the interpolation is as in PySME 1.3.0rc4: a cubic spline through
the coefficients along depth, linear extrapolation outside the grid in `teff`,
`logg`, `monh` and the relative abundance, and use of grid nodes that were never
computed as if they were data. These can give negative coefficients, use values
the grid does not provide, or pull the coefficients towards LTE without a
message. The option

```python
sme.nlte.safe_interpolation = True
```

changes three things. It is off by default so that results do not change, and
it is meant to become the default in the next major version.

```{image} ../_static/features/nlte_safe_interpolation.png
:alt: NLTE grid coverage and the effect of the fill values on one departure coefficient
```

The <a href="../_static/features/nlte_grid_coverage.html">interactive map</a> shows the computed, filled and uncovered nodes for every [M/H].

[Coherent continuum scattering](../advance/how-to.md#how-to-include-coherent-continuum-scattering-in-the-continuum-source)
(`continuum_scattering_mode = 2`) can be used with NLTE only when this option is on.

- **No extrapolation.** If `teff`, `logg`, `monh` or the relative abundance is
  outside the grid, the element is computed in LTE (see
  [](#fallback-behaviour-and-strict-mode)).
- **Logarithm along depth.** The logarithm of the departure coefficients is
  interpolated linearly to the depth scale of the model atmosphere. Departure
  coefficients can change by many orders of magnitude between depth points, and
  this keeps them positive. Outside the depth range of the grid model, the value
  at its edge is used.
- **Nodes that were not computed.** The NLTE grids contain nodes where no model
  was computed (the MARCS atmosphere does not exist there, for example hot stars
  of low gravity). Most grids store `b = 1` at every level and depth for them;
  some have no record at all. These are fill values, not data.
    - A missing node with at most 2 missing nodes in a row along `teff` or `logg`
      (along `monh` only if neither works) is filled by interpolating the
      logarithm of the coefficients between the nearest computed nodes on both
      sides. If `teff` and `logg` both work, the direction with fewer missing
      nodes is used, and the mean of the two if they are equal.
    - A cell of the grid with a missing node that cannot be filled (3 or more
      missing in a row, or no computed node on one side) is not covered: the
      element is computed in LTE, as outside the grid. Nodes that carry no weight
      at the requested point do not count.

Here "computed" means that the node holds coefficients other than all ones. The
filling is applied while a part of the grid is read into memory and does not
change the grid file. The positions of the missing nodes are the same for all
elements on the nodes they share; for the rule and the nodes affected see the
coverage page of the grids.

We then use the linelist to find only the relevant transitions in the grid,
and pass the departure coefficients for each line to the C library.

## Line-list indexing during NLTE synthesis

PySME keeps the user's Python line list unchanged during synthesis. SMElib may
discard transitions with unsupported ionization stages and stores the retained
transitions in a compact internal line list. PySME maps indices from the
original or dynamically selected Python line-list view to this compact SMElib
index space before assigning NLTE departure coefficients. Users do not need to
prefilter their line lists to keep the two index spaces aligned.

After synthesis, `sme.nlte.flags` is a boolean array aligned with the complete
Python line list. `True` means that the line used NLTE departure coefficients;
`False` includes lines treated in LTE as well as lines that were not included
in the current synthesis pass. Use the `nlte_flag` line-list column when these
cases need to be distinguished.

## NLTE flags in line list

PySME provides information on whether a line is synthesized in NLTE through the `nlte_flag` column in the line list.

- `1`: this line was synthesized in NLTE.
- `0`: this line was synthesized in LTE.
- `-1`: this line was not included in the current synthesis pass, either
  because it was not selected or because SMElib discarded it (see
  [](../advance/line_filtering.md)).

## Recommended and default grids

| Element | Grid name | Zenodo version | Citation |
|:---:|:---:|:---:|:---:|
| H | `nlte_H_pysme.grd` | 6 | [Zhou et al. 2023](https://ui.adsabs.harvard.edu/abs/2023A%26A...677A..98Z) |
| Li | `nlte_Li_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| C | `nlte_C_pysme.grd` | 2 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| N | `nlte_N_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| O | `nlte_O_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Na | `nlte_Na_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Mg | `nlte_Mg_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Al | `nlte_Al_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Si | `nlte_Si_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| S | `nlte_S_pysme.grd` | 7 | [Amarsi et al. 2025](https://ui.adsabs.harvard.edu/abs/2025A%26A...703A..35A/abstract) |
| K | `nlte_K_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Ca | `nlte_Ca_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Ti | `nlte_Ti_pysme.grd` | 6 | [Mallinson et al. 2024](https://ui.adsabs.harvard.edu/abs/2024A%26A...687A...5M) |
| Mn | `nlte_Mn_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Fe | `nlte_Fe_pysme.grd` | 4 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |
| Cu | `nlte_Cu_pysme.grd` | 6 | [Caliskan et al. 2025](https://ui.adsabs.harvard.edu/abs/2025A%26A...696A.210C/abstract) |
| Ba | `nlte_Ba_pysme.grd` | 3 | [Amarsi et al. 2020](https://ui.adsabs.harvard.edu/abs/2020A%26A...642A..62A) |

All recommended/default grids are available in the [Zenodo Grid/NLTE record family](https://zenodo.org/records/3888393). Older Zenodo versions often distribute PySME grids as `.tar.gz`, while newer versions may provide direct `.grd` files.

PySME also maintains an NADC mirror page for packaged atmosphere and NLTE data files at <https://nadc.china-vo.org/res/r101793/>.

For the default `nlte_*_pysme.grd` pointers shipped with PySME, the preferred source order is:

- most legacy default grids: `NADC -> Uppsala -> Zenodo`
- `H`: `NADC -> Zenodo`
- `Ti`: `NADC -> Uppsala -> Zenodo`
- `S`: `NADC -> Zenodo`
- `Cu`: `NADC -> Zenodo`

The order above is implemented in `datafiles_nlte.json` using ordered pointer lists. Relative paths are expanded against path-compatible mirrors such as Uppsala, while NADC and Zenodo entries are usually provided as explicit download URLs.

For checksum metadata in `datafiles_nlte.json`, PySME validates the downloaded object named by the pointer URL itself. In practice this means:

- Zenodo `.tar.gz` links are validated as tarballs before extraction.
- Zenodo direct `.grd` links are validated as downloaded `.grd` files.
- Mirror-relative `.grd.gz` entries are validated as downloaded gzip payloads.

Zenodo commonly publishes `md5` and `size` for hosted files, so those are the most practical validation fields to add first for Zenodo-backed NLTE pointers.

## Fallback behaviour and strict mode

By default, PySME treats requested NLTE as a best-effort enhancement. If NLTE was requested but cannot be applied for the current synthesis, PySME logs a warning and continues in LTE for the affected case.

This LTE fallback currently happens in cases such as:

- the line list is short-format VALD data and therefore lacks the level metadata required for NLTE matching
- an element was requested for NLTE, but no usable NLTE lines were matched for that element in the current line list
- with `sme.nlte.safe_interpolation = True`: the effective temperature, gravity, metallicity or relative abundance is outside the NLTE grid of an element
- with `sme.nlte.safe_interpolation = True`: the requested point lies in a cell of the grid that depends on a node that was not computed and could not be filled (see [](#safe-interpolation-opt-in))

In the last case only the current synthesis uses LTE. The element stays in
`sme.nlte`, and NLTE is applied again once the grid covers the parameters. The
warning is repeated only after the parameters have been back inside the grid or
have left it in a different direction. The lines of that element are not marked
in `sme.nlte.flags`. A fit whose parameters cross a grid edge switches between
NLTE and LTE there, so the synthetic spectrum can change abruptly; check the
warnings of such fits.

If you want these situations to stop the run instead of silently proceeding in LTE, enable strict mode:

```python
sme.nlte.strict = True
```

When `sme.nlte.strict` is `True`, PySME raises an exception instead of falling back to LTE for those requested-NLTE cases.

## Deprecated grids

  - H 
    - marcs2012_H2018.grd
  - Li
    - marcs2012_Li.grd [(Lind et al. 2009)](https://ui.adsabs.harvard.edu/abs/2009A%26A...503..541L)
    - marcs2012_Li2009.grd [(Lind et al. 2009)](https://ui.adsabs.harvard.edu/abs/2009A%26A...503..541L)
    - nlte_Li_multi.grd
  - C
    - marcs2012_C.grd
  - N 
    - marcs2012_N.grd
  - O
    - marcs2012p_t1.0_O.grd [(Sitnova et al. 2013)](https://ui.adsabs.harvard.edu/abs/2013AstL...39..126S)
    - marcs2012_O2015.grd [(Amarsi et al. 2016b)](https://ui.adsabs.harvard.edu/abs/2016MNRAS.455.3735A)
    - marcs2012_O.grd
  - Na
    - marcs2012p_t1.0_Na.grd [(Mashonkina et al. 2001)](https://ui.adsabs.harvard.edu/abs/2000ARep...44..790M)
    - marcs2012_Na.grd [(Lind et al. 2011)](https://ui.adsabs.harvard.edu/abs/2011A%26A...528A.103L)
    - marcs2012_Na2011.grd [(Lind et al. 2011)](https://ui.adsabs.harvard.edu/abs/2011A%26A...528A.103L)
    - nlte_Na_multi_full.grd
    - nlte_Na_multi_sun.grd
  - Al 
    - marcs2012_Al.grd
    - marcs2012_Al2017.grd
  - Mg
    - marcs2012_Mg2016.grd [(Osorio et al. 2016)](https://ui.adsabs.harvard.edu/abs/2016A%26A...586A.120O)
    - marcs2012_Mg.grd
  - Si
    - marcs2012_Si2016.grd [(Amarsi & Asplund 2017)](https://ui.adsabs.harvard.edu/abs/2017MNRAS.464..264A)
    - marcs2012_Si.grd
  - K
    - marcs2012_K.grd
  - Ca
    - marcs2012s_t2.0_Ca.grd [(Mashonkina et al. 2007)](https://ui.adsabs.harvard.edu/abs/2007A%26A...461..261M)
    - marcs2012p_t1.0_Ca.grd [(Mashonkina et al. 2017)](https://ui.adsabs.harvard.edu/abs/2007A%26A...461..261M)
    - marcs2012_Ca.grd
  - Ti
    - marcs2012s_t2.0_Ti.grd [(Sitnova et al. 2016)](https://ui.adsabs.harvard.edu/abs/2016MNRAS.461.1000S)
  - Mn
    - marcs2012_Mn.grd
  - Fe
    - marcs2012_Fe2016.grd [(Amarsi et al. 2016a)](https://ui.adsabs.harvard.edu/abs/2016MNRAS.463.1518A)
    - marcs2012s_t2.0_Fe.grd [(Mashonkina et al. 2011)](https://ui.adsabs.harvard.edu/abs/2011A%26A...528A..87M)
    - nlte_Fe_multi_full.grd
    - marcs2012_Fe.grd
  - Ba
    - marcs2012p_t1.0_Ba.grd [(Mashonkina et al. 1999)](https://ui.adsabs.harvard.edu/abs/1999A%26A...343..519M)
  - Eu
    - nlte_Eu.grd
