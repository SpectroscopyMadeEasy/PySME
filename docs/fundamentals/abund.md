# Abundance

`sme.abund` holds the abundances of all elements, together with the global
metallicity `sme.monh`. Read and write them through three views:

| View | Meaning |
| --- | --- |
| `sme.abund.A["X"]` | abundance used in the synthesis, on the H = 12 scale |
| `sme.abund.xh["X"]` | [X/H], that is `A["X"]` minus the [reference](#pattern-and-reference) (solar) value |
| `sme.abund.xm["X"]` | [X/M], that is [X/H] minus `sme.monh` |

Here M is the metallicity parameter `sme.monh`, not a recomputed metal mass
fraction. If Fe follows `monh`, [X/M] is the usual [X/Fe]; there is no separate
`xfe` view. H and He are not scaled with `monh`, so they have no `xm`.

## Setting abundances

```py
from pysme.abund import Abund
from pysme.sme import SME_Structure

sme = SME_Structure()
sme.abund = Abund(pattern="grevesse2007", monh=-2.0)

sme.abund.A["Ca"]    # 4.31
sme.abund.xh["Ca"]   # -2.00
sme.abund.xm["Ca"]   # 0.00
```

The three views show the same quantity, so writing one of them changes the
others. Each of these lines gives the same abundance:

```py
sme.abund.A["Ca"] = 4.71
sme.abund.xh["Ca"] = -1.60
sme.abund.xm["Ca"] = 0.40
```

## Two things to watch

**Changing `monh` keeps [X/M].** All elements heavier than He move with `monh`,
whichever view they were set with, also during a fit of `monh`. That is usually
wanted for a metal that follows the metallicity, but not for example for the
lithium plateau: set such a value after `monh` is fixed.

```py
sme.abund.A["Ca"] = 4.71   # at monh = -2
sme.monh = -1.0
sme.abund.A["Ca"]          # 5.71
sme.abund.xm["Ca"]         # 0.40
```

**Assigning `sme.abund` also sets `sme.monh`**, to the value of the new object.
Give `monh` to `Abund`, as above, or set `sme.monh` afterwards:

```py
sme.monh = -2.0
sme.abund = Abund(pattern="grevesse2007")   # sme.monh is now 0
sme.monh = -2.0
```

## Fitting abundances

The fit parameter of element X is called `"abund X"`:

```py
fitparameters = ["teff", "logg", "monh", "abund Ca"]
```

The value that the solver reports for it, in `sme.fitresults.values` and in the
log, **does not include `monh`**: the abundance is the value plus `monh`. The log
therefore gives, below each fitted abundance, the abundance used in the
synthesis. For a fit that finds A(Ca) = 5.60 at `monh = -1`:

```text
Final Abund ca         6.6000 +- ...
      Ca used in synthesis: A = 5.6000, [Ca/M] = +0.2900
```

After the fit, `sme.fitresults.abundances` gives A(X) of every fitted or derived
abundance (new in PySME 1.4.0), and `sme.abund` holds the same values:

```py
sme.fitresults.abundances   # {"Ca": 5.60}
sme.abund.A["Ca"]           # 5.60
sme.abund.xm["Ca"]          # 0.29
```

If `monh` is fitted at the same time, the quoted uncertainty belongs to the
reported value, not to A(X). Functions given as
[derived parameters](../advance/derived_param.md) return A(X).

## Older forms

`sme.abund["X"]` and `sme["abund X"]` are deprecated since PySME 1.4.0: using
them gives a `FutureWarning`, and they will be removed, not before 1.6.0. They
read the abundance including `monh`, but write the value without it, so assigning
what you just read changes the abundance by `monh`. Fit parameter names such as
`"abund Ca"` stay.

| Older form | Replace by |
| --- | --- |
| reading `sme.abund["X"]` or `sme["abund X"]` | `sme.abund.A["X"]` |
| `sme.abund["X"] = v` or `sme["abund X"] = v` | `sme.abund.A["X"] = v` if `v` is the abundance to be used; `sme.abund.pattern["X"] = v` to set the value without `monh` |

`A` and `pattern` are always on the H=12 scale. The reading forms above, and
`sme.abund["X"] = v`, use the format in `sme.abund.type` instead. That is also
H=12 for a structure created in PySME, but `"sme"` for one read from an IDL SME
file, where `sme.abund.get_element("X")` gives what the older forms read.

## Pattern and reference

The value that is stored is the abundance without `monh`:

```py
sme.abund.pattern["Ca"]     # A["Ca"] - sme.monh
sme.abund.reference["Ca"]   # the value [X/H] and [X/M] refer to, read only
sme.abund.solar["Ca"]       # the same, if the reference is a solar pattern
```

`A`, `xh` and `xm` are computed from the stored pattern, `monh` and the
reference. The reference is the pattern the object was created with, and it stays
as it is when you change abundances. For a named pattern such as
`"grevesse2007"` it is solar. If you pass your own array, that array is the
reference: `xh` and `xm` are then relative to your values, and there is no
`solar`.

The abundances of a model atmosphere, `sme.atmo.abund`, have the same views. For
an atmosphere from a grid the reference is the [M/H] = 0 composition of that
grid. The synthesis uses `sme.abund`, not the abundances of the atmosphere.
