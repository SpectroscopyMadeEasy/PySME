Data Files You Need
===================

PySME uses local cache data under `~/.sme/`.

The supported way to change data/cache locations is to edit `~/.sme/config.json`.
PySME reads directory settings from that file.

Typical files:

- Atmosphere grids
- NLTE grids
- Experimental profile-NLTE resources
- Optional custom resources

## Configure data locations

Edit `~/.sme/config.json` and set the data paths you want:

```json
{
  "data.file_server": "https://sme.astro.uu.se/atmos",
  "data.file_servers": [
    "https://sme.astro.uu.se/atmos"
  ],
  "data.hlineprof": "/path/to/pysme/hlineprof",
  "data.atmospheres": "/path/to/pysme/atmospheres",
  "data.nlte_grids": "/path/to/pysme/nlte_grids",
  "data.cache.atmospheres": "/path/to/pysme/atmospheres/cache",
  "data.cache.nlte_grids": "/path/to/pysme/nlte_grids/cache",
  "data.preferred_mirror": "",
  "data.pointers.atmospheres": "datafiles_atmospheres.json",
  "data.pointers.nlte_grids": "datafiles_nlte.json"
}
```

Notes:

- `data.file_servers` is optional and defines an ordered list of path-compatible mirrors.
- If `data.file_servers` is present, PySME expands relative pointer paths against those servers and falls back automatically.
- If `data.file_servers` is absent, PySME uses legacy `data.file_server` behavior.
- Pointer values in `datafiles_*.json` can be:
  - a single relative path (expanded against each path-compatible mirror server)
  - a list of paths/URLs (tried in order)
  - a metadata object with `url` and optional validation fields
  - a full URL (`https://...` or `file://...`)
- Absolute URLs are tried as written and are not joined with `data.file_servers`.
- If the first targets of a file have the same `md5`, they are copies of one file
  on different servers. Before the first download PySME reads up to 1 MB from
  each of those copies (waiting about 3 s per server at most) and tries the fastest
  first. Targets after them, which are other files, are not tested and stay in
  their place. The result is kept for the rest of the Python session. Nothing is
  tested if one of the copies has already been downloaded, or if network access
  is switched off (`astropy.utils.data.conf.allow_internet = False`).
- To skip this test, set `data.preferred_mirror` to `"nadc"`, `"zenodo"`,
  `"uppsala"` or part of a server name. The other copies are still used if that
  server fails.
- This allows mixed-source fallbacks such as `NADC -> Uppsala -> Zenodo` in a single pointer list.
- In the current PySME defaults, Uppsala is configured as the path-compatible mirror in `data.file_servers`, while NADC and Zenodo are usually referenced as explicit URLs in the pointer files.
- Validation fields apply to the downloadable object itself, not to any later unpacked file. For example, a `.grd.gz` pointer validates the downloaded `.grd.gz` payload, and a `.tar.gz` pointer validates the downloaded tarball.
- Supported validation fields are `size`, `md5`, and `sha256`. Any of these fields that are present must match for the download target to be accepted.
- Zenodo commonly exposes file `size` and `md5`, so Zenodo pointer entries can usually be validated without computing a local `sha256` first.
- If NLTE data are requested but a valid NLTE download target cannot be applied, PySME normally warns and falls back to LTE. Set `sme.nlte.strict = True` to raise an exception instead.
- The NADC packaged data mirror page is <https://nadc.china-vo.org/res/r101793/>.
- `~` is supported in path values and will be expanded to your home directory.
- Changing these paths does not migrate old files automatically; move existing files manually if needed.
- `data.hlineprof` is used by the current experimental hydrogen profile-NLTE provider.

Example pointer targets:

```json
{
  "foo.grd": [
    {
      "url": "https://zenodo.org/records/.../files/foo.grd.gz?download=1",
      "md5": "0123456789abcdef0123456789abcdef",
      "size": 12345678
    },
    {
      "url": "nlte_grids/foo_v1.grd.gz",
      "sha256": "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef",
      "size": 12345678
    }
  ]
}
```

```{admonition} Accessing data files
The atmosphere and nlte data files should be downloaded from the server automatically when used, so network connection is required when using PySME (not only during installation).
These files can also be downloaded manually by:
- Download data files as part of IDL SME from [here](http://www.stsci.edu/~valenti/sme.html).
- copy them into their respective storage locations in ~/.sme/atmospheres and ~/.sme/nlte_grids
  - atmospheres: everything from SME/atmospheres
- Download the nlte_grids in [zenodo](https://doi.org/10.5281/zenodo.3888393).
- The files (mainly atmosphere models and NLTE departure coefficient grids) required by PySME will be saved inside `~/.sme/`. These files can be large thus if your home directory is small, we recommend to create a softlink for `~/.sme`.
```

## Compact NLTE grids

PySME can also read NLTE grids stored in a compact format, which takes less disk
space. A compact grid is used like any other grid, for example by giving its path:

```python
sme.nlte.set_nlte("Na", "/path/to/nlte_Na_compact.grd")
```

In a compact grid the departure coefficients are stored as float32 values,
identical records and identical level rows are stored once, and each record is
compressed with zlib. All other entries are copied unchanged. How much smaller a
grid becomes depends on how much of its content is repeated.

PySME versions without compact grid support cannot read these files; they fail
with `KeyError` because the `models` entry is absent.

For H, Li, C, N, O, Na, Mg, Al, Si, S, K, Ca, Ti, Mn, Fe, Cu and Ba, the default
download links point to compact versions of the grids
(<https://doi.org/10.5281/zenodo.24801209>; see its `README.md` for the papers to
cite). The links to the original grids are kept as a fallback.

### Converting a grid

1. Download the original grid and check it against the size or checksum given by
   its provider. If it comes as an archive (`.tar.gz`) or compressed
   (`.grd.gz`), unpack it first: the converter reads the `.grd` file.
2. Convert it and compare every grid node with the original:

   ```bash
   python -m pysme.nlte_compact original.grd compact.grd --verify
   ```

   The same steps are available in Python as `pysme.nlte_compact.convert` and
   `pysme.nlte_compact.verify`. No settings per element are needed: the sizes of
   the grid and the repeated records are determined from the file. The original
   file is not modified, so there must be disk space for both files.
3. Check the output. The line starting with `verified:` means that every grid
   node equals the original value cast to float32. It also reports
   `nodes_without_record`, the number of nodes that are listed in the grid but
   have no data in the file. Such nodes are kept as they are and do not stop the
   conversion. If there are more of them than expected, check the original file.

`--verify` compares the compact file with the input file. It does not show that
the input file is complete or correct.

The conversion stops, without writing the output file, if

- the cast to float32 changes any value by more than 1.2e-7 (relative),
- a record contains NaN or infinite values,
- the model records do not all have the same shape and type,
- the input has no `models` entry (the node table of PySME `.grd` files),
- the input is already in the compact format,
- the input is a grid of an older version of the file format (version 1.0, such as
  the `marcs2012_*.grd` grids), which has no `energy` entry,
- the input has an entry that the compact format reserves (`model_index`,
  `compact_version`, `level_map`, `record_shape`), or
- a node that was computed would become exactly 1 at every level and depth after
  the cast. Grids use that value to mark nodes that were not computed.

With `--verify` the result is compared with the input before it replaces the output
file; if the comparison fails, the output file is left as it was.

The converter is made for the PySME `.grd` files. Other grids, such as old ones
made for IDL SME, have not been tested.

### Distributing a compact grid

- Give the file a new name. Do not replace an original file that is already
  linked, because PySME versions without compact grid support would download a
  file they cannot read.
- Keep the citation of the original grid, follow its license, and state that the
  file has been converted.
- Point `datafiles_nlte.json` to a compact grid only in a PySME release that can
  read the compact format.
- For a new element or a grid with a changed structure, also compare spectra
  synthesized with the original and the compact grid.
