# Installation

PySME can be installed through PyPI (recommended; stable release) or from GitHub source.

```{admonition} Supported environments:
- Platforms: Linux, macOS (arm platform only)
    - PySME 1.2.1, 1.3.0 and later provide pre-built macOS wheels for macOS 15 or later.
    - PySME 1.2.0 is the last release with pre-built wheels for macOS 14.
    - Intel (x86_64) macOS: no pre-built wheels are provided. For a current version, build PySME from source (needs a compiler toolchain; not tested in CI), or use the Linux x86_64 wheels in a container, a virtual machine or on a Linux server.
      v0.6.23 is not recommended: it has an NLTE line-indexing defect (see the [NLTE documentation](../concepts/nlte.md)) and can run code when it loads a `.sme` file.
- Windows: via WSL2 (install/run PySME inside the Linux subsystem). The 1.3.0 pre-releases from rc2 on also provide a native x64 wheel (see [Native Windows wheel](#native-windows-wheel)).
- Python versions: 
    - 3.10–3.13.
    - PySME 1.3 is the last release series that supports Python 3.10.
```

## Set up virtual environment

This step is optional but recommended.

### conda

```bash
conda create -n pysme python=3.12
conda activate pysme
```

### venv (alternative)

```bash
python -m venv .venv
source .venv/bin/activate
```

## Install PySME

### Stable release (recommended)

```bash
pip install pysme-astro
```

On macOS arm64, `pip` uses a pre-built wheel only when one matches your Python
and macOS version. PySME 1.2.1, 1.3.0 and later provide pre-built wheels for
macOS 15 or later; 1.2.0 is the last release with pre-built wheels for macOS 14.
If no compatible wheel is available, it falls back to a source build and
therefore needs a local compiler toolchain.

Install the required build tools with Homebrew before retrying:

```bash
brew install gcc cmake ninja
```

This requirement is for the source-build fallback path. Normal wheel installs
do not need these tools.

(native-windows-wheel)=
### Native Windows wheel

From 1.3.0rc2, GitHub releases include a native Windows x64 wheel for
Python 3.12. It is built and tested in CI. It is not published to PyPI, so
`pip install pysme-astro` does not install it on Windows. Download the
`win_amd64.whl` file from the
[releases page](https://github.com/SpectroscopyMadeEasy/PySME/releases) and
install it in a Python 3.12 environment:

```powershell
python -m pip install path\to\pysme_astro-<version>-cp312-cp312-win_amd64.whl
```

For other Python versions, and for releases without this file, use WSL2.

### From GitHub source (latest)

#### Clone the repository

```bash
git clone --recurse-submodules https://github.com/SpectroscopyMadeEasy/PySME.git
cd PySME
```

#### Install PySME from source

```bash
pip install -U pip
pip install .
```

On macOS arm64, make sure the build dependencies are installed first:

```bash
brew install gcc cmake ninja
```

If you already cloned without submodules, run:

```bash
git submodule update --init --recursive
```

### From GitHub source (specific release tag)

Use this for reproducible source installs:

```bash
git clone --recurse-submodules https://github.com/SpectroscopyMadeEasy/PySME.git
cd PySME
git checkout <tag>
git submodule update --init --recursive
pip install .
```

### Legacy source versions

For older source versions that predate the new repository layout, use the legacy repository:

```bash
git clone --recurse-submodules https://github.com/SpectroscopyMadeEasy/PySME-legacy.git
cd PySME-legacy
git checkout <old_tag>
git submodule update --init --recursive
pip install .
```

For very old tags, if build metadata is incomplete, follow the historical notes in the legacy docs.

## Verify installation

```bash
python -c "import pysme; print('PySME version:', pysme.__version__)"
```

You should see an output of `PySME version: [version]`.

## Configure data directories (optional)

PySME stores atmosphere/NLTE/cache files under `~/.sme/` by default.
To use a different location, edit `~/.sme/config.json`:

```json
{
  "data.hlineprof": "/path/to/pysme/hlineprof",
  "data.atmospheres": "/path/to/pysme/atmospheres",
  "data.nlte_grids": "/path/to/pysme/nlte_grids"
}
```

Notes:

- `~` can be used in these paths.
- Updating paths does not move existing downloaded files automatically.

## Uninstall 

You can uninstall PySME by:
```sh
pip uninstall pysme-astro
```

```{warning}
Note that several files (data file, SMElib file etc) will remain after the uninstall. 
They are all list in the output of the pip command, and it is recommended to remove them manually.
```

The content below to be removed.

## Running SME
- An simple minimum example is provided in the [examples directory](https://github.com/SpectroscopyMadeEasy/PySME/tree/master/examples). Make sure to also download the provided input structure.
- You can then run it with: `python minimum.py`

```{warning}
PySME requires a **pre-compiled C++/Fortran SME library**.
Wheels are provided for Linux x86_64 and macOS arm64, and from 1.3.0rc2 also for
Windows x64 (Python 3.12, GitHub releases only). Otherwise, on Windows use
**WSL2** (install PySME inside the Linux environment).

```
