# -*- coding: utf-8 -*-
"""
Spectral Synthesis Module of SME
"""
from dataclasses import dataclass, field
import logging
import uuid
import warnings
import hashlib
import inspect
from contextlib import contextmanager, redirect_stdout
from contextvars import ContextVar
from functools import partial, wraps

import numpy as np
from scipy.constants import speed_of_light
from scipy.interpolate import interp1d
from scipy.interpolate import CubicSpline
from scipy.ndimage import convolve
from scipy.signal import fftconvolve
from tqdm import tqdm
from scipy.spatial.distance import cdist

from . import broadening
from .atmosphere.atmosphere import AtmosphereError
from .atmosphere.interpolation import AtmosphereInterpolator
from .cwrapper import MUSIZE
from .continuum_and_radial_velocity import (
    apply_radial_velocity_and_continuum,
    match_rv_continuum,
    null_result,
)
from .iliffe_vector import Iliffe_vector
from .large_file_storage import setup_lfs
from .sme import MASK_VALUES
from .sme_synth import SME_DLL, serialized_smelib_session
from .util import (
    boundary_vertices,
    safe_interpolation,
    interpolate_3DNLTEH_intensity_continuum_RBF,
)
from . import util
from .sme import SME_Structure

from copy import deepcopy
from pqdm.processes import pqdm
# from pqdm import threads

# from memory_profiler import profile

import os
import re
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator

# Temp solution
import pandas as pd
pd.options.mode.chained_assignment = None  # None means no warning will be shown

logger = logging.getLogger(__name__)

clight = speed_of_light * 1e-3  # km/s

_DEFAULT_ADAPTIVE_TRANSFER_CAPACITY = 400_000
_ADAPTIVE_TRANSFER_MIN_VELOCITY_KMS = 0.3


def _adaptive_transfer_capacity(linelist, wavelength_start, wavelength_end):
    """Conservative storage bound for an internally generated transfer grid.

    RKINTS can seed two nodes per line centre and can subsequently bisect down
    to its 0.3 km/s spacing floor.  The historical fixed 400k allocation is
    ample for ordinary segments but can be exceeded by a single line-rich
    several-hundred-Angstrom segment.
    """
    lower = float(wavelength_start)
    upper = float(wavelength_end)
    if (
        not np.isfinite(lower)
        or not np.isfinite(upper)
        or lower <= 0
        or upper <= lower
    ):
        return _DEFAULT_ADAPTIVE_TRANSFER_CAPACITY

    try:
        centres = np.asarray(linelist.wlcent, dtype=float)
    except (AttributeError, TypeError, ValueError):
        centres = np.empty(0, dtype=float)
    centres_in_segment = np.count_nonzero(
        np.isfinite(centres) & (centres > lower) & (centres < upper)
    )
    minimum_spacing_intervals = int(
        np.ceil(
            np.log(upper / lower)
            * clight
            / _ADAPTIVE_TRANSFER_MIN_VELOCITY_KMS
        )
    )
    conservative_bound = (
        2 * int(centres_in_segment) + 2 * minimum_spacing_intervals + 16
    )
    return max(_DEFAULT_ADAPTIVE_TRANSFER_CAPACITY, conservative_bound)


def _build_smelib_line_index_map(discard_mask):
    """Map an imported Python line-list view onto SMElib's compact indices."""
    discard_mask = np.asarray(discard_mask, dtype=bool)
    if discard_mask.ndim != 1:
        raise ValueError("SMElib line discard mask must be one-dimensional")

    line_index_map = np.full(discard_mask.size, -1, dtype=np.intp)
    line_index_map[~discard_mask] = np.arange(
        np.count_nonzero(~discard_mask), dtype=np.intp
    )
    return line_index_map


def _wavelength_order(linelist):
    """Rows that put the lines in wavelength order, or None if they are in order."""
    wlcent = np.asarray(linelist["wlcent"], dtype=float)
    if not np.any(np.diff(wlcent) < 0):
        return None
    return np.argsort(wlcent, kind="stable")


def _reorder_lines(sme, rows):
    """Take the line list, and what is stored line by line, in the order ``rows``."""
    sme.linelist._lines = sme.linelist._lines.iloc[rows].copy()
    for owner, name in ((sme, "line_ion_mask"), (sme.nlte, "flags")):
        values = getattr(owner, name, None)
        if values is not None and np.shape(values) == (len(rows),):
            setattr(owner, name, np.asarray(values)[rows])
    # An NLTE grid recognises a line list by the id of its table, and Python can
    # give that id to a later table with the lines in another order.
    for grid in sme.nlte.grid_data.values():
        grid._match_cache.clear()
        grid._active_match_key = None


@contextmanager
def _reordered_lines(sme, order):
    """Have the lines of ``sme`` in the order ``order`` for the duration."""
    _reorder_lines(sme, order)
    try:
        yield
    finally:
        _reorder_lines(sme, np.argsort(order))


def _with_line_info_in_wavelength_order(update):
    """As _with_lines_in_wavelength_order, for update_almax and update_cdr. These
    also run inside synthesize_spectrum, so they leave its record of the order."""

    @wraps(update)
    def wrapper(self, sme, *args, **kwargs):
        order = _wavelength_order(sme.linelist)
        if order is None:
            return update(self, sme, *args, **kwargs)
        with _reordered_lines(sme, order):
            return update(self, sme, *args, **kwargs)

    return wrapper


def _with_lines_in_wavelength_order(synthesize):
    """SMElib needs the lines in wavelength order. Sort an unsorted line list for
    the duration of the call, and give it back in its own row order."""
    signature = inspect.signature(synthesize)

    @wraps(synthesize)
    def wrapper(*args, **kwargs):
        call = signature.bind(*args, **kwargs)
        call.apply_defaults()
        sme = call.arguments["sme"]
        if call.arguments["passLineList"]:
            order = _wavelength_order(sme.linelist)
        else:
            # The lines SMElib already holds stay where they are
            order = getattr(sme, "_resident_line_order", None)
        if order is None:
            sme._line_order = None
            return synthesize(*args, **kwargs)
        if len(order) != len(sme.linelist):
            raise RuntimeError(
                "The line list changed length since it was passed to SMElib; "
                "use passLineList=True"
            )
        sme._line_order = order
        try:
            with _reordered_lines(sme, order):
                return synthesize(*args, **kwargs)
        finally:
            sme._line_order = None

    return wrapper


def _wavelength_medium(sme):
    """Medium of the line list ('air' or 'vac'); unknown is taken as air (VALD)."""
    medium = getattr(getattr(sme, "linelist", None), "medium", None)
    if medium is None:
        if not getattr(_wavelength_medium, "warned", False):
            logger.info(
                "Line list medium unknown: wavelengths are taken as air "
                "(above 2000 A), as for VALD"
            )
            _wavelength_medium.warned = True
        return "air"
    return "vac" if str(medium).lower().startswith("vac") else "air"


def _hydrogen_line_state(sme):
    """Canonical description of the hydrogen-line physics, for cache identity."""
    profile = str(getattr(sme, "h_line_profile", "convolved")).lower()
    state = f"profile={profile};medium={_wavelength_medium(sme)}"
    if getattr(sme, "h_occupation", False):
        scale = float(getattr(sme, "h_occupation_neutral_scale", 0.0))
        state += f";occupation=on;neutral={scale:g}"
    if getattr(sme, "h_tb09", False):
        dlo, dhi = getattr(sme, "h_tb09_window", (2.0, 1.5))
        state += f";tb09={float(dlo):g},{float(dhi):g}"
    return state


@contextmanager
def _hydrogen_line_settings(sme, dll):
    """Set the hydrogen-line physics of SMElib for one native calculation (the
    settings are global in the library, so they are set before every call)."""
    if str(getattr(sme, "h_stark_convolution", "legacy")).lower() == "convolution":
        if not getattr(_hydrogen_line_settings, "warned", False):
            logger.warning(
                "h_stark_convolution='convolution' has no effect: SMElib >= 6.13.22 "
                "convolves the Stark profiles of all HLINOP lines (h_line_profile)"
            )
            _hydrogen_line_settings.warned = True
    dll.SetHydrogenProfileMode(getattr(sme, "h_line_profile", "convolved"))
    dll.SetHydrogenOccupation(
        getattr(sme, "h_occupation", False),
        getattr(sme, "h_occupation_neutral_scale", 0.0),
    )
    dll.SetWavelengthMedium(_wavelength_medium(sme))
    if getattr(sme, "h_tb09", False):
        dlo, dhi = getattr(sme, "h_tb09_window", (2.0, 1.5))
        dll.SetHydrogenTB09(1, dlo, dhi, getattr(sme, "h_tb09_file", None) or "")
    elif hasattr(dll, "SetHydrogenTB09"):
        dll.SetHydrogenTB09(0)
    yield


def _lineinfo_abundance_state(sme):
    """Return the effective abundance vector used by SMElib."""
    return np.asarray(sme.abund(type="H=12", raw=True), dtype=np.float64)


def _lineinfo_abundances_match(stored, sme):
    """Return whether stored line information used the current abundances."""
    if stored is None:
        return False

    stored = np.asarray(stored, dtype=np.float64)
    current = _lineinfo_abundance_state(sme)
    return stored.shape == current.shape and np.array_equal(
        stored, current, equal_nan=True
    )


@dataclass(frozen=True)
class ProfileNLTEProviderManifest:
    name: str
    element: str
    species: str
    supported_windows_air: list[list[float]]
    profile_kind: str
    data_key: str
    parameter_axes: list[str]
    data_source: str
    reference_label: str | None = None
    citation_info: str | None = None
    notes: list[str] = field(default_factory=list)


H_3DNLTE_RBF_MANIFEST = ProfileNLTEProviderManifest(
    name="pysme_h_3dnlte_rbf",
    element="H",
    species="H 1",
    supported_windows_air=[
        [4335.0, 4345.0],
        [4855.0, 4868.0],
        [6550.0, 6575.0],
    ],
    profile_kind="intensity_ratio",
    data_key="data.hlineprof",
    parameter_axes=["teff", "logg", "monh", "mu"],
    data_source="lineprof.dat",
    reference_label="Amarsi et al. (2018, A&A, 615, A139)",
    citation_info="""@article{Amarsi2018Balmer3DNLTE,
  author = {{Amarsi}, A. M. and {Nordlander}, T. and {Barklem}, P. S. and {Asplund}, M. and {Collet}, R. and {Lind}, K.},
  title = {Effective temperature determinations of late-type stars based on 3D non-LTE Balmer line formation},
  journal = {Astronomy \\& Astrophysics},
  volume = {615},
  pages = {A139},
  year = {2018}
}""",
    notes=[
        "Bundled hydrogen profile dataset used by the current experimental profile-NLTE implementation.",
        "The scientific reference for the Halpha/Hbeta/Hgamma 3D non-LTE Balmer-line profiles is Amarsi et al. (2018).",
    ],
)

_PROFILE_NLTE_PROVIDER_DEFAULTS = {
    "H": "pysme_h_3dnlte_rbf",
}

_PROFILE_NLTE_PROVIDER_CONFIG = {
    "pysme_h_3dnlte_rbf": H_3DNLTE_RBF_MANIFEST,
}

__DLL_DICT__ = {}
__DLL_IDS__ = {}


def _configure_continuum_opacity_grid(dll, sme):
    """Apply the user-facing continuum-grid settings to one SMElib state."""
    if not hasattr(dll, "SetContinuumOpacityGrid"):
        return
    mode = getattr(sme, "continuum_grid", "adaptive")
    base_step = float(getattr(sme, "continuum_grid_base_step", 1.0))
    rtol = float(getattr(sme, "continuum_grid_rtol", 1e-3))
    min_step = float(getattr(sme, "continuum_grid_min_step", 1e-3))
    dll.SetContinuumOpacityGrid(
        mode, base_step=base_step, rtol=rtol, min_step=min_step
    )


def _configure_adaptive_transfer_grid(dll, sme):
    """Apply the native adaptive-transfer implementation setting."""
    if hasattr(dll, "SetAdaptiveTransferGridMode"):
        dll.SetAdaptiveTransferGridMode(
            getattr(sme, "transfer_grid_method", "batched")
        )


_scattering_warning_handler = ContextVar("scattering_warning_handler", default=None)


def _once_per_scattering_workflow(function):
    @wraps(function)
    def wrapped(*args, **kwargs):
        if _scattering_warning_handler.get() is not None:
            return function(*args, **kwargs)

        warned = False

        def warn_once(message):
            nonlocal warned
            if not warned:
                warned = True
                warnings.warn(message, UserWarning, stacklevel=3)

        token = _scattering_warning_handler.set(warn_once)
        try:
            return function(*args, **kwargs)
        finally:
            _scattering_warning_handler.reset(token)

    return wrapped


def _supports_nlte_scattering(dll):
    getter = getattr(dll, "GetContinuumScatteringCapabilities", None)
    return getter is not None and "NLTE" in getter().split(",")


def _configure_continuum_scattering(dll, sme):
    mode = sme.continuum_scattering_mode
    if mode == 2 and np.any(dll.GetNLTEflags()):
        warn = _scattering_warning_handler.get()
        if not _supports_nlte_scattering(dll):
            warn(
                "continuum_scattering_mode = 2 has no effect while NLTE departure "
                "coefficients are active: the Planck continuum source (mode 0) "
                "is used for all lines and wavelengths. Turn NLTE off to use "
                "mode 2."
            )
        elif not sme.nlte.safe_interpolation:
            mode = 0
            warn(
                "continuum_scattering_mode = 2 with NLTE requires "
                "sme.nlte.safe_interpolation = True. Using mode 0 for all "
                "lines and wavelengths."
            )
    dll.SetContinuumScatteringSourceMode(mode)


def _load_nlte_departures(sme, dll, lfs_nlte, line_index_map):
    try:
        sme.nlte.update_coefficients(sme, dll, lfs_nlte, line_index_map=line_index_map)
    except Exception:
        dll.ResetDepartureCoefficients()
        raise
    dll._nlte_departures_safe = sme.nlte.safe_interpolation


def _needs_safe_departures(sme, dll):
    return (
        sme.continuum_scattering_mode == 2
        and sme.nlte.safe_interpolation
        and getattr(dll, "_nlte_departures_safe", None) is False
        and _supports_nlte_scattering(dll)
        and np.any(dll.GetNLTEflags())
    )


def _resident_line_masks(sme):
    if "use_indices" in sme.linelist._lines.columns:
        selected = np.asarray(sme.linelist["use_indices"], dtype=bool)
    else:
        selected = np.ones(len(sme.linelist), dtype=bool)
    discarded = np.asarray(
        getattr(sme, "line_ion_mask", np.zeros(len(sme.linelist), dtype=bool)),
        dtype=bool,
    )
    if discarded.shape != (len(sme.linelist),):
        raise RuntimeError(
            "Stored SMElib line discard mask does not match the Python line list"
        )
    return selected, discarded


@serialized_smelib_session
def _compute_almax_lineinfo_for_sme(sub_sme):
    """Worker for ALMAX/range preselection on a sub-linelist."""
    synth = Synthesizer()
    dll = synth.get_dll()
    dll.SetLibraryPath()
    _configure_continuum_opacity_grid(dll, sub_sme)
    _configure_adaptive_transfer_grid(dll, sub_sme)
    line_ion_mask = dll.InputLineList(sub_sme.linelist)
    sub_sme.line_ion_mask = line_ion_mask

    sub_sme = synth.get_atmosphere(sub_sme)
    dll.InputModel(sub_sme.teff, sub_sme.logg, sub_sme.vmic, sub_sme.atmo)
    dll.InputAbund(sub_sme.abund)
    dll.Ionization(0)
    dll.SetVWscale(sub_sme.gam6)
    dll.SetH2broad(sub_sme.h2broad)
    # ALMAX is an opacity ratio: skip the scattering solve, whatever the mode.
    dll.SetContinuumScatteringSourceMode(0)

    wran = np.asarray(sub_sme.wran, dtype=float)
    if wran.ndim == 1:
        wbeg = float(wran[0])
        wend = float(wran[1])
    else:
        wbeg = float(np.min(wran[:, 0]))
        wend = float(np.max(wran[:, 1]))
    accrt = getattr(sub_sme, "line_select_almax_threshold", None)
    if accrt is None:
        accrt = sub_sme.accrt
    # ALMAX is derived from the same opacity calculation as synthesis.  Keep
    # the mode scoped across the complete native workflow, including worker
    # processes used for chunked preselection.
    with _hydrogen_line_settings(sub_sme, dll):
        dll.InputWaveRange(wbeg - 2.0, wend + 2.0)
        dll.Opacity()
        almax, line_range = dll.ALMAXRange(accrt=float(accrt))
    return {
        "almax": np.asarray(almax, dtype=np.float64),
        "line_range": np.asarray(line_range, dtype=np.float64),
        "line_ion_mask": np.asarray(line_ion_mask, dtype=bool),
    }


def _compute_cdr_with_scattering_warning(sme, synth):
    messages = []
    token = _scattering_warning_handler.set(messages.append)
    try:
        return synth.synthesize_spectrum(sme), messages[:1]
    finally:
        _scattering_warning_handler.reset(token)


def _compute_linelist_hash(linelist, h_line_state=None):
    """Stable hash for line-level cache isolation (order-sensitive).

    The hydrogen-line physics (profiles, occupation probabilities, medium;
    _hydrogen_line_state) is part of the digest, so a cache computed with
    other hydrogen-line settings, or with the profiles before SMElib 6.13.22,
    is never selected.
    """
    hasher = hashlib.sha1()
    hasher.update(f"n={len(linelist)}".encode("utf-8"))
    hasher.update(f"medium={getattr(linelist, 'medium', None)}".encode("utf-8"))
    hasher.update(f"lineformat={getattr(linelist, 'lineformat', None)}".encode("utf-8"))

    try:
        atomic = np.ascontiguousarray(linelist["atomic"], dtype=np.float64)
        hasher.update(atomic.tobytes(order="C"))
    except Exception:
        # Fallback for unexpected linelist shapes.
        wl = np.ascontiguousarray(np.asarray(linelist["wlcent"], dtype=np.float64))
        hasher.update(wl.tobytes(order="C"))

    try:
        species = np.asarray(linelist["species"], dtype="U")
        if species.size > 0:
            max_len = max(1, int(np.max(np.char.str_len(species))))
            species_bytes = np.ascontiguousarray(species.astype(f"S{max_len}"))
            hasher.update(species_bytes.tobytes(order="C"))
    except Exception:
        pass

    if h_line_state is not None:
        hasher.update(f"hlines={h_line_state}".encode("utf-8"))

    # Shorten for filename readability; still sufficient for collision resistance here.
    return hasher.hexdigest()[:16]


def _same_path(a, b):
    if a is None or b is None:
        return a is b
    return os.path.abspath(os.path.expanduser(str(a))) == os.path.abspath(
        os.path.expanduser(str(b))
    )


def _resolve_nmu_dyn(nmu_dyn):
    """Validate nmu_dyn and return (non_grazing_number, grazing_number).

    Both counts must be positive integers, and their sum may not exceed
    MUSIZE, the maximum number of rays SMElib's Transf accepts.
    """
    try:
        arr = np.asarray(nmu_dyn, dtype=float).reshape(2)
    except (TypeError, ValueError):
        raise ValueError(
            f"sme.nmu_dyn must be two positive integers when mu_dynamic=True, "
            f"got {nmu_dyn!r}."
        )
    if np.any(arr <= 0) or np.any(arr != np.floor(arr)):
        raise ValueError(
            f"sme.nmu_dyn must be two positive integers when mu_dynamic=True, "
            f"got {nmu_dyn!r}."
        )
    non_grazing_number, grazing_number = int(arr[0]), int(arr[1])
    total = non_grazing_number + grazing_number
    if total > MUSIZE:
        raise ValueError(
            f"sme.nmu_dyn={nmu_dyn!r} requests {total} rays in total, but SMElib "
            f"supports at most {MUSIZE} (MUSIZE). Reduce the number of "
            f"non-grazing or grazing rays."
        )
    return non_grazing_number, grazing_number


def _iter_exception_chain(exc):
    seen = set()
    current = exc
    while current is not None and id(current) not in seen:
        yield current
        seen.add(id(current))
        current = current.__cause__ or current.__context__


def _is_parallel_environment_error(exc):
    for current in _iter_exception_chain(exc):
        if isinstance(current, PermissionError):
            return True
        if isinstance(current, OSError) and getattr(current, "errno", None) in {1, 13, 38}:
            return True
    return False


def _normalize_line_precompute_database_arg(
    line_precompute_database=None,
    cdr_database=None,
    *,
    stacklevel=3,
):
    if cdr_database is not None:
        warnings.warn(
            "'cdr_database' is deprecated and will be removed in a future release; "
            "use 'line_precompute_database' instead.",
            DeprecationWarning,
            stacklevel=stacklevel,
        )
    if (
        line_precompute_database is not None
        and cdr_database is not None
        and not _same_path(line_precompute_database, cdr_database)
    ):
        raise ValueError(
            "Both 'line_precompute_database' and legacy 'cdr_database' were provided "
            "with different paths. Please provide only one path."
        )
    if line_precompute_database is not None:
        return line_precompute_database
    return cdr_database


def _resolve_line_precompute_database(sme, line_precompute_database=None, cdr_database=None):
    if line_precompute_database is False:
        return None
    line_precompute_database = _normalize_line_precompute_database_arg(
        line_precompute_database=line_precompute_database,
        cdr_database=cdr_database,
        stacklevel=4,
    )
    if line_precompute_database is not None:
        return line_precompute_database
    if getattr(sme, "line_precompute_database", None) is not None:
        return getattr(sme, "line_precompute_database")
    return getattr(sme, "line_select_cdr_database", None)


def _extract_precompute_key(fname):
    """
    Parse method/hash/stellar parameters from cache filename.
    Expected: {method}_{linelist_hash}_teff..._logg..._monh..._vmic....npz
    """
    match = re.match(
        r"(cdr|almax)_([0-9a-f]+)_teff([0-9.]+)_logg([0-9.]+)_monh([-0-9.]+)_vmic([0-9.]+)\.npz",
        fname,
    )
    if not match:
        return None
    method, ll_hash, teff, logg, monh, vmic = match.groups()
    return method, ll_hash, (float(teff), float(logg), float(monh), float(vmic))


def _load_precompute_grid_points(folder, method, linelist_hash):
    param_list = []
    fname_map = {}
    if folder is None or not os.path.isdir(folder):
        return np.array(param_list), fname_map

    for fname in os.listdir(folder):
        if not fname.endswith(".npz"):
            continue
        key = _extract_precompute_key(fname)
        if key is None:
            continue
        method_i, hash_i, params_i = key
        if method_i != method or hash_i != linelist_hash:
            continue
        param_list.append(params_i)
        fname_map[params_i] = fname
    return np.array(param_list), fname_map


def _load_lineinfo_cache_file(
    path, method, linelist_hash, n_lines_total, h_line_state=None
):
    with np.load(path) as z:
        if "line_info" not in z:
            raise ValueError(f"{path} does not contain 'line_info'.")
        if "method" in z:
            file_method = str(np.asarray(z["method"]).item())
            if file_method != method:
                raise ValueError(f"{path} method mismatch: {file_method} != {method}")
        if "linelist_hash" in z:
            file_hash = str(np.asarray(z["linelist_hash"]).item())
            if file_hash != linelist_hash:
                raise ValueError(
                    f"{path} linelist hash mismatch: {file_hash} != {linelist_hash}"
                )
        if h_line_state is not None:
            if "h_line_state" not in z:
                # cache files from before SMElib 6.13.22 hydrogen-line physics
                raise ValueError(f"{path} has no h_line_state metadata")
            file_state = str(np.asarray(z["h_line_state"]).item())
            if file_state != h_line_state:
                raise ValueError(
                    f"{path} h_line_state mismatch: {file_state} != {h_line_state}"
                )
        if "n_lines_total" in z:
            file_n = int(np.asarray(z["n_lines_total"]).item())
            if file_n != int(n_lines_total):
                raise ValueError(
                    f"{path} line-count mismatch: {file_n} != {int(n_lines_total)}"
                )
        return np.asarray(z["line_info"], dtype=np.float64)

def _extract_params_from_fname(fname):
    match = re.match(r'teff([0-9.]+)_logg([0-9.]+)_monh([-0-9.]+)_vmic([0-9.]+)\.npz', fname)
    if match:
        return tuple(map(float, match.groups()))
    return None

def _load_all_grid_points(cdr_folder):
    param_list = []
    fname_map = {}
    for fname in os.listdir(cdr_folder):
        if fname.endswith('.npz'):
            key = _extract_params_from_fname(fname)
            if key:
                param_list.append(key)
                fname_map[key] = fname
    return np.array(param_list), fname_map

def _load_mask_and_ranges_from_compressed(full_path, wlcent, n_lines_total):
    """
    Load the strong-line mask and wavelength ranges from a compressed CDR grid file.

    The compressed file is expected to contain:
        - mask_bits     : 1D uint8 array, bit-packed boolean mask of strong lines
        - unique_widths : 1D float32 array, all distinct line_width values in this grid
        - codes         : 1D uint8/uint16/uint32 array, indices into unique_widths
                          corresponding to the strong lines. The order of `codes`
                          matches the order of strong-line indices given by:
                          strong_idx = np.nonzero(mask_full)[0]

    For each strong line i:
        width[i] = unique_widths[codes[i]]
        line_range_s[i] = wlcent[i] - 0.5 * width[i]
        line_range_e[i] = wlcent[i] + 0.5 * width[i]

    All non-strong lines are assigned NaN in line_range_s/e.

    Parameters
    ----------
    full_path : str
        Path to the compressed npz file for a single grid point.
    wlcent : array-like, shape (n_lines_total,)
        Central wavelengths of all lines in the global line list.
    n_lines_total : int
        Total number of lines in the line list.

    Returns
    -------
    mask_full : np.ndarray, dtype=bool, shape (n_lines_total,)
        Boolean array marking which lines are strong in this grid.
    line_range_s : np.ndarray, dtype=float32, shape (n_lines_total,)
        Start wavelength of the line range for each line (NaN for non-strong lines).
    line_range_e : np.ndarray, dtype=float32, shape (n_lines_total,)
        End wavelength of the line range for each line (NaN for non-strong lines).
    """
    data = np.load(full_path)
    mask_bits     = data["mask_bits"]
    unique_widths = data["unique_widths"]
    codes         = data["codes"]
    n_lines_total = int(data["n_lines_total"])

    # 1) Unpack bit-packed mask into a full boolean array
    mask_full = np.unpackbits(mask_bits).astype(bool)[:n_lines_total]
    if mask_full.size < n_lines_total:
        raise ValueError(
            f"{full_path}: unpacked mask length {mask_full.size} < n_lines_total={n_lines_total}. "
            "Please ensure the compressed database matches the current VALD linelist."
        )
    mask_full = mask_full[:n_lines_total]

    # 2) Indices of strong lines and their corresponding widths
    strong_idx = np.nonzero(mask_full)[0]
    widths     = unique_widths[codes]  # one-to-one with strong_idx

    # 3) Reconstruct line_range_s/e from central wavelengths and widths
    wlcent = np.asarray(wlcent)
    if wlcent.size != n_lines_total:
        raise ValueError(
            f"{full_path}: wlcent length {wlcent.size} != n_lines_total={n_lines_total}"
        )

    wl_strong = wlcent[strong_idx]
    s_vals = (wl_strong - 0.5 * widths).astype(np.float32)
    e_vals = (wl_strong + 0.5 * widths).astype(np.float32)

    line_range_s = np.full(n_lines_total, np.nan, dtype=np.float32)
    line_range_e = np.full(n_lines_total, np.nan, dtype=np.float32)
    line_range_s[strong_idx] = s_vals
    line_range_e[strong_idx] = e_vals

    return mask_full, line_range_s, line_range_e

# Kernels with at least this many points are convolved by FFT in integrate_flux.
# The macroturbulence kernel has 10 sigma points on each side and the direct
# convolution grows with its length, so this is where the time goes at vmac > 0.
_FFT_CONVOLVE_MIN_KERNEL = 64


def _convolve_nearest(values, kernel):
    """Same as scipy.ndimage.convolve(values, kernel, mode="nearest"), by FFT for long kernels.

    The FFT is used for 1-d input and an odd-length kernel of at least
    _FFT_CONVOLVE_MIN_KERNEL points; the edges are extended with the first and last
    value, as mode="nearest" does. The two agree up to rounding errors (about
    1e-15 for intensities of order one). Input with NaN or inf is convolved
    directly: the FFT would spread one bad point over the whole array.
    """
    values = np.asarray(values)
    kernel = np.asarray(kernel)
    if (
        values.ndim != 1
        or kernel.ndim != 1
        or kernel.size < _FFT_CONVOLVE_MIN_KERNEL
        or kernel.size % 2 == 0
        or not np.isfinite(values).all()
    ):
        return convolve(values, kernel, mode="nearest")
    half = kernel.size // 2
    padded = np.concatenate(
        [np.full(half, values[0]), values, np.full(half, values[-1])]
    )
    return fftconvolve(padded, kernel, mode="valid")


class Synthesizer:
    def __init__(self, config=None, lfs_atmo=None, lfs_nlte=None, dll=None):
        self.config, self.lfs_atmo, self.lfs_nlte = setup_lfs(
            config, lfs_atmo, lfs_nlte
        )
        # dict: internal storage of the adaptive wavelength grid
        self.wint = {}
        # dll: the smelib object used for the radiative transfer calculation
        self.dll = dll if dll is not None else SME_DLL()
        self.dll = self.get_dll_id()
        self.atmosphere_interpolator = None
        # This stores a reference to the currently used sme structure, so we only log it once
        self.known_sme = None
        self.update_cdr_switch = False
        # logger.info("Don't forget to cite your sources. Use sme.citation()")

    def get_atmosphere(self, sme):
        """
        Return an atmosphere based on specification in an SME structure

        sme.atmo.method defines mode of action:
            "grid"
                interpolate on atmosphere grid
            "embedded"
                No change
            "routine"
                calls sme.atmo.source(sme, atmo)

        Parameters
        ---------
            sme : SME_Struct
                sme structure with sme.atmo = atmosphere specification

        Returns
        -------
        sme : SME_Struct
            sme structure with updated sme.atmo
        """

        # Handle atmosphere grid or user routine.
        atmo = sme.atmo

        if atmo.method == "grid":
            # None: choose the geometry, also if an earlier interpolation did
            geom = None if atmo.geom_auto else atmo.geom
            # ``interp_atmo_grid`` returns a populated Atmosphere while
            # retaining ``method='grid'`` for backwards compatibility.  If a
            # caller then replaces ``sme.abund`` with an absolute pattern,
            # ``sme.monh`` can change even though the already-interpolated
            # structure should remain fixed.  Refusing the ambiguous state is
            # safer than silently interpolating the same model a second time at
            # the abundance pattern's coordinate.  Callers that intentionally
            # want a new grid model should reset ``atmo.interpolation_monh`` (or
            # construct a fresh grid Atmosphere); callers that want to keep the
            # existing structure should set ``atmo.method = 'embedded'``.
            interpolation_monh = getattr(atmo, "interpolation_monh", None)
            if interpolation_monh is not None and not np.isclose(
                float(interpolation_monh), float(sme.monh), rtol=0.0, atol=1e-12
            ):
                raise AtmosphereError(
                    "Atmosphere was already interpolated at [M/H]={:.6g}, but "
                    "the SME abundance coordinate is [M/H]={:.6g} while "
                    "atmo.method='grid'. Set atmo.method='embedded' to keep "
                    "the existing structure, or reset interpolation_monh and "
                    "explicitly request a new grid interpolation.".format(
                        float(interpolation_monh), float(sme.monh)
                    )
                )
            if self.atmosphere_interpolator is None:
                self.atmosphere_interpolator = AtmosphereInterpolator(
                    depth=atmo.depth,
                    interp=atmo.interp,
                    geom=geom,
                    lfs_atmo=self.lfs_atmo,
                )
            else:
                self.atmosphere_interpolator.depth = atmo.depth
                self.atmosphere_interpolator.interp = atmo.interp
                self.atmosphere_interpolator.geom = geom

            atmo = self.atmosphere_interpolator.interp_atmo_grid(
                atmo.source, sme.teff, sme.logg, sme.monh
            )
        elif atmo.method == "routine":
            atmo = atmo.source(sme, atmo)
        elif atmo.method == "embedded":
            # atmo structure already extracted in sme_main
            pass
        else:
            raise AttributeError("Source must be 'grid', 'routine', or 'embedded'")

        sme.atmo = atmo
        return sme

    @staticmethod
    def get_wavelengthrange(wran, vrad, vsini):
        """
        Determine wavelengthrange that needs to be calculated
        to include all lines within velocity shift vrad + vsini
        """
        # 30 km/s == maximum barycentric velocity
        vrad_pad = 30.0 + 0.5 * np.clip(vsini, 0, None)  # km/s
        vbeg = vrad_pad + np.clip(vrad, 0, None)  # km/s
        vend = vrad_pad - np.clip(vrad, None, 0)  # km/s

        wbeg = wran[0] * (1 - vbeg / clight)
        wend = wran[1] * (1 + vend / clight)
        return wbeg, wend

    @staticmethod
    def new_wavelength_grid(wint):
        """Generate new wavelength grid within bounds of wint"""
        # Determine step size for a new model wavelength scale, which must be uniform
        # to facilitate convolution with broadening kernels. The uniform step size
        # is the larger of:
        #
        # [1] smallest wavelength step in WINT_SEG, which has variable step size
        # [2] 10% the mean dispersion of WINT_SEG
        # [3] 0.05 km/s, which is 1% the width of solar line profiles

        wbeg, wend = wint[0], wint[-1]
        wmid = 0.5 * (wend + wbeg)  # midpoint of segment
        wspan = wend - wbeg  # width of segment
        diff = wint[1:] - wint[:-1]
        jmin = np.argmin(diff)
        vstep1 = diff[jmin] / wint[jmin] * clight  # smallest step
        # vstep2 = 0.1 * wspan / (len(wint) - 1) / wmid * clight  # 10% mean dispersion
        # vstep2 = np.median(diff / wint[:-1] * clight) # Median step
        vstep3 = 0.05  # 0.05 km/s step
        vstep = np.max([vstep1, vstep3])  # select the largest
        # vstep = 0.02

        # Generate model wavelength scale X, with uniform wavelength step.
        nx = int(
            np.abs(np.log10(wend / wbeg)) / np.log10(1 + vstep / clight) + 1
        )  # number of wavelengths
        if nx % 2 == 0:
            nx += 1  # force nx to be odd

        # Resolution
        # IDL way
        # resol_out = 1 / ((wend / wbeg) ** (1 / (nx - 1)) - 1)
        # vstep = clight / resol_out
        # x_seg = wbeg * (1 + 1 / resol_out) ** np.arange(nx)

        # Python way (not identical, as IDL endpoint != wend)
        # difference approx 1e-7
        x_seg = np.geomspace(wbeg, wend, num=nx)
        resol_out = 1 / np.diff(np.log(x_seg[:2]))[0]
        vstep = clight / resol_out
        return x_seg, vstep

    @staticmethod
    def _resample_mu_intensities(wave_in, intensities, wave_out):
        """Resample every mu intensity onto one shared wavelength grid.

        ``integrate_flux`` performs its broadening and pixel integration in
        array-index space, so its input must have a regular wavelength (or
        velocity) spacing.  SMElib's adaptive transfer grid does not satisfy
        that requirement.
        """
        wave_in = np.asarray(wave_in, dtype=float)
        wave_out = np.asarray(wave_out, dtype=float)
        intensities = np.asarray(intensities, dtype=float)
        if wave_in.ndim != 1 or wave_out.ndim != 1:
            raise ValueError("wavelength grids must be one-dimensional")
        if intensities.ndim != 2 or intensities.shape[1] != wave_in.size:
            raise ValueError(
                "intensities must have shape (nmu, len(wave_in))"
            )
        return np.asarray(
            [np.interp(wave_out, wave_in, profile) for profile in intensities]
        )

    @staticmethod
    def _mu_area_weights_sorted(mu):
        """Return (order, weights): rays sorted by projected radius, and their weights."""
        projected_radius = np.sqrt(1.0 - mu * mu)
        order = np.argsort(projected_radius)
        projected_radius = projected_radius[order]
        if mu.size > 1:
            boundaries = np.sqrt(
                0.5
                * (
                    projected_radius[:-1] ** 2
                    + projected_radius[1:] ** 2
                )
            )
            boundaries = np.concatenate(([0.0], boundaries, [1.0]))
            weights = boundaries[1:] ** 2 - boundaries[:-1] ** 2
        else:
            weights = np.ones(1, dtype=float)
        return order, weights

    @staticmethod
    def mu_area_weights(mu):
        """Projected-area weights of the rays ``mu``, in the order of ``mu``.

        Each ray owns the annulus between the mid-points of neighbouring
        projected radii sqrt(1 - mu**2) (squared mid-points; the outermost ray
        extends to the limb). The weights sum to one. Disc-integrated flux is
        ``pi * sum(weights * intensity)``.
        """
        mu = np.asarray(mu, dtype=float)
        if mu.ndim != 1:
            raise ValueError("mu must be one-dimensional")
        order, sorted_weights = Synthesizer._mu_area_weights_sorted(mu)
        weights = np.empty_like(sorted_weights)
        weights[order] = sorted_weights
        return weights

    @staticmethod
    def _integrate_mu_areas(mu, intensities):
        """Integrate mu-resolved values without spectral resampling.

        This is used for diagnostic quantities such as contribution functions,
        whose final axis is atmospheric depth rather than a regular spectral
        coordinate. Sending such arrays through ``integrate_flux`` would
        incorrectly spline and rebin that depth axis.
        """
        mu = np.asarray(mu, dtype=float)
        intensities = np.asarray(intensities, dtype=float)
        if mu.ndim != 1:
            raise ValueError("mu must be one-dimensional")
        if intensities.ndim != 2 or intensities.shape[0] != mu.size:
            raise ValueError(
                "intensities must have shape (len(mu), npoints)"
            )

        order, weights = Synthesizer._mu_area_weights_sorted(mu)
        intensities = intensities[order]
        return np.pi * np.sum(weights[:, None] * intensities, axis=0)

    @staticmethod
    def check_segments(sme, segments):
        if isinstance(segments, str) and segments == "all":
            segments = range(sme.nseg)
        else:
            segments = np.atleast_1d(segments)
            if np.any(segments < 0) or np.any(segments >= sme.nseg):
                raise IndexError("Segment(s) out of range")
            segments = np.unique(segments)

        if sme.mask is not None:
            segments = [
                seg for seg in segments if not np.all(sme.mask[seg] == MASK_VALUES.BAD)
            ]
        return segments

    @staticmethod
    def apply_radial_velocity_and_continuum_synth(
        wave, spec, wmod, smod, cmod, vrad, cscale, cscale_type, segments
    ):
        smod = apply_radial_velocity_and_continuum(
            wave, wmod, smod, vrad, cscale, cscale_type, segments
        )
        cmod = apply_radial_velocity_and_continuum(
            wave, wmod, cmod, vrad, None, None, segments
        )
        return smod, cmod

    @staticmethod
    def integrate_flux(mu, inten, deltav, vsini, vrt, osamp=None, wt=None, tdnlteH=False):
        """
        Produces a flux profile by integrating intensity profiles (sampled
        at various mu angles) over the visible stellar surface.

        Intensity profiles are weighted by the fraction of the projected
        stellar surface they represent, apportioning the area between
        adjacent MU points equally. Additional weights (such as those
        used in a Gauss-Legendre quadrature) can not meaningfully be
        used in this scheme.  About twice as many points are required
        with this scheme to achieve the precision of Gauss-Legendre
        quadrature.
        DELTAV, VSINI, and VRT must all be in the same units (e.g. km/s).
        If specified, OSAMP should be a positive integer.

        Parameters
        ----------
        mu : array(float) of size (nmu,)
            cosine of the angle between the outward normal and
            the line of sight for each intensity spectrum in INTEN.
        inten : array(float) of size(nmu, npts)
            intensity spectra at specified values of MU.
        deltav : float
            velocity spacing between adjacent spectrum points
            in INTEN (same units as VSINI and VRT).
        vsini : float
            maximum radial velocity, due to solid-body rotation.
        vrt : float
            radial-tangential macroturbulence parameter, i.e.
            np.sqrt(2) times the standard deviation of a Gaussian distribution
            of turbulent velocities. The same distribution function describes
            the radial motions of one component and the tangential motions of
            a second component. Each component covers half the stellar surface.
            See 'The Observation and Analysis of Stellar Photospheres', Gray.
        osamp : int, optional
            internal oversampling factor for convolutions.
            By default convolutions are done using the input points (OSAMP=1),
            but when OSAMP is set to higher integer values, the input spectra
            are first oversampled by cubic spline interpolation.

        Returns
        -------
        value : array(float) of size (npts,)
            Disk integrated flux profile.

        Note
        ------------
            If you use this algorithm in work that you publish, please cite
            Valenti & Anderson 1996, PASP, currently in preparation.
        """
        """
        History
        -----------
        Feb-88  GM
            Created ANA version.
        13-Oct-92 JAV
            Adapted from G. Marcy's ANA routi!= of the same name.
        03-Nov-93 JAV
            Switched to annular convolution technique.
        12-Nov-93 JAV
            Fixed bug. Intensity compo!=nts not added when vsini=0.
        14-Jun-94 JAV
            Reformatted for "public" release. Heavily commented.
            Pass deltav instead of 2.998d5/deltav. Added osamp
            keyword. Added rebinning logic at end of routine.
            Changed default osamp from 3 to 1.
        20-Feb-95 JAV
            Added mu as an argument to handle arbitrary mu sampling
            and remove ambiguity in intensity profile ordering.
            Interpret VTURB as np.sqrt(2)*sigma instead of just sigma.
            Replaced call_external with call to spl_{init|interp}.
        03-Apr-95 JAV
            Multiply flux by pi to give observed flux.
        24-Oct-95 JAV
            Force "nmk" padding to be at least 3 pixels.
        18-Dec-95 JAV
            Renamed from dskint() to rtint(). No longer make local
            copy of intensities. Use radial-tangential instead
            of isotropic Gaussian macroturbulence.
        26-Jan-99 JAV
            For NMU=1 and VSINI=0, assume resolved solar surface#
            apply R-T macro, but supress vsini broadening.
        01-Apr-99 GMH
            Use annuli weights, rather than assuming ==ual area.
        07-Mar-12 JAV
            Force vsini and vmac to be scalars.
        """

        # Make local copies of various input variables, which will be altered below.
        # Force vsini and especially vmac to be scalars. Otherwise mu dependence fails.

        if np.size(vsini) > 1:
            vsini = vsini[0]
        if np.size(vrt) > 1:
            vrt = vrt[0]
        nmu = np.size(mu)  # number of radii

        # Convert input MU to projected radii, R, of annuli for a star of unit radius
        #  (which is just sine, rather than cosine, of the angle between the outward
        #  normal and the line of sight).
        rmu = np.sqrt(1 - mu ** 2)  # use simple trig identity
        if nmu > 1:
            r = np.sqrt(
                0.5 * (rmu[:-1] ** 2 + rmu[1:] ** 2)
            )  # area midpoints between rmu
            r = np.concatenate(([0], r, [1]))
        else:
            r = np.array([0, 1])

        # Determine oversampling factor.
        if osamp is None:
            if vsini == 0:
                os = 2
            else:
                os = deltav / (vsini * r[r != 0])
                os = np.max(os[np.isfinite(os)])
                os = int(np.ceil(os)) + 1
        else:
            os = osamp
        # force integral value > 1
        os = round(np.clip(os, 2, 10))

        # Sort the projected radii and corresponding intensity spectra into ascending
        #  order (i.e. from disk center to the limb), which is equivalent to sorting
        #  MU in descending order.
        isort = np.argsort(rmu)
        rmu = rmu[isort]  # reorder projected radii
        if nmu == 1 and vsini != 0:
            logger.warning(
                "Vsini is non-zero, but only one projected radius (mu value) is set. No rotational broadening will be performed."
            )
            vsini = 0  # ignore vsini if only 1 mu

        # Calculate projected radii for boundaries of disk integration annuli.  The n+1
        # boundaries are selected such that r(i+1) exactly bisects the area between
        # rmu(i) and rmu(i+1). The in!=rmost boundary, r(0) is set to 0 (disk center)
        # and the outermost boundary, r(nmu) is set to 1 (limb).
        if wt is None:
            if nmu > 1:  # really want disk integration
                # Calculate integration weights for each disk integration annulus.  The weight
                # is just given by the relative area of each annulus, normalized such that
                # the sum of all weights is unity.  Weights for limb darkening are included
                # explicitly in the intensity profiles, so they aren't needed here.
                wt = r[1:] ** 2 - r[:-1] ** 2  # weights = relative areas
            else:
                wt = np.array([1.0])  # single mu value, full weight

        # Generate index vectors for input and oversampled points. Note that the
        # oversampled indicies are carefully chosen such that every "os" finely
        # sampled points fit exactly into one input bin. This makes it simple to
        # "integrate" the finely sampled points at the end of the routine.
        npts = inten.shape[1]  # number of points
        xpix = np.arange(npts, dtype=float)  # point indices
        nfine = os * npts  # number of oversampled points
        xfine = (0.5 / os) * (
            2 * np.arange(nfine, dtype=float) - os + 1
        )  # oversampled points indices

        # Loop through annuli, constructing and convolving with rotation kernels.

        yfine = np.empty(nfine)  # init oversampled intensities
        flux = np.zeros(nfine)  # init flux vector
        for imu in range(nmu):  # loop thru integration annuli

            #  Use external cubic spline routine (adapted from Numerical Recipes) to make
            #  an oversampled version of the intensity profile for the current annulus.
            ypix = inten[isort[imu]]  # extract intensity profile
            if os == 1:
                # just copy (use) original profile
                yfine = np.copy(ypix)
            else:
                # spline onto fine wavelength scale
                try:
                    cs = CubicSpline(
                        xpix, ypix, extrapolate=True
                    )
                    yfine = cs(xfine)
                except ValueError:
                    yfine = interp1d(
                        xpix, ypix, kind="linear", fill_value="extrapolate"
                    )(xfine)

            # Construct the convolution kernel which describes the distribution of
            # rotational velocities present in the current annulus. The distribution has
            # been derived analytically for annuli of arbitrary thickness in a rigidly
            # rotating star. The kernel is constructed in two pieces: o!= piece for
            # radial velocities less than the maximum velocity along the inner edge of
            # the annulus, and one piece for velocities greater than this limit.
            if vsini > 0:
                # nontrivial case
                r1 = r[imu]  # inner edge of annulus
                r2 = r[imu + 1]  # outer edge of annulus
                dv = deltav / os  # oversampled velocity spacing
                maxv = vsini * r2  # maximum velocity in annulus
                nrk = 2 * int(maxv / dv) + 3  ## oversampled kernel point
                # velocity scale for kernel
                v = dv * (np.arange(nrk, dtype=float) - ((nrk - 1) / 2))
                rkern = np.zeros(nrk)  # init rotational kernel
                j1 = np.abs(v) < vsini * r1  # low velocity points
                rkern[j1] = np.sqrt((vsini * r2) ** 2 - v[j1] ** 2) - np.sqrt(
                    (vsini * r1) ** 2 - v[j1] ** 2
                )  # generate distribution

                j2 = (np.abs(v) >= vsini * r1) & (np.abs(v) <= vsini * r2)
                rkern[j2] = np.sqrt(
                    (vsini * r2) ** 2 - v[j2] ** 2
                )  # generate distribution

                rkern = rkern / np.sum(rkern)  # normalize kernel

                # Convolve the intensity profile with the rotational velocity kernel for this
                # annulus. Pad each end of the profile with as many points as are in the
                # convolution kernel. This reduces Fourier ringing.
                yfine = _convolve_nearest(yfine, rkern)

            # Calculate projected sigma for radial and tangential velocity distributions.
            muval = mu[isort[imu]]  # current value of mu
            sigma = os * vrt / np.sqrt(2) / deltav  # standard deviation in points
            sigr = sigma * muval  # reduce by current mu value
            sigt = sigma * np.sqrt(1.0 - muval ** 2)  # reduce by np.sqrt(1-mu**2)

            # Figure out how many points to use in macroturbulence kernel.
            nmk = int(10 * sigma)
            nmk = np.clip(nmk, 3, (nfine - 3) // 2)

            # Construct radial macroturbulence kernel with a sigma of mu*VRT/np.sqrt(2).
            if sigr > 0:
                xarg = np.linspace(-nmk, nmk, 2 * nmk + 1) / sigr
                xarg = np.clip(-0.5 * xarg ** 2, -20, None)
                mrkern = np.exp(xarg)  # compute the gaussian
                mrkern = mrkern / np.sum(mrkern)  # normalize the profile
            else:
                mrkern = np.zeros(2 * nmk + 1)  # init with 0d0
                mrkern[nmk] = 1.0  # delta function

            # Construct tangential kernel with a sigma of np.sqrt(1-mu**2)*VRT/np.sqrt(2).
            if sigt > 0:
                xarg = np.linspace(-nmk, nmk, 2 * nmk + 1) / sigt
                xarg = np.clip(-0.5 * xarg ** 2, -20, None)
                mtkern = np.exp(xarg)  # compute the gaussian
                mtkern = mtkern / np.sum(mtkern)  # normalize the profile
            else:
                mtkern = np.zeros(2 * nmk + 1)  # init with 0d0
                mtkern[nmk] = 1.0  # delta function

            # Sum the radial and tangential components, weighted by surface area.
            area_r = 0.5  # assume equal areas
            area_t = 0.5  # ar+at must equal 1
            mkern = area_r * mrkern + area_t * mtkern  # add both components

            # Convolve the total flux profiles, again padding the spectrum on both ends to
            # protect against Fourier ringing.
            yfine = _convolve_nearest(yfine, mkern)

            # Add contribution from current annulus to the running total.
            if tdnlteH:
                flux = flux + wt[imu] * yfine * mu[imu] # add profile to running total
            else:
                flux = flux + wt[imu] * yfine  # add profile to running total

        flux = np.reshape(flux, (npts, os))  # convert to an array
        if tdnlteH:
            flux = np.pi * np.sum(flux, axis=1) / os  # sum, normalize
        else:
            flux = np.pi * np.sum(flux, axis=1) / os  # sum, normalize

        return flux

    def get_dll_id(self, dll=None):
        if dll is None:
            dll = self.dll
        if dll in __DLL_IDS__:
            dll_id = __DLL_IDS__[dll]
        elif dll in __DLL_DICT__:
            dll_id = dll
        else:
            dll_id = uuid.uuid4()
            __DLL_DICT__[dll_id] = dll
            __DLL_IDS__[dll] = dll_id
        return dll_id

    def get_dll(self, dll_id=None):
        if dll_id is None:
            dll_id = self.dll
        if dll_id in __DLL_DICT__:
            return __DLL_DICT__[dll_id]
        elif isinstance(dll_id, uuid.UUID):
            # Child processes spawned for pqdm do not inherit the parent's
            # module-level DLL registry, so only the UUID key survives pickling.
            # Recreate and register a fresh SME_DLL instance in that process.
            dll = SME_DLL()
            __DLL_DICT__[dll_id] = dll
            __DLL_IDS__[dll] = dll_id
            return dll
        else:
            return dll_id

    def _resolve_line_select_config(
        self,
        sme,
        linelist_mode,
        smelib_lineinfo_mode,
        line_precompute_database,
        cdr_database,
    ):
        method = str(getattr(sme, "line_select_method", "almax")).lower()
        policy = str(getattr(sme, "line_select_policy", "auto")).lower()
        recompute = str(getattr(sme, "line_select_recompute", "if_stale")).lower()
        reuse = str(getattr(sme, "line_select_reuse", "none")).lower()

        if linelist_mode == "auto":
            linelist_mode = "dynamic"
        if linelist_mode not in ("all", "dynamic"):
            raise ValueError("linelist_mode must be one of: 'all', 'dynamic'")

        if method not in ("internal", "cdr", "almax"):
            raise ValueError("line_select_method must be one of: 'internal', 'cdr', 'almax'")
        if policy not in ("auto", "strict"):
            raise ValueError("line_select_policy must be 'auto' or 'strict'")
        if recompute not in ("if_stale", "always", "never"):
            raise ValueError("line_select_recompute must be one of: 'if_stale', 'always', 'never'")
        if reuse not in ("none", "once", "always"):
            raise ValueError("line_select_reuse must be one of: 'none', 'once', 'always'")
        if reuse != "none":
            warnings.warn(
                "'line_select_reuse' is deprecated and will be removed in a future release. "
                "Its current effect is limited; prefer keeping the default 'none'.",
                DeprecationWarning,
                stacklevel=3,
            )
        if linelist_mode == "dynamic" and method == "internal":
            raise ValueError("linelist_mode='dynamic' requires line_select_method 'cdr' or 'almax'")

        chunk_size = int(
            max(
                1,
                getattr(
                    sme,
                    "line_select_chunk_size",
                    getattr(sme, "cdr_N_line_chunk", 2000),
                ),
            )
        )
        parallel = bool(getattr(sme, "line_select_parallel", False))
        n_jobs = getattr(sme, "line_select_n_jobs", None)
        if n_jobs is None:
            if parallel:
                n_lines = max(1, len(sme.linelist))
                n_jobs = int(
                    min(
                        os.cpu_count() or 1,
                        int(np.ceil(n_lines / chunk_size)),
                    )
                )
            else:
                n_jobs = 1
        n_jobs = int(max(1, n_jobs))

        if parallel and n_jobs < 2:
            parallel = False

        stale_thres = getattr(sme, "line_select_stale_thres", None)
        if not isinstance(stale_thres, dict):
            stale_thres = {
                "teff": 250.0,
                "logg": 0.5,
                "monh": 0.5,
                "vmic": 1.0,
                "accrt": 0.0,
            }

        cdr_strength = float(
            getattr(
                sme,
                "line_select_cdr_strength_thres",
                getattr(sme, "strong_depth_thres", 0.001),
            )
        )
        cdr_bin_width = float(
            getattr(
                sme,
                "line_select_cdr_bin_width",
                getattr(sme, "strong_bin_width", 0.2),
            )
        )
        line_precompute_database_eff = _resolve_line_precompute_database(
            sme,
            line_precompute_database=line_precompute_database,
            cdr_database=cdr_database,
        )
        almax_threshold = getattr(sme, "line_select_almax_threshold", None)
        if almax_threshold is None:
            almax_threshold = sme.accrt
        almax_threshold = float(almax_threshold)
        almax_use_bins = bool(getattr(sme, "line_select_almax_use_bins", False))
        almax_bin_width = float(
            getattr(
                sme,
                "line_select_almax_bin_width",
                getattr(sme, "strong_bin_width", 0.2),
            )
        )

        # Backward compatibility: explicit legacy mode takes precedence.
        if smelib_lineinfo_mode in (1, 2):
            lineinfo_mode = int(smelib_lineinfo_mode)
        elif method == "internal":
            lineinfo_mode = 0
        else:
            lineinfo_mode = 2 if policy == "strict" else 1

        return {
            "linelist_mode": linelist_mode,
            "method": method,
            "policy": policy,
            "lineinfo_mode": lineinfo_mode,
            "parallel": parallel,
            "n_jobs": n_jobs,
            "chunk_size": chunk_size,
            "worker_output": bool(getattr(sme, "cdr_pysme_out", False)),
            "recompute": recompute,
            "reuse": reuse,
            "stale_thres": stale_thres,
            "cdr_strength": cdr_strength,
            "cdr_bin_width": cdr_bin_width,
            "line_precompute_database": line_precompute_database_eff,
            "almax_threshold": almax_threshold,
            "almax_use_bins": almax_use_bins,
            "almax_bin_width": almax_bin_width,
        }

    @serialized_smelib_session
    @_with_line_info_in_wavelength_order
    def update_almax(
        self,
        sme,
        threshold=None,
        use_bins=None,
        bin_width=None,
        chunk_size=None,
        parallel=None,
        n_jobs=None,
        worker_output=None,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        cdr_grid_overwrite=False,
        mode='linear',
        dims=['teff', 'logg', 'monh'],
        show_progress_bars=None,
        allow_compute=True,
    ):
        """
        Compute ALMAX/range preselection for the full linelist and update columns:
        'almax_ratio', 'strong', 'line_range_s', 'line_range_e'.
        """

        if show_progress_bars is None:
            show_progress_bars = util.show_progress_bars

        if chunk_size is None:
            chunk_size = getattr(
                sme,
                "line_select_chunk_size",
                getattr(sme, "cdr_N_line_chunk", 2000),
            )
        chunk_size = int(max(1, chunk_size))
        if parallel is None:
            parallel = bool(getattr(sme, "line_select_parallel", False))
        else:
            parallel = bool(parallel)
        if n_jobs is None:
            n_jobs = getattr(sme, "line_select_n_jobs", None)
        if n_jobs is None:
            n_jobs = int(
                min(
                    os.cpu_count() or 1,
                    int(np.ceil(max(1, len(sme.linelist)) / chunk_size)),
                )
            )
        n_jobs = int(max(1, n_jobs))
        if n_jobs < 2:
            parallel = False
        if worker_output is None:
            worker_output = bool(getattr(sme, "cdr_pysme_out", False))
        else:
            worker_output = bool(worker_output)

        if threshold is None:
            threshold = getattr(sme, "line_select_almax_threshold", None)
            if threshold is None:
                threshold = sme.accrt
        threshold = float(threshold)
        if use_bins is None:
            use_bins = bool(getattr(sme, "line_select_almax_use_bins", False))
        else:
            use_bins = bool(use_bins)
        if bin_width is None:
            bin_width = float(
                getattr(
                    sme,
                    "line_select_almax_bin_width",
                    getattr(sme, "strong_bin_width", 0.2),
                )
            )
        else:
            bin_width = float(bin_width)

        line_precompute_database = _resolve_line_precompute_database(
            sme,
            line_precompute_database=line_precompute_database,
            cdr_database=cdr_database,
        )
        if line_precompute_database is not None:
            self._interpolate_or_compute_and_update_linelist(
                sme,
                line_precompute_database,
                cdr_create=cdr_create,
                cdr_grid_overwrite=cdr_grid_overwrite,
                mode=mode,
                dims=dims,
                show_progress_bars=show_progress_bars,
                method="almax",
                metric_name="almax_ratio",
                threshold=threshold,
                use_bins=use_bins,
                bin_width=bin_width,
                allow_compute=allow_compute,
            )
            return sme

        if not allow_compute:
            raise FileNotFoundError(
                "ALMAX precompute cache requested but no line_precompute_database was provided."
            )

        n_chunk = int(np.ceil(len(sme.linelist) / chunk_size))
        sub_linelist = [
            sme.linelist[chunk_size * i : chunk_size * (i + 1)] for i in range(n_chunk)
        ]

        # Copy a lightweight template SME for chunk workers.
        sub_sme_init = SME_Structure()
        exclude_keys = [
            "_wave",
            "_synth",
            "_spec",
            "_uncs",
            "_mask",
            "_SME_Structure__wran",
            "_normalize_by_continuum",
            "_specific_intensities_only",
            "_telluric",
            "__cont",
            "_linelist",
            "_fitparameters",
            "_fitresults",
        ]
        for key, value in sme.__dict__.items():
            if key not in exclude_keys and "cscale" not in key and "vrad" not in key:
                setattr(sub_sme_init, key, deepcopy(value))
        sub_sme_init.wave = np.arange(5000, 5010, 1)
        sub_sme_init.line_select_almax_threshold = threshold

        results = []
        if parallel:
            sub_sme = []
            for i in range(n_chunk):
                one = deepcopy(sub_sme_init)
                one.linelist = sub_linelist[i]
                sub_sme.append(one)

            if worker_output:
                results = pqdm(
                    sub_sme,
                    _compute_almax_lineinfo_for_sme,
                    n_jobs=n_jobs,
                    disable=not show_progress_bars,
                )
            else:
                with open(os.devnull, "w") as devnull, redirect_stdout(devnull):
                    results = pqdm(
                        sub_sme,
                        _compute_almax_lineinfo_for_sme,
                        n_jobs=n_jobs,
                        disable=not show_progress_bars,
                    )
        else:
            for i in tqdm(range(n_chunk), disable=not show_progress_bars):
                one = deepcopy(sub_sme_init)
                one.linelist = sub_linelist[i]
                results.append(_compute_almax_lineinfo_for_sme(one))

        # Merge results in original order.
        almax_list = []
        range_s_list = []
        range_e_list = []
        line_ion_mask_list = []
        for i in range(n_chunk):
            out = results[i]
            almax = np.asarray(out["almax"], dtype=np.float64)
            line_range = np.asarray(out["line_range"], dtype=np.float64)
            line_ion_mask = np.asarray(out["line_ion_mask"], dtype=bool)
            valid = ~line_ion_mask

            range_s = np.full(almax.size, np.nan, dtype=np.float64)
            range_e = np.full(almax.size, np.nan, dtype=np.float64)
            range_s[valid] = line_range[valid, 0]
            range_e[valid] = line_range[valid, 1]

            almax_list.append(almax)
            range_s_list.append(range_s)
            range_e_list.append(range_e)
            line_ion_mask_list.append(line_ion_mask)

        almax_all = np.concatenate(almax_list)
        range_s_all = np.concatenate(range_s_list)
        range_e_all = np.concatenate(range_e_list)
        line_ion_mask_all = np.concatenate(line_ion_mask_list)

        if len(almax_all) != len(sme.linelist):
            raise ValueError("ALMAX preselection merge failed: line count mismatch.")
        sme.linelist._lines["almax_ratio"] = almax_all
        sme.linelist._lines["line_range_s"] = range_s_all
        sme.linelist._lines["line_range_e"] = range_e_all
        self._finalize_almax_fields(
            sme,
            threshold=threshold,
            use_bins=use_bins,
            bin_width=bin_width,
            line_ion_mask=line_ion_mask_all,
        )

        return sme

    def _finalize_almax_fields(self, sme, threshold, use_bins, bin_width, line_ion_mask=None):
        almax_all = np.asarray(sme.linelist["almax_ratio"], dtype=np.float64)
        strong_all = np.zeros(almax_all.size, dtype=bool)
        if line_ion_mask is None:
            valid_all = np.isfinite(almax_all)
        else:
            valid_all = ~np.asarray(line_ion_mask, dtype=bool)

        if np.any(valid_all):
            if use_bins:
                wl_all = np.asarray(sme.linelist["wlcent"], dtype=float)
                strong_valid = self.flag_strong_lines_by_bins(
                    wl_all,
                    almax_all,
                    bin_width=bin_width,
                    threshold=threshold,
                    valid_mask=valid_all,
                )
                strong_all[:] = np.asarray(strong_valid, dtype=bool)
            else:
                strong_all[valid_all] = almax_all[valid_all] >= threshold

        sme.linelist._lines["strong"] = strong_all

        # Metadata for stale detection.
        sme.linelist.almax_paras = np.array(
            [
                sme.teff,
                sme.logg,
                sme.monh,
                sme.vmic,
                sme.accrt,
                threshold,
                float(use_bins),
                bin_width,
            ]
        )
        sme.linelist.almax_paras_thres = getattr(sme, "line_select_stale_thres", {}).copy()
        sme.linelist.almax_paras_h_line_state = _hydrogen_line_state(sme)
        sme.linelist.almax_abund = _lineinfo_abundance_state(sme).copy()
        return sme
    
    # @profile
    @serialized_smelib_session
    @_once_per_scattering_workflow
    @_with_lines_in_wavelength_order
    def synthesize_spectrum(
        self,
        sme,
        segments="all",
        passLineList=True,
        passAtmosphere=True,
        passAbund=False,
        passNLTE=True,
        updateStructure=True,
        updateLineList=False,
        reuse_wavelength_grid=False,
        radial_velocity_mode="robust",
        dll_id=None,
        linelist_mode='all',
        get_opacity=False,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        keep_line_opacity=False,
        vbroad_expend_ratio=2,
        contribution_function=False,
        smelib_lineinfo_mode=0,
    ):
        """
        Calculate the synthetic spectrum based on the parameters passed in the SME structure
        The wavelength range of each segment is set in sme.wran
        The specific wavelength grid is given by sme.wave, or is generated on the fly if sme.wave is None

        Will try to fit radial velocity RV and continuum to observed spectrum, depending on vrad_flag and cscale_flag

        Other important fields:
        sme.iptype: instrument broadening type

        Parameters
        ----------
        sme : SME_Struct
            sme structure, with all necessary parameters for the calculation
        setLineList : bool, optional
            wether to pass the linelist to the c library (default: True)
        passAtmosphere : bool, optional
            wether to pass the atmosphere to the c library (default: True)
        passAbund : bool, optional
            update abundances and rerun the EOS while reusing the atmosphere
            already resident in SMElib. This is implicit when
            ``passAtmosphere=True`` (default: False)
        passNLTE : bool, optional
            wether to pass NLTE departure coefficients to the c library (default: True)
        reuse_wavelength_grid : bool, optional
            wether to use sme.wint as the output grid of the function or create a new grid (default: False)

        Returns
        -------
        sme : SME_Struct
            same sme structure with synthetic spectrum in sme.smod
        """
        line_precompute_database = _normalize_line_precompute_database_arg(
            line_precompute_database=line_precompute_database,
            cdr_database=cdr_database,
            stacklevel=3,
        )
        cdr_database = None

        # Prepare profile-based NLTE corrections before segment synthesis.
        self._prepare_profile_nlte(sme)

        if sme is not self.known_sme:
            logger.debug("Synthesize spectrum")
            logger.debug("%s", sme)
            self.known_sme = sme

        # Define constants
        n_segments = sme.nseg
        cscale_degree = sme.cscale_degree

        # fix impossible input
        if "spec" not in sme or sme.spec is None:
            sme.vrad_flag = "none"
            sme.cscale_flag = "none"
        else:
            if "uncs" not in sme or sme.uncs is None:
                sme.uncs = np.ones(sme.spec.size)
            if "mask" not in sme or sme.mask is None:
                sme.mask = np.full(sme.spec.size, MASK_VALUES.LINE)
            for i in range(sme.nseg):
                mask = ~np.isfinite(sme.spec[i])
                mask |= sme.uncs[i] == 0
                sme.mask[i][mask] = MASK_VALUES.BAD

        if radial_velocity_mode != "robust" and ("cscale" not in sme or "vrad" not in sme):
            radial_velocity_mode = "robust"

        segments = self.check_segments(sme, segments)

        # Prepare arrays
        vrad, _, cscale, _ = null_result(sme.nseg, sme.cscale_degree, sme.cscale_type)

        wave = [np.zeros(0) for _ in range(n_segments)]
        smod = [[] for _ in range(n_segments)]
        cmod = [[] for _ in range(n_segments)]
        wmod = [[] for _ in range(n_segments)]
        central_depth = [[] for _ in range(n_segments)]
        line_range = [[] for _ in range(n_segments)]
        opacity = [[] for _ in range(n_segments)]
        line_index_map = None
        smelib_line_mask = None
        if contribution_function:
            sme.contribution_function = [[] for _ in range(n_segments)]
        if updateStructure:
            sme.linelist._lines['nlte_flag'] = -1

        # If wavelengths are already defined use those as output
        if "wave" in sme:
            wave = [w for w in sme.wave]

        dll = self.get_dll(dll_id)
        if linelist_mode == "auto":
            warnings.warn(
                "'linelist_mode=\"auto\"' is deprecated; use 'linelist_mode=\"dynamic\"' instead.",
                DeprecationWarning,
                stacklevel=2,
            )
        ls_cfg = self._resolve_line_select_config(
            sme,
            linelist_mode,
            smelib_lineinfo_mode,
            line_precompute_database,
            cdr_database,
        )
        linelist_mode = ls_cfg["linelist_mode"]
        line_select_method = ls_cfg["method"]
        lineinfo_mode = ls_cfg["lineinfo_mode"]
        line_precompute_database = ls_cfg["line_precompute_database"]
        defer_almax_to_main_dll = False
        prepared_opacity_segment = None

        # Re-entrancy guard: update_cdr internally calls synthesize_spectrum on
        # chunked sub-SME objects to compute line information. Those internal
        # calls must not re-enter CDR preselection again.
        if self.update_cdr_switch and line_select_method == "cdr":
            line_select_method = "internal"
            lineinfo_mode = 0

        # Sync CDR thresholds with unified names.
        sme.strong_depth_thres = ls_cfg["cdr_strength"]
        sme.strong_bin_width = ls_cfg["cdr_bin_width"]
        sme.cdr_parallel = ls_cfg["parallel"]
        sme.cdr_n_jobs = ls_cfg["n_jobs"]
        sme.cdr_N_line_chunk = ls_cfg["chunk_size"]
        dll.SetLineInfoMode(int(lineinfo_mode))

        # Method-specific line-selection precompute.
        if line_select_method == "cdr":
            stale = ls_cfg["stale_thres"]
            teff_th = float(stale.get("teff", sme.linelist.cdr_paras_thres.get("teff", 250)))
            logg_th = float(stale.get("logg", sme.linelist.cdr_paras_thres.get("logg", 0.5)))
            monh_th = float(stale.get("monh", sme.linelist.cdr_paras_thres.get("monh", 0.5)))
            vmic_th = float(stale.get("vmic", sme.linelist.cdr_paras_thres.get("vmic", 1.0)))

            cdr_paras = getattr(sme.linelist, "cdr_paras", None)
            cdr_mode = getattr(sme.linelist, "cdr_paras_h_line_state", None)
            current_h_line_state = _hydrogen_line_state(sme)
            has_cols = {"central_depth", "line_range_s", "line_range_e"}.issubset(
                sme.linelist._lines.columns
            )
            # line info without the hydrogen-line state predates SMElib 6.13.22
            stale_model = cdr_mode is None
            if cdr_mode is not None and str(cdr_mode).lower() != current_h_line_state:
                stale_model = True
            if cdr_paras is None:
                stale_model = True
            if cdr_paras is not None:
                cdr_paras = np.asarray(cdr_paras, dtype=float).ravel()
                if cdr_paras.size > 0 and np.abs(cdr_paras[0] - sme.teff) >= teff_th:
                    stale_model = True
                if cdr_paras.size > 1 and np.abs(cdr_paras[1] - sme.logg) >= logg_th:
                    stale_model = True
                if cdr_paras.size > 2 and np.abs(cdr_paras[2] - sme.monh) >= monh_th:
                    stale_model = True
                if cdr_paras.size > 3 and np.abs(cdr_paras[3] - sme.vmic) >= vmic_th:
                    stale_model = True
            need_update_cdr = (not has_cols) or stale_model or cdr_create
            if ls_cfg["recompute"] == "always":
                need_update_cdr = True

            if need_update_cdr:
                allow_compute = ls_cfg["recompute"] != "never"
                try:
                    sme = self.update_cdr(
                        sme,
                        chunk_size=ls_cfg["chunk_size"],
                        parallel=ls_cfg["parallel"],
                        n_jobs=ls_cfg["n_jobs"],
                        worker_output=ls_cfg["worker_output"],
                        line_precompute_database=line_precompute_database,
                        cdr_database=cdr_database,
                        cdr_create=cdr_create,
                        show_progress_bars=util.show_progress_bars,
                        allow_compute=allow_compute,
                    )
                except FileNotFoundError as exc:
                    if line_precompute_database is None:
                        msg = (
                            "line_select_recompute='never' but CDR line-info is missing/stale "
                            "and no line_precompute_database was provided."
                        )
                    else:
                        msg = (
                            "line_select_recompute='never' but CDR line-info is missing/stale "
                            "and no matching entry was found in line_precompute_database."
                        )
                    raise ValueError(
                        msg
                    ) from exc

            strong_depth_prev = sme.linelist.cdr_paras_thres.get("strong_depth")
            strong_bin_width_prev = sme.linelist.cdr_paras_thres.get("strong_bin_width")
            strong_depth_matches = (
                strong_depth_prev is not None
                and np.isclose(float(strong_depth_prev), float(sme.strong_depth_thres))
            )
            strong_bin_width_matches = (
                strong_bin_width_prev is not None
                and np.isclose(float(strong_bin_width_prev), float(sme.strong_bin_width))
            )
            need_update_strong = (
                need_update_cdr
                or "strong" not in sme.linelist._lines.columns
                or not strong_depth_matches
                or not strong_bin_width_matches
            )
            if ls_cfg["recompute"] == "always":
                need_update_strong = True

            if need_update_strong:
                strong_mask = self.flag_strong_lines_by_bins(
                    sme.linelist["wlcent"],
                    sme.linelist["central_depth"],
                    bin_width=sme.strong_bin_width,
                    threshold=sme.strong_depth_thres,
                )
                sme.linelist._lines["strong"] = np.asarray(strong_mask, dtype=bool)
                sme.linelist.cdr_paras_thres["strong_depth"] = float(sme.strong_depth_thres)
                sme.linelist.cdr_paras_thres["strong_bin_width"] = float(sme.strong_bin_width)

        elif line_select_method == "almax":
            stale = ls_cfg["stale_thres"]
            teff_th = float(stale.get("teff", 250.0))
            logg_th = float(stale.get("logg", 0.5))
            monh_th = float(stale.get("monh", 0.5))
            vmic_th = float(stale.get("vmic", 1.0))
            accrt_th = float(stale.get("accrt", 0.0))

            almax_paras = getattr(sme.linelist, "almax_paras", None)
            stored_almax_abund = getattr(sme.linelist, "almax_abund", None)
            almax_abundance_changed = (
                stored_almax_abund is not None
                and not _lineinfo_abundances_match(stored_almax_abund, sme)
            )
            almax_abundance_stale = (
                stored_almax_abund is None or almax_abundance_changed
            )
            almax_mode = getattr(sme.linelist, "almax_paras_h_line_state", None)
            current_h_line_state = _hydrogen_line_state(sme)
            has_cols = {"almax_ratio", "line_range_s", "line_range_e", "strong"}.issubset(
                sme.linelist._lines.columns
            )
            # line info without the hydrogen-line state predates SMElib 6.13.22
            stale_model = almax_mode is None
            if almax_mode is not None and str(almax_mode).lower() != current_h_line_state:
                stale_model = True
            if almax_paras is None:
                stale_model = True
            if almax_abundance_stale:
                stale_model = True
            if almax_paras is not None:
                almax_paras = np.asarray(almax_paras, dtype=float).ravel()
                if almax_paras.size > 0 and np.abs(almax_paras[0] - sme.teff) >= teff_th:
                    stale_model = True
                if almax_paras.size > 1 and np.abs(almax_paras[1] - sme.logg) >= logg_th:
                    stale_model = True
                if almax_paras.size > 2 and np.abs(almax_paras[2] - sme.monh) >= monh_th:
                    stale_model = True
                if almax_paras.size > 3 and np.abs(almax_paras[3] - sme.vmic) >= vmic_th:
                    stale_model = True
                if almax_paras.size > 4 and np.abs(almax_paras[4] - sme.accrt) > accrt_th:
                    stale_model = True
                if (
                    almax_paras.size > 5
                    and not np.isclose(almax_paras[5], ls_cfg["almax_threshold"])
                ):
                    stale_model = True
                use_bins_cfg = bool(ls_cfg["almax_use_bins"])
                if almax_paras.size <= 6 and use_bins_cfg:
                    stale_model = True
                elif almax_paras.size > 6 and bool(round(almax_paras[6])) != use_bins_cfg:
                    stale_model = True
                if use_bins_cfg:
                    if (
                        almax_paras.size <= 7
                        or not np.isclose(almax_paras[7], ls_cfg["almax_bin_width"])
                    ):
                        stale_model = True
            need_update_almax = (not has_cols) or stale_model or cdr_create
            if ls_cfg["recompute"] == "always":
                need_update_almax = True

            if need_update_almax:
                logger.info("Updating linelist ALMAX and line range.")
                allow_compute = ls_cfg["recompute"] != "never"
                # With the full line list resident in the main DLL, compute
                # ALMAX after that DLL's model/opacity setup.  The immediately
                # following Transf can then consume the one-shot LINEOPAC/Voigt
                # state instead of calculating it a second time.  Dynamic
                # filtering needs the ranges before InputLineList, while
                # parallel workflows retain their separate precompute path.
                # An atmosphere-only cache is bypassed after an observed
                # abundance change because its key cannot prove a match.
                defer_almax_to_main_dll = bool(
                    allow_compute
                    and (passLineList or passAtmosphere or passAbund)
                    and linelist_mode == "all"
                    and not ls_cfg["parallel"]
                    and (
                        line_precompute_database is None
                        or almax_abundance_changed
                    )
                    and len(segments) > 0
                )
                if not defer_almax_to_main_dll:
                    # Cached ALMAX entries are not keyed by the full
                    # element-by-element abundance vector.  Once abundance
                    # changes, calculate fresh information instead of loading
                    # an otherwise matching but physically stale cache entry.
                    almax_database = (
                        False
                        if almax_abundance_changed
                        else line_precompute_database
                    )
                    try:
                        sme = self.update_almax(
                            sme,
                            threshold=ls_cfg["almax_threshold"],
                            use_bins=ls_cfg["almax_use_bins"],
                            bin_width=ls_cfg["almax_bin_width"],
                            chunk_size=ls_cfg["chunk_size"],
                            parallel=ls_cfg["parallel"],
                            n_jobs=ls_cfg["n_jobs"],
                            worker_output=ls_cfg["worker_output"],
                            line_precompute_database=almax_database,
                            cdr_database=(
                                False if almax_abundance_changed else cdr_database
                            ),
                            cdr_create=cdr_create,
                            show_progress_bars=util.show_progress_bars,
                            allow_compute=allow_compute,
                        )
                    except FileNotFoundError as exc:
                        if line_precompute_database is None:
                            msg = (
                                "line_select_recompute='never' but ALMAX line-info is missing/stale "
                                "and no line_precompute_database was provided."
                            )
                        else:
                            msg = (
                                "line_select_recompute='never' but ALMAX line-info is missing/stale "
                                "and no matching entry was found in line_precompute_database."
                            )
                        raise ValueError(
                            msg
                        ) from exc

        # Input Model data to C library
        dll.SetLibraryPath()
        _configure_continuum_opacity_grid(dll, sme)
        _configure_adaptive_transfer_grid(dll, sme)
        if sme.continuum_scattering_mode != 2:
            dll.SetContinuumScatteringSourceMode(sme.continuum_scattering_mode)
        if passLineList:
            line_selection_mask = np.ones(len(sme.linelist), dtype=bool)
            linelist_for_smelib = sme.linelist
            if linelist_mode == "dynamic":
                line_indices = sme.linelist['wlcent'] < 0
                v_broad = np.sqrt(sme.vmac**2 + sme.vsini**2 + (clight/sme.ipres)**2)
                for i in range(sme.nseg):
                    line_indices |= (sme.linelist['line_range_e'] > sme.wran[i][0] * (1 - vbroad_expend_ratio*v_broad/clight)) & (sme.linelist['line_range_s'] < sme.wran[i][1] * (1 + vbroad_expend_ratio*v_broad/clight))
                line_indices &= np.asarray(sme.linelist['strong'], dtype=bool)
                sme.linelist._lines['use_indices'] = line_indices
                line_selection_mask = np.asarray(line_indices, dtype=bool)
                linelist_for_smelib = sme.linelist[line_indices]
            elif "use_indices" in sme.linelist._lines.columns:
                # ``use_indices`` is internal state from an earlier dynamic
                # synthesis.  It must not affect NLTE matching in all-lines mode.
                del sme.linelist._lines["use_indices"]

            line_ion_mask = np.asarray(
                dll.InputLineList(linelist_for_smelib), dtype=bool
            )
            if line_ion_mask.ndim != 1 or line_ion_mask.size != len(
                linelist_for_smelib
            ):
                raise RuntimeError(
                    "SMElib returned a line discard mask that does not match "
                    "the imported Python line list"
                )

            # NLTE matching uses indices in ``linelist_for_smelib`` while
            # SMElib compacts that list by removing unsupported ionization
            # stages.  Preserve the explicit mapping between both index spaces.
            line_index_map = _build_smelib_line_index_map(line_ion_mask)

            selected_rows = np.flatnonzero(line_selection_mask)
            kept_rows = selected_rows[~line_ion_mask]
            discarded_rows = selected_rows[line_ion_mask]
            smelib_line_mask = np.zeros(len(sme.linelist), dtype=bool)
            smelib_line_mask[kept_rows] = True
            full_line_ion_mask = np.zeros(len(sme.linelist), dtype=bool)
            full_line_ion_mask[discarded_rows] = True
            sme.line_ion_mask = full_line_ion_mask
            sme._resident_line_order = sme._line_order

            if lineinfo_mode in (1, 2) and not defer_almax_to_main_dll:
                cols = set(linelist_for_smelib._lines.columns)
                required_cols = {"line_range_s", "line_range_e"}
                missing_cols = sorted(required_cols - cols)

                # Build strong mask from existing column or central depth.
                if "strong" in cols:
                    strong_all = np.asarray(linelist_for_smelib["strong"], dtype=np.uint8)
                elif "central_depth" in cols:
                    strong_all = np.asarray(
                        self.flag_strong_lines_by_bins(
                            linelist_for_smelib["wlcent"],
                            linelist_for_smelib["central_depth"],
                            bin_width=ls_cfg["cdr_bin_width"],
                            threshold=ls_cfg["cdr_strength"],
                        ),
                        dtype=np.uint8,
                    )
                else:
                    strong_all = None

                if strong_all is None:
                    missing_cols.append("strong/central_depth")

                if missing_cols:
                    msg = (
                        f"SMElib lineinfo mode={lineinfo_mode} requested but missing "
                        f"precomputed columns: {', '.join(missing_cols)}"
                    )
                    if lineinfo_mode == 2:
                        raise ValueError(msg)
                    logger.warning("%s. Falling back to mode 0.", msg)
                    dll.SetLineInfoMode(0)
                else:
                    keep_mask = ~np.asarray(line_ion_mask, dtype=bool)
                    range_s = np.asarray(linelist_for_smelib["line_range_s"], dtype=np.float64)[keep_mask]
                    range_e = np.asarray(linelist_for_smelib["line_range_e"], dtype=np.float64)[keep_mask]
                    strong_mask = np.asarray(strong_all, dtype=np.uint8)[keep_mask]

                    if "central_depth" in cols:
                        depth = np.asarray(linelist_for_smelib["central_depth"], dtype=np.float64)[keep_mask]
                        dll.InputLinePrecomputedInfo(range_s, range_e, strong_mask, depth)
                    else:
                        dll.InputLinePrecomputedInfo(range_s, range_e, strong_mask)
        else:
            # Reuse the mapping associated with the line list already resident
            # in this SMElib instance.  This keeps ``passLineList=False``
            # compatible while retaining the same index contract.
            line_selection_mask, full_line_ion_mask = _resident_line_masks(sme)
            line_index_map = _build_smelib_line_index_map(
                full_line_ion_mask[line_selection_mask]
            )
            smelib_line_mask = line_selection_mask & ~full_line_ion_mask
        if (
            not passLineList
            and hasattr(updateLineList, "__len__")
            and len(updateLineList) > 0
        ):
            # InputLineList already includes all current Python-side values.  An
            # incremental update is only needed when reusing the line list that
            # is resident in SMElib.  Translate requested Python indices into
            # the compact SMElib index space before applying that update.
            update_indices = np.asarray(updateLineList, dtype=np.intp)
            if update_indices.ndim != 1:
                raise ValueError("updateLineList must be a one-dimensional array")
            if np.any((update_indices < 0) | (update_indices >= len(sme.linelist))):
                raise IndexError("updateLineList contains an invalid Python line index")
            if sme._line_order is not None:
                # from rows of the caller's line list to rows of the sorted one
                update_indices = np.argsort(sme._line_order)[update_indices]

            python_to_smelib = np.full(len(sme.linelist), -1, dtype=np.intp)
            python_to_smelib[smelib_line_mask] = np.arange(
                np.count_nonzero(smelib_line_mask), dtype=np.intp
            )
            smelib_update_indices = python_to_smelib[update_indices]
            smelib_update_indices = smelib_update_indices[smelib_update_indices >= 0]
            if smelib_update_indices.size:
                wlcent = np.asarray(sme.linelist["wlcent"], dtype=float)
                if np.any(np.diff(wlcent[smelib_line_mask]) < 0):
                    raise ValueError(
                        "The new wavelengths change the order of the lines held by "
                        "SMElib, which updateLineList cannot do; pass the whole "
                        "line list again with passLineList=True"
                    )
                dll.UpdateLineList(
                    sme.atomic[smelib_line_mask],
                    sme.species[smelib_line_mask],
                    smelib_update_indices,
                )
        if passAtmosphere:
            sme = self.get_atmosphere(sme)
            if sme.mu_dynamic:
                self.dynamically_update_mu(sme)
            dll.InputModel(sme.teff, sme.logg, sme.vmic, sme.atmo)
        if passAtmosphere or passAbund:
            dll.InputAbund(sme.abund)
            with warnings.catch_warnings(record=True) as caught_warnings:
                warnings.simplefilter("always")
                dll.Ionization(0)
            for caught in caught_warnings:
                logger.warning("%s", caught.message)
        if passAtmosphere:
            dll.SetVWscale(sme.gam6)
            dll.SetH2broad(sme.h2broad)
        if passNLTE or _needs_safe_departures(sme, dll):
            _load_nlte_departures(sme, dll, self.lfs_nlte, line_index_map)
        # Configure the shared native state after loading coefficients and before
        # deferred ALMAX. Leave it intact for the segments that consume its cache.
        if sme.continuum_scattering_mode == 2:
            _configure_continuum_scattering(dll, sme)

        if defer_almax_to_main_dll:
            # Prepare the first requested segment exactly as synthesize_segment
            # would, then keep that opacity state intact through ALMAXRange and
            # the first Transf call.
            first_segment = int(next(iter(segments)))
            vrad_seg = (
                sme.vrad[first_segment]
                if sme.vrad[first_segment] is not None
                else 0
            )
            wbeg, wend = self.get_wavelengthrange(
                sme.wran[first_segment], vrad_seg, sme.vsini
            )
            with _hydrogen_line_settings(sme, dll):
                dll.InputWaveRange(wbeg - 2, wend + 2)
                dll.Opacity()
                almax, ranges = dll.ALMAXRange(accrt=ls_cfg["almax_threshold"])

            almax = np.asarray(almax, dtype=np.float64)
            ranges = np.asarray(ranges, dtype=np.float64)
            n_smelib_lines = int(np.count_nonzero(smelib_line_mask))
            if almax.shape != (n_smelib_lines,) or ranges.shape != (
                n_smelib_lines,
                2,
            ):
                raise RuntimeError(
                    "SMElib ALMAX output does not match the imported line-list mapping"
                )

            almax_all = np.full(len(sme.linelist), np.nan, dtype=np.float64)
            range_s_all = np.full(len(sme.linelist), np.nan, dtype=np.float64)
            range_e_all = np.full(len(sme.linelist), np.nan, dtype=np.float64)
            almax_all[smelib_line_mask] = almax
            range_s_all[smelib_line_mask] = ranges[:, 0]
            range_e_all[smelib_line_mask] = ranges[:, 1]
            sme.linelist._lines["almax_ratio"] = almax_all
            sme.linelist._lines["line_range_s"] = range_s_all
            sme.linelist._lines["line_range_e"] = range_e_all
            self._finalize_almax_fields(
                sme,
                threshold=ls_cfg["almax_threshold"],
                use_bins=ls_cfg["almax_use_bins"],
                bin_width=ls_cfg["almax_bin_width"],
                line_ion_mask=sme.line_ion_mask,
            )

            dll.InputLinePrecomputedInfo(
                range_s_all[smelib_line_mask],
                range_e_all[smelib_line_mask],
                np.asarray(sme.linelist["strong"], dtype=np.uint8)[
                    smelib_line_mask
                ],
            )
            prepared_opacity_segment = first_segment

        # Loop over segments
        #   Input Wavelength range and Opacity
        #   Calculate spectral synthesis for each
        #   Interpolate onto geomspaced wavelength grid
        #   Apply instrumental and turbulence broadening
        keep_line_opacity_eff = keep_line_opacity
        if line_select_method in ("cdr", "almax") and ls_cfg["reuse"] != "none":
            keep_line_opacity_eff = True
        compute_lineinfo = bool(self.update_cdr_switch)
        sme.first_segment = True
        for il in tqdm(segments, desc="Segments", leave=True, disable=not util.show_progress_bars):
            wmod[il], smod[il], cmod[il], central_depth[il], line_range[il], opacity[il] = self.synthesize_segment(
                sme,
                il,
                reuse_wavelength_grid,
                dll_id=dll_id,
                get_opacity=get_opacity,
                keep_line_opacity=keep_line_opacity_eff,
                contribution_function=contribution_function,
                compute_lineinfo=compute_lineinfo,
                opacity_is_prepared=(il == prepared_opacity_segment),
                _scattering_configured=True,
            )
        for il in segments:
            if "wave" not in sme or len(sme.wave[il]) == 0:
                # trim padding
                wbeg, wend = sme.wran[il]
                itrim = (wmod[il] > wbeg) & (wmod[il] < wend)
                # Force endpoints == wavelength range
                wave[il] = np.concatenate(([wbeg], wmod[il][itrim], [wend]))

        if sme.specific_intensities_only:
            wint_out = [np.asarray(wmod[i], dtype=float) for i in range(n_segments)]
            sint_out = [np.asarray(smod[i]) for i in range(n_segments)]
            cint_out = [np.asarray(cmod[i]) for i in range(n_segments)]

            # Trim specific intensities to each segment wavelength range.
            for il in segments:
                wbeg, wend = sme.wran[il]
                if wint_out[il].size == 0:
                    continue
                keep = (wint_out[il] >= wbeg) & (wint_out[il] <= wend)
                wint_out[il] = wint_out[il][keep]
                if sint_out[il].ndim == 2:
                    sint_out[il] = sint_out[il][:, keep]
                else:
                    sint_out[il] = sint_out[il][keep]
                if cint_out[il].ndim == 2:
                    cint_out[il] = cint_out[il][:, keep]
                else:
                    cint_out[il] = cint_out[il][keep]

            # Store intensity-level outputs on sme and return sme.
            sme.wint = wint_out
            sme.sint = sint_out
            sme.cint = cint_out
            return sme

        # For testing wavegrid
        sme.wmod = wmod.copy()
        sme.smod = smod.copy()
        sme.cmod = cmod.copy()
        sme.opacity = opacity.copy()

        # Fit continuum and radial velocity
        # And interpolate the flux onto the wavelength grid
        if radial_velocity_mode == "robust":
            cscale, cscale_unc, vrad, vrad_unc = match_rv_continuum(
                sme, segments, wmod, smod
            )
            logger.debug("Radial velocity: %s", str(vrad))
            logger.debug("Continuum coefficients: %s", str(cscale))
        elif radial_velocity_mode == "fast":
            cscale, vrad = sme.cscale, sme.vrad
        else:
            raise ValueError("Radial Velocity mode not understood")

        smod, cmod = self.apply_radial_velocity_and_continuum_synth(
            wave,
            sme.spec,
            wmod,
            smod,
            cmod,
            vrad,
            cscale,
            sme.cscale_type,
            segments,
        )

        # Merge all segments
        # if sme already has a wavelength this should be the same
        if updateStructure:
            if "wave" not in sme:
                # TODO: what if not all segments are there?
                sme.wave = wave
            if "synth" not in sme:
                sme.synth = smod
            if "cont" not in sme:
                sme.cont = cmod

            for s in segments:
                sme.wave[s] = wave[s]
                sme.synth[s] = smod[s]
                sme.cont[s] = cmod[s]
                # sme.central_depth[s] = central_depth[s]
                # sme.line_range[s] = line_range[s]


            if passLineList and self.update_cdr_switch:
                s = 0
                if len(central_depth[s]) > 0:
                    if (
                        smelib_line_mask is None
                        or len(central_depth[s])
                        != np.count_nonzero(smelib_line_mask)
                    ):
                        raise RuntimeError(
                            "SMElib line diagnostics do not match the imported "
                            "line-list mapping"
                        )
                    sme.linelist._lines.loc[
                        smelib_line_mask, 'central_depth'
                    ] = central_depth[s]
                    sme.linelist._lines.loc[sme.line_ion_mask, 'central_depth'] = np.nan
                    sme.linelist._lines.loc[
                        smelib_line_mask, 'line_range_s'
                    ] = line_range[s][:, 0]
                    sme.linelist._lines.loc[
                        smelib_line_mask, 'line_range_e'
                    ] = line_range[s][:, 1]
                    sme.linelist._lines.loc[sme.line_ion_mask, 'line_range_s'] = np.nan
                    sme.linelist._lines.loc[sme.line_ion_mask, 'line_range_e'] = np.nan
                    sme.linelist.cdr_paras = np.array([sme.teff, sme.logg, sme.monh, sme.vmic])
                    sme.linelist.cdr_paras_h_line_state = _hydrogen_line_state(sme)
                    # Manually change the 2000 line_range to 0.03.
                    indices = np.isclose(sme.linelist['line_range_e'] - sme.linelist['line_range_s'], 2000, rtol=1e-4, atol=5, equal_nan=False)
                    sme.linelist._lines.loc[indices, 'line_range_s'] = sme.linelist._lines.loc[indices, 'wlcent']-0.3
                    sme.linelist._lines.loc[indices, 'line_range_e'] = sme.linelist._lines.loc[indices, 'wlcent']+0.3

            if sme.cscale_type in ["spline", "spline+mask"]:
                sme.cscale = np.asarray(cscale)
                sme.cscale_unc = np.asarray(cscale_unc)
            elif sme.cscale_flag not in ["fix", "none"]:
                for s in np.arange(sme.nseg):
                    if s not in segments:
                        cscale[s] = sme.cscale[s]
                sme.cscale = np.asarray(cscale)
                sme.cscale_unc = np.asarray(cscale_unc)

            sme.vrad = np.asarray(vrad)
            sme.vrad_unc = np.asarray(vrad_unc)
            nlte_flags = dll.GetNLTEflags()
            if smelib_line_mask is None or len(nlte_flags) != np.count_nonzero(
                smelib_line_mask
            ):
                raise RuntimeError(
                    "SMElib NLTE flags do not match the imported line-list mapping"
                )
            full_nlte_flags = np.zeros(len(sme.linelist), dtype=bool)
            full_nlte_flags[smelib_line_mask] = np.asarray(nlte_flags, dtype=bool)
            sme.nlte.flags = full_nlte_flags
            sme.linelist._lines.loc[smelib_line_mask, 'nlte_flag'] = np.asarray(
                nlte_flags, dtype=int
            )

        # Store the adaptive wavelength grid for the future

            result = sme
        else:
            wave = Iliffe_vector(values=wave)
            smod = Iliffe_vector(values=smod)
            cmod = Iliffe_vector(values=cmod)
            result = wave, smod, cmod

        # Cleanup
        return result

    def dynamically_update_mu(self, sme):
        """Recompute sme.mu from the atmosphere's depth grid for spherical geometry

        Builds a new set of limb angles (mu = cos(theta)) in two groups:

        - Non-grazing rays: rays whose line of sight passes through the bottom
          of the atmosphere (the stellar "core"), spaced by equal projected
          area (sqrt-of-area weighting) between disk center (mu=1) and the
          edge of the core.
        - Grazing rays: rays that never reach the bottom of the atmosphere and
          instead turn around (are tangent) somewhere inside it. One grazing
          ray is placed per selected depth interval, with its mu chosen so
          the ray's tangent point falls midway between that depth point and
          the next deeper one.

        The number of rays in each group is controlled by sme.nmu_dyn
        (see _resolve_nmu_dyn). This mutates sme.mu in place; it does not
        return a value.

        Parameters
        ----------
        sme : SME_Struct
            The SME structure to update. Must have an atmosphere that has
            already been resolved to spherical (SPH) geometry, with height
            and radius set.

        Raises
        ------
        AtmosphereError
            If the atmosphere is not spherical, or is missing height/radius.
        ValueError
            If sme.nmu_dyn does not resolve to two positive integers, asks
            for more than MUSIZE rays in total (see _resolve_nmu_dyn), or
            asks for more grazing rays than the ndep - 2 depth intervals
            usable as tangent points.
        """
        if sme._atmo.geom != "SPH":
            raise AtmosphereError(
                "sme.mu_dynamic=True requires spherical (SPH) atmosphere "
                f"geometry, but the atmosphere resolved to geom={sme._atmo.geom!r}."
            )
        if sme._atmo.height is None or sme._atmo.radius is None:
            raise AtmosphereError(
                "sme.mu_dynamic=True requires the atmosphere's height and "
                "radius arrays, but at least one is missing (geom='SPH' was "
                "set without providing them)."
            )

        non_grazing_number, grazing_number = _resolve_nmu_dyn(sme.nmu_dyn)

        # Grazing tangent points sit in depth intervals 1 to ndep-2 (see below)
        nr_of_depthpoints = sme._atmo.ndep
        max_grazing_number = nr_of_depthpoints - 2
        if grazing_number > max_grazing_number:
            raise ValueError(
                f"sme.nmu_dyn requests {grazing_number} grazing rays, but the "
                f"atmosphere has {nr_of_depthpoints} depth points, which allows at "
                f"most {max_grazing_number} (one per usable depth interval)."
            )

        # Non-grazing rays: equal-area spacing between disk center and the core edge
        bottom_of_atmosphere_cm = sme._atmo.height[-1] + sme._atmo.radius
        top_of_atmosphere_cm = sme._atmo.height[0] + sme._atmo.radius
        bottom_of_atmosphere_fraction = bottom_of_atmosphere_cm/top_of_atmosphere_cm
        # Each ray sits mid-annulus, so even the outermost one stays inside the
        # core: its impact parameter is R_bottom * sqrt(1 - 1/(2n)) < R_bottom.
        edgecase_mu = np.sqrt(1 - bottom_of_atmosphere_fraction**2)

        non_grazing_mus = ( 1 - (1 - edgecase_mu**2) * (2 * np.arange(non_grazing_number) + 1) / (2 * non_grazing_number) ) ** 0.5

        # Grazing rays: one tangent point per selected depth interval [i, i+1].
        # Interval 0 is skipped: a ray turning there crosses only the top
        # layer, and SMElib's TBINTG_sph returns zero intensity for it.
        # The upper bound ndep-2 keeps i+1 in range. linspace spacing is >= 1
        # for grazing_number <= ndep-2, so the indices are distinct.
        depth_indices = np.linspace(
            1, nr_of_depthpoints - 2, grazing_number
        ).astype(int)
        grazing_heights = (np.array(sme._atmo.height)[depth_indices] + np.array(sme._atmo.height)[depth_indices+1]) / 2  + sme._atmo.radius
        grazing_mus = np.sqrt(1-(grazing_heights/top_of_atmosphere_cm)**2)

        mulist = sorted(np.concatenate((non_grazing_mus, grazing_mus)), reverse=True)
        sme.mu = mulist
        logger.debug("Updated mu list to %s", sme.mu)


    # @profile
    @serialized_smelib_session
    @_once_per_scattering_workflow
    def synthesize_segment(
        self,
        sme,
        segment,
        reuse_wavelength_grid=False,
        keep_line_opacity=False,
        dll_id=None,
        get_opacity=False,
        contribution_function=False,
        compute_lineinfo=True,
        opacity_is_prepared=False,
        _scattering_configured=False,
    ):
        """Create the synthetic spectrum of a single segment

        Parameters
        ----------
        sme : SME_Struct
            The SME strcuture containing all relevant parameters
        segment : int
            the segment to synthesize
        setLineList : bool, optional
            wether to pass the linelist to the c library (default: True)
        reuse_wavelength_grid : bool
            Whether to keep the current wavelength grid for the synthesis
            or create a new one, depending on the linelist. Default: False
        keep_line_opacity : bool
            Whether to reuse existing line opacities or not. This should be
            True if the opacities have been calculated in another segment.

        Returns
        -------
        wgrid : array of shape (npoints,)
            Wavelength grid of the synthesized spectrum
        flux : array of shape (npoints,)
            The Flux of the synthesized spectrum
        cont_flux : array of shape (npoints,)
            The continuum Flux of the synthesized spectrum
        """        
        logger.debug("Segment %i out of %i", segment, sme.nseg)
        dll = self.get_dll(dll_id)
        if not _scattering_configured:
            if _needs_safe_departures(sme, dll):
                selected, discarded = _resident_line_masks(sme)
                line_index_map = _build_smelib_line_index_map(discarded[selected])
                _load_nlte_departures(sme, dll, self.lfs_nlte, line_index_map)
            _configure_continuum_scattering(dll, sme)

        # Input Wavelength range and Opacity
        vrad_seg = sme.vrad[segment] if sme.vrad[segment] is not None else 0
        wbeg, wend = self.get_wavelengthrange(sme.wran[segment], vrad_seg, sme.vsini)

        # if passLineList:
            # if linelist_mode == 'all':
            #     line_ion_mask = dll.InputLineList(sme.linelist)
            #     sme.line_ion_mask = line_ion_mask
            # elif linelist_mode == 'auto':
            #     # Check if the current stellar parameters are within the range of that in the linelist
            #     if np.abs(sme.linelist.cdr_paras[0]-sme.teff) >= 500 or (np.abs(sme.linelist.cdr_paras[1]-sme.logg) >= 1) or (np.abs(sme.linelist.cdr_paras[2]-sme.monh) >= 0.5): 
            #         logger.warning(f'The current stellar parameters are out of the range (+-500K, +- 1 or +-0.5) of that used to calculate the central depth and ranges of the linelist. \n Current stellar parameters: Teff: {sme.teff}, logg: {sme.logg}, monh: {sme.monh}. Linelist parameters: Teff: {sme.linelist.cdr_paras[0]}, logg: {sme.linelist.cdr_paras[1]}, monh: {sme.linelist.cdr_paras[2]}.')
                
            #     v_broad = np.sqrt(sme.vmic**2 + sme.vmac**2 + sme.vsini**2)
            #     del_wav = v_broad * sme.linelist['wlcent'] / clight
            #     ipres_segment = sme.ipres if np.size(sme.ipres) == 1 else sme.ipres[segment]
            #     if ipres_segment != 0:
            #         del_wav += sme.linelist['wlcent'] / ipres_segment
            #     indices = (~((sme.linelist['line_range_e'] < wbeg - del_wav - line_margin) | (sme.linelist['line_range_s'] > wend + del_wav + line_margin))) & (sme.linelist['central_depth'] > sme.strong_depth_thres)
            #     # logger.info(f"There are {len(sme.linelist[indices][np.char.find(sme.linelist[indices]['species'], 'Fe') >= 0])} Fe lines in sub linelist.")
            #     _ = dll.InputLineList(sme.linelist[indices])
            #     sme.linelist._lines['use_indices'] = indices
        # if hasattr(updateLineList, "__len__") and len(updateLineList) > 0:
        #     # TODO Currently Updates the whole linelist, could be improved to only change affected lines
        #     dll.UpdateLineList(sme.atomic, sme.species, updateLineList)

        # if passAtmosphere:
        #     dll.InputModel(sme.teff, sme.logg, sme.vmic, sme.atmo)
        #     dll.InputAbund(sme.abund)
        #     dll.Ionization(0)
        #     dll.SetVWscale(sme.gam6)
        #     dll.SetH2broad(sme.h2broad)

        # if passNLTE:
        #     sme.nlte.update_coefficients(sme, dll, self.lfs_nlte, sme.first_segment)

        # Priority for wavelength grid passed to SMElib:
        # 1) user-provided sme.wint for this segment
        # 2) internal cache when reuse_wavelength_grid=True
        # 3) None (let SMElib compute it)
        user_wint_seg = None
        if getattr(sme, "wint", None) is not None:
            try:
                user_wint_seg = sme.wint[segment]
                if user_wint_seg is not None and len(user_wint_seg) == 0:
                    user_wint_seg = None
            except (IndexError, KeyError, TypeError):
                user_wint_seg = None

        if user_wint_seg is not None:
            wint_seg = np.asarray(user_wint_seg, dtype=np.float64)
        elif reuse_wavelength_grid and segment in self.wint:
            wint_seg = self.wint[segment]
        else:
            wint_seg = None

        nwmax = None
        if wint_seg is None:
            nwmax = _adaptive_transfer_capacity(
                sme.linelist, wbeg - 2.0, wend + 2.0
            )

        with _hydrogen_line_settings(sme, dll):
            if not opacity_is_prepared:
                dll.InputWaveRange(wbeg-2, wend+2)
                dll.Opacity()

            # Only calculate line opacities in the first segment
            #   Calculate spectral synthesis for each
            _, wint, sint, cint = dll.Transf(
                sme.mu,
                accrt=sme.accrt,  # threshold line opacity / cont opacity
                accwi=sme.accwi,
                keep_lineop=keep_line_opacity and not sme.first_segment,
                wave=wint_seg,
                **({"nwmax": nwmax} if nwmax is not None else {}),
            )

        # Insert the new 3DNLTE correction
        if self._is_profile_nlte_h_applied(sme):
            interpolator = interp1d(
                sme.tdnlte_H_correction[0],
                sme.tdnlte_H_correction[1],
                kind="linear",
                fill_value=1,
                bounds_error=False,
                assume_sorted=True,
            )
            correction_3dnlte_H_interp = interpolator(wint)

            sint *= correction_3dnlte_H_interp

        # # Assign the nlte flags
        # nlte_flags = dll.GetNLTEflags()
        # sme.nlte.flags = nlte_flags

        # Store the adaptive wavelength grid for the future
        # if it was newly created
        if user_wint_seg is None and wint_seg is None:
            self.wint[segment] = wint

        if not sme.specific_intensities_only:
            # Create new geomspaced wavelength grid, to be used for intermediary steps
            wgrid, vstep = self.new_wavelength_grid(wint)

            logger.debug("Integrate specific intensities")
            # ``integrate_flux`` assumes that adjacent array indices have a
            # constant velocity spacing.  Resample both continuum and line
            # intensities before disk integration; applying it directly to an
            # irregular SMElib grid makes a common wavelength depend on the
            # placement of its neighbouring transfer nodes.
            cint_regular = self._resample_mu_intensities(wint, cint, wgrid)
            cint = self.integrate_flux(sme.mu, cint_regular, vstep, 0, 0)

            # Broaden Spectrum
            y_integrated = self._resample_mu_intensities(wint, sint, wgrid)

            # Turbulence broadening
            # Apply macroturbulent and rotational broadening while integrating intensities
            # over the stellar disk to produce flux spectrum Y.
            sint = self.integrate_flux(sme.mu, y_integrated, vstep, sme.vsini, sme.vmac)
            wint = wgrid

            # instrument broadening
            if "iptype" in sme:
                logger.debug("Apply detector broadening")
                ipres = sme.ipres.item() if np.size(sme.ipres) == 1 else sme.ipres[segment]
                sint = broadening.apply_broadening(ipres, wint, sint, type=sme.iptype, sme=sme)

            # Apply the correction on Ha, Hb and Hgamma line here.
            if self._is_profile_nlte_h_applied(sme):
                correction_resample = safe_interpolation(sme.tdnlte_H_correction[0], sme.tdnlte_H_correction[1], wint, fill_value=1)
                sint *= correction_resample

        # Divide calculated spectrum by continuum
        if sme.normalize_by_continuum:
            sint /= cint

        # Line info is only needed for update_cdr workflow.
        if compute_lineinfo:
            with _hydrogen_line_settings(sme, dll):
                central_depth = dll.CentralDepth(sme.mu, sme.accrt)
                line_range = dll.GetLineRange()
        else:
            central_depth = []
            line_range = []
        if get_opacity:
            opacity = []
            for wave_single in sme.wave[segment]:
                opacity.append(dll.GetLineOpacity(wave_single))
        else:
            opacity = None

        if contribution_function:
            cf = dll.GetContributionfunction(sme.mu, sme.wave[segment])[0]
            # Temporary: set the cf in outermost to be the same as the second one in rhox,
            #            to avoid impractical numbers
            cf[..., 0] = cf[..., 1]
            if not sme.specific_intensities_only:
                cf = np.asarray(
                    [self._integrate_mu_areas(sme.mu, cf_mu) for cf_mu in cf]
                )
            sme.contribution_function[segment] = cf

        sme.first_segment = False
        return wint, sint, cint, central_depth, line_range, opacity
    
    @serialized_smelib_session
    @_once_per_scattering_workflow
    @_with_line_info_in_wavelength_order
    def update_cdr(
        self,
        sme,
        chunk_size=None,
        parallel=None,
        n_jobs=None,
        worker_output=None,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        cdr_grid_overwrite=False,
        mode='linear',
        dims=['teff', 'logg', 'monh'],
        show_progress_bars=None,
        allow_compute=True,
    ):
        '''
        Update or get the central depth and wavelength range of a line list. This version separate the parallel and non-parallel mode completely.
        Author: Mingjie Jian
        '''

        if show_progress_bars is None:
            show_progress_bars = util.show_progress_bars

        if chunk_size is None:
            chunk_size = getattr(
                sme,
                "line_select_chunk_size",
                getattr(sme, "cdr_N_line_chunk", 2000),
            )
        N_line_chunk = int(max(1, chunk_size))
        if parallel is None:
            parallel = bool(
                getattr(sme, "line_select_parallel", getattr(sme, "cdr_parallel", False))
            )
        else:
            parallel = bool(parallel)
        if n_jobs is None:
            n_jobs = getattr(sme, "line_select_n_jobs", getattr(sme, "cdr_n_jobs", None))
        if n_jobs is None:
            if parallel:
                n_jobs = int(
                    min(
                        os.cpu_count() or 1,
                        int(np.ceil(max(1, len(sme.linelist)) / N_line_chunk)),
                    )
                )
            else:
                n_jobs = 1
        n_jobs = int(max(1, n_jobs))
        if n_jobs < 2:
            parallel = False
        policy = str(getattr(sme, "line_select_policy", "auto")).lower()
        if worker_output is None:
            pysme_out = bool(getattr(sme, "cdr_pysme_out", False))
        else:
            pysme_out = bool(worker_output)
        self.update_cdr_switch = True
        try:
            line_precompute_database = _resolve_line_precompute_database(
                sme,
                line_precompute_database=line_precompute_database,
                cdr_database=cdr_database,
            )

            # Decide how many chunks to be divided
            N_chunk = int(np.ceil(len(sme.linelist) / N_line_chunk))

            # Divide the line list to sub line lists
            sub_linelist = [sme.linelist[N_line_chunk*i:N_line_chunk*(i+1)] for i in range(N_chunk)]

            if sum(len(item) for item in sub_linelist) != len(sme.linelist):
                raise ValueError
            
            if line_precompute_database is not None:
                # line_precompute_database is provided, use it to update central depth and range.
                self._interpolate_or_compute_and_update_linelist(
                    sme,
                    line_precompute_database,
                    cdr_create=cdr_create,
                    cdr_grid_overwrite=cdr_grid_overwrite,
                    mode=mode,
                    dims=dims,
                    show_progress_bars=show_progress_bars,
                    method="cdr",
                    metric_name="central_depth",
                    allow_compute=allow_compute,
                )
                return sme

            if not allow_compute:
                raise FileNotFoundError(
                    "CDR precompute cache requested but no line_precompute_database was provided."
                )

            logger.info('[cdr] Using calculation to update central depth and line range.')
            sub_sme_init = SME_Structure()
            exclude_keys = ['_wave', '_synth', '_spec', '_uncs', '_mask', '_SME_Structure__wran', '_normalize_by_continuum', '_specific_intensities_only', '_telluric', '__cont', '_linelist', '_fitparameters', '_fitresults']
            for key, value in sme.__dict__.items():
                if key not in exclude_keys and 'cscale' not in key and 'vrad' not in key:
                    setattr(sub_sme_init, key, deepcopy(value))
            sub_sme_init.wave = np.arange(5000, 5010, 1)
            # Force internal line selection for nested calls to avoid
            # update_cdr -> synthesize_spectrum -> update_cdr recursion.
            sub_sme_init.line_select_method = "internal"
            sub_sme_init.line_select_policy = "auto"
            sub_sme_init.line_select_recompute = "if_stale"

            def _run_serial_cdr(sub_sme_template):
                stack_linelist_local = None
                for i in tqdm(range(N_chunk), disable=not show_progress_bars):
                    sub_sme_template.linelist = sub_linelist[i]
                    sub_sme_template = self.synthesize_spectrum(sub_sme_template)
                    if i == 0:
                        stack_linelist_local = deepcopy(sub_sme_template.linelist)
                    else:
                        stack_linelist_local._lines = pd.concat(
                            [stack_linelist_local._lines, sub_sme_template.linelist._lines]
                        )
                return stack_linelist_local

            if not parallel:
                stack_linelist = _run_serial_cdr(sub_sme_init)
            else:
                sub_sme = []
                sub_sme_init.linelist = sme.linelist[:1]
                sub_sme_init = self.synthesize_spectrum(sub_sme_init)
                for i in range(N_chunk):
                    sub_sme.append(deepcopy(sub_sme_init))
                    sub_sme[i].linelist = sub_linelist[i]

                try:
                    compute = partial(_compute_cdr_with_scattering_warning, synth=self)
                    error_options = (
                        {"exception_behaviour": "immediate"}
                        if sme.continuum_scattering_mode == 2
                        and sme.nlte.safe_interpolation
                        else {}
                    )
                    if pysme_out:
                        sub_sme = pqdm(
                            sub_sme, compute, n_jobs=n_jobs,
                            disable=not show_progress_bars, **error_options,
                        )
                    else:
                        with open(os.devnull, "w") as devnull:
                            with redirect_stdout(devnull):
                                sub_sme = pqdm(
                                    sub_sme,
                                    compute,
                                    n_jobs=n_jobs,
                                    disable=not show_progress_bars,
                                    **error_options,
                                )
                except Exception as exc:
                    if not _is_parallel_environment_error(exc):
                        raise
                    if policy == "strict":
                        raise RuntimeError(
                            "Parallel CDR line selection failed in this environment. "
                            "Set line_select_parallel=False or use line_select_policy='auto' "
                            "to allow serial fallback."
                        ) from exc
                    warnings.warn(
                        "Parallel CDR line selection is unavailable in this environment; "
                        "falling back to serial execution.",
                        RuntimeWarning,
                        stacklevel=2,
                    )
                    logger.warning(
                        "[cdr] Parallel line selection failed with %s; falling back to serial.",
                        exc,
                        exc_info=True,
                    )
                    stack_linelist = _run_serial_cdr(sub_sme_init)
                else:
                    for i, (result, messages) in enumerate(sub_sme):
                        sub_linelist[i] = result.linelist
                        for message in messages:
                            _scattering_warning_handler.get()(message)
                    stack_linelist = deepcopy(sub_linelist[0])
                    stack_linelist._lines = pd.concat([ele._lines for ele in sub_linelist])
                    # logger.info(f'{sub_linelist}')

            # Remove
            if len(stack_linelist) != len(sme.linelist):
                raise ValueError
            for column in ['central_depth', 'line_range_s', 'line_range_e']:
                if column in sme.linelist.columns:
                    sme.linelist._lines = sme.linelist._lines.drop(column, axis=1)
            for column in ['central_depth', 'line_range_s', 'line_range_e']:
                sme.linelist._lines[column] = stack_linelist._lines[column]
            # pickle.dump([sme.linelist._lines, stack_linelist._lines], open('linelist.pkl', 'wb'))

            # Manually change the depth of all H 1 lines to 1, to include them back.
            sme.linelist._lines.loc[sme.linelist['species'] == 'H 1', 'central_depth'] = 1 

            # Manually change the 2000 line_range to 0.03.
            indices = np.isclose(sme.linelist['line_range_e'] - sme.linelist['line_range_s'], 2000, rtol=1e-4, atol=5, equal_nan=False)
            sme.linelist._lines.loc[indices, 'line_range_s'] = sme.linelist._lines.loc[indices, 'wlcent']-0.3
            sme.linelist._lines.loc[indices, 'line_range_e'] = sme.linelist._lines.loc[indices, 'wlcent']+0.3

            # Write the stellar parameters used here to the line list
            sme.linelist.cdr_paras = np.array([sme.teff, sme.logg, sme.monh, sme.vmic])
            sme.linelist.cdr_paras_h_line_state = _hydrogen_line_state(sme)

            return sme
        finally:
            self.update_cdr_switch = False

    def _interpolate_or_compute_and_update_linelist(
        self,
        sme,
        line_precompute_database,
        cdepth_decimals=4,
        cdepth_thres=0,
        range_decimals=2,
        cdr_create=False,
        cdr_grid_overwrite=False,
        mode='linear',
        dims=['teff', 'logg', 'monh'],
        show_progress_bars=None,
        method="cdr",
        metric_name="central_depth",
        threshold=None,
        use_bins=False,
        bin_width=0.2,
        allow_compute=True,
    ):
        if show_progress_bars is None:
            show_progress_bars = util.show_progress_bars

        if method not in ("cdr", "almax"):
            raise ValueError("method must be 'cdr' or 'almax'")

        teff, logg, monh, vmic = sme.teff, sme.logg, sme.monh, sme.vmic
        param = np.array([teff, logg, monh, vmic])
        n_lines_total = len(sme.linelist)
        h_line_state = _hydrogen_line_state(sme)
        linelist_hash = _compute_linelist_hash(sme.linelist, h_line_state)

        param_grid, fname_map = _load_precompute_grid_points(
            line_precompute_database,
            method=method,
            linelist_hash=linelist_hash,
        )

        if len(dims) == 3 and len(param_grid) > 0:
            # Remove vmic in the grid
            param_grid = param_grid[:, :-1]
            fname_map = {
                k[:-1]: v for k, v in fname_map.items()
            }
            param = param[:-1]

        if len(param_grid) > 0:
            thres_default = {"teff": 250.0, "logg": 0.5, "monh": 0.5, "vmic": 1.0}
            if method == "cdr":
                thres = dict(thres_default)
                thres.update(getattr(sme.linelist, "cdr_paras_thres", {}))
            else:
                thres = dict(thres_default)
                thres.update(getattr(sme, "line_select_stale_thres", {}))
            
            lower = np.array([teff - thres['teff'], logg - thres['logg'], monh - thres['monh'], vmic - thres['vmic']])
            upper = np.array([teff + thres['teff'], logg + thres['logg'], monh + thres['monh'], vmic + thres['vmic']])

            if len(dims) == 3:
                lower = lower[:-1]
                upper = upper[:-1]

            in_box_mask = np.all((param_grid >= lower) & (param_grid <= upper), axis=1)
            filtered_grid = param_grid[in_box_mask]

            if mode == 'linear' and len(filtered_grid) >= len(dims)+1 and not cdr_create:
                delaunay = Delaunay(filtered_grid)
                simplex_index = delaunay.find_simplex(param)
                if simplex_index >= 0:
                    logger.info(f'[{method}] Using linear interpolation from precompute database.')
                    vertex_indices = delaunay.simplices[simplex_index]
                    vertices = filtered_grid[vertex_indices]

                    interpolated_arrays = {
                        metric_name: np.zeros(n_lines_total, dtype=np.float32),
                        'line_range_s':  sme.linelist['wlcent'] - 0.3,
                        'line_range_e':  sme.linelist['wlcent'] + 0.3,
                    }
                    vertex_arrays = {k: [] for k in interpolated_arrays}
                    for pt in vertices:
                        fname = fname_map[tuple(pt)]
                        logger.info(f'[{method}] Using {fname}')
                        full_path = os.path.join(line_precompute_database, fname)
                        data = _load_lineinfo_cache_file(
                            full_path,
                            method=method,
                            linelist_hash=linelist_hash,
                            n_lines_total=n_lines_total,
                            h_line_state=h_line_state,
                        )
                        iloc = data[:, 0].astype(int)

                        arr_metric = np.zeros(n_lines_total, dtype=np.float32)
                        arr_lrs    = sme.linelist['wlcent'] - 0.3
                        arr_lre    = sme.linelist['wlcent'] + 0.3
                        arr_metric[iloc] = data[:, 1]
                        arr_lrs[iloc]    = data[:, 2]
                        arr_lre[iloc]    = data[:, 3]

                        if method == "cdr":
                            vertex_arrays[metric_name].append(np.log10(np.clip(arr_metric, 1e-30, None)))
                        else:
                            vertex_arrays[metric_name].append(arr_metric)
                        vertex_arrays['line_range_s'].append(arr_lrs)
                        vertex_arrays['line_range_e'].append(arr_lre)

                    # Do a rough normalization
                    vertices[:, 0] /= 1000
                    param[0] /= 1000
                    for key in interpolated_arrays:
                        stacked = np.stack(vertex_arrays[key], axis=0)
                        interp  = LinearNDInterpolator(vertices, stacked)
                        interpolated_arrays[key] = interp(param)[0]

                    if method == "cdr":
                        sme.linelist._lines[metric_name] = 10 ** interpolated_arrays[metric_name]
                    else:
                        sme.linelist._lines[metric_name] = interpolated_arrays[metric_name]
                    sme.linelist._lines['line_range_s']  = interpolated_arrays['line_range_s']
                    sme.linelist._lines['line_range_e']  = interpolated_arrays['line_range_e']
                    if method == "cdr" and len(dims) == 4:
                        sme.linelist.cdr_paras = np.array([teff, logg, monh, vmic])
                    elif method == "cdr" and len(dims) == 3:
                        sme.linelist.cdr_paras = np.array([teff, logg, monh])
                    elif method == "almax":
                        self._finalize_almax_fields(
                            sme,
                            threshold=threshold,
                            use_bins=use_bins,
                            bin_width=bin_width,
                            line_ion_mask=None,
                        )
                    if method == "cdr":
                        sme.linelist.cdr_paras_h_line_state = h_line_state
                    return

            elif mode == 'nearest' and len(filtered_grid) > 0 and not cdr_create:
                # box 内找到最近的 grid 点
                dists = cdist(filtered_grid, param[None, :])
                i_nearest = np.argmin(dists)
                nearest_pt = filtered_grid[i_nearest]
                logger.info(f'[{method}] Using nearest grid point {nearest_pt} in box for direct assignment.')

                full_path = os.path.join(line_precompute_database, fname_map[tuple(nearest_pt)])
                data = _load_lineinfo_cache_file(
                    full_path,
                    method=method,
                    linelist_hash=linelist_hash,
                    n_lines_total=n_lines_total,
                    h_line_state=h_line_state,
                )
                iloc = data[:, 0].astype(int)

                arr_metric = np.zeros(n_lines_total, dtype=np.float32)
                arr_lrs    = np.full(n_lines_total, np.nan, dtype=np.float32)
                arr_lre    = np.full(n_lines_total, np.nan, dtype=np.float32)

                arr_metric[iloc] = data[:, 1]
                arr_lrs[iloc]    = data[:, 2]
                arr_lre[iloc]    = data[:, 3]

                sme.linelist._lines[metric_name] = arr_metric
                sme.linelist._lines['line_range_s']  = arr_lrs
                sme.linelist._lines['line_range_e']  = arr_lre
                if method == "cdr":
                    sme.linelist.cdr_paras = nearest_pt
                    sme.linelist.cdr_paras_h_line_state = h_line_state
                else:
                    self._finalize_almax_fields(
                        sme,
                        threshold=threshold,
                        use_bins=use_bins,
                        bin_width=bin_width,
                        line_ion_mask=None,
                    )
                    
                return

        # ---------- fallback: compute and save ----------
        if not allow_compute:
            raise FileNotFoundError(
                f"No matching {method} cache entry found for current linelist hash={linelist_hash}."
            )

        os.makedirs(line_precompute_database, exist_ok=True)
        fname = (
            f"{method}_{linelist_hash}_"
            f"teff{teff:.0f}_logg{logg:.1f}_monh{monh:.1f}_vmic{vmic:.1f}.npz"
        )
        full_path = os.path.join(line_precompute_database, fname)
        if os.path.exists(full_path) and not cdr_grid_overwrite:
            logger.info(f"{fname} exists and cdr_grid_overwrite is false, skipping generating cdr grid.")
        else:
            logger.info(f"[{method}] Fallback: recomputing line properties.")
            if method == "cdr":
                self.update_cdr(
                    sme,
                    line_precompute_database=False,
                    cdr_database=None,
                    show_progress_bars=show_progress_bars,
                    allow_compute=True,
                )
                metric = np.asarray(sme.linelist[metric_name], dtype=float)
                mask = metric > cdepth_thres
            else:
                self.update_almax(
                    sme,
                    threshold=threshold,
                    use_bins=use_bins,
                    bin_width=bin_width,
                    line_precompute_database=False,
                    cdr_database=None,
                    show_progress_bars=show_progress_bars,
                    allow_compute=True,
                )
                metric = np.asarray(sme.linelist[metric_name], dtype=float)
                mask = metric > 0

            filtered_df = sme.linelist[[metric_name, 'line_range_s', 'line_range_e']][mask]
            filtered_iloc = np.where(mask)[0]

            metric_vals = np.round(filtered_df[:, 0], cdepth_decimals if method == "cdr" else 6)
            range_s = np.round(filtered_df[:, 1], range_decimals)
            range_e = np.round(filtered_df[:, 2], range_decimals)

            line_info = np.column_stack([filtered_iloc, metric_vals, range_s, range_e])
            logger.info(f'Saving {fname} to database.')
            np.savez_compressed(
                full_path,
                line_info=line_info,
                method=np.array(method),
                linelist_hash=np.array(linelist_hash),
                h_line_state=np.array(h_line_state),
                n_lines_total=np.array(n_lines_total),
                schema_version=np.array(2, dtype=np.int32),
            )

    def keep_mask_by_cumulative_depth(self, depths: np.ndarray, threshold=0.01):
        """
        Vectorised version for a single wavelength bin.
        """
        order = depths.argsort()                    # weakest → strongest
        sorted_depths = depths[order]
        cumsum = sorted_depths.cumsum()
        cut = np.searchsorted(cumsum, threshold, side="right")
        drop_sorted = np.zeros_like(sorted_depths, dtype=bool)
        drop_sorted[:cut] = True                    # drop the weakest until threshold reached
        drop_mask = np.zeros_like(depths, dtype=bool)
        drop_mask[order] = drop_sorted              # map back to input order
        return ~drop_mask                           # True = keep

    @staticmethod
    def flag_strong_lines_by_bins(
        wl, depth, bin_width=0.2, threshold=0.001, valid_mask=None
    ):
        """Compatibility wrapper for SMElib's cumulative bin selector."""
        return SME_DLL.SelectStrongLinesByBins(
            wl,
            depth,
            bin_width=bin_width,
            threshold=threshold,
            valid_mask=valid_mask,
        )

    def flag_strong_lines_by_bins_old(self, df, bin_width=0.2, threshold=0.01, wl_col="wlcent", depth_col="central_depth", out_col="keep_mask", show_progress_bars=None):
        """
        Add a boolean 'keep_mask' column to the VALD line list indicating strong / weak lines.

        Parameters
        ----------
        df : pd.DataFrame
            VALD line list containing wavelength and depth columns.
        bin_width : float, default 0.2
            Width of each wavelength bin (same unit as wl_col, typically Å).
        threshold : float, default 0.01
            Maximum cumulative depth to discard within each bin.
        wl_col : str, default "wlcent"
            Column name for line‐center wavelength.
        depth_col : str, default "central_depth"
            Column name for line‐center depth.
        out_col : str, default "keep_mask"
            Name of the boolean column to write into `df`.

        Returns
        -------
        pandas.Series (dtype=bool)
            Boolean mask aligned to `df.index`; True → strong line.
        """
        if show_progress_bars is None:
            show_progress_bars = util.show_progress_bars

        # ----- 0.  Prepare numpy views -----
        wl = df[wl_col].to_numpy()
        depth = df[depth_col].to_numpy()
        n_lines = len(df)

        # ----- 1.  Build wavelength bin edges -----
        wl_min, wl_max = wl.min(), wl.max()
        edges = np.arange(wl_min, wl_max + bin_width, bin_width)  # rightmost edge inclusive
        n_bins = len(edges) - 1

        # Bin index for each line: 0 ... n_bins-1
        bin_idx = np.searchsorted(edges, wl, side="right") - 1

        # ----- 2.  Allocate output mask -----
        keep_mask = np.zeros(n_lines, dtype=bool)

        # ----- 3.  Loop over bins, apply cumulative-depth filter -----
        for b in tqdm(range(n_bins), disable=not show_progress_bars):
            idx = np.where(bin_idx == b)[0]         # indices of lines in this bin
            if idx.size == 0:                       # empty bin -> skip
                continue
            keep_mask[idx] = self.keep_mask_by_cumulative_depth(
                depth[idx],
                threshold=threshold
            )

        # ----- 4.  Save into DataFrame & return -----
        df[out_col] = keep_mask
        return df[out_col]
    def flag_strong_lines_by_database(
        self, sme, cdr_negligibe_database, dims=['teff', 'logg', 'monh'], mode='or'
    ):
        """
        Flag strong lines for the current star using the compressed CDR strong-line database,
        and write both the 'strong' flag and the corresponding line_range_s / line_range_e
        into the SME linelist.

        The compressed CDR database is assumed to contain one npz file per grid point in
        `cdr_negligibe_database`. Each file should include:
            - mask_bits     : 1D uint8 array, bit-packed boolean mask for strong lines
            - unique_widths : 1D float32 array, distinct line_width values in this grid
            - codes         : 1D uint8/uint16/uint32 array indexing unique_widths,
                              ordered consistently with the strong-line indices.

        Interpolation modes
        -------------------
        mode : {'or', 'nearest'}
            'or':
                Within the parameter box around the current star, construct a Delaunay
                triangulation in the selected parameter dimensions (dims). If the
                current parameter lies inside a simplex, take all vertices of that simplex:
                  - Combine their strong masks using a logical OR across vertices.
                  - For line_range_s/e, take the union of ranges: s = nanmin(s_i),
                    e = nanmax(e_i) across vertices (ignoring NaNs).
            'nearest':
                Within the parameter box, find the single nearest grid point and directly
                use its strong mask and line_range_s/e.

        Parameters
        ----------
        sme : SME_Structure
            The current SME object (stellar parameters and linelist are taken from here).
        cdr_negligibe_database : str
            Directory containing the compressed CDR grid files.
        dims : list of str, default ['teff', 'logg', 'monh']
            Parameter dimensions used for interpolation. If length is 3, vmic is ignored.
        mode : {'or', 'nearest'}, default 'or'
            Interpolation / combination strategy as described above.
        """
        teff, logg, monh, vmic = sme.teff, sme.logg, sme.monh, sme.vmic
        param = np.array([teff, logg, monh, vmic], dtype=float)

        # Load all grid points and map (teff, logg, monh, vmic) -> filename
        param_grid, fname_map = _load_all_grid_points(cdr_negligibe_database)

        # In 3D mode, drop vmic dimension from grid and from the parameter vector
        if len(dims) == 3 and len(param_grid) > 0:
            param_grid = param_grid[:, :-1]
            fname_map = {k[:-1]: v for k, v in fname_map.items()}
            param = param[:-1]

        if len(param_grid) == 0:
            logger.warning("[cdr] Compressed strong-line database is empty; "
                           "flag_strong_lines_by_database will be skipped.")
            return

        # ----- Select grid points within the parameter box around the current star -----
        thres = sme.linelist.cdr_paras_thres
        lower = np.array(
            [teff - thres['teff'], logg - thres['logg'], monh - thres['monh'], vmic - thres['vmic']],
            dtype=float
        )
        upper = np.array(
            [teff + thres['teff'], logg + thres['logg'], monh + thres['monh'], vmic + thres['vmic']],
            dtype=float
        )

        if len(dims) == 3:
            lower = lower[:-1]
            upper = upper[:-1]

        in_box_mask = np.all((param_grid >= lower) & (param_grid <= upper), axis=1)
        filtered_grid = param_grid[in_box_mask]

        if filtered_grid.size == 0:
            logger.warning("[cdr] No grid points found within the parameter box; "
                           "cannot flag strong lines from database.")
            return

        n_lines_total = len(sme.linelist)
        wlcent = sme.linelist['wlcent']

        # ----- mode = 'or': use simplex vertices and OR-combine masks -----
        if mode == 'or' and filtered_grid.shape[0] >= len(dims) + 1:
            from scipy.spatial import Delaunay

            delaunay = Delaunay(filtered_grid)
            simplex_index = delaunay.find_simplex(param)

            if simplex_index >= 0:
                logger.info("[cdr] Combining strong-line masks and line ranges from "
                            "compressed database (simplex OR).")
                vertex_indices = delaunay.simplices[simplex_index]
                vertices = filtered_grid[vertex_indices]

                masks = []
                lrs_list = []
                lre_list = []

                for pt in vertices:
                    fname = fname_map[tuple(pt)]
                    full_path = os.path.join(cdr_negligibe_database, fname)
                    logger.info(f"[cdr] Using compressed strong-line file {fname} for OR-combination.")
                    mask_v, lrs_v, lre_v = _load_mask_and_ranges_from_compressed(
                        full_path, wlcent, n_lines_total
                    )
                    masks.append(mask_v)
                    lrs_list.append(lrs_v)
                    lre_list.append(lre_v)

                masks_arr = np.vstack(masks)               # (n_vertex, N_lines)
                strong_final = np.any(masks_arr, axis=0)   # logical OR across vertices

                # For line_range_s/e, take the union across vertices:
                # s = min over vertices (ignoring NaN), e = max over vertices.
                lrs_arr = np.vstack(lrs_list)
                lre_arr = np.vstack(lre_list)

                line_range_s_final = np.nanmin(lrs_arr, axis=0)
                line_range_e_final = np.nanmax(lre_arr, axis=0)

                sme.linelist._lines['strong']       = strong_final
                sme.linelist._lines['line_range_s'] = line_range_s_final
                sme.linelist._lines['line_range_e'] = line_range_e_final
                return

            # If the parameter is not inside any simplex, fall back to nearest strategy
            logger.warning("[cdr] Target parameter is not inside any simplex; "
                           "falling back to 'nearest' strategy.")
            mode = 'nearest'

        # ----- mode = 'nearest': use the nearest grid point within the box -----
        if mode == 'nearest':
            dists = cdist(filtered_grid, param[None, :])
            i_nearest = np.argmin(dists)
            nearest_pt = filtered_grid[i_nearest]
            logger.info(f"[cdr] Using nearest grid point {nearest_pt} in box for "
                        "strong-line mask and line ranges.")

            fname = fname_map[tuple(nearest_pt)]
            full_path = os.path.join(cdr_negligibe_database, fname)
            strong_final, line_range_s_final, line_range_e_final = _load_mask_and_ranges_from_compressed(
                full_path, wlcent, n_lines_total
            )

            sme.linelist._lines['strong']       = strong_final
            sme.linelist._lines['line_range_s'] = line_range_s_final
            sme.linelist._lines['line_range_e'] = line_range_e_final
            return

        logger.warning("[cdr] flag_strong_lines_by_database: no valid interpolation/nearest "
                       "strategy found; 'strong' and line_range_s/e were not set.")
        return

    def get_H_3dnlte_correction_rbf(self, sme):
        """
        Compute the 3D NLTE correction factor for hydrogen lines, using RBF interpolator and in intensities.

        """

        logger.info(f"Getting H 3dnlte correction using RBF")

        sme_H_only = SME_Structure()
        sme_H_only.teff, sme_H_only.logg, sme_H_only.monh, sme_H_only.vmic, sme_H_only.vmac, sme_H_only.vsini = sme.teff, sme.logg, sme.monh, sme.vmic, sme.vmac, sme.vsini
        sme_H_only.abund = deepcopy(sme.abund)
        sme_H_only.atmo = deepcopy(sme.atmo)
        sme_H_only.gam6 = sme.gam6
        sme_H_only.h2broad = sme.h2broad
        sme_H_only.mu = np.asarray(sme.mu, dtype=float)
        sme_H_only.iptype = sme.iptype
        sme_H_only.ipres = sme.ipres
        sme_H_only.specific_intensities_only = False
        sme_H_only.normalize_by_continuum = True
        for i in range(len(sme.nlte.elements)):
            sme_H_only.nlte.set_nlte(sme.nlte.elements[i], sme.nlte.grids[sme.nlte.elements[i]])
        sme_H_only.linelist = sme.linelist[(sme.linelist['species'] == 'H 1')]
        if len(sme_H_only.linelist) == 0:
            logger.info("No H I lines in the linelist, not performing 3D NLTE H correction.")
            sme.tdnlte_H = False
            return None
        sme_H_only.wave = np.arange(4000, 6700, 0.02)
        sme_H_only.tdnlte_H = False
        sme_H_only.profile_nlte.enabled = False
        sme_H_only_res = self.synthesize_spectrum(sme_H_only)

        mu_3d = np.asarray(util.mu_H_3DNLTE, dtype=float)
        wt_3d = np.asarray(util.wmu_H_3DNLTE, dtype=float)
        wt_3d = wt_3d[np.argsort(np.sqrt(1 - mu_3d ** 2))]

        int_3dnlte_H = []
        cont_3dnlte_H = []
        for mu in mu_3d:
            int_3dnlte_H_mu, cont_3dnlte_H_mu, in_boundary = interpolate_3DNLTEH_intensity_continuum_RBF(
                sme_H_only.teff,
                sme_H_only.logg,
                sme_H_only.monh,
                mu,
                boundary_vertices,
            )
            int_3dnlte_H.append(int_3dnlte_H_mu)
            cont_3dnlte_H.append(cont_3dnlte_H_mu)
        
        if not in_boundary:
            logger.info(f"Outside the H 3dnlte grid, not performing correction.")
            return None
        
        int_3dnlte_H = np.array(int_3dnlte_H)
        cont_3dnlte_H = np.array(cont_3dnlte_H)

        wave_3dnlte = util.lambda_H_3DNLTE
        segment_masks = [
            wave_3dnlte < 4500,
            (wave_3dnlte > 4500) & (wave_3dnlte < 5500),
            wave_3dnlte > 5500,
        ]
        flux_wave = []
        flux_norm = []
        for mask in segment_masks:
            wint_single = wave_3dnlte[mask]
            sint_single = int_3dnlte_H[:, mask]
            cint_single = cont_3dnlte_H[:, mask]
            wgrid, vstep = self.new_wavelength_grid(wint_single)

            cint_regular = self._resample_mu_intensities(
                wint_single, cint_single, wgrid
            )
            cint_flux = self.integrate_flux(
                mu_3d, cint_regular, vstep, 0, 0, wt=wt_3d
            )

            y_integrated = self._resample_mu_intensities(
                wint_single, sint_single, wgrid
            )
            sint_flux = self.integrate_flux(
                mu_3d, y_integrated, vstep, sme.vsini, sme.vmac, wt=wt_3d
            )

            if sme.iptype is not None:
                ipres = sme.ipres.item() if np.size(sme.ipres) == 1 else sme.ipres[0]
                sint_flux = broadening.apply_broadening(
                    ipres, wgrid, sint_flux, type=sme.iptype, sme=sme
                )

            flux_wave.append(wgrid)
            flux_norm.append(sint_flux / np.clip(cint_flux, 1e-12, None))

        flux_wave = np.concatenate(flux_wave)
        flux_norm = np.concatenate(flux_norm)

        correction = safe_interpolation(
            flux_wave,
            flux_norm,
            sme_H_only_res.wave[0],
            fill_value=1,
        ) / np.clip(sme_H_only_res.synth[0], 1e-12, None)

        return sme_H_only_res.wave[0], correction

    @staticmethod
    def _provider_windows_in_wran(sme, provider_cfg):
        wran = np.asarray(sme.wran, dtype=float).reshape(-1, 2)
        applied = []
        for win_lo, win_hi in provider_cfg.supported_windows_air:
            overlaps = (wran[:, 1] >= win_lo) & (wran[:, 0] <= win_hi)
            if np.any(overlaps):
                applied.append([float(win_lo), float(win_hi)])
        return applied

    @staticmethod
    def _linelist_has_species(sme, species):
        try:
            linelist_species = np.asarray(sme.linelist["species"], dtype="U")
        except Exception:
            return False
        return bool(np.any(linelist_species == species))

    @staticmethod
    def _profile_nlte_summary_base(sme, requested, element, provider, provider_cfg):
        return {
            "requested": bool(requested),
            "applied": False,
            "element": element,
            "provider": provider,
            "species": provider_cfg.species if provider_cfg is not None else None,
            "profile_kind": provider_cfg.profile_kind if provider_cfg is not None else None,
            "data_key": provider_cfg.data_key if provider_cfg is not None else None,
            "data_source": provider_cfg.data_source if provider_cfg is not None else None,
            "parameter_axes": deepcopy(provider_cfg.parameter_axes) if provider_cfg is not None else [],
            "reference_label": provider_cfg.reference_label if provider_cfg is not None else None,
            "citation_info": provider_cfg.citation_info if provider_cfg is not None else None,
            "supported_windows_air": deepcopy(provider_cfg.supported_windows_air) if provider_cfg is not None else [],
            "applied_windows_air": [],
            "fallback": False,
            "fallback_reason": None,
        }

    def _normalize_profile_nlte_request(self, sme):
        requested = bool(getattr(sme, "tdnlte_H", False) or getattr(sme.profile_nlte, "enabled", False))
        if not requested:
            sme.profile_nlte.summary = {
                "requested": False,
                "applied": False,
                "element": None,
                "provider": None,
                "supported_windows_air": [],
                "applied_windows_air": [],
                "fallback": False,
                "fallback_reason": None,
            }
            return None, None

        element = sme.profile_nlte.element
        if element is None and getattr(sme, "tdnlte_H", False):
            element = "H"
        if isinstance(element, (list, tuple, set, np.ndarray)):
            raise ValueError("Profile-NLTE currently supports only one element provider at a time")
        if element is None:
            raise ValueError("profile_nlte.enabled=True requires profile_nlte.element to be set")

        element = str(element).strip()
        provider = sme.profile_nlte.provider or _PROFILE_NLTE_PROVIDER_DEFAULTS.get(element)
        if provider is None:
            raise ValueError(f"No default profile-NLTE provider is configured for element '{element}'")
        if provider not in _PROFILE_NLTE_PROVIDER_CONFIG:
            raise ValueError(f"Unknown profile-NLTE provider '{provider}'")

        provider_cfg = _PROFILE_NLTE_PROVIDER_CONFIG[provider]
        if provider_cfg.element != element:
            raise ValueError(
                f"Profile-NLTE provider '{provider}' is configured for element '{provider_cfg.element}', not '{element}'"
            )

        sme.profile_nlte.enabled = True
        sme.profile_nlte.element = element
        sme.profile_nlte.provider = provider
        return provider, provider_cfg

    def _prepare_profile_nlte(self, sme):
        legacy_requested = bool(getattr(sme, "tdnlte_H", False))
        sme.tdnlte_H_correction = None
        sme.tdnlte_H = False
        if legacy_requested:
            sme.tdnlte_H = True
        provider, provider_cfg = self._normalize_profile_nlte_request(sme)
        sme.tdnlte_H = False
        if provider is None:
            return

        summary = self._profile_nlte_summary_base(
            sme,
            requested=True,
            element=sme.profile_nlte.element,
            provider=provider,
            provider_cfg=provider_cfg,
        )
        sme.profile_nlte.summary = summary

        applied_windows = self._provider_windows_in_wran(sme, provider_cfg)
        if not applied_windows:
            summary["fallback"] = True
            summary["fallback_reason"] = "no_wavelength_overlap"
            logger.warning(
                "Profile-NLTE provider '%s' for element '%s' was requested but not applied: "
                "the current synthesis wavelength range does not overlap any supported provider window.",
                provider,
                sme.profile_nlte.element,
            )
            return
        summary["applied_windows_air"] = applied_windows

        if provider == "pysme_h_3dnlte_rbf" and getattr(sme, "specific_intensities_only", False):
            summary["fallback"] = True
            summary["fallback_reason"] = "specific_intensities_only"
            logger.warning(
                "Profile-NLTE provider '%s' for element '%s' was requested but not applied: "
                "the current hydrogen profile correction is defined at flux level and is disabled "
                "when specific_intensities_only=True.",
                provider,
                sme.profile_nlte.element,
            )
            return

        if not self._linelist_has_species(sme, provider_cfg.species):
            summary["fallback"] = True
            summary["fallback_reason"] = "no_matching_species_in_linelist"
            logger.warning(
                "Profile-NLTE provider '%s' for element '%s' was requested but not applied: "
                "the current linelist does not contain species '%s'.",
                provider,
                sme.profile_nlte.element,
                provider_cfg.species,
            )
            return

        if provider == "pysme_h_3dnlte_rbf":
            correction = self.get_H_3dnlte_correction_rbf(sme)
            if correction is None:
                summary["fallback"] = True
                summary["fallback_reason"] = "outside_profile_grid"
                logger.warning(
                    "Profile-NLTE provider '%s' for element '%s' was requested but not applied: "
                    "the stellar parameters are outside the supported provider grid.",
                    provider,
                    sme.profile_nlte.element,
                )
                return
            sme.tdnlte_H_correction = correction
            summary["applied"] = True
            sme.tdnlte_H = True
            return

        raise ValueError(f"Unhandled profile-NLTE provider '{provider}'")

    @staticmethod
    def _is_profile_nlte_h_applied(sme):
        summary = getattr(sme.profile_nlte, "summary", {})
        return bool(
            summary
            and summary.get("applied")
            and summary.get("provider") == "pysme_h_3dnlte_rbf"
            and getattr(sme, "tdnlte_H_correction", None) is not None
        )

    # def get_H_3dnlte_correction(self, sme):
    #     """
    #     Compute the 3D NLTE correction factor for hydrogen lines.

    #     This function:
    #     - Extracts only H I lines from the linelist in `sme`
    #     - Synthesizes an H-only spectrum using LTE
    #     - Interpolates the precomputed 3D NLTE correction profiles to match 
    #     the current SME model parameters and mu-angle grid
    #     - Computes a correction factor as the ratio of 3D NLTE to LTE intensities
    #     - Applies this correction to the full synthetic spectrum (`sme_res`)
    #     - Returns the corrected spectrum and the full correction matrix

    #     Parameters
    #     ----------
    #     sme : SME_Structure
    #         The SME input object containing model parameters (Teff, logg, FeH, mu, linelist, etc.)

    #     Returns
    #     -------

    #     correction_all : list
    #         A list containing:
    #         [0] - Wavelength array used for correction
    #         [1] - 2D correction factor array: shape (n_mu, n_wavelength)
    #         [2] - 2D I/Ic intensity profile (3D NLTE): shape (n_mu, n_wavelength)

    #     Notes
    #     -----
    #     - Uses global `H_lineprof` as the precomputed hydrogen profile database.
    #     - `safe_interpolation` must support extrapolation with `fill_value=1.0` to avoid numerical issues.
    #     - The correction is only applied within the defined `boundary_vertices`; outside that region, correction = 1.

    #     """
    #     # Generate the synthetic spectra using only the H lines
    #     logger.info(f"Getting H 3dnlte correction")
    #     sme_H_only = SME_Structure()
    #     sme_H_only.teff, sme_H_only.logg, sme_H_only.monh, sme_H_only.vmic, sme_H_only.vmac, sme_H_only.vsini = sme.teff, sme.logg, sme.monh, sme.vmic, sme.vmac, sme.vsini
    #     sme_H_only.iptype = sme.iptype
    #     sme_H_only.ipres = sme.ipres
    #     # sme_H_only.specific_intensities_only = True
    #     # sme_H_only.normalize_by_continuum = False
    #     for i in range(len(sme.nlte.elements)):
    #         sme_H_only.nlte.set_nlte(sme.nlte.elements[i], sme.nlte.grids[sme.nlte.elements[i]])
    #     # sme_H_only = deepcopy(sme)
    #     sme_H_only.linelist = sme.linelist[(sme.linelist['species'] == 'H 1') | ((sme.linelist['wlcent'] > 6562.8-0.5) & (sme.linelist['wlcent'] < 6562.8+0.5))]
    #     sme_H_only.wave = np.arange(4000, 6700, 0.02)
    #     sme_H_only.tdnlte_H = False
    #     sme_H_only_res = self.synthesize_spectrum(sme_H_only)

    #     # Get the correction
    #     resample_H_all, in_boundary = interpolate_H_spectrum(H_lineprof, sme.teff, sme.logg, sme.monh, boundary_vertices)

    #     if not in_boundary:
    #         logger.info(f"Outside H 3dnlte grid, not performing correction.")
    #         sme.tdnlte_H = False
    #         return None

    #     # Integrate the intensity
    #     mu_array = resample_H_all.loc[resample_H_all['wl'] == resample_H_all.loc[0, 'wl'], 'mu'].values
    #     wmu_array = resample_H_all.loc[resample_H_all['wl'] == resample_H_all.loc[0, 'wl'], 'wmu'].values
    #     nmu = len(mu_array)

    #     sint = []
    #     cint = []
    #     for mu in mu_array:
    #         indices = resample_H_all['mu'] == mu
    #         wint = resample_H_all.loc[indices, 'wl'].values
    #         sint.append(resample_H_all.loc[indices, 'I_interp'].values)
    #         cint.append(resample_H_all.loc[indices, 'Ic_interp'].values)
    #     sint = np.array(sint)
    #     cint = np.array(cint)

    #     wgrid_all = []
    #     sint_all = []
    #     cint_all = []

    #     for indices in [wint < 4500, (wint > 4500) & (wint < 6000), wint > 6000]:
    #         wint_single = wint[indices]
    #         sint_single = sint[:, indices]
    #         cint_single = cint[:, indices]
            
    #         wgrid, vstep = self.new_wavelength_grid(wint_single)
    #         cint_single = self.integrate_flux(mu_array, cint_single, 1, 0, 0, wt=wmu_array, tdnlteH=True)
    #         cint_single = np.interp(wgrid, wint_single, cint_single)
            
    #         y_integrated = np.empty((nmu, len(wgrid)))
    #         for imu in range(nmu):
    #             y_integrated[imu] = np.interp(wgrid, wint_single, sint_single[imu])
    #         sint_single = self.integrate_flux(mu_array, y_integrated, vstep, sme.vsini, sme.vmac, wt=wmu_array, tdnlteH=True)

    #         if "iptype" in sme:
    #             logger.debug("Apply detector broadening")
    #             # ToDo: fit for different resolution in segments (but not necessary?)
    #             ipres = sme.ipres if np.size(sme.ipres) == 1 else sme.ipres[0]
    #             sint_single = broadening.apply_broadening(ipres, wint_single, sint_single, type=sme.iptype, sme=sme)

    #         wgrid_all.append(wgrid)
    #         sint_all.append(sint_single)
    #         cint_all.append(cint_single)

    #     wgrid_all = np.concatenate(wgrid_all)
    #     sint_all = np.concatenate(sint_all)
    #     cint_all = np.concatenate(cint_all)

    #     interpolator = interp1d(wgrid_all, sint_all/cint_all, kind="linear", fill_value=1, bounds_error=False, assume_sorted=True)
    #     correction_all = interpolator(sme_H_only_res.wave[0])
    #     # if np.all(sint_all) == 1:
    #     correction_all = correction_all / sme_H_only_res.synth[0]
    #     interpolator = interp1d(wgrid_all, sint_all, kind="linear", fill_value=1, bounds_error=False, assume_sorted=True)
    #     sint_all = interpolator(sme_H_only_res.wave[0])
    #     interpolator = interp1d(wgrid_all, cint_all, kind="linear", fill_value=1, bounds_error=False, assume_sorted=True)
    #     cint_all = interpolator(sme_H_only_res.wave[0])
    #     return [sme_H_only_res.wave[0], correction_all, sint_all, cint_all, sme_H_only_res.synth[0]]

def synthesize_spectrum(sme, segments="all",**args):
    if "cdr_database" in args:
        args["line_precompute_database"] = _normalize_line_precompute_database_arg(
            line_precompute_database=args.get("line_precompute_database"),
            cdr_database=args.get("cdr_database"),
            stacklevel=2,
        )
        args["cdr_database"] = None
    synthesizer = Synthesizer()
    return synthesizer.synthesize_spectrum(sme, segments, **args)
