# -*- coding: utf-8 -*-
""" Wrapper for SME C library """

import logging
import os, sys
from contextlib import contextmanager
from ctypes import cdll
from functools import wraps
from importlib import import_module
from os.path import normpath
from threading import RLock
from .smelib import libtools
import numpy as np

from .smelib.libtools import get_full_datadir, get_full_libfile, _parse_needed_arch_from_error, download_smelib

logger = logging.getLogger(__name__)

_smelib = None
CURRENT_LIB = None
_SMELIB_PROCESS_LOCK = RLock()
_WINDOWS_UTF8_LOCALE_ENV = "PYSME_SMELIB_WINDOWS_UTF8_LOCALE"
_WINDOWS_UTF8_LOCALE_WARNING_EMITTED = False


def _env_switch_disabled(name):
    return os.environ.get(name, "").strip().lower() in ("0", "false", "no", "off")


def _set_windows_ucrt_ctype_utf8():
    import ctypes
    import locale

    # SMElib and libgfortran are built against the UCRT, so change that runtime
    # directly rather than relying on Python's locale wrapper implementation.
    ucrt = ctypes.CDLL("ucrtbase.dll")
    setlocale = ucrt.setlocale
    setlocale.argtypes = (ctypes.c_int, ctypes.c_char_p)
    setlocale.restype = ctypes.c_char_p
    return setlocale(locale.LC_CTYPE, b".UTF-8") is not None


def _warn_windows_utf8_locale_failure_once():
    global _WINDOWS_UTF8_LOCALE_WARNING_EMITTED

    with _SMELIB_PROCESS_LOCK:
        if _WINDOWS_UTF8_LOCALE_WARNING_EMITTED:
            return
        logger.warning(
            'PySME could not set the Windows UCRT LC_CTYPE locale to ".UTF-8". '
            "The SMElib data path contains only ASCII characters, so PySME will "
            "continue; non-ASCII SMElib data paths may fail on this system."
        )
        _WINDOWS_UTF8_LOCALE_WARNING_EMITTED = True


def _windows_enable_utf8_locale(libpath):
    """Enable UTF-8 narrow filenames in the shared Windows UCRT."""
    if sys.platform != "win32" or _env_switch_disabled(_WINDOWS_UTF8_LOCALE_ENV):
        return

    # The locale is process-global and another library can change it. Reapplying
    # the same locale before each SMElib path is harmless (setlocale is
    # idempotent) and restores the condition required by SMElib's narrow opens.
    try:
        locale_enabled = _set_windows_ucrt_ctype_utf8()
    except Exception as exc:
        locale_enabled = False
        failure = f"{type(exc).__name__}: {exc}"
        cause = exc
    else:
        failure = "setlocale returned NULL"
        cause = None

    if locale_enabled:
        return

    try:
        os.fsdecode(libpath).encode("ascii")
    except UnicodeEncodeError:
        message = (
            'PySME could not set the Windows UCRT LC_CTYPE locale to ".UTF-8" '
            f"({failure}), and the SMElib data path contains non-ASCII characters: "
            f"{libpath!r}. Native SMElib file opens cannot reliably use this path. "
            "Upgrade to Windows 10 version 1803 or newer, or install PySME in an "
            "ASCII-only path. PYSME_SMELIB_WINDOWS_UTF8_LOCALE=0 disables the "
            "locale attempt but is safe only when the SMElib data path is ASCII."
        )
        if cause is None:
            raise RuntimeError(message)
        raise RuntimeError(message) from cause

    _warn_windows_utf8_locale_failure_once()


@contextmanager
def smelib_session():
    """Serialize one complete SMElib stateful workflow within this process."""
    with _SMELIB_PROCESS_LOCK:
        yield


def serialized_smelib_session(function):
    """Run a complete high-level workflow under the process-wide SMElib lock."""

    @wraps(function)
    def locked(*args, **kwargs):
        with smelib_session():
            return function(*args, **kwargs)

    return locked


def ensure_smelib_ready(libfile=None):
    """Load and initialize the native SME library on first use."""
    global _smelib
    global CURRENT_LIB

    libfile = libfile or get_full_libfile()
    if _smelib is not None and CURRENT_LIB == libfile:
        return _smelib

    if not os.path.exists(libfile):
        download_smelib()

    try:
        if sys.platform == "win32":
            libtools.load_library(libfile)
        else:
            cdll.LoadLibrary(libfile)
    except OSError as e:
        msg = str(e)
        if sys.platform == "darwin" and (
            "incompatible architecture" in msg or "mach-o file" in msg
        ):
            need = _parse_needed_arch_from_error(msg)
            print("Detected arch mismatch; error says need:", need or "(unknown)")
            if need is not None:
                download_smelib(force_arch=need)
                libtools.compile_interface()
                cdll.LoadLibrary(libfile)
            else:
                raise
        else:
            raise

    try:
        _smelib = import_module(".smelib._smelib", package="pysme")
    except Exception:
        libtools.compile_interface()
        _smelib = import_module(".smelib._smelib", package="pysme")

    CURRENT_LIB = libfile
    return _smelib


def reload_lib(libfile):
    global _smelib
    global CURRENT_LIB
    target = libfile or get_full_libfile()
    if target != CURRENT_LIB:
        _smelib = None
    ensure_smelib_ready(target)


class SME_DLL:
    """Object Oriented interface for the SME C library"""

    def __init__(self, libfile=None, datadir=None):
        with smelib_session():
            self.libfile = libfile
            reload_lib(libfile)

            if hasattr(_smelib, "SetHlinopWarningMode"):
                _smelib.SetHlinopWarningMode(1)
            self.SetLibraryPath(datadir)
            self.check_data_files_exist()

    @contextmanager
    def session(self):
        """Protect a multi-call low-level SMElib transaction from other threads."""
        with smelib_session():
            yield self

    @property
    def datadir(self):
        """str: Expected directory of the data files"""
        return self.GetLibraryPath()

    @datadir.setter
    def datadir(self, value):
        self.SetLibraryPath(value)

    @property
    def file(self):
        """str: (Expected) Location of the library file"""
        return self.libfile or CURRENT_LIB or get_full_libfile()

    def GetLineDepressionContributionfunction(self, wave, mu, layers, quadrature=24):
        """Experimental complete physical CFLD of the prepared spherical state.

        Call within ``smelib_session`` covering model/EOS/opacity preparation
        and this diagnostic. Returns per-ray absolute interval contributions,
        source/numerical terms and separate boundaries; see line_depression.
        Requires the optional native CFLD symbols and a transfer synthesis on
        the current native state before this call. This method does not run
        synthesis itself; the public ``contribution_function`` prepares it.
        """
        from .line_depression import NativeLineDepression
        with smelib_session():
            module = ensure_smelib_ready(self.libfile)
            return NativeLineDepression(module.__file__).spherical_state(
                wave, mu, layers, quadrature=quadrature)

    def check_data_files_exist(self):
        """
        Checks if required data files for the SME library exist.
        If they dont exist, SME will just segfault, without any hint.

        Raises
        ------
        FileNotFoundError
            If any of the files don't exist
        """
        names = self.GetDataFiles()
        directory = self.GetLibraryPath()
        for name in names:
            n = os.path.join(directory, name)
            if not os.path.exists(n):
                raise FileNotFoundError(
                    "Could not find required data file {name} in library directory {directory}".format(
                        name=name, directory=directory
                    )
                )

    def SMELibraryVersion(self):
        """Return SME library version"""
        return _smelib.LibraryVersion()

    def GetLibraryPath(self):
        """Get the data file directory"""
        return _smelib.GetLibraryPath()

    def GetDataFiles(self):
        """Get the required data files"""
        files = _smelib.GetDataFiles()
        return files.split(";")

    def SetLibraryPath(self, libpath=None):
        """Set the path to the library"""
        if libpath is None:
            libpath = get_full_datadir()
        libpath = normpath(libpath)
        _windows_enable_utf8_locale(libpath)
        libpath += os.sep
        _smelib.SetLibraryPath(libpath)

    def InputWaveRange(self, wfirst, wlast):
        """
        Read in Wavelength range

        Will raise an exception if wfirst is larger than wlast

        Parameters
        ----------
        wfirst : float
            first wavelength of the segment
        wlast : float
            last wavelength of the segment
        """
        _smelib.InputWaveRange(wfirst, wlast)

    def SetVWscale(self, gamma6):
        """
        Set van der Waals scaling factor

        Parameters
        ----------
        gamma6 : float
            van der Waals scaling factor
        """
        _smelib.SetVWscale(gamma6)

    def SetH2broad(self, h2_flag=True):
        """Set flag for H2 molecule"""
        if h2_flag:
            _smelib.SetH2broad()
        else:
            _smelib.ClearH2broad()

    def ClearH2broad(self):
        """Clear flag for H2 molecule"""
        self.SetH2broad(False)

    def SetHlinopWarningMode(self, mode):
        """Set HLINPROF->HLINOP warning mode (0=stderr, 1=record-only, 2=off)."""
        if hasattr(_smelib, "SetHlinopWarningMode"):
            _smelib.SetHlinopWarningMode(int(mode))

    def GetHlinopWarnings(self):
        """Return and clear the last HLINPROF->HLINOP warning summary, if any."""
        if hasattr(_smelib, "GetHlinopWarnings"):
            return _smelib.GetHlinopWarnings()
        return ""

    def _log_hlinop_warnings(self):
        msg = self.GetHlinopWarnings()
        if msg:
            logger.warning("%s", msg)

    def SetHydrogenProfileMode(self, profile="convolved"):
        """Hydrogen line profiles: 'convolved' (default) or 'legacy' (or 1/0)."""
        modes = {"convolved": 1, "legacy": 0}
        mode = modes[str(profile).lower()] if isinstance(profile, str) else int(profile)
        if not hasattr(_smelib, "SetHydrogenProfileMode"):
            if mode != 1:
                raise RuntimeError("h_line_profile='legacy' needs SMElib >= 6.13.22")
            return
        _smelib.SetHydrogenProfileMode(mode)

    def GetHydrogenProfileMode(self):
        """Hydrogen line profile mode (1 convolved, 0 legacy), None if not available."""
        if hasattr(_smelib, "GetHydrogenProfileMode"):
            return _smelib.GetHydrogenProfileMode()
        return None

    def SetHydrogenOccupation(self, enabled=False, neutral_scale=0.0):
        """Occupation probabilities of H I levels (off by default); neutral_scale
        scales the Hummer & Mihalas neutral-perturber term (0 = off)."""
        if not hasattr(_smelib, "SetHydrogenOccupation"):
            if enabled:
                raise RuntimeError("h_occupation needs SMElib >= 6.13.22")
            return
        _smelib.SetHydrogenOccupation(int(bool(enabled)), float(neutral_scale))

    def GetHydrogenOccupationMode(self):
        """Occupation-probability mode (0 off, 1 on), None if not available."""
        if hasattr(_smelib, "GetHydrogenOccupationMode"):
            return _smelib.GetHydrogenOccupationMode()
        return None

    def SetHydrogenTB09(self, mode, dlo=2.0, dhi=1.5, path=""):
        """Balmer H10-H22: blend the Stehle & Hutcheon profiles with those of
        Tremblay & Bergeron (2009) from ``dlo`` dex below each line's last
        tabulated Stehle density (weight 0) to ``dhi`` dex below it (weight 1).
        mode 0 = off (default), 1 = on; ``path``: SYNSPEC's tremblay.dat.
        Requires SMElib >= 6.13.23 for mode 1."""
        mode = int(bool(mode))
        if hasattr(_smelib, "SetHydrogenTB09"):
            _smelib.SetHydrogenTB09(mode, float(dlo), float(dhi), str(path or ""))
        elif mode:
            raise RuntimeError("the TB09 blending (h_tb09) needs SMElib >= 6.13.23")

    def GetHydrogenTB09Mode(self):
        """0 or 1, or None if not available."""
        if hasattr(_smelib, "GetHydrogenTB09Mode"):
            return _smelib.GetHydrogenTB09Mode()
        return None

    def SetWavelengthMedium(self, medium):
        """Medium of the wavelengths given to SMElib: 'air' or 'vac'.  Ignored by
        SMElib versions before 6.13.22 (which take the continuum in vacuum and
        hydrogen lines in air)."""
        medium = str(medium).lower()
        if medium not in ("air", "vac"):
            raise ValueError("wavelength medium must be 'air' or 'vac'")
        if hasattr(_smelib, "SetWavelengthMedium"):
            _smelib.SetWavelengthMedium(medium)

    def GetWavelengthMedium(self):
        """'air', 'vac', 'unset', or None if not available."""
        if hasattr(_smelib, "GetWavelengthMedium"):
            return _smelib.GetWavelengthMedium()
        return None

    def SetLineInfoMode(self, mode):
        """Set handling mode for precomputed line info (0=internal, 1=use_if_valid, 2=trust)."""
        _smelib.SetLineInfoMode(int(mode))

    def SetAdaptiveTransferGridMode(self, mode):
        """Select native adaptive transfer: ``batched`` or ``legacy``."""
        modes = {"legacy": 0, "batched": 1}
        if isinstance(mode, str):
            try:
                mode = modes[mode.lower()]
            except KeyError as exc:
                raise ValueError(
                    "adaptive transfer-grid mode must be 'batched' or 'legacy'"
                ) from exc
        _smelib.SetAdaptiveTransferGridMode(int(mode))

    @staticmethod
    def SelectStrongLinesByBins(
        wavelength, metric, bin_width=0.2, threshold=0.001, valid_mask=None
    ):
        """Select lines by cumulative metric within wavelength bins.

        The weakest lines in each bin are discarded while their cumulative
        metric remains at or below ``threshold``. The returned mask is aligned
        with the input arrays and uses ``True`` for retained lines.
        """
        wavelength = np.ascontiguousarray(wavelength, dtype=np.float64)
        metric = np.ascontiguousarray(metric, dtype=np.float64)
        if wavelength.ndim != 1 or metric.ndim != 1:
            raise ValueError("wavelength and metric must be one-dimensional")
        if wavelength.shape != metric.shape:
            raise ValueError("wavelength and metric must have the same shape")
        if valid_mask is None:
            valid = np.ones(wavelength.shape, dtype=np.uint8)
        else:
            valid = np.ascontiguousarray(valid_mask, dtype=np.uint8)
            if valid.ndim != 1 or valid.shape != wavelength.shape:
                raise ValueError("valid_mask must have the same shape as wavelength")

        with smelib_session():
            ensure_smelib_ready()
            strong = _smelib.SelectStrongLinesByBins(
                wavelength,
                metric,
                valid,
                float(bin_width),
                float(threshold),
            )
        return np.asarray(strong, dtype=bool)

    def SetContinuumScatteringSourceMode(self, mode):
        """Select the continuum source mode for plane-parallel and spherical transfer."""
        mode = int(mode)
        try:
            _smelib.SetContinuumScatteringSourceMode(mode)
        except (RuntimeError, ValueError) as exc:
            if mode == 2 and "mode must be 0 or 1" in str(exc).lower():
                raise RuntimeError(
                    "Continuum-scattering mode 2 requires SMElib >= 6.13.21"
                ) from exc
            raise

    def GetContinuumScatteringCapabilities(self):
        """Return the regimes supported by native continuum-scattering mode 2."""
        getter = getattr(_smelib, "GetContinuumScatteringCapabilities", None)
        return "LTE" if getter is None else getter()

    @property
    def _nlte_departures_safe(self):
        # All SME_DLL instances using this extension share its native state.
        return getattr(_smelib, "_nlte_departures_safe", None)

    @_nlte_departures_safe.setter
    def _nlte_departures_safe(self, value):
        _smelib._nlte_departures_safe = value

    def SetContinuumOpacityGrid(
        self, mode="exact", base_step=1.0, rtol=1e-3, min_step=1e-3
    ):
        """Configure exact, adaptive, or fixed continuum-opacity evaluation.

        A positive numeric ``mode`` selects a fixed edge-aware grid with that
        spacing in Angstrom.
        """
        if isinstance(mode, (int, float)) and not isinstance(mode, bool):
            base_step = float(mode)
            mode_id = 2
        else:
            modes = {"exact": 0, "adaptive": 1, "fixed": 2}
            try:
                mode_id = modes[str(mode).lower()]
            except KeyError as exc:
                raise ValueError(
                    "continuum opacity grid mode must be 'exact', 'adaptive', "
                    "'fixed', or a positive spacing"
                ) from exc
        _smelib.SetContinuumOpacityGrid(
            int(mode_id), float(base_step), float(rtol), float(min_step)
        )

    def GetContinuumOpacityGridStats(self):
        """Return counters for the current continuum-opacity grid."""
        queries, exact_calls, nodes, refined, max_error = (
            _smelib.GetContinuumOpacityGridStats()
        )
        return {
            "queries": int(queries),
            "exact_calls": int(exact_calls),
            "nodes": int(nodes),
            "refined_intervals": int(refined),
            "max_test_error": float(max_error),
        }

    def SetEosWarmStartMode(self, mode):
        """Enable exact EOS history reuse for the current fit lifecycle."""
        setter = getattr(_smelib, "SetEosWarmStartMode", None)
        if setter is None:
            return False
        setter(int(bool(mode)))
        return True

    def InputLinePrecomputedInfo(self, line_range_s, line_range_e, strong_mask, central_depth=None):
        """Input precomputed line ranges and strong mask to SMElib."""
        range_s = np.ascontiguousarray(line_range_s, dtype=np.float64)
        range_e = np.ascontiguousarray(line_range_e, dtype=np.float64)
        strong = np.ascontiguousarray(strong_mask, dtype=np.uint8)
        if central_depth is None:
            _smelib.InputLinePrecomputedInfo(range_s, range_e, strong)
        else:
            depth = np.ascontiguousarray(central_depth, dtype=np.float64)
            _smelib.InputLinePrecomputedInfo(range_s, range_e, strong, depth)

    def InputLineList(self, linelist):
        """
        Read in line list

        Parameters
        ---------
        atomic : array of size (nlines, 8)
            atomic linelist data for each line
            fields are: atom_number, ionization, wlcent, excit, gflog, gamrad, gamqst, gamvw
        species : array(string) of size (nlines,)
            names of the elements (with Ionization level)
        """

        # Check for unsupported lines in the linelist
        # The limits are given by which data is available in XSAHA in eos.f
        # The one letter elements need the space, as this is what we get from the
        # linelist species
        max_ion = {
            "H ": 2,
            "He": 3,
            "Li": 4,
            "Be": 4,
            "B ": 4,
            "C ": 6,
            "N ": 6,
            "O ": 6,
            "F ": 6,
            "Ne": 6,
            "Na": 6,
            "Mg": 6,
            "Al": 6,
            "Si": 6,
            "P ": 6,
            "S ": 6,
            "Cl": 5,
            "Ar": 5,
            "K ": 5,
            "Ca": 5,
            "Sc": 5,
            "Ti": 5,
            "V ": 5,
            "Cr": 5,
            "Mn": 5,
            "Fe": 5,
            "Co": 5,
            "Ni": 5,
            "Cu": 3,
            "Zn": 3,
            "Ga": 3,
            "Ge": 3,
            "As": 3,
            "Se": 3,
            "Br": 3,
            "Kr": 3,
            "Rb": 3,
            "Sr": 3,
            "Y ": 3,
            "Zr": 3,
            "Nb": 3,
            "Mo": 3,
            "Tc": 3,
            "Ru": 3,
            "Rh": 3,
            "Pd": 3,
            "Ag": 3,
            "Cd": 3,
            "In": 3,
            "Sn": 3,
            "Sb": 3,
            "Te": 3,
            "I ": 3,
            "Xe": 3,
            "Cs": 3,
            "Ba": 3,
            "La": 3,
            "Ce": 4,
            "Pr": 4,
            "Nd": 4,
            "Pm": 3,
            "Sm": 3,
            "Eu": 4,
            "Gd": 3,
            "Tb": 3,
            "Dy": 3,
            "Ho": 3,
            "Er": 3,
            "Tm": 3,
            "Yb": 3,
            "Lu": 3,
            "Hf": 3,
            "Ta": 3,
            "W ": 3,
            "Re": 3,
            "Os": 3,
            "Ir": 3,
            "Pt": 3,
            "Au": 3,
            "Hg": 3,
            "Tl": 3,
            "Pb": 3,
            "Bi": 3,
            "Po": 3,
            "At": 3,
            "Rn": 3,
            "Fr": 3,
            "Ra": 3,
            "Ac": 3,
            "Th": 3,
            "Pa": 3,
            "U ": 3,
            "Np": 3,
            "Pu": 3,
            "Am": 3,
            "Cm": 3,
            "Bk": 3,
            "Cf": 3,
            "Es": 3,
        }

        elem = linelist["species"].astype("U2")
        ion = linelist["ionization"]

        # For each element check if we are above the maximum ionization
        mask = np.full(len(linelist), False)
        for key, value in max_ion.items():
            mask |= (elem == key) & (ion > value)
        nlines = np.count_nonzero(mask)
        # And remove those lines
        if nlines > 0:
            warning = ", ".join(np.unique(linelist[mask]["species"]))
            logger.warning(
                "Discarding %i high ionization lines, of species %s",
                nlines,
                warning,
            )
            linelist = linelist[~mask]

        # Prepare arrays for the C code
        atomic = linelist["atomic"].T
        species = linelist["species"]
        species = np.asarray(species, "S8")

        _smelib.InputLineList(species, atomic)

        return mask

    def OutputLineList(self):
        """
        Return line list

        Returns
        -------
        atomic : array of size (nlines, 6)
            relevant data of the linelist
            wlcent, excit, gflog, gamrad, gamqst, gamvw
        """
        return _smelib.OutputLineList()

    def UpdateLineList(self, atomic, species, index):
        """
        Change line list parameters

        Parameters
        ---------
        atomic : array of size (nlines, 8)
            atomic linelist data for each line
            fields are: atom_number, ionization, wlcent, excit, gflog, gamrad, gamqst, gamvw
        species : array(string) of size (nlines,)
            names of the elements (with Ionization level)
        index : array(int) of size (nlines,)
            indices of the lines to update relative to the overall linelist
        """
        index = np.asarray(index, dtype=np.intp)
        species = species[index].astype("S8")
        atomic = atomic[index].T

        # SMElib takes 32-bit indices. Selecting the lines above has already
        # refused any index beyond the arrays, so the cast cannot wrap.
        _smelib.UpdateLineList(
            species,
            atomic,
            index.astype(np.intc),
        )

    def InputModel(self, teff, grav, vturb, atmo):
        """Read in model atmosphere

        Parameters
        ---------
        teff : float
            effective Temperature in Kelvin
        grav : float
            surface gravity in log10(cgs)
        vturb : float
            turbulence velocity in km/s
        atmo : Atmo
            atmosphere structure (see Atmo for details)
        """

        if teff <= 0:
            raise ValueError("Temperature must be positive (unit is Kelvin)")
        if vturb < 0:
            raise ValueError("Turbulence velocity must be positive or zero")
        if str(atmo["geom"]).upper() == "SPH" and str(atmo["depth"]).upper() == "TAU":
            return self.InputModelEx(teff, grav, vturb, atmo)

        motype = atmo["depth"]
        depth = atmo[motype]
        ndepth = len(depth)
        temp = atmo["temp"]
        xne = atmo["xne"]
        xna = atmo["xna"]
        rho = atmo["rho"]
        vt = np.full(ndepth, vturb) if np.size(vturb) == 1 else vturb
        wlstd = atmo["wlstd"]
        opflag = atmo["opflag"].astype(np.int16)

        kwargs = {}
        if atmo["geom"] == "SPH":
            kwargs["radius"] = atmo["radius"]
            kwargs["height"] = atmo["height"]
            motype = "SPH"

        _smelib.InputModel(
            teff, grav, wlstd, motype, opflag, depth, temp, xne, xna, rho, vt, **kwargs
        )

    def GetModelInputCapabilities(self):
        """Return native geometry/depth combinations supported by SMElib."""
        getter = getattr(_smelib, "GetModelInputCapabilities", None)
        if getter is None:
            return "PP:RHOX,PP:TAU,SPH:RHOX"
        return getter()

    def InputModelEx(self, teff, grav, vturb, atmo):
        """Input a model with explicit geometry and depth scale.

        This is required for combinations such as SPH+TAU.  The legacy
        ``InputModel`` path remains unchanged for the three historical modes.
        """
        if teff <= 0:
            raise ValueError("Temperature must be positive (unit is Kelvin)")
        if vturb < 0:
            raise ValueError("Turbulence velocity must be positive or zero")

        # None is plane-parallel, as in InputModel
        geometry = str(atmo["geom"] or "PP").upper()
        depth_scale = str(atmo["depth"]).upper()
        if geometry not in ("PP", "SPH"):
            raise ValueError("geometry must be PP or SPH")
        if depth_scale not in ("RHOX", "TAU"):
            raise ValueError("depth must be RHOX or TAU")
        capabilities = self.GetModelInputCapabilities()
        supported = {item.strip() for item in capabilities.split(",") if item.strip()}
        pair = f"{geometry}:{depth_scale}"
        if pair not in supported:
            raise RuntimeError(
                f"SMElib does not support {pair}; supported model inputs are "
                f"{capabilities}"
            )
        input_model_ex = getattr(_smelib, "InputModelEx", None)
        if not callable(input_model_ex):
            raise RuntimeError(
                "SMElib does not export InputModelEx; refusing to use an "
                f"unavailable {pair} input path"
            )
        depth = atmo[depth_scale]
        ndepth = len(depth)
        temp = atmo["temp"]
        xne = atmo["xne"]
        xna = atmo["xna"]
        rho = atmo["rho"]
        vt = np.full(ndepth, vturb) if np.size(vturb) == 1 else vturb
        opflag = atmo["opflag"].astype(np.int16)
        radius = atmo["radius"] if geometry == "SPH" else 0.0
        height = atmo["height"] if geometry == "SPH" else None

        input_model_ex(
            teff, grav, atmo["wlstd"], geometry, depth_scale, opflag, depth,
            temp, xne, xna, rho, vt, radius=radius, height=height
        )

    def InputAbund(self, abund):
        """
        Pass abundances to radiative transfer code.

        Calculate elemental abundances from abundance pattern and metallicity.
        Metallicity adjustment is not applied to H or He.
        Renormalize abundances after applying metallicity.
        Introduced limiter in case the proposed step in abundance is too large.

        Parameters
        ---------
        abund : Abund
            abundance structure to be passed (see Abund for more details)
        """
        abund = abund("sme", raw=True)
        # TODO: does this make sense or should we fix the C code?
        abund[np.isnan(abund)] = -99
        abund[abund < -99] = -99

        _smelib.InputAbund(abund)

    def Opacity(self):
        """Calculate opacities"""
        _smelib.Opacity()

    def GetOpacity(self, switch, species=None, key=None):
        """
        Returns specific cont. opacity, different output depending on the input

        Parameters
        ----------
        switch : str
            one of [COPSTD, COPRED, COPBLU, AHYD, AH2P, AHMIN, SIGH, AHE1, AHE2,
            AHEMIN, SIGHE, ACOOL, ALUKE, AHOT, SIGEL, SIGH2]
        key : str, optional
            for ACOOL, one of [new, old, fraction]
        species : str, optional
            for ACOOL and ALUKE it specifies the element
            ACOOL: C1, Mg1, Al1, Si1, Fe1, CH, NH, OH
            ALUKE: N1, O1, Mg2, Si2, Ca2
        """
        kwargs = {}
        if key is not None:
            kwargs["key"] = key
        if species is not None:
            kwargs["species"] = species
        return _smelib.GetOpacity(switch, **kwargs)

    def Ionization(self, ion=0):
        """
        Calculate ionization balance for current atmosphere and abundances.
        Ionization state is stored in the external library.
        Ion is a bit flag with values (add them together to use multiple):

        :1: adopt particle number densities from EOS
        :2: adopt electron number densities from EOS
        :4: adopt gas densities (g/cm^3) from EOS

        instead of using values from model atmosphere. Different abundance patterns
        in the model atmosphere (usually scaled solar) and SME (may be non-solar)
        can affect line shape, e.g. shape of hydrogen lines.

        Parameters
        ----------
        ion : int
            flag that determines the behaviour of the C function
        """
        _smelib.Ionization(ion)

    def GetDensity(self):
        """
        Retrieve density in each layer

        Returns
        -------
        density : array of size (ndepth,)
            Density of the atmosphere in each layer
        """
        return _smelib.GetDensity()

    def GetNatom(self):
        """
        Get XNA

        Returns
        -------
        XNA : array of size (ndepth,)
            XNA in each layer
        """
        return _smelib.GetNatom()

    def GetNelec(self):
        """
        Get XNE (Electron number density) for each layer in the atmosphere

        Returns
        -------
        XNE : array of size (ndepth,)
            XNE in each layer
        """
        return _smelib.GetNelec()

    def GetFraction(self, species, mode=0):
        """
        Get species fraction/partition function/number density.

        Parameters
        ----------
        species : str
            Species name in SPLIST (e.g., 'Fe', 'Fe+', 'CO')
        mode : int, optional
            0: number density (FRACT * PF)
            1: partition function
            other: FRACT
        """
        return _smelib.GetFraction(species, mode=mode)

    def Transf(
        self,
        mu,
        wave=None,
        nwmax=400000,
        accrt=1e-3,
        accwi=3e-3,
        keep_lineop=False,
        long_continuum=True,
    ):
        """
        Radiative Transfer Calculation

        Perform the radiative transfer calculation thorugh the atmosphere
        Requires that all parameters have been set beforehand

        Parameters
        ---------
        mu : array of shape (nmu,)
            mu angles (1 - cos(phi)) of different limb points along the stellar surface
        accrt : float
            Local line-to-continuum opacity-ratio threshold used when SMElib
            constructs line-validity ranges. It is not a bound on the final
            spectrum error. With a fixed ``wave`` grid and legacy internal
            line selection, it does not refine the wavelength sampling.
        accwi : float
            Adaptive wavelength-grid refinement threshold. It controls a
            midpoint linear-interpolation heuristic on the disk-center
            (largest ``mu``) ray and is ignored when ``wave`` supplies a fixed
            grid. It is not a global interpolation-error bound.
        keep_lineop : bool, optional
            if True do not recompute the line opacities (default: False)
        long_continuum : bool, optional
            if True the continuum is calculated at every wavelength (default: True)
        nwmax : int, optional
            maximum number of wavelength points if wavelength grid is not set with wave (default: 400000)
        wave : array, optional
            wavelength grid to use for the calculation,
            if not set, use a nonuniform adaptive grid. Plane-parallel runs
            with precomputed ALMAX/CDR line information evaluate refinement
            generations through the indexed fixed-grid path while keeping the
            active line mask fixed (default: None)

        Returns
        -------
        nw : int
            number of actual wavelength points, i.e. size of wint_seg
        wint_seg : array of shape (nwave,)
            wavelength grid, the number of wavelengthpoints is equal to the number of lines * 2 - 1
            One point in the center of each line + plus one between the next line
        sint_seg : array of shape (nmu, nwave)
            spectrum for each mu point
        cint_seg : array of shape (nmu, nwave)
            continuum for each mu point
        """
        keep_lineop = 1 if keep_lineop else 0
        long_continuum = 1 if long_continuum else 0

        # keywords = {"mu", "wave", "nwmax", "accrt", "accwi", "keep_lineop", "long_continuum"}
        nw, wave, sint, cint = _smelib.Transf(
            mu, wave, nwmax, accrt, accwi, keep_lineop, long_continuum
        )
        self._log_hlinop_warnings()

        # Resize the arrays
        wave = wave[:nw]
        sint = sint[:nw, :].T
        cint = cint[:nw, :].T

        sint = np.nan_to_num(sint, copy=False)
        cint = np.nan_to_num(cint, copy=False)

        return nw, wave, sint, cint

    def CentralDepth(self, mu, accrt):
        """
        This subroutine explicitly solves the transfer equation
        for a set of nodes on the star disk in the centers of spectral
        lines. The results are specific intensities.

        Parameters
        ----------
        mu : array of size (nmu,)
            mu values along the stellar disk to calculate
        accrt : float
            Retained for API compatibility; the current SMElib
            ``CentralDepth`` implementation does not use this value.

        Returns
        -------
        table : array of size (nlines,)
            Centeral depth (i.e. specific intensity) of each line
        """

        table = _smelib.CentralDepth(mu, accrt)
        self._log_hlinop_warnings()
        return table

    def ALMAXRange(self, accrt=1e-4):
        """Compute first-stage ALMAX and line ranges from SMElib preselection logic.

        On the same DLL state, the next ``Transf`` call can reuse the line
        opacity and Voigt arrays computed here when it receives valid
        precomputed ranges/masks at the same ``accrt``. Any intervening
        physical-state update invalidates this one-shot reuse.

        Parameters
        ----------
        accrt : float, optional
            Opacity-ratio threshold (same role as accrt in Transf preselection).

        Returns
        -------
        almax : array of size (nlines,)
            Line-center opacity-ratio proxy from the first-stage screening.
        linerange : array of size (nlines, 2)
            Preselection range for each line.
        """
        result = _smelib.ALMAXRange(accrt=accrt)
        self._log_hlinop_warnings()
        return result

    def GetLineOpacity(self, wave):
        """
        Retrieve line opacity data from the C library

        Parameters
        ----------
        wave : float
            Wavelength of the line opacity to retrieve

        Returns
        ---------
        lop : array
            line opacity
        cop : array
            continuum opacity including scatter
        scr : array
            Scatter
        tsf : array
            Total source function
        csf : array
            Continuum source function
        """
        lop, cop, scr, tsf, csf = _smelib.GetLineOpacity(wave)
        return lop, cop, scr, tsf, csf

    def GetContinuumOpacityComponents(self, wave):
        """
        Retrieve true continuum absorption, coherent scattering, and total continuum extinction.
        """
        return _smelib.GetContinuumOpacityComponents(wave)

    def GetContinuumScatteringSource(self, wave):
        """
        Retrieve continuum-scattering mean intensity and source for the current geometry.
        """
        return _smelib.GetContinuumScatteringSource(wave)

    def GetLineRange(self):
        """Get the effective wavelength range for each line
        i.e. the wavelengths for which the line has significant impact

        Returns
        -------
        linerange : array of size (nlines, 2)
            lower and upper wavelength for each spectral line
        """
        return _smelib.GetLineRange()

    def InputDepartureCoefficients(self, bmat, lineindex):
        """
        Input NLTE departure coefficients

        Parameters
        ----------
        bmat : array of size (2, ndepth)
            departure coefficient matrix
        lineindex : float
            index of the line in the linelist
        """
        bmat = np.atleast_2d(bmat)
        _smelib.InputDepartureCoefficients(bmat, lineindex)

    def GetDepartureCoefficients(self, line):
        """Get the NLTE departure coefficients as stored in the C library

        Parameters
        ----------
        line : int
            requested line index, i.e. between 0 and number of lines

        Returns
        -------
        bmat : array of size (2, nrhox)
            departure coefficients for the given line index
        """
        return _smelib.GetDepartureCoefficients(line)

    def ResetDepartureCoefficients(self):
        """Reset departure coefficients from any previous call, to ensure LTE as default"""
        _smelib.ResetDepartureCoefficients()
        self._nlte_departures_safe = None

    def GetNLTEflags(self):
        """Get an array that tells us which lines have been used with NLTE correction

        Returns
        -------
        nlte_flags : array(bool) of size (nlines,)
            True if line was used with NLTE, False if line is only LTE
        """
        nlte_flags = _smelib.GetNLTEflags()
        return nlte_flags.astype(bool)

    def GetContributionfunction(self, mu, wave, nwmax=400000, long_continuum=True):
        """Get the contribution function for a wavelength grid.

        Returns
        -------

        """
        long_continuum_val = 1 if long_continuum else 0

        res = _smelib.ContributionFunctions(
            mu, wave, nwmax=nwmax, long_continuum=long_continuum_val
        )
        table, ctable = res
        if long_continuum:
            return table, ctable
        else:
            return table
