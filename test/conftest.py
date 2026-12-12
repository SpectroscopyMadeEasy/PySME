# -*- coding: utf-8 -*-
import ctypes
import os
from importlib.util import find_spec
from os.path import dirname, join
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import speed_of_light

from pysme.abund import Abund
from pysme.linelist.vald import ValdFile
from pysme.smelib.libtools import get_full_datadir, get_full_libfile

# TODO create various kinds of default sme structures
# then run test on all of the relevant ones

def pytest_configure(config):
    # PySME's own code must not use sme.abund["X"] or sme["abund X"]
    config.addinivalue_line(
        "filterwarnings", r"error:.*is deprecated since PySME 1\.4\.0:FutureWarning:pysme"
    )


def smelib_available():
    try:
        if find_spec("pysme.smelib._smelib") is None:
            return False
        if not Path(get_full_libfile()).exists():
            return False
        if not Path(get_full_datadir()).exists():
            return False
        return True
    except Exception:
        return False


skipif_smelib = pytest.mark.skipif(
    not smelib_available(), reason="SMElib not available locally"
)


@pytest.fixture
def require_smelib():
    if not smelib_available():
        pytest.skip("SMElib not available locally")


def _require_cfld(path):
    """Skip if the library has no optional CFLD functions; fail if CFLD_REQUIRED=1

    CFLD_REQUIRED=1 is set in the CI jobs that build SMElib with the extension, so
    that a missing extension there cannot silently turn the tests into skips.
    """
    library = ctypes.CDLL(str(path))
    if all(hasattr(library, name) for name in ("SMEPhysicalCFLDPath", "SMEPhysicalCFLD")):
        return
    message = f"{path} lacks the optional physical CFLD extension"
    if os.environ.get("CFLD_REQUIRED") == "1":
        pytest.fail(message)
    pytest.skip(message)


@pytest.fixture
def linked_cfld(require_smelib):
    """The linked SMElib library, if it has the optional CFLD functions"""
    from pysme.sme_synth import ensure_smelib_ready

    path = ensure_smelib_ready().__file__
    _require_cfld(path)
    return path


@pytest.fixture
def cfld_library(linked_cfld):
    """Library for the native CFLD tests: CFLD_LIBRARY if set, else the linked one"""
    path = os.environ.get("CFLD_LIBRARY")
    if path:
        _require_cfld(path)
        return path
    return linked_cfld


@pytest.fixture
def sme_empty():
    from pysme.sme import SME_Structure as SME_Struct

    sme = SME_Struct()
    return sme


@pytest.fixture
def testcase1(require_smelib):
    from pysme.sme import SME_Structure as SME_Struct
    from pysme.synthesize import synthesize_spectrum

    c_light = speed_of_light * 1e-3

    # TODO get better test case for this
    cwd = dirname(__file__)
    fname = join(cwd, "testcase1.inp")
    sme = SME_Struct.load(fname)
    # Build a 2-segment input first, then synthesize both segments.
    w0 = np.array(sme.wave[0], copy=True)
    s0 = np.array(sme.spec[0], copy=True)
    u0 = np.array(sme.uncs[0], copy=True)
    m0 = np.array(sme.mask[0], copy=True)

    sme.wave = [w0.copy(), w0.copy()]
    sme.spec = [s0.copy(), s0.copy()]
    sme.uncs = [u0.copy(), u0.copy()]
    sme.mask = [m0.copy(), m0.copy()]
    sme.wran = [[w0[0], w0[-1]], [w0[0], w0[-1]]]
    sme = synthesize_spectrum(sme)

    rv = 10
    x_syn = sme.wave[0] * (1 - rv / c_light)
    y_syn = sme.synth[0]

    x_syn = np.array([x_syn, x_syn])
    y_syn = np.array([y_syn, y_syn])

    return sme, x_syn, y_syn, rv


@pytest.fixture
def sme_2segments(require_smelib):
    from pysme.sme import SME_Structure as SME_Struct

    cwd = dirname(__file__)

    sme = SME_Struct()
    sme.teff = 5000
    sme.logg = 4.4
    sme.vmic = 1
    sme.vmac = 1
    sme.vsini = 1
    sme.abund = Abund(monh=0, pattern="asplund2009")
    sme.linelist = ValdFile("{}/testcase1.lin".format(cwd))
    sme.atmo.source = "marcs2012p_t2.0.sav"
    sme.atmo.method = "grid"

    sme.wran = [[6550, 6560], [6560, 6574]]

    sme.vrad_flag = "none"
    sme.cscale_flag = "none"
    return sme
