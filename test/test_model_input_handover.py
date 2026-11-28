# -*- coding: utf-8 -*-
"""What PySME hands to SMElib for each combination of geometry and depth scale.

The old interface takes one model type, "TAU", "RHOX" or "SPH", where "SPH" means
spherical on the RHOX scale. Spherical models with depth="TAU" were handed over as
"SPH" with the optical depths in place of the column masses, and gave wrong spectra
without any error. A spectrum comes out either way, so check the handover itself.
"""
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

from pysme import sme_synth
from pysme.atmosphere.krzfile import KrzFile

from .conftest import skipif_smelib

pytestmark = skipif_smelib


def _atmosphere(geom, depth):
    atmo = deepcopy(KrzFile(str(Path(__file__).with_name("testatmo1.krz"))))
    atmo.geom = geom
    atmo.depth = depth
    # clearly different numbers, so that one array cannot pass for the other
    atmo.tau = np.geomspace(1e-5, 50.0, len(atmo.rhox))
    if geom == "SPH":
        atmo.radius = 1.0e11
        atmo.height = np.linspace(4.0e9, 0.0, len(atmo.rhox))
    return atmo


@pytest.fixture
def dll():
    # creating it loads the native module, which the next fixture patches
    return sme_synth.SME_DLL()


@pytest.fixture
def handed_over(dll, monkeypatch):
    """Record the calls to SMElib instead of making them."""
    calls = []

    def record(teff, grav, wlstd, motype, opflag, depth, *args, **kwargs):
        calls.append((motype, np.array(depth), kwargs))

    monkeypatch.setattr(sme_synth._smelib, "InputModel", record)
    return calls


@pytest.mark.parametrize(
    "geom, depth, model_type",
    [("PP", "RHOX", "RHOX"), ("PP", "TAU", "TAU"), ("SPH", "RHOX", "SPH")],
)
def test_supported_combinations_hand_over_the_matching_array(
        dll, handed_over, geom, depth, model_type):
    atmo = _atmosphere(geom, depth)
    dll.InputModel(5750.0, 2.5, 2.0, atmo)

    assert len(handed_over) == 1
    motype, array, kwargs = handed_over[0]
    assert motype == model_type
    np.testing.assert_array_equal(array, atmo[depth])
    assert ("radius" in kwargs and "height" in kwargs) == (geom == "SPH")


def test_spherical_tau_is_refused_before_smelib_is_called(dll, handed_over):
    atmo = _atmosphere("SPH", "TAU")
    with pytest.raises(ValueError, match='Set sme.atmo.depth = "RHOX"'):
        dll.InputModel(5750.0, 2.5, 2.0, atmo)
    assert handed_over == []
