# -*- coding: utf-8 -*-
"""sme.atmo after solve() is the atmosphere of the returned parameters."""
import threading
from copy import deepcopy
from os.path import dirname

import numpy as np
import pytest

from pysme.sme import SME_Structure as SME_Struct
from pysme.solve import solve
from pysme.synthesize import synthesize_spectrum

filename = "{}/testcase1.inp".format(dirname(__file__))


def _load():
    sme = SME_Struct.load(filename)
    sme.vrad_flag = sme.cscale_flag = "none"
    return sme


@pytest.mark.parametrize("names", [["teff"], ["monh"]])
@pytest.mark.parametrize("start_at_solution", [False, True])
def test_atmosphere_belongs_to_the_returned_parameters(require_smelib, names, start_at_solution):
    """Not to the last Jacobian step"""
    sme = _load()
    if start_at_solution:  # the fit then ends on a Jacobian step
        flux = np.array(synthesize_spectrum(_load()).synth[0])
        sme.spec = [flux]
        sme.uncs = [np.full(flux.size, 0.002)]

    sme = solve(sme, names)

    reference = _load()
    reference.teff, reference.monh = sme.teff, sme.monh
    reference = synthesize_spectrum(reference)
    np.testing.assert_allclose(sme.atmo.temp, reference.atmo.temp, rtol=0, atol=1e-8)
    np.testing.assert_allclose(sme.atmo.rhox, reference.atmo.rhox, rtol=1e-10)
    # and the structure can be synthesized again
    returned = np.array(sme.synth[0])
    np.testing.assert_allclose(synthesize_spectrum(sme).synth[0], returned, rtol=0, atol=1e-10)


class _Routine:
    """A user's atmosphere function, holding something that cannot be copied"""

    def __init__(self, model):
        self.model = model
        self.lock = threading.Lock()

    def __call__(self, sme, atmo):
        new = deepcopy(self.model)
        new.method, new.source = "routine", self
        return new


def test_fit_with_an_atmosphere_routine(require_smelib):
    routine = _Routine(synthesize_spectrum(_load()).atmo)
    sme = _load()
    sme.atmo.method = "routine"
    sme.atmo.source = routine

    sme = solve(sme, ["vmic"])

    assert sme.atmo.source is routine
