# -*- coding: utf-8 -*-
"""Derived parameters after solve() belong to the returned parameters and spectrum."""
from os.path import dirname

import numpy as np
import pytest

from pysme.sme import SME_Structure as SME_Struct
from pysme.solve import solve
from pysme.synthesize import synthesize_spectrum

filename = "{}/testcase1.inp".format(dirname(__file__))


def _start():
    sme = SME_Struct.load(filename)
    sme.vrad_flag = sme.cscale_flag = "none"
    # the values the derived parameters below give at this teff
    sme.teff, sme.vmac = 5770.0, 5.77
    sme.abund.A["Ni"] = 5.77
    return sme


def _fit_at_the_solution(derived):
    """Fit teff starting at the solution, so that the fit ends on a Jacobian step."""
    sme = _start()
    flux = np.array(synthesize_spectrum(_start()).synth[0])
    sme.spec = [flux]
    sme.uncs = [np.full(flux.size, 0.002)]
    sme = synthesize_spectrum(sme)  # the atmosphere of the starting point
    return solve(sme, ["teff"], derived_param=derived)


def _assert_matches_the_returned_spectrum(sme):
    returned = np.array(sme.synth[0])
    np.testing.assert_allclose(synthesize_spectrum(sme).synth[0], returned, rtol=0, atol=1e-10)


def test_derived_parameters_follow_the_returned_parameters(require_smelib):
    """Not those of the last Jacobian step"""
    derived = {"vmac": lambda s: s.teff / 1000, "abund Ni": lambda s: s.teff / 1000}

    sme = _fit_at_the_solution(derived)

    assert sme.vmac == pytest.approx(sme.teff / 1000, abs=1e-10)
    assert sme.abund.A["Ni"] == pytest.approx(sme.teff / 1000, abs=1e-10)
    _assert_matches_the_returned_spectrum(sme)


def test_derived_parameter_read_from_the_atmosphere(require_smelib):
    """Calling the function after the fit would see the atmosphere of the Jacobian step"""
    sme = _fit_at_the_solution({"vmac": lambda s: s.atmo.teff / 1000})

    assert sme.vmac == pytest.approx(sme.teff / 1000, abs=1e-10)
    _assert_matches_the_returned_spectrum(sme)
