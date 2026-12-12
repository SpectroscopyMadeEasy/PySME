# -*- coding: utf-8 -*-
"""fitresults and sme.synth after solve() must belong to the returned parameters."""
from os.path import dirname

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

import pysme.solve as solve_module
from pysme.sme import SME_Structure as SME_Struct
from pysme.solve import solve
from pysme.synthesize import synthesize_spectrum

filename = "{}/testcase1.inp".format(dirname(__file__))


def _reduced_chisq(sme, nparam, telluric=None):
    synth = np.asarray(sme.synth[0])
    if telluric is not None:
        synth = synth * telluric
    keep = np.asarray(sme.mask_line[0])
    resid = ((sme.spec[0] - synth) / sme.uncs[0])[keep]
    return np.sum(resid ** 2) / (resid.size - nparam)


def test_chisq_includes_telluric_spectrum(require_smelib):
    sme = SME_Struct.load(filename)
    wave = np.asarray(sme.wave[0])
    telluric = 1.0 - 0.2 * np.exp(-0.5 * ((wave - wave.mean()) / 0.5) ** 2)
    sme.telluric = [telluric]
    sme.vrad_flag = "none"  # keep the comparison synthesis independent of vrad / cscale fits
    sme.cscale_flag = "none"

    sme = solve(sme, ["teff"])
    chisq = sme.fitresults.chisq

    # The fit minimised (synth * telluric - spec) / uncs at the returned teff
    sme = synthesize_spectrum(sme)
    assert chisq == pytest.approx(_reduced_chisq(sme, 1, telluric), rel=1e-6)
    assert chisq != pytest.approx(_reduced_chisq(sme, 1), rel=1e-2)


def test_final_synthesis_belongs_to_returned_parameters(require_smelib, monkeypatch):
    """least_squares may stop on a rejected trial step and return the previous point."""
    accepted = 5800.0
    rejected = 5900.0
    seen = {}

    def stopping_least_squares(fun, x0, jac=None, args=(), kwargs=None, **_):
        kwargs = kwargs or {}
        x_ok = np.array([accepted])
        seen["fun"] = fun(x_ok, *args, **kwargs)
        jacobian = jac(x_ok, *args, **kwargs)
        fun(np.array([rejected]), *args, **kwargs)  # last trial, then rejected
        return OptimizeResult(
            x=x_ok,
            fun=seen["fun"],
            jac=jacobian,
            grad=jacobian.T @ seen["fun"],
            status=2,
        )

    monkeypatch.setattr(solve_module, "least_squares", stopping_least_squares)
    sme = SME_Struct.load(filename)
    sme = solve(sme, ["teff"])

    assert sme.teff == accepted
    assert sme.fitresults.values[0] == accepted

    reference = SME_Struct.load(filename)
    reference.teff = accepted
    reference = synthesize_spectrum(reference)
    np.testing.assert_allclose(sme.synth[0], reference.synth[0], rtol=0, atol=1e-10)
    np.testing.assert_allclose(sme.cont[0], reference.cont[0], rtol=0, atol=1e-10)

    n = seen["fun"].size
    assert sme.fitresults.chisq == pytest.approx(np.sum(seen["fun"] ** 2) / (n - 1))
    np.testing.assert_allclose(sme.fitresults.residuals, -seen["fun"])


def test_residuals_match_the_returned_spectrum_with_random_continuum(require_smelib, monkeypatch):
    """The MCMC continuum differs from one synthesis to the next"""

    def stopping_least_squares(fun, x0, jac=None, args=(), kwargs=None, **_):
        kwargs = kwargs or {}
        x_ok = np.array([5800.0])
        residuals = fun(x_ok, *args, **kwargs)
        jacobian = jac(x_ok, *args, **kwargs)
        fun(np.array([5900.0]), *args, **kwargs)  # last trial, then rejected
        return OptimizeResult(
            x=x_ok, fun=residuals, jac=jacobian, grad=jacobian.T @ residuals, status=2
        )

    monkeypatch.setattr(solve_module, "least_squares", stopping_least_squares)
    sme = SME_Struct.load(filename)
    sme.vrad_flag = "none"
    sme.cscale_flag = "linear"
    sme.cscale_type = "mcmc"
    sme = solve(sme, ["teff"])

    keep = np.asarray(sme.mask_line[0])
    expected = ((sme.spec[0] - sme.synth[0]) / sme.uncs[0])[keep]
    np.testing.assert_allclose(sme.fitresults.residuals, expected, rtol=0, atol=1e-8)


def test_bad_pixels_have_no_residual(require_smelib):
    sme = SME_Struct.load(filename)
    sme.vrad_flag = "none"
    sme.cscale_flag = "none"
    bad = np.flatnonzero(np.asarray(sme.mask_line[0]))[10]
    sme.spec[0][bad] = np.nan

    sme = solve(sme, ["teff"])

    assert sme.fitresults.residuals.size == np.sum(sme.mask_line[0])
