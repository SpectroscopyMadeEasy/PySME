# -*- coding: utf-8 -*-
"""The abundance scales of the solver, and the retired forms sme.abund["X"] and sme["abund X"]."""
import json
import warnings
from os.path import dirname

import numpy as np
import pytest

from pysme.abund import Abund
from pysme.sme import Fitresults
from pysme.sme import SME_Structure as SME_Struct
from pysme.solve import SME_Solver, solve
from pysme.synthesize import synthesize_spectrum

filename = "{}/testcase1.inp".format(dirname(__file__))


def _metal_poor():
    sme = SME_Struct()
    sme.abund = Abund(monh=-2.0, pattern="solar")
    return sme


@pytest.mark.parametrize(
    "old_form",
    [
        lambda sme: sme.abund["Na"],
        lambda sme: sme.abund.__setitem__("Na", 6.0),
        lambda sme: sme["abund Na"],
        lambda sme: sme.__setitem__("abund Na", 6.0),
    ],
    ids=["read abund[X]", "set abund[X]", "read sme[abund X]", "set sme[abund X]"],
)
def test_old_forms_warn_once_at_the_caller(old_form):
    sme = _metal_poor()
    with pytest.warns(FutureWarning, match="deprecated since PySME 1.4.0") as record:
        old_form(sme)
    assert len(record) == 1
    assert record[0].filename == __file__


def test_old_forms_still_work():
    sme = _metal_poor()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        assert sme["abund Na"] == pytest.approx(sme.abund.A["Na"])
        sme["abund Na"] = 6.0
    # Writing sets the pattern, without [M/H]
    assert sme.abund.pattern["Na"] == pytest.approx(6.0)
    assert sme.abund.A["Na"] == pytest.approx(4.0)


def test_named_forms_do_not_warn():
    sme = _metal_poor()
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        for view in (sme.abund.A, sme.abund.xh, sme.abund.xm, sme.abund.pattern):
            view["Na"] = view["Na"]


@pytest.mark.parametrize("monh", [-2.0, 0.0, 0.3])
def test_fit_recovers_the_abundance(require_smelib, monh):
    """Synthesize with a known Fe abundance, then fit it"""
    sme = SME_Struct.load(filename)
    sme.monh = monh
    sme.vrad_flag = sme.cscale_flag = "none"
    sme.abund.xm["Fe"] = 0.2
    truth = sme.abund.A["Fe"]
    sme = synthesize_spectrum(sme)
    flux = np.array(sme.synth[0])
    sme.spec = [flux]
    sme.uncs = [np.full(flux.size, 0.002)]

    sme.abund.xm["Fe"] = 0.0  # starting value
    sme = solve(sme, ["abund Fe"])

    # abundances holds A(X), values holds the pattern without [M/H]
    assert sme.fitresults.abundances == {"Fe": pytest.approx(truth, abs=0.01)}
    assert sme.fitresults.abundances["Fe"] == sme.abund.A["Fe"]
    assert sme.fitresults.values[0] == pytest.approx(truth - monh, abs=0.01)


def test_derived_abundances_are_listed_too(require_smelib):
    sme = SME_Struct.load(filename)
    sme.vrad_flag = sme.cscale_flag = "none"

    sme = solve(sme, ["teff"], derived_param={"abund Ni": lambda s: s.teff / 1000})

    assert sme.fitresults.abundances == {"Ni": sme.abund.A["Ni"]}


def test_fitted_abundances_are_saved(tmp_path):
    sme = SME_Struct()
    sme.fitresults.abundances = {"Na": 3.67}
    path = str(tmp_path / "abundances.sme")
    sme.save(path)
    assert SME_Struct.load(path).fitresults.abundances == {"Na": 3.67}


def test_an_unknown_element_raises_without_a_warning():
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        with pytest.raises(KeyError):
            _metal_poor().abund["Xx"]


@pytest.mark.parametrize("name", ["abund Fe typo", "abund"])
def test_a_misspelt_abundance_name_is_refused(require_smelib, name):
    with pytest.raises(ValueError, match="abundance parameter name"):
        solve(SME_Struct.load(filename), [name])


def test_restart_from_a_flat_backup(require_smelib, tmp_path, monkeypatch):
    """restore=True with a file of {name: value}; the old form must not be used"""
    (tmp_path / "fit_iter.json").write_text(json.dumps({"abund Fe": 7.65}))
    start = []

    class Stop(Exception):
        pass

    def first_call(self, param, *args, **kwargs):
        start.append(float(param[0]))
        raise Stop

    monkeypatch.setattr(SME_Solver, "_residuals", first_call)
    with warnings.catch_warnings():
        warnings.simplefilter("error", FutureWarning)
        with pytest.raises(Stop):
            solve(SME_Struct.load(filename), ["abund Fe"], filename=str(tmp_path / "fit.sme"), restore=True)

    assert start == [pytest.approx(7.65)]


def test_fitresults_pickled_without_the_field():
    results = Fitresults()
    del results.__dict__["_abundances"]  # as unpickled from PySME 1.3

    assert results.abundances is None
    str(results)
