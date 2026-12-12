# -*- coding: utf-8 -*-
import logging
import warnings
from os.path import dirname

import numpy as np
import pytest

from pysme.abund import Abund
from pysme.sme import SME_Structure as SME_Struct
from pysme.solve import SME_Solver, solve

cwd = dirname(__file__)
filename = "{}/testcase1.inp".format(cwd)


class _DummyProgressBar:
    def __init__(self):
        self.total = 0

    def update(self, *_args, **_kwargs):
        return None


def _make_free_abundance_sme():
    sme = SME_Struct()
    sme.monh = -1.196
    sme.abund = Abund(monh=sme.monh, pattern="asplund2021")

    effective_ti = 3.909
    pattern_ti = effective_ti - sme.monh
    sme["Abund Ti"] = pattern_ti

    assert sme.abund["Ti"] == pytest.approx(effective_ti)
    assert sme.abund.get_pattern(type="H=12")["Ti"] == pytest.approx(pattern_ti)

    return sme, pattern_ti, effective_ti


@pytest.mark.parametrize("monh", [-2.0, 0.0, 0.3])
@pytest.mark.parametrize("fe", [0.0, 0.2])
def test_nlte_abundance_bounds_are_the_grid_range(monkeypatch, monh, fe):
    """A free NLTE abundance can take the [X/Fe] values of its grid, at any [M/H]"""
    sme = SME_Struct()
    sme.teff, sme.logg, sme.monh = 5000, 2.5, monh
    sme.atmo.method = "embedded"
    sme.abund = Abund(monh=monh, pattern="solar")
    sme.abund.xm["Fe"] = fe
    sme.nlte.set_nlte("Na", "na.grd")
    sme.nlte.set_nlte("Fe", "fe.grd")
    axes = {"na.grd": [-2.0, 0.0, 2.0], "fe.grd": [0.0]}
    monkeypatch.setattr("pysme.solve.DirectAccessFile", lambda name: {"abund": np.array(axes[name])})
    solver = SME_Solver()
    solver.parameter_names = ["abund Na", "abund Fe"]
    monkeypatch.setattr(solver.lfs_nlte, "get", lambda name: name)

    low, high = solver.get_bounds(sme)
    bounds = np.column_stack((low, high))  # one row per parameter

    for value, xfe in zip(bounds[0], (-2.0, 2.0)):
        sme["abund Na"] = value
        assert sme.abund.get_xm("Na") - sme.abund.get_xm("Fe") == pytest.approx(xfe, abs=1e-6)
    # The Fe grid has a single value, which does not limit the Fe abundance
    assert bounds[1] == pytest.approx(Abund.solar()["Fe"] + np.array([-1, 1]))


def test_simple():
    sme = SME_Struct.load(filename)
    sme2 = solve(sme, ["teff"])

    assert sme2.synth is not None
    assert sme2.fitresults is not None
    assert sme2.fitresults.covariance is not None
    assert isinstance(sme2.fitresults.covariance, np.ndarray)
    assert np.all(sme2.fitresults.covariance != 0)

    assert isinstance(sme2.fitresults.uncertainties, np.ndarray)
    assert len(sme2.fitresults.uncertainties) == 1
    assert sme2.fitresults.parameters[0] == "teff"
    assert sme2.fitresults.uncertainties[0] != 0

    assert np.array_equal(sme2.fitresults.covariance.shape, [1, 1])
    assert sme2.fitresults.covariance.ndim == 2

    assert sme2.fitresults.chisq is not None
    assert sme2.fitresults.chisq != 0


def test_solve_requires_wave():
    sme = SME_Struct()
    sme.spec = [np.ones(10)]
    with pytest.raises(ValueError, match="wavelength grid"):
        solve(sme, ["teff"])


def test_solve_requires_spec():
    sme = SME_Struct()
    sme.wave = [np.linspace(5000.0, 5001.0, 10)]
    with pytest.raises(ValueError, match="observed spectrum"):
        solve(sme, ["teff"])


@pytest.mark.parametrize("field_name", ["uncs", "mask"])
def test_solve_rejects_mismatched_segment_length(field_name):
    sme = SME_Struct.load(filename)
    bad = np.ones(max(1, len(sme.wave[0]) - 1))
    if field_name == "mask":
        bad = bad.astype(int)
    setattr(sme, field_name, [bad])

    with pytest.raises(ValueError, match=field_name):
        solve(sme, ["teff"])


def test_solver_default_free_abundance_uses_pattern_scale():
    sme, pattern_ti, effective_ti = _make_free_abundance_sme()
    solver = SME_Solver()
    solver.parameter_names = ["Abund Ti"]

    p0 = solver.get_default_values(sme)

    assert p0[0] == pytest.approx(pattern_ti)
    assert p0[0] != pytest.approx(effective_ti)


def test_solver_residuals_keep_effective_abundance_at_initial_guess(monkeypatch):
    sme, _pattern_ti, effective_ti = _make_free_abundance_sme()
    solver = SME_Solver()
    solver.parameter_names = ["Abund Ti"]
    solver.progressbar = _DummyProgressBar()
    solver.progressbar_jacobian = _DummyProgressBar()

    captured = {}

    def fake_synthesize_spectrum(local_sme, **_kwargs):
        captured["effective_ti"] = local_sme.abund["Ti"]
        raise RuntimeError("stop after assignment")

    monkeypatch.setattr(solver.synthesizer, "synthesize_spectrum", fake_synthesize_spectrum)

    p0 = solver.get_default_values(sme)
    with pytest.raises(RuntimeError, match="stop after assignment"):
        solver._residuals(
            p0,
            sme,
            spec=np.array([[0.0]]),
            uncs=np.array([[1.0]]),
            mask=np.array([True]),
            segments=[0],
        )

    assert captured["effective_ti"] == pytest.approx(effective_ti)


def test_solver_backup_restore_preserves_effective_abundance(tmp_path):
    sme, _pattern_ti, effective_ti = _make_free_abundance_sme()
    solver = SME_Solver(filename=str(tmp_path / "solver_state.sme"), restore=True)
    solver.parameter_names = ["Abund Ti"]

    solver.backup(sme)

    sme["Abund Ti"] = 0.0
    assert sme.abund["Ti"] != pytest.approx(effective_ti)

    restored = solver.restore_func(sme)

    assert restored.abund["Ti"] == pytest.approx(effective_ti)


def test_solver_derived_abundance_uses_effective_scale_for_capitalized_key(monkeypatch):
    sme, _pattern_ti, _effective_ti = _make_free_abundance_sme()
    solver = SME_Solver()
    solver.parameter_names = ["monh"]
    solver.derived_param = {"Abund Ti": lambda s: 4.25}
    solver.progressbar = _DummyProgressBar()
    solver.progressbar_jacobian = _DummyProgressBar()

    captured = {}

    def fake_synthesize_spectrum(local_sme, **_kwargs):
        captured["effective_ti"] = local_sme.abund["Ti"]
        captured["pattern_ti"] = local_sme.abund.pattern["Ti"]
        raise RuntimeError("stop after assignment")

    monkeypatch.setattr(solver.synthesizer, "synthesize_spectrum", fake_synthesize_spectrum)

    with pytest.raises(RuntimeError, match="stop after assignment"):
        solver._residuals(
            np.array([sme.monh]),
            sme,
            spec=np.array([[0.0]]),
            uncs=np.array([[1.0]]),
            mask=np.array([True]),
            segments=[0],
        )

    assert captured["effective_ti"] == pytest.approx(4.25)
    assert captured["pattern_ti"] == pytest.approx(4.25 - sme.monh)


@pytest.mark.parametrize("element, target", [("Ca", 4.50), ("He", 10.93)])
def test_solver_derived_abundance_is_the_final_abundance(
    monkeypatch, caplog, tmp_path, element, target
):
    """derived_param returns A(X): He is not shifted by [M/H], Ca is."""
    sme = SME_Struct()
    sme.monh = -2.0
    sme.abund = Abund(monh=sme.monh, pattern="asplund2021")
    solver = SME_Solver()
    solver.parameter_names = ["monh"]
    solver.derived_param = {f"abund {element}": lambda s: target}
    solver.progressbar = _DummyProgressBar()
    solver.progressbar_jacobian = _DummyProgressBar()

    captured = {}

    def fake_synthesize_spectrum(local_sme, **_kwargs):
        captured["A"] = local_sme.abund.get_A(element)
        raise RuntimeError("stop after assignment")

    monkeypatch.setattr(
        solver.synthesizer, "synthesize_spectrum", fake_synthesize_spectrum
    )

    with caplog.at_level(logging.INFO, logger="pysme.solve"):
        with warnings.catch_warnings():
            # PySME's own code must not use the ambiguous abundance setter.
            warnings.filterwarnings("error", message="Direct abundance assignment")
            with pytest.raises(RuntimeError, match="stop after assignment"):
                solver._residuals(
                    np.array([sme.monh]),
                    sme,
                    spec=np.array([[0.0]]),
                    uncs=np.array([[1.0]]),
                    mask=np.array([True]),
                    segments=[0],
                )

    assert captured["A"] == pytest.approx(target)
    assert f"abund {element}(derived)={target:.4f}" in caplog.text

    path = str(tmp_path / "derived.sme")
    sme.save(path)
    assert SME_Struct.load(path).abund.get_A(element) == pytest.approx(target)


def test_prepared_synthesis_is_limited_to_stable_abundance_only_state():
    sme, _, _ = _make_free_abundance_sme()
    solver = SME_Solver()
    solver.parameter_names = ["Abund Ti"]

    assert solver._can_prepare_abundance_synthesis(
        sme, linelist_mode="all", cdr_create=False
    )

    sme.line_select_method = "cdr"
    assert not solver._can_prepare_abundance_synthesis(
        sme, linelist_mode="all", cdr_create=False
    )
    sme.line_select_method = "almax"

    solver.parameter_names = ["Abund Ti", "teff"]
    assert not solver._can_prepare_abundance_synthesis(
        sme, linelist_mode="all", cdr_create=False
    )

    solver.parameter_names = ["Abund Ti"]
    sme.line_select_recompute = "always"
    assert not solver._can_prepare_abundance_synthesis(
        sme, linelist_mode="all", cdr_create=False
    )


def test_abundance_residual_reuses_prepared_linelist_and_model(monkeypatch):
    sme, pattern_ti, _ = _make_free_abundance_sme()
    sme.wave = [np.array([5000.0])]
    solver = SME_Solver()
    solver.parameter_names = ["Abund Ti"]
    solver.progressbar = _DummyProgressBar()
    solver.progressbar_jacobian = _DummyProgressBar()
    solver._prepare_abundance_synthesis = True
    calls = []

    def fake_synthesize_spectrum(_sme, **kwargs):
        calls.append(kwargs)
        values = np.array([[1.0]])
        return values, values, values

    monkeypatch.setattr(
        solver.synthesizer, "synthesize_spectrum", fake_synthesize_spectrum
    )

    for _ in range(2):
        residual = solver._residuals(
            np.array([pattern_ti]),
            sme,
            spec=np.array([1.0]),
            uncs=np.array([1.0]),
            mask=np.array([True]),
            segments=[0],
            isJacobian=True,
        )
        assert np.array_equal(residual, [0.0])

    assert calls[0]["passLineList"] is True
    assert calls[0]["passAtmosphere"] is True
    assert calls[0]["passAbund"] is False
    assert calls[1]["passLineList"] is False
    assert calls[1]["passAtmosphere"] is False
    assert calls[1]["passAbund"] is True
