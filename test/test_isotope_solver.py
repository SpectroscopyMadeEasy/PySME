"""Isotope fit parameter parsing, checkpoints, window selection and legacy fits."""
from unittest.mock import patch
import json
import logging
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pysme.isotopes import IsotopeMixture
from pysme.linelist.vald import ValdFile
from pysme.synthesize import Synthesizer
from pysme.sme import SME_Structure
from pysme.solve import SME_Solver, solve
from .test_isotope_synthesis import components, model
from . import test_linelist_order
from .conftest import skipif_smelib, skipif_smelib_isotopes

pytestmark = skipif_smelib
Q = "logiso C 12/13"
IR_LINES = Path(__file__).parent / "data/isotopes/ir-reversal.vald"


def test_scalars_and_checkpoint(tmp_path):
    s = SME_Structure()
    s.isotopes = IsotopeMixture()
    s.monh = -0.5
    total = s.abund["O"]
    solver = SME_Solver(str(tmp_path / "run.sme"), restore=True)
    names = ["LOGISO   o 16/17", "logiso O 16/18", "abund O"]
    solver.parameter_names = solver.sanitize_parameter_names(s, names)
    assert solver.parameter_names == ["logiso O 16/17", "logiso O 16/18", "Abund o"]
    s[names[0]], s[names[1]] = 2., 1.
    assert s[names[0]] == pytest.approx(2.)
    assert s[names[1]] == pytest.approx(1.)
    assert sum(s.isotopes.fractions("O").values()) == pytest.approx(1., abs=1e-14)
    assert s.abund["O"] == total
    np.testing.assert_allclose(solver.get_default_values(s)[:2], [2., 1.])
    np.testing.assert_equal(solver.get_bounds(s)[:, :2], [[0, 0], [3, 3]])
    np.testing.assert_equal(solver.get_step_sizes(solver.parameter_names), [0.01]*3)
    s[Q] = 1.5  # Also preserve an element that is held fixed.
    solver.backup(s)
    state = s.isotopes.to_dict()
    s.isotopes = IsotopeMixture()
    s["abund O"] = 5.
    solver.restore_func(s)
    assert s.isotopes.to_dict() == state
    assert s.abund["O"] == total


@pytest.mark.parametrize("names,reason", [
    (["logiso Xx 12/13"], "AGSS09"),
    ([Q, "LOGISO c 12/13"], "Duplicate"),
    ([Q, "logiso C 13/12"], "Mixed pivots"),
    (["logiso C 12/12"], "distinct"),
    (["logiso C 12/14"], "Unknown mass"),
    (["logiso C 12:13"], "Invalid ratio parameter"),
])
def test_invalid(names, reason):
    s = SME_Structure()
    s.isotopes = IsotopeMixture()
    with pytest.raises(ValueError, match=reason):
        SME_Solver().sanitize_parameter_names(s, names)


def test_missing_mixture_and_incompatible_stored_pivot():
    s = SME_Structure()
    s.isotopes = None
    for operation in [lambda: s[Q], lambda: s.__setitem__(Q, 1),
                      lambda: SME_Solver().sanitize_parameter_names(s, [Q])]:
        with pytest.raises(ValueError, match="requires sme.isotopes"):
            operation()
    s.isotopes = IsotopeMixture()
    s.isotopes.set_q("C", 13, 12, -1.)
    with pytest.raises(ValueError, match="Mixed pivots"):
        SME_Solver().sanitize_parameter_names(s, [Q])


def test_preflight_only_in_fit_windows():
    s = model(components())
    s.isotopes = IsotopeMixture()
    s.wave = [np.linspace(6436.5, 6438.2, 171), np.linspace(6438.5, 6440.5, 201)]
    s.spec = [np.ones(171), np.ones(201)]
    s.linelist._lines.loc[:, "gf_basis"] = ["intrinsic", "unknown", "unknown", "intrinsic"]
    # The public solve must refuse both offending lines before calling SMElib.
    with pytest.raises(ValueError) as err:
        solve(s, [Q])
    for text in ["6438.0", "6439.0", "(12)C(14)N", "(13)C(14)N", "reference weight"]:
        assert text in str(err.value)
    with pytest.raises(ValueError) as err:
        solve(s, [Q], segments=[1])
    assert "6439.0" in str(err.value) and "6438.0" not in str(err.value)
    s.mask[1] = np.where(np.asarray(s.wave[1]) > 6439.5, 1, 0)
    with pytest.raises(ValueError, match="No labelled C lines"):
        solve(s, [Q], segments=[1])
    solver = SME_Solver()
    solver.parameter_names = solver.sanitize_parameter_names(s, [Q])
    s.linelist._lines.iloc[1, s.linelist.columns.get_loc("gf_basis")] = "intrinsic"
    solver._validate_ratio_windows(s, [0])


@pytest.mark.parametrize("tag, parameter", [
    ("(12)C(15)N", "logiso N 14/15"),
    ("(12)C(17)O", "logiso O 16/17"),
])
def test_unknown_ir_basis_refuses_fit(tag, parameter):
    lines = ValdFile(IR_LINES)
    selected = lines[lines.isotope_label == tag]
    assert selected.gf_basis.tolist() == ["unknown"]
    s = model(selected, selected.wlcent[0] + np.linspace(-.1, .1, 21))
    s.isotopes = IsotopeMixture()
    s.spec = [np.ones(21)]
    with pytest.raises(ValueError, match="unknown gf basis") as exc:
        solve(s, [parameter])
    assert tag in str(exc.value)


@skipif_smelib_isotopes
def test_kco_warning_in_ratio_solve(caplog):
    lines = ValdFile(IR_LINES)
    lines = lines[lines.gf_basis == "reference_scaled"]
    # Place the five measured transitions on separate pixels of one short test grid.
    centers = np.array([9360., 9360.2, 9360.4, 9360.6, 9360.8])
    lines._lines["wlcent"] = centers
    s = model(lines, np.linspace(9359.9, 9360.9, 101))
    s.isotopes = IsotopeMixture()
    s.vrad_flag = s.cscale_flag = "none"
    Synthesizer().synthesize_spectrum(s)
    assert "KCO rule" not in caplog.text
    s.spec = [np.asarray(s.synth[0]).copy()]
    s.uncs = [np.ones(101)]
    # Exclude 12C18O while retaining both carbon families and the other KCO rows.
    s.mask = [(abs(s.wave[0] - centers[-1]) > .02).astype(int)]

    solve(s, [Q, "logiso O 16/18"])
    records = [r for r in caplog.records if "KCO rule" in r.getMessage()]
    assert len(records) == 1 and records[0].levelno == logging.WARNING
    for detail in ("KCO rule to 2 of the lines", "Kurucz", "DR17 (Li2015)", "9360-24240 A",
                   "0.096 dex for 12C16O (2221", "0.044 dex for 13C16O (2219",
                   "0.041 dex for 12C18O (2255",
                   "can bias a fitted isotope ratio"):
        assert detail in records[0].getMessage()

    caplog.clear()
    solve(s, ["abund C"])
    assert "KCO rule" not in caplog.text
    s.mask = [(s.wave[0] < centers[2] - .05).astype(int)]
    solve(s, [Q])
    assert "KCO rule" not in caplog.text


@pytest.mark.parametrize("declaration", ["override", "unscaled"])
def test_kco_warning_uses_applied_rule(tmp_path, caplog, declaration):
    if declaration == "override":
        lines = ValdFile(IR_LINES, reference_fractions={"(12)C(16)O": .5})
    else:
        path = tmp_path / "unscaled.vald"
        path.write_text(IR_LINES.read_text().replace("were scaled", "were NOT scaled"))
        lines = ValdFile(path)
    main = lines[lines.isotope_label == "(12)C(16)O"]
    s = model(main, main.wlcent[0] + np.linspace(-.1, .1, 21))
    s.isotopes = IsotopeMixture()
    solver = SME_Solver()
    solver.parameter_names = solver.sanitize_parameter_names(s, [Q])
    solver._validate_ratio_windows(s, [0])
    assert "KCO rule" not in caplog.text


def test_missing_requested_isotope_pair():
    s = model(components()[[1]])
    s.linelist._lines.loc[:, ["species", "isotope_label"]] = ["O 1", "(18)O"]
    s.spec = [np.ones_like(s.wave[0])]
    s.isotopes = IsotopeMixture()
    with pytest.raises(ValueError, match="No labelled 16O or 17O"):
        solve(s, ["logiso O 16/17"])


def test_mixture_change_invalidates_prepared_abundance_state(monkeypatch):
    from .test_solver import _DummyProgressBar
    s = model(components())
    s.isotopes = IsotopeMixture()
    solver = SME_Solver()
    solver.parameter_names = ["Abund C"]
    solver._prepare_abundance_synthesis = True
    solver.progressbar_jacobian = _DummyProgressBar()
    options = []
    def synth(s, **kwargs):
        options.append((kwargs["passAtmosphere"], kwargs["passAbund"]))
        return None, s.wave, None
    monkeypatch.setattr(solver.synthesizer, "synthesize_spectrum", synth)
    for ratio in (10, 10, 30, 30):
        s[Q] = np.log10(ratio)
        solver._residuals([9.], s, np.ones(501), np.ones(501), None,
                          segments=[0], isJacobian=True)
    assert options == [(True, False), (False, True)] * 2


def test_legacy_wavelength_fit_same_bytes_with_fixed_mixture():
    make = test_linelist_order.make_sme
    def make_with_mixture(*args, **kwargs):
        sme = make(*args, **kwargs)
        sme.isotopes = IsotopeMixture()
        return sme
    def fit():
        return test_linelist_order.fit_wavelength(5502.5, 5502.47, 5503.5)[1].fitresults.values
    off = fit()
    with patch.object(test_linelist_order, "make_sme", make_with_mixture):
        fixed = fit()
    assert off.dtype == fixed.dtype and off.tobytes() == fixed.tobytes()
    print("LEGACY", off.dtype, off.tobytes().hex(), fixed.tobytes().hex())


def test_near_singular_weighted_jacobian(caplog):
    s = model(components())
    s.isotopes = IsotopeMixture()
    solver = SME_Solver()
    solver.parameter_names = solver.sanitize_parameter_names(s, ["abund C", Q])
    n = len(s.wave[0])
    s.synth = s.spec = [np.ones(n)]
    s.mask, s.uncs = [np.ones(n, int)], [np.ones(n)]
    column = np.linspace(1., 2., n)
    jac = np.column_stack([column, column + 1e-10*np.sin(np.arange(n))])
    result = SimpleNamespace(jac=jac, x=np.array([9., 1.]), grad=np.zeros(2),
                             fun=np.zeros(n), active_mask=np.zeros(2, int))
    solver.update_fitresults(s, result, [0], solver.get_bounds(s), [0.01, 0.01])
    assert s.fitresults.jacobian_condition > 1e8
    assert "near-singular Jacobian" in s.fitresults.ratio_flags[Q]
    assert "near-singular" in caplog.text
    assert np.isnan(s.fitresults.isotope_ratio(Q)[1])
    assert np.isnan(s.fitresults.isotope_ratio(Q, formal=True)[1])
    assert np.isnan(s.fitresults.uncertainties).all()
    print("SINGULAR", s.fitresults.jacobian_condition)


@pytest.mark.parametrize("missing_logg", [False, True])
def test_independent_archive_checkpoint(tmp_path, missing_logg):
    # Written by df45df7's SME_Solver.backup; its restore_func supplied these
    # expected values in work07/archive-restore-oracle.log.
    archival = Path(__file__).parent / "data/isotopes/df45df7_iter.json"
    (tmp_path / "star_iter.json").write_bytes(archival.read_bytes())
    s = SME_Structure()
    s.teff, s.monh, s["Abund c"], s.logg = 5100., 0., 7., 2.125
    solver = SME_Solver(str(tmp_path / "star.sme"), restore=True)
    solver.parameter_names = ["teff", "monh", "Abund c"] + (["logg"] if missing_logg else [])
    solver.restore_func(s)
    assert solver.iteration == 0
    expected = [4765., -0.75, 8.625] + ([2.125] if missing_logg else [])
    np.testing.assert_array_equal(solver.get_default_values(s), expected)
    assert s.abund["C"] == 7.875


@pytest.mark.parametrize("contents", ["{broken", "", "{}", "[]", '{"10": null}',
                                      '{"10":{"teff":4200,"Abund c":[]}}', None])
@pytest.mark.parametrize("with_ratio", [False, True])
def test_ignores_unusable_checkpoint(tmp_path, contents, with_ratio, caplog):
    s = SME_Structure()
    s.isotopes = IsotopeMixture() if with_ratio else None
    solver = SME_Solver(str(tmp_path / "star.sme"), restore=True)
    solver.parameter_names = ["teff", "Abund c"] + ([Q] if with_ratio else [])
    path = tmp_path / "star_iter.json"
    if contents is None:
        path.mkdir()  # deterministic unreadable-as-a-file case
    else:
        path.write_text(contents)
    previous = solver.get_default_values(s)
    mixture = s.isotopes
    solver.restore_func(s)
    assert "Ignoring backup" in caplog.text
    np.testing.assert_array_equal(solver.get_default_values(s), previous)
    assert s.isotopes is mixture and solver.iteration == 0
    solver.backup(s)  # a later evaluation can still checkpoint its own values
    if path.is_file():
        s.teff += 200
        solver.restore_func(s)
        np.testing.assert_array_equal(solver.get_default_values(s), previous)


def test_flat_checkpoint_restores_available_parameters(tmp_path):
    s = SME_Structure()
    s.logg = 2.125
    solver = SME_Solver(str(tmp_path / "star.sme"), restore=True)
    solver.parameter_names = ["teff", "logg", "Abund c"]
    (tmp_path / "star_iter.json").write_text('{"teff": 4765, "abund C": 8.625}')
    solver.restore_func(s)
    np.testing.assert_array_equal(solver.get_default_values(s), [4765., 2.125, 8.625])


def test_incompatible_mixture_is_ignored_as_a_unit(tmp_path, caplog):
    s = SME_Structure()
    s.isotopes = IsotopeMixture()
    s[Q], s.teff = 1.5, 4500.
    other = IsotopeMixture()
    other.set_q("C", 13, 12, -1.)
    solver = SME_Solver(str(tmp_path / "star.sme"), restore=True)
    solver.parameter_names = ["teff", Q]
    (tmp_path / "star_iter.json").write_text(json.dumps(
        {"42": {"isotopes": other.to_dict(), Q: 1., "teff": 5000.}}))
    solver.restore_func(s)
    assert "Ignoring backup" in caplog.text and solver.iteration == 0
    assert s.teff == 4500. and s[Q] == pytest.approx(1.5)


@pytest.mark.parametrize("ratio", [False, True])
@pytest.mark.parametrize("fallback", [False, True])
def test_uncertainty_convention_for_poor_fit(ratio, fallback, monkeypatch, caplog):
    s = model(components())
    s.isotopes = IsotopeMixture() if ratio else None
    solver = SME_Solver()
    names = ["abund C", Q if ratio else "vmic"]
    solver.parameter_names = solver.sanitize_parameter_names(s, names)
    n = len(s.wave[0])
    t = np.linspace(-1., 1., n)
    jac = np.column_stack([np.ones(n), t])
    # Set reduced chi-square to nine so scaled and formal errors differ by three.
    resid = t * (3. * np.sqrt(n-2) / np.linalg.norm(t))
    s.spec, s.synth, s.uncs, s.mask = [resid], [np.zeros(n)], [np.ones(n)], [np.ones(n, int)]
    result = SimpleNamespace(jac=jac, x=np.array([9., 1.]), grad=np.zeros(2),
                             fun=resid, active_mask=np.zeros(2, int))
    empirical = solver.estimate_uncertainties(resid, jac)
    if fallback:
        def fail(*args):
            raise ValueError("estimation unavailable")
        monkeypatch.setattr(solver, "estimate_uncertainties", fail)
    solver.update_fitresults(s, result, [0], solver.get_bounds(s), [0.01, 0.01])
    fit = s.fitresults
    assert fit.chisq == pytest.approx(9.)
    np.testing.assert_allclose(fit.formal_uncertainties, np.sqrt(np.diag(fit.covariance)))
    np.testing.assert_allclose(fit.fit_uncertainties, 3 * fit.formal_uncertainties)
    np.testing.assert_allclose(fit.uncertainties, fit.fit_uncertainties if fallback else empirical)
    if fallback:
        assert "using fit uncertainties instead" in caplog.text
    if ratio:
        assert fit.isotope_ratio(Q)[1] == pytest.approx(3 * fit.isotope_ratio(Q, formal=True)[1])
