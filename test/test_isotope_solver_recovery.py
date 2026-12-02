"""Noise-free recovery on original VALD CN transitions and fixed MARCS giant structures."""
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pytest
from scipy.integrate import trapezoid

from pysme.atmosphere.interpolation import AtmosphereInterpolator
from pysme.atmosphere.savfile import SavFile
from pysme.isotopes import IsotopeMixture
from pysme.large_file_storage import setup_atmo
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure
from pysme.solve import solve
from pysme.synthesize import Synthesizer

from .conftest import skipif_smelib_isotopes

pytestmark = skipif_smelib_isotopes
CENTERS = [5000.36053, 5001.46343, 5001.84368, 5003.44237, 5003.77184]
PARAMS = ["abund C", "logiso C 12/13"]
CARBON, NITROGEN = 9.0, 8.7
PIXEL_SIGMA = 1e-5


@pytest.fixture(scope="module")
def cn_lines():
    lines = ValdFile(Path(__file__).with_name("extract_all.lin"))
    selected = lines[(lines.species == "CN 1") & np.isin(lines.wlcent, CENTERS)]
    assert len(selected) == len(CENTERS)
    assert set(selected.gf_basis) == {"reference_scaled"}
    return selected


@pytest.fixture(scope="module")
def atmospheres():
    local = Path.home() / ".sme/atmospheres/marcs2012.sav"
    if not local.is_file():
        try:
            local = setup_atmo().get("marcs2012.sav")
        except FileNotFoundError:
            pytest.skip("marcs2012.sav required for giant recovery")
    grid = SavFile(str(local), source="marcs2012.sav")
    interp = AtmosphereInterpolator()
    models = {}
    for teff in (4000, 4500, 5000):
        model = interp.interp_atmo_grid(grid, teff, 1.5, 0.)
        model.method = "embedded"
        models[teff] = model
    return models


def make_giant(atmo, lines, ratio):
    s = SME_Structure()
    s.atmo = atmo
    s.teff, s.logg, s.monh = atmo.teff, atmo.logg, 0.
    s.vmic, s.vmac, s.vsini = 2., 0., 0.
    s.linelist = lines[:]
    wave = np.linspace(5000.1, 5004.05, 791)
    s.wave = [wave]
    s.wint = [wave.copy()]
    s.line_select_method = "internal"
    s.vrad_flag, s.cscale_flag = "none", "none"
    s.accrt = 1e-10
    s.isotopes = IsotopeMixture()
    s.isotopes.set_ratios("C", pivot=12, ratios={13: ratio})
    s["abund C"], s["abund N"] = CARBON, NITROGEN
    return s


def observe(s):
    Synthesizer().synthesize_spectrum(s)
    data = np.asarray(s.synth[0]).copy()
    s.spec = [data]
    s.uncs = [np.full_like(data, PIXEL_SIGMA)]
    s.mask = [np.ones(data.size, dtype=int)]
    return data


@pytest.mark.parametrize("teff", [4000, 4500, 5000])
@pytest.mark.parametrize("ratio", [3, 10, 30, 90])
def test_recover(teff, ratio, cn_lines, atmospheres):
    truth = make_giant(atmospheres[teff], cn_lines, ratio)
    data = observe(truth)
    q_true = np.log10(ratio)
    solutions = []
    for h in (0.01, 0.005):
        s = make_giant(atmospheres[teff], cn_lines, 1)
        s["abund C"] = CARBON - 0.15
        s[PARAMS[1]] = q_true + 0.30
        s.spec, s.uncs, s.mask = [data.copy()], truth.uncs, truth.mask
        start = perf_counter()
        solve(s, PARAMS, step_sizes=[0.01, h])
        elapsed = perf_counter() - start
        a, q = s.fitresults.values
        solutions.append(q)
        wave = np.asarray(s.wave[0])
        residual = np.asarray(s.synth[0]) - data
        windows = [abs(wave - center) <= 0.14 for center in CENTERS]
        fit = s.fitresults
        sigma_r = fit.isotope_ratio(PARAMS[1])[1]
        formal_sigma_r = fit.isotope_ratio(PARAMS[1], formal=True)[1]
        np.testing.assert_allclose(fit.fit_uncertainties, fit.formal_uncertainties * np.sqrt(fit.chisq))
        assert formal_sigma_r > 0
        measurements = dict(teff=teff, ratio=ratio, h=h, A=a, q=q, q_true=q_true,
                            reduced_chisq=fit.chisq, sigma_q_fit=fit.fit_uncertainties[1],
                            sigma_q_formal=fit.formal_uncertainties[1],
                            sigma_R_fit=sigma_r, sigma_R_formal=formal_sigma_r,
                            condition=s.fitresults.jacobian_condition, seconds=elapsed,
                            iterations=s.fitresults.iterations, geometry=s.atmo.geom,
                            depths=[float(np.max(1-data[w])) for w in windows],
                            ew_mA=[float(1000*trapezoid(1-data[w], wave[w])) for w in windows],
                            max_residual=[float(np.max(abs(residual[w]))) for w in windows])
        print("RECOVERY", json.dumps(measurements), flush=True)
        assert not s.fitresults.ratio_flags[PARAMS[1]]
        assert s[PARAMS[1]] == pytest.approx(q, abs=1e-12)
        assert abs(a - CARBON) <= 0.01 and abs(q - q_true) <= 0.01
    assert abs(solutions[0] - solutions[1]) <= 0.003
    assert abs(solutions[1] - q_true) <= 0.003


@pytest.mark.parametrize("fixed_grid", [True, False])
def test_derivative_steps_and_column_order(cn_lines, atmospheres, monkeypatch, fixed_grid):
    from pysme.sme_synth import SME_DLL
    s = make_giant(atmospheres[4500], cn_lines, 10.)
    if not fixed_grid:
        s.wint = None
    data = observe(s)
    wave = np.asarray(s.wave[0])
    columns = {}
    # Observe real native calls. Both Jacobian orderings must use the full model
    # and abundance/EOS update, including when only the isotope table is sent.
    model_inputs, eos_calls, installs, warm = [], [], [], []
    def trace(method, calls, inspect):
        original = getattr(SME_DLL, method)
        def record(self, *args, **kwargs):
            calls.append(inspect(args))
            return original(self, *args, **kwargs)
        monkeypatch.setattr(SME_DLL, method, record)
    trace("SetIsotopologues", installs, lambda a: a[1] is None)
    trace("InputModel", model_inputs, lambda a: a[0])
    trace("Ionization", eos_calls, lambda a: a[0])
    trace("SetEosWarmStartMode", warm, lambda a: a[0])
    cases = [(0.01, False), (0.01, True)]
    if fixed_grid:
        cases.extend([(0.005, False), (0.02, False)])
    for h, reverse in cases:
        trial = make_giant(atmospheres[4500], cn_lines, 10.)
        if not fixed_grid:
            trial.wint = None
        trial.spec, trial.uncs, trial.mask = [data.copy()], s.uncs, s.mask
        names = PARAMS[::-1] if reverse else PARAMS
        steps = [h if name == PARAMS[1] else 0.01 for name in names]
        nmodels, neos = len(model_inputs), len(eos_calls)
        solve(trial, names, step_sizes=steps)
        # One residual, two perturbations and the final refresh, all cold EOS.
        assert trial.fitresults.iterations == 1
        assert len(model_inputs) - nmodels == len(eos_calls) - neos == 4
        jac = trial.fitresults.derivative[:, ::-1] if reverse else trial.fitresults.derivative
        if reverse:
            np.testing.assert_array_equal(columns[h], jac)
            print("ORDER", fixed_grid, np.max(abs(columns[h] - jac)),
                  trial.fitresults.jacobian_condition)
        else:
            columns[h] = jac.copy()
    assert any(installs) and not any(warm)
    if fixed_grid:
        for center in CENTERS:
            window = abs(wave - center) <= 0.14
            ref = columns[0.005][window, 1] * PIXEL_SIGMA
            peak = np.max(abs(ref))
            core = abs(ref) >= 0.01 * peak
            for h in (0.01, 0.02):
                delta = columns[h][window, 1] * PIXEL_SIGMA - ref
                relative = np.max(abs(delta)) / peak
                pointwise = np.max(abs(delta[core] / ref[core]))
                print("DERIVATIVE", json.dumps(dict(center=center, h=h, peak=peak,
                      max_relative=relative, pointwise=pointwise)), flush=True)
                # A two-point forward difference has first-order truncation error.
                assert relative < 0.025 and pointwise < 0.025


def test_single_family(cn_lines, atmospheres, caplog):
    rare = cn_lines[cn_lines.isotope_label == "(13)C(14)N"]
    s = make_giant(atmospheres[4500], rare, 10.)
    observe(s)
    solve(s, PARAMS)
    assert "may be degenerate" in caplog.text
    assert "single isotope family" in s.fitresults.ratio_flags[PARAMS[1]]
    for errors in (s.fitresults.uncertainties, s.fitresults.fit_uncertainties, s.fitresults.formal_uncertainties):
        assert np.isnan(errors).all()
    print("DEGENERATE (formal errors)", s.fitresults.jacobian_condition,
          s.fitresults.isotope_ratio(PARAMS[1], formal=True))


def test_bound_and_written_fitresults(cn_lines, atmospheres, tmp_path):
    s = make_giant(atmospheres[4500], cn_lines, 3.)
    observe(s)
    s[PARAMS[1]] = 1.1
    # Inject q=0.477 below the user-specified lower bound. A feasible solution
    # constrained to q=1 cannot legitimately have a symmetric ratio error.
    filename = str(tmp_path / "bounded.sme")
    solve(s, [PARAMS[1]], bounds=([1.], [2.]), filename=filename)
    loaded = SME_Structure.load(filename)
    for obj in [s, loaded]:
        fit = obj.fitresults
        assert obj[PARAMS[1]] == pytest.approx(1., abs=1e-6)
        assert "at bound" in fit.ratio_flags[PARAMS[1]]
        assert np.isnan(fit.isotope_ratio(PARAMS[1])[1])
        assert np.isnan(fit.isotope_ratio(PARAMS[1], formal=True)[1])
        assert np.isnan(fit.uncertainties[0])
        assert np.isnan(fit.isotope_ratio(PARAMS[1])[2])  # no abundance was fitted
        assert fit.jacobian_condition == pytest.approx(1.)
    print("BOUND", s[PARAMS[1]], s.fitresults.ratio_flags)


def test_successful_restart_and_linear_errors(cn_lines, atmospheres, tmp_path):
    from pysme.solve import SME_Solver
    s = make_giant(atmospheres[4500], cn_lines, 10.)
    observe(s)
    path = str(tmp_path / "fit.sme")
    solve(s, PARAMS, filename=path)
    saved = SME_Structure.load(path)
    fit = saved.fitresults
    ratio, sigma_r, corr = fit.isotope_ratio(PARAMS[1], formal=True)
    assert ratio == pytest.approx(10.)
    assert sigma_r == pytest.approx(np.log(10.) * ratio * np.sqrt(fit.covariance[1, 1]))
    assert corr == pytest.approx(fit.covariance[0, 1] / np.sqrt(np.prod(np.diag(fit.covariance))))
    assert fit.formal_uncertainties[1] == pytest.approx(np.sqrt(fit.covariance[1, 1]))
    assert fit.isotope_ratio(PARAMS[1])[1] == pytest.approx(sigma_r * np.sqrt(fit.chisq))
    s[PARAMS[1]], s["abund C"] = 1.7, 8.3
    solver = SME_Solver(path, restore=True)
    start = solver.iteration
    solver.solve(s, PARAMS)
    assert solver.iteration == start + saved.fitresults.iterations + 1
    np.testing.assert_array_equal(s.fitresults.values, saved.fitresults.values)


@pytest.mark.parametrize("formula,partner", [("CN", "(14)N"), ("CH", "(1)H"), ("CO", "(16)O")])
def test_constructed_molecular_windows(formula, partner, atmospheres):
    """Controlled plumbing cases for total C I plus main/rare molecular components."""
    import pandas as pd
    from pysme.linelist.linelist import LineList
    frame = pd.DataFrame(dict(
        species=["C 1", formula + " 1", formula + " 1"],
        wlcent=[5000.5, 5001.5, 5003.5], excit=[7.5, 1.5, 1.5],
        gflog=[-1.5, -2.5, -2.5], gamrad=7., gamqst=-6., gamvw=-7.5,
        atom_number=[6., 0., 0.], ionization=1., gf_basis="intrinsic",
        isotope_label=["", "(12)C"+partner, "(13)C"+partner]))
    lines = LineList(frame, lineformat="short", medium="vac")
    s = make_giant(atmospheres[4500], lines, 10.)
    observe(s)
    s["abund C"], s[PARAMS[1]] = 9.15, 0.7
    start = perf_counter()
    solve(s, PARAMS)
    a, q = s.fitresults.values
    print("CONSTRUCTED", json.dumps(dict(formula=formula, A=a, q=q,
          condition=s.fitresults.jacobian_condition, iterations=s.fitresults.iterations,
          seconds=perf_counter()-start)), flush=True)
    assert abs(a - CARBON) <= 0.01 and abs(q - 1.) <= 0.01
