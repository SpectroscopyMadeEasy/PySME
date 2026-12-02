"""Cross-version checks for ordinary solver checkpoints and fitted SME files."""
import json
import os
from pathlib import Path
import subprocess
from unittest.mock import patch

import numpy as np
import pytest

from pysme.sme import SME_Structure
from pysme.solve import SME_Solver
from .conftest import skipif_smelib
from .test_linelist_order import fit_wavelength, make_sme

pytestmark = skipif_smelib
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "test/data/isotopes"
ARCHIVE_LAUNCHER = ROOT / ".iso-home/run"
requires_archive = pytest.mark.skipif(
    not os.environ.get("PYSME_ISOTOPE_ORACLE") or not ARCHIVE_LAUNCHER.is_file(),
    reason="requires the independent df45df7 build and archive-mode launcher",
)
FIT_FIELDS = ("parameters", "values", "iterations", "chisq", "fit_uncertainties",
              "uncertainties", "covariance", "gradient", "derivative", "residuals")


def _archive(action, directory):
    program = """
import os, sys
from pathlib import Path
import pysme
from pysme.smelib import _smelib
oracle = Path(os.environ["PYSME_ISOTOPE_ORACLE"]).resolve()
assert Path(pysme.__file__).resolve().is_relative_to(oracle / "baseline/src")
assert Path(_smelib.__file__).resolve().is_relative_to(oracle / "baseline-native")
sys.path.insert(0, sys.argv[1])
from test import test_isotope_solver_compatibility as checks
getattr(checks, sys.argv[2])(Path(sys.argv[3]))
"""
    subprocess.run([str(ARCHIVE_LAUNCHER), "-c", program, str(ROOT), action, str(directory)],
                   env={**os.environ, "PYSME_ISO_ARCHIVE": "df45df7"}, check=True)


def _assert_ordinary(sme):
    assert getattr(sme, "isotopes", None) is None
    assert not any(col.startswith(("isotope", "gf_basis", "gf_ref")) for col in sme.linelist.columns)
    assert list(sme.fitresults.parameters) == ["linelist 0 wlcent"]
    assert sme.fitresults.iterations > 0


def _fit_and_write(directory, version):
    _, sme, _ = fit_wavelength(5502.5, 5502.47, 5503.5)
    _assert_ordinary(sme)
    fields = {key: getattr(sme.fitresults, key) for key in FIT_FIELDS}
    path = str(directory / f"{version}.sme")
    sme.save(path)
    own_read = SME_Structure.load(path)
    # The existing JSON line table rounds wavelengths. Compare the readers
    # exactly on that table and compare fitresults directly to the live fit.
    if version == "current":
        np.testing.assert_array_equal(own_read.fitresults.formal_uncertainties,
                                      sme.fitresults.formal_uncertainties)
    print(f"{version} wavelength in fit {sme.fitresults.values[0]:.15g}, "
          f"in line table {own_read.linelist.wlcent[0]:.15g}")
    np.savez(directory / f"{version}.npz", **fields, wlcent=own_read.linelist.wlcent,
             species=sme.linelist.species.astype(str), wave=sme.wave[0], synth=sme.synth[0],
             spec=sme.spec[0], column_names=list(sme.linelist.columns))
    return sme


def _load_and_compare(directory, version):
    sme = SME_Structure.load(str(directory / f"{version}.sme"))
    _assert_ordinary(sme)
    with np.load(directory / f"{version}.npz") as expected:
        for field in FIT_FIELDS:
            np.testing.assert_array_equal(getattr(sme.fitresults, field), expected[field], err_msg=field)
        for field in ("spec", "synth", "wave"):
            np.testing.assert_array_equal(sme[field][0], expected[field], err_msg=field)
        for field in ("wlcent", "species"):
            np.testing.assert_array_equal(sme.linelist[field], expected[field], err_msg=field)
        np.testing.assert_array_equal(sme.linelist.columns, expected["column_names"])
    print(version, "file verified", sme.fitresults.values, sme.fitresults.iterations)
    return sme


def _archive_exchange(directory):
    _load_and_compare(directory, "current")
    _fit_and_write(directory, "archive")


@requires_archive
def test_ordinary_fitted_files_load_in_both_builds(tmp_path):
    fitted = _fit_and_write(tmp_path, "current")
    assert np.isfinite(fitted.fitresults.formal_uncertainties).all()
    _archive("_archive_exchange", tmp_path)
    legacy = _load_and_compare(tmp_path, "archive")
    assert legacy.fitresults.formal_uncertainties is None
    assert legacy.fitresults.ratio_flags is None


def _ordinary_start(directory):
    sme = make_sme()
    sme.teff, sme.monh, sme["Abund c"], sme.logg = 5100., 0., 7., 2.125
    n = len(sme.wave[0])
    sme.spec, sme.uncs, sme.mask = [np.ones(n)], [np.ones(n)], [np.ones(n, int)]
    sme.cscale_flag = sme.vrad_flag = "none"
    fname = directory / "ordinary_iter.json"
    fname.write_bytes((DATA / "df45df7_iter.json").read_bytes())
    solver = SME_Solver(str(directory / "ordinary.sme"), restore=True)
    names = ["teff", "monh", "Abund c", "logg"]

    class FirstResidualComplete(Exception):
        pass

    def first_residual(fun, *, x0, args, kwargs, **options):
        np.testing.assert_array_equal(x0, [5100., 0., 7., 2.125])
        np.testing.assert_array_equal(solver.get_default_values(sme), [4765., -.75, 8.625, 2.125])
        assert solver.iteration == 0
        fun(x0, *args, **kwargs)
        assert solver.iteration == 1
        history = json.loads(fname.read_text())
        assert set(history) == {"1", "2", "10"}
        assert history["1"] == dict(zip(names, x0))
        print(f"Optimizer start {x0.tolist()}, first residual checkpoint {history['1']}")
        raise FirstResidualComplete

    with patch("pysme.solve.least_squares", first_residual), pytest.raises(FirstResidualComplete):
        solver.solve(sme, names, bounds=([3000., -2., 6., 0.], [6000., 1., 10., 5.]),
                     step_sizes=[1., .01, .01, .01])


@requires_archive
def test_ordinary_restore_matches_archive(tmp_path):
    _archive("_ordinary_start", tmp_path)
    _ordinary_start(tmp_path)


def test_ordinary_flat_file_precedes_clipping(tmp_path):
    names = ["teff", "logg", "Abund c"]

    class AtOptimizer(Exception):
        pass

    def check(*args, x0, **kwargs):
        # The absent middle key stops the legacy flat pass before carbon.
        np.testing.assert_array_equal(solver.get_default_values(sme), [6500., 4.5, 7.])
        np.testing.assert_array_equal(x0, [6000., 4.5, 7.])
        assert solver.iteration == 0
        raise AtOptimizer

    # The archive writer could append an iteration to an existing flat file.
    for history in ({}, {"2": {"teff": 4100.}}):
        sme = make_sme()
        sme.spec = [np.ones_like(sme.wave[0])]
        sme["Abund c"] = 7.
        entry = {"teff": 6500, "Abund c": 8.625, **history}
        (tmp_path / "flat_iter.json").write_text(json.dumps(entry))
        solver = SME_Solver(str(tmp_path / "flat.sme"), restore=True)
        with patch("pysme.solve.least_squares", check), pytest.raises(AtOptimizer):
            solver.solve(sme, names, bounds=([3000., 0., 6.], [6000., 5., 10.]),
                         step_sizes=[1., .01, .01])
