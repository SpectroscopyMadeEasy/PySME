# -*- coding: utf-8 -*-
# TODO implement NLTE tests

import os
import tempfile
from types import SimpleNamespace
from os.path import dirname

import numpy as np
import pytest

from pysme.abund import Abund
from pysme.linelist.vald import ValdFile
from pysme.nlte import DirectAccessFile, Grid, NLTE, NLTEGridCoverageError, nlte
from pysme.sme import SME_Structure as SME_Struct
from pysme.sme_synth import SME_DLL
from pysme.synthesize import Synthesizer, synthesize_spectrum

from .test_largefilestorage import lfs_atmo, lfs_nlte, skipif_lfs

cwd = dirname(__file__)


def make_minimum_structure():
    sme = SME_Struct()
    sme.teff = 5000
    sme.logg = 4.4
    sme.vmic = 1
    sme.vmac = 1
    sme.vsini = 1
    sme.abund = Abund.solar()
    sme.linelist = ValdFile("{}/testcase3.lin".format(cwd))
    sme.atmo.source = "marcs2012p_t2.0.sav"
    sme.atmo.method = "grid"

    sme.wran = [[6436, 6444]]

    return sme


def test_activate_nlte():
    sme = make_minimum_structure()

    # Make sure nothing is set yet
    assert len(sme.nlte.elements) == 0

    # Add an element
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    assert len(sme.nlte.elements) == 1
    assert "Ca" in sme.nlte.elements

    # Add it again, shouldn't change anything
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    assert len(sme.nlte.elements) == 1
    assert "Ca" in sme.nlte.elements

    # Try to remove something else
    sme.nlte.remove_nlte("Na")
    assert len(sme.nlte.elements) == 1
    assert "Ca" in sme.nlte.elements

    # Remove the original element
    sme.nlte.remove_nlte("Ca")
    assert len(sme.nlte.elements) == 0

    # Add a element with a custom grid
    sme.nlte.set_nlte("Na", "test_grid.grd")
    assert len(sme.nlte.elements) == 1
    assert "Na" in sme.nlte.elements
    assert sme.nlte.grids["Na"] == "test_grid.grd"

    # Update custom grid
    sme.nlte.set_nlte("Na", "test_grid2.grd")
    assert len(sme.nlte.elements) == 1
    assert sme.nlte.grids["Na"] == "test_grid2.grd"

    # Add element without default grid
    with pytest.raises(ValueError):
        sme.nlte.set_nlte("U")

    # with a grid it should work
    sme.nlte.set_nlte("U", "test_grid.grd")
    assert sme.nlte.grids["U"] == "test_grid.grd"


@skipif_lfs
def test_run_with_nlte():
    # NOTE sme structure must have long format for NLTE
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")

    sme2 = synthesize_spectrum(sme)

    assert isinstance(sme2.nlte.flags, np.ndarray)
    assert np.issubdtype(sme2.nlte.flags.dtype, np.dtype("bool"))
    assert len(sme2.nlte.flags) == len(sme2.linelist)
    assert np.any(sme2.nlte.flags)


@skipif_lfs
@pytest.mark.usefixtures("lfs_nlte")
def test_short_format_vald_raises_for_nlte(lfs_nlte):
    sme = make_minimum_structure()
    sme.linelist = ValdFile("{}/testcase1.lin".format(cwd))
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")

    with pytest.raises(ValueError, match="Short-format VALD linelists are not supported for NLTE"):
        sme.nlte.get_grid(sme, "Ca", lfs_nlte)


@skipif_lfs
@pytest.mark.usefixtures("lfs_atmo", "lfs_nlte")
def test_dll(lfs_atmo, lfs_nlte):
    sme = make_minimum_structure()
    elem = "Ca"
    sme.nlte.set_nlte(elem, "marcs2012p_t1.0_Ca.grd")

    libsme = SME_DLL()
    libsme.ResetDepartureCoefficients()

    syn = Synthesizer(None, lfs_atmo=lfs_atmo, lfs_nlte=lfs_nlte)
    sme = syn.get_atmosphere(sme)
    libsme.InputLineList(sme.linelist)
    libsme.InputModel(sme.teff, sme.logg, sme.vmic, sme.atmo)

    # This is essentially what update_depcoefs does, just for one element
    counter = 0
    bmat, linerefs, lineindices = nlte(sme, libsme, elem, lfs_nlte)
    for lr, li in zip(linerefs, lineindices):
        if lr[0] != -1 and lr[1] != -1:
            counter += 1
            libsme.InputDepartureCoefficients(bmat[:, lr], li)

    flags = libsme.GetNLTEflags()
    assert np.any(flags)
    assert np.count_nonzero(flags) == counter
    assert len(flags) == len(sme.linelist)

    idx = np.where(flags)[0][0]
    coeffs = libsme.GetDepartureCoefficients(idx)
    assert coeffs is not None

    # If we reset NLTE no flags should be set
    libsme.ResetDepartureCoefficients()
    flags = libsme.GetNLTEflags()
    assert not np.any(flags)
    assert len(flags) == len(sme.linelist)

    with pytest.raises(TypeError):
        libsme.InputDepartureCoefficients(None, 0)

    with pytest.raises(TypeError):
        libsme.InputDepartureCoefficients(bmat[:, [0, 1]], 0.1)

    with pytest.raises(ValueError):
        libsme.InputDepartureCoefficients([0, 1], 10)

    with pytest.raises(RuntimeError):
        libsme.InputDepartureCoefficients(bmat[:, [0, 1]], -10)


@pytest.fixture
def temp():
    file = tempfile.NamedTemporaryFile(delete=False)
    yield file.name
    try:
        os.remove(file)
    except:
        pass


def test_read_write_direct_access_file(temp: str):
    content = {
        "hello": "world",
        "I": ["have", "the", "high", "ground"],
        "teff": np.arange(100),
    }

    DirectAccessFile.write(temp, **content)
    daf = DirectAccessFile(temp)

    for key, value in content.items():
        vf = daf[key]
        if np.issubdtype(vf.dtype, np.dtype("S")):
            vf = np.char.decode(vf)

        assert np.all(vf == value)


def _make_grid_for_abundance_test(elem, solar_pattern="grevesse2007", abund_format="Fe=12"):
    grid = Grid.__new__(Grid)
    grid.elem = elem
    grid.abund_format = abund_format
    grid.solar = Abund(pattern=solar_pattern, monh=0)
    return grid


def test_h_scaled_rel_abund_is_zero_for_asplund2021():
    grid = _make_grid_for_abundance_test("H")
    abund = Abund(pattern="asplund2021", monh=0)

    assert grid.solar_rel_abund(abund, "H") == pytest.approx(0.0)
    assert grid.scaled_rel_abund(abund) == pytest.approx(0.0)


def test_h_scaled_rel_abund_is_zero_for_grevesse2007():
    grid = _make_grid_for_abundance_test("H")
    abund = Abund(pattern="grevesse2007", monh=0)

    assert grid.solar_rel_abund(abund, "H") == pytest.approx(0.0)
    assert grid.scaled_rel_abund(abund) == pytest.approx(0.0)


def test_h_old_scaled_rel_abund_would_show_pattern_offset():
    grid = _make_grid_for_abundance_test("H")
    abund = Abund(pattern="asplund2021", monh=0)

    old_scaled_rel_abund = grid.solar_rel_abund(abund, "H") - grid.solar_rel_abund(abund, "Fe")

    assert old_scaled_rel_abund == pytest.approx(-0.01, abs=1e-6)
    assert grid.scaled_rel_abund(abund) == pytest.approx(0.0)


def test_update_coefficients_short_format_defaults_to_warning_and_lte(caplog):
    sme = make_minimum_structure()
    sme.linelist = ValdFile("{}/testcase1.lin".format(cwd))
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    sme.nlte.first = True
    dll = _FakeDLL()

    with caplog.at_level("WARNING"):
        result = sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)

    assert result is sme
    assert dll.reset_calls == 1
    assert "Line formation will proceed under LTE." in caplog.text


def test_update_coefficients_short_format_raises_in_strict_mode():
    sme = make_minimum_structure()
    sme.linelist = ValdFile("{}/testcase1.lin".format(cwd))
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    sme.nlte.strict = True
    sme.nlte.first = True
    dll = _FakeDLL()

    with pytest.raises(ValueError, match="Strict NLTE mode forbids LTE fallback"):
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)


def test_update_coefficients_raises_in_strict_mode_when_nlte_lines_missing(monkeypatch):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    sme.nlte.strict = True
    sme.nlte.first = True
    dll = _FakeDLL()
    fake_grid = _FakeRuntimeGrid(iused=[False, False])

    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: fake_grid)

    with pytest.raises(RuntimeError, match="Strict NLTE mode forbids LTE fallback"):
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)


def test_update_coefficients_default_mode_keeps_element_when_nlte_lines_missing(monkeypatch, caplog):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    sme.nlte.first = True
    dll = _FakeDLL()
    fake_grid = _FakeRuntimeGrid(iused=[False, False])

    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: fake_grid)

    with caplog.at_level("WARNING"):
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)

    assert caplog.text.count("No Ca NLTE lines found") == 1
    assert "Ca" in sme.nlte.elements
    assert sme.nlte.grids["Ca"] == "marcs2012p_t1.0_Ca.grd"


class _FakeLineList:
    def __init__(self, species, use_indices=None):
        self.species = np.asarray(species)
        columns = []
        if use_indices is not None:
            columns.append("use_indices")
        self._lines = SimpleNamespace(columns=columns)
        self._use_indices = None if use_indices is None else np.asarray(use_indices, dtype=bool)

    def __getitem__(self, item):
        if isinstance(item, str):
            if item == "use_indices" and self._use_indices is not None:
                return self._use_indices
            raise KeyError(item)
        return _FakeLineList(self.species[item])


class _FakeSME:
    def __init__(self, linelist):
        self.linelist = linelist


class _FakeDLL:
    def __init__(self):
        self.reset_calls = 0
        self.departure_calls = []

    def ResetDepartureCoefficients(self):
        self.reset_calls += 1

    def InputDepartureCoefficients(self, bmat, lineindex):
        self.departure_calls.append((np.asarray(bmat), int(lineindex)))


class _FakeRuntimeGrid:
    def __init__(self, iused, linerefs=None, lineindices=None, bmat=None):
        self.iused = np.asarray(iused, dtype=bool)
        self.linerefs = (
            np.asarray(linerefs, dtype=int)
            if linerefs is not None
            else np.zeros((0, 2), dtype=int)
        )
        self.lineindices = (
            np.asarray(lineindices, dtype=int)
            if lineindices is not None
            else np.zeros(len(self.linerefs), dtype=int)
        )
        self._bmat = bmat

    def set_safe_interpolation(self, value):
        self.safe_interpolation = value

    def get(self, abund, teff, logg, monh, atmo):
        return self._bmat


def test_update_coefficients_remaps_python_indices_after_line_filtering(monkeypatch):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    dll = _FakeDLL()
    fake_grid = _FakeRuntimeGrid(
        iused=[True, True],
        linerefs=[[0, 1], [0, 1], [0, 1]],
        lineindices=[0, 2, 3],
        bmat=np.ones((4, 2)),
    )
    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: fake_grid)

    # Python row 1 was discarded, so rows 0, 2 and 3 become SMElib rows 0, 1 and 2.
    sme.nlte.update_coefficients(
        sme,
        dll,
        lfs_nlte=None,
        line_index_map=np.array([0, -1, 1, 2]),
    )

    assert [lineindex for _, lineindex in dll.departure_calls] == [0, 1, 2]


def test_update_coefficients_skips_nlte_transition_discarded_by_smelib(monkeypatch):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    dll = _FakeDLL()
    fake_grid = _FakeRuntimeGrid(
        iused=[True, True],
        linerefs=[[0, 1]],
        lineindices=[1],
        bmat=np.ones((4, 2)),
    )
    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: fake_grid)

    sme.nlte.update_coefficients(
        sme,
        dll,
        lfs_nlte=None,
        line_index_map=np.array([0, -1, 1]),
    )

    assert dll.departure_calls == []


def test_update_coefficients_rejects_invalid_line_index_mapping(monkeypatch):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    dll = _FakeDLL()
    fake_grid = _FakeRuntimeGrid(
        iused=[True, True],
        linerefs=[[0, 1]],
        lineindices=[3],
        bmat=np.ones((4, 2)),
    )
    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: fake_grid)

    with pytest.raises(RuntimeError, match="outside the Python-to-SMElib"):
        sme.nlte.update_coefficients(
            sme,
            dll,
            lfs_nlte=None,
            line_index_map=np.array([0, -1, 1]),
        )

    with pytest.raises(ValueError, match="contiguous SMElib indices"):
        sme.nlte.update_coefficients(
            sme,
            dll,
            lfs_nlte=None,
            line_index_map=np.array([0, -1, 2, 3]),
        )

    with pytest.raises(ValueError, match="only use -1"):
        sme.nlte.update_coefficients(
            sme,
            dll,
            lfs_nlte=None,
            line_index_map=np.array([0, -2, 1]),
        )


def _make_grid_for_matching_cache(selection="energy"):
    grid = Grid.__new__(Grid)
    grid.elem = "Ti"
    grid.selection = selection
    grid.grid_name = "fake.grd"
    grid._grid_conf = np.array(["c1", "c2"])
    grid._grid_term = np.array(["t1", "t2"])
    grid._grid_species = np.array(["Ti 1", "Ti 1"])
    grid._grid_rotnum = np.array([1.0, 2.0])
    grid._grid_energies = np.array([0.1, 0.2])
    grid._grid_citation_info = "citation"
    grid.citation_info = "citation"
    grid._match_cache = {}
    grid.limits = {}
    grid.bgrid = None
    grid.depth = None
    grid.linerefs = None
    grid.lineindices = None
    grid.iused = None
    grid._active_match_key = None
    return grid


def test_renew_linelist_reuses_matching_for_unchanged_use_indices(monkeypatch):
    species = np.array(["Ti 1", "Fe 1", "Ti 1"])
    use_indices = np.array([True, False, True])
    sme = _FakeSME(_FakeLineList(species, use_indices=use_indices))
    grid = _make_grid_for_matching_cache()

    calls = {"count": 0}

    def fake_select(self, conf, term, species, rotnum, energies):
        calls["count"] += 1
        return (
            np.array([0, 2]),
            np.array([[0, 1], [1, 0]]),
            np.array([True, True]),
        )

    monkeypatch.setattr(Grid, "select_energies", fake_select)

    grid.renew_linelist(sme)
    first_lineindices = grid.lineindices.copy()
    first_linerefs = grid.linerefs.copy()
    first_iused = grid.iused.copy()

    grid.renew_linelist(sme)

    assert calls["count"] == 1
    assert np.array_equal(grid.lineindices, first_lineindices)
    assert np.array_equal(grid.linerefs, first_linerefs)
    assert np.array_equal(grid.iused, first_iused)


def test_initialized_grid_skips_first_renew_for_same_use_indices(monkeypatch):
    species = np.array(["Ti 1", "Fe 1", "Ti 1"])
    use_indices = np.array([True, False, True])
    sme = _FakeSME(_FakeLineList(species, use_indices=use_indices))
    grid = _make_grid_for_matching_cache()

    calls = {"count": 0}

    def fake_select(self, conf, term, species, rotnum, energies):
        calls["count"] += 1
        return (
            np.array([0, 2]),
            np.array([[0, 1], [1, 0]]),
            np.array([True, True]),
        )

    monkeypatch.setattr(Grid, "select_energies", fake_select)

    key = grid._matching_cache_key(sme)
    grid._refresh_matching(sme, key=key)
    grid.renew_linelist(sme)

    assert calls["count"] == 1


def test_renew_linelist_recomputes_matching_when_use_indices_change(monkeypatch):
    species = np.array(["Ti 1", "Fe 1", "Ti 1"])
    grid = _make_grid_for_matching_cache()

    calls = {"count": 0}

    def fake_select(self, conf, term, species, rotnum, energies):
        calls["count"] += 1
        return (
            np.array([0]),
            np.array([[0, 0]]),
            np.array([True, False]),
        )

    monkeypatch.setattr(Grid, "select_energies", fake_select)

    sme1 = _FakeSME(_FakeLineList(species, use_indices=np.array([True, False, False])))
    sme2 = _FakeSME(_FakeLineList(species, use_indices=np.array([False, False, True])))

    grid.renew_linelist(sme1)
    grid.renew_linelist(sme2)

    assert calls["count"] == 2


def test_metal_scaled_rel_abund_is_unchanged():
    grid = _make_grid_for_abundance_test("Mg")
    abund = Abund(pattern="asplund2021", monh=0)

    expected = grid.solar_rel_abund(abund, "Mg") - grid.solar_rel_abund(abund, "Fe")

    assert grid.scaled_rel_abund(abund) == pytest.approx(expected)


# Regression tests for NLTE grid interpolation at and near grid edges (PR #39).
# A synthetic grid with a non-uniform Teff axis; departure coefficients depend only
# on Teff and are piecewise linear between the nodes, so the expected values are exact.
_EDGE_TEFF = np.array([3800.0, 3900.0, 4000.0, 4250.0])
_EDGE_B = np.array([1.0, 1.2, 1.3, 2.0])
_EDGE_DEPTH = 10.0 ** np.linspace(-4.0, 1.0, 6)


def _make_grid_for_edge_test(subgrid_teff=3):
    nlevel = 2
    teff, b = _EDGE_TEFF, _EDGE_B
    grid = Grid.__new__(Grid)
    grid.elem = "Fe"
    grid.depth_name = "rhox"
    grid.iused = np.arange(nlevel)
    grid.subgrid_size = [1, subgrid_teff, 1, 1]
    grid._xfe = np.array([0.0])
    grid._teff = teff
    grid._grav = np.array([4.0])
    grid._feh = np.array([0.0])
    # keys are indexed [feh, grav, teff, abund]; each model is (level, depth)
    grid._keys = np.array([[[[f"m{i}"] for i in range(teff.size)]]])
    grid.directory = {
        f"m{i}": np.tile([[1.0], [2.0]], (1, _EDGE_DEPTH.size)) * b[i]
        for i in range(teff.size)
    }
    grid._depth = np.broadcast_to(_EDGE_DEPTH, (1, 1, teff.size, _EDGE_DEPTH.size)).copy()
    grid.safe_interpolation = True
    return grid


def _edge_coefficients(teff, subgrid_teff=3):
    grid = _make_grid_for_edge_test(subgrid_teff)
    grid.read_grid(0.0, teff, 4.0, 0.0)
    subgrid = grid.interpolate(0.0, teff, 4.0, 0.0, {"rhox": _EDGE_DEPTH})
    return grid, np.asarray(subgrid)


def _edge_get(teff, logg=4.0, rabund=0.0, monh=0.0, grid=None):
    """Go through Grid.get, which is what a synthesis calls."""
    if grid is None:
        grid = _make_grid_for_edge_test()
        grid.limits, grid.bgrid = {}, None
        grid.scaled_rel_abund = lambda abund: abund
    return grid, np.asarray(grid.get(rabund, teff, logg, monh, {"rhox": _EDGE_DEPTH}))


@pytest.mark.parametrize(
    "teff, expected",
    [
        (3800.0, 1.0),  # the lowest node itself
        (3850.0, 1.1),  # uniform interior interval
        (4010.0, 1.3 + 0.7 * 10 / 250),  # non-uniform interval: bracket is 4000/4250
        (4250.0, 2.0),  # the highest node itself
    ],
)
def test_nlte_grid_interpolation_inside_grid(teff, expected):
    _, subgrid = _edge_get(teff)

    assert subgrid.shape == (_EDGE_DEPTH.size, 2)
    np.testing.assert_allclose(subgrid[:, 0], expected, rtol=1e-12)
    np.testing.assert_allclose(subgrid[:, 1], 2 * expected, rtol=1e-12)


def test_nlte_grid_cache_includes_bracketing_nodes():
    # The three nearest nodes to 4010 K are 3800/3900/4000; 4250 must be added
    grid = _make_grid_for_edge_test(subgrid_teff=3)
    grid.read_grid(0.0, 4010.0, 4.0, 0.0)

    assert 4000.0 in grid._points[1]
    assert 4250.0 in grid._points[1]


@pytest.mark.parametrize(
    "kwargs, axis",
    [
        ({"teff": 3700.0}, "Teff"),  # below the lowest node
        ({"teff": 4400.0}, "Teff"),  # above the highest node
        ({"teff": 4010.0, "logg": 4.5}, "logg"),  # axis with a single node
        ({"teff": 4010.0, "monh": -1.0}, "[M/H]"),
        ({"teff": 4010.0, "rabund": 0.3}, "[X/Fe]"),
        ({"teff": np.nan}, "Teff"),
    ],
)
def test_nlte_grid_does_not_extrapolate_in_parameters(kwargs, axis):
    with pytest.raises(NLTEGridCoverageError) as error:
        _edge_get(**kwargs)

    assert axis in str(error.value)


def test_nlte_grid_coverage_is_not_taken_from_the_cache():
    # A cached subgrid must not hide that a later request is outside the grid
    grid, _ = _edge_get(4010.0)
    with pytest.raises(NLTEGridCoverageError):
        _edge_get(4300.0, grid=grid)
    _, subgrid = _edge_get(3850.0, grid=grid)
    np.testing.assert_allclose(subgrid[:, 0], 1.1, rtol=1e-12)


def test_nlte_grid_edges_allow_single_precision_rounding():
    # Grid axes are stored as float32; 4.2 is then 4.19999980926...
    grid = _make_grid_for_edge_test()
    grid.limits, grid.bgrid = {}, None
    grid.scaled_rel_abund = lambda abund: abund
    grid._grav = np.array([4.2], dtype=np.float32)

    _, subgrid = _edge_get(4250.0 + 1e-4, logg=4.2, rabund=1e-7, grid=grid)

    np.testing.assert_allclose(subgrid[:, 0], 2.0, rtol=1e-12)


def _steep_depth_grid():
    """Departure coefficients falling by many orders of magnitude with depth,
    as for high levels at the top of cool giant models."""
    grid = _make_grid_for_edge_test()
    grid.limits, grid.bgrid = {}, None
    grid.scaled_rel_abund = lambda abund: abund
    profile = np.array([1e12, 4e10, 1e7, 3e3, 1.2, 1.0])
    grid.directory = {name: np.tile(profile, (2, 1)) for name in grid.directory}
    return grid, profile


def test_nlte_depth_interpolation_stays_positive_between_nodes():
    grid, profile = _steep_depth_grid()
    nodes = np.log10(_EDGE_DEPTH)
    target = 10 ** (0.5 * (nodes[1:] + nodes[:-1]))

    subgrid = np.asarray(grid.get(0.0, 4010.0, 4.0, 0.0, {"rhox": target}))

    # linear in log10(b): the geometric mean of the two neighbouring nodes
    np.testing.assert_allclose(
        subgrid[:, 0], np.sqrt(profile[1:] * profile[:-1]), rtol=1e-12
    )


def test_nlte_depth_interpolation_holds_the_edge_values():
    grid, profile = _steep_depth_grid()
    target = np.array([_EDGE_DEPTH[0] / 100, _EDGE_DEPTH[-1] * 100])

    subgrid = np.asarray(grid.get(0.0, 4010.0, 4.0, 0.0, {"rhox": target}))

    np.testing.assert_allclose(subgrid[:, 0], profile[[0, -1]], rtol=1e-12)


class _LeavingGrid(_FakeRuntimeGrid):
    """Outside the grid whenever teff > 6000 K."""

    def get(self, abund, teff, logg, monh, atmo):
        if teff > 6000:
            raise NLTEGridCoverageError(
                "Ca NLTE grid does not cover Teff=%g." % teff, ("Teff above",)
            )
        return self._bmat


def _setup_leaving_grid(monkeypatch):
    sme = make_minimum_structure()
    sme.nlte.set_nlte("Ca", "marcs2012p_t1.0_Ca.grd")
    grid = _LeavingGrid(
        iused=[True], linerefs=[[0, 1]], lineindices=[0], bmat=np.ones((4, 2))
    )
    monkeypatch.setattr(NLTE, "get_grid", lambda self, sme_obj, elem, lfs: grid)
    return sme


def test_update_coefficients_outside_grid_uses_lte_and_keeps_element(
    monkeypatch, caplog
):
    sme = _setup_leaving_grid(monkeypatch)
    dll = _FakeDLL()
    sme.teff = 6500

    with caplog.at_level("WARNING"):
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)
        sme.teff = 6600  # a fit moving further out must not repeat the warning
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)

    assert dll.departure_calls == []
    assert dll.reset_calls == 2
    assert "Ca" in sme.nlte.elements
    assert caplog.text.count("Ca is computed in LTE") == 1

    sme.teff = 5000  # back inside: NLTE is applied again
    sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)
    assert [index for _, index in dll.departure_calls] == [0]

    caplog.clear()
    sme.teff = 6500  # leaving again warns again
    with caplog.at_level("WARNING"):
        sme.nlte.update_coefficients(sme, dll, lfs_nlte=None)
    assert caplog.text.count("Ca is computed in LTE") == 1


def test_update_coefficients_outside_grid_raises_in_strict_mode(monkeypatch):
    sme = _setup_leaving_grid(monkeypatch)
    sme.nlte.strict = True
    sme.teff = 6500

    with pytest.raises(RuntimeError, match="does not cover Teff"):
        sme.nlte.update_coefficients(sme, _FakeDLL(), lfs_nlte=None)

    assert "Ca" in sme.nlte.elements


# --- nodes that were never computed ----------------------------------------------
_HOLE_TEFF = np.array([4000.0, 4250.0, 4500.0, 4750.0, 5000.0, 5250.0])
_HOLE_LOGG = np.array([2.0, 2.5, 3.0, 3.5])
_HOLE_FEH = np.array([-1.0, 0.0])


def _hole_value(teff, logg, feh):
    """Departure coefficients of a computed node: log10 b is not linear in any
    parameter, so that the different ways of filling a hole give different numbers"""
    log_b = 0.30 * np.sin(teff / 400.0) + 0.20 * logg**2 / 10 + 0.15 * feh - 0.10
    return np.array([[1.0], [2.0]]) * 10**log_b * np.linspace(0.5, 1.5, _EDGE_DEPTH.size)


def _make_grid_with_holes(holes=(), missing=(), teff=_HOLE_TEFF, logg=_HOLE_LOGG, feh=_HOLE_FEH):
    """holes: (feh index, logg index, teff index) stored as b = 1, missing: no record"""
    grid = Grid.__new__(Grid)
    grid.elem = "Fe"
    grid.depth_name = "rhox"
    grid.iused = np.arange(2)
    grid.subgrid_size = [1, 3, 3, 2]
    grid._xfe, grid._teff, grid._grav, grid._feh = np.array([0.0]), teff, logg, feh
    grid._keys = np.empty((feh.size, logg.size, teff.size, 1), "U12")
    grid.directory = {}
    for f, g, t in np.ndindex(feh.size, logg.size, teff.size):
        name = f"m{f}_{g}_{t}"
        grid._keys[f, g, t, 0] = name
        if (f, g, t) in missing:
            continue
        grid.directory[name] = (
            np.ones((2, _EDGE_DEPTH.size))
            if (f, g, t) in holes
            else _hole_value(teff[t], logg[g], feh[f])
        )
    grid._depth = np.broadcast_to(
        _EDGE_DEPTH, (feh.size, logg.size, teff.size, _EDGE_DEPTH.size)
    ).copy()
    grid.limits, grid.bgrid = {}, None
    grid.scaled_rel_abund = lambda abund: abund
    grid.safe_interpolation = True
    return grid


def _hole_get(grid, teff, logg, monh=0.0):
    return np.asarray(grid.get(0.0, teff, logg, monh, {"rhox": _EDGE_DEPTH}))


def _log_mix(lo, hi, weight):
    return 10 ** ((1 - weight) * np.log10(lo) + weight * np.log10(hi))


def _at_node(teff_index, logg_index=1, feh_index=1):
    return _hole_value(_HOLE_TEFF[teff_index], _HOLE_LOGG[logg_index], _HOLE_FEH[feh_index])


def test_nodes_that_were_computed_are_not_touched():
    grid = _make_grid_with_holes()
    result = _hole_get(grid, 4375.0, 2.75, -0.5)

    assert not grid._outside.any()
    assert np.all(np.isfinite(result)) and np.all(result > 0)


@pytest.mark.parametrize("kind", ["filler", "no record"])
def test_a_single_missing_node_is_filled_along_teff(kind):
    node = (1, 1, 2)
    grid = _make_grid_with_holes(**({"holes": {node}} if kind == "filler" else {"missing": {node}}))

    # at the hole itself the coefficients are those between its two neighbours
    # in Teff (the logg neighbours are equally close, so the mean of both)
    result = _hole_get(grid, _HOLE_TEFF[2], _HOLE_LOGG[1])

    along_teff = _log_mix(_at_node(1), _at_node(3), 0.5)
    along_logg = _log_mix(_at_node(2, 0), _at_node(2, 2), 0.5)
    np.testing.assert_allclose(result[:, 0], np.sqrt(along_teff[0] * along_logg[0]), rtol=1e-10)
    assert not np.allclose(along_teff, along_logg)


def test_the_direction_with_fewer_missing_nodes_is_used():
    # in Teff the hole has 1 missing node, in logg 2
    grid = _make_grid_with_holes(holes={(1, 1, 2), (1, 2, 2)})

    result = _hole_get(grid, _HOLE_TEFF[2], _HOLE_LOGG[1])

    expected = _log_mix(_at_node(1), _at_node(3), 0.5)
    np.testing.assert_allclose(result[:, 0], expected[0], rtol=1e-10)


def test_two_missing_nodes_in_a_row_are_filled_with_the_coordinate_weights():
    grid = _make_grid_with_holes(holes={(1, 0, 2), (1, 0, 3)})

    # logg has no computed node below the first row: only Teff can fill
    first = _hole_get(grid, _HOLE_TEFF[2], _HOLE_LOGG[0])
    second = _hole_get(grid, _HOLE_TEFF[3], _HOLE_LOGG[0])

    for result, weight in ((first, 1 / 3), (second, 2 / 3)):
        expected = _log_mix(_at_node(1, 0), _at_node(4, 0), weight)
        np.testing.assert_allclose(result[:, 0], expected[0], rtol=1e-10)


def test_three_missing_nodes_in_a_row_are_not_covered():
    grid = _make_grid_with_holes(holes={(1, 0, 1), (1, 0, 2), (1, 0, 3)})

    with pytest.raises(NLTEGridCoverageError) as error:
        _hole_get(grid, 4375.0, 2.0)
    assert "not computed" in error.value.key[0]
    # the same request in a cell that does not touch the hole is fine
    assert np.all(_hole_get(grid, 4375.0, 2.75) > 0)


def test_a_node_with_zero_weight_does_not_matter():
    grid = _make_grid_with_holes(holes={(1, 0, 1), (1, 0, 2), (1, 0, 3)})

    # exactly on the computed node 4000 K, logg 2.0, [M/H] 0: the hole at 4250 K has weight 0
    result = _hole_get(grid, _HOLE_TEFF[0], _HOLE_LOGG[0])

    np.testing.assert_allclose(result.T, _at_node(0, 0), rtol=1e-12)


def test_a_hole_without_a_computed_neighbour_on_one_side_is_not_covered():
    grid = _make_grid_with_holes(holes={(1, 0, 0), (1, 1, 0), (1, 2, 0), (1, 3, 0)})

    with pytest.raises(NLTEGridCoverageError):
        _hole_get(grid, 4100.0, 2.25)


def test_a_cell_with_three_usable_corners_is_not_covered():
    # the corner (4250 K, logg 2.5) is a 3-node hole in both directions
    grid = _make_grid_with_holes(
        holes={(1, 1, 1), (1, 1, 2), (1, 1, 3), (1, 0, 1), (1, 2, 1), (1, 3, 1)}
    )

    with pytest.raises(NLTEGridCoverageError):
        _hole_get(grid, 4100.0, 2.4)


def test_mh_is_used_only_when_teff_and_logg_cannot_fill():
    # no computed node in logg below the first row and 3 missing in Teff: [M/H] fills
    grid = _make_grid_with_holes(
        holes={(1, 0, 1), (1, 0, 2), (1, 0, 3)},
        feh=np.array([-1.0, 0.0, 1.0]),
    )
    # (the [M/H] neighbours are -1 and +1: both computed)
    result = _hole_get(grid, 4500.0, 2.0, 0.0)

    expected = _log_mix(
        _hole_value(4500.0, 2.0, -1.0), _hole_value(4500.0, 2.0, 1.0), 0.5
    )
    np.testing.assert_allclose(result[:, 0], expected[0], rtol=1e-10)


def test_a_filled_hole_is_inside_a_coverage_cell_next_to_it():
    grid = _make_grid_with_holes(holes={(1, 1, 2)})

    result = _hole_get(grid, 4375.0, 2.75)

    assert not grid._outside.any()
    assert np.all(np.isfinite(result)) and np.all(result > 0)


def test_filling_missing_nodes_is_off_by_default():
    assert Grid.safe_interpolation is False
    assert NLTE().safe_interpolation is False


def test_with_the_switch_off_the_fill_values_are_used_as_data():
    grid = _make_grid_with_holes(holes={(1, 1, 2)})
    grid.safe_interpolation = False

    at_hole = _hole_get(grid, _HOLE_TEFF[2], _HOLE_LOGG[1])

    np.testing.assert_allclose(at_hole, 1.0, rtol=1e-12)
    assert grid._outside is None


def test_with_the_switch_off_wide_holes_do_not_make_a_cell_uncovered():
    grid = _make_grid_with_holes(holes={(1, 0, 1), (1, 0, 2), (1, 0, 3)})
    grid.safe_interpolation = False

    result = _hole_get(grid, 4375.0, 2.0)   # raised NLTEGridCoverageError with the switch on

    assert np.all(np.isfinite(result))


def test_switching_the_option_drops_the_cache():
    grid = _make_grid_with_holes(holes={(1, 1, 2)})
    grid.safe_interpolation = False
    _hole_get(grid, 4375.0, 2.75)
    assert grid.bgrid is not None

    grid.set_safe_interpolation(False)
    assert grid.bgrid is not None            # unchanged: the cache stays
    grid.set_safe_interpolation(True)
    assert grid.bgrid is None and grid.limits == {}
    _hole_get(grid, 4375.0, 2.75)
    assert grid._outside is not None


def test_the_option_is_saved_with_the_sme_structure(tmp_path):
    sme = SME_Struct()
    assert sme.nlte.safe_interpolation is False
    sme.nlte.safe_interpolation = True
    path = str(tmp_path / "option.sme")
    sme.save(path)

    assert SME_Struct.load(path).nlte.safe_interpolation is True


def test_update_coefficients_passes_the_option_to_the_grid(monkeypatch):
    sme = _setup_leaving_grid(monkeypatch)
    grid = sme.nlte.get_grid(sme, "Ca", None)
    sme.teff = 5000

    sme.nlte.update_coefficients(sme, _FakeDLL(), lfs_nlte=None)
    assert grid.safe_interpolation is False

    sme.nlte.safe_interpolation = True
    sme.nlte.update_coefficients(sme, _FakeDLL(), lfs_nlte=None)
    assert grid.safe_interpolation is True


# --- the switch off: interpolation as in PySME 1.3.0rc4 ---------------------------
def _legacy_get(teff, **kwargs):
    grid = _make_grid_for_edge_test()
    grid.safe_interpolation = False
    grid.limits, grid.bgrid = {}, None
    grid.scaled_rel_abund = lambda abund: abund
    return grid, np.asarray(grid.get(0.0, teff, 4.0, 0.0, {"rhox": _EDGE_DEPTH}, **kwargs))


def test_switch_off_extrapolates_linearly_below_and_above_the_grid(caplog):
    with caplog.at_level("WARNING"):
        _, below = _legacy_get(3700.0)
    _, above = _legacy_get(4400.0)

    np.testing.assert_allclose(below[:, 0], 1.0 + (-100 / 100) * 0.2, rtol=1e-12)
    np.testing.assert_allclose(above[:, 0], 1.3 + (400 / 250) * 0.7, rtol=1e-12)
    assert "Extrapolate on Fe NLTE grid" in caplog.text


def test_switch_off_agrees_with_the_switch_on_inside_the_grid_for_flat_profiles():
    _, off = _legacy_get(3850.0)
    _, on = _edge_get(3850.0)

    np.testing.assert_allclose(off, on, rtol=1e-12)


def test_switch_off_interpolates_the_coefficients_along_depth_not_their_logarithm():
    grid, profile = _steep_depth_grid()
    grid.safe_interpolation = False
    nodes = np.log10(_EDGE_DEPTH)
    target = 10 ** (0.5 * (nodes[1:] + nodes[:-1]))

    subgrid = np.asarray(grid.get(0.0, 4010.0, 4.0, 0.0, {"rhox": target}))

    assert not np.allclose(subgrid[:, 0], np.sqrt(profile[1:] * profile[:-1]), rtol=1e-3)
