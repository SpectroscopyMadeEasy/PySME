"""SMElib needs a line list in wavelength order. The synthesis sorts the lines it
passes on, so an unsorted line list gives the same result as a sorted one and keeps
its own row order. This matters when the wavelength of a line is fitted."""

from os.path import dirname, join

import numpy as np
import pandas as pd
import pytest

from pysme.atmosphere.krzfile import KrzFile
from pysme.linelist.linelist import LineList
from pysme.sme import SME_Structure
from pysme.solve import SME_Solver
from pysme.synthesize import Synthesizer

from .conftest import skipif_smelib

pytestmark = skipif_smelib

WAVE = np.linspace(5500.0, 5506.0, 601)
# Row order is not wavelength order. Fe 6 is not supported by SMElib, which
# exercises the mask of discarded lines as well.
SPECIES = ["Fe 1", "Fe 1", "Fe 6", "Ca 1", "Fe 1"]
WAVES = [5503.0, 5501.0, 5502.0, 5505.0, 5504.0]
GFLOG = [-2.0, -2.6, -2.0, -1.5, -3.0]
LINE_COLUMNS = ["almax_ratio", "line_range_s", "line_range_e", "strong", "nlte_flag"]


def make_sme(waves=WAVES, gflog=GFLOG, species=SPECIES):
    n = len(waves)
    lines = pd.DataFrame(
        dict(
            species=list(species),
            wlcent=np.array(waves, float),
            excit=2.5,
            gflog=np.array(gflog, float),
            gamrad=7.19,
            gamqst=-6.22,
            gamvw=239.249,
            atom_number=26.0,
            ionization=np.array([int(s.split()[1]) for s in species], float),
        )
    )
    sme = SME_Structure()
    sme.teff, sme.logg, sme.monh = 5750, 4.5, 0.0
    sme.vmic, sme.vmac, sme.vsini = 1.0, 0.0, 0.0
    atmo = KrzFile(join(dirname(__file__), "testatmo1.krz"))
    atmo.method = "embedded"
    sme.atmo = atmo
    sme.linelist = LineList(lines, lineformat="short", medium="air")
    sme.wave = [WAVE.copy()]
    return sme


def in_order(waves=WAVES, gflog=GFLOG, species=SPECIES):
    """The same lines as a sorted line list, and the rows they were taken from."""
    order = np.argsort(waves, kind="stable")
    sme = make_sme(
        np.array(waves)[order], np.array(gflog)[order], np.array(species)[order]
    )
    return sme, order


def flux(sme):
    return np.asarray(sme.synth[0]).copy()


def assert_same_lines(unsorted, reference, order):
    """Per-line results are those of the sorted list, in the unsorted row order."""
    assert list(unsorted.linelist.index) == list(range(len(order)))
    for column in LINE_COLUMNS:
        np.testing.assert_array_equal(
            np.asarray(unsorted.linelist[column])[order],
            np.asarray(reference.linelist[column]),
            err_msg=column,
        )
    np.testing.assert_array_equal(
        unsorted.line_ion_mask[order], reference.line_ion_mask
    )
    np.testing.assert_array_equal(unsorted.nlte.flags[order], reference.nlte.flags)


@pytest.mark.parametrize("linelist_mode", ["all", "dynamic"])
def test_unsorted_linelist_gives_the_sorted_result(linelist_mode):
    reference, order = in_order()
    sme = make_sme()
    synthesizer = Synthesizer()
    reference_synthesizer = Synthesizer()
    if linelist_mode == "dynamic":
        reference = reference_synthesizer.synthesize_spectrum(reference)
        sme = synthesizer.synthesize_spectrum(sme)

    reference = reference_synthesizer.synthesize_spectrum(
        reference, linelist_mode=linelist_mode
    )
    sme = synthesizer.synthesize_spectrum(sme, linelist_mode=linelist_mode)

    np.testing.assert_array_equal(flux(sme), flux(reference))
    np.testing.assert_array_equal(sme.linelist["wlcent"], WAVES)
    assert list(sme.linelist["species"]) == SPECIES
    if linelist_mode == "all":
        # in dynamic mode the unsupported line is not passed to SMElib at all
        assert list(sme.line_ion_mask) == [False, False, True, False, False]
    assert_same_lines(sme, reference, order)


def test_unsorted_linelist_with_cdr_line_selection():
    reference, order = in_order()
    sme = make_sme()
    for structure in (reference, sme):
        structure.line_select_method = "cdr"

    reference = Synthesizer().synthesize_spectrum(reference)
    sme = Synthesizer().synthesize_spectrum(sme)

    np.testing.assert_array_equal(flux(sme), flux(reference))
    np.testing.assert_array_equal(sme.linelist["wlcent"], WAVES)
    for column in ["central_depth", "line_range_s", "line_range_e", "strong"]:
        np.testing.assert_array_equal(
            np.asarray(sme.linelist[column])[order],
            np.asarray(reference.linelist[column]),
            err_msg=column,
        )


@pytest.mark.parametrize(
    "method, columns",
    [
        ("update_almax", ["almax_ratio", "line_range_s", "line_range_e", "strong"]),
        ("update_cdr", ["central_depth", "line_range_s", "line_range_e"]),
    ],
)
def test_line_information_of_an_unsorted_linelist(method, columns):
    """These can be called directly, also on a list that a fit has left unsorted."""
    species = ["Fe 1", "Fe 1", "Fe 1", "Ca 1", "Fe 1"]
    reference, order = in_order(species=species)
    sme = make_sme(species=species)

    reference = getattr(Synthesizer(), method)(reference)
    sme = getattr(Synthesizer(), method)(sme)

    np.testing.assert_array_equal(sme.linelist["wlcent"], WAVES)
    assert list(sme.linelist.index) == list(range(len(WAVES)))
    for column in columns:
        np.testing.assert_array_equal(
            np.asarray(sme.linelist[column])[order],
            np.asarray(reference.linelist[column]),
            err_msg=column,
        )


def test_unsorted_linelist_without_updating_the_structure():
    reference, _ = in_order()
    expected = Synthesizer().synthesize_spectrum(reference, updateStructure=False)
    sme = make_sme()

    result = Synthesizer().synthesize_spectrum(sme, updateStructure=False)

    np.testing.assert_array_equal(result[1][0], expected[1][0])
    np.testing.assert_array_equal(sme.linelist["wlcent"], WAVES)


def test_row_order_is_restored_after_an_error(monkeypatch):
    sme = make_sme()

    def fail(*args, **kwargs):
        raise RuntimeError("stop")

    monkeypatch.setattr(Synthesizer, "synthesize_segment", fail)
    with pytest.raises(RuntimeError, match="stop"):
        Synthesizer().synthesize_spectrum(sme)

    np.testing.assert_array_equal(sme.linelist["wlcent"], WAVES)
    assert list(sme.linelist.index) == list(range(len(WAVES)))
    assert list(sme.line_ion_mask) == [False, False, True, False, False]


def test_incremental_update_uses_the_rows_of_the_unsorted_list():
    synthesizer = Synthesizer()
    sme = synthesizer.synthesize_spectrum(make_sme())
    # row 1 is the first line in wavelength
    sme.linelist._lines.loc[1, "gflog"] = -1.2

    sme = synthesizer.synthesize_spectrum(sme, passLineList=False, updateLineList=[1])

    gflog = list(GFLOG)
    gflog[1] = -1.2
    expected = Synthesizer().synthesize_spectrum(in_order(gflog=gflog)[0])
    np.testing.assert_allclose(flux(sme), flux(expected), rtol=0, atol=1e-6)


@pytest.mark.parametrize("start", [WAVES, sorted(WAVES)], ids=["unsorted", "sorted"])
def test_incremental_update_cannot_change_the_wavelength_order(start):
    """SMElib keeps the lines where they are, so the whole list has to be passed."""
    species = ["Fe 1"] * len(start)
    synthesizer = Synthesizer()
    sme = synthesizer.synthesize_spectrum(make_sme(start, species=species))
    row = int(np.argmin(start))
    sme.linelist._lines.loc[row, "wlcent"] = 5503.5

    with pytest.raises(ValueError, match="passLineList=True"):
        synthesizer.synthesize_spectrum(sme, passLineList=False, updateLineList=[row])

    assert sme.linelist["wlcent"][row] == 5503.5
    # Passing the whole list again works and sorts it. The stored line ranges do
    # not follow a changed wavelength, so have them computed again.
    sme.line_select_recompute = "always"
    sme = synthesizer.synthesize_spectrum(sme)
    expected, _ = in_order(np.array(sme.linelist["wlcent"]), species=species)
    expected = Synthesizer().synthesize_spectrum(expected)
    np.testing.assert_array_equal(flux(sme), flux(expected))


def test_wavelength_fit_settings():
    solver = SME_Solver()
    names = ["linelist 0 wlcent", "linelist 0 gflog", "linelist 0 excit", "teff"]

    np.testing.assert_array_equal(
        solver.get_step_sizes(names), [0.001, 0.2, 0.001, 10]
    )


def fit_wavelength(true, start, neighbour, true_gf=-2.0, neighbour_gf=-3.0):
    """Fit the line that starts at ``start``; returns the error in A and the sme."""
    species = ["Fe 1", "Fe 1"]
    observed = Synthesizer().synthesize_spectrum(
        in_order([true, neighbour], [true_gf, neighbour_gf], species)[0]
    )
    # the list is sorted to begin with, and the fitted line is found by wavelength
    first = start < neighbour
    waves = [start, neighbour] if first else [neighbour, start]
    gflog = [true_gf, neighbour_gf] if first else [neighbour_gf, true_gf]
    row = 0 if first else 1
    sme = make_sme(waves, gflog, species)
    sme.spec = [flux(observed)]
    sme.uncs = [np.full(WAVE.size, 0.01)]
    sme.mask = [np.full(WAVE.size, 1)]
    sme.cscale_flag, sme.vrad_flag = "none", "none"
    sme = SME_Solver().solve(sme, [f"linelist {row} wlcent"])
    return float(sme.fitresults.values[0]) - true, sme, row


@pytest.mark.parametrize(
    "start, neighbour",
    [
        (-0.030, 1.000),  # an isolated line
        (0.080, 1.000),  # from the red side
        (-0.030, 0.150),
        (-0.030, 0.005),
        (-0.030, 0.0005),  # closer than the finite-difference step
        (-0.030, -0.015),  # the fit has to move past the neighbour, redward
        (0.030, 0.015),  # and blueward
    ],
)
def test_fit_of_a_line_wavelength(start, neighbour):
    true = 5502.5
    error, sme, row = fit_wavelength(true, true + start, true + neighbour)

    assert abs(error) < 5e-4
    # the rows keep their order, also when the fitted line has passed its neighbour
    np.testing.assert_allclose(sme.linelist["wlcent"][1 - row], true + neighbour)
    np.testing.assert_allclose(sme.linelist["wlcent"][row], true + error)
    # and the result can be synthesized again
    Synthesizer().synthesize_spectrum(sme)


@pytest.mark.parametrize("start", [-0.100, 0.080])
def test_fit_of_a_weak_line_does_not_stop_early(start):
    """The step tolerance is relative to the wavelength itself."""
    true = 5502.5
    error, _, _ = fit_wavelength(
        true, true + start, true + 1.0, true_gf=-3.5, neighbour_gf=-3.5
    )

    assert abs(error) < 5e-4
