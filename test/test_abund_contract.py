"""What users can rely on in `Abund.A`, `.xh`, `.xm` and `.pattern`.

These are the standard ways of reading and writing abundances. The internals
may change; the values asserted here must not. All numbers are written out, so
that no test derives its expectation from the code under test.
"""

from copy import copy
from pathlib import Path

import numpy as np
import pytest

from pysme.abund import Abund, elements
from pysme.sme import SME_Structure

DATA = Path(__file__).parent / "data"
# Solar values of the patterns used below, on the H = 12 scale
GREVESSE2007 = {"He": 10.93, "Li": 1.05, "Mg": 7.53, "Ca": 6.31}
ASPLUND2009 = {"Mg": 7.60, "Ca": 6.34}


def values(abund, element="Mg"):
    return (
        abund.A[element],
        abund.xh[element],
        abund.xm[element],
        abund.pattern[element],
    )


@pytest.mark.parametrize("monh", [-2.0, 0.0, 0.5])
def test_meaning_of_the_views(monh):
    abund = Abund(monh=monh, pattern="grevesse2007")
    solar = GREVESSE2007["Mg"]
    # A, [X/H], [X/M], and the stored value without [M/H]
    assert values(abund) == pytest.approx((solar + monh, monh, 0, solar))
    abund.xm["Mg"] = 0.4
    assert values(abund) == pytest.approx(
        (solar + monh + 0.4, monh + 0.4, 0.4, solar + 0.4)
    )
    # A is what the synthesis receives
    assert abund(type="H=12", raw=True)[elements.index("Mg")] == pytest.approx(
        solar + monh + 0.4
    )


@pytest.mark.parametrize("view, value", [("A", 5.93), ("xh", -1.6), ("xm", 0.4)])
def test_writing_any_view_gives_the_same_state(view, value):
    abund = Abund(monh=-2, pattern="grevesse2007")
    getattr(abund, view)["Mg"] = value
    assert values(abund) == pytest.approx((5.93, -1.6, 0.4, 7.93))


@pytest.mark.parametrize("view, value", [("A", 5.93), ("xh", -1.6), ("xm", 0.4)])
def test_changing_monh_keeps_x_over_m(view, value):
    """Also for an abundance that was set as an absolute value"""
    abund = Abund(monh=-2, pattern="grevesse2007")
    getattr(abund, view)["Mg"] = value
    abund.monh = -1.5
    assert values(abund) == pytest.approx((6.43, -1.1, 0.4, 7.93))


def test_lithium_follows_monh_like_any_metal():
    abund = Abund(monh=-2, pattern="grevesse2007")
    abund.A["Li"] = 2.2
    abund.monh = -1.5
    assert abund.A["Li"] == pytest.approx(2.7)


@pytest.mark.parametrize("element", ["H", "He"])
def test_hydrogen_and_helium_do_not_follow_monh(element):
    abund = Abund(monh=-2, pattern="grevesse2007")
    expected = 12.0 if element == "H" else GREVESSE2007["He"]
    for monh in (-2, 0.5):
        abund.monh = monh
        assert abund.A[element] == pytest.approx(expected)
        assert abund.pattern[element] == pytest.approx(expected)
    with pytest.raises(ValueError):
        abund.xm[element]


@pytest.mark.parametrize(
    "name, solar", [("grevesse2007", GREVESSE2007), ("asplund2009", ASPLUND2009)]
)
def test_reference_is_fixed_when_the_object_is_created(name, solar):
    abund = Abund(monh=-2, pattern=name)
    abund.A["Mg"] = 5.93
    abund.pattern["Ca"] = 6.9
    abund.monh = -1
    for element in ("Mg", "Ca"):
        assert abund.reference[element] == pytest.approx(solar[element])
        assert abund.solar[element] == pytest.approx(solar[element])
        assert abund.xh[element] == pytest.approx(abund.A[element] - solar[element])
    with pytest.raises(TypeError):
        abund.reference["Mg"] = 7.0


def test_own_pattern_is_its_own_reference():
    own = Abund(monh=0, pattern="grevesse2007")(raw=True)
    own[elements.index("Mg")] += 0.4
    abund = Abund(monh=-2, pattern=own, type="H=12")
    assert values(abund) == pytest.approx((5.93, -2, 0, 7.93))
    with pytest.raises(ValueError):
        abund.solar["Mg"]


def test_copy_and_sme_file_keep_the_views(tmp_path):
    sme = SME_Structure()
    sme.abund = Abund(monh=-2, pattern="asplund2009")
    sme.abund.A["Mg"] = 5.93
    expected = values(sme.abund)
    assert values(copy(sme.abund)) == pytest.approx(expected)
    path = str(tmp_path / "abund.sme")
    sme.save(path)
    restored = SME_Structure.load(path)
    assert restored.monh == pytest.approx(-2)
    assert values(restored.abund) == pytest.approx(expected)
    assert restored.abund.solar["Mg"] == pytest.approx(ASPLUND2009["Mg"])


def test_sme_file_written_by_pysme_1_2_1():
    """Saved with asplund2009, monh = -1.5, A["Ca"] = 5.2 and xm["Mg"] = 0.35"""
    sme = SME_Structure.load(str(DATA / "abund_pysme_1.2.1.sme"))
    assert sme.monh == pytest.approx(-1.5)
    assert values(sme.abund, "Mg") == pytest.approx((6.45, -1.15, 0.35, 7.95))
    assert values(sme.abund, "Ca") == pytest.approx((5.20, -1.14, 0.36, 6.70))
    assert values(sme.abund, "Fe") == pytest.approx((6.00, -1.50, 0.00, 7.50))
    assert sme.abund.A["He"] == pytest.approx(10.93)
    assert sme.abund.solar["Mg"] == pytest.approx(ASPLUND2009["Mg"])


def test_solver_log_gives_the_abundance_behind_a_free_parameter():
    from pysme.solve import _abundance_log_message

    sme = SME_Structure()
    sme.abund = Abund(monh=-1, pattern="grevesse2007")
    # the solver's value of "abund Ca" is the pattern, without [M/H]
    sme.abund.pattern["Ca"] = 6.6
    assert _abundance_log_message(sme, "Abund ca") == (
        "Ca used in synthesis: A = 5.6000, [Ca/M] = +0.2900"
    )
    assert _abundance_log_message(sme, "abund He") == (
        f"He used in synthesis: A = {sme.abund.A['He']:.4f}"
    )
