# -*- coding: utf-8 -*-
"""An NLTE element stays set up when a line list has none of its lines (#81)."""
import numpy as np

from pysme.nlte import Grid
from pysme.synthesize import Synthesizer, synthesize_spectrum

from .test_largefilestorage import skipif_lfs
from .test_nlte import (
    _FakeLineList,
    _FakeSME,
    _make_grid_for_matching_cache,
    make_minimum_structure,
)

GRID = "marcs2012p_t1.0_Ca.grd"


def _make(nlte=True):
    sme = make_minimum_structure()
    if nlte:
        sme.nlte.set_nlte("Ca", GRID)
    return sme


def _is_ca(linelist):
    return np.char.startswith(np.asarray(linelist["species"]).astype(str), "Ca ")


@skipif_lfs
def test_element_is_used_again_after_a_line_list_without_its_lines():
    reference = np.array(synthesize_spectrum(_make()).synth[0])
    lte = np.array(synthesize_spectrum(_make(nlte=False)).synth[0])
    assert np.max(np.abs(reference - lte)) > 1e-4  # NLTE matters here

    sme = _make()
    full = sme.linelist
    synthesizer = Synthesizer()
    sme.linelist = full[np.flatnonzero(~_is_ca(full))]
    sme = synthesizer.synthesize_spectrum(sme)
    assert list(sme.nlte.elements) == ["Ca"]

    sme.linelist = full
    sme = synthesizer.synthesize_spectrum(sme)
    np.testing.assert_allclose(sme.synth[0], reference, rtol=0, atol=1e-10)


@skipif_lfs
def test_central_depths_do_not_depend_on_the_chunks():
    """update_cdr synthesizes the line list in chunks, most of them without Ca"""
    depths = {}
    for chunk in ("one", "many"):
        sme = _make()
        assert not _is_ca(sme.linelist)[0]  # the first chunk has no Ca line
        sme.line_select_chunk_size = len(sme.linelist) if chunk == "one" else 1
        sme = Synthesizer().update_cdr(sme)
        depths[chunk] = np.array(sme.linelist["central_depth"])
    np.testing.assert_allclose(depths["many"], depths["one"], rtol=0, atol=1e-5)


def test_a_new_line_table_is_matched_afresh_even_with_a_reused_id(monkeypatch):
    """Python can give a new table the id of one that is gone"""

    def fake_select(self, *_):
        used = bool(np.any(self.species == "Ti 1"))
        return np.array([0]), np.array([[0, 1]]), np.array([used, used])

    monkeypatch.setattr(Grid, "select_energies", fake_select)
    monkeypatch.setattr("pysme.nlte.id", lambda obj: 1, raising=False)  # one id for all
    grid = _make_grid_for_matching_cache()

    for species, has_ti in (("Ti 1", True), ("Fe 1", False), ("Ti 1", True)):
        grid.renew_linelist(_FakeSME(_FakeLineList([species])))
        assert grid.iused.any() == has_ti
