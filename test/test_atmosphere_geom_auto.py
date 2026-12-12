# -*- coding: utf-8 -*-
"""sme.atmo.geom = None, the default, chooses the geometry at every interpolation (#44)."""
import numpy as np
import pytest

from pysme.atmosphere.atmosphere import Atmosphere
from pysme.sme import SME_Structure as SME_Struct
from pysme.sme_synth import SME_DLL
from pysme.synthesize import Synthesizer

from .test_largefilestorage import skipif_lfs

GIANT = (4500, 1.5)  # spherical models only
DWARF = (5750, 4.5)  # plane-parallel and spherical neighbours: plane-parallel
BOUNDARY = (5060, 3.6)


def test_default_is_automatic():
    atmo = SME_Struct().atmo
    assert atmo.geom is None
    assert not atmo.geom_auto


@pytest.mark.parametrize("value", ["PP", "SPH", None])
def test_a_geometry_set_by_hand_is_not_automatic(value):
    atmo = Atmosphere(geom="SPH", geom_auto=True)
    assert atmo.geom_auto

    atmo.geom = value

    assert atmo.geom == value
    assert not atmo.geom_auto


def test_a_refused_value_changes_nothing():
    atmo = Atmosphere(geom="SPH", geom_auto=True)

    with pytest.raises(ValueError):
        atmo.geom = "typo"

    assert atmo.geom == "SPH"
    assert atmo.geom_auto


def test_object_pickled_without_the_field():
    atmo = Atmosphere(geom="PP")
    del atmo.__dict__["_geom_auto"]  # as unpickled from PySME 1.3

    assert atmo.geom_auto is False


def test_the_order_of_the_arguments_does_not_matter():
    assert Atmosphere(geom_auto=True, geom="SPH").geom_auto
    assert Atmosphere(geom="SPH", geom_auto=True).geom_auto


def test_saved_structure_stays_automatic(tmp_path):
    sme = SME_Struct()
    sme.atmo.geom = "SPH"
    sme.atmo.geom_auto = True
    path = str(tmp_path / "geom.sme")
    sme.save(path)

    loaded = SME_Struct.load(path)

    assert loaded.atmo.geom == "SPH"
    assert loaded.atmo.geom_auto


def _structure(star, geom=None):
    sme = SME_Struct()
    sme.teff, sme.logg = star
    sme.atmo.source = "marcs2014.sav"
    sme.atmo.geom = geom
    return sme


def _assert_same_atmosphere(sme, reference):
    assert sme.atmo.geom == reference.atmo.geom
    np.testing.assert_array_equal(sme.atmo.temp, reference.atmo.temp)
    np.testing.assert_array_equal(sme.atmo.rhox, reference.atmo.rhox)


@skipif_lfs
@pytest.mark.parametrize(
    "first, second",
    [(GIANT, DWARF), (DWARF, GIANT), (BOUNDARY, BOUNDARY)],
    ids=["giant then dwarf", "dwarf then giant", "boundary star twice"],
)
def test_second_interpolation_chooses_again(first, second):
    synthesizer = Synthesizer()
    sme = synthesizer.get_atmosphere(_structure(first))
    assert sme.atmo.geom in ("PP", "SPH")  # the geometry of the model

    sme.teff, sme.logg = second
    sme = synthesizer.get_atmosphere(sme)

    _assert_same_atmosphere(sme, Synthesizer().get_atmosphere(_structure(second)))


@skipif_lfs
def test_a_chosen_geometry_stays():
    synthesizer = Synthesizer()
    sme = synthesizer.get_atmosphere(_structure(GIANT, geom="SPH"))
    sme = synthesizer.get_atmosphere(sme)

    assert sme.atmo.geom == "SPH"
    assert not sme.atmo.geom_auto


@skipif_lfs
def test_explicit_model_input_takes_none_as_plane_parallel(require_smelib):
    model = Synthesizer().get_atmosphere(_structure(DWARF, geom="PP")).atmo
    model.geom = None

    SME_DLL().InputModelEx(*DWARF, 1.0, model)
