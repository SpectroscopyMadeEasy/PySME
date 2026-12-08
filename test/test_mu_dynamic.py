# -*- coding: utf-8 -*-
"""Tests for dynamical mu-spacing (sme.mu_dynamic, sme.nmu_dyn)."""
from copy import deepcopy
import os

import numpy as np
import pytest

from pysme.abund import Abund
from pysme.atmosphere.atmosphere import Atmosphere, AtmosphereError
from pysme.atmosphere.interpolation import AtmosphereInterpolator
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure as SME_Struct
from pysme.synthesize import Synthesizer, _resolve_nmu_dyn
from .conftest import skipif_smelib
from .test_dll import (  # noqa: F401
    abund,
    atmo,
    cwd,
    grav,
    libsme,
    linelist,
    teff,
    vturb,
    vw_scale,
    wfirst,
    wlast,
)
from .test_largefilestorage import lfs_atmo, skipif_lfs  # noqa: F401
from .test_sme_structure import filename  # noqa: F401
from .test_synthesis import _DummyDLL, _continuum_scattering_sme, _minimal_sme


def test_mu_dynamic_field(filename):
    sme = SME_Struct()

    assert sme.mu_dynamic is False
    sme.mu_dynamic = True
    assert sme.mu_dynamic is True
    sme.mu_dynamic = False
    assert sme.mu_dynamic is False
    sme.mu_dynamic = 1
    assert sme.mu_dynamic is True
    sme.mu_dynamic = 0
    assert sme.mu_dynamic is False

    sme.mu_dynamic = True
    sme.save(filename)
    loaded = SME_Struct.load(filename)
    assert loaded.mu_dynamic is True


def test_nmu_dyn_field_is_unvalidated_at_assignment(filename):
    """nmu_dyn is only validated inside dynamically_update_mu, the first time
    it's actually used with mu_dynamic=True -- see the _resolve_nmu_dyn tests
    below for that validation. At assignment time, any value is accepted."""
    sme = SME_Struct()

    assert np.array_equal(sme.nmu_dyn, [15, 15])

    sme.nmu_dyn = [5, 4]
    assert np.array_equal(sme.nmu_dyn, [5, 4])

    # Malformed values are accepted with no error, since nmu_dyn is ignored
    # entirely while mu_dynamic is False (the default).
    sme.nmu_dyn = "not a valid nmu_dyn"
    assert sme.nmu_dyn == "not a valid nmu_dyn"
    sme.nmu_dyn = None
    assert sme.nmu_dyn is None

    sme.nmu_dyn = [5, 4]
    sme.save(filename)
    loaded = SME_Struct.load(filename)
    assert np.array_equal(loaded.nmu_dyn, [5, 4])


@skipif_smelib
def test_mu_dynamic_updates_mu_during_real_synthesis():
    sme = _continuum_scattering_sme(os.path.dirname(__file__), spherical=True)
    sme.mu_dynamic = True
    sme.nmu_dyn = [4, 3]
    synth = Synthesizer()

    result = synth.synthesize_spectrum(sme, passNLTE=False)

    mu = np.asarray(result.mu)
    assert mu.shape == (7,)
    assert np.all(np.isfinite(mu))
    assert np.all((mu >= 0) & (mu <= 1))
    assert np.all(np.diff(mu) <= 0)
    assert not np.array_equal(mu, np.array([1.0]))


@skipif_smelib
def test_mu_dynamic_false_leaves_mu_as_given():
    sme = _continuum_scattering_sme(os.path.dirname(__file__), spherical=True)
    original_mu = np.array(sme.mu)
    synth = Synthesizer()

    result = synth.synthesize_spectrum(sme, passNLTE=False)

    assert np.array_equal(np.asarray(result.mu), original_mu)


def _make_dynamic_mu_atmo(ndep=11, radius=10.0):
    """Minimal spherical atmosphere for dynamically_update_mu, with height
    decreasing from the outermost (index 0) to the innermost (index ndep-1)
    layer, matching test_dll.py's spherical-atmo-construction idiom."""
    atmo = Atmosphere()
    atmo.geom = "SPH"
    atmo.radius = radius
    atmo.height = np.linspace(4e7, 0.0, ndep)
    atmo.temp = np.linspace(6000.0, 4000.0, ndep)
    return atmo


@pytest.mark.parametrize(
    "nmu_dyn,expected",
    [
        ((10, 10), (10, 10)),
        ([10, 10], (10, 10)),
        (np.array([10, 10]), (10, 10)),
        (["10", "10"], (10, 10)),
    ],
)
def test_resolve_nmu_dyn_accepts_valid_input(nmu_dyn, expected):
    assert _resolve_nmu_dyn(nmu_dyn) == expected


@pytest.mark.parametrize(
    "nmu_dyn",
    [
        [0, 10],
        [-1, 10],
        None,
        [10, 10, 10],
        10,
        "abc",
        [10.7, 10.2],
        ["10.5", "10"],
    ],
)
def test_resolve_nmu_dyn_rejects_invalid_input(nmu_dyn):
    with pytest.raises(ValueError):
        _resolve_nmu_dyn(nmu_dyn)


def test_resolve_nmu_dyn_accepts_exactly_musize_rays():
    assert _resolve_nmu_dyn([38, 39]) == (38, 39)


@pytest.mark.parametrize("nmu_dyn", [[40, 40], [77, 1], [1, 77]])
def test_resolve_nmu_dyn_rejects_more_than_musize_rays(nmu_dyn):
    with pytest.raises(ValueError, match="at most 77"):
        _resolve_nmu_dyn(nmu_dyn)


def test_dynamically_update_mu_rejects_more_than_musize_rays():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo()
    sme.nmu_dyn = [40, 40]
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(ValueError, match="at most 77"):
        synth.dynamically_update_mu(sme)


@skipif_smelib
def test_mu_dynamic_ray_limit_raises_before_transf():
    # Without the check, [40, 40] reached SMElib's Transf and failed there.
    sme = _continuum_scattering_sme(os.path.dirname(__file__), spherical=True)
    sme.mu_dynamic = True
    sme.nmu_dyn = [40, 40]

    with pytest.raises(ValueError, match="at most 77"):
        Synthesizer().synthesize_spectrum(sme, passNLTE=False)


@pytest.mark.parametrize("nmu_dyn", [[1, 1], [10, 10], [38, 39], [23, 54]])
def test_dynamically_update_mu_matches_smelib_grazing_classification(nmu_dyn):
    # SMElib calls a ray grazing when its impact parameter
    # P = R_top * sqrt(1 - mu^2) is larger than the radius of the deepest layer.
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo(ndep=56, radius=1e11)
    sme.nmu_dyn = nmu_dyn
    Synthesizer(dll=_DummyDLL()).dynamically_update_mu(sme)

    height = np.asarray(sme.atmo.height)
    radius = sme.atmo.radius
    impact = (radius + height[0]) * np.sqrt(1 - np.asarray(sme.mu) ** 2)
    n_non_grazing, n_grazing = nmu_dyn
    assert np.count_nonzero(impact < radius + height[-1]) == n_non_grazing
    assert np.count_nonzero(impact > radius + height[-1]) == n_grazing
    # No ray turns in the top interval, where SMElib returns zero intensity
    assert np.all(impact < radius + height[1])


def test_dynamically_update_mu_accepts_one_grazing_ray_per_interval():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo(ndep=11)
    sme.nmu_dyn = [1, 9]
    Synthesizer(dll=_DummyDLL()).dynamically_update_mu(sme)

    mu = np.asarray(sme.mu)
    assert mu.shape == (10,)
    assert np.unique(mu).size == 10


def test_dynamically_update_mu_rejects_more_grazing_rays_than_intervals():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo(ndep=11)
    sme.nmu_dyn = [1, 10]
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(ValueError, match="at most 9"):
        synth.dynamically_update_mu(sme)


# Convergence of dynamical mu-spacing on spherical MARCS giants. Errors are the
# largest difference from a 77-ray reference ([40, 37], the most SMElib allows),
# in the continuum-normalized spectrum (what fits use) and in the absolute
# continuum. 0.1% in normalized flux is below the noise for S/N up to ~1000.
# Continuum level offsets come mostly from the non-grazing rays and are absorbed
# by continuum normalization, so the continuum gets a looser 0.5% limit.
# Measured for [10, 10], [15, 15], [20, 20], [30, 30] (normalized / continuum):
#   4800/3.0, core-limited:      3.1e-4 1.4e-4 7.6e-5 2.2e-5 /
#                                2.6e-3 1.2e-3 6.3e-4 1.8e-4
#   3600/-0.5, grazing-limited:  1.3e-3 8.6e-4 4.4e-4 8.1e-5 /
#                                4.0e-4 6.5e-5 6.7e-6 2.6e-5
# At the tip the continuum error drops below the reference's own accuracy
# (~4e-5) from 20x20 on, so only the normalized error must keep decreasing.
CONVERGENCE_NMU_DYN = [[10, 10], [15, 15], [20, 20], [30, 30]]


@skipif_smelib
@skipif_lfs
@pytest.mark.parametrize("teff,logg", [(4800, 3.0), (3600, -0.5)])
def test_mu_dynamic_converges_on_rgb_models(lfs_atmo, teff, logg):
    interpolator = AtmosphereInterpolator(
        depth="RHOX", interp="RHOX", geom="SPH", lfs_atmo=lfs_atmo
    )
    atmo = interpolator.interp_atmo_grid("marcs2014.sav", teff, logg, 0.0)
    atmo.method = "embedded"
    linelist = ValdFile(os.path.join(os.path.dirname(__file__), "testcase3.lin"))

    def synthesize(nmu_dyn):
        sme = SME_Struct()
        sme.teff, sme.logg, sme.vmic = teff, logg, 2.0
        sme.vmac, sme.vsini = 0.0, 0.0
        sme.abund = Abund(monh=0.0, pattern="asplund2009")
        sme.linelist = linelist
        sme.atmo = deepcopy(atmo)
        sme.wran = [[6436.0, 6444.0]]
        sme.wint = [np.linspace(6436.5, 6443.5, 1401)]
        sme.vrad_flag = "none"
        sme.cscale_flag = "none"
        sme.normalize_by_continuum = False
        sme.mu_dynamic = True
        sme.nmu_dyn = nmu_dyn
        out = Synthesizer().synthesize_spectrum(sme, passNLTE=False)
        return np.asarray(out.synth[0]), np.asarray(out.cont[0])

    flux_ref, cont_ref = synthesize([40, 37])
    norm_err, cont_err = [], []
    for nmu_dyn in CONVERGENCE_NMU_DYN:
        flux, cont = synthesize(nmu_dyn)
        norm_err.append(np.max(np.abs(flux / cont - flux_ref / cont_ref)))
        cont_err.append(np.max(np.abs(cont - cont_ref) / cont_ref))

    default = CONVERGENCE_NMU_DYN.index([15, 15])
    assert norm_err[default] < 1e-3
    assert cont_err[default] < 5e-3
    assert np.all(np.diff(norm_err) < 0)


def test_dynamically_update_mu_requires_spherical_geometry():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo()
    sme.atmo.geom = "PP"
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(AtmosphereError, match="spherical"):
        synth.dynamically_update_mu(sme)


def test_dynamically_update_mu_requires_height_and_radius():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo()
    sme.atmo.height = None
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(AtmosphereError, match="height"):
        synth.dynamically_update_mu(sme)


def test_dynamically_update_mu_computes_valid_mu_list():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo(ndep=21)
    sme.nmu_dyn = [5, 4]
    synth = Synthesizer(dll=_DummyDLL())

    synth.dynamically_update_mu(sme)

    mu = np.asarray(sme.mu)
    assert mu.shape == (9,)
    assert np.all(np.isfinite(mu))
    assert np.all((mu >= 0) & (mu <= 1))
    assert np.all(np.diff(mu) <= 0)


def test_dynamically_update_mu_propagates_invalid_nmu_dyn():
    sme = _minimal_sme()
    sme.atmo = _make_dynamic_mu_atmo()
    sme.nmu_dyn = [0, 10]
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(ValueError):
        synth.dynamically_update_mu(sme)


def test_dynamic_mu_list_is_invariant_to_order(
    libsme,
    linelist,
    teff,
    grav,
    vturb,
    atmo,
    abund,
    vw_scale,
    wfirst,
    wlast,
):
    """dynamically_update_mu's grazing+non-grazing mu list, like any mu
    array, must give order-invariant synthesis results (see
    test_adaptive_grid_is_invariant_to_mu_order in test_dll.py)."""
    model_atmo = deepcopy(atmo)
    model_atmo.geom = "SPH"
    model_atmo.radius = 10.0
    model_atmo.height = np.linspace(4e7, 0.0, len(model_atmo.rhox))

    sme = SME_Struct()
    sme.atmo = model_atmo
    sme.nmu_dyn = [4, 3]
    Synthesizer(dll=libsme).dynamically_update_mu(sme)
    mu_forward = np.asarray(sme.mu)
    mu_reverse = mu_forward[::-1].copy()

    libsme.SetLibraryPath()
    libsme.InputLineList(linelist)
    libsme.InputModel(teff, grav, vturb, model_atmo)
    libsme.InputAbund(abund)
    libsme.Ionization(0)
    libsme.SetVWscale(vw_scale)
    libsme.SetH2broad()
    libsme.InputWaveRange(wfirst, wlast)
    libsme.Opacity()

    args = {"accrt": 1e-6, "accwi": 1e-4}
    nw_forward, wave_forward, synth_forward, cont_forward = libsme.Transf(
        mu_forward, **args
    )
    nw_reverse, wave_reverse, synth_reverse, cont_reverse = libsme.Transf(
        mu_reverse, **args
    )

    assert nw_reverse == nw_forward
    assert np.array_equal(wave_reverse, wave_forward)
    assert np.array_equal(synth_reverse[::-1], synth_forward)
    assert np.array_equal(cont_reverse[::-1], cont_forward)
