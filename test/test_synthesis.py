# -*- coding: utf-8 -*-
# TODO implement synthesis tests
from copy import deepcopy
import os
import warnings
import numpy as np
import pandas as pd
import pytest

from pysme import util
from pysme.abund import Abund
from pysme.atmosphere.krzfile import KrzFile
from pysme.iliffe_vector import Iliffe_vector
from pysme.linelist.linelist import LineList
from pysme.nlte import NLTE
from pysme.sme import SME_Structure as SME_Struct
from pysme.synthesize import (
    Synthesizer,
    _build_smelib_line_index_map,
    _compute_linelist_hash,
    _compute_almax_lineinfo_for_sme,
    _load_lineinfo_cache_file,
    _hydrogen_line_settings,
    _hydrogen_line_state,
    synthesize_spectrum,
)
from .conftest import skipif_smelib


@skipif_smelib
def test_synthesis_simple(sme_2segments):
    sme = sme_2segments
    sme2 = synthesize_spectrum(sme)

    # Check if a result is there it has the expected data type
    assert sme2.synth is not None
    assert isinstance(sme2.synth, Iliffe_vector)
    assert np.all(sme2.synth.ravel() != 0)

    assert sme.wave is not None
    assert isinstance(sme2.wave, Iliffe_vector)
    assert np.issubdtype(sme2.wave.dtype, np.floating)
    assert np.all(sme2.wave.ravel() != 0)

    assert sme.spec is None


@skipif_smelib
def test_synthesis_segment(sme_2segments):
    sme = sme_2segments
    # Out of range
    with pytest.raises(IndexError):
        synthesize_spectrum(sme, segments=[3])

    with pytest.raises(IndexError):
        synthesize_spectrum(sme, segments=[-1])

    sme2 = synthesize_spectrum(sme, segments=[0])
    assert len(sme2.synth[0]) != 0
    assert len(sme2.synth[1]) == 0
    assert np.allclose(sme2.wran, np.array([[6550.0, 6560.0], [6560.0, 6574.0]]))

    assert len(sme2.wave[0]) != 0
    assert len(sme2.wave[1]) == 0

    assert sme2.wave.shape[0] == 2
    assert sme2.wave.shape[1][1] == 0

    orig = np.copy(sme2.synth[0])
    sme2 = synthesize_spectrum(sme2, segments=[1])

    assert sme2.wave.shape[1][0] != 0
    assert sme2.wave.shape[1][1] != 0

    assert np.all(sme2.synth[0] == orig)


@skipif_smelib
def test_default_almax_first_transfer_matches_cached_recompute(sme_2segments):
    sme_2segments.line_select_recompute = "if_stale"
    first = synthesize_spectrum(sme_2segments)
    first_profiles = [np.asarray(profile).copy() for profile in first.synth]

    second = synthesize_spectrum(first)

    assert all(
        np.array_equal(reference, np.asarray(recomputed))
        for reference, recomputed in zip(first_profiles, second.synth)
    )


@skipif_smelib
def test_abundance_only_prepared_state_matches_full_reinput(sme_2segments):
    synth = Synthesizer()
    sme_2segments.line_select_recompute = "if_stale"
    synth.synthesize_spectrum(sme_2segments)

    sme_2segments.abund.A["Fe"] += 0.05
    prepared = synth.synthesize_spectrum(
        sme_2segments,
        updateStructure=False,
        reuse_wavelength_grid=True,
        passLineList=False,
        passAtmosphere=False,
        passAbund=True,
    )
    sme_2segments.line_select_recompute = "always"
    reference = synth.synthesize_spectrum(
        sme_2segments,
        updateStructure=False,
        reuse_wavelength_grid=True,
        passLineList=True,
        passAtmosphere=True,
    )

    assert all(
        np.array_equal(np.asarray(candidate), np.asarray(expected))
        for candidate, expected in zip(prepared[1], reference[1])
    )


class _DummyDLL:
    def __init__(self, transf_wave=None, discard_mask=None, nlte_flags=None):
        self.last_wave = "unset"
        self.last_nwmax = None
        self.transf_wave = transf_wave
        self.discard_mask = discard_mask
        self.nlte_flags = nlte_flags
        self._nlines = 0
        self.continuum_scattering_source_modes = []
        self.line_updates = []
        self.events = []

    def SetLibraryPath(self):
        return None

    def InputWaveRange(self, *_):
        self.events.append("InputWaveRange")
        return None

    def InputModel(self, *_):
        self.events.append("InputModel")
        return None

    def InputAbund(self, *_):
        self.events.append("InputAbund")
        return None

    def Ionization(self, *_):
        self.events.append("Ionization")
        return None

    def SetVWscale(self, *_):
        return None

    def SetH2broad(self, *_):
        return None

    def Opacity(self):
        self.events.append("Opacity")
        return None

    def SetLineInfoMode(self, *_):
        self.events.append("SetLineInfoMode")
        return None

    def InputLinePrecomputedInfo(self, *_):
        self.events.append("InputLinePrecomputedInfo")
        return None

    def SetHydrogenProfileMode(self, profile="convolved"):
        self.h_settings = dict(getattr(self, "h_settings", {}), profile=profile)

    def SetHydrogenOccupation(self, enabled=False, neutral_scale=0.0):
        self.h_settings = dict(getattr(self, "h_settings", {}),
                               occupation=(bool(enabled), float(neutral_scale)))

    def SetWavelengthMedium(self, medium):
        self.h_settings = dict(getattr(self, "h_settings", {}), medium=medium)

    def SetContinuumScatteringSourceMode(self, mode):
        self.continuum_scattering_source_modes.append(int(mode))
        return None

    def InputLineList(self, linelist):
        if self.discard_mask is None:
            discard_mask = np.zeros(len(linelist), dtype=bool)
        else:
            discard_mask = np.asarray(self.discard_mask, dtype=bool)
            if discard_mask.shape != (len(linelist),):
                raise ValueError("test discard mask does not match line list")
        self._nlines = int(np.count_nonzero(~discard_mask))
        return discard_mask

    def UpdateLineList(self, atomic, species, index):
        self.line_updates.append(
            (
                np.asarray(atomic).copy(),
                np.asarray(species).copy(),
                np.asarray(index).copy(),
            )
        )

    def Transf(self, mu, accrt, accwi, keep_lineop, wave=None, nwmax=None):
        self.events.append("Transf")
        self.last_wave = wave
        self.last_nwmax = nwmax
        self.transf_h_settings = dict(getattr(self, "h_settings", {}))
        if wave is None:
            if self.transf_wave is None:
                wint = np.linspace(5000.0, 5001.0, 5)
            else:
                wint = np.asarray(self.transf_wave, dtype=float)
        else:
            wint = np.asarray(wave, dtype=float)
        sint = np.ones((len(mu), len(wint)), dtype=float)
        cint = np.ones((len(mu), len(wint)), dtype=float)
        return len(wint), wint, sint, cint

    def CentralDepth(self, mu, accrt):
        self.central_depth_h_settings = dict(getattr(self, "h_settings", {}))
        return np.zeros(0, dtype=float)

    def GetLineRange(self):
        return np.zeros((0, 2), dtype=float)

    def ALMAXRange(self, accrt):
        self.events.append("ALMAXRange")
        self.almax_h_settings = dict(getattr(self, "h_settings", {}))
        return np.zeros(self._nlines), np.zeros((self._nlines, 2))

    def GetNLTEflags(self):
        if self.nlte_flags is None:
            return np.zeros(self._nlines, dtype=bool)
        flags = np.asarray(self.nlte_flags, dtype=bool)
        if flags.shape != (self._nlines,):
            raise ValueError("test NLTE flags do not match retained lines")
        return flags

    def ResetDepartureCoefficients(self):
        self.nlte_flags = None


def _minimal_sme():
    sme = SME_Struct()
    sme.wran = [[5000.0, 5001.0]]
    sme.vsini = 0.0
    sme.vmac = 0.0
    sme.vrad_flag = "none"
    sme.specific_intensities_only = True
    sme.normalize_by_continuum = True
    return sme


def _set_minimal_species_linelist(sme, species):
    sme.linelist._lines = pd.DataFrame(
        {
            "species": list(species),
            "wlcent": np.full(len(species), 6562.8, dtype=float),
        }
    )
    sme.line_ion_mask = np.zeros(len(species), dtype=bool)


def _continuum_scattering_sme(cwd, spherical=False):
    sme = SME_Struct()
    sme.teff = 5750
    sme.logg = 4.5
    sme.vmic = 2.0
    sme.vmac = 0.0
    sme.vsini = 0.0
    sme.abund = Abund(monh=0, pattern="asplund2009")
    sme.linelist = LineList()
    sme.linelist.add("Fe 1", 5502.9931, 0.9582, -3.047, 7.19, -6.22, 239.249)
    sme.linelist.add("Cr 2", 5503.5955, 4.1682, -2.117, 8.37, -6.49, 195.248)
    sme.atmo = KrzFile(os.path.join(cwd, "testatmo1.krz"))
    sme.atmo.method = "embedded"
    if spherical:
        sme.atmo.geom = "SPH"
        sme.atmo.radius = 10.0
        sme.atmo.height = np.linspace(4e7, 0.0, len(sme.atmo.rhox))
    else:
        sme.atmo.geom = "PP"
    sme.wran = [[5500.0, 5600.0]]
    sme.wint = [np.linspace(5500.0, 5600.0, 41)]
    sme.mu = [1.0]
    sme.vrad_flag = "none"
    sme.cscale_flag = "none"
    sme.specific_intensities_only = True
    return sme


def _synthesize_continuum_with_mode(synth, sme, mode):
    one = deepcopy(sme)
    one.continuum_scattering_source = mode
    out = synth.synthesize_spectrum(one, passNLTE=False)
    return np.asarray(out.wint[0]), np.asarray(out.cint[0])


def test_build_smelib_line_index_map_compacts_retained_rows():
    mapping = _build_smelib_line_index_map([False, True, False, True, False])

    assert np.array_equal(mapping, np.array([0, -1, 1, -1, 2]))


def test_synthesis_passes_compact_line_index_map_to_nlte(monkeypatch):
    dll = _DummyDLL(discard_mask=[False, True, False, False])
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    _set_minimal_species_linelist(sme, ["Fe 1", "Ni 7", "Li 1", "Ti 1"])
    captured = {}

    def capture_update(self, sme_obj, dll_obj, lfs_nlte, line_index_map=None):
        captured["line_index_map"] = np.asarray(line_index_map).copy()
        return sme_obj

    monkeypatch.setattr(type(sme.nlte), "update_coefficients", capture_update)

    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passNLTE=True,
        updateStructure=False,
    )

    assert np.array_equal(captured["line_index_map"], np.array([0, -1, 1, 2]))
    assert np.array_equal(sme.line_ion_mask, [False, True, False, False])


def test_reused_linelist_maps_incremental_updates_to_smelib_indices():
    dll = _DummyDLL(discard_mask=[False, True, False, False])
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    _set_minimal_species_linelist(sme, ["Fe 1", "Ni 7", "Li 1", "Ti 1"])

    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passNLTE=False,
        updateStructure=False,
    )
    synth.synthesize_spectrum(
        sme,
        passLineList=False,
        passAtmosphere=False,
        passNLTE=False,
        updateStructure=False,
        updateLineList=[1, 2, 3],
    )

    assert len(dll.line_updates) == 1
    atomic, species, indices = dll.line_updates[0]
    assert atomic.shape[0] == 3
    assert np.array_equal(species, ["Fe 1", "Li 1", "Ti 1"])
    assert np.array_equal(indices, [1, 2])


def test_pass_abund_updates_eos_without_reinputting_model():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passAbund=True,
        passNLTE=False,
        updateStructure=False,
    )

    assert "InputModel" not in dll.events
    assert dll.events.count("InputAbund") == 1
    assert dll.events.count("Ionization") == 1


def test_dynamic_synthesis_maps_selected_and_discarded_lines(monkeypatch):
    dll = _DummyDLL(
        discard_mask=[True, False, False],
        nlte_flags=[True, False],
    )
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.specific_intensities_only = False
    sme.wave = np.linspace(5000.0, 5001.0, 11)
    _set_minimal_species_linelist(sme, ["Ni 7", "Li 1", "Ti 1", "Fe 1"])
    sme.linelist._lines["central_depth"] = [0.2, 0.2, 0.2, 0.0]
    sme.linelist._lines["line_range_s"] = [4999.0, 4999.0, 4999.0, np.nan]
    sme.linelist._lines["line_range_e"] = [5002.0, 5002.0, 5002.0, np.nan]
    sme.linelist._lines["strong"] = [True, True, True, False]
    sme.line_select_method = "cdr"
    sme.ipres = 1e9
    sme.linelist.cdr_paras = np.array([sme.teff, sme.logg, sme.monh, sme.vmic])
    sme.linelist.cdr_paras_h_line_state = _hydrogen_line_state(sme)
    sme.linelist.cdr_paras_thres["strong_depth"] = sme.strong_depth_thres
    sme.linelist.cdr_paras_thres["strong_bin_width"] = sme.strong_bin_width
    captured = {}

    def capture_update(self, sme_obj, dll_obj, lfs_nlte, line_index_map=None):
        captured["line_index_map"] = np.asarray(line_index_map).copy()
        return sme_obj

    monkeypatch.setattr(type(sme.nlte), "update_coefficients", capture_update)

    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passNLTE=True,
        updateStructure=True,
        linelist_mode="dynamic",
    )

    assert np.array_equal(sme.linelist["use_indices"], [True, True, True, False])
    assert np.array_equal(captured["line_index_map"], [-1, 0, 1])
    assert np.array_equal(sme.line_ion_mask, [True, False, False, False])
    assert np.array_equal(sme.nlte.flags, [False, True, False, False])
    assert np.array_equal(sme.linelist["nlte_flag"], [-1, 1, 0, -1])

    captured.clear()
    synth.synthesize_spectrum(
        sme,
        passLineList=False,
        passAtmosphere=False,
        passNLTE=True,
        updateStructure=False,
    )
    assert np.array_equal(captured["line_index_map"], [-1, 0, 1])


def test_synthesize_segment_prefers_user_wint_over_cache():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    user_wint = np.linspace(5000.0, 5001.0, 7)
    cached_wint = np.linspace(5000.0, 5001.0, 9)
    sme.wint = user_wint
    synth.wint[0] = cached_wint.copy()

    synth.synthesize_segment(sme, 0, reuse_wavelength_grid=True)

    assert np.allclose(dll.last_wave, user_wint)
    assert np.allclose(synth.wint[0], cached_wint)


def test_synthesize_segment_uses_cache_when_user_wint_missing():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    cached_wint = np.linspace(5000.0, 5001.0, 9)
    synth.wint[0] = cached_wint

    synth.synthesize_segment(sme, 0, reuse_wavelength_grid=True)

    assert np.allclose(dll.last_wave, cached_wint)


def test_synthesize_segment_populates_cache_when_no_wint_available():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    synth.synthesize_segment(sme, 0, reuse_wavelength_grid=True)

    assert dll.last_wave is None
    assert 0 in synth.wint
    assert np.allclose(synth.wint[0], np.linspace(5000.0, 5001.0, 5))


def test_synthesize_segment_sizes_line_rich_adaptive_transfer_storage():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.wran = [[4800.0, 5600.0]]
    sme.linelist._lines = pd.DataFrame(
        {"wlcent": np.linspace(4800.0, 5600.0, 300_000)}
    )

    synth.synthesize_segment(sme, 0, reuse_wavelength_grid=False)

    assert dll.last_wave is None
    assert dll.last_nwmax > 600_000


def test_synthesize_segment_resamples_line_and_continuum_before_flux_integration(
    monkeypatch,
):
    irregular = np.array([5000.0, 5000.08, 5000.31, 5000.57, 5001.0])
    dll = _DummyDLL(transf_wave=irregular)
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.specific_intensities_only = False

    sint_raw = np.vstack(
        [
            1.0 + (imu + 1) * (irregular - irregular[0]) ** 2
            for imu in range(sme.nmu)
        ]
    )
    cint_raw = np.vstack(
        [2.0 + (imu + 1) * (irregular - irregular[0]) for imu in range(sme.nmu)]
    )

    def transf(mu, accrt, accwi, keep_lineop, wave=None, nwmax=None):
        wint = irregular if wave is None else np.asarray(wave, dtype=float)
        assert np.array_equal(wint, irregular)
        return len(wint), wint, sint_raw.copy(), cint_raw.copy()

    monkeypatch.setattr(dll, "Transf", transf)
    integrated = []

    def record_integrate(mu, intensities, deltav, vsini, vrt, **kwargs):
        integrated.append(np.asarray(intensities).copy())
        return np.mean(intensities, axis=0)

    monkeypatch.setattr(synth, "integrate_flux", record_integrate)
    wgrid, _ = synth.new_wavelength_grid(irregular)

    synth.synthesize_segment(sme, 0, reuse_wavelength_grid=False)

    assert len(integrated) == 2
    expected_continuum = synth._resample_mu_intensities(
        irregular, cint_raw, wgrid
    )
    expected_line = synth._resample_mu_intensities(irregular, sint_raw, wgrid)
    assert np.array_equal(integrated[0], expected_continuum)
    assert np.array_equal(integrated[1], expected_line)
    assert integrated[0].shape[1] == wgrid.size


def test_contribution_function_uses_mu_area_integration_without_depth_resampling():
    mu = np.array([0.2, 0.7, 1.0])
    contribution = np.array(
        [
            [1.0, 2.0, 4.0, 8.0],
            [3.0, 5.0, 7.0, 9.0],
            [2.0, 6.0, 10.0, 14.0],
        ]
    )

    result = Synthesizer._integrate_mu_areas(mu, contribution)

    projected_radius = np.sqrt(1.0 - mu * mu)
    order = np.argsort(projected_radius)
    projected_radius = projected_radius[order]
    boundaries = np.sqrt(
        0.5 * (projected_radius[:-1] ** 2 + projected_radius[1:] ** 2)
    )
    boundaries = np.concatenate(([0.0], boundaries, [1.0]))
    weights = boundaries[1:] ** 2 - boundaries[:-1] ** 2
    expected = np.pi * np.sum(
        weights[:, None] * contribution[order], axis=0
    )

    assert np.array_equal(result, expected)
    assert result.shape == (contribution.shape[1],)


def test_hydrogen_settings_are_set_for_native_calls(monkeypatch):
    """The hydrogen-line settings are set in SMElib before the native synthesis
    and line-info calls; the environment is not used."""
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.h_line_profile = "legacy"
    sme.h_occupation = True
    sme.h_occupation_neutral_scale = 0.5
    monkeypatch.setenv("PYSME_H_STARK_CONVOLUTION", "convolution")

    synth.synthesize_segment(sme, 0)

    expected = {"profile": "legacy", "occupation": (True, 0.5), "medium": "air"}
    assert dll.transf_h_settings == expected
    assert dll.central_depth_h_settings == expected
    assert os.environ["PYSME_H_STARK_CONVOLUTION"] == "convolution"


def test_h_stark_convolution_is_deprecated(caplog):
    """h_stark_convolution='convolution' only warns; it does not change the settings."""
    dll = _DummyDLL()
    sme = _minimal_sme()
    sme.h_stark_convolution = "convolution"
    _hydrogen_line_settings.warned = False
    with caplog.at_level("WARNING"):
        with _hydrogen_line_settings(sme, dll):
            pass
    assert "no effect" in caplog.text
    assert dll.h_settings == {"profile": "convolved", "occupation": (False, 0.0), "medium": "air"}


def test_almax_worker_sets_hydrogen_settings(monkeypatch):
    dll = _DummyDLL()
    monkeypatch.setattr(Synthesizer, "get_dll", lambda self, dll_id=None: dll)
    monkeypatch.setattr(Synthesizer, "get_atmosphere", lambda self, sme: sme)
    sme = _minimal_sme()
    sme.h_occupation = True
    sme.atmo.method = "embedded"
    sme.linelist._lines = pd.DataFrame(
        {"species": ["H 1"], "wlcent": [5000.0]}
    )

    _compute_almax_lineinfo_for_sme(sme)

    assert dll.almax_h_settings["occupation"] == (True, 0.0)


def test_lineinfo_cache_follows_the_hydrogen_settings(tmp_path):
    sme = _minimal_sme()
    sme.linelist._lines = pd.DataFrame(
        {"species": ["H 1"], "wlcent": [5000.0], "atomic": [1.0]}
    )
    default_state = _hydrogen_line_state(sme)
    sme.h_occupation = True
    occupation_state = _hydrogen_line_state(sme)
    default_hash = _compute_linelist_hash(sme.linelist, default_state)
    occupation_hash = _compute_linelist_hash(sme.linelist, occupation_state)
    assert occupation_hash != default_hash
    # caches from before the hydrogen-line state was part of the digest are not selected
    assert default_hash != _compute_linelist_hash(sme.linelist)

    cache = tmp_path / "cdr_cache.npz"
    np.savez_compressed(
        cache,
        line_info=np.array([[0.0, 0.1, 4999.9, 5000.1]]),
        method=np.array("cdr"),
        linelist_hash=np.array(default_hash),
        n_lines_total=np.array(1),
        h_line_state=np.array(default_state),
    )
    _load_lineinfo_cache_file(cache, "cdr", default_hash, 1, default_state)
    with pytest.raises(ValueError, match="h_line_state mismatch"):
        _load_lineinfo_cache_file(cache, "cdr", default_hash, 1, occupation_state)
    old = tmp_path / "old_cache.npz"
    np.savez_compressed(
        old,
        line_info=np.array([[0.0, 0.1, 4999.9, 5000.1]]),
        method=np.array("cdr"),
        linelist_hash=np.array(default_hash),
        n_lines_total=np.array(1),
    )
    with pytest.raises(ValueError, match="no h_line_state"):
        _load_lineinfo_cache_file(old, "cdr", default_hash, 1, default_state)


@pytest.mark.parametrize("method,metric", [("cdr", "central_depth"), ("almax", "almax_ratio")])
def test_switching_hydrogen_settings_invalidates_lineinfo(monkeypatch, method, metric):
    sme = _minimal_sme()
    default_state = _hydrogen_line_state(sme)
    sme.h_occupation = True
    sme.line_select_method = method
    sme.line_select_policy = "strict"
    sme.line_select_recompute = "if_stale"
    sme.linelist._lines = pd.DataFrame(
        {
            "species": ["H 1"],
            "wlcent": [5000.0],
            metric: [0.02],
            "line_range_s": [4999.9],
            "line_range_e": [5000.1],
            "strong": [True],
        }
    )
    if method == "cdr":
        sme.linelist.cdr_paras = np.array([sme.teff, sme.logg, sme.monh, sme.vmic])
        sme.linelist.cdr_paras_h_line_state = default_state
    else:
        sme.linelist.almax_paras = np.array(
            [sme.teff, sme.logg, sme.monh, sme.vmic, sme.accrt, sme.accrt, 0.0, 0.2]
        )
        sme.linelist.almax_paras_h_line_state = default_state

    called = {"count": 0}

    def fail_if_not_invalidated(self, sme, **kwargs):
        called["count"] += 1
        raise RuntimeError("settings switch invalidated line info")

    monkeypatch.setattr(Synthesizer, f"update_{method}", fail_if_not_invalidated)
    synth = Synthesizer(dll=_DummyDLL())

    with pytest.raises(RuntimeError, match="settings switch"):
        synth.synthesize_spectrum(
            sme,
            passLineList=False,
            passAtmosphere=False,
            passNLTE=False,
            updateStructure=False,
        )
    assert called["count"] == 1


def test_default_almax_uses_main_dll_immediately_before_first_transf():
    dll = _DummyDLL(discard_mask=[False, True])
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    _set_minimal_species_linelist(sme, ["Fe 1", "Ni 7"])

    assert sme.line_select_method == "almax"
    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passNLTE=False,
        updateStructure=False,
    )

    relevant = [
        event
        for event in dll.events
        if event in {"Opacity", "ALMAXRange", "InputLinePrecomputedInfo", "Transf"}
    ]
    assert relevant == ["Opacity", "ALMAXRange", "InputLinePrecomputedInfo", "Transf"]
    assert np.isfinite(sme.linelist["almax_ratio"][0])
    assert np.isnan(sme.linelist["almax_ratio"][1])


def test_abundance_change_recomputes_almax_after_input_abund():
    dll = _DummyDLL()
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    synth.synthesize_spectrum(
        sme,
        passAtmosphere=False,
        passNLTE=False,
        updateStructure=False,
    )
    previous_abund = np.asarray(sme.linelist.almax_abund).copy()

    dll.events.clear()
    synth.synthesize_spectrum(
        sme,
        passLineList=False,
        passAtmosphere=False,
        passAbund=True,
        passNLTE=False,
        updateStructure=False,
    )
    assert "ALMAXRange" not in dll.events

    sme.abund.A["Fe"] += 0.2
    dll.events.clear()
    synth.synthesize_spectrum(
        sme,
        passLineList=False,
        passAtmosphere=False,
        passAbund=True,
        passNLTE=False,
        updateStructure=False,
    )

    relevant = [
        event
        for event in dll.events
        if event
        in {
            "InputAbund",
            "Ionization",
            "Opacity",
            "ALMAXRange",
            "InputLinePrecomputedInfo",
            "Transf",
        }
    ]
    assert relevant == [
        "InputAbund",
        "Ionization",
        "Opacity",
        "ALMAXRange",
        "InputLinePrecomputedInfo",
        "Transf",
    ]
    assert not np.array_equal(previous_abund, sme.linelist.almax_abund)
    assert np.array_equal(
        np.asarray(sme.linelist.almax_abund),
        np.asarray(sme.abund(type="H=12", raw=True)),
        equal_nan=True,
    )


def test_specific_intensities_only_updates_sme_and_trims_to_wran():
    dll = _DummyDLL(transf_wave=np.linspace(4999.5, 5001.5, 9))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    out = synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )

    assert out is sme
    assert hasattr(sme, "wint")
    assert hasattr(sme, "sint")
    assert hasattr(sme, "cint")

    w = np.asarray(sme.wint[0], dtype=float)
    sint = np.asarray(sme.sint[0], dtype=float)
    cint = np.asarray(sme.cint[0], dtype=float)

    assert w.size > 0
    assert sint.size > 0
    assert cint.size > 0
    assert np.all(w >= 5000.0)
    assert np.all(w <= 5001.0)
    assert w.size < 9
    assert sint.shape == (len(sme.mu), w.size)
    assert cint.shape == (len(sme.mu), w.size)


def test_synthesize_spectrum_sets_continuum_scattering_source_mode_each_time():
    dll = _DummyDLL(transf_wave=np.linspace(5000.0, 5001.0, 5))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    sme.continuum_scattering_source = False
    synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )
    sme.continuum_scattering_source = True
    synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )
    sme.continuum_scattering_source = False
    synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )

    assert dll.continuum_scattering_source_modes == [0, 1, 0]


@skipif_smelib
def test_high_level_continuum_scattering_source_off_on_off_pp():
    sme = _continuum_scattering_sme(os.path.dirname(__file__), spherical=False)
    synth = Synthesizer()

    wave_off_1, cont_off_1 = _synthesize_continuum_with_mode(synth, sme, False)
    wave_on, cont_on = _synthesize_continuum_with_mode(synth, sme, True)
    wave_off_2, cont_off_2 = _synthesize_continuum_with_mode(synth, sme, False)

    assert np.allclose(wave_on, wave_off_1)
    assert np.allclose(wave_off_2, wave_off_1)
    assert np.all(np.isfinite(cont_off_1))
    assert np.all(np.isfinite(cont_on))
    assert np.all(np.isfinite(cont_off_2))
    assert np.allclose(cont_off_2, cont_off_1, rtol=0, atol=0)
    assert not np.allclose(cont_on, cont_off_1, rtol=1e-8, atol=0)


@skipif_smelib
def test_high_level_continuum_scattering_source_spherical_on():
    sme = _continuum_scattering_sme(os.path.dirname(__file__), spherical=True)
    synth = Synthesizer()

    wave_off, cont_off = _synthesize_continuum_with_mode(synth, sme, False)
    wave_on, cont_on = _synthesize_continuum_with_mode(synth, sme, True)
    wave_off_2, cont_off_2 = _synthesize_continuum_with_mode(synth, sme, False)

    assert np.allclose(wave_on, wave_off)
    assert np.allclose(wave_off_2, wave_off)
    assert cont_on.shape == cont_off.shape
    assert np.all(np.isfinite(cont_off))
    assert np.all(np.isfinite(cont_on))
    assert np.all(np.isfinite(cont_off_2))
    assert np.allclose(cont_off_2, cont_off, rtol=0, atol=0)
    assert not np.allclose(cont_on, cont_off, rtol=1e-8, atol=0)


def test_profile_nlte_h_summary_uses_default_provider(monkeypatch):
    dll = _DummyDLL(transf_wave=np.linspace(6550.0, 6575.0, 9))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.wran = [[6550.0, 6575.0]]
    sme.specific_intensities_only = False
    sme.profile_nlte.enabled = True
    sme.profile_nlte.element = "H"
    _set_minimal_species_linelist(sme, ["H 1"])

    monkeypatch.setattr(
        Synthesizer,
        "get_H_3dnlte_correction_rbf",
        lambda self, sme: np.ones((len(sme.mu), len(np.asarray(util.lambda_H_3DNLTE)))),
    )

    out = synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )

    summary = out.profile_nlte.summary
    assert summary["requested"] is True
    assert summary["applied"] is True
    assert summary["element"] == "H"
    assert summary["provider"] == "pysme_h_3dnlte_rbf"
    assert summary["species"] == "H 1"
    assert summary["profile_kind"] == "intensity_ratio"
    assert summary["data_key"] == "data.hlineprof"
    assert summary["data_source"] == "lineprof.dat"
    assert summary["parameter_axes"] == ["teff", "logg", "monh", "mu"]
    assert summary["reference_label"] == "Amarsi et al. (2018, A&A, 615, A139)"
    assert "Amarsi2018Balmer3DNLTE" in summary["citation_info"]
    assert summary["fallback_reason"] is None
    assert summary["applied_windows_air"] == [[6550.0, 6575.0]]


def test_profile_nlte_summary_skips_when_species_missing():
    dll = _DummyDLL(transf_wave=np.linspace(6550.0, 6575.0, 9))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.wran = [[6550.0, 6575.0]]
    sme.specific_intensities_only = False
    sme.profile_nlte.enabled = True
    sme.profile_nlte.element = "H"
    _set_minimal_species_linelist(sme, ["Fe 1"])

    out = synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )

    summary = out.profile_nlte.summary
    assert summary["requested"] is True
    assert summary["applied"] is False
    assert summary["fallback"] is True
    assert summary["fallback_reason"] == "no_matching_species_in_linelist"


def test_profile_nlte_warning_when_species_missing(caplog):
    dll = _DummyDLL(transf_wave=np.linspace(6550.0, 6575.0, 9))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.wran = [[6550.0, 6575.0]]
    sme.specific_intensities_only = False
    sme.profile_nlte.enabled = True
    sme.profile_nlte.element = "H"
    _set_minimal_species_linelist(sme, ["Fe 1"])

    with caplog.at_level("WARNING", logger="pysme.synthesize"):
        synth.synthesize_spectrum(
            sme,
            segments=[0],
            passAtmosphere=False,
            passNLTE=False,
        )

    assert "was requested but not applied" in caplog.text
    assert "does not contain species 'H 1'" in caplog.text


def test_profile_nlte_legacy_tdnlte_h_maps_to_profile_summary(monkeypatch):
    dll = _DummyDLL(transf_wave=np.linspace(6550.0, 6575.0, 9))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()
    sme.wran = [[6550.0, 6575.0]]
    sme.specific_intensities_only = False
    sme.tdnlte_H = True
    _set_minimal_species_linelist(sme, ["H 1"])

    monkeypatch.setattr(
        Synthesizer,
        "get_H_3dnlte_correction_rbf",
        lambda self, sme: np.ones((len(sme.mu), len(np.asarray(util.lambda_H_3DNLTE)))),
    )

    out = synth.synthesize_spectrum(
        sme,
        segments=[0],
        passAtmosphere=False,
        passNLTE=False,
    )

    summary = out.profile_nlte.summary
    assert summary["requested"] is True
    assert summary["applied"] is True
    assert summary["element"] == "H"
    assert summary["provider"] == "pysme_h_3dnlte_rbf"


def _flag_strong_lines_by_bins_reference(wl, depth, bin_width=0.2, threshold=0.001):
    wl = np.asarray(wl, dtype=float)
    depth = np.asarray(depth, dtype=float)

    invalid_depth = ~np.isfinite(depth)
    depth_sanitized = np.where(invalid_depth, 0.0, depth)
    depth_sanitized = np.where(depth_sanitized > 0, depth_sanitized, 0.0)

    wl_min, wl_max = wl.min(), wl.max()
    edges = np.arange(wl_min, wl_max + bin_width, bin_width)
    bin_idx = np.searchsorted(edges, wl, side="right") - 1

    order = np.lexsort((depth_sanitized, bin_idx))
    bin_sorted = bin_idx[order]
    depth_sorted = depth_sanitized[order]

    starts = np.r_[0, np.flatnonzero(np.diff(bin_sorted)) + 1]
    counts = np.diff(np.r_[starts, depth_sorted.size])
    csum = np.cumsum(depth_sorted)
    group_start = np.repeat(starts, counts)
    local = csum.copy()
    nonzero_start = group_start > 0
    local[nonzero_start] -= csum[group_start[nonzero_start] - 1]
    keep_sorted = local > threshold

    keep = np.empty_like(keep_sorted)
    keep[order] = keep_sorted
    keep[invalid_depth] = False
    return keep


def test_flag_strong_lines_by_bins_matches_reference():
    rng = np.random.default_rng(42)
    n = 5000
    wl = rng.uniform(6000.0, 6030.0, n)
    depth = rng.uniform(-1e-4, 2e-3, n)

    # Inject special values and repeated wavelengths to stress boundary handling.
    depth[rng.choice(n, size=300, replace=False)] = 0.0
    depth[rng.choice(n, size=100, replace=False)] = np.nan
    wl[:20] = np.linspace(6005.0, 6006.9, 20)

    for bin_width in [0.2, 0.03]:
        for threshold in [1e-3, 0.0, -1e-4]:
            got = Synthesizer.flag_strong_lines_by_bins(
                wl, depth, bin_width=bin_width, threshold=threshold
            )
            ref = _flag_strong_lines_by_bins_reference(
                wl, depth, bin_width=bin_width, threshold=threshold
            )
            assert np.array_equal(got, ref)


def test_flag_strong_lines_by_bins_valid_mask_matches_sliced_call():
    rng = np.random.default_rng(7)
    n = 8000
    wl = rng.uniform(5000.0, 5100.0, n)
    depth = rng.uniform(-5e-5, 2e-3, n)
    depth[rng.choice(n, size=200, replace=False)] = np.nan
    valid_mask = rng.random(n) > 0.3

    got = Synthesizer.flag_strong_lines_by_bins(
        wl,
        depth,
        bin_width=0.2,
        threshold=1e-3,
        valid_mask=valid_mask,
    )
    ref_sub = _flag_strong_lines_by_bins_reference(
        wl[valid_mask],
        depth[valid_mask],
        bin_width=0.2,
        threshold=1e-3,
    )
    ref = np.zeros(n, dtype=bool)
    ref[valid_mask] = ref_sub

    assert np.array_equal(got, ref)


# Continuum-scattering mode 0/1/2 (continuum_scattering_mode).
def _continuum_scattering_sme_blue(cwd):
    """Plane-parallel case in a blue window where scattering matters."""
    sme = _continuum_scattering_sme(cwd, spherical=False)
    sme.linelist = LineList()
    sme.linelist.add("Fe 1", 3700.0, 0.9582, -3.047, 7.19, -6.22, 239.249)
    sme.linelist.add("Cr 2", 3720.0, 4.1682, -2.117, 8.37, -6.49, 195.248)
    sme.wran = [[3650.0, 3750.0]]
    sme.wint = [np.linspace(3650.0, 3750.0, 41)]
    return sme


def _synthesize_intensities_with_mode(synth, sme, mode, use_alias=False):
    one = deepcopy(sme)
    if use_alias:
        one.continuum_scattering_source = bool(mode)
    else:
        one.continuum_scattering_mode = int(mode)
    out = synth.synthesize_spectrum(one, passNLTE=False)
    return (
        np.asarray(out.wint[0]),
        np.asarray(out.sint[0]),
        np.asarray(out.cint[0]),
    )


def test_synthesize_spectrum_passes_integer_scattering_mode():
    dll = _DummyDLL(transf_wave=np.linspace(5000.0, 5001.0, 5))
    synth = Synthesizer(dll=dll)
    sme = _minimal_sme()

    for mode in (0, 1, 2, 0):
        sme.continuum_scattering_mode = mode
        synth.synthesize_spectrum(
            sme,
            segments=[0],
            passAtmosphere=False,
            passNLTE=False,
        )

    assert dll.continuum_scattering_source_modes == [0, 1, 2, 0]


@skipif_smelib
def test_continuum_scattering_mode_aliases_are_bitwise_identical():
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    synth = Synthesizer()

    default = _synthesize_intensities_with_mode(synth, sme, 0)
    alias_off = _synthesize_intensities_with_mode(synth, sme, 0, use_alias=True)
    mode_one = _synthesize_intensities_with_mode(synth, sme, 1)
    with pytest.warns(DeprecationWarning, match="continuum_scattering_mode = 2"):
        alias_on = _synthesize_intensities_with_mode(synth, sme, 1, use_alias=True)

    assert all(np.array_equal(left, right) for left, right in zip(default, alias_off))
    assert all(np.array_equal(left, right) for left, right in zip(mode_one, alias_on))


@skipif_smelib
def test_continuum_scattering_mode_two_runs_and_changes_blue_spectrum():
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    synth = Synthesizer()

    wave_zero, line_zero, cont_zero = _synthesize_intensities_with_mode(synth, sme, 0)
    wave_two, line_two, cont_two = _synthesize_intensities_with_mode(synth, sme, 2)

    assert np.array_equal(wave_two, wave_zero)
    assert np.all(np.isfinite(line_two))
    assert np.all(np.isfinite(cont_two))
    assert not np.allclose(line_two / cont_two, line_zero / cont_zero, rtol=1e-8, atol=0)


MODE_TWO_IGNORED = "continuum_scattering_mode = 2 has no effect"
MODE_TWO_NEEDS_SAFE = r"sme\.nlte\.safe_interpolation = True"


def _inject_departures(monkeypatch, coefficient_values):
    def load(self, sme, dll, lfs_nlte, line_index_map=None):
        dll.ResetDepartureCoefficients()
        values = coefficient_values(self.safe_interpolation)
        if values is not None:
            b = np.broadcast_to(values, (len(sme.atmo.temp), 2)).copy()
            dll.InputDepartureCoefficients(b, 0)
        return sme

    monkeypatch.setattr(NLTE, "update_coefficients", load)


def _intensities(result):
    return result.wint[0], result.sint[0], result.cint[0]


@skipif_smelib
@pytest.mark.parametrize("mode", [0, 2])
@pytest.mark.parametrize("separate_almax", [False, True], ids=["deferred", "separate"])
def test_model_reinput_without_passing_nlte_retains_departures(
    monkeypatch, mode, separate_almax,
):
    loads = []

    def coefficients(safe):
        loads.append(safe)
        return 0.85, 1.15

    _inject_departures(monkeypatch, coefficients)
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.continuum_scattering_mode = mode
    sme.nlte.safe_interpolation = True
    sme.line_select_recompute = "always"
    synth = Synthesizer()
    dll = synth.get_dll()

    try:
        first = tuple(a.copy() for a in _intensities(synth.synthesize_spectrum(sme)))
        resident = dll.GetDepartureCoefficients(0).copy()
        if separate_almax:
            # Standalone preselection leaves its own line list resident, so only
            # the coefficients are checked: they must not be dropped.
            synth.update_almax(sme, parallel=False, chunk_size=1)
            assert np.any(dll.GetNLTEflags())
            np.testing.assert_array_equal(dll.GetDepartureCoefficients(0), resident)
            return
        result = synth.synthesize_spectrum(
            sme, passLineList=False, passAtmosphere=True, passNLTE=False,
        )
        assert loads == [True]
        np.testing.assert_array_equal(dll.GetNLTEflags(), [True, False])
        np.testing.assert_array_equal(dll.GetDepartureCoefficients(0), resident)
        for before, after in zip(first, _intensities(result)):
            np.testing.assert_array_equal(before, after)
    finally:
        dll.ResetDepartureCoefficients()


@skipif_smelib
def test_mode_two_nlte_safe_off_uses_mode_zero_for_every_segment(monkeypatch):
    _inject_departures(monkeypatch, lambda safe: (0.85, 1.15))
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.wran = [[3650.0, 3710.0], [3710.0, 3750.0]]
    sme.wint = [np.linspace(*bounds, 41) for bounds in sme.wran]
    two = deepcopy(sme)
    two.continuum_scattering_mode = 2

    with pytest.warns(UserWarning, match=MODE_TWO_NEEDS_SAFE) as caught:
        Synthesizer().synthesize_spectrum(two)

    assert len(caught) == 1
    assert two.continuum_scattering_mode == 2
    Synthesizer().synthesize_spectrum(sme)
    for key in ("wint", "sint", "cint"):
        for left, right in zip(two[key], sme[key]):
            np.testing.assert_array_equal(left, right)


@skipif_smelib
def test_mode_two_nlte_unit_departures_equal_lte(monkeypatch):
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.continuum_scattering_mode = 2
    sme.nlte.safe_interpolation = True
    synth = Synthesizer()
    lte = _intensities(synth.synthesize_spectrum(deepcopy(sme)))
    _inject_departures(monkeypatch, lambda safe: (1.0, 1.0))
    nlte = _intensities(synth.synthesize_spectrum(sme))

    assert np.any(synth.get_dll().GetNLTEflags())
    np.testing.assert_array_equal(nlte[0], lte[0])
    np.testing.assert_allclose(nlte[1], lte[1], rtol=1e-12, atol=0)
    np.testing.assert_array_equal(nlte[2], lte[2])


@skipif_smelib
def test_mode_two_safe_toggle_reloads_resident_legacy_departures(monkeypatch):
    calls = []

    def coefficients(safe):
        calls.append(safe)
        return (1.0, 1.0) if safe else (-1.0, 1.0)

    _inject_departures(monkeypatch, coefficients)
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.line_select_method = "internal"
    sme.continuum_scattering_mode = 2
    with pytest.warns(UserWarning, match=MODE_TWO_NEEDS_SAFE):
        Synthesizer().synthesize_spectrum(sme)

    sme.nlte.safe_interpolation = True
    synth = Synthesizer()
    result = synth.synthesize_spectrum(
        sme, passLineList=False, passAtmosphere=False, passNLTE=False
    )

    assert calls == [False, True]
    assert np.any(synth.get_dll().GetNLTEflags())
    assert np.isfinite(result.sint[0]).all()


@skipif_smelib
@pytest.mark.parametrize(
    ("values", "quantity"),
    [((-1.0, 1.0), "departure coefficient"), ((1.0, 1e12), "thermal opacity")],
)
def test_mode_two_safe_invalid_nlte_raises_and_recovers(monkeypatch, values, quantity):
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    if quantity == "thermal opacity":
        sme.linelist = LineList()
        sme.linelist.add("Fe 1", 16000.0, 0.9582, -1.0, 7.19, -6.22, 239.249)
        sme.wran = [[15990.0, 16010.0]]
        sme.wint = [np.linspace(15990.0, 16010.0, 41)]
    sme.continuum_scattering_mode = 2
    sme.nlte.safe_interpolation = True
    synth = Synthesizer()
    expected = _intensities(synth.synthesize_spectrum(deepcopy(sme)))

    _inject_departures(monkeypatch, lambda safe: values)
    with pytest.raises(RuntimeError) as caught:
        synth.synthesize_spectrum(sme)
    message = str(caught.value)
    for part in (quantity, "depth", "continuum_scattering_mode = 0"):
        assert part in message
    assert sme.sint is None

    _inject_departures(monkeypatch, lambda safe: None)
    for left, right in zip(_intensities(synth.synthesize_spectrum(sme)), expected):
        np.testing.assert_array_equal(left, right)


@skipif_smelib
def test_mode_two_invalid_nlte_propagates_from_solve(monkeypatch):
    from pysme.solve import solve

    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.specific_intensities_only = False
    sme.line_select_method = "internal"
    sme.continuum_scattering_mode = 2
    sme.nlte.safe_interpolation = True
    sme.wave = sme.wint
    sme.spec = [np.ones(len(sme.wave[0]))]
    _inject_departures(monkeypatch, lambda safe: (-1.0, 1.0))

    with pytest.raises(RuntimeError, match="departure coefficient"):
        solve(sme, ["teff"])


@skipif_smelib
def test_mode_two_nlte_without_native_capability_warns(monkeypatch):
    from pysme.sme_synth import SME_DLL

    monkeypatch.setattr(SME_DLL, "GetContinuumScatteringCapabilities", lambda self: "LTE")
    _inject_departures(monkeypatch, lambda safe: (1.0, 1.0))
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.continuum_scattering_mode = 2
    sme.nlte.safe_interpolation = True
    with pytest.warns(UserWarning, match=MODE_TWO_IGNORED) as caught:
        Synthesizer().synthesize_spectrum(sme)
    assert len(caught) == 1


@skipif_smelib
def test_mode_two_in_lte_does_not_warn():
    sme = _continuum_scattering_sme_blue(os.path.dirname(__file__))
    sme.continuum_scattering_mode = 2
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        Synthesizer().synthesize_spectrum(sme)

    assert not [w for w in caught if MODE_TWO_IGNORED in str(w.message)]


def test_mode_two_reports_clear_error_for_old_smelib(monkeypatch):
    import pysme.sme_synth as sme_synth_module

    class OldSMElib:
        @staticmethod
        def SetContinuumScatteringSourceMode(mode):
            raise RuntimeError("continuum scattering mode must be 0 or 1")

    monkeypatch.setattr(sme_synth_module, "_smelib", OldSMElib())
    dll = sme_synth_module.SME_DLL.__new__(sme_synth_module.SME_DLL)

    with pytest.raises(RuntimeError, match=r"mode 2 requires SMElib >= 6\.13\.21"):
        dll.SetContinuumScatteringSourceMode(2)

