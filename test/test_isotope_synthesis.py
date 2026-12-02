"""Native and end-to-end regressions for isotope-aware line input."""
import ctypes as ct
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid

from pysme.atmosphere.krzfile import KrzFile
from pysme.isotopes import IsotopeMixture, build_line_input
from pysme.linelist.linelist import LineList
from pysme.linelist.vald import ValdFile
from pysme.sme import SME_Structure
from pysme.sme_synth import SME_DLL
from pysme.synthesize import Synthesizer, _compute_linelist_hash

from .conftest import skipif_smelib, skipif_smelib_isotopes

DATA = Path(__file__).parent
GOLD = json.loads((DATA / "data/isotopes/reference_values.json").read_text())
RARE = "(13)C(14)N"
MAIN = "(12)C(14)N"


def model(lines, wave=None):
    sme = SME_Structure()
    sme.atmo = KrzFile(str(DATA / "testatmo1.krz"))
    sme.atmo.method = "embedded"
    sme.teff, sme.logg = sme.atmo.teff, sme.atmo.logg
    sme.vmic, sme.vmac, sme.vsini = 0.7, 0., 0.
    sme.linelist = lines
    sme.wave = [np.linspace(6436., 6441., 501) if wave is None else wave]
    sme.wint = [np.asarray(sme.wave[0]).copy()]
    sme.line_select_method = "internal"
    sme.accrt = 1e-6
    return sme


def components(ion=False):
    frame = pd.DataFrame(dict(species=["Fe 1", "CN 1", "CN 1", "Ca 1"],
                              wlcent=[6437., 6438., 6439., 6440.],
                              gflog=[-1., -1., -1., -1.], excit=[2.5, .5, .5, 2.5],
                              gamrad=7., gamqst=-6., gamvw=-7.5,
                              atom_number=[26., 0., 0., 20.], ionization=1.,
                              gf_basis="intrinsic", isotope_label=["", MAIN, RARE, ""]))
    if ion:
        frame.loc[4] = frame.iloc[0]
        frame.loc[4, ["species", "wlcent", "ionization"]] = ["Fe 6", 6438.5, 6.]
    # Duplicate index labels make accidental pandas alignment visible.
    frame.index = [0] * len(frame)
    return LineList(frame, lineformat="short", medium="air")


def ratio(sme, value):
    if sme.isotopes is None:
        sme.isotopes = IsotopeMixture()
    sme.isotopes.set_ratios("C", pivot=12, ratios={13: value})


def flux(synth, sme, **kwargs):
    return np.asarray(synth.synthesize_spectrum(sme, **kwargs).synth[0]).copy()


def same(a, b):
    assert a.shape == b.shape and a.dtype == b.dtype and a.tobytes() == b.tobytes()


@skipif_smelib_isotopes
def test_binding(monkeypatch):
    import pysme.sme_synth as wrapper
    dll = SME_DLL()
    dll.InputLineList(components())
    before = dll.GetIsotopologueState()
    dll.SetIsotopologues(4, [-1, 0, 0, -1], 1, [.2], [32.], [27.])
    state = dll.GetIsotopologueState()
    assert state[:4] == (True, 4, 1, before[3] + 1)
    with pytest.raises(RuntimeError, match="id outside table"):
        dll.SetIsotopologues(4, [2, 0, 0, 0], 1, [.2], [32.], [27.])
    for ids in ([2**40, 0, 0, 0], [0.2]*4, [0]):
        with pytest.raises(ValueError):
            dll.SetIsotopologues(4, ids, 1, [.2], [32.], [27.])
    with pytest.raises(ValueError):
        dll.SetIsotopologues(4, None, 1, [.2], [], [27.])
    assert dll.GetIsotopologueState() == state
    dll.SetIsotopologues(0, None, 0, None, None, None)
    end = dll.GetIsotopologueState()
    assert end[:3] == before[:3] and end[4] == before[4]
    for name, args in [("SetIsotopologues", (0, None, 0, None, None, None)),
                       ("GetIsotopologueState", ()), ("GetIsotopologueDiagnostic", (0, 0))]:
        with monkeypatch.context() as m:
            m.delattr(wrapper._smelib, name)
            dll.InputLineList(components())
            with pytest.raises(RuntimeError, match=name):
                getattr(dll, name)(*args)


@pytest.mark.parametrize("scaled", [True, False])
@skipif_smelib_isotopes
def test_native_gf(scaled, tmp_path):
    base = DATA / "data/isotopes"
    path = base / ("short-all-unscaled.vald" if scaled else "long-all-unscaled.vald")
    # Use the registered 13CN source and the same intrinsic strength in both layouts.
    raw = path.read_text().replace(MAIN, RARE).replace("gf:BRW", "gf:SLRB")
    raw = raw.replace("-1.137", "-3.457") if scaled else raw.replace("-1.131", "-1.500")
    path = tmp_path / "cn.vald"
    path.write_text(raw)
    lines = ValdFile(path)
    inputs = build_line_input(lines, IsotopeMixture())
    dll = SME_DLL()
    discarded = dll.InputLineList(lines, isotope_input=inputs)
    labelled = inputs.table.ids >= 0
    expected = np.where(labelled, lines.gflog_intrinsic, lines.gflog)[~discarded]
    np.testing.assert_allclose(dll.OutputLineList()[:, 1], 10.**expected, rtol=1e-14, atol=0.)
    if scaled:
        assert inputs.atomic[0, 4] - lines.gflog[0] == pytest.approx(1.95716202)


def opacity_cache(sme, dll, name):
    # Independent copy of SMElib's binary32 prepared coefficients, before any
    # subsequent installation frees the arrays. Windows hides data symbols.
    library = ct.CDLL(dll.file)
    rows = (ct.POINTER(ct.c_float) * len(sme.atmo.temp)).in_dll(library, name)
    return np.stack([np.ctypeslib.as_array(row, shape=(len(sme.linelist),)) for row in rows])


@skipif_smelib_isotopes
def test_population_and_integrated_opacity():
    sme = model(components())
    synth = Synthesizer()
    dll = synth.get_dll()
    mix = IsotopeMixture()
    f = GOLD["mixtures"]["AGSS09"]["full_combinations"]["CN"]
    weights = [f["12C-14N"], f["13C-14N"]]
    # Historical gf-only treatment at precisely the same mixture.
    sme.linelist._lines.iloc[1:3, sme.linelist.columns.get_loc("gflog")] += np.log10(weights)
    flux(synth, sme)
    dll.ALMAXRange(sme.accrt)
    if sys.platform != "win32":
        off = [opacity_cache(sme, dll, k) for k in ("LINEOP", "VVOIGT", "AVOIGT")]
    sme.linelist = components()
    sme.isotopes = mix
    flux(synth, sme)
    dll.ALMAXRange(sme.accrt)
    for i, (key, weight) in enumerate(zip(("12C-14N", "13C-14N"), weights), start=1):
        ref = GOLD["isotopologues"]["13C-14N"]
        mass = ref["mass_u"] if i == 2 else 12.0 + ref["mass_inputs_u"]["14N"]
        expected = (ref["A"] * np.exp(ref["harmonic"]["B_K"] / sme.atmo.temp)
                    if i == 2 else np.ones_like(sme.atmo.temp))
        diag = np.array([dll.GetIsotopologueDiagnostic(i, j) for j in range(len(expected))])
        np.testing.assert_allclose(diag[:, 0] / weight, expected, rtol=1e-12)
        np.testing.assert_array_equal(diag[:, 1], mass)
        if sys.platform != "win32":
            # VVOIGT is inverse Doppler width. LINEOP / VVOIGT removes the
            # line-center width factor before comparison with integrated opacity.
            on = [opacity_cache(sme, dll, k) for k in ("LINEOP", "VVOIGT", "AVOIGT")]
            integrated = lambda a: a[0][:, i].astype(float) / a[1][:, i]
            np.testing.assert_allclose(integrated(on) / integrated(off), expected, rtol=3e-7)
            for a, b in zip(off, on):
                same(a[:, [0, 3]], b[:, [0, 3]])


@skipif_smelib_isotopes
def test_resident_ratios_selection_and_identity(monkeypatch):
    sme = model(components(ion=True)[[3, 4, 2, 0, 1]])
    synth = Synthesizer()
    dll = synth.get_dll()
    calls = []
    setter = dll.SetIsotopologues

    def record(n, ids, *rest):
        calls.append(None if ids is None else ids.tolist())
        return setter(n, ids, *rest)
    monkeypatch.setattr(dll, "SetIsotopologues", record)
    sme.line_select_method = "almax"
    threshold = .001
    sme.line_select_almax_threshold = threshold
    sme.linelist._lines.iloc[2, sme.linelist.columns.get_loc("gflog")] = -4.5
    sme.line_select_policy = "strict"
    sme.linelist._lines["strong"] = False
    sme.linelist._lines["line_range_s"] = sme.linelist._lines["line_range_e"] = 0.
    ratio(sme, 90)
    a = flux(synth, sme, linelist_mode="dynamic")
    assert calls == [[-1, 0, 1, -1]]
    assert sme.line_ion_mask.tolist() == [False, True, False, False, False]
    weak = dll.ALMAXRange()[0][2]
    ratio(sme, 3)
    b = flux(synth, sme, passLineList=False, passAtmosphere=False, linelist_mode="dynamic")
    strong = dll.ALMAXRange()[0][2]
    assert strong > 10 * weak and b.min() < 1 and not np.array_equal(a, b)
    assert weak < threshold < strong
    print(f"13CN ALMAX at 90={weak:.10g}, at 3={strong:.10g}, threshold={threshold:.10g}")
    ratio(sme, 90)
    same(a, flux(synth, sme))
    assert calls[-2:] == [None, None]
    cold = model(components())
    cold.linelist._lines.iloc[2, cold.linelist.columns.get_loc("gflog")] = -4.5
    ratio(cold, 3)
    same(b, flux(Synthesizer(), cold))
    # Another synthesis replaced the process-global list. Restore the owner.
    same(a, flux(synth, sme, passLineList=False))
    sme.linelist._lines.iloc[[2, 4], sme.linelist.columns.get_loc("isotope_label")] = [MAIN, RARE]
    swapped = flux(synth, sme, passLineList=False)
    assert calls[-1] is not None and not np.array_equal(a, swapped)
    sme.linelist._lines.iloc[2, sme.linelist.columns.get_loc("gflog")] += .3
    updated = flux(synth, sme, passLineList=False, updateLineList=[2])
    same(updated, flux(synth, sme))
    sme.isotopes = None
    off = flux(synth, sme, passLineList=False)
    same(off, flux(Synthesizer(), sme))


def test_policy(caplog):
    ll = components()
    ll._lines["gf_basis"] = "unknown"
    with pytest.raises(ValueError, match=r"(?s)row 1.*reference weight.*row 2.*reference weight"):
        build_line_input(ll, IsotopeMixture())
    ll._lines["species"] = ["Fe 1", "C2 1", "TiO 1", "CN 1"]
    ll._lines["isotope_label"] = ["", "(12)C(12)C", "(48)TiO", "(13)N"]
    inputs = build_line_input(ll, IsotopeMixture())
    same(inputs.atomic, ll.atomic)
    assert inputs.table.ids.tolist() == [-1]*4
    logs = [r.getMessage() for r in caplog.records if "unsupported isotope" in r.getMessage()]
    assert len(logs) == 1
    assert all(reason + "=1" in logs[0] for reason in ["homonuclear", "partially_labelled", "unparseable"])


@skipif_smelib_isotopes
def test_line_40001_survives_sort_discard_and_incremental_update(monkeypatch):
    small = components()
    # 39,997 out-of-window rows plus four real rows gives 40,001 *retained*.
    # Insert a high ion in the middle and put the rare component last by wavelength.
    filler = small._lines.iloc[np.zeros(39997, dtype=int)].copy()
    filler["wlcent"] = 4900. + .001 * np.arange(len(filler))
    filler["gflog"] = -20.
    lines = components(ion=True)
    lines._lines.iloc[2, lines.columns.get_loc("wlcent")] = 6440.5
    lines._lines = pd.concat([lines._lines, filler])
    sme = model(lines)
    ratio(sme, 3)
    synth = Synthesizer()
    base = flux(synth, sme)
    dll = synth.get_dll()
    assert dll.GetIsotopologueState()[:3] == (True, 40001, 2)
    assert dll.OutputLineList()[-1, 0] == 6440.5
    indices = []
    update = dll.UpdateLineList

    def record(atomic, species, index):
        indices.extend(index)
        return update(atomic, species, index)
    monkeypatch.setattr(dll, "UpdateLineList", record)
    lines._lines.iloc[2, lines.columns.get_loc("gflog")] += .3
    result = flux(synth, sme, passLineList=False, updateLineList=[2])
    assert indices == [40000]
    assert not np.array_equal(result, base)
    same(result, flux(synth, sme))
    reference = model(lines[:4])
    ratio(reference, 3)
    same(result, flux(Synthesizer(), reference))


@pytest.mark.parametrize("method, metric", [("update_almax", "almax_ratio"), ("update_cdr", "central_depth")])
@pytest.mark.parametrize("parallel", [False, True])
@skipif_smelib_isotopes
def test_worker_mapping(method, metric, parallel):
    sme = model(components(ion=True)[[2, 0, 4, 1, 3]])
    ratio(sme, 3)
    synth = Synthesizer()
    # A full-list preparation provides an independent positional mapping.
    reference = model(components())
    ratio(reference, 3)
    flux(synth, reference)
    dll = synth.get_dll()
    if metric == "almax_ratio":
        expected = dll.ALMAXRange(accrt=sme.accrt)[0]
    else:
        expected = dll.CentralDepth(sme.mu, sme.accrt)
    sme.line_select_policy = "strict"
    getattr(synth, method)(sme, chunk_size=3 if parallel else 1, parallel=parallel, n_jobs=2)
    metric_values = sme.linelist[metric]
    assert np.isnan(metric_values[2])
    np.testing.assert_allclose(metric_values[[1, 3, 0, 4]], expected, rtol=1e-11, atol=0.)


@skipif_smelib_isotopes
def test_disk_cache_and_compressed_database(tmp_path):
    sme = model(components())
    ratio(sme, 90)
    synth = Synthesizer()
    # The compressed database predates isotope identities. Even an unavailable
    # database cannot discard a line through this entry point.
    synth.flag_strong_lines_by_database(sme, tmp_path / "legacy")
    assert sme.linelist.strong.all() and np.isposinf(sme.linelist.line_range_e).all()
    synth.update_almax(sme, line_precompute_database=tmp_path, cdr_create=True)
    a = flux(synth, sme)
    ratio(sme, 3)
    with pytest.raises(FileNotFoundError, match="No matching"):
        synth.update_almax(sme, line_precompute_database=tmp_path, mode="nearest", allow_compute=False)
    synth.update_almax(sme, line_precompute_database=tmp_path, cdr_create=True)
    expected = sme.linelist.almax_ratio.copy()
    b = flux(synth, sme)
    assert not np.array_equal(a, b)
    assert len(list(tmp_path.glob("almax_*.npz"))) == 2
    fresh = model(components())
    ratio(fresh, 3)
    restart = Synthesizer()
    restart.update_almax(fresh, line_precompute_database=tmp_path, allow_compute=False)
    np.testing.assert_allclose(fresh.linelist.almax_ratio, expected, rtol=1e-6, atol=6e-7)
    same(b, flux(restart, fresh))
    # Read the cache and transfer in a fresh interpreter with empty native and
    # Python state. It must also see the correct ratio before warming any cache.
    program = """
import sys
sys.path.insert(0, ".")
from test.test_isotope_synthesis import components, model, ratio, flux, Synthesizer, np
sme = model(components())
ratio(sme, 3)
synth = Synthesizer()
synth.update_almax(sme, line_precompute_database=sys.argv[1], allow_compute=False)
np.save(sys.argv[2], flux(synth, sme))
"""
    subprocess.run([sys.executable, "-c", program, str(tmp_path), str(tmp_path / "cold.npy")],
                   cwd=DATA.parent, check=True)
    same(b, np.load(tmp_path / "cold.npy"))

    fresh.linelist = fresh.linelist[[1, 2, 1, 2]]
    def signature():
        inputs = build_line_input(fresh.linelist, fresh.isotopes)
        return _compute_linelist_hash(fresh.linelist, isotope_input=inputs)
    original = signature()
    original_table = build_line_input(fresh.linelist, fresh.isotopes).table
    fresh.linelist._lines.iloc[[2, 3], fresh.linelist.columns.get_loc("isotope_label")] = [RARE, MAIN]
    swapped = build_line_input(fresh.linelist, fresh.isotopes).table
    assert original_table.keys == swapped.keys and original_table.ids.tolist() != swapped.ids.tolist()
    same(original_table.scale, swapped.scale)
    assert signature() != original


@skipif_smelib_isotopes
def test_real_cn_smoke():
    lines = ValdFile(str(DATA / "extract_all.lin"))
    wave_centers = [5000.36053, 5001.46343, 5001.84368, 5003.44237, 5003.77184]
    fractions = GOLD["mixtures"]["AGSS09"]["full_combinations"]["CN"]
    heavy = GOLD["isotopologues"]["13C-14N"]
    for center in wave_centers:
        selected = lines[(lines.species == "CN 1") & (lines.wlcent == center)]
        assert len(selected) == 1
        tag = selected.isotope_label[0]
        rare = tag == RARE
        assert rare or tag == MAIN
        grid = np.linspace(center-.35, center+.35, 701)
        sme = model(selected, grid)
        sme.accrt = 1e-12
        synth = Synthesizer()
        dll = synth.get_dll()
        old = flux(synth, sme)
        dll.ALMAXRange(sme.accrt)
        if sys.platform != "win32":
            off_op = opacity_cache(sme, dll, "LINEOP").astype(float)
            off_width = opacity_cache(sme, dll, "VVOIGT").astype(float)
        sme.isotopes = IsotopeMixture()
        new = flux(synth, sme)
        dll.ALMAXRange(sme.accrt)
        expected = heavy["A"] * np.exp(heavy["harmonic"]["B_K"]/sme.atmo.temp) if rare else np.ones_like(sme.atmo.temp)
        weight = fractions["13C-14N" if rare else "12C-14N"]
        values = np.array([dll.GetIsotopologueDiagnostic(0, j)[0] for j in range(len(expected))])
        np.testing.assert_allclose(values / weight, expected, rtol=1e-12)
        if sys.platform != "win32":
            integrated = opacity_cache(sme, dll, "LINEOP") / off_op * (
                off_width / opacity_cache(sme, dll, "VVOIGT"))
            np.testing.assert_allclose(integrated[:, 0], expected, rtol=3e-7)
        ew = [1000*trapezoid(1.-profile, grid) for profile in (old, new)]
        assert min(ew) > 0
        assert expected.min() - .002 <= ew[1]/ew[0] <= expected.max() + .002
        print(f"SMOKE {center:.5f} {tag} {selected.gflog[0]:.3f} "
              f"{selected.gflog_intrinsic[0]:.9f} {values[27]:.10g} {expected[27]:.10g} "
              f"{ew[0]:.9g} {ew[1]:.9g} {ew[1]/ew[0]:.7f}")
    subset = np.isin(lines.wlcent, wave_centers) & (lines.species == "CN 1")
    sme = model(lines[subset | (lines.species == "Fe 1")], np.linspace(5000., 5005., 2501))
    synth = Synthesizer()
    sme.accrt = 1e-12
    off = flux(synth, sme)
    sme.isotopes = IsotopeMixture()
    difference = np.max(abs(flux(synth, sme) - off))
    assert difference > 0
    print(f"CN+Fe window: {len(sme.linelist)} rows; max abs flux difference {difference:.9g}")


@skipif_smelib_isotopes
def test_single_layer_lte_and_zero_fraction():
    lines = components()
    lines._lines["gamvw"] = 239.249
    sme = model(lines)
    atmo = sme.atmo
    for name in (atmo.depth, "temp", "xne", "xna", "rho"):
        atmo[name] = atmo[name][27:28]
    temp = atmo.temp[0]
    sme.isotopes = IsotopeMixture()
    inputs = build_line_input(lines, sme.isotopes)
    dll = SME_DLL()
    dll.SetLineInfoMode(0)
    dll.InputLineList(lines, isotope_input=inputs)
    dll.InputModel(sme.teff, sme.logg, sme.vmic, atmo)
    dll.InputAbund(sme.abund)
    dll.Ionization(0)
    dll.InputWaveRange(6436., 6441.)
    dll.Opacity()
    dll.ALMAXRange()
    f = GOLD["mixtures"]["AGSS09"]["full_combinations"]["CN"]["13C-14N"]
    ref = GOLD["isotopologues"]["13C-14N"]
    multi, mass, dopl, abo_mass, vbar = dll.GetIsotopologueDiagnostic(2, 0)
    assert multi == pytest.approx(f * ref["A"] * np.exp(ref["harmonic"]["B_K"]/temp), rel=1e-12)
    assert mass == abo_mass == ref["mass_u"]
    assert dopl*299792.458 == pytest.approx(np.sqrt(.0166355*temp/mass + sme.vmic**2), rel=1e-10)
    assert vbar == pytest.approx(np.sqrt(8*1.380658e-23*temp/(np.pi*1.660540e-27) *
                                         (1/1.008+1/mass)), rel=1e-10)
    if sys.platform != "win32":
        lib = ct.CDLL(dll.file)
        species = ct.POINTER(ct.c_int).in_dll(lib, "SPINDEX")[2]
        parent = ct.POINTER(ct.POINTER(ct.c_float)).in_dll(lib, "FRACT")[0][species]
        wave = lines.wlcent[2]
        stimulated = -np.expm1(-2.99792458e18*6.6256e-27/(wave*1.38054e-16*temp))
        integrated = (parent * multi * np.exp(-lines.excit[2]/(8.6171e-5*temp)) *
                      (4.9946686e-21 * 10.**lines.gflog[2]) * stimulated / atmo.rho[0])
        profile = opacity_cache(sme, dll, "LINEOP")[0, 2]
        assert profile == pytest.approx(integrated / (dopl/wave), rel=2e-7, abs=0.)
    for absent in (13, 12):
        sme.isotopes.set_fractions("C", {i: float(i != absent) for i in (12, 13)})
        build_line_input(lines, sme.isotopes).install(dll, [False]*4, reuse_ids=True)
        dll.ALMAXRange()
        inactive = 2 if absent == 13 else 1
        assert dll.GetIsotopologueDiagnostic(inactive, 0)[0] == 0.
        assert dll.GetIsotopologueDiagnostic(3-inactive, 0)[0] > 0.


@skipif_smelib_isotopes
def test_matched_scaled_unscaled_spectra():
    original = components()
    sme = model(original)
    sme.isotopes = IsotopeMixture()
    synth = Synthesizer()
    expected = flux(synth, sme)
    weights = GOLD["mixtures"]["AGSS09"]["full_combinations"]["CN"]
    frame = original._lines
    frame["log_weight_ref"] = [np.nan, np.log10(weights["12C-14N"]), np.log10(weights["13C-14N"]), np.nan]
    frame["gflog_intrinsic"] = frame.gflog.copy()
    frame.iloc[1:3, frame.columns.get_loc("gflog")] += frame.log_weight_ref.iloc[1:3]
    frame.iloc[1:3, frame.columns.get_loc("gf_basis")] = "reference_scaled"
    assert sme.atomic[2, 4] == -1. and sme.linelist.atomic[2, 4] < -2.95
    same(expected, flux(synth, sme))


@skipif_smelib_isotopes
def test_call_order(monkeypatch):
    import pysme.sme_synth as wrapper
    synth = Synthesizer()
    sme = model(components())
    sme.line_select_method = "cdr"
    sme.line_select_policy = "strict"
    ratio(sme, 90)
    calls = []

    def watch(name):
        original = getattr(wrapper._smelib, name)
        def traced(*args, **kwargs):
            calls.append(name)
            return original(*args, **kwargs)
        monkeypatch.setattr(wrapper._smelib, name, traced)

    for name in ("InputLineList", "SetIsotopologues", "InputLinePrecomputedInfo",
                 "Ionization", "Opacity", "Transf"):
        watch(name)
    flux(synth, sme, linelist_mode="dynamic")
    assert calls == ["InputLineList", "SetIsotopologues", "Ionization", "Opacity", "Transf"]
    calls.clear()
    ratio(sme, 3)
    flux(synth, sme, linelist_mode="dynamic")
    assert calls == ["SetIsotopologues", "Ionization", "Opacity", "Transf"]


@skipif_smelib_isotopes
def test_cdr_disk_isolation_and_unknown_metadata(tmp_path):
    sme = model(components())
    ratio(sme, 90)
    synth = Synthesizer()
    synth.update_cdr(sme, line_precompute_database=tmp_path, cdr_create=True)
    cache, = tmp_path.glob("cdr_*.npz")
    fresh = model(components())
    ratio(fresh, 90)
    synth.update_cdr(fresh, line_precompute_database=tmp_path, allow_compute=False)
    np.testing.assert_allclose(fresh.linelist.central_depth, sme.linelist.central_depth, atol=5.1e-4)
    ratio(fresh, 3)
    with pytest.raises(FileNotFoundError):
        synth.update_cdr(fresh, line_precompute_database=tmp_path, allow_compute=False)
    ratio(fresh, 90)
    fresh.atmo.temp = fresh.atmo.temp + 1.
    with pytest.raises(FileNotFoundError):
        synth.update_cdr(fresh, line_precompute_database=tmp_path, allow_compute=False)
    fresh = model(components())
    ratio(fresh, 90)
    with np.load(cache) as data:
        old = {name: data[name] for name in data.files if name != "linelist_hash"}
    np.savez(cache, **old)
    with pytest.raises(ValueError, match="missing isotope line-cache metadata"):
        synth.update_cdr(fresh, line_precompute_database=tmp_path, allow_compute=False)


@skipif_smelib
def test_hydrogen_reference_sublist_inherits_mixture(monkeypatch):
    synth = Synthesizer()
    lines = components()
    lines._lines.iloc[0, lines.columns.get_loc("species")] = "H 1"
    lines._lines.iloc[0, lines.columns.get_loc("isotope_label")] = "(1)H"
    sme = model(lines)
    ratio(sme, 3)

    class Captured(Exception):
        pass

    def capture(reference):
        assert reference.isotopes is not sme.isotopes
        assert reference.isotopes.to_dict() == sme.isotopes.to_dict()
        assert reference.linelist.species.tolist() == ["H 1"]
        inputs = build_line_input(reference.linelist, reference.isotopes)
        assert inputs.table.ids.tolist() == [0]
        raise Captured

    monkeypatch.setattr(synth, "synthesize_spectrum", capture)
    with pytest.raises(Captured):
        synth.get_H_3dnlte_correction_rbf(sme)
