from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pysme.isotopes import (IsotopeMixture, REVERSE_RULES, build_isotopologue_table,
                            validate_ratio_lines)
from pysme.linelist.linelist import LineList
from pysme.linelist.vald import ValdError, ValdFile
from pysme.sme import SME_Structure

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "test/data/isotopes"
EU = {"(151)Eu+": 16, "(153)Eu+": 16}
HALPHA = dict(zip(("(12)C(14)N", "(24)MgH", "(46)TiO", "(47)TiO", "(48)TiO",
                   "(49)TiO", "(50)TiO"), (8, 4, 85, 87, 505, 83, 82)))
ALL = dict(zip(("(12)C(12)C", "(12)CH", "(13)CH", "(12)C(14)N", "(12)C(15)N",
                "(13)C(14)N", "(24)MgH", "(28)SiH", "(46)TiO", "(47)TiO", "(48)TiO",
                "(49)TiO", "(50)TiO"), (307, 7, 5, 95, 50, 116, 28, 2, 6263, 6295, 6073, 6232, 6191)))
# Task 04 census, counts refer to physical transitions after reading each layout.
CENSUS = {
    "examples/sun.lin": (67, EU), "test/testcase3.lin": (67, EU),
    "test/testcase1.lin": (44, {"(24)MgH": 5}), "test/testcase2.lin": (53, {"(24)MgH": 14}),
    "test/extract_all.lin": (32439, ALL), "test/extract_element.lin": (28, {}),
    "test/extract_stellar.lin": (26, {}), "test/brackett_br10_br11.lin": (2, {}),
    "test/regression/data/na6154_6160_window.lin": (10, {}),
    "test/halpha_window_cdr_union.lin": (983, HALPHA),
    "test/regression/data/halpha_window_cdr_union.lin": (983, HALPHA),
}


@pytest.fixture(scope="module")
def read():
    cache = {}
    def load(path):
        path = ROOT / path
        if path not in cache:
            cache[path] = ValdFile(path)
        return cache[path]
    return load


@pytest.mark.parametrize("path", CENSUS)
def test_fixture_census(read, path):
    lines = read(path)
    count, tags = CENSUS[path]
    assert len(lines) == count
    assert Counter(tag for tag in lines.isotope_label if tag) == tags
    assert "unparseable" not in lines.isotope_kind
    unlabelled = lines.isotope_kind == "unlabelled"
    assert np.sum(unlabelled) == count - sum(tags.values())


def test_korg_and_mgh_measurements(read):
    scaled = read(DATA / "short-all-unscaled.vald")
    intrinsic = read(DATA / "long-all-unscaled.vald")
    assert (scaled.lineformat, intrinsic.lineformat) == ("short", "long")
    np.testing.assert_array_equal(scaled.wlcent, intrinsic.wlcent)
    np.testing.assert_array_equal(scaled.isotope_declaration, ["scaled"] * 4)
    np.testing.assert_array_equal(intrinsic.gf_basis, ["intrinsic"] * 4)
    assert np.array_equal(scaled.gflog[:2], [-1.137, -1.170])
    np.testing.assert_allclose(scaled.gflog_intrinsic[:2], intrinsic.gflog[:2], atol=.0005, rtol=0)
    assert list(scaled.gf_basis) == ["reference_scaled"] * 2 + ["unknown"] * 2
    s = read("test/testcase1.lin")[13:15]
    u = read("test/testcase2.lin")[13:15]
    assert list(s.gflog) == [-.867, -.896] and list(u.gflog) == [-.765, -.794]
    np.testing.assert_allclose(s.gflog_intrinsic, u.gflog, atol=.0005, rtol=0)
    assert set(s.isotope_sites) == {"24Mg,*H"}
    table = build_isotopologue_table(s, IsotopeMixture())
    assert table.ids.tolist() == [-1, -1] and table.reasons == ("partially_labelled",) * 2


# Air wavelengths and original log gf are matched VALD/Kurucz or VALD/Sneden
# transitions. The AGSS09 factors are the printed fractions for the two sites.
@pytest.mark.parametrize("wl, source, species, tag, product, raw, original", [
    (9360.15334, "KCN", "CN 1", "(12)C(14)N", .988938 * .99771, -1.377, -1.371),
    (9360.02102, "SLRBB", "CN 1", "(13)C(14)N", .011062 * .99771, -4.613, -2.6580687),
    (9635.10602, "KCO", "CO 1", "(12)C(16)O", .988938 * .997621, -8.783, -8.777),
    (9757.47706, "KCO", "CO 1", "(13)C(16)O", .011062 * .997621, -10.732, -8.777),
    (9768.03573, "KCO", "CO 1", "(12)C(18)O", .988938 * .002000, -11.480, -8.777),
])
def test_ir_reversal(read, wl, source, species, tag, product, raw, original):
    lines = read(DATA / "ir-reversal.vald")
    row, = lines[lines.wlcent == wl]
    assert (row.gf_source, row.species, row.isotope_label) == (source, species, tag)
    assert row.gf_basis == "reference_scaled" and row.gflog == raw
    assert row.log_weight_ref == pytest.approx(np.log10(product), abs=1e-12)
    assert row.gflog_intrinsic == pytest.approx(raw - np.log10(product), abs=1e-12)
    assert row.gflog_intrinsic == pytest.approx(original, abs=.003)


def test_unmeasured_kcn_tags_have_no_rule():
    for tag in ("(13)C(14)N", "(12)C(15)N"):
        assert ("KCN", "CN 1", tag) not in REVERSE_RULES


def test_ir_basis_with_explicit_weights_or_unscaled_declaration(tmp_path):
    path = DATA / "ir-reversal.vald"
    tag = "(13)C(16)O"
    overridden = ValdFile(path, reference_fractions={tag: .2})
    row, = overridden[overridden.isotope_label == tag]
    assert (row.isotope_rule, row.gf_basis) == ("user", "reference_scaled")
    assert row.gflog_intrinsic == pytest.approx(row.gflog - np.log10(.2))

    unscaled = tmp_path / "unscaled.vald"
    unscaled.write_text(path.read_text().replace("were scaled", "were NOT scaled"))
    lines = ValdFile(unscaled, reference_fractions={tag: .2})
    assert set(lines.gf_basis) == {"intrinsic"}
    np.testing.assert_array_equal(lines.gflog_intrinsic, lines.gflog)


def test_rare_cn_and_override(read, tmp_path):
    lines = read("test/extract_all.lin")
    rare = lines[lines.isotope_label == "(13)C(14)N"]
    other = lines[lines.isotope_label == "(12)C(15)N"]
    assert set(rare.gf_basis) == {"reference_scaled"} and set(other.gf_basis) == {"unknown"}
    assert "+0.002 dex" in REVERSE_RULES["SLRB", "CN 1", "(13)C(14)N"][1]
    with pytest.raises(ValueError, match=r"(?s)row 0.*row 49"):
        validate_ratio_lines(other, "N")
    with pytest.raises(ValueError, match="unknown gf basis"):
        build_isotopologue_table(other, IsotopeMixture())
    original = (DATA / "short-all-unscaled.vald").read_text()
    path = tmp_path / "no_hint"
    text = original.replace("(12)C(14)N", "(13)C(14)N").replace("-1.137", "-3.457")
    path.write_text(text.replace("gf:BRW", "gf:SLRB"))
    result = ValdFile(path)
    assert result.gflog[0] == -3.457
    assert result.gflog_intrinsic[0] == pytest.approx(-1.4998379793, abs=1e-10)
    path.write_text(text)
    override = ValdFile(path, reference_fractions={"(13)C(14)N": .01})
    assert override.isotope_rule[0] == "user" and override.gflog_intrinsic[0] == pytest.approx(-1.457)
    assert np.isnan(ValdFile(path).gflog_intrinsic[0])
    with pytest.raises(ValueError, match="positive"):
        ValdFile(path, reference_fractions={"(13)C(14)N": 0})


@pytest.mark.parametrize("path", ["test/extract_stellar.lin", "test/testcase1.lin",
                                  "test/data/isotopes/short-all-unscaled.vald"])
def test_declarations(read, tmp_path, path):
    original = (ROOT / path).read_text().splitlines(keepends=True)
    text = "".join(x for x in original if "oscillator strengths were" not in x)
    file = tmp_path / "misleading-unscaled"
    for content, expected in [(text, "missing"),
                              ("  * oscillator strengths were NOT scaled by the solar isotopic ratios.\n" + text, "unscaled"),
                              ("  * oscillator strengths were NOT scaled by the solar isotopic ratios.\n" +
                               "".join(original), "contradictory")]:
        file.write_text(content)
        lines = ValdFile(file)
        assert set(lines.isotope_declaration) == {expected}
        if expected == "unscaled":
            np.testing.assert_array_equal(lines.gflog_intrinsic, lines.gflog)
        else:
            assert set(lines.gf_basis) == {"unknown"}


def test_merge_identity(read):
    korg = read(DATA / "short-all-unscaled.vald")
    for merged in (ValdFile.merge_list(korg, korg), korg.copy().append(korg)):
        assert len(merged) == 4
        assert merged.gamrad[2:].tolist() == [8.23, 0.]
        assert merged.wlcent[2:].tolist() == [3569.04432] * 2
    extra = korg[:1].copy()
    extra._lines["component_id"] = "HFS F=1"
    different = extra.copy()
    different._lines["component_id"] = "HFS F=2"
    assert len(extra.append(different)) == 2
    # Distinct labelled sites and rows with insufficient evidence must survive.
    changed = korg[:1].copy()
    changed._lines["isotope_label"] = "(13)C(14)N"
    changed._lines["isotope_sites"] = "13C,14N"
    assert len(korg[:1].append(changed)) == 2
    conflicting = korg[:1].copy()
    conflicting._lines["isotope_declaration"] = "unscaled"
    conflicting._lines["gflog"] = -1.131
    with pytest.raises(ValueError, match="scaled/unscaled"):
        ValdFile.merge_list(korg, conflicting)
    disjoint = korg[2:].copy()
    disjoint._lines["isotope_declaration"] = "unscaled"
    mixed = korg[:2].append(disjoint)
    assert list(mixed.isotope_declaration) == ["scaled", "scaled", "unscaled", "unscaled"]


@pytest.mark.parametrize("fmt", ["flex"])
@pytest.mark.parametrize("empty", [False, True])
def test_roundtrip(read, tmp_path, fmt, empty):
    sme = SME_Structure()
    assert sme.isotopes is None
    original = read(DATA / "short-all-unscaled.vald")
    sme.linelist = LineList(original).copy().sort(ascending=False)
    if empty:
        sme.linelist = sme.linelist[[]]
    expected = sme.linelist._lines.copy()
    sme.isotopes = IsotopeMixture()
    sme.isotopes.set_ratios("C", pivot=12, ratios={13: 10})
    abund = sme.abund["C"]
    path = str(tmp_path / ("file.sme" if fmt == "flex" else "file.json"))
    sme.save(path, format=fmt)
    result = SME_Structure.load(path)
    assert result.isotopes.ratio("C", 12, 13) == pytest.approx(10)
    assert result.abund["C"] == abund
    pd.testing.assert_frame_equal(result.linelist._lines.reset_index(drop=True),
                                  expected.reset_index(drop=True), check_dtype=True,
                                  check_exact=True, atol=0, check_column_type=False)


def test_legacy(tmp_path):
    path = str(tmp_path / "legacy.sme")
    sme = SME_Structure()
    sme.linelist.add("Fe 1", 5000, 1, -2, 0, 0, 0)
    sme.save(path)
    old = SME_Structure.load(path)
    assert old.isotopes is None and "gf_basis" not in old.linelist.columns
    assert np.array_equal(old.atomic, sme.atomic)
    assert build_isotopologue_table(old.linelist, IsotopeMixture()).ids.tolist() == [-1]


def test_real_cross_basis_conflict(read):
    scaled = read("test/testcase1.lin")[13:15]
    scaled.medium = "vac"
    unscaled = read("test/testcase2.lin")[13:15]
    with pytest.raises(ValueError, match="scaled/unscaled"):
        scaled.append(unscaled)
    assert len(scaled) == 2


def test_positions_and_empty_vald(read, tmp_path):
    lines = read(DATA / "short-all-unscaled.vald")
    assert lines[[1, 0]].gflog.tolist() == [-1.17, -1.137]
    assert LineList(lines)[[1, 0]].isotope_source_row.tolist() == [1, 0]
    for name, source in (("short-all", lines), ("long-stellar", read("test/extract_stellar.lin"))):
        path = tmp_path / name
        source[[]].save(path)
        empty = ValdFile(path)
        assert len(empty) == 0 and "gf_basis" in empty.columns


def test_default_v1_and_isotope_mixture(read, tmp_path):
    from pysme import persistence
    path = str(tmp_path / "old.sme")
    for empty in (False, True):
        sme = SME_Structure()
        sme.linelist = read(DATA / "short-all-unscaled.vald")[:0] if empty else LineList()
        if empty:
            sme.isotopes = IsotopeMixture()
            sme.isotopes.set_fractions("C", {12: 1, 13: 0})
        persistence.save_v1(path, sme)
        result = SME_Structure.load(path)
        if empty:
            assert result.isotopes.fractions("C") == {12: 1, 13: 0}
            assert list(result.linelist.columns) == list(sme.linelist.columns)
        else:
            assert result.isotopes is None and "isotope_kind" not in result.linelist.columns


def test_real_short_ni_reference(read, tmp_path):
    # Korg 5000-5005.vald L10 is from a truncated extraction. Put its original
    # record into the valid, counted short Stellar container from testcase1.
    ni = ("'Ni 1',        5001.7407,  3.6353, 1.0, -0.597, 8.260,-4.640,  -7.500,"
          "  1.040, 0.607, '  21 iso:K08  21 K08  56 gf:FMW  21 K08  21 K08"
          "  21 K08  21 K08 (58)Ni        '\n")
    content = (ROOT / "test/testcase1.lin").read_text().splitlines(keepends=True)
    content[3] = ni
    path = tmp_path / "ni"
    path.write_text("".join(content))
    lines = ValdFile(path)
    assert (lines.isotope_label[0], lines.isotope_sites[0], lines.gf_basis[0]) == ("(58)Ni", "58Ni", "unknown")
    with pytest.raises(ValueError, match="row 0.*unknown gf basis"):
        IsotopeMixture().ratio("Ni", 58, 60, line_labels=lines[:1])


def test_mixed_extractions_persist_and_export(read, tmp_path):
    a = read(DATA / "short-all-unscaled.vald")[:2]
    text = (DATA / "short-all-unscaled.vald").read_text()
    path = tmp_path / "second"
    path.write_text(text.replace("were scaled", "were NOT scaled"))
    b = ValdFile(path)
    with pytest.raises(ValueError, match="scaled/unscaled"):
        ValdFile.merge_list(a, b)
    mixed = ValdFile.merge_list(a, b[2:])
    assert list(mixed.gf_basis) == ["reference_scaled"] * 2 + ["intrinsic"] * 2
    assert list(mixed.isotope_source_id) == [str(DATA / "short-all-unscaled.vald")] * 2 + [str(path)] * 2
    with pytest.raises(ValdError, match="declarations"):
        mixed.save(tmp_path / "bad")
    for fmt, suffix in (("flex", "sme"),):
        out = str(tmp_path / ("mixed." + suffix))
        sme = SME_Structure()
        sme.linelist = mixed
        sme.save(out, format=fmt)
        restored = SME_Structure.load(out).linelist
        assert list(restored.isotope_declaration) == list(mixed.isotope_declaration)
        np.testing.assert_array_equal(restored.gflog_intrinsic, mixed.gflog_intrinsic)
        assert list(restored.isotope_source_id) == list(mixed.isotope_source_id)

    # A different extraction uses the same printed reference number for
    # another bibliography entry. Only renumber the text exported to VALD.
    path.write_text(text.replace("12. Kurucz obs. energy level: Cr 1", "12. Other Cr record"))
    merged = ValdFile.merge_list(a, ValdFile(path)[2:])
    raw = merged.reference.copy()
    out = tmp_path / "unified"
    merged.save(out)
    reloaded = ValdFile(out)
    assert np.array_equal(merged.reference, raw)
    assert reloaded.gf_source_record[2] == "Other Cr record"
    assert reloaded.gf_source_record[0] == "Brooke 2014 obs:  CN"


def test_no_footer_and_embedded_header(tmp_path):
    content = (DATA / "short-all-unscaled.vald").read_text().split("* oscillator")[0]
    path = tmp_path / "none"
    path.write_text(content)
    missing = ValdFile(path)
    assert len(missing) == 4 and set(missing.isotope_declaration) == {"missing"}
    header, rest = content.split("\n", 1)
    declaration = "   * oscillator strengths were NOT scaled by the solar isotopic ratios."
    for text in (header + declaration + "\n" + rest,
                 header + "\n" + declaration + "\n" + rest):
        path.write_text(text)
        labelled = ValdFile(path)
        assert set(labelled.gf_basis) == {"intrinsic"}


def test_user_annotated_frames_and_stale_strength(read):
    scaled = LineList(read(DATA / "short-all-unscaled.vald")[:1])
    del scaled._lines["isotope_declaration"]
    unscaled = scaled.copy()
    unscaled._lines["gf_basis"] = "intrinsic"
    unscaled._lines["gflog"] = unscaled.gflog_intrinsic
    with pytest.raises(ValueError, match="scaled/unscaled"):
        scaled.append(unscaled)
    scaled._lines["gflog"] += 1
    with pytest.raises(ValueError, match="row 0.*stored intrinsic"):
        build_isotopologue_table(scaled, IsotopeMixture())


def test_wavenumber_and_header_only_declaration(tmp_path):
    content = (DATA / "short-all-unscaled.vald").read_text().split("* oscillator")[0]
    content = content.replace("WL_vac(A)", "WL_vac(cm^-1)").replace("3569.00751", "20000")
    path = tmp_path / "wv"
    path.write_text(" * oscillator strengths were NOT scaled by the solar isotopic ratios.\n" + content)
    table = ValdFile.load(path)
    assert table.wlcent[0] == pytest.approx(5000.)
    saved = tmp_path / "saved"
    table.save(saved)
    assert set(ValdFile(saved).gf_basis) == {"intrinsic"}
