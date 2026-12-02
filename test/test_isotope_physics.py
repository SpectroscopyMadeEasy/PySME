import itertools
import json
import math
from pathlib import Path

import numpy as np
import pytest

from pysme.isotopes import (IsotopeMixture, build_isotopologue_table, load_data,
                            parse_label, validate_ratio_lines)


GOLD = json.loads((Path(__file__).parent / "data/isotopes/reference_values.json").read_text())


def record(species, tag, basis="intrinsic"):
    return dict(species=species, isotope_label=tag, gf_basis=basis)


def test_data_and_mixture():
    atoms, molecules = load_data()
    assert load_data()[0] is atoms
    assert (len(atoms), sum(map(len, atoms.values())), len(molecules)) == (83, 287, 13)
    mix = IsotopeMixture()
    for el in atoms:
        assert math.fsum(mix.fractions(el).values()) == pytest.approx(1, abs=3e-16)
    mix.set_ratios("C", pivot=12, ratios={13: 10})
    assert mix.get_q("C", 12, 13) == pytest.approx(1)
    assert mix.ratio("C", 13, 12) == pytest.approx(.1)
    mix.set_q("C", 12, 13, -2)
    assert mix.ratio("C", 12, 13) == pytest.approx(.01)
    # Fixed omitted log-ratios participate in the same normalization.
    old_q = mix.get_q("O", 16, 17)
    mix.set_ratios("O", pivot=16, ratios={18: 3})
    assert mix.get_q("O", 16, 17) == pytest.approx(old_q)
    assert mix.ratio("O", 16, 18) == pytest.approx(3)
    copy = IsotopeMixture.from_dict(json.loads(json.dumps(mix.to_dict()))).copy()
    copy.set_q("O", 16, 17, 2)
    assert mix.get_q("O", 16, 17) == pytest.approx(old_q)
    mix.set_fractions("C", {12: 1., 13: 0.})
    t = build_isotopologue_table([record("C 1", "(13)C")], mix)
    assert t.scale[0] == 0
    with pytest.raises(ValueError, match="zero"):
        mix.set_q("C", 12, 13, 1)


@pytest.mark.parametrize("pivot,ratios", [
    (13, {12: 5}), (12, {12: 4}), (12, {14: 2}), (12, {13: 0}),
    (12, {13: -1}), (12, {13: np.inf}), (12, {13: np.nan}), (12, {13: True}),
    (12, {}), (12., {13: 2}), (12, {"13": 2}),
])
def test_invalid_ratios_transactional(pivot, ratios):
    mix = IsotopeMixture()
    mix.set_ratios("C", pivot=12, ratios={13: 7})
    before = mix.to_dict()
    with pytest.raises(ValueError):
        mix.set_ratios("C", pivot=pivot, ratios=ratios)
    assert mix.to_dict() == before


@pytest.mark.parametrize("fractions", [{12: 1}, {12: -1, 13: 2}, {12: .5, 13: .4},
                                       {12: np.nan, 13: 1}, {12: True, 13: 0}])
def test_invalid_fractions(fractions):
    with pytest.raises(ValueError):
        IsotopeMixture().set_fractions("C", fractions)


@pytest.mark.parametrize("species,tag,kind,encoding", [
    ("Eu 2", "Wisconsin REE ex(153)Eu+   3 iso:LWHS 3 gf:LWHS", "resolved", "153Eu"),
    ("Ni 1", "1 iso:K08 (58)Ni", "resolved", "58Ni"),
    ("CN 1", "(13)C(14)N", "resolved", "13C,14N"),
    ("CN 1", "C(15)N", "partially_labelled", "*C,15N"),
    ("C2 1", "(12)C(12)C", "resolved", "12C,12C"),
    ("TiO 1", "(48)TiO", "partially_labelled", "48Ti,*O"),
    ("Eu 2", "3 iso:151", "key-only", "*Eu"),
    ("TiO 1", "no-hfs TiO", "unlabelled", "*Ti,*O"),
    ("C 1", "(12)N", "unparseable", ""), ("C 1", "(12)C+", "unparseable", ""),
    ("Eu 2", "(153)Eu", "unparseable", ""), ("Ni 1", "(58Ni", "unparseable", ""),
    ("CN 1", "(13)C", "unparseable", ""), ("C 1", "(0)C", "unparseable", ""),
    ("C 1", "(12)C (13)C", "unparseable", ""), ("Ni 1", "(58)Ni?", "unparseable", ""),
])
def test_grammar(species, tag, kind, encoding):
    label = parse_label(species, tag)
    assert (label.kind, label.encoding) == (kind, encoding)
    if kind == "unparseable":
        assert label.reason


@pytest.mark.parametrize("name,reference", GOLD["mixtures"].items())
@pytest.mark.parametrize("anharmonic", [False, True])
def test_reference_vectors(name, reference, anharmonic):
    mix = IsotopeMixture()
    if name != "AGSS09":
        mix.set_ratios("C", pivot=12, ratios={13: reference["C12_over_C13"]})
    model = "first_anharmonic" if anharmonic else "harmonic"
    for key, target in GOLD["isotopologues"].items():
        sites = key.split("-")
        tag = "".join(f"({site[:-1]}){site[-1]}" for site in sites)
        line = record(target["species"] + " 1", tag)
        ids, scale, B, mass, keys = build_isotopologue_table([line, line], mix, anharmonic=anharmonic)
        assert ids.tolist() == [0, 0] and len(keys) == 1
        f = target["f"][name]
        A = scale[0] / f
        assert mass[0] == pytest.approx(target["mass_u"], rel=1e-12, abs=0)
        assert A == pytest.approx(target["A"], rel=1e-12, abs=0)
        assert B[0] == pytest.approx(target[model]["B_K"], rel=1e-12, abs=0)
        for layer in target[model]["by_temperature"]:
            assert A * math.exp(B[0] / layer["T_K"]) == pytest.approx(layer["P"], rel=1e-12)
    for mol in ("CN", "CO"):
        fractions = {}
        records, mass_factors = [], []
        atoms, molecules = load_data()
        for a, b in itertools.product(mix.fractions(mol[0]), mix.fractions(mol[1])):
            key = f"{a}{mol[0]}-{b}{mol[1]}"
            fractions[key] = mix.fractions(mol[0])[a] * mix.fractions(mol[1])[b]
            records.append(record(mol + " 1", f"({a}){mol[0]}({b}){mol[1]}"))
            m1, m2 = atoms[mol[0]][a].mass, atoms[mol[1]][b].mass
            mass_factors.append((molecules[mol].mu_parent * (1/m1 + 1/m2))**1.5)
        assert fractions == pytest.approx(reference["full_combinations"][mol], rel=1e-12, abs=0)
        table = build_isotopologue_table(records, mix, anharmonic=anharmonic)
        recovered = table.scale[table.ids] / mass_factors
        np.testing.assert_allclose(recovered, list(fractions.values()), rtol=1e-12, atol=0)
        assert sum(recovered) == pytest.approx(1, abs=1e-12)
        assert sum(fractions.values()) == pytest.approx(1, abs=1e-12)
        assert sum(list(fractions.values())[:-1]) < 1 - 1e-12


def test_registry_exclusions_and_atom():
    records = [record("Eu 2", "(153)Eu+"), record("C2 1", "(12)C(12)C"),
               record("TiO 1", "(48)TiO"), record("CN 1", "(13)N"), record("C 1", ""),
               record("H2O 1", "(1)H2(16)O"), record("N 1", "(999)N")]
    t = build_isotopologue_table(records, IsotopeMixture())
    assert t.ids.tolist() == [0] + [-1] * 6
    assert t.reasons[1:] == ("homonuclear", "partially_labelled", "unparseable",
                             "unlabelled", "polyatomic", "unknown_nuclide")
    assert t.mass[0] == load_data()[0]["Eu"][153].mass
    assert t.scale[0] == load_data()[0]["Eu"][153].fraction and t.B[0] == 0
    with pytest.raises(ValueError, match="anharmonic"):
        build_isotopologue_table([record("TiO 1", "(48)Ti(16)O")], IsotopeMixture(), anharmonic=True)
    lines = [record("CN 1", "(12)C(15)N", "unknown"), record("CN 1", "(13)C(14)N", "unknown")]
    for operation in (lambda: validate_ratio_lines(lines, "C"),
                      lambda: build_isotopologue_table(lines, IsotopeMixture())):
        with pytest.raises(ValueError, match=r"(?s)row 0.*reference weight.*row 1"):
            operation()


def test_hfs_strengths_and_incomplete_family():
    # Gaia–ESO geslines, Ba II 4934 Å (work04/external/ges_Ba.tsv).
    # Source loggf is per branch, per isotope. Isotopes 130 and 132 are absent.
    component_gf = {134: [-.157], 135: [-.662, -1.361, -.662, -.662],
                    136: [-.157], 137: [-.662, -1.361, -.662, -.662], 138: [-.157]}
    labels = [parse_label("Ba 2", f"({i})Ba+", gf_basis="intrinsic")
              for i, branches in component_gf.items() for _ in branches]
    mix = IsotopeMixture()
    t = build_isotopologue_table(labels, mix)
    assert len(t.keys) == 5 and len(t.ids) == 11
    assert sum(t.scale) < 1
    for ix, (i, branches) in enumerate(component_gf.items()):
        intrinsic = sum(10 ** x for x in branches)
        assert math.log10(intrinsic) == pytest.approx(-.157, abs=.00015)
        assert t.scale[ix] == pytest.approx(mix.fractions("Ba")[i])
        assert np.count_nonzero(t.ids == ix) == len(branches)
        assert math.log10(intrinsic * t.scale[ix]) == pytest.approx(
            -.157 + math.log10(mix.fractions("Ba")[i]), abs=.00015)
    # A known electronic total and identified components cannot be counted together.
    with pytest.raises(ValueError, match="total and component"):
        build_isotopologue_table([dict(record("Ba 2", ""), parent_id="4934"),
                                  dict(record("Ba 2", "(135)Ba+"), parent_id="4934")], mix)


def test_coincident_unlabelled_total_requires_selection():
    total = dict(record("C 1", ""), wlcent=5000., excit=1.)
    split = dict(record("C 1", "(12)C"), wlcent=5000., excit=1.)
    with pytest.raises(ValueError, match="total and component"):
        validate_ratio_lines([total, split], "C")
    with pytest.raises(ValueError, match="total and component"):
        build_isotopologue_table([total, split], IsotopeMixture())
    split["wlcent"] = 5100
    assert build_isotopologue_table([total, split], IsotopeMixture()).ids.tolist() == [-1, 0]
