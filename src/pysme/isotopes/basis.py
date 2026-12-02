"""Source-specific reversal of VALD reference weights. HFS strengths stay in gf."""
import math
import re
from functools import lru_cache

import numpy as np

from .data import DATA_VERSION, load_data
from .labels import parse_label

DECLARATION = re.compile(
    r"\s*\*?\s*oscillator\s+strengths\s+were\s+(NOT\s+)?scaled\s+by\s+the\s+solar\s+isotopic\s+ratios\b", re.I
)
_GF_SOURCE = re.compile(r"(?:\b(\d+)\s+)?\bgf:([\w+,.-]+)")
_HFS = re.compile(r"\bno-hfs\b|\bhfs:[^\s']+|\\hfs\s+\S+\s+\S+", re.I)
# (gf source, parent, tag) → verified site weights and measurement note.
REVERSE_RULES = {
    ("BRW", "CN 1", "(12)C(14)N"): ((("C", 12), ("N", 14)), "3569 A pair, within 0.0005 dex"),
    ("SLRB", "CN 1", "(13)C(14)N"): ((("C", 13), ("N", 14)), "Sneden comparison, median +0.002 dex residual"),
    ("KCN", "CN 1", "(12)C(14)N"): (
        (("C", 12), ("N", 14)), "3905 IR pairs with Kurucz, median -0.00017 dex residual"),
    ("SLRBB", "CN 1", "(13)C(14)N"): (
        (("C", 13), ("N", 14)), "40296 IR pairs with Sneden, median +0.00216 dex residual"),
    ("KCO", "CO 1", "(12)C(16)O"): (
        (("C", 12), ("O", 16)), "20777 IR pairs with Kurucz, median -0.00013 dex residual"),
    ("KCO", "CO 1", "(13)C(16)O"): (
        (("C", 13), ("O", 16)), "20442 IR pairs with Kurucz, median +0.00220 dex residual"),
    ("KCO", "CO 1", "(12)C(18)O"): (
        (("C", 12), ("O", 18)), "20423 IR pairs with Kurucz, median +0.00080 dex residual"),
    ("KMGH", "MgH 1", "(24)MgH"): ((("Mg", 24),), "6556 A pair; only Mg weight resolved at printed precision"),
}


def declaration(lines):
    found = {"unscaled" if m[1] else "scaled" for line in lines for m in DECLARATION.finditer(line)}
    if len(found) > 1:
        return "contradictory"
    return next(iter(found), "missing")


@lru_cache(maxsize=len(REVERSE_RULES))
def _ref_log(sites):
    nuclides = load_data()[0]
    return math.log10(math.prod(nuclides[el][i].fraction for el, i in sites))


def annotate(frame, state, source_id, reference_fractions=None, bibliography=None):
    """Annotate the parsed rows once the declaration and footer are available."""
    overrides = {} if reference_fractions is None else dict(reference_fractions)
    for tag, weight in overrides.items():
        if isinstance(weight, bool) or not (0 < weight <= 1 and math.isfinite(weight)):
            raise ValueError(f"{tag}: reference fraction must be positive and at most one")
    columns = ("isotope_label", "isotope_sites", "isotope_kind", "isotope_reason",
               "gf_source", "gf_source_record", "isotope_hfs", "gf_basis", "log_weight_ref",
               "gflog_intrinsic", "isotope_rule")
    values = {name: np.empty(len(frame), dtype=float if name in ("log_weight_ref", "gflog_intrinsic") else object)
              for name in columns}
    references = frame.get("reference", ())
    for pos, (species, ref, gflog) in enumerate(zip(frame["species"], references, frame["gflog"], strict=True)):
        ref = ref if isinstance(ref, str) else ""
        label = parse_label(species, ref)
        source = _GF_SOURCE.search(ref)
        source_record = (bibliography or {}).get(int(source[1]), "") if source and source[1] else ""
        source = source[2] if source else ""
        basis, weight, gf, rule = "unknown", np.nan, np.nan, ""
        if state == "unscaled":
            basis, gf = "intrinsic", gflog
        elif state == "scaled" and label.kind in ("resolved", "partially_labelled"):
            if label.tag in overrides:
                weight, rule = math.log10(overrides[label.tag]), "user"
            else:
                entry = REVERSE_RULES.get((source, species, label.tag))
                if entry:
                    weight, rule = _ref_log(entry[0]), f"AGSS09/{DATA_VERSION}/{source}"
            if math.isfinite(weight):
                gf, basis = gflog - weight, "reference_scaled"
        hfs = _HFS.search(ref)
        record = (label.tag, label.encoding, label.kind, label.reason, source, source_record,
                  hfs[0] if hfs else "", basis, weight, gf, rule)
        for name, value in zip(columns, record):
            values[name][pos] = value
    for name, column in values.items():
        frame[name] = column
    frame["isotope_source_id"] = str(source_id)
    frame["isotope_source_row"] = np.arange(len(frame))
    frame["isotope_declaration"] = state
    # VALD does not supply general, unique electronic-parent or F-component IDs.
    frame["parent_id"] = ""
    frame["component_id"] = ""
    return frame
