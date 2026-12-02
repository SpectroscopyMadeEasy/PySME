"""Conservative matching across extracted line lists."""
from bisect import bisect_left
from collections import Counter, defaultdict

import pandas as pd

# VALD's source key, level and damping fields, and any supplied component IDs
# distinguish records at the same wavelength. Depth depends on the atmosphere.
_FIELDS = ("species", "isotope_label", "isotope_sites", "parent_id", "component_id",
           "gf_source", "isotope_hfs", "j_lo", "e_upp", "j_up", "term_lower",
           "term_upper", "couple_lower", "couple_upper", "lande", "lande_lower",
           "lande_upper", "gamrad", "gamqst", "gamvw")


def _entries(frame):
    for values in frame.itertuples(index=False, name=None):
        row = dict(zip(frame.columns, values))
        def field(name):
            value = row.get(name)
            return None if pd.isna(value) else value
        component = tuple(field(c) for c in _FIELDS)
        state = field("isotope_declaration")
        if state is None:
            state = {"intrinsic": "unscaled", "reference_scaled": "scaled"}.get(field("gf_basis"))
        coord = field("wlcent"), field("excit")
        strength = tuple(field(c) for c in ("gflog", "gf_basis", "isotope_rule", "log_weight_ref"))
        ref = field("gf_source_record"), " ".join(str(field("reference") or "").split())
        origin = field("isotope_source_id"), field("isotope_source_row")
        yield component, coord, state, strength, ref, origin


def combine(left, right):
    """Keep multiplicity, matching only proven copies across the two inputs.

    For an extraction, its original row number distinguishes even identical-looking
    HFS records. Between extractions, require a gf citation or supplied component ID,
    equal physical fields, reference, strength and basis. Opposite declarations within
    0.0005 Å and 0.00005 eV (printed precision) require an explicit source choice.
    Those tolerances only flag potential conflicts. Deduplication always uses exact fields.
    """
    counts = Counter()
    sources = set()
    candidates = defaultdict(list)
    for component, coord, state, strength, ref, origin in _entries(left):
        sources.add(origin[0])
        key = (component, coord, state, strength, ref)
        counts[key, origin] += 1
        counts[key, None] += 1
        if state in ("scaled", "unscaled"):
            candidates[component, state].append(coord)
    for matches in candidates.values():
        matches.sort()
    keep = []
    for i, (component, coord, state, strength, ref, origin) in enumerate(_entries(right)):
        if state in ("scaled", "unscaled"):
            opposite = "scaled" if state == "unscaled" else "unscaled"
            matches = candidates.get((component, opposite), ())
            wl, excit = coord
            start = bisect_left(matches, (wl - .0005,))
            for j in range(start, len(matches)):
                old_wl, old_excit = matches[j]
                if old_wl > wl + .0005:
                    break
                if abs(old_excit - excit) <= .00005:
                    raise ValueError(f"Conflicting scaled/unscaled copies at right row {i}: {component[0]}, {wl} A")
        key = (component, coord, state, strength, ref)
        same_source = origin[0] in sources and None not in origin
        identity = origin if same_source else None
        # Without source or component evidence, equal numbers cannot establish identity.
        has_evidence = same_source or bool(component[_FIELDS.index("gf_source")] or
                                           component[_FIELDS.index("component_id")])
        if has_evidence and counts[key, identity] and counts[key, None]:
            counts[key, None] -= 1
            if same_source:
                counts[key, origin] -= 1
        else:
            keep.append(i)
    return pd.concat([left, right.iloc[keep]], ignore_index=True)
