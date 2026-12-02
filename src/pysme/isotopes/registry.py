"""Construct a position-indexed native isotope table without changing line strengths."""
import math
from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Real

import numpy as np
from scipy.constants import c, h, k

from .data import load_data
from .labels import LineLabel, parse_label

_C2 = 100 * h * c / k


@dataclass(frozen=True)
class IsotopologueTable:
    ids: np.ndarray
    scale: np.ndarray
    B: np.ndarray
    mass: np.ndarray
    keys: tuple
    reasons: tuple

    def __iter__(self):
        return iter((self.ids, self.scale, self.B, self.mass, self.keys))


def _unsupported(label):
    if label.kind != "resolved":
        return label.kind
    atoms, molecules = load_data()
    if any(i not in atoms.get(el, {}) for el, i in label.sites):
        return "unknown_nuclide"
    if len(label.sites) == 1:
        return ""
    if len(label.sites) > 2:
        return "polyatomic"
    (el1, _), (el2, _) = label.sites
    if el1 == el2:
        return "homonuclear"
    formula, stage = label.species.split()
    if stage != "1" or formula not in molecules or not molecules[formula].supported:
        return "unsupported_molecule"
    return ""


def _numbers(label, mixture, anharmonic):
    atoms, molecules = load_data()
    masses = [atoms[el][i].mass for el, i in label.sites]
    f = math.prod(mixture.fractions(el)[i] for el, i in label.sites)
    mass = sum(masses)
    if len(masses) == 1:
        return f, 0., mass
    mol = molecules[label.species.split()[0]]
    r = mol.mu_parent / (math.prod(masses) / mass)
    B = _C2 * mol.omega * (1 - math.sqrt(r)) / 2
    if anharmonic:
        if mol.omega_x is None:
            raise ValueError(f"No anharmonic constant for {label.species}")
        B -= _C2 * mol.omega_x * (1 - r) / 4
    return f * r**1.5, B, mass


def _parent_identity(get):
    identifier = get("parent_id", None)
    if isinstance(identifier, str) and identifier:
        return ("id", identifier)
    # VALD has no general electronic parent ID. Coincident rows can still
    # signal ambiguous double coverage. Never remove either record on this evidence.
    wl, excit = get("wlcent", None), get("excit", None)
    if all(isinstance(x, Real) and math.isfinite(x) for x in (wl, excit)):
        return ("coincident", wl, excit)
    return None


def _rows(lines):
    if hasattr(lines, "itertuples"):
        lines = lines.itertuples(index=False)
    for pos, row in enumerate(lines):
        get = row.get if isinstance(row, Mapping) else lambda name, default: getattr(row, name, default)
        if isinstance(row, LineLabel):
            label = row
            if label.kind in ("resolved", "partially_labelled"):
                parsed = parse_label(label.species, label.tag)
                if (parsed.kind, parsed.sites) != (label.kind, label.sites):
                    raise ValueError(f"Row {pos}: inconsistent sites for {label.tag}")
        else:
            tag = get("isotope_label", "")
            label = parse_label(get("species", ""), tag if isinstance(tag, str) else "")
            kind = get("isotope_kind", None)
            if kind == "key-only":
                label = parse_label(label.species, get("reference", "iso:unknown"))
            elif isinstance(kind, str) and kind != label.kind:
                raise ValueError(f"Row {pos}: inconsistent stored isotope_kind for {tag}")
            encoding = get("isotope_sites", None)
            if isinstance(encoding, str) and encoding != label.encoding:
                raise ValueError(f"Row {pos}: inconsistent stored isotope_sites for {tag}")
        basis = get("gf_basis", "unknown")
        if basis == "reference_scaled":
            weight = get("log_weight_ref", None)
            if not isinstance(weight, Real) or not math.isfinite(weight) or weight > 0:
                basis = "unknown"
        raw = get("gflog", None)
        intrinsic = get("gflog_intrinsic", None)
        if raw is not None and basis in ("intrinsic", "reference_scaled") and intrinsic is not None:
            expected = raw - weight if basis == "reference_scaled" else raw
            if not math.isclose(intrinsic, expected, rel_tol=0, abs_tol=2e-10):
                basis = "stale"
        location = f"row {pos} ({label.species}, {get('wlcent', '?')} A, {label.tag or label.kind})"
        yield label, basis, location, _parent_identity(get)


def _basis_problem(basis):
    if basis == "stale":
        return "stored intrinsic gf disagrees with gflog and its reference weight; refresh the line data"
    if basis not in ("intrinsic", "reference_scaled"):
        return "unknown gf basis: need an unscaled declaration or a verified positive reference weight"
    return ""


def _parent_conflicts(groups):
    return [f"Conflicting total and component rows for one parent: {kinds}"
            for kinds in groups.values() if "unlabelled" in kinds and len(kinds) > 1]


def validate_ratio_lines(line_labels, element):
    """Validate the selected rows and return their resolved mass numbers for element."""
    errors, groups = [], {}
    masses = set()
    for label, basis, where, parent_id in _rows(line_labels):
        parent = parse_label(label.species, "")
        if element not in {el for el, _ in parent.sites}:
            continue
        if parent_id is not None:
            groups.setdefault((label.species, parent_id), {}).setdefault(label.kind, []).append(where)
        if label.kind == "unlabelled":
            continue
        masses.update(i for el, i in label.sites if el == element and i is not None)
        problems = list(filter(None, (_unsupported(label), _basis_problem(basis))))
        if problems:
            errors.append(f"{where}: {', '.join(problems)}")
    errors.extend(_parent_conflicts(groups))
    if errors:
        raise ValueError("\n".join(errors))
    if not masses:
        raise ValueError(f"No labelled {element} lines in selection")
    return masses


def build_isotopologue_table(line_labels, mixture, *, anharmonic=False, allow_unsupported=False):
    """Accept a LineList, DataFrame, or iterable of line records with a gf_basis.

    Keys are (VALD species, ordered sites). Five-value unpacking gives the native
    arrays and keys; result.reasons is parallel to ids. In synthesis,
    allow_unsupported retains excluded labels even if their gf basis is unknown.
    The default preflight for ratio fitting stays strict.
    """
    ids, reasons, numbers, errors = [], [], [], []
    groups, by_key = {}, {}
    for label, basis, where, parent in _rows(line_labels):
        reason = _unsupported(label)
        if label.kind != "unlabelled" and _basis_problem(basis) and not (allow_unsupported and reason):
            errors.append(f"{where}: {_basis_problem(basis)}")
        if parent is not None and (not allow_unsupported or not reason or label.kind == "unlabelled"):
            groups.setdefault((label.species, parent), {}).setdefault(label.kind, []).append(where)
        idx = -1
        if not reason and not _basis_problem(basis):
            key = (label.species, label.sites)
            if key not in by_key:
                by_key[key] = len(numbers)
                numbers.append(_numbers(label, mixture, anharmonic))
            idx = by_key[key]
        ids.append(idx)
        reasons.append(reason)
    errors.extend(_parent_conflicts(groups))
    if errors:
        raise ValueError("\n".join(errors))
    scale, B, mass = np.asarray(numbers, dtype=float).reshape(-1, 3).T
    return IsotopologueTable(np.asarray(ids, dtype=np.intc), scale.copy(), B.copy(),
                             mass.copy(), tuple(by_key), tuple(reasons))
