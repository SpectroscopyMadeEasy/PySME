"""VALD mass labels and the separately identified parent species."""
import re
from dataclasses import dataclass
from functools import lru_cache

from ..abund import elements_dict

_SITE = re.compile(r"(?:\(([1-9][0-9]*)\))?([A-Z][a-z]?)([0-9]*)")
_KEY = re.compile(r"\biso:[\w+-]+")
# A tag may be attached to the end of an old description, e.g. ex(153)Eu+.
_CANDIDATE = re.compile(r"(?:[A-Z][a-z]?[0-9]*)*\([^\s']*")


@dataclass(frozen=True)
class LineLabel:
    species: str
    tag: str
    sites: tuple
    kind: str
    reason: str = ""
    gf_basis: str = "unknown"

    @property
    def encoding(self):
        return ",".join(f"{'*' if i is None else i}{el}" for el, i in self.sites)


def _sites(formula):
    sites = []
    pos = 0
    while pos < len(formula):
        m = _SITE.match(formula, pos)
        if not m or m[2] not in elements_dict:
            raise ValueError("invalid element or site syntax")
        count = int(m[3] or 1)
        if not 1 <= count <= 128:
            raise ValueError("invalid site multiplicity")
        sites.extend([(m[2], int(m[1]) if m[1] else None)] * count)
        pos = m.end()
    return tuple(sites)


@lru_cache(maxsize=512)
def _parent(species):
    formula, stage = species.split()
    if not stage.isdecimal() or int(stage) < 1:
        raise ValueError("invalid VALD ionization stage")
    sites = _sites(formula)
    if any(i is not None for _, i in sites):
        raise ValueError("expected a parent species")
    return sites, int(stage) - 1


def parse_label(species, text, *, gf_basis="unknown"):
    """Parse a VALD tag or reference. Charge is VALD stage minus one."""
    text = text.strip().strip("'")
    candidates = _CANDIDATE.findall(text) if "(" in text else []
    # Bibliographic parentheticals are not mass tags. Retain malformed mass
    # candidates, including bare parentheses directly followed by a site.
    candidates = [c for c in candidates if re.search(r"\([+-]?\d|\)[A-Z]", c)]
    tag = " ".join(candidates)
    try:
        parent, charge = _parent(species)
        if not candidates:
            kind = "key-only" if _KEY.search(text) else "unlabelled"
            return LineLabel(species, "", parent, kind, gf_basis=gf_basis)
        if len(candidates) != 1:
            raise ValueError("multiple mass tags")
        formula = tag.rstrip("+")
        sites = _sites(formula)
        if not any(i is not None for _, i in sites):
            raise ValueError("missing explicit mass")
        if tuple(el for el, _ in sites) != tuple(el for el, _ in parent):
            raise ValueError("elements or site count disagree with parent")
        if len(tag) - len(formula) != charge:
            raise ValueError("ionization disagrees with parent")
        kind = "resolved" if all(i is not None for _, i in sites) else "partially_labelled"
        return LineLabel(species, tag, sites, kind, gf_basis=gf_basis)
    except ValueError as exc:
        return LineLabel(species, tag, (), "unparseable", str(exc), gf_basis)
