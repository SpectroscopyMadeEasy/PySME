"""Number fractions within each element, independent of total elemental abundance."""
import math
import re
from numbers import Integral, Real

from .data import DATA_VERSION, load_data


def parse_ratio_parameter(name):
    """Return (element, pivot, isotope) for a logiso parameter, or None."""
    words = str(name).lower().split()
    if not words or words[0] != "logiso":
        return None
    if len(words) != 3 or not re.fullmatch(r"[1-9]\d*/[1-9]\d*", words[2]):
        raise ValueError(f"Invalid ratio parameter {name!r}, expected 'logiso El p/i'")
    p, i = map(int, words[2].split("/"))
    return words[1].capitalize(), p, i


def _number(x):
    if isinstance(x, bool) or not isinstance(x, Real) or not math.isfinite(x):
        raise ValueError(f"Expected a finite number, got {x!r}")
    return float(x)


class IsotopeMixture:
    def __init__(self, reference="AGSS09"):
        if reference != "AGSS09":
            raise ValueError(f"Unknown isotope mixture {reference!r}")
        self._fractions = {}
        self._pivots = {}

    def fractions(self, element):
        """Return a fresh mass-number → normalized number-fraction mapping."""
        if element in self._fractions:
            return self._fractions[element].copy()
        nuclides = load_data()[0].get(element)
        if nuclides is None:
            raise ValueError(f"No AGSS09 data for {element!r}")
        total = math.fsum(n.fraction for n in nuclides.values())
        return {i: n.fraction / total for i, n in nuclides.items()}

    @staticmethod
    def _site(fractions, i):
        if isinstance(i, bool) or not isinstance(i, Integral) or i not in fractions:
            raise ValueError(f"Unknown mass number {i!r}, expected one of {list(fractions)}")
        return fractions[i]

    def set_fractions(self, element, fractions):
        """Install a complete fixed composition, including explicit zeros, and reset its pivot."""
        current = self.fractions(element)
        for i in fractions:
            self._site(current, i)
        values = {int(i): _number(x) for i, x in fractions.items()}
        total = math.fsum(values.values())
        if values.keys() != current.keys() or min(values.values()) < 0 or abs(total - 1) > 1e-12:
            raise ValueError(f"Expected all {element} fractions, nonnegative and summing to one")
        self._fractions[element] = {i: x / total for i, x in values.items()}
        self._pivots.pop(element, None)

    def get_q(self, element, p, i):
        f = self.fractions(element)
        a, b = self._site(f, p), self._site(f, i)
        if p == i or min(a, b) == 0:
            raise ValueError("A log ratio requires two distinct positive fractions")
        return math.log10(a) - math.log10(b)

    def ratio(self, element, p, i, *, line_labels=None):
        """Return N(p)/N(i), optionally checking a supplied line selection for fitting."""
        if line_labels is not None:
            from .registry import validate_ratio_lines
            validate_ratio_lines(line_labels, element)
        q = self.get_q(element, p, i)
        try:
            ratio = 10.0 ** q
        except OverflowError as exc:
            raise ValueError("Linear ratio exceeds floating-point range; use get_q") from exc
        if ratio == 0:
            raise ValueError("Linear ratio underflows; use get_q")
        return ratio

    def set_ratios(self, element, *, pivot, ratios):
        """Set linear pivot/isotope ratios. Omitted isotopes retain their ratio to the pivot."""
        q = {}
        for i, ratio in ratios.items():
            if _number(ratio) <= 0:
                raise ValueError("Isotope ratios must be positive")
            q[i] = math.log10(ratio)
        self._set_qs(element, pivot, q)

    def set_q(self, element, p, i, q):
        self._set_qs(element, p, {i: _number(q)})

    def _set_qs(self, element, pivot, q):
        f = self.fractions(element)
        fp = self._site(f, pivot)
        if self._pivots.get(element, pivot) != pivot:
            raise ValueError(f"Mixed pivots for {element}")
        if not q or fp == 0 or pivot in q:
            raise ValueError("Expected independent ratios to a positive pivot")
        for i in q:
            if self._site(f, i) == 0:
                raise ValueError("A fixed zero cannot be fitted")
        logweights = {i: -q[i] if i in q else math.log10(x) - math.log10(fp)
                      for i, x in f.items() if x > 0}
        peak = max(logweights.values())
        weights = {i: 10 ** (w - peak) for i, w in logweights.items()}
        total = math.fsum(weights.values())
        fractions = {i: weights.get(i, 0.) / total for i in f}
        if any(fractions[i] == 0 for i in weights):
            raise ValueError("Ratio implies an unrepresentably small positive fraction")
        self._fractions[element] = fractions
        self._pivots[element] = int(pivot)

    def to_dict(self):
        return {"version": 1, "reference": "AGSS09", "data_version": DATA_VERSION,
                "elements": {el: {"fractions": {str(i): v for i, v in f.items()},
                                  "pivot": self._pivots.get(el)}
                             for el, f in self._fractions.items()}}

    @classmethod
    def from_dict(cls, data):
        if data["version"] != 1 or data["data_version"] != DATA_VERSION:
            raise ValueError("Unknown isotope mixture or data version")
        mix = cls(data["reference"])
        for el, info in data["elements"].items():
            values = info["fractions"]
            if any(not isinstance(i, str) or not i.isdecimal() or str(int(i)) != i for i in values):
                raise ValueError("Invalid serialized mass number")
            fractions = {int(i): v for i, v in values.items()}
            mix.set_fractions(el, fractions)
            # Restoring already-normalized model output must preserve the
            # exact native table, even when its rounded entries sum one ulp low.
            if abs(math.fsum(fractions.values()) - 1.) <= math.ulp(1.):
                mix._fractions[el] = {i: float(x) for i, x in fractions.items()}
            pivot = info["pivot"]
            if pivot is not None:
                if mix._site(mix._fractions[el], pivot) <= 0:
                    raise ValueError("Invalid stored pivot")
                mix._pivots[el] = pivot
        return mix

    def copy(self):
        return self.from_dict(self.to_dict())
