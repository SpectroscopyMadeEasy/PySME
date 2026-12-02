"""Versioned AGSS09, NIST and Barklem & Collet data."""
import csv
import math
from dataclasses import dataclass
from decimal import Decimal
from functools import lru_cache
from importlib.resources import files
from types import MappingProxyType

DATA_VERSION = "2026-12-01"


@dataclass(frozen=True)
class Nuclide:
    mass: float
    fraction: float


@dataclass(frozen=True)
class Diatomic:
    elements: tuple
    mu_parent: float
    omega: float
    omega_x: float | None
    supported: bool


def _rows(name):
    with files(__package__).joinpath("data", name).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


@lru_cache(maxsize=1)
def load_data():
    """Return read-only element → nuclides and molecular formula → constants."""
    elements, totals, rounding = {}, {}, {}
    for row in _rows("nuclides.csv"):
        el, number = row["element"], int(row["mass_number"])
        fraction = Decimal(row["agss09_fraction"])
        mass = float(row["atomic_mass_u"])
        if not (fraction.is_finite() and 0 < fraction <= 1 and math.isfinite(mass) and mass > 0):
            raise ValueError(f"Invalid reference data for {number}{el}")
        nuclides = elements.setdefault(el, {})
        if number in nuclides or number <= 0:
            raise ValueError(f"Invalid or duplicate mass number {number}{el}")
        nuclides[number] = Nuclide(mass, float(fraction))
        totals[el] = totals.get(el, 0) + fraction
        rounding[el] = rounding.get(el, 0) + Decimal("0.5").scaleb(fraction.as_tuple().exponent)
    for el, total in totals.items():
        if abs(total - 1) > rounding[el]:
            raise ValueError(f"{el} fractions sum to {total}, outside printed rounding")
    molecules = {}
    for row in _rows("diatomics.csv"):
        names = row["element1"], row["element2"]
        masses = []
        for site, el in zip(row["parent"].split("-"), names, strict=True):
            masses.append(elements[el][int(site.removesuffix(el))].mass)
        mu = math.prod(masses) / sum(masses)
        if not math.isclose(mu, float(row["mu_parent_u"]), rel_tol=1e-14):
            raise ValueError(f"Inconsistent parent mass for {row['species']}")
        molecules[row["species"]] = Diatomic(
            names, mu, float(row["omega_e_cm_1"]),
            float(row["omega_e_x_e_cm_1"]) if row["omega_e_x_e_cm_1"] else None,
            row["in_v1_species_scope"] == "1",
        )
    return (MappingProxyType({el: MappingProxyType(v) for el, v in elements.items()}),
            MappingProxyType(molecules))
