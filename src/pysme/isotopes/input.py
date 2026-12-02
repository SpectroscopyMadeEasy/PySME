"""Construct the positional line data shared by synthesis and preselection."""
from collections import Counter
from dataclasses import dataclass
import hashlib
import logging

import numpy as np

from .data import DATA_VERSION
from .registry import IsotopologueTable, build_isotopologue_table

logger = logging.getLogger(__name__)


@dataclass
class IsotopeLineInput:
    atomic: np.ndarray
    table: IsotopologueTable
    exclusions: dict
    identity: bytes
    table_hash: bytes
    atomic_hash: bytes

    @property
    def labelled(self):
        return bool(self.table.keys or self.exclusions)

    def install(self, dll, discarded, *, reuse_ids=False):
        table = self.table
        retained = ~np.asarray(discarded, dtype=bool)
        dll.SetIsotopologues(np.count_nonzero(retained), None if reuse_ids else table.ids[retained],
                             len(table.keys), table.scale, table.B, table.mass)

    def cache_key(self):
        return hashlib.sha256(self.identity + self.table_hash + self.atomic_hash).hexdigest()


def build_line_input(linelist, mixture, *, warn=True):
    """Return native eight-column input, positional isotope table and exclusions.

    Normal feature-off synthesis uses the original LineList.atomic entry point.
    """
    atomic = linelist.atomic
    if mixture is None:
        empty = np.empty(0, dtype=float)
        table = IsotopologueTable(np.full(len(atomic), -1, dtype=np.intc), empty, empty,
                                  empty, (), ("unlabelled",) * len(atomic))
    else:
        table = build_isotopologue_table(linelist, mixture, allow_unsupported=True)
    supported = table.ids >= 0
    if supported.any():
        if "gflog_intrinsic" in linelist.columns:
            atomic[supported, 4] = linelist["gflog_intrinsic"][supported]
        else:
            # Programmatic rows can declare intrinsic gf directly or supply
            # the verified reference weight without the derived column.
            scaled = supported & (linelist["gf_basis"] == "reference_scaled")
            if scaled.any():
                atomic[scaled, 4] -= linelist["log_weight_ref"][scaled]
    exclusions = Counter(reason for reason in table.reasons if reason and reason != "unlabelled")
    if warn and exclusions:
        logger.warning("Keeping original gf for unsupported isotope labels: %s",
                       ", ".join(f"{key}={n}" for key, n in sorted(exclusions.items())))
    identity = hashlib.sha256(table.ids.tobytes())
    identity.update(repr(table.keys).encode())
    identity.update(np.asarray(linelist.species, dtype="U").tobytes())
    identity.update(atomic[:, 1].tobytes())
    for column in ("isotope_label", "isotope_hfs", "parent_id", "component_id",
                   "isotope_source_id", "isotope_source_row"):
        if column in linelist.columns:
            values = np.asarray(linelist[column], dtype="U")
            identity.update(repr((column, values.dtype.str)).encode())
            identity.update(values.tobytes())
    content = hashlib.sha256(f"isotope-table-v1/{DATA_VERSION}".encode())
    for column in (table.scale, table.B, table.mass):
        content.update(column.tobytes())
    return IsotopeLineInput(atomic, table, exclusions, identity.digest(), content.digest(),
                            hashlib.sha256(atomic.tobytes()).digest())
