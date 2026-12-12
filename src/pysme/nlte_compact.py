"""Compact storage of NLTE departure coefficient grids.

A compact grid is a DirectAccess file like the original ``.grd``, with:

* every model record stored as a float32 array that is byte-shuffled and
  zlib-compressed on its own, so that single models can still be read;
* grid nodes with identical records sharing one stored record;
* level rows that are identical in all models stored once.  ``level_map`` gives
  the stored row of each original level, ``record_shape`` the shape of a stored
  record, and ``compact_version`` the version of this layout;
* the node table ``models`` renamed to ``model_index``, so that PySME versions
  without compact grid support fail when loading instead of using wrong rows.

All other entries are copied unchanged.  The only loss of precision is the cast
from float64 to float32; conversion stops if that cast changes any value by more
than ``MAX_REL`` (relative).

Command line::

    python -m pysme.nlte_compact SOURCE TARGET [--verify]
"""
import argparse
import hashlib
import os
import tempfile
import zlib

import numpy as np

COMPACT_VERSION = 1
# A stored record (levels x depths, float32) larger than this is not a grid
# record; it also limits what a damaged header can make us decompress
MAX_RECORD_BYTES = 64 * 1024**2
# Largest accepted relative change from the float64 -> float32 cast
MAX_REL = 1.2e-7
_NEW_KEYS = {"compact_version", "level_map", "record_shape"}


def compress_record(record):
    """Byte-shuffle and zlib-compress a float32 array into one string record"""
    data = np.ascontiguousarray(record, "<f4").view("u1").reshape(-1, 4).T.tobytes()
    blob = zlib.compress(data, 6)
    # frombuffer keeps trailing zero bytes, np.array(blob) is not guaranteed to
    return np.frombuffer(blob, f"S{len(blob)}").reshape(())


def decompress_record(record, shape):
    """Inverse of compress_record

    The size of the result is fixed by ``shape``; a record that decompresses to
    anything else is refused, without first decompressing all of it.
    """
    expected = int(np.prod(shape, dtype=np.int64)) * 4
    if not 0 < expected <= MAX_RECORD_BYTES:
        raise ValueError(f"Invalid record size in a compact NLTE grid: {shape}")
    decoder = zlib.decompressobj()
    data = decoder.decompress(record.tobytes(), expected + 1)  # zlib.error if damaged
    if len(data) != expected or not decoder.eof or decoder.unconsumed_tail:
        raise ValueError(
            f"Corrupt record in a compact NLTE grid: expected {expected} bytes, "
            "got a different size"
        )
    shuffled = np.frombuffer(data, np.uint8)
    values = np.ascontiguousarray(shuffled.reshape(4, -1).T).view("<f4").reshape(shape)
    if not np.isfinite(values).all():
        raise ValueError("Corrupt record in a compact NLTE grid: not a finite number")
    return values


def read_compact_header(directory):
    """Return (level_map, record_shape) of a compact grid, None for the original format"""
    version = directory.get("compact_version")
    if version is None:
        return None
    version = int(np.asarray(version).reshape(-1)[0])
    if version != COMPACT_VERSION:
        raise ValueError(f"Unknown compact NLTE grid version: {version}")
    level_map = np.asarray(directory["level_map"])
    record_shape = tuple(int(n) for n in np.asarray(directory["record_shape"]).ravel())
    if len(record_shape) != 2 or min(record_shape) < 1:
        raise ValueError(f"Invalid record shape in a compact NLTE grid: {record_shape}")
    if record_shape[0] * record_shape[1] * 4 > MAX_RECORD_BYTES:
        raise ValueError(f"Invalid record shape in a compact NLTE grid: {record_shape}")
    if level_map.dtype.kind not in "iu" or level_map.ndim != 1 or level_map.size == 0:
        raise ValueError("Invalid level map in a compact NLTE grid")
    # checked before any change of the integer type: 4294967297 must not become 1
    if level_map.min() < 0 or level_map.max() >= record_shape[0]:
        raise ValueError(
            "The level map of a compact NLTE grid points outside the stored "
            f"{record_shape[0]} level rows"
        )
    return level_map.astype(np.int32), record_shape


class _Entries:
    """Access to all entries of a grid file by name.

    DirectAccessFile searches the key table for every access, which is too slow
    when all of the (up to 10^5) records are visited.
    """

    def __init__(self, filename):
        # imported here because pysme.nlte imports this module
        from .nlte import DirectAccessFile

        self.directory = DirectAccessFile(filename)
        self.position = {str(k): i for i, k in enumerate(self.directory.key)}
        if len(self.position) != len(self.directory.key):
            # the reader and the check could read different entries of one name
            raise ValueError("The grid file has several entries with the same name")
        self._raw = np.memmap(filename, mode="r", dtype="u1")

    def __contains__(self, name):
        return name in self.position

    def __getitem__(self, name):
        i = self.position[name]
        shape = tuple(int(n) for n in self.directory.shape[i][::-1])
        dtype = np.dtype(self.directory.dtype[i])
        offset = int(self.directory.pointer[i])
        nbytes = int(np.prod(shape, dtype=np.int64)) * dtype.itemsize
        return np.frombuffer(self._raw[offset : offset + nbytes], dtype).reshape(shape)

    def node_names(self, key):
        """Names of the model records of all grid nodes, as one flat list"""
        return [str(n) for n in np.asarray(self[key]).astype("U").ravel()]


def _file_order(value):
    # DirectAccessFile.write stores value.shape, reading uses shape[::-1]
    return value.reshape(value.shape[::-1])


def convert(source, target, verify_result=False):
    """Convert an original NLTE grid to the compact layout.

    Parameters
    ----------
    source : str
        Grid in the original format.
    target : str
        Output file.  It is only created if the whole conversion succeeds.
    verify_result : bool
        Compare every grid node of the result with the original (see `verify`)
        before it replaces ``target``.

    Returns
    -------
    dict
        Numbers of grid nodes, model records and level rows, and the largest
        relative error of the float32 cast.
    """
    from .nlte import DirectAccessFile

    if os.path.exists(target) and os.path.samefile(source, target):
        raise ValueError("Source and target must be different files")
    entries = _Entries(source)
    version = tuple(entries.directory.version)
    if version < (1, 10):
        raise ValueError(
            f"Only grids in version 1.10 of the file format (the *_pysme.grd files) "
            f"can be converted; this one is version {version[0]}.{version[1]:02d}. "
            "Older grids have no 'energy' entry, which the result would claim to have."
        )
    if "compact_version" in entries:
        raise ValueError("The input grid is already in the compact format")
    if "models" not in entries:
        raise ValueError("The input has no 'models' entry: not a PySME NLTE grid")
    clash = sorted((_NEW_KEYS | {"model_index"}) & set(entries.position))
    if clash:
        raise ValueError(f"The input has entries reserved by the compact format: {clash}")
    node_names = entries.node_names("models")
    referenced = [n for n in dict.fromkeys(node_names) if n in entries]
    if not referenced:
        raise ValueError("No model records found in the input grid")

    # Pass 1: find identical records and identical level rows, check the cast
    shape = entries[referenced[0]].shape
    dtype = entries[referenced[0]].dtype
    canonical, by_digest, unique = {}, {}, []
    level_hash = [hashlib.blake2b() for _ in range(shape[0])]
    max_rel = 0.0
    for name in referenced:
        record = entries[name]
        if record.shape != shape or record.dtype != dtype:
            raise ValueError(f"Inconsistent model record {name}")
        data = record.tobytes()
        digest = hashlib.blake2b(data).digest()
        if digest in by_digest:
            if entries[by_digest[digest]].tobytes() != data:
                raise RuntimeError("Hash collision between model records")
            canonical[name] = by_digest[digest]
            continue
        by_digest[digest] = canonical[name] = name
        unique.append(name)
        cast = record.astype(np.float32).astype(np.float64)
        if not (np.isfinite(record).all() and np.isfinite(cast).all()):
            raise ValueError(f"Non-finite values in model record {name}")
        difference = np.abs(cast - record)
        if np.any(difference > MAX_REL * np.abs(record)):
            raise ValueError(f"float32 cast is not accurate enough in {name}")
        if np.all(cast == 1) and not np.all(record == 1):
            # b = 1 at every level and depth marks a node that was not computed
            raise ValueError(
                f"The float32 cast makes every coefficient of {name} exactly 1, "
                "which means a node that was not computed"
            )
        nonzero = record != 0
        if nonzero.any():
            error = difference[nonzero] / np.abs(record[nonzero])
            max_rel = max(max_rel, float(error.max()))
        for level, hasher in enumerate(level_hash):
            hasher.update(record[level].tobytes())

    rows, level_map, first_level = {}, np.empty(shape[0], np.int32), []
    for level, hasher in enumerate(level_hash):
        key = hasher.digest()
        if key not in rows:
            rows[key] = len(first_level)
            first_level.append(level)
        level_map[level] = rows[key]
    first_level = np.array(first_level)
    if len(first_level) * shape[1] * 4 > MAX_RECORD_BYTES:
        raise ValueError(
            "The records are too large for the compact format: "
            f"{len(first_level)} x {shape[1]} values"
        )

    # Pass 2: assemble the output, keeping the original order of the entries
    models = np.array(entries["models"])
    models.ravel()[:] = [canonical.get(n, n).encode() for n in node_names]
    stored = set(unique)
    output = {}
    for name in entries.position:
        if name == "models":
            output["model_index"] = _file_order(models)
        elif name in canonical:
            if name not in stored:
                continue
            record = entries[name]
            reduced = record[first_level]
            if reduced[level_map].tobytes() != record.tobytes():
                raise RuntimeError(f"Level rows are not identical in {name}")
            output[name] = compress_record(reduced.astype(np.float32))
        else:
            output[name] = _file_order(np.array(entries[name]))
    output["level_map"] = level_map
    output["compact_version"] = np.array([COMPACT_VERSION], np.int32)
    output["record_shape"] = np.array([len(first_level), shape[1]], np.int32)

    # created here, so that no other file (or link) can be at that place
    handle, partial = tempfile.mkstemp(
        prefix=os.path.basename(target) + ".", suffix=".part", dir=os.path.dirname(os.path.abspath(target))
    )
    os.close(handle)
    try:
        DirectAccessFile.write(partial, **output)
        verified = verify(source, partial) if verify_result else None
        os.replace(partial, target)
    finally:
        if os.path.exists(partial):
            os.remove(partial)

    info = {
        "nodes": len(node_names),
        "model_records_in": len(referenced),
        "model_records_out": len(unique),
        "levels_in": int(shape[0]),
        "level_rows_out": int(len(first_level)),
        "max_relative_error": max_rel,
    }
    if verify_result:
        info["verified"] = verified
    return info


def verify(source, target):
    """Check a compact grid against the original grid it was made from.

    Every level and depth of every grid node must equal the original value cast
    to float32, within ``MAX_REL`` of the float64 value, and all other entries
    must be unchanged.

    Raises
    ------
    ValueError
        At the first difference.

    Returns
    -------
    dict
        Number of grid nodes checked, nodes without a model record, and the
        largest relative difference from the float64 values.
    """
    original, compact = _Entries(source), _Entries(target)
    header = read_compact_header(compact.directory)
    if header is None:
        raise ValueError("The target grid is not in the compact format")
    level_map, record_shape = header
    names = original.node_names("models")
    new_names = compact.node_names("model_index")
    if original["models"].shape != compact["model_index"].shape:
        raise ValueError("The node tables have different shapes")

    missing, max_rel, decoded_name, decoded = 0, 0.0, None, None
    # sorted by stored record: each one is decompressed once, one at a time
    for new_name, name in sorted(zip(new_names, names)):
        if name not in original:
            if new_name != name or new_name in compact:
                raise ValueError(f"Node without a model record changed: {name}")
            missing += 1
            continue
        if new_name != decoded_name:
            decoded = decompress_record(compact[new_name], record_shape)[level_map]
            decoded_name = new_name
        record = original[name]
        if not np.isfinite(record).all():
            raise ValueError(f"Non-finite values in model record {name}")
        cast = record.astype("<f4")
        if decoded.shape != cast.shape or decoded.tobytes() != cast.tobytes():
            raise ValueError(f"Departure coefficients differ for model {name}")
        if np.all(decoded == 1) != np.all(record == 1):
            raise ValueError(f"Model {name} would be taken for a node that was not computed")
        difference = np.abs(decoded.astype(np.float64) - record)
        if np.any(difference > MAX_REL * np.abs(record)):
            raise ValueError(f"float32 cast is not accurate enough in {name}")
        nonzero = record != 0
        if nonzero.any():
            error = difference[nonzero] / np.abs(record[nonzero])
            max_rel = max(max_rel, float(error.max()))

    records = set(names)
    others = {k for k in original.position if k not in records and k != "models"}
    new_records = set(new_names)
    new_others = {
        k for k in compact.position if k not in new_records and k != "model_index"
    }
    if new_others != others | _NEW_KEYS:
        raise ValueError(
            f"Different entries: {sorted(new_others ^ (others | _NEW_KEYS))[:5]}"
        )
    for key in others:
        a, b = original[key], compact[key]
        if a.shape != b.shape or a.dtype != b.dtype or a.tobytes() != b.tobytes():
            raise ValueError(f"Entry {key} differs")

    return {
        "nodes_checked": len(names),
        "nodes_without_record": missing,
        "max_relative_error": max_rel,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="python -m pysme.nlte_compact",
        description="Convert an NLTE departure coefficient grid to the compact format.",
    )
    parser.add_argument("source", help="grid in the original format")
    parser.add_argument("target", help="compact grid to write")
    parser.add_argument(
        "--verify",
        action="store_true",
        help="before the result is saved, compare every grid node with the original",
    )
    args = parser.parse_args(argv)
    info = convert(args.source, args.target, verify_result=args.verify)
    verified = info.pop("verified", None)
    print("converted:", info)
    sizes = os.path.getsize(args.source), os.path.getsize(args.target)
    print(f"size: {sizes[0]} -> {sizes[1]} bytes ({sizes[0] / sizes[1]:.1f}x)")
    if args.verify:
        print("verified:", verified)


if __name__ == "__main__":
    main()
