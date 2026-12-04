"""Compact NLTE grid storage: conversion, verification and reading, on a small synthetic grid."""
import zlib

import numpy as np
import pytest

from pysme import nlte_compact
from pysme.nlte import DirectAccessFile, Grid

AXES = dict(
    feh=np.array([-1.0, 0.0]),
    grav=np.array([4.0, 4.5]),
    teff=np.array([5000.0, 5500.0, 6000.0]),
    abund=np.array([-1.0, 0.0, 1.0]),
)
NLEVEL, NDEPTH = 5, 8


def _file_order(value):
    value = np.asarray(value)
    return value.reshape(value.shape[::-1])


def _write_original(path, without_record=(), filler=None):
    shape4 = tuple(len(AXES[k]) for k in ("feh", "grav", "teff", "abund"))
    names = np.array([f"model_{i:03d}" for i in range(np.prod(shape4))], "S9").reshape(shape4)
    rng = np.random.default_rng(1)
    records = {}
    for i, name in enumerate(names.ravel()):
        record = rng.integers(1, 64, (NLEVEL, NDEPTH)) / 16.0  # exact in float32
        record[2] = record[0]  # two groups of identical level rows
        record[4] = record[1]
        if (i % 5 == 0) if filler is None else (i in filler):
            record = np.ones((NLEVEL, NDEPTH))  # filler nodes
        if i not in without_record:
            records[name.decode()] = record
    tau = np.broadcast_to(np.logspace(-4, 1, NDEPTH), shape4[:3] + (NDEPTH,)).copy()
    payload = {k: np.asarray(v) for k, v in AXES.items()}
    payload["models"] = _file_order(names)
    payload["tau"] = _file_order(tau)
    payload["conf"] = np.array([f"c{i}" for i in range(NLEVEL)], "S4")
    payload["citation"] = np.array(b"synthetic grid")
    payload.update({k: _file_order(v) for k, v in records.items()})
    DirectAccessFile.write(path, **payload)


def _get(path, iused, safe=False):
    """Run the real Grid.read_grid and Grid.interpolate on a file."""
    grid = Grid.__new__(Grid)
    grid.directory = DirectAccessFile(path)
    grid._compact = nlte_compact.read_compact_header(grid.directory)
    key = "models" if grid._compact is None else "model_index"
    grid._keys = grid.directory[key].astype("U")
    grid._xfe, grid._teff = grid.directory["abund"], grid.directory["teff"]
    grid._grav, grid._feh = grid.directory["grav"], grid.directory["feh"]
    grid._depth = grid.directory["tau"]
    grid.depth_name, grid.elem = "tau", "Na"
    grid.subgrid_size = (2, 2, 2, 2)
    grid.iused, grid.limits, grid.first_warning = iused, {}, True
    grid.safe_interpolation = safe
    atmo = {"tau": np.logspace(-3.5, 0.5, 6)}
    out = []
    for point in [(0.3, 5230, 4.2, -0.4), (-0.7, 5900, 4.45, -0.9)]:
        grid.read_grid(*point)
        out.append(grid.interpolate(*point, atmo))
    return np.array(out)


@pytest.fixture
def grids(tmp_path):
    old, new = str(tmp_path / "old.grd"), str(tmp_path / "new.grd")
    _write_original(old)
    return old, new


def _entry_memmap(path, name, dtype, count, offset=0):
    """Writable view into one entry of a grid file, to damage it on purpose"""
    directory = DirectAccessFile(path)
    index = np.where(directory.key == name)[0][0]
    return np.memmap(
        path, mode="r+", dtype=dtype, offset=int(directory.pointer[index]) + offset, shape=count
    )


@pytest.mark.parametrize(
    "iused", [np.array([True, False, True, True, True]), np.array([4, 0, 3])]
)
def test_compact_grid_gives_the_same_coefficients(grids, iused):
    old, new = grids
    info = nlte_compact.convert(old, new)
    assert info["model_records_out"] < info["model_records_in"]
    assert info["level_rows_out"] == 3
    assert np.array_equal(_get(old, iused), _get(new, iused))

    a, b = DirectAccessFile(old), DirectAccessFile(new)
    for key in ("feh", "grav", "teff", "abund", "tau", "conf", "citation"):
        assert a[key].shape == b[key].shape and a[key].dtype == b[key].dtype
        assert a[key].tobytes() == b[key].tobytes()
    # Readers without compact support look for "models": it must be absent
    assert b.get("models") is None


@pytest.mark.filterwarnings("ignore:Missing Model")
def test_safe_interpolation_fills_the_same_nodes(tmp_path):
    old, new = str(tmp_path / "old.grd"), str(tmp_path / "new.grd")
    # two nodes in the middle of the teff axis: one holds b = 1, one has no record
    _write_original(old, without_record=(32,), filler=(4,))
    nlte_compact.convert(old, new)
    iused = np.array([4, 0, 3])
    filled = _get(old, iused, safe=True)
    assert not np.array_equal(filled, _get(old, iused))
    assert np.array_equal(filled, _get(new, iused, safe=True))


def test_verify_accepts_a_converted_grid(grids):
    old, new = grids
    nlte_compact.convert(old, new)
    result = nlte_compact.verify(old, new)
    assert result["nodes_checked"] == 36
    assert result["nodes_without_record"] == 0
    assert result["max_relative_error"] == 0


@pytest.mark.parametrize("entry", ["level_map", "teff", "model_001"])
def test_verify_detects_changes(grids, entry):
    old, new = grids
    nlte_compact.convert(old, new)
    if entry == "level_map":
        data = _entry_memmap(new, entry, "i4", 2)
        data[:] = data[::-1].copy()  # swap the rows of levels 0 and 1
    elif entry == "teff":
        data = _entry_memmap(new, entry, "f8", 1)
        data[0] += 1
    else:
        # change a value in the original, after the conversion
        data = _entry_memmap(old, entry, "f8", 1)
        data[0] += 0.5
    data.flush()
    with pytest.raises(ValueError):
        nlte_compact.verify(old, new)


def test_nodes_without_a_record_stay_missing(tmp_path):
    old, new = str(tmp_path / "old.grd"), str(tmp_path / "new.grd")
    _write_original(old, without_record=(7,))
    nlte_compact.convert(old, new)
    assert DirectAccessFile(new).get("model_007") is None
    assert nlte_compact.verify(old, new)["nodes_without_record"] == 1


def test_converting_a_compact_grid_is_refused(grids, tmp_path):
    old, new = grids
    nlte_compact.convert(old, new)
    with pytest.raises(ValueError, match="already"):
        nlte_compact.convert(new, str(tmp_path / "again.grd"))


def test_input_without_node_table_is_refused(tmp_path):
    path = str(tmp_path / "other.grd")
    DirectAccessFile.write(path, teff=AXES["teff"])
    with pytest.raises(ValueError, match="not a PySME NLTE grid"):
        nlte_compact.convert(path, str(tmp_path / "new.grd"))
    assert not (tmp_path / "new.grd").exists()


def test_source_cannot_be_the_target(grids):
    old, _ = grids
    with open(old, "rb") as file:
        before = file.read()
    with pytest.raises(ValueError, match="different files"):
        nlte_compact.convert(old, old)
    with open(old, "rb") as file:
        assert file.read() == before


def test_command_line_converts_and_verifies(grids, capsys):
    old, new = grids
    nlte_compact.main([old, new, "--verify"])
    assert "verified:" in capsys.readouterr().out


def test_unknown_compact_version_raises(tmp_path):
    path = str(tmp_path / "unknown.grd")
    DirectAccessFile.write(path, compact_version=np.array([99], np.int32))
    with pytest.raises(ValueError, match="compact NLTE grid version"):
        nlte_compact.read_compact_header(DirectAccessFile(path))


def test_inaccurate_float32_cast_is_rejected(grids, tmp_path):
    old, new = grids
    name = DirectAccessFile(old)["models"].astype("U").ravel()[1]
    data = _entry_memmap(old, name, "f8", 1)
    data[0] = 1e-300  # flushes to zero in float32
    data.flush()
    with pytest.raises(ValueError, match="float32"):
        nlte_compact.convert(old, new)
    assert not (tmp_path / "new.grd").exists()


def test_compressed_record_keeps_trailing_zero_bytes(tmp_path):
    path = str(tmp_path / "bytes.grd")
    blob = b"\x78\x00abc\x00\x00\x00"
    DirectAccessFile.write(path, blob=np.frombuffer(blob, f"S{len(blob)}").reshape(()))
    assert DirectAccessFile(path)["blob"].tobytes() == blob


def test_corrupted_compressed_record_raises(grids):
    old, new = grids
    nlte_compact.convert(old, new)
    name = DirectAccessFile(new)["model_index"].astype("U").ravel()[1]
    data = _entry_memmap(new, name, "u1", 12)
    data[8] ^= 0xFF
    data.flush()
    with pytest.raises(zlib.error):
        _get(new, np.array([0, 1]))


@pytest.mark.parametrize("size", [9999, 10000, 123456])
def test_long_string_record_is_not_truncated(tmp_path, size):
    # The type name "S<size>" used to be cut to five characters when reading
    path = str(tmp_path / "long.grd")
    blob = (bytes(range(1, 256)) * (size // 255 + 1))[:size]
    DirectAccessFile.write(path, blob=np.frombuffer(blob, f"S{size}").reshape(()))
    assert DirectAccessFile(path)["blob"].tobytes() == blob
