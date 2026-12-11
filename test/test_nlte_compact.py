"""Compact NLTE grid storage: conversion, verification and reading, on a small synthetic grid."""
import os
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


# Damaged or unusual files


def test_a_computed_node_is_not_turned_into_a_filler_node(tmp_path):
    """b = 1 at every level and depth means 'not computed'; the cast must not make it so"""
    old = str(tmp_path / "old.grd")
    _write_original(old, filler=[])
    directory = DirectAccessFile(old)
    name = directory["models"].astype("U").ravel()[3]
    record = np.full((NLEVEL, NDEPTH), 1 + 2.0**-25)  # equals 1 in float32
    payload = {str(k): _file_order(np.array(directory[str(k)])) for k in directory.key}
    payload[name] = _file_order(record)
    edited = str(tmp_path / "edited.grd")  # not the file that is being read
    DirectAccessFile.write(edited, **payload)

    with pytest.raises(ValueError, match="not computed"):
        nlte_compact.convert(edited, str(tmp_path / "new.grd"))
    assert not (tmp_path / "new.grd").exists()


def _damage_level_map(path, value):
    _entry_memmap(path, "level_map", "<i4", 1)[0] = value


@pytest.mark.parametrize("value", [-1, 99])
def test_level_map_outside_the_stored_rows_is_refused(grids, value):
    old, new = grids
    nlte_compact.convert(old, new)
    _damage_level_map(new, value)

    with pytest.raises(ValueError, match="level map"):
        nlte_compact.read_compact_header(DirectAccessFile(new))


def test_record_of_the_wrong_size_is_refused_without_unpacking_it_all():
    record = nlte_compact.compress_record(np.zeros((1000, 1000), np.float32))
    with pytest.raises(ValueError, match="Corrupt record"):
        nlte_compact.decompress_record(record, (4, 4))  # declared far smaller
    with pytest.raises(ValueError, match="Corrupt record"):
        nlte_compact.decompress_record(record, (2000, 1000))  # declared larger
    garbage = np.frombuffer(b"not a zlib stream", "S17").reshape(())
    with pytest.raises(zlib.error):
        nlte_compact.decompress_record(garbage, (4, 4))


def test_input_with_reserved_entries_is_refused(tmp_path):
    old = str(tmp_path / "old.grd")
    _write_original(old)
    directory = DirectAccessFile(old)
    payload = {str(k): _file_order(np.array(directory[str(k)])) for k in directory.key}
    payload["level_map"] = np.arange(3, dtype=np.int32)
    edited = str(tmp_path / "edited.grd")
    DirectAccessFile.write(edited, **payload)

    with pytest.raises(ValueError, match="reserved"):
        nlte_compact.convert(edited, str(tmp_path / "new.grd"))


def test_a_failed_verification_leaves_the_old_target_alone(grids, monkeypatch):
    old, new = grids
    nlte_compact.convert(old, new)
    before = open(new, "rb").read()

    def fails(source, target):
        raise ValueError("differs")

    monkeypatch.setattr(nlte_compact, "verify", fails)
    with pytest.raises(ValueError, match="differs"):
        nlte_compact.convert(old, new, verify_result=True)

    assert open(new, "rb").read() == before
    assert not os.path.exists(new + ".part")


def test_conversion_with_verification_reports_it(grids):
    old, new = grids
    info = nlte_compact.convert(old, new, verify_result=True)
    assert info["verified"]["max_relative_error"] == 0.0


def _compact_with(tmp_path, grids, **replaced):
    """The compact grid with some entries replaced, in a new file"""
    old, new = grids
    nlte_compact.convert(old, new)
    directory = DirectAccessFile(new)
    payload = {str(k): _file_order(np.array(directory[str(k)])) for k in directory.key}
    payload.update({k: np.asarray(v) for k, v in replaced.items()})
    path = str(tmp_path / "damaged.grd")
    DirectAccessFile.write(path, **payload)
    return path


def test_level_index_is_checked_before_the_type_is_narrowed(tmp_path, grids):
    path = _compact_with(tmp_path, grids, level_map=np.array([0, 4294967297, 1, 0, 2], np.int64))

    with pytest.raises(ValueError, match="level map"):
        nlte_compact.read_compact_header(DirectAccessFile(path))


def test_huge_declared_record_is_refused(tmp_path, grids):
    path = _compact_with(tmp_path, grids, record_shape=np.array([50000, 50000], np.int32))

    with pytest.raises(ValueError, match="record shape"):
        nlte_compact.read_compact_header(DirectAccessFile(path))
    with pytest.raises(ValueError, match="record size"):
        nlte_compact.decompress_record(nlte_compact.compress_record(np.zeros(4)), (50000, 50000))


def test_non_finite_values_are_refused(grids):
    record = nlte_compact.compress_record(np.array([[1.0, np.nan], [2.0, 3.0]], np.float32))
    with pytest.raises(ValueError, match="finite"):
        nlte_compact.decompress_record(record, (2, 2))


def test_verification_refuses_non_finite_source_values(grids):
    old, new = grids
    nlte_compact.convert(old, new)
    name = DirectAccessFile(old)["models"].astype("U").ravel()[1]
    _entry_memmap(old, name, "f8", 1)[0] = np.nan

    with pytest.raises(ValueError):
        nlte_compact.verify(old, new)


def test_conversion_does_not_follow_a_link_at_the_temporary_name(grids):
    old, new = grids
    before = open(old, "rb").read()
    os.symlink(old, new + ".part")  # the name an earlier version used

    nlte_compact.convert(old, new, verify_result=True)

    assert open(old, "rb").read() == before
    assert nlte_compact.verify(old, new)["max_relative_error"] == 0


def test_a_new_grid_path_replaces_the_grid_that_was_read():
    from pysme.sme import SME_Structure

    nlte = SME_Structure().nlte
    nlte.set_nlte("Na", "a.grd")
    nlte.grid_data["Na"] = "read from a.grd"
    nlte.set_nlte("Na", "a.grd")
    assert "Na" in nlte.grid_data  # same file: kept
    nlte.set_nlte("Na", "b.grd")
    assert "Na" not in nlte.grid_data


def test_grid_whose_first_node_has_no_record_is_read(tmp_path):
    old, new = str(tmp_path / "old.grd"), str(tmp_path / "new.grd")
    _write_original(old, without_record=(0,))
    nlte_compact.convert(old, new)
    iused = np.array([4, 0, 3])

    assert np.array_equal(_get(old, iused), _get(new, iused))


def test_conversion_refuses_records_the_reader_would_refuse(grids, monkeypatch):
    old, new = grids
    monkeypatch.setattr(nlte_compact, "MAX_RECORD_BYTES", 64)

    with pytest.raises(ValueError, match="too large"):
        nlte_compact.convert(old, new)
    assert not os.path.exists(new)


def test_a_grid_file_with_two_entries_of_one_name_is_refused(grids):
    old, new = grids
    nlte_compact.convert(old, new)
    data = bytearray(open(new, "rb").read())
    start = data.find(b"model_002")  # the entry table comes first in the file
    data[start : start + 9] = b"model_001"
    open(new, "wb").write(bytes(data))
    names = [str(k) for k in DirectAccessFile(new).key]
    if len(set(names)) == len(names):
        pytest.skip("the name was not in the entry table")

    with pytest.raises(ValueError, match="same name"):
        nlte_compact.verify(old, new)


def test_older_file_format_is_refused(grids, monkeypatch):
    """Version 1.0 grids (the marcs2012_*.grd files) have no 'energy' entry"""
    old, new = grids

    class Version10(nlte_compact._Entries):
        def __init__(self, filename):
            super().__init__(filename)
            self.directory.version = (1, 0)

    monkeypatch.setattr(nlte_compact, "_Entries", Version10)

    with pytest.raises(ValueError, match="version 1.00"):
        nlte_compact.convert(old, new)
    assert not os.path.exists(new)
