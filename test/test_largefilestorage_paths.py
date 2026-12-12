# -*- coding: utf-8 -*-
import hashlib
import os
import shutil
import tarfile
from pathlib import Path

import pytest

from pysme import large_file_storage as lfs_module
from pysme.large_file_storage import LargeFileStorage

REAL_PROBE = lfs_module._probe_speed  # the fixture below replaces it in the tests


@pytest.fixture(autouse=True)
def no_speed_test(monkeypatch):
    """No network access: every server counts as unreachable unless a test says otherwise"""
    monkeypatch.setattr(lfs_module, "_probe_speed", lambda url: 0.0)
    monkeypatch.setattr(lfs_module, "_mirror_speeds", {})


def test_lfs_storage_tilde_path_is_expanded(monkeypatch, tmp_path):
    fake_home = tmp_path / "home"
    fake_home.mkdir()
    monkeypatch.setenv("HOME", str(fake_home))
    # On Windows, "~" is expanded from USERPROFILE rather than HOME.
    monkeypatch.setenv("USERPROFILE", str(fake_home))

    lfs = LargeFileStorage(
        server="http://example.com",
        pointers={},
        storage="~/.sme/test_cache",
    )

    expected = Path(str(fake_home)).resolve() / ".sme" / "test_cache"
    assert lfs.current == expected
    assert os.environ["XDG_CACHE_HOME"] == str(expected)
    assert expected.exists()


def test_get_urls_supports_multiple_servers(tmp_path):
    lfs = LargeFileStorage(
        server=["https://mirror-a.example", "https://mirror-b.example/"],
        pointers={"foo.grd": "nlte_grids/foo_v1.grd.gz"},
        storage=str(tmp_path / "cache"),
    )

    assert lfs.get_urls("foo.grd") == [
        "https://mirror-a.example/nlte_grids/foo_v1.grd.gz",
        "https://mirror-b.example/nlte_grids/foo_v1.grd.gz",
    ]


def test_get_urls_supports_pointer_lists_and_absolute_urls(tmp_path):
    lfs = LargeFileStorage(
        server=["https://mirror-a.example"],
        pointers={
            "foo.grd": [
                "https://zenodo.org/records/1/files/foo.grd?download=1",
                "nlte_grids/foo_v1.grd.gz",
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    assert lfs.get_urls("foo.grd") == [
        "https://zenodo.org/records/1/files/foo.grd?download=1",
        "https://mirror-a.example/nlte_grids/foo_v1.grd.gz",
    ]


def test_get_urls_supports_pointer_dict_metadata(tmp_path):
    lfs = LargeFileStorage(
        server=["https://mirror-a.example"],
        pointers={
            "foo.grd": [
                {
                    "url": "https://zenodo.org/records/1/files/foo.grd?download=1",
                    "md5": "00112233445566778899aabbccddeeff",
                    "sha256": "abc123",
                    "size": 42,
                },
                {
                    "url": "nlte_grids/foo_v1.grd.gz",
                    "md5": "ffeeddccbbaa99887766554433221100",
                    "sha256": "def456",
                },
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    targets = lfs.get_targets("foo.grd")

    assert [target.url for target in targets] == [
        "https://zenodo.org/records/1/files/foo.grd?download=1",
        "https://mirror-a.example/nlte_grids/foo_v1.grd.gz",
    ]
    assert targets[0].md5 == "00112233445566778899aabbccddeeff"
    assert targets[0].sha256 == "abc123"
    assert targets[0].size == 42
    assert targets[1].md5 == "ffeeddccbbaa99887766554433221100"
    assert targets[1].sha256 == "def456"
    assert targets[1].size is None


def test_get_falls_back_to_next_mirror(monkeypatch, tmp_path):
    payload = tmp_path / "payload.bin"
    payload.write_bytes(b"test")

    calls = []

    def fake_download_file(url, cache=True, pkgname=""):
        calls.append(url)
        if "mirror-a" in url:
            raise OSError("mirror-a unreachable")
        return str(payload)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)

    lfs = LargeFileStorage(
        server=["https://mirror-a.example", "https://mirror-b.example"],
        pointers={"foo.grd": "nlte_grids/foo_v1.grd"},
        storage=str(tmp_path / "cache"),
    )

    got = lfs.get("foo.grd")

    assert got == str(payload)
    assert calls == [
        "https://mirror-a.example/nlte_grids/foo_v1.grd",
        "https://mirror-b.example/nlte_grids/foo_v1.grd",
    ]


def test_get_falls_back_when_first_payload_is_html_error_page(monkeypatch, tmp_path):
    bad_payload = tmp_path / "bad.html"
    bad_payload.write_text("<!DOCTYPE html><html><body>login required</body></html>")
    good_payload = tmp_path / "good.grd"
    good_payload.write_bytes(b"grid-data")

    calls = []

    def fake_download_file(url, cache=True, pkgname=""):
        calls.append(url)
        if "nadc" in url:
            return str(bad_payload)
        return str(good_payload)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)

    lfs = LargeFileStorage(
        server=["https://mirror.example"],
        pointers={
            "foo.grd": [
                "https://nadc.example/res/file_upload/download?id=1",
                "nlte_grids/foo_v1.grd",
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    got = lfs.get("foo.grd")

    assert got == str(good_payload)
    assert calls == [
        "https://nadc.example/res/file_upload/download?id=1",
        "https://mirror.example/nlte_grids/foo_v1.grd",
    ]


def test_get_falls_back_when_first_payload_size_mismatches(monkeypatch, tmp_path):
    bad_payload = tmp_path / "bad.grd"
    bad_payload.write_bytes(b"tiny")
    good_payload = tmp_path / "good.grd"
    good_payload.write_bytes(b"grid-data")

    calls = []

    def fake_download_file(url, cache=True, pkgname=""):
        calls.append(url)
        if "nadc" in url:
            return str(bad_payload)
        return str(good_payload)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)

    lfs = LargeFileStorage(
        server=["https://mirror.example"],
        pointers={
            "foo.grd": [
                {
                    "url": "https://nadc.example/res/file_upload/download?id=1",
                    "size": 12,
                },
                {"url": "nlte_grids/foo_v1.grd", "size": len(good_payload.read_bytes())},
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    got = lfs.get("foo.grd")

    assert got == str(good_payload)
    assert calls == [
        "https://nadc.example/res/file_upload/download?id=1",
        "https://mirror.example/nlte_grids/foo_v1.grd",
    ]


def test_get_falls_back_when_first_payload_checksum_mismatches(monkeypatch, tmp_path):
    bad_payload = tmp_path / "bad.grd"
    bad_payload.write_bytes(b"grid-a")
    good_payload = tmp_path / "good.grd"
    good_payload.write_bytes(b"grid-b")
    good_sha256 = hashlib.sha256(good_payload.read_bytes()).hexdigest()

    calls = []

    def fake_download_file(url, cache=True, pkgname=""):
        calls.append(url)
        if "nadc" in url:
            return str(bad_payload)
        return str(good_payload)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)

    lfs = LargeFileStorage(
        server=["https://mirror.example"],
        pointers={
            "foo.grd": [
                {
                    "url": "https://nadc.example/res/file_upload/download?id=1",
                    "sha256": "deadbeef",
                },
                {
                    "url": "nlte_grids/foo_v1.grd",
                    "sha256": good_sha256,
                },
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    got = lfs.get("foo.grd")

    assert got == str(good_payload)
    assert calls == [
        "https://nadc.example/res/file_upload/download?id=1",
        "https://mirror.example/nlte_grids/foo_v1.grd",
    ]


def test_get_falls_back_when_first_payload_md5_mismatches(monkeypatch, tmp_path):
    bad_payload = tmp_path / "bad.grd"
    bad_payload.write_bytes(b"grid-a")
    good_payload = tmp_path / "good.grd"
    good_payload.write_bytes(b"grid-b")
    good_md5 = hashlib.md5(good_payload.read_bytes()).hexdigest()

    calls = []

    def fake_download_file(url, cache=True, pkgname=""):
        calls.append(url)
        if "zenodo" in url:
            return str(bad_payload)
        return str(good_payload)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)

    lfs = LargeFileStorage(
        server=["https://mirror.example"],
        pointers={
            "foo.grd": [
                {
                    "url": "https://zenodo.org/records/1/files/foo.grd?download=1",
                    "md5": "deadbeef",
                },
                {
                    "url": "nlte_grids/foo_v1.grd",
                    "md5": good_md5,
                },
            ]
        },
        storage=str(tmp_path / "cache"),
    )

    got = lfs.get("foo.grd")

    assert got == str(good_payload)
    assert calls == [
        "https://zenodo.org/records/1/files/foo.grd?download=1",
        "https://mirror.example/nlte_grids/foo_v1.grd",
    ]


def test_get_rejects_when_md5_matches_but_sha256_mismatches(monkeypatch, tmp_path):
    payload = tmp_path / "payload.grd"
    payload.write_bytes(b"grid-a")
    good_md5 = hashlib.md5(payload.read_bytes()).hexdigest()

    monkeypatch.setattr(
        lfs_module,
        "download_file",
        lambda url, cache=True, pkgname="": str(payload),
    )

    lfs = LargeFileStorage(
        server=["https://mirror.example"],
        pointers={
            "foo.grd": {
                "url": "https://zenodo.org/records/1/files/foo.grd?download=1",
                "md5": good_md5,
                "sha256": "deadbeef",
            }
        },
        storage=str(tmp_path / "cache"),
    )

    with pytest.raises(FileNotFoundError, match=r"checksum mismatch"):
        lfs.get("foo.grd")


def _make_test_tarball(tmp_path, root_name, members):
    root = tmp_path / root_name
    root.mkdir()
    for name, data in members.items():
        target = root / name
        target.write_bytes(data)

    tar_path = tmp_path / f"{root_name}.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tf:
        tf.add(root, arcname=root_name)
    return tar_path


def test_get_extracts_historical_nlte_tar_archives(monkeypatch, tmp_path):
    tar_path = _make_test_tarball(
        tmp_path,
        "nlte_Na_scatt_pysme",
        {
            "label_Na.txt": b"label",
            "atmos_Na.txt": b"atmos",
            "nlte_Na_scatt_pysme.grd": b"grid-data",
        },
    )

    monkeypatch.setattr(
        lfs_module,
        "download_file",
        lambda url, cache=True, pkgname="": str(tar_path),
    )

    def fake_store_processed_file(self, url, filename):
        cached = tmp_path / "cached_nlte_Na_scatt_pysme.grd"
        shutil.copy2(filename, cached)
        return str(cached)

    monkeypatch.setattr(
        LargeFileStorage,
        "_store_processed_file",
        fake_store_processed_file,
    )

    lfs = LargeFileStorage(
        server=["https://mirror-a.example"],
        pointers={
            "nlte_Na_pysme.grd": "https://zenodo.org/api/records/3960831/files/nlte_Na_scatt_pysme.tar.gz/content"
        },
        storage=str(tmp_path / "cache"),
    )

    got = Path(lfs.get("nlte_Na_pysme.grd"))

    assert got.name == "cached_nlte_Na_scatt_pysme.grd"
    assert got.read_bytes() == b"grid-data"


def test_get_rejects_historical_nlte_tar_without_matching_pysme_grid(monkeypatch, tmp_path):
    tar_path = _make_test_tarball(
        tmp_path,
        "nlte_Na_scatt_pysme",
        {
            "label_Na.txt": b"label",
            "atmos_Na.txt": b"atmos",
        },
    )

    monkeypatch.setattr(
        lfs_module,
        "download_file",
        lambda url, cache=True, pkgname="": str(tar_path),
    )

    lfs = LargeFileStorage(
        server=["https://mirror-a.example"],
        pointers={
            "nlte_Na_pysme.grd": "https://zenodo.org/api/records/3960831/files/nlte_Na_scatt_pysme.tar.gz/content"
        },
        storage=str(tmp_path / "cache"),
    )

    with pytest.raises(FileNotFoundError, match=r"Expected exactly one pysme \.grd"):
        lfs.get("nlte_Na_pysme.grd")


def test_get_rejects_historical_nlte_tar_with_multiple_matching_pysme_grids(monkeypatch, tmp_path):
    tar_path = _make_test_tarball(
        tmp_path,
        "nlte_Na_scatt_pysme",
        {
            "label_Na.txt": b"label",
            "atmos_Na.txt": b"atmos",
            "nlte_Na_scatt_pysme.grd": b"grid-a",
            "nlte_Na_ama51_pysme.grd": b"grid-b",
        },
    )

    monkeypatch.setattr(
        lfs_module,
        "download_file",
        lambda url, cache=True, pkgname="": str(tar_path),
    )

    lfs = LargeFileStorage(
        server=["https://mirror-a.example"],
        pointers={
            "nlte_Na_pysme.grd": "https://zenodo.org/api/records/3960831/files/nlte_Na_scatt_pysme.tar.gz/content"
        },
        storage=str(tmp_path / "cache"),
    )

    with pytest.raises(FileNotFoundError, match=r"Expected exactly one pysme \.grd"):
        lfs.get("nlte_Na_pysme.grd")


def _copies_storage(tmp_path, preferred_mirror=None):
    """Two copies of one file on two servers, then an older file as fallback"""
    pointers = {
        key: [
            {"url": f"https://nadc.china-vo.org/{key}", "md5": md5},
            {"url": f"https://zenodo.org/{key}", "md5": md5},
            {"url": f"https://old.example/{key}", "md5": "other"},
        ]
        for key, md5 in (("a.grd", "aaa"), ("b.grd", "bbb"))
    }
    return LargeFileStorage([], pointers, str(tmp_path / "cache"), preferred_mirror)


def _hosts(lfs, key):
    return [t.url.split("/")[2] for t in lfs._order_mirrors(lfs.get_targets(key))]


def test_fastest_copy_is_tried_first_and_speed_is_tested_once(monkeypatch, tmp_path):
    probed = []

    def speed(url):
        probed.append(url)
        return 8e6 if "zenodo" in url else 1e6

    monkeypatch.setattr(lfs_module, "_probe_speed", speed)
    lfs = _copies_storage(tmp_path)

    expected = ["zenodo.org", "nadc.china-vo.org", "old.example"]
    assert _hosts(lfs, "a.grd") == expected
    assert _hosts(lfs, "b.grd") == expected
    assert len(probed) == 2


def test_order_is_kept_if_no_server_answers_the_speed_test(tmp_path):
    lfs = _copies_storage(tmp_path)
    assert _hosts(lfs, "a.grd") == ["nadc.china-vo.org", "zenodo.org", "old.example"]


@pytest.mark.parametrize("preferred", ["zenodo", "Zenodo", "zenodo.org"])
def test_preferred_mirror_skips_the_speed_test(monkeypatch, tmp_path, preferred):
    monkeypatch.setattr(lfs_module, "_probe_speed", lambda url: pytest.fail("tested"))
    lfs = _copies_storage(tmp_path, preferred)
    assert _hosts(lfs, "a.grd") == ["zenodo.org", "nadc.china-vo.org", "old.example"]


def test_downloaded_copy_needs_no_speed_test(monkeypatch, tmp_path):
    monkeypatch.setattr(lfs_module, "_probe_speed", lambda url: pytest.fail("tested"))
    monkeypatch.setattr(
        lfs_module, "is_url_in_cache", lambda url, pkgname="": "zenodo" in url
    )
    lfs = _copies_storage(tmp_path, "nadc")
    assert _hosts(lfs, "a.grd") == ["zenodo.org", "nadc.china-vo.org", "old.example"]


def test_different_files_are_not_reordered(monkeypatch, tmp_path):
    monkeypatch.setattr(lfs_module, "_probe_speed", lambda url: pytest.fail("tested"))
    pointers = {
        "a.grd": ["https://first.example/a", {"url": "https://zenodo.org/a", "md5": "x"}],
        "b.grd": [
            {"url": "https://first.example/b", "md5": "x"},
            {"url": "https://zenodo.org/b", "md5": "y"},
        ],
    }
    lfs = LargeFileStorage([], pointers, str(tmp_path / "cache"), "zenodo")
    for key in pointers:
        assert _hosts(lfs, key) == ["first.example", "zenodo.org"]


def test_preferred_mirror_is_read_from_the_configuration(tmp_path):
    config = {
        "data.file_server": "https://sme.astro.uu.se/atmos",
        "data.nlte_grids": str(tmp_path / "cache"),
        "data.pointers.nlte_grids": "datafiles_nlte.json",
    }
    assert lfs_module.setup_nlte(config).preferred_mirror == ""
    config["data.preferred_mirror"] = "nadc"
    assert lfs_module.setup_nlte(config).preferred_mirror == "nadc"


def test_packaged_nlte_list_offers_compact_copies_first(tmp_path):
    lfs = LargeFileStorage([], "datafiles_nlte.json", str(tmp_path / "cache"))
    elements = "H Li C N O Na Mg Al Si S K Ca Ti Mn Fe Cu Ba".split()
    for element in elements:
        first, second = lfs.get_targets(f"nlte_{element}_pysme.grd")[:2]
        assert "zenodo.org/api/records/24801209/" in second.url
        assert "_compact.grd" in second.url
        assert "nadc.china-vo.org" in first.url
        assert (first.md5, first.size) == (second.md5, second.size)


# The speed test


class _SlowResponse:
    """A server that delivers one chunk per second, as seen by the fake clock"""

    status_code = 206
    headers = {}

    def __init__(self, clock, chunk_sizes):
        self.clock, self.chunk_sizes = clock, chunk_sizes

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def iter_content(self, chunk_size):
        self.chunk_sizes.append(chunk_size)
        while True:
            self.clock[0] += 1.0
            yield b"x" * chunk_size


def test_speed_test_reads_small_chunks(monkeypatch):
    clock, chunk_sizes = [100.0], []
    monkeypatch.setattr(lfs_module.time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(
        lfs_module.requests, "get", lambda url, **kw: _SlowResponse(clock, chunk_sizes)
    )

    speed = REAL_PROBE("https://example.org/file")

    assert chunk_sizes == [8 * 1024]
    assert speed > 0


def test_speed_test_gives_up_at_the_time_limit_when_nothing_arrives(monkeypatch):
    import threading
    import time

    release = threading.Event()

    class Stuck:
        status_code = 206
        headers = {}

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def iter_content(self, chunk_size):
            release.wait(10)  # the first chunk does not come
            yield b""

    monkeypatch.setattr(lfs_module, "_PROBE_SECONDS", 0.3)
    monkeypatch.setattr(lfs_module.requests, "get", lambda url, **kw: Stuck())

    start = time.monotonic()
    speed = REAL_PROBE("https://example.org/file")
    release.set()

    assert time.monotonic() - start < 1.5
    assert speed == 0.0


@pytest.mark.parametrize(
    "content_type, scored",
    [
        ("text/html; charset=utf-8", False),
        ("TEXT/HTML", False),
        ("application/octet-stream", True),
        ("application/gzip", True),
        (None, True),  # no header: not taken for a web page
    ],
)
def test_speed_test_gives_no_score_to_a_web_page(monkeypatch, content_type, scored):
    clock, chunk_sizes = [100.0], []

    class Response(_SlowResponse):
        status_code = 200
        headers = {} if content_type is None else {"Content-Type": content_type}

    monkeypatch.setattr(lfs_module.time, "monotonic", lambda: clock[0])
    monkeypatch.setattr(
        lfs_module.requests, "get", lambda url, **kw: Response(clock, chunk_sizes)
    )

    speed = REAL_PROBE("https://example.org/file")

    assert (speed > 0) == scored


def test_no_speed_test_without_network_access(monkeypatch, tmp_path):
    from astropy.utils.data import conf

    probed = []
    monkeypatch.setattr(lfs_module, "_probe_speed", lambda url: probed.append(url) or 1.0)
    monkeypatch.setattr(conf, "allow_internet", False)
    lfs = _copies_storage(tmp_path)

    assert _hosts(lfs, "a.grd") == ["nadc.china-vo.org", "zenodo.org", "old.example"]
    assert probed == []


def test_a_malformed_address_does_not_stop_the_other_copies(monkeypatch, tmp_path):
    good = tmp_path / "good.grd"
    good.write_bytes(b"grid")
    good_md5 = hashlib.md5(good.read_bytes()).hexdigest()
    tried = []

    def fake_download_file(url, cache=True, pkgname=""):
        tried.append(url)
        if "[" in url:
            raise ValueError("Invalid IPv6 URL")
        return str(good)

    monkeypatch.setattr(lfs_module, "download_file", fake_download_file)
    pointers = {
        "foo.grd": [
            {"url": "https://[broken.example/foo.grd", "md5": good_md5},
            {"url": "https://zenodo.org/foo.grd", "md5": good_md5},
        ]
    }
    lfs = LargeFileStorage([], pointers, str(tmp_path / "cache"))

    assert lfs.get("foo.grd") == str(good)
    assert tried == ["https://[broken.example/foo.grd", "https://zenodo.org/foo.grd"]
