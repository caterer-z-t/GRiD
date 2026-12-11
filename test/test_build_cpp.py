"""Tests for the on-demand C++ helper build (grid.utils.build_cpp)."""

import gzip
import shutil
import stat

import pytest

from grid.utils import build_cpp

needs_cxx = pytest.mark.skipif(
    build_cpp._find_compiler() is None, reason="no C++ compiler available"
)


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    monkeypatch.setenv("GRID_BIN_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(build_cpp, "_CACHE", {})


def _only_cache(monkeypatch, tmp_path):
    """Make the 'next to sources' location a temp dir while keeping sources readable."""
    d = tmp_path / "src"
    d.mkdir()
    for f in build_cpp.SRC_DIR.glob("*.cpp"):
        shutil.copy(f, d / f.name)
    shutil.copy(build_cpp.HEADER, d / "gzstream.h")
    monkeypatch.setattr(build_cpp, "SRC_DIR", d)
    return d


@needs_cxx
def test_builds_when_missing(tmp_path, monkeypatch):
    d = _only_cache(monkeypatch, tmp_path)
    exe = build_cpp.ensure_executable("find_neighbors")
    assert exe is not None and exe.exists()
    assert exe.parent == d


@needs_cxx
def test_rebuilds_unrunnable_binary(tmp_path, monkeypatch):
    """A binary that can't execute (e.g. built on another cluster) is replaced."""
    d = _only_cache(monkeypatch, tmp_path)
    bad = d / "normalize_mosdepth"
    bad.write_bytes(b"\x7fELF-not-a-real-binary")
    bad.chmod(bad.stat().st_mode | stat.S_IXUSR)
    exe = build_cpp.ensure_executable("normalize_mosdepth")
    assert exe is not None and build_cpp._runs(exe)


def test_no_compiler_returns_none(tmp_path, monkeypatch):
    _only_cache(monkeypatch, tmp_path)
    monkeypatch.setattr(build_cpp, "_find_compiler", lambda: None)
    assert build_cpp.ensure_executable("find_neighbors") is None


@needs_cxx
def test_gz_roundtrip_through_tools(tmp_path, monkeypatch):
    """normalize_mosdepth reads .gz and plain inputs and writes valid .gz output."""
    _only_cache(monkeypatch, tmp_path)
    exe = build_cpp.ensure_executable("normalize_mosdepth")
    import subprocess

    n, r = 6, 40
    with gzip.open(tmp_path / "bins.gz", "wt") as f:
        for i in range(n):
            f.write(f"S{i}\t" + "\t".join(str(4000 + 10 * ((i * j) % 7)) for j in range(r)) + "\n")
    with gzip.open(tmp_path / "ex.bed.gz", "wt") as f:
        for j in range(r):
            f.write(f"chr{1 + j % 22}\t{j * 1000}\t{j * 1000 + 1000}\t40.0\n")
    (tmp_path / "mask.bed").write_text("chr1\t0\t1000\tv\t1000\n")  # plain, not gzipped
    out = tmp_path / "out.txt.gz"
    res = subprocess.run(
        [
            str(exe),
            str(tmp_path / "bins.gz"),
            str(tmp_path / "mask.bed"),
            str(tmp_path / "ex.bed.gz"),
            str(n),
            str(out),
            "20",
            "100",
        ],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    lines = gzip.open(out, "rt").read().splitlines()
    assert len(lines) == 2 + n


def test_loader_failure_exit_1_is_not_runnable(tmp_path):
    """A binary that dies in the dynamic loader (exit 1, e.g. GLIBCXX not found) must be
    rejected -- exit status 1 is also what the real tools return for 'no arguments'."""
    fake = tmp_path / "fake"
    fake.write_text(
        "#!/bin/sh\necho \"fake: /lib64/libstdc++.so.6: version `GLIBCXX_3.4.32' "
        'not found" >&2\nexit 1\n'
    )
    fake.chmod(0o755)
    assert build_cpp._runs(fake) is False


def test_usage_message_is_runnable(tmp_path):
    ok = tmp_path / "ok"
    ok.write_text("#!/bin/sh\necho 'Usage: ok <args>' >&2\nexit 1\n")
    ok.chmod(0o755)
    assert build_cpp._runs(ok) is True
