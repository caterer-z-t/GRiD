"""
Locate (and, if needed, build) GRiD's C++ helper executables.

The helpers (``normalize_mosdepth`` and ``find_neighbors``) depend only on a C++14
compiler and zlib. Prebuilt binaries are *not* shipped because a binary built on one
cluster routinely fails on another (different glibc / missing shared libraries).
Instead, the first time a helper is needed it is compiled for the current machine.

Resolution order for ``ensure_executable(name)``:
  1. ``$GRID_<NAME>_BIN`` (explicit override, e.g. GRID_FIND_NEIGHBORS_BIN)
  2. a working binary next to the sources in ``grid/utils/``
  3. a working binary in the user cache (``$GRID_BIN_DIR`` or ``~/.cache/grid/bin``)
  4. build from source (``$CXX``, ``g++``, ``c++`` or ``clang++``) into the first
     writable of ``grid/utils/`` / the cache dir.
"""

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from .utils import log

SRC_DIR = Path(__file__).parent
HEADER = SRC_DIR / "gzstream.h"
_CACHE = {}
# text each helper prints when run with no arguments (proves it actually started)
_USAGE_MARKERS = ("Usage:", "arguments required")


def _cache_dir() -> Path:
    return Path(os.environ.get("GRID_BIN_DIR", Path.home() / ".cache" / "grid" / "bin"))


def _runs(exe: Path) -> bool:
    """True if the binary can be executed (loader finds its libraries, right arch)."""
    if not exe.is_file():
        return False
    if not os.access(exe, os.X_OK):
        try:
            exe.chmod(exe.stat().st_mode | 0o111)
        except OSError:
            return False
    try:
        # Both helpers print a usage message and exit 1 when run without arguments.
        r = subprocess.run([str(exe)], capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return False
    # A dynamic-loader failure (e.g. "GLIBCXX_3.4.32 not found") also exits with status 1,
    # so the exit code alone is not enough: require the tool's own usage message.
    out = (r.stdout or "") + (r.stderr or "")
    return r.returncode == 1 and any(m in out for m in _USAGE_MARKERS)


def _find_compiler():
    for cand in (os.environ.get("CXX"), "g++", "c++", "clang++"):
        if cand:
            exe = shutil.which(cand.split()[0])
            if exe:
                return [exe] + cand.split()[1:]
    return None


def _compile(name: str, out: Path, console=None) -> bool:
    src = SRC_DIR / f"{name}.cpp"
    if not src.exists():
        log(console, f"C++ source not found: {src}", style="danger")
        return False
    cxx = _find_compiler()
    if cxx is None:
        log(
            console,
            f"No C++ compiler found to build {name}. Install one (conda: `conda install "
            "cxx-compiler zlib`; on a cluster try `module load gcc`) or set $CXX.",
            style="danger",
        )
        return False

    out.parent.mkdir(parents=True, exist_ok=True)
    # build to a temp file then rename, so concurrent jobs never see a partial binary
    fd, tmp = tempfile.mkstemp(prefix=f".{name}.", dir=out.parent)
    os.close(fd)
    base = cxx + ["-O3", "-std=c++14", f"-I{SRC_DIR}", str(src), "-o", tmp]
    # Prefer linking libstdc++/libgcc statically: the binary then runs even when the job's
    # environment has an older system libstdc++ than the compiler used to build it
    # (the classic "GLIBCXX_3.4.xx not found" failure on clusters). Fall back if unsupported.
    attempts = [
        base + ["-static-libstdc++", "-static-libgcc", "-lz"],
        base + ["-lz"],
    ]
    r = None
    try:
        for cmd in attempts:
            log(console, f"Building {name} for this machine: {' '.join(cmd)}", style="info")
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode == 0:
                break
        if r is None or r.returncode != 0:
            log(
                console,
                f"Compiling {name} failed (exit {r.returncode}). Is zlib's development "
                f"package installed (zlib.h, -lz)?\n{r.stderr}",
                style="danger",
            )
            return False
        os.chmod(tmp, 0o755)
        os.replace(tmp, out)
        return True
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def ensure_executable(name: str, console=None):
    """Return the path to a working ``name`` executable, building it if necessary.

    Returns ``None`` (after logging why) if no usable executable could be obtained.
    """
    if name in _CACHE:
        return _CACHE[name]

    override = os.environ.get(f"GRID_{name.upper()}_BIN")
    if override:
        p = Path(override)
        if _runs(p):
            _CACHE[name] = p
            return p
        log(console, f"${f'GRID_{name.upper()}_BIN'}={override} is not runnable.", style="danger")
        return None

    candidates = [SRC_DIR / name, _cache_dir() / name]
    for c in candidates:
        if _runs(c):
            _CACHE[name] = c
            return c
        if c.exists():
            log(
                console,
                f"Existing {c} cannot run on this machine (wrong architecture or missing "
                "shared libraries); rebuilding from source.",
                style="warning",
            )

    for target in candidates:
        if _compile(name, target, console) and _runs(target):
            _CACHE[name] = target
            return target
    return None
