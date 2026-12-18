"""Outward-rounded dyadic integer-interval energy bounds on S^2.

Parses each ASCII decimal coordinate triple into an exact integer ratio,
encloses its unit-sphere projection inside a guaranteed binary64 box on the
2^-53 grid via exact integer square roots, and accumulates outward-rounded
128-bit reciprocal bounds over all N*(N-1)/2 pairs.

Provides:
  - dyadic_check(raw_bytes): fast C++17 kernel (auto-compiled on first use)
  - angular_check(raw_bytes, bits=96): pure-Python exact integer fallback
"""
from __future__ import annotations

import ctypes
import hashlib
import math
import platform
import shutil
import subprocess
from decimal import Decimal
from math import gcd, isqrt, lcm
from pathlib import Path

import numpy as np

SRC_DIR = Path(__file__).resolve().parent
_NATIVE = None


def parse_exact_direction(line: str) -> tuple[int, int, int, int]:
    """Convert an ASCII triple of decimal coordinates into an exact reduced integer direction."""
    values = [Decimal(tok).as_integer_ratio() for tok in line.split()[:3]]
    if len(values) != 3:
        raise ValueError(f"Expected 3 coordinates per line, got: {line!r}")
    scale = lcm(*(den for _, den in values))
    x, y, z = (num * (scale // den) for num, den in values)
    g = gcd(x, y, z)
    if g == 0:
        raise ValueError("Zero coordinate vector")
    x //= g
    y //= g
    z //= g
    return x, y, z, x * x + y * y + z * z


def _enclose_box(row: tuple[int, int, int, int]) -> tuple[int, int, int, int, int, int]:
    """Return integer endpoints on the 2^-53 grid guaranteed to contain (x, y, z) / sqrt(u)."""
    x, y, z, u = row

    def enclose(a: int) -> tuple[int, int]:
        t = (a * a) << 106
        lo = isqrt(t // u)
        hi = lo + int(lo * lo * u != t)
        assert 0 <= lo <= hi <= (1 << 53)
        return (lo, hi) if a >= 0 else (-hi, -lo)

    ax, ay, az = enclose(x), enclose(y), enclose(z)
    return ax[0], ay[0], az[0], ax[1], ay[1], az[1]


def _exact_decimal(value: int, bits: int = 52) -> str:
    s = str(value * (5 ** bits)).zfill(bits + 1)
    return f"{s[:-bits]}.{s[-bits:]}"


def _load_native():
    global _NATIVE
    if _NATIVE is not None:
        return _NATIVE

    ext = ".dll" if platform.system() == "Windows" else ".so"
    # Never load a cached library built before strict rounding was enabled.
    lib_path = SRC_DIR / f"dyadic_bounds_strict{ext}"
    cpp_path = SRC_DIR / "dyadic_bounds.cpp"

    if not lib_path.exists() or lib_path.stat().st_mtime < cpp_path.stat().st_mtime:
        compiler = shutil.which("g++") or shutil.which("clang++")
        if compiler is None:
            raise RuntimeError(
                "No C++ compiler (g++ or clang++) found to build src/dyadic_bounds.cpp; "
                "use --pure-python for compiler-free integer verification."
            )
        # The scalar path changes the rounding mode at runtime. Keep arithmetic
        # inside its rounding region and prohibit implicit multiply-add fusion.
        cmd = [compiler, "-O3", "-std=c++17", "-shared", "-fno-fast-math",
               "-frounding-math", "-ffp-contract=off"]
        if platform.system() != "Windows":
            cmd.append("-fPIC")
        # Enable AVX-512 when supported by the local CPU; falls back to portable fenv otherwise.
        machine = platform.machine().lower()
        if machine in ("x86_64", "amd64"):
            cmd.append("-march=native")
        cmd.extend([str(cpp_path), "-o", str(lib_path)])
        subprocess.run(cmd, check=True)

    lib = ctypes.CDLL(str(lib_path))
    lib.dyadic.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]
    lib.dyadic.restype = ctypes.c_int
    _NATIVE = lib
    return lib


def dyadic_check(data: bytes) -> dict:
    """Compute guaranteed outward-rounded energy bounds [lo, hi] directly from ASCII bytes."""
    rows = [
        _enclose_box(parse_exact_direction(line))
        for line in data.decode("ascii").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    x = np.ascontiguousarray(np.asarray(rows, dtype=np.float64).T) * (2.0 ** -53)
    n = len(rows)
    assert x.shape == (6, n) and np.all(x[:3] <= x[3:])
    out = np.zeros(4, dtype=np.uint64)
    rc = _load_native().dyadic(n, x.ctypes.data, out.ctypes.data)
    if rc != 0:
        raise ValueError(f"dyadic_bounds returned error code {rc}")
    lo = int(out[0]) + (int(out[1]) << 64)
    hi = int(out[2]) + (int(out[3]) << 64)
    return {
        "N": n,
        "pairs": n * (n - 1) // 2,
        "sha256": hashlib.sha256(data).hexdigest(),
        "lo": _exact_decimal(lo, 52),
        "hi": _exact_decimal(hi, 52),
    }


def angular_check(data: bytes, bits: int = 96) -> dict:
    """Pure-Python exact integer-arithmetic energy bounds (no floating point, no compiler)."""
    points = [
        parse_exact_direction(line)
        for line in data.decode("ascii").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    n = len(points)
    if n < 2:
        raise ValueError("Too few points")
    T = 1 << bits
    shift = 2 * bits
    numer = 1 << (3 * bits - 1)
    lower = 0
    upper = 0
    for i, (x, y, z, u) in enumerate(points):
        for a, b, c, v in points[:i]:
            h = x * a + y * b + z * c
            fl = isqrt(((h * h) << shift) // (u * v))
            t = (T - fl) if h >= 0 else (T + fl)
            if t <= 1:
                raise ValueError("Coincident or unresolved points")
            lower += isqrt(numer // (t + 1))
            upper += isqrt(numer // (t - 1)) + 1
    return {
        "N": n,
        "pairs": n * (n - 1) // 2,
        "sha256": hashlib.sha256(data).hexdigest(),
        "bits": bits,
        "lo": _exact_decimal(lower, bits),
        "hi": _exact_decimal(upper, bits),
    }
