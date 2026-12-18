"""Reproducible verification suite for the certified s = 1 Thomson upper bounds.

Checks the coordinate comparisons and numerical diagnostics in Tables I and II:
  1. Exact SHA-256 checksum match against certificates/verified_certificates.json
  2. Outward-rounded dyadic integer-interval energy [E_lo, E_hi] directly on ASCII bytes
  3. FP64 pairwise tangent gradient max_i ||g_i^tan||_inf < 1e-10
     and unit-sphere norm max_i | ||x_i|| - 1 | < 1e-15
  4. Delaunay / convex-hull topological defect census (Euler check n5 - n7 = 12)
  5. 30-edge Eisenstein parent-net decode (H, W) verifying
     exact face closure (Eq. 2), distortion identity (Eqs. 3-4), and W > 0
  6. Disjoint interval inequality E_CCD^lo > E_new^hi against the archived
     Dec 12, 2026 Cambridge Cluster Database bounds (and optionally against
     local or freshly downloaded CCD coordinate files via --ccd-dir / --fetch-ccd).

Usage:
  python src/verify.py
  python src/verify.py --n 538 2500 9912
  python src/verify.py --ccd-dir /path/to/ccd_coords
  python src/verify.py --pure-python --n 538
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
import urllib.request
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from pathlib import Path

import numpy as np

from interval_bounds import angular_check, dyadic_check
from parent_net import decode_parent_net, defect_anatomy

ROOT = Path(__file__).resolve().parent.parent
COORDS_DIR = ROOT / "coords"
CERT_PATH = ROOT / "certificates" / "verified_certificates.json"
CCD_BASE_URL = "https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/site/s_1/dat"


def directed(value: Decimal, rounding: str, places: int = 6) -> str:
    with localcontext() as ctx:
        ctx.prec = max(128, len(value.as_tuple().digits) + places)
        return format(value.quantize(Decimal(1).scaleb(-places), rounding=rounding), "f")


def lower_gain(reference: dict, upper: Decimal) -> Decimal:
    lower = Decimal(reference["lo"])
    with localcontext() as ctx:
        ctx.prec = 160
        ctx.rounding = ROUND_FLOOR
        gain = lower - upper
    if not gain.is_finite() or gain <= 0:
        raise ValueError(f"Nonpositive comparison: {lower} - {upper}")
    return gain


def checked_interval(data: bytes, n: int, check, expected: dict | None = None) -> dict:
    if expected is not None and hashlib.sha256(data).hexdigest() != expected["sha256"]:
        raise ValueError(f"SHA-256 mismatch at N={n}")
    result = check(data)
    if result["N"] != n or Decimal(result["lo"]) > Decimal(result["hi"]):
        raise ValueError(f"Invalid interval or point count at N={n}")
    if expected is not None and (Decimal(result["lo"]) > Decimal(expected["hi"])
                                 or Decimal(result["hi"]) < Decimal(expected["lo"])):
        raise ValueError(f"Recomputed interval conflicts with archive at N={n}")
    return result


def fp64_energy_and_grad(x: np.ndarray) -> tuple[float, float, float, float]:
    """Blocked FP64 energy and projected tangent gradient diagnostics."""
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    max_r_err = float(np.max(np.abs(norms - 1.0)))
    u = x / norms
    n = len(u)
    g = np.zeros_like(u)
    energy = 0.0
    width = 256
    for i in range(0, n, width):
        end = min(n, i + width)
        b = u[i:end]
        diff = b[:, None, :] - u[None, :, :]
        r2 = np.sum(diff * diff, axis=2)
        idx = np.arange(end - i)
        r2[idx, i + idx] = np.inf
        inv_r = 1.0 / np.sqrt(r2)
        energy += 0.5 * float(np.sum(inv_r))
        inv_r3 = inv_r * inv_r * inv_r
        dot_db = np.sum(diff * b[:, None, :], axis=2)
        diff_tan = diff - dot_db[:, :, None] * b[:, None, :]
        g[i:end] = -np.sum(diff_tan * inv_r3[:, :, None], axis=1)
    g_tan = g - u * np.sum(g * u, axis=1, keepdims=True)
    max_g_inf = float(np.max(np.abs(g_tan)))
    max_g_l2 = float(np.max(np.linalg.norm(g_tan, axis=1)))
    return energy, max_g_inf, max_g_l2, max_r_err


def load_ccd_bytes(n: int, ccd_dir: Path | None, fetch_ccd: bool) -> bytes | None:
    if ccd_dir is not None:
        for name in (f"points_{n}_1.dat", f"ccd_sphere_{n}.dat", f"{n}.dat", f"thomson_{n}.dat", f"N{n}.dat"):
            p = ccd_dir / name
            if p.exists():
                return p.read_bytes()
        if not fetch_ccd:
            raise FileNotFoundError(f"No CCD file for N={n} in {ccd_dir}")
    if fetch_ccd:
        with urllib.request.urlopen(f"{CCD_BASE_URL}/points_{n}_1.dat", timeout=30) as resp:
            return resp.read()
    return None


def main() -> None:
    if not __debug__:
        raise RuntimeError("Verification requires Python assertions. Disable -O and PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description="Verify certified s = 1 Thomson configurations.")
    parser.add_argument("--n", type=int, nargs="+", help="Optional subset of particle counts N to verify.")
    parser.add_argument("--ccd-dir", type=Path, default=None, help="Optional directory containing Dec 12 CCD .dat files.")
    parser.add_argument("--fetch-ccd", action="store_true", help="Fetch live CCD files for direct pairwise interval comparison.")
    parser.add_argument("--pure-python", action="store_true", help="Use pure-Python exact integer bounds (slow for large N).")
    parser.add_argument("--check-matches", action="store_true", help="Also recompute the four ten-decimal matches with integer angular arithmetic (slow).")
    args = parser.parse_args()

    cert_data = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    records = cert_data["records"]
    if args.n:
        wanted = set(args.n)
        records = [r for r in records if r["n"] in wanted]
        missing = wanted - {r["n"] for r in records}
        if missing:
            parser.error(f"Missing sizes: {sorted(missing)}")

    t0 = time.perf_counter()
    check = angular_check if args.pure_python else dyadic_check
    print(f"{'N':>5s} | {'Bucket':>6s} | {'E_new <=':>17s} | {'Gain >=':>12s} | {'max |g|':>9s} | {'(H, W)':>11s} | {'Defects':>8s} | Status")
    print("-" * 96)

    for rec in records:
        n = int(rec["n"])
        coord_path = COORDS_DIR / f"thomson_s1_N{n}.dat"
        assert coord_path.exists(), f"Missing coordinate file: {coord_path}"
        raw = coord_path.read_bytes()

        interval = checked_interval(raw, n, check, rec["ours"]["interval"])
        our_hi = Decimal(interval["hi"])
        archived = rec.get("ref_untouched_download", rec["ref"])["interval"]
        gain_lb = lower_gain(archived, our_hi)
        details = []
        if n == 3552:
            details.append("archived unpolished gain >= " + directed(gain_lb, ROUND_FLOOR))
            polished = (ROOT / "references" / "ccd_3552_polished.dat").read_bytes()
            baseline = checked_interval(polished, n, check, rec["ref_polished"])
            gain_lb = lower_gain(baseline, our_hi)
            details.append("table uses polished CCD reference")

        # External files supply an additional comparison, never a silent change
        # of the archived comparator or of the polished 3552 table row.
        ccd_raw = load_ccd_bytes(n, args.ccd_dir, args.fetch_ccd)
        if ccd_raw is not None:
            external = checked_interval(ccd_raw, n, check)
            extra = lower_gain(external, our_hi)
            details.append("external CCD gain >= " + directed(extra, ROUND_FLOOR)
                           + "  SHA-256 " + external["sha256"])

        hp = rec["ours"].get("high_precision_interval")
        if hp and (args.check_matches or args.pure_python):
            precise = checked_interval(raw, n, angular_check, hp) if not args.pure_python else interval
            if precise["sha256"] != hp["sha256"]:
                raise ValueError(f"High-precision digest mismatch at N={n}")
            target = hp["published_issue54_upper"]
            if directed(Decimal(precise["hi"]), ROUND_CEILING, 10) != target:
                raise ValueError(f"Published endpoint mismatch at N={n}")
            details.append("published ten-decimal upper endpoint " + target)

        # FP64 numerical diagnostics are separate from the interval proof.
        pts = np.loadtxt(coord_path)[:, :3]
        assert pts.shape == (n, 3)
        _, max_g, _, max_r_err = fp64_energy_and_grad(pts)
        assert max_r_err < 1e-15, f"Unit-sphere norm error too large at N={n}: {max_r_err:.3e}"
        assert max_g < 1e-10, f"Tangent gradient exceeds 1e-10 at N={n}: {max_g:.3e}"

        # 4. Delaunay topology (n5 - n7 = 12) and 30-edge parent-net decode (W > 0)
        topo = defect_anatomy(pts)
        net = decode_parent_net(pts)
        assert net["W"] > 0, f"Expected W > 0 at N={n}, got W={net['W']}"
        assert (net["H"], net["W"]) == (rec["ours"]["net"]["H"], rec["ours"]["net"]["W"])
        assert (topo["n5"], topo["n7"]) == (rec["ours"]["topology"]["n5"], rec["ours"]["topology"]["n7"])

        bucket = "NEW" if rec["bucket"] == "new_bound" else "REPRO"
        hw = f"({net['H']},{net['W']})"
        defects = f"{topo['n5']}/{topo['n7']}"
        upper = directed(our_hi, ROUND_CEILING)
        lower = directed(gain_lb, ROUND_FLOOR)
        print(f"{n:5d} | {bucket:>6s} | {upper:>17s} | {lower:>12s} | {max_g:9.2e} | {hw:>11s} | {defects:>8s} | PASS")
        for detail in details:
            print(f"      {detail}")

    dt = time.perf_counter() - t0
    print(f"\nVerified {len(records)}/{len(records)} configurations in {dt:.2f}s (all intervals disjoint, max |g| < 1e-10, all W > 0).")


if __name__ == "__main__":
    main()
