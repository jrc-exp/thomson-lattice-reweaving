"""Reproducible verification suite for the certified s = 1 Thomson upper bounds.

Independently checks every coordinate file in coords/ against all claims in the
manuscript:
  1. Exact SHA-256 checksum match against certificates/verified_certificates.json
  2. Outward-rounded dyadic integer-interval energy [E_lo, E_hi] directly on ASCII bytes
  3. Cancellation-free pairwise tangent gradient max_i ||g_i^tan||_inf < 1e-10
     and unit-sphere norm max_i | ||x_i|| - 1 | < 1e-15
  4. Delaunay / convex-hull topological defect census (Euler check n5 - n7 = 12)
  5. 30-edge Eisenstein parent-net decode (H, W, |Aut(u)|, deficits) verifying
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
from decimal import Decimal
from pathlib import Path

import numpy as np

from interval_bounds import angular_check, dyadic_check
from parent_net import decode_parent_net, defect_anatomy

ROOT = Path(__file__).resolve().parent.parent
COORDS_DIR = ROOT / "coords"
CERT_PATH = ROOT / "certificates" / "verified_certificates.json"
CCD_BASE_URL = "https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/site/s_1/data"


def fp64_energy_and_grad(x: np.ndarray) -> tuple[float, float, float, float]:
    """Exact blocked IEEE-754 FP64 energy and cancellation-free tangent gradient (Eq. 7)."""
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
        for name in (f"ccd_sphere_{n}.dat", f"{n}.dat", f"thomson_{n}.dat", f"N{n}.dat"):
            p = ccd_dir / name
            if p.exists():
                return p.read_bytes()
    if fetch_ccd:
        cache = ROOT / ".ccd_cache"
        cache.mkdir(exist_ok=True)
        dest = cache / f"ccd_sphere_{n}.dat"
        if not dest.exists():
            url = f"{CCD_BASE_URL}/{n}.xyz"
            with urllib.request.urlopen(url, timeout=30) as resp:
                dest.write_bytes(resp.read())
        return dest.read_bytes()
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify certified s = 1 Thomson configurations.")
    parser.add_argument("--n", type=int, nargs="*", help="Optional subset of particle counts N to verify.")
    parser.add_argument("--ccd-dir", type=Path, default=None, help="Optional directory containing Dec 12 CCD .dat files.")
    parser.add_argument("--fetch-ccd", action="store_true", help="Fetch live CCD files for direct pairwise interval comparison.")
    parser.add_argument("--pure-python", action="store_true", help="Use pure-Python exact integer bounds (slow for large N).")
    args = parser.parse_args()

    cert_data = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    records = cert_data["records"]
    if args.n:
        wanted = set(args.n)
        records = [r for r in records if r["n"] in wanted]
        if not records:
            raise SystemExit(f"No matching N in {sorted(wanted)}")

    t0 = time.perf_counter()
    print(f"{'N':>5s} | {'Bucket':>6s} | {'E_new (FP64)':>17s} | {'Cert Gain LB':>12s} | {'max |g|':>9s} | {'(H, W)':>11s} | {'Defects':>8s} | Status")
    print("-" * 96)

    for rec in records:
        n = int(rec["n"])
        coord_path = COORDS_DIR / f"thomson_s1_N{n}.dat"
        assert coord_path.exists(), f"Missing coordinate file: {coord_path}"
        raw = coord_path.read_bytes()

        # 1. Exact SHA-256 check against published certificate manifest
        sha = hashlib.sha256(raw).hexdigest()
        expected_sha = rec["ours"]["interval"]["sha256"]
        assert sha == expected_sha, f"SHA-256 mismatch at N={n}: {sha} != {expected_sha}"

        # 2. Outward-rounded interval check directly on ASCII bytes
        interval = angular_check(raw) if args.pure_python else dyadic_check(raw)
        assert interval["N"] == n
        our_lo, our_hi = Decimal(interval["lo"]), Decimal(interval["hi"])

        # Compare against archived Dec 12 CCD interval (or live/local CCD file if supplied)
        ccd_raw = load_ccd_bytes(n, args.ccd_dir, args.fetch_ccd)
        if ccd_raw is not None:
            ref_interval = angular_check(ccd_raw) if args.pure_python else dyadic_check(ccd_raw)
            ref_lo = Decimal(ref_interval["lo"])
        else:
            ref_lo = Decimal(rec["ref"]["interval"]["lo"])

        gain_lb = ref_lo - our_hi
        assert gain_lb > 0, f"Interval NOT disjoint at N={n}: ref_lo={ref_lo}, our_hi={our_hi}"

        # 3. Exact cancellation-free FP64 gradient & unit-sphere norm check
        pts = np.loadtxt(coord_path)[:, :3]
        assert pts.shape == (n, 3)
        e_fp64, max_g, _, max_r_err = fp64_energy_and_grad(pts)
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
        print(f"{n:5d} | {bucket:>6s} | {e_fp64:17.6f} | {float(gain_lb):+12.6f} | {max_g:9.2e} | {hw:>11s} | {defects:>8s} | PASS")

    dt = time.perf_counter() - t0
    print(f"\nVerified {len(records)}/{len(records)} configurations in {dt:.2f}s (all intervals disjoint, max |g| < 1e-10, all W > 0).")


if __name__ == "__main__":
    main()
