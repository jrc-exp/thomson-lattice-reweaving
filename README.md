# Discrete Lattice Re-Weaving and Harmonic Defect Surgery for Large Spherical Crystals

Certified coordinates, independent verification code, and manuscript source for:

> **Discrete Lattice Re-Weaving and Harmonic Defect Surgery for Large Spherical Crystals: Application to the Thomson Problem ($s = 1$)**  
> Joseph Ryan Crawford (December 2026) — [**Read the manuscript PDF**](paper/manuscript.pdf)

This repository provides explicit unit-sphere coordinate files and solver-independent verification scripts reproducing all numerical upper bounds, tangent-gradient tolerances, topological defect censuses, and decoded 30-edge Eisenstein parent lattices $(H, W)$ reported in the manuscript. All reported energies are strictly certified numerical upper bounds; global optimality remains open.

---

## Certified Results Summary

All 16 configurations satisfy $\max_i |\|x_i\| - 1| < 10^{-15}$, cancellation-free tangent gradient $\max_i \|g_i^{\mathrm{tan}}\|_\infty < 10^{-10}$, Euler defect balance $n_5 - n_7 = 12$, nonzero parent-lattice distortion strain $W > 0$, and disjoint outward-rounded dyadic integer intervals $\Delta E_{\mathrm{cert}} = E_{\mathrm{CCD}}^{\mathrm{lo}} - E_{\mathrm{new}}^{\mathrm{hi}} > 0$ against the December 12, 2026 Cambridge Cluster Database (CCD) $s = 1$ table.

### Table I — Twelve Newly Certified Upper Bounds vs. Dec 12, 2026 CCD

| $N$ | $E_{\mathrm{CCD}}$ (Dec 12) | $E_{\mathrm{new}}$ (ours) | $\Delta E_{\mathrm{cert}}$ | $\max \|g^{\mathrm{tan}}\|_\infty$ | Parent $(H, W)$ | $n_5/n_7$ (Ref $\to$ Ours) | Coordinate file |
|---:|---:|---:|---:|---:|:---:|:---:|:---|
| 538ᵃ | 137830.136089 | 137830.131952 | 0.004137 | $4.1\times 10^{-13}$ | $(550, 94)$ | $24/12 \to 24/12$ | [`thomson_s1_N538.dat`](coords/thomson_s1_N538.dat) |
| 2192ᵃ | 2345720.977168 | 2345720.958176 | 0.018992 | $2.6\times 10^{-12}$ | $(2272, 12)$ | $48/36 \to 48/36$ | [`thomson_s1_N2192.dat`](coords/thomson_s1_N2192.dat) |
| 2500 | 3055923.032280 | 3055923.019264 | 0.013016 | $5.4\times 10^{-12}$ | $(2597, 29)$ | $57/45 \to 54/42$ | [`thomson_s1_N2500.dat`](coords/thomson_s1_N2500.dat) |
| 2502ᵇ | 3060842.156292 | 3060842.073781 | 0.082511 | $9.7\times 10^{-12}$ | $(2610, 15)$ | $54/42 \to 84/72$ | [`thomson_s1_N2502.dat`](coords/thomson_s1_N2502.dat) |
| 3182 | 4963364.317395 | 4963364.249462 | 0.067933 | $3.6\times 10^{-12}$ | $(3322, 48)$ | $60/48 \to 60/48$ | [`thomson_s1_N3182.dat`](coords/thomson_s1_N3182.dat) |
| 3552 | 6191355.686659 | 6191355.677905 | 0.008753 | $5.4\times 10^{-12}$ | $(3712, 228)$ | $63/51 \to 63/51$ | [`thomson_s1_N3552.dat`](coords/thomson_s1_N3552.dat) |
| 3942 | 7632893.156491 | 7632892.990076 | 0.166415 | $6.0\times 10^{-11}$ | $(4134, 44)$ | $72/60 \to 72/60$ | [`thomson_s1_N3942.dat`](coords/thomson_s1_N3942.dat) |
| 5792 | 16529987.436829 | 16529987.163946 | 0.272883 | $9.7\times 10^{-11}$ | $(6116, 324)$ | $84/72 \to 84/72$ | [`thomson_s1_N5792.dat`](coords/thomson_s1_N5792.dat) |
| 5872 | 16991482.463974 | 16991482.431594 | 0.032380 | $5.9\times 10^{-11}$ | $(6210, 174)$ | $90/78 \to 90/78$ | [`thomson_s1_N5872.dat`](coords/thomson_s1_N5872.dat) |
| 9911 | 48568535.837952 | 48568535.674387 | 0.163564 | $4.9\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | [`thomson_s1_N9911.dat`](coords/thomson_s1_N9911.dat) |
| 9912 | 48578364.765676 | 48578364.628343 | 0.137333 | $4.4\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | [`thomson_s1_N9912.dat`](coords/thomson_s1_N9912.dat) |
| 9913 | 48588194.880676 | 48588194.712147 | 0.168529 | $5.3\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | [`thomson_s1_N9913.dat`](coords/thomson_s1_N9913.dat) |

<sup>ᵃ Also strictly below Deeter's compilation (by 0.004137 at 538 and 0.492331 at 2192).</sup>  
<sup>ᵇ Also strictly below the November 2026 certified bound of Shao *et al.* (3060842.178977, gain $\approx 0.10520$).</sup>

### Table II — Independent Reproductions of Four Contemporary Large-$N$ Public Bounds

Listed separately to credit prior discovery (OpenRSI Physics Commons public benchmark compilation, including Astra issue #54 and B. Chen issue #1040) while documenting their decoded strained $(H, W)$ parent nets:

| $N$ | $E_{\mathrm{CCD}}$ (Dec 12) | $E_{\mathrm{repro}}$ | $\Delta E_{\mathrm{cert}}$ vs CCD | $\max \|g^{\mathrm{tan}}\|_\infty$ | Parent $(H, W)$ | $n_5/n_7$ | Coordinate file |
|---:|---:|---:|---:|---:|:---:|:---:|:---|
| 1382 | 926576.090847 | 926576.064047 | 0.026800 | $2.1\times 10^{-12}$ | $(1418, 60)$ | $36/24$ | [`thomson_s1_N1382.dat`](coords/thomson_s1_N1382.dat) |
| 2000 | 1950575.581371 | 1950575.318910 | 0.262462 | $3.5\times 10^{-12}$ | $(2066, 36)$ | $62/50$ | [`thomson_s1_N2000.dat`](coords/thomson_s1_N2000.dat) |
| 2832 | 3926824.750068 | 3926824.424748 | 0.325320 | $7.0\times 10^{-12}$ | $(2940, 30)$ | $84/72$ | [`thomson_s1_N2832.dat`](coords/thomson_s1_N2832.dat) |
| 4352 | 9311272.973804 | 9311272.329106 | 0.644698 | $2.0\times 10^{-11}$ | $(4544, 20)$ | $72/60$ | [`thomson_s1_N4352.dat`](coords/thomson_s1_N4352.dat) |

---

## Quick Verification

Requires Python 3.10+, `numpy`, `scipy`, and a C++17 compiler (`g++` or `clang++`) for fast 128-bit outward-rounded interval accumulation (a zero-compiler `--pure-python` integer mode is also included):

```bash
pip install -r requirements.txt
python src/verify.py
```

`src/verify.py` auto-compiles `src/dyadic_bounds.cpp` on first run and independently checks all 16 coordinate files in `coords/` (~10–20 s on a desktop CPU):

- SHA-256 digest verification against `certificates/verified_certificates.json`
- Outward-rounded dyadic integer interval $[E_{\mathrm{lo}}, E_{\mathrm{hi}}]$ directly from ASCII bytes
- Exact cancellation-free tangent gradient ($\max_i \|g_i^{\mathrm{tan}}\|_\infty < 10^{-10}$) and unit-sphere norm ($\max_i |\|x_i\| - 1| < 10^{-15}$)
- Delaunay defect census ($n_5 - n_7 = 12$) and 30-edge parent-net decoding confirming exact face closure and $W > 0$

Optional flags:

```bash
# Verify a subset of sizes
python src/verify.py --n 538 2500 2502 9912

# Compare directly against local Cambridge Cluster Database coordinate files
python src/verify.py --ccd-dir /path/to/ccd_dec12_coords

# Zero-compiler exact integer verification (pure Python stdlib, best for small N)
python src/verify.py --pure-python --n 538
```

---

## Repository Layout

- `paper/` — Compiled manuscript ([`manuscript.pdf`](paper/manuscript.pdf)), RevTeX source ([`manuscript.tex`](paper/manuscript.tex)), 25-entry bibliography ([`references.bib`](paper/references.bib)), vector figures (`figures/`), and figure generator (`make_figures.py`).
- `coords/` — All 16 certified unit-sphere coordinate files (`thomson_s1_N{N}.dat`, whitespace-separated `x y z` triples).
- `certificates/verified_certificates.json` — Complete machine-readable audit record (exact dyadic lower/upper bounds, SHA-256 hashes, gradients, topologies, and decoded $(H, W)$ parent nets).
- `src/` — Minimal self-contained verification code (`verify.py`, `dyadic_bounds.cpp`, `interval_bounds.py`, `parent_net.py`).

---

## References & Attribution

- P. Amore and D. J. Wales, *Efficient searches for low-energy structures in clusters with thousands of particles: Application to the Thomson problem*, J. Chem. Phys. **165**, 164104 (2026), [arXiv:2610.08122](https://arxiv.org/abs/2610.08122).
- D. J. Wales and P. Amore, *The Cambridge Cluster Database: Thomson problem ($s = 1$)*, https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/site/s_1/index.html (snapshot retrieved December 12, 2026).
- D. S. Roshal, A. E. Myasnikova, and S. B. Rochal, *Slightly broken icosahedral symmetry advances Thomson problem*, Phys. Lett. A **379**, 372 (2015).
- W. Deeter, *Optimal Point Packing Problem (Thomson table)*, https://deetour.net/oppp/thomson/ (updated December 6, 2026).
- H. Shao, T. Wang, X. Liu, and Y. Peng, *Certified improvements to best-known Thomson-problem configurations with a search pipeline built with large language model agents* (2026), [arXiv:2611.17776](https://arxiv.org/abs/2611.17776).
- H. Wang, *New putative global minima for the Thomson problem ($s = 1$) at $N = 722, 743, 745,$ and $777$ with certified energy bounds via GPU Riemannian optimization and LLM-assisted physical operators* (2026), [arXiv:2612.09066](https://arxiv.org/abs/2612.09066).
- OpenRSI Physics Commons Contributors, *Large-$N$ Thomson problem public benchmark compilation* (2026), https://openrsi.foundation/openrsi-physics/ (including Astra, [issue #54](https://github.com/OpenRSI-Foundation/physics-commons/issues/54), and B. Chen, [issue #1040](https://github.com/OpenRSI-Foundation/physics-commons/issues/1040)).
- J. H. Conway and N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed. (Springer, New York, 1999).
