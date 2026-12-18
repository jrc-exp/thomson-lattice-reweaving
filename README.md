# Certified Upper Bounds for Large Spherical Thomson Crystals ($s = 1$)

Certified unit-sphere coordinates, independent verification code, and manuscript source for:

> **Certified Upper Bounds for Large Spherical Thomson Crystals ($s = 1$) via Lattice Re-Weaving, Harmonic Defect Surgery, and Seeded Refinement**  
> Joseph Ryan Crawford (December 2026) — [**Read the manuscript PDF**](paper/manuscript.pdf)

This package contains sixteen configurations of charges on a unit sphere. Twelve improve on the December Cambridge table and four match previously reported energies at published precision. The interval comparisons establish energy inequalities. Gradients and structural assignments are numerical diagnostics. Global optimality remains open. Large language model research and coding agents (Gemini 4 Neon, Claude Fable 5.2, and ChatGPT Astra 6.3) helped design the search, run experiments, check results, and draft the manuscript (conducted independently of the archived OpenRSI Physics Commons Astra benchmark run credited in Table II / issue #54).

---

## Certified Results Summary

Every energy inequality is verified by a hybrid outward-rounded interval evaluator (exact integer-ratio / integer-square-root box enclosure on the $2^{-53}$ grid, IEEE-754 directed-rounding binary64 pair bounds, and 128-bit unsigned integer accumulation). Displayed upper bounds $E_{\mathrm{new}} \le$ are rounded **upward** and certified gains $\Delta E_{\mathrm{cert}} \ge$ are rounded **downward** to 6 decimal places from the full intervals in [`certificates/verified_certificates.json`](certificates/verified_certificates.json). All 16 files satisfy $\max_i |\|x_i\| - 1| < 10^{-15}$, cancellation-free tangent gradient $\max_i \|g_i^{\mathrm{tan}}\|_\infty < 10^{-10}$, and $n_5 - n_7 = 12$ as numerical diagnostics.

### Table I — Twelve Newly Certified Upper Bounds vs. Dec 12, 2026 CCD

| $N$ | $E_{\mathrm{CCD}}$ (Dec 12) | $E_{\mathrm{new}} \le$ | $\Delta E_{\mathrm{cert}} \ge$ | $\max \|g^{\mathrm{tan}}\|_\infty$ | Parent $(H, W)$ | $n_5/n_7$ (Ref $\to$ Ours) | Discovery method / seed | Coordinate file |
|---:|---:|---:|---:|---:|:---:|:---:|:---|:---|
| 538ᵃ | 137830.136089 | 137830.131953 | 0.004137 | $4.1\times 10^{-13}$ | $(550, 94)$ | $24/12 \to 24/12$ | GPU FIRE + crossover/OSHBH (CCD seed) | [`thomson_s1_N538.dat`](coords/thomson_s1_N538.dat) |
| 2192ᵇ | 2345720.977168 | 2345720.958176 | 0.018992 | $2.6\times 10^{-12}$ | $(2272, 12)$ | $48/36 \to 48/36$ | GPU FIRE + crossover/OSHBH (CCD seed) | [`thomson_s1_N2192.dat`](coords/thomson_s1_N2192.dat) |
| 2500 | 3055923.032280 | 3055923.019265 | 0.013016 | $5.4\times 10^{-12}$ | $(2597, 29)$ | $57/45 \to 54/42$ | 4-cap surgery (CCD net, $r=6$) | [`thomson_s1_N2500.dat`](coords/thomson_s1_N2500.dat) |
| 2502ᶜ | 3060842.156292 | 3060842.073782 | 0.082510 | $9.7\times 10^{-12}$ | $(2610, 15)$ | $54/42 \to 84/72$ | Golay + $12\times (r=7, d=9)$ | [`thomson_s1_N2502.dat`](coords/thomson_s1_N2502.dat) |
| 3182 | 4963364.317395 | 4963364.249462 | 0.067933 | $3.6\times 10^{-12}$ | $(3322, 48)$ | $60/48 \to 60/48$ | GPU FIRE + crossover/OSHBH (CCD seed) | [`thomson_s1_N3182.dat`](coords/thomson_s1_N3182.dat) |
| 3552ᵈ | 6191355.686644 | 6191355.677906 | 0.008738 | $5.4\times 10^{-12}$ | $(3712, 228)$ | $63/51 \to 63/51$ | GPU FIRE + crossover/OSHBH (CCD seed) | [`thomson_s1_N3552.dat`](coords/thomson_s1_N3552.dat) |
| 3942 | 7632893.156491 | 7632892.990077 | 0.166414 | $6.0\times 10^{-11}$ | $(4134, 44)$ | $72/60 \to 72/60$ | Golay + $12\times (r=8, d=16)$ | [`thomson_s1_N3942.dat`](coords/thomson_s1_N3942.dat) |
| 5792 | 16529987.436829 | 16529987.163946 | 0.272883 | $9.7\times 10^{-11}$ | $(6116, 324)$ | $84/72 \to 84/72$ | Local 5–7 glides (CCD seed) | [`thomson_s1_N5792.dat`](coords/thomson_s1_N5792.dat) |
| 5872 | 16991482.463974 | 16991482.431594 | 0.032380 | $5.9\times 10^{-11}$ | $(6210, 174)$ | $90/78 \to 90/78$ | Local 5–7 melts (CCD seed) | [`thomson_s1_N5872.dat`](coords/thomson_s1_N5872.dat) |
| 9911 | 48568535.837952 | 48568535.674388 | 0.163564 | $4.9\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | Golay $D_3$ + $11\times 40 + 1\times 41$ | [`thomson_s1_N9911.dat`](coords/thomson_s1_N9911.dat) |
| 9912 | 48578364.765676 | 48578364.628344 | 0.137332 | $4.4\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | Golay $D_3$ + $12\times 40$ | [`thomson_s1_N9912.dat`](coords/thomson_s1_N9912.dat) |
| 9913 | 48588194.880676 | 48588194.712147 | 0.168529 | $5.3\times 10^{-11}$ | $(10392, 12)$ | $132/120 \to 132/120$ | Golay $D_3$ + Voronoi insert | [`thomson_s1_N9913.dat`](coords/thomson_s1_N9913.dat) |

<sup>ᵃ Also certified below Deeter's `e.538.txt` (gain $\ge 0.004137$).</sup>  
<sup>ᵇ Also certified below the unpolished standalone file `e.2192.txt` hosted in Deeter's directory (gain $\ge 0.492331$, raw SHA-256 archived in ledger; Deeter's main index stops at $N=558$).</sup>  
<sup>ᶜ Shao *et al.* (Table 2) report a certified upper endpoint of $3060842.1789773580$ (against the Oct 2026 CCD comparator $3060842.2403807$); both the Dec 12 CCD entry and our upper endpoint lie strictly lower.</sup>  
<sup>ᵈ The raw Dec 12 CCD file at $N=3552$ is under-relaxed ($\max |g^{\mathrm{tan}}| = 0.130$, $E_{\mathrm{raw}} = 6191355.686659$, raw gain $\ge 0.008753$); polishing it yields a separately certified reference lower endpoint of $6191355.686643545\dots$ and the conservative gain $\ge 0.008738$ shown above.</sup>

### Table II — Open Verified Coordinates Matching Four Prior Large-$N$ Public Bounds

Listed separately to credit prior discovery (an earlier Astra model run on the OpenRSI Physics Commons benchmark, independently audited by R. Pinho in issue #54). Target energies were known during our campaign, the $N = 2000$ match was first reached via GPU-assisted search, and B. Chen's separate public coordinates (issue #1040) were part of the broader search context. Separate high-precision integer-angular certificates in `certificates/verified_certificates.json` confirm that each upper endpoint matches Pinho's published 10-decimal upper endpoints without claiming point-set identity:

| $N$ | $E_{\mathrm{CCD}}$ (Dec 12) | $E_{\mathrm{match}} \le$ | $\Delta E_{\mathrm{cert}} \ge$ vs CCD | $\max \|g^{\mathrm{tan}}\|_\infty$ | Parent $(H, W)$ | $n_5/n_7$ | Coordinate file |
|---:|---:|---:|---:|---:|:---:|:---:|:---|
| 1382 | 926576.090847 | 926576.064047 | 0.026799 | $2.1\times 10^{-12}$ | $(1418, 60)$ | $36/24$ | [`thomson_s1_N1382.dat`](coords/thomson_s1_N1382.dat) |
| 2000 | 1950575.581371 | 1950575.318910 | 0.262461 | $3.5\times 10^{-12}$ | $(2066, 36)$ | $62/50$ | [`thomson_s1_N2000.dat`](coords/thomson_s1_N2000.dat) |
| 2832 | 3926824.750068 | 3926824.424748 | 0.325320 | $7.0\times 10^{-12}$ | $(2940, 30)$ | $84/72$ | [`thomson_s1_N2832.dat`](coords/thomson_s1_N2832.dat) |
| 4352 | 9311272.973804 | 9311272.329106 | 0.644698 | $2.0\times 10^{-11}$ | $(4544, 20)$ | $72/60$ | [`thomson_s1_N4352.dat`](coords/thomson_s1_N4352.dat) |

---

## Checking the results

Use Python 3.10 or newer with NumPy and SciPy. The native evaluator also needs a C++17 compiler such as GCC or Clang. Run from the repository root, with Python assertions enabled.

```bash
python -m pip install -r requirements.txt
python src/verify.py
python src/verify.py --n 3552
```

Each candidate is checked against its SHA-256 digest. The verifier recomputes a normalized energy interval, checks it against the archived interval and reports the candidate upper endpoint rounded upward and the gain lower endpoint rounded downward. It also computes FP64 tangent gradients, unit-length errors, Delaunay counts and the decoded parent size and distortion. The certificates cover energy. The other checks are diagnostics.

**Which comparison is printed?** The archived table uses the separately polished reference for 3552. Its coordinates are in [references/ccd_3552_polished.dat](references/ccd_3552_polished.dat). The verifier checks its digest and recomputes its interval. The table gives a gain of at least **0.008738** and the additional comparison against the unpolished reference gives at least **0.008753**.

The ledger preserves the original seed comparison in each record's `ref.interval`, `gain_lb` and `gain_ub`. For the table, use `ref_polished` where present, then `ref_untouched_download` where present, otherwise `ref.interval`. The ten records with rewritten seed decimals include separate intervals for the original downloads. Each supplemental `gain_lb` is the exact difference of the stored reference lower endpoint and candidate upper endpoint. The other six seed files preserve the downloaded decimal triples. By default the original reference lower endpoints come from the ledger. The following options add a fresh comparison against user-supplied files or current Cambridge downloads. Live sources can change.

```bash
python src/verify.py --ccd-dir /path/to/ccd_dec12_coords
python src/verify.py --fetch-ccd --n 2502 3552 3942
python src/verify.py --check-matches --n 1382 2000 2832 4352
python src/verify.py --pure-python --n 538
```

The external comparison accepts Cambridge's `points_N_1.dat` filenames. An absent local file stops the check unless fetching was explicitly requested. The four published matches use a separate integer angular calculation, which is slower than the default dyadic check. Use `--check-matches` to recalculate their ten-decimal upper endpoints. Equal displayed upper bounds do not imply identical point sets. The independent integer mode `--pure-python` requires no compiler and also performs the ten-decimal comparison for those four sizes. NumPy and SciPy are still used for diagnostics.

The native build requests strict floating-point rounding and disables implicit contraction. The vector path requires both AVX-512F and AVX-512DQ. Other targets use dynamic IEEE rounding and fail if the requested mode cannot be set. Use the integer mode to avoid reliance on compiler support for dynamic rounding.

## Checking the Golay construction

```bash
python src/golay_check.py
```

The standalone standard-library [checker](src/golay_check.py) reads the [integer certificate](src/benchmarks/golay_a.json). It supplies the ordered edges, oriented faces, five six-edge classes, six vertex stars, inverse matrix and permutation used in the paper. The checker constructs the cyclic code and its dual, checks all 177,147 strings, then tests the 59,049 assignments satisfying the linear sum relation for inverse integrality. The [saved check](certificates/golay_a_check.json) reports the same 243 admissible words and includes the checker and certificate hashes. The conclusion concerns integrality. Candidate geometry, distortion limits and search performance require separate evidence.

## Contents

- [Manuscript](paper/manuscript.pdf), [LaTeX source](paper/manuscript.tex), [bibliography](paper/references.bib) and [figure source](paper/make_figures.py).
- [Candidate files](coords/), [polished reference](references/) and [interval ledger](certificates/verified_certificates.json).
- [Verification source](src/) and [archived Golay check](certificates/golay_a_check.json).

## References & Attribution

- P. Amore and D. J. Wales, *Efficient searches for low-energy structures in clusters with thousands of particles: Application to the Thomson problem*, J. Chem. Phys. **165**, 164104 (2026), [doi:10.1063/5.0355867](https://doi.org/10.1063/5.0355867), [arXiv:2610.08122](https://arxiv.org/abs/2610.08122).
- D. J. Wales and P. Amore, *The Cambridge Cluster Database: Thomson problem ($s = 1$)*, https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/site/s_1/index.html (table dated December 12, 2026; local retrieval December 17, 2026).
- W. P. Thurston, *Shapes of polyhedra and triangulations of the sphere*, Geom. Topol. Monogr. **1**, 511–549 (1998), [arXiv:math/9801088](https://arxiv.org/abs/math/9801088).
- P. Engel and P. Smillie, *The number of convex tilings of the sphere by triangles, squares, or hexagons*, Geom. Topol. **22**, 2839–2864 (2018), [arXiv:1702.02614](https://arxiv.org/abs/1702.02614); P. Engel, P. Smillie, and J. Goedgebeur, *Exact enumeration of fullerenes*, Duke Math. J. **174**, 575–613 (2025), [doi:10.1215/00127094-2024-0037](https://doi.org/10.1215/00127094-2024-0037).
- D. S. Roshal, K. Yu. Petrov, A. E. Myasnikova, and S. B. Rochal, *Extended topological defects as sources and outlets of dislocations in spherical hexagonal crystals*, Phys. Lett. A **378**, 1548–1552 (2014), [doi:10.1016/j.physleta.2014.03.037](https://doi.org/10.1016/j.physleta.2014.03.037); D. S. Roshal, A. E. Myasnikova, and S. B. Rochal, *Slightly broken icosahedral symmetry advances Thomson problem*, Phys. Lett. A **379**, 372–376 (2015), [doi:10.1016/j.physleta.2014.11.039](https://doi.org/10.1016/j.physleta.2014.11.039); *Relaxation of interstitials in spherical colloidal crystals*, Physica E **75**, 295–301 (2016), [doi:10.1016/j.physe.2015.09.036](https://doi.org/10.1016/j.physe.2015.09.036).
- W. T. Tutte, *How to draw a graph*, Proc. London Math. Soc. **s3-13**, 743–767 (1963), [doi:10.1112/plms/s3-13.1.743](https://doi.org/10.1112/plms/s3-13.1.743).
- W. Deeter, *Optimal Point Packing Problem (Thomson table)*, https://deetour.net/oppp/thomson/ (index table up to $N = 558$; standalone larger files such as `e.2192.txt` hosted under the same directory).
- H. Shao, T. Wang, X. Liu, and Y. Peng, *Certified improvements to best-known Thomson-problem configurations with a search pipeline built with large language model agents* (2026), [arXiv:2611.17776](https://arxiv.org/abs/2611.17776).
- H. Wang, *New putative global minima for the Thomson problem ($s = 1$) at $N = 722, 743, 745,$ and $777$ with certified energy bounds via GPU Riemannian optimization and LLM-assisted physical operators* (2026), [arXiv:2612.09066](https://arxiv.org/abs/2612.09066).
- OpenRSI Physics Commons Contributors, *Large-$N$ Thomson problem public benchmark compilation* (2026), https://openrsi.foundation/openrsi-physics/ (including R. Pinho's independent audit of an archived Astra model benchmark run, [issue #54](https://github.com/OpenRSI-Foundation/physics-commons/issues/54), and B. Chen's separate submission, [issue #1040](https://github.com/OpenRSI-Foundation/physics-commons/issues/1040)).
- J. H. Conway and N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, 3rd ed. (Springer, New York, 1999).
