"""Generate the three vector PDF figures for paper/manuscript.tex from
certificates/verified_certificates.json and coords/thomson_s1_N9912.dat.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull

PAPER = Path(__file__).resolve().parent
ROOT = PAPER.parent
FIG_DIR = PAPER / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.3,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

C_SAFF = 0.5530512934


def load_cert() -> dict:
    return json.loads((ROOT / "certificates" / "verified_certificates.json").read_text(encoding="utf-8"))


def fig1_scaling_and_strain(data: dict) -> None:
    recs = [r for r in data["records"] if r["n"] >= 1382]
    ns = np.array([r["n"] for r in recs], dtype=float)
    z_ref = np.array([(2 * r["ref"]["e_fp64"] - r["n"] ** 2 + 2 * C_SAFF * (r["n"] ** 1.5)) / r["n"] for r in recs])
    z_our = np.array([(2 * r["ours"]["e_fp64"] - r["n"] ** 2 + 2 * C_SAFF * (r["n"] ** 1.5)) / r["n"] for r in recs])
    gains = np.array([float(r["ref_polished"]["gain_lb"]) if "ref_polished" in r else float(r["gain_lb"]) for r in recs])
    ws = np.array([r["ours"]["net"]["W"] for r in recs])
    is_new = np.array([r["bucket"] == "new_bound" for r in recs])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.05), dpi=300)

    ax1.plot(ns, z_ref, "o--", color="#7a7a7a", ms=4.5, lw=0.9, label="Cambridge Dec 2026 ($s=1$)")
    ax1.scatter(ns[is_new], z_our[is_new], s=32, color="#c62828", zorder=4, label="New upper bounds (11 large)")
    ax1.scatter(ns[~is_new], z_our[~is_new], s=34, marker="s", facecolors="none", edgecolors="#1565c0", lw=1.2, zorder=4, label="Reproduced public bounds (4)")
    xfit = np.linspace(1300, 10500, 200)
    coef = np.polyfit(np.log(ns), z_our, 1)
    ax1.plot(xfit, np.polyval(coef, np.log(xfit)), ":", color="#222222", lw=0.9, alpha=0.7, label=f"Log trend ($\\propto {coef[0]:.4f}\\ln N$)")
    ax1.set_xscale("log")
    ax1.set_xticks([1500, 2000, 3000, 5000, 10000])
    ax1.set_xticklabels(["1.5k", "2k", "3k", "5k", "10k"])
    ax1.xaxis.set_minor_formatter(plt.NullFormatter())
    ax1.set_xlabel("Number of charges $N$")
    ax1.set_ylabel(r"Reduced energy $Z_N = (2E_N - N^2 + 2\mathcal{C}N^{3/2})/N$")
    ax1.set_title("(a) Asymptotic reduced energy ($N \\geq 1382$)")
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.8)

    colors = ["#c62828" if flag else "#1565c0" for flag in is_new]
    ax2.bar(np.arange(len(recs)), gains, color=colors, width=0.68, alpha=0.88, edgecolor="#222222", linewidth=0.4)
    ax2.set_yscale("log")
    ax2.set_ylim(4e-3, 1.8)
    ax2.set_xticks(np.arange(len(recs)))
    ax2.set_xticklabels([str(int(n)) for n in ns], rotation=55, ha="right", fontsize=7.5)
    ax2.set_ylabel(r"Certified gain $E_{\mathrm{CCD}}^{\mathrm{lo}} - E_{\mathrm{new}}^{\mathrm{hi}}$")
    ax2.set_title("(b) Certified gains & decoded parent strain $W$")
    ax2.grid(True, axis="y", ls=":", alpha=0.45)
    for idx, (g, w_val) in enumerate(zip(gains, ws)):
        ax2.text(idx, g * 1.15, f"W={w_val}", ha="center", va="bottom", fontsize=6.0, rotation=90, color="#222222")

    fig.tight_layout(w_pad=1.6)
    fig.savefig(FIG_DIR / "fig1_scaling_and_strain.pdf")
    plt.close(fig)


def defects_mollweide(pts: np.ndarray):
    u = pts / np.linalg.norm(pts, axis=1, keepdims=True)
    hull = ConvexHull(u)
    n = len(u)
    adj = [set() for _ in range(n)]
    for a, b, c in hull.simplices:
        adj[a].update((b, c))
        adj[b].update((a, c))
        adj[c].update((a, b))
    deg = np.array([len(s) for s in adj])
    p5, p7 = u[deg == 5], u[deg == 7]

    def to_lonlat(v):
        return np.arctan2(v[:, 1], v[:, 0]), np.arcsin(np.clip(v[:, 2], -1.0, 1.0))

    return to_lonlat(p5), to_lonlat(p7)


def fig2_9912_barrel_net(data: dict) -> None:
    our_pts = np.loadtxt(ROOT / "coords" / "thomson_s1_N9912.dat")[:, :3]

    fig = plt.figure(figsize=(7.2, 3.15), dpi=300)
    ax1 = fig.add_subplot(1, 2, 1, projection="mollweide")
    (lon5, lat5), (lon7, lat7) = defects_mollweide(our_pts)
    ax1.scatter(lon5, lat5, s=11, color="#c62828", label="5-fold (132)", zorder=4)
    ax1.scatter(lon7, lat7, s=14, facecolors="none", edgecolors="#111111", lw=0.75, label="7-fold (120)", zorder=5)
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.set_xticklabels([])
    ax1.set_title("(a) $N=9912$ defects ($D_3$, $H=10392$, $W=12$)", pad=8, fontsize=9.5)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    ax2 = fig.add_subplot(1, 2, 2)
    r9911 = next(r for r in data["records"] if r["n"] == 9911)
    r9912 = next(r for r in data["records"] if r["n"] == 9912)
    r9913 = next(r for r in data["records"] if r["n"] == 9913)
    labels = ["9911\n(11x40+1x41)", "9912\n(12x40)", "9913\n(Voronoi ins.)"]
    gains = [float(r9911["gain_lb"]), float(r9912["gain_lb"]), float(r9913["gain_lb"])]
    bars = ax2.bar(labels, gains, color=["#b71c1c", "#d32f2f", "#e53935"], width=0.50, edgecolor="#111111", lw=0.6)
    ax2.set_xlim(-0.55, 2.55)
    ax2.set_ylim(0, 0.275)
    ax2.set_ylabel(r"Certified energy reduction $-\Delta E$")
    ax2.set_title("(b) Triple improvement via $G(15,22) \\to D_3$ ($W=12$)", fontsize=9.5)
    ax2.grid(True, axis="y", ls=":", alpha=0.45)
    for b, g in zip(bars, gains):
        ax2.text(b.get_x() + b.get_width() / 2, g + 0.004, f"-{g:.4f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    d2_ref = r9911["ref"]["e_fp64"] - 2 * r9912["ref"]["e_fp64"] + r9913["ref"]["e_fp64"]
    d2_our = r9911["ours"]["e_fp64"] - 2 * r9912["ours"]["e_fp64"] + r9913["ours"]["e_fp64"]
    ax2.text(
        1.0, 0.198,
        f"30 edges: 30x(15,22) [W=0] $\\to$\n"
        f"15x(17,20) + 9x(18,19) + 6x(18,20) [W=12]\n"
        f"$\\Delta^2 E$: {d2_ref:.4f} $\\to$ {d2_our:.4f}",
        ha="center", va="bottom", fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#fff8f6", edgecolor="#c62828", lw=0.7),
    )

    fig.tight_layout(w_pad=2.4)
    fig.savefig(FIG_DIR / "fig2_9912_barrel_net.pdf")
    plt.close(fig)


def fig3_2500_2502_surgery(data: dict) -> None:
    r2500 = next(r for r in data["records"] if r["n"] == 2500)
    r2502 = next(r for r in data["records"] if r["n"] == 2502)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0), dpi=300)

    cats = ["2500\nRef", "2500\nOurs", "2502\nRef", "2502\nOurs"]
    n5_vals = [r2500["ref"]["topology"]["n5"], r2500["ours"]["topology"]["n5"],
               r2502["ref"]["topology"]["n5"], r2502["ours"]["topology"]["n5"]]
    n7_vals = [r2500["ref"]["topology"]["n7"], r2500["ours"]["topology"]["n7"],
               r2502["ref"]["topology"]["n7"], r2502["ours"]["topology"]["n7"]]
    x = np.arange(4)
    ax1.bar(x - 0.18, n5_vals, width=0.34, color="#c62828", edgecolor="#111111", lw=0.5, label="5-fold ($n_5$)")
    ax1.bar(x + 0.18, n7_vals, width=0.34, color="#546e7a", edgecolor="#111111", lw=0.5, label="7-fold ($n_7$)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats)
    ax1.set_ylim(0, 108)
    ax1.set_ylabel("Topological defect count")
    ax1.set_title("(a) Divergent phases at $N=2500$ vs $2502$")
    ax1.grid(True, axis="y", ls=":", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=7.8)
    for i, (v5, v7) in enumerate(zip(n5_vals, n7_vals)):
        ax1.text(i, v5 + 2.0, f"{v5}/{v7}", ha="center", va="bottom", fontsize=7.5)
    ax1.annotate("12x rosette\n(-0.0825)", xy=(2.82, 84), xytext=(1.55, 86),
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#b71c1c"), fontsize=7.4, color="#b71c1c")

    d_ref = sorted(r2500["ref"]["net"]["deficits"])
    d_our = sorted(r2500["ours"]["net"]["deficits"])
    sites = np.arange(1, 13)
    ax2.step(sites, d_ref, where="mid", color="#7a7a7a", ls="--", lw=1.4, label="Ref (3x9 + 7x8 + 2x7)")
    ax2.step(sites, d_our, where="mid", color="#c62828", lw=1.8, label="Ours (2x9 + 9x8 + 1x7)")
    ax2.scatter(sites, d_our, s=22, color="#c62828", zorder=4)
    ax2.annotate("(9,7) -> (8,8)\ncondensation", xy=(2, 8), xytext=(3.6, 6.75),
                 arrowprops=dict(arrowstyle="->", lw=0.8, color="#b71c1c"), fontsize=7.4, color="#b71c1c")
    ax2.set_xticks(sites)
    ax2.set_yticks([6, 7, 8, 9, 10])
    ax2.set_ylim(6.3, 10.2)
    ax2.set_xlabel("Icosahedral vertex rank (sorted by deficit)")
    ax2.set_ylabel("Local cap vacancy deficit $d_i$")
    ax2.set_title("(b) $N=2500$ $(9,7)\\to(8,8)$ stitch on $H=2597, W=29$")
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.6)

    fig.tight_layout(w_pad=1.5)
    fig.savefig(FIG_DIR / "fig3_2500_2502_surgery.pdf")
    plt.close(fig)


def main() -> None:
    data = load_cert()
    fig1_scaling_and_strain(data)
    fig2_9912_barrel_net(data)
    fig3_2500_2502_surgery(data)
    print("Generated 3 vector PDF figures in", FIG_DIR)


if __name__ == "__main__":
    main()
