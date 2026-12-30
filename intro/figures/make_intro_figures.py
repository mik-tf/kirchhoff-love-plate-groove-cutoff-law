#!/usr/bin/env python3
"""Generate companion introduction figure for the Kirchhoff-Love plate groove cutoff paper."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

PAPER_DIR = Path(__file__).resolve().parent.parent.parent
DATA = json.loads((PAPER_DIR / "results" / "verified_data.json").read_text(encoding="utf-8"))


def make_intro_fig():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a): Smooth plate groove cross section h(x) = 1 - alpha sech^2(x)
    x = np.linspace(-4.0, 4.0, 400)
    alpha_show = 0.30
    h = 1.0 - alpha_show / (np.cosh(x) ** 2)
    ax1.plot(x, 0.5 * h, color="#1f5a8a", lw=2.0, label=r"Plate surfaces $\pm h(x)/2$ ($\alpha = 0.30$)")
    ax1.plot(x, -0.5 * h, color="#1f5a8a", lw=2.0)
    ax1.fill_between(x, -0.5 * h, 0.5 * h, color="#117864", alpha=0.16)
    ax1.axhline(0.5, color="#7f8c8d", ls="--", lw=1.0, label=r"Uniform edge thickness $h = 1$")
    ax1.axhline(-0.5, color="#7f8c8d", ls="--", lw=1.0)
    ax1.annotate(
        r"Groove slows bending waves" "\n" r"($D = h^3$ drops near $x = 0$)",
        xy=(0.0, 0.35),
        xytext=(0.8, 0.14),
        arrowprops=dict(arrowstyle="->", color="#1f5a8a", lw=1.2),
        fontsize=8.3,
        color="#1f5a8a",
    )
    ax1.set_xlabel(r"Cross-groove coordinate $x$")
    ax1.set_ylabel(r"Plate half-thickness profile")
    ax1.set_title(r"(a) Smoothly grooved Kirchhoff-Love plate")
    ax1.set_xlim(-4.0, 4.0)
    ax1.set_ylim(-0.62, 0.65)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)
    ax1.grid(True, alpha=0.22, lw=0.6)

    # Panel (b): Poisson-dependent odd-mode cutoff shift k_1^2 - 2/alpha + zoom inset at alpha=0.01
    p_styles = {
        0.0: ("#1f5a8a", "o", r"$p = 0.0$ (scalar pencil)"),
        0.7: ("#117864", "s", r"$p = 0.7$ ($\nu = 0.3$)"),
        1.3: ("#b03a2e", "^", r"$p = 1.3$ ($\nu = -0.3$)"),
    }
    for p_val, (col, mk, lbl) in p_styles.items():
        rows = sorted(
            [r for r in DATA["odd_cutoff_convergence"] if abs(r["p"] - p_val) < 1e-9],
            key=lambda r: r["alpha"],
        )
        alphas = [r["alpha"] for r in rows]
        shifted = [r["z_num"] - 2.0 / r["alpha"] for r in rows]
        intercept = -(4.0 + 12.0 * p_val) / 5.0
        ax2.plot(alphas, shifted, mk + "-", color=col, lw=1.7, ms=5.0, label=lbl)
        ax2.plot([0.0], [intercept], "*", color=col, ms=8.5, zorder=5)
        ax2.axhline(intercept, color=col, ls="--", lw=0.9, alpha=0.65)

    # Certified scalar bracket marker at alpha = 0.01, p = 0: [198.9 - 200, 199.3 - 200] = [-1.1, -0.7]
    ax2.errorbar([0.01], [-0.9], yerr=[[0.2], [0.2]], fmt="none", ecolor="#b9770e",
                 elinewidth=2.5, capsize=5, zorder=6, label=r"Certified bracket $[198.9, 199.3] - 200$")

    ax2.set_xlabel(r"Groove depth $\alpha$")
    ax2.set_ylabel(r"Cutoff shift $k_1^2(\alpha, p) - 2/\alpha$")
    ax2.set_title(r"(b) Odd-mode cutoff shift and $\alpha = 0.01$ bracket")
    ax2.set_xlim(-0.004, 0.106)
    ax2.set_ylim(-4.25, -0.45)
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.62), frameon=True, framealpha=0.94, fontsize=7.8)
    ax2.grid(True, alpha=0.22, lw=0.6)

    out = PAPER_DIR / "intro" / "figures" / "fig1_plate_groove_intro.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    make_intro_fig()
