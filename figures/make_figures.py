#!/usr/bin/env python3
"""Generate publication figures for the Kirchhoff-Love plate groove cutoff paper."""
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

PAPER_DIR = Path(__file__).resolve().parent.parent
DATA = json.loads((PAPER_DIR / "results" / "verified_data.json").read_text(encoding="utf-8"))


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a): Even dispersion ratio lam0 / z^2 vs z at p = 0.7 (nu = 0.3)
    colors = {0.10: "#1f5a8a", 0.30: "#117864", 0.50: "#b03a2e"}
    for alpha in [0.10, 0.30, 0.50]:
        rows = sorted(
            [r for r in DATA["even_dispersion"] if abs(r["alpha"] - alpha) < 1e-9 and abs(r["p"] - 0.7) < 1e-9],
            key=lambda r: r["z"],
        )
        zs = [r["z"] for r in rows]
        ratios = [r["lam0_over_z2"] for r in rows]
        lim = (1.0 - alpha) ** 2
        ax1.semilogx(zs, ratios, "o-", color=colors[alpha], lw=1.7, ms=4.5,
                     label=rf"$\alpha = {alpha:.1f}$ ($\lim = {lim:.2f}$)")
        ax1.axhline(lim, color=colors[alpha], ls="--", lw=1.0, alpha=0.8)

    ax1.axhline(1.0, color="#333333", ls=":", lw=1.2, label=r"Edge $\lambda_{\mathrm{ess}}/z^2 = 1$")
    ax1.axhspan(0.20, 1.0, color="#1f5a8a", alpha=0.05)
    ax1.set_xlabel(r"Longitudinal wavenumber squared $z = k^2$")
    ax1.set_ylabel(r"Normalized even ground level $\lambda_{0,\mathrm{even}}/z^2$")
    ax1.set_title(r"(a) Even trapped mode ($p = 0.7$, $\nu = 0.3$)")
    ax1.set_ylim(0.20, 1.06)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax1.grid(True, which="both", alpha=0.22, lw=0.6)

    # Panel (b): Odd cutoff difference k_1^2 - 2/alpha vs alpha across p in {0.0, 0.7, 1.3}
    p_styles = {
        0.0: ("#1f5a8a", "o", r"$p = 0.0$ (scalar, $-(4+12p)/5 = -0.80$)"),
        0.7: ("#117864", "s", r"$p = 0.7$ ($\nu = 0.3$, $-(4+12p)/5 = -2.48$)"),
        1.3: ("#b03a2e", "^", r"$p = 1.3$ ($\nu = -0.3$, $-(4+12p)/5 = -3.92$)"),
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

    ax2.set_xlabel(r"Groove depth $\alpha$")
    ax2.set_ylabel(r"Cutoff shift $k_1^2(\alpha, p) - 2/\alpha$")
    ax2.set_title(r"(b) Two-term odd cutoff intercept $-(4 + 12p)/5$")
    ax2.set_xlim(-0.004, 0.106)
    ax2.set_ylim(-4.25, -0.55)
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.64), frameon=True, framealpha=0.94, fontsize=8.0)
    ax2.grid(True, alpha=0.22, lw=0.6)

    out = PAPER_DIR / "figures" / "fig1_even_dispersion_and_cutoff.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out}")


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a): Lower polynomial P(S) on [0, 1] at p=0, alpha=1/100, z=198.9
    coeffs = DATA["lower_poly_coeffs"]
    floor = DATA["lower_poly_analytic_min"]
    S_grid = np.linspace(0.0, 1.0, 400)
    P_vals = sum(c * (S_grid ** k) for k, c in enumerate(coeffs))

    ax1.plot(S_grid, P_vals * 1e3, color="#1f5a8a", lw=2.0, label=r"$10^3 P(S)$ ($z = 198.9$)")
    ax1.axhline(floor * 1e3, color="#b9770e", ls="--", lw=1.4,
                label=rf"Certified floor $10^3 \times 328168701/250000000000 \approx {floor*1e3:.3f}$")
    ax1.axhline(0.0, color="#333333", ls=":", lw=1.1)
    ax1.fill_between(S_grid, floor * 1e3, P_vals * 1e3, color="#117864", alpha=0.14)
    ax1.set_xlabel(r"Profile coordinate $S = \mathrm{sech}^2 x \in [0, 1]$")
    ax1.set_ylabel(r"Cleared polynomial $10^3 P(S)$")
    ax1.set_title(r"(a) Lower certificate $P(S) > 0$ ($z = 198.9$)")
    ax1.set_xlim(0.0, 1.0)
    ax1.set_ylim(-0.4, 8.8)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=8.0)
    ax1.grid(True, alpha=0.22, lw=0.6)

    # Panel (b): Upper test integrand on y = tanh(x) in [0, 1]
    y_grid = np.linspace(0.0, 1.0, 400)
    a_val = 0.01
    h_y = 1.0 - a_val * (1.0 - y_grid ** 2)
    for z_v, col, ls, lbl in [
        (199.3, "#b03a2e", "-", r"$z = 199.3$ ($\int_0^1 = -0.1305 < 0$)"),
        (198.9, "#1f5a8a", "--", r"$z = 198.9$ ($\int_0^1 = +0.3980 > 0$)"),
    ]:
        integrand = (y_grid ** 2) * (
            4.0 * (h_y ** 3) * (1.0 - y_grid ** 2)
            + 4.0 * z_v * (h_y ** 3)
            - (z_v ** 2) * a_val * h_y * (1.0 + h_y)
        )
        ax2.plot(y_grid, integrand, color=col, ls=ls, lw=1.9, label=lbl)
        if z_v == 199.3:
            ax2.fill_between(y_grid, 0.0, integrand, color="#b03a2e", alpha=0.14)

    ax2.axhline(0.0, color="#333333", ls=":", lw=1.1)
    ax2.set_xlabel(r"Transformed coordinate $\tau = \tanh x \in [0, 1]$")
    ax2.set_ylabel(r"Upper-test integrand $I_z(\tau)$")
    ax2.set_title(r"(b) Upper moment certificate ($p = 0, \alpha = 0.01$)")
    ax2.set_xlim(0.0, 1.0)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=8.0)
    ax2.grid(True, alpha=0.22, lw=0.6)

    out = PAPER_DIR / "figures" / "fig2_certified_bracket.pdf"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
