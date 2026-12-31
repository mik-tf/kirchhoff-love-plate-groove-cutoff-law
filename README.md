# Universal even trapping, two-term odd-mode cutoff law with Poisson dependence, and certified shallow-groove bracket for the fourth-order Kirchhoff-Love elastic plate waveguide

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822610.svg)](https://doi.org/10.5281/zenodo.25822610)

(DOI: [10.5281/zenodo.25822610](https://doi.org/10.5281/zenodo.25822610))

Spectral analysis and formal rational certification of trapped flexural waveguide modes in an infinite isotropic Kirchhoff-Love elastic plate with smooth groove thickness $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($\alpha \in (0, 1)$), flexural rigidity $D(x) = h(x)^3$, longitudinal wavenumber $k > 0$ along the groove ($z = k^2$), and material parameter $p = 1 - \nu$ ($-1 < \nu < 1/2$, with $p = 0$ denoting the scalar squared pencil).

## Main results

- **Universal even trapping and dispersion bracket (Theorem 1.1):** For every $\alpha \in (0, 1)$, physical $p = 1 - \nu$ (and $p = 0$), and $k > 0$, the essential spectrum is $[z^2, \infty)$ and at least one even trapped mode exists below $z^2$, with global and even ground levels satisfying $(1-\alpha)^2 - |p-1|\|D''/h\|_\infty / z \le \lambda_0(\alpha, p, z)/z^2 \le \lambda_{0,\mathrm{even}}(\alpha, p, z)/z^2 < 1$ and converging to $(1-\alpha)^2$ as $z \to \infty$.
- **Exact odd-mode birth threshold and two-term cutoff law (Theorem 1.2):** In the odd sector ($w(0) = 0$), a trapped mode exists below $z^2$ if and only if $z > z_1(\alpha, p) = k_1(\alpha, p)^2 > 0$, satisfying $k_1^2(\alpha, p) = 2/\alpha - (4 + 12p)/5 + O(\alpha)$ as $\alpha \downarrow 0$, proved via ground-state completion of squares and a tapered $\tanh x$ upper test.
- **Certified scalar rational bracket at $\alpha = 1/100$ (Theorem 1.3):** For the scalar model ($p = 0$) at $\alpha = 1/100$, cleared polynomial positivity ($P(S) \ge 328168701/250000000000 > 0$ on $[0, 1]$ at $z = 1989/10$, promoted via exact affine shift $z_0' = 3979/20 = 198.95$ with $R_{\mathrm{cl}}/S \ge 75168701/250000000000 > 0$) and exact moment integration ($-353288027/2707031250 < 0$ at $z = 1993/10$) establish $198.9 < k_1^2(1/100, 0) < 199.3$ (less than $0.101\%$ relative width in $k$).

## Contents

- `kirchhoff-love-plate-groove-cutoff-law.pdf` and `paper.md`: the research paper.
- `intro/`: companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/make_intro_figures.py`, `intro/figures/fig1_plate_groove_intro.pdf`).
- `lean/`: standalone Lean 4 formalization (`PlateGroove.lean`, statement-audit boundary `Challenge.lean`, `AxiomsCheck.lean`, `lakefile.toml`, `lean-toolchain`).
- `code/`: zero-`libm` C99 directed-rounding interval and exact-rational certifier (`plate_groove_cert.c`), pure-Python SymPy/`mpmath`/NumPy verifier (`verify_plate_groove.py`), and reproduction script (`replay.sh`).
- `figures/`: publication figure generator (`make_figures.py`) and PDF figures (`fig1_even_dispersion_and_cutoff.pdf`, `fig2_certified_bracket.pdf`).
- `results/`: archived C99, Python, Lean, and boundary-scan outputs and `SHA256SUMS`.
- `PROVENANCE.md`: timeline, authorship, unformalized-prose inventory, and priority audit record.

## Verification

On x86-64 Linux with `gcc` or `clang` (verified on GCC 13.3 and Clang 18.1), `objdump`, `nm`, Python 3 (`sympy`, `mpmath`, `numpy`, `matplotlib`), and Lean 4.36.0 (`lake`):

```bash
bash code/replay.sh all
CC=clang bash code/replay.sh c99only
python3 figures/make_figures.py
python3 intro/figures/make_intro_figures.py
cd lean
lake build PlateGroove
lake env lean AxiomsCheck.lean
lake env leanchecker PlateGroove
```

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code and Lean 4 formalization are under the MIT license (`LICENSE`).
