---
title: "Universal even trapping, two-term odd-mode cutoff law with Poisson dependence, and certified shallow-groove bracket for the fourth-order Kirchhoff-Love elastic plate waveguide"
author: "Michaël Perreault"
description: "Universal even flexural trapping, exact odd-mode birth threshold with Poisson-dependent two-term shallow-groove cutoff law 2/alpha - (4 + 12p)/5 + O(alpha), and certified rational scalar bracket at alpha = 1/100 for a grooved Kirchhoff-Love elastic plate waveguide."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Kirchhoff-Love grooved plate waveguide"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We establish universal even trapping, an exact odd-mode birth threshold with a Poisson-dependent two-term shallow-groove cutoff law, and a certified scalar rational bracket for an infinite isotropic Kirchhoff-Love elastic plate waveguide with smooth groove thickness $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($\alpha \in (0, 1)$), flexural rigidity $D(x) = h(x)^3$, longitudinal wavenumber $k > 0$ along the groove ($z := k^2$), and material parameter $p := 1 - \nu$ ($-1 < \nu < 1/2$, with $p = 0$ denoting the scalar squared pencil $(d_x^2 - z)(D(d_x^2 - z)w)$). First, for every $\alpha \in (0, 1)$, real $p$, and $k > 0$, the essential spectrum is $[z^2, \infty)$ and at least one even trapped mode exists below $z^2$, with global and even ground levels satisfying $(1-\alpha)^2 - |p-1|\|D''/h\|_\infty / z \le \lambda_0(\alpha, p, z)/z^2 \le \lambda_{0,\mathrm{even}}(\alpha, p, z)/z^2 < 1$ and converging to $(1-\alpha)^2$ as $z \to \infty$. Second, in the odd sector ($w(0) = 0$), a trapped mode below $z^2$ exists if and only if $z > z_1(\alpha, p) = k_1(\alpha, p)^2 > 0$, obeying $k_1^2(\alpha, p) = 2/\alpha - (4 + 12p)/5 + O(\alpha)$ as $\alpha \downarrow 0$, proved via ground-state completion of squares and a tapered $\tanh x$ upper test. Third, for the scalar model ($p = 0, \alpha = 1/100$), exact polynomial positivity and moment integration certify $198.9 < k_1^2(1/100, 0) < 199.3$, with the algebraic identities and rational bounds verified in Lean 4 and zero-`libm` C99 interval arithmetic.

**Keywords.** Kirchhoff-Love plate, elastic waveguide, trapped modes, Poisson ratio, odd-mode cutoff, ground-state completion of squares, interval arithmetic, Lean 4.

**MSC 2020.** 35P15, 35P20, 74K20, 74J05.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822610](https://doi.org/10.5281/zenodo.25822610). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Thin elastic plates whose thickness or curvature varies locally along one cross-channel direction $x \in \mathbb{R}$ while remaining translationally invariant along the waveguide axis $y \in \mathbb{R}$ support localized bending waves propagating along $y$ at frequencies below the uniform-plate propagation threshold. Gridin, Craster, and Adamou [GCA05] presented asymptotic and numerical evidence for trapped elastic waves in curved constant-thickness plates using displacement potentials, and Postnova and Craster [PC07] investigated topographically varying plane-strain elastic waveguides with localized thinning or thickening via an asymptotic reduction and numerical computations. Related localization mechanisms in tapered elastic wedges and acoustic black holes were reviewed by Krylov [Kry19], and discrete-to-continuous elastic waveguide edge resonances were studied by Carta, Nieves, Brun, and Pagneux [CNBP25].

A targeted literature search conducted on 30 December 2026 across arXiv (including [Kry19]), Crossref, Zenodo, GitHub, Hexagon, the open Section 2 formulation of [GCA05], the abstracts of [PC07] and [CNBP25], and the static Lean Zulip archive through 25 October 2026 (with OpenAlex returning HTTP 429 rate-limit errors during automated queries, paywalled full texts of [PC07], [CNBP25], and the [GCA05] correction unaccessed, and Google Scholar, MathSciNet, zbMATH, and live Lean Zulip not searched) found no prior proof of the exact Poisson-dependent two-term odd-mode cutoff expansion $k_1^2(\alpha, p) = 2/\alpha - (4 + 12p)/5 + O(\alpha)$ or a formal rational enclosure of the odd threshold for a smooth $\mathrm{sech}^2 x$ Kirchhoff-Love plate groove.

Let $h(x) = 1 - \alpha \mathrm{sech}^2 x$ with groove depth $\alpha \in (0, 1)$, $D(x) = h(x)^3$, longitudinal wavenumber $k > 0$ along the groove ($z := k^2 > 0$), and material parameter $p := 1 - \nu$ where $-1 < \nu < 1/2$ is the Poisson ratio (so $1/2 < p < 2$; we also include $p = 0$, which recovers the scalar squared fourth-order pencil $(d_x^2 - z)(D(d_x^2 - z)w)$). Writing $S(x) = \mathrm{sech}^2 x$ and $T(x) = \tanh x$, the fourth-order Kirchhoff-Love bending energy form for a mode $w(x)e^{iky}$ on $\mathbb{R}^2$ is
$$\mathcal{E}_{\alpha, p, z}[w] = \int_{\mathbb{R}} D(x)\Bigl(|w''|^2 - 2\nu z \Re(w''\bar{w}) + 2(1-\nu)z|w'|^2 + z^2 |w|^2\Bigr)\,dx.$$
Integrating $-2\nu z D \Re(w''\bar{w})$ by parts transfers the Poisson dependence into a curvature potential $p z D''|w|^2$ relative to the scalar square ($p = 0$), yielding the divided edge-subtracted form on $H^2(\mathbb{R})$:
$$Q_{\alpha, p, z}[w] := \frac{\mathcal{E}_{\alpha, p, z}[w] - z^2 \int_{\mathbb{R}} h|w|^2\,dx}{z} = \frac{1}{z}\int_{\mathbb{R}} D|w''|^2\,dx + \int_{\mathbb{R}} \Bigl(2D|w'|^2 + (p-1)D''|w|^2\Bigr)\,dx - z \int_{\mathbb{R}} (h - D)|w|^2\,dx.$$
Our three main theorems are as follows.

```{=latex}
\begin{theorem}[Universal even trapping and dispersion bracket]\label{thm.even}
For every groove depth $\alpha \in (0, 1)$, every real parameter $p$ (in particular physical $p = 1 - \nu \in (1/2, 2)$ and $p = 0$), and every longitudinal wavenumber $k > 0$ ($z = k^2 > 0$), the self-adjoint Kirchhoff-Love waveguide operator $L_{\alpha, p, z}$ in $L^2(\mathbb{R}, h\,dx)$ has essential spectrum $\sigma_{\mathrm{ess}}(L_{\alpha, p, z}) = [z^2, \infty)$ and admits at least one even trapped flexural mode strictly below $\lambda_{\mathrm{ess}} = z^2$. Both the global ground-state eigenvalue $\lambda_0(\alpha, p, z)$ and the even-sector ground-state eigenvalue $\lambda_{0,\mathrm{even}}(\alpha, p, z)$ satisfy
\[\begin{aligned}
(1 - \alpha)^2 - \frac{|p - 1|\,\|D''/h\|_\infty}{z} &\le \frac{\lambda_0(\alpha, p, z)}{z^2} \le \frac{\lambda_{0,\mathrm{even}}(\alpha, p, z)}{z^2} < 1, \\
\lim_{z \to \infty} \frac{\lambda_{0,\mathrm{even}}(\alpha, p, z)}{z^2} &= (1 - \alpha)^2.
\end{aligned}\]
\end{theorem}
```

<!-- statement
id: thm-even
label: PROVED
-->

In contrast to the even sector, which traps a flexural mode at arbitrarily small longitudinal wavenumbers ($k > 0$), the antisymmetric (odd) sector requires $k$ to exceed a strictly positive cutoff $k_1(\alpha, p)$ whose shallow-groove expansion retains an explicit linear dependence on the Poisson parameter $p = 1 - \nu$.

```{=latex}
\begin{theorem}[Exact odd-mode birth threshold and two-term cutoff law]\label{thm.odd}
Restrict $L_{\alpha, p, z}$ to the odd sector $V_{\mathrm{odd}} := \{w \in H^2(\mathbb{R}) : w(-x) = -w(x)\}$ (equivalently $w \in H^2(0, \infty)$ with $w(0) = 0$). For every $\alpha \in (0, 1)$ and every real $p$, there exists an odd trapped mode strictly below $\lambda_{\mathrm{ess}} = z^2$ if and only if $z > z_1(\alpha, p) := k_1(\alpha, p)^2$, where $z_1(\alpha, p) > 0$ is the variational threshold
\[z_1(\alpha, p) = \inf_{w \in V_{\mathrm{odd}} \setminus \{0\}} \frac{C_p[w] + \sqrt{C_p[w]^2 + 4 A[w] M[w]}}{2 M[w]},\]
with $A[w] = \int_0^\infty D|w''|^2\,dx$, $M[w] = \int_0^\infty (h - D)|w|^2\,dx$, and $C_p[w] = \int_0^\infty (2D|w'|^2 + (p-1)D''|w|^2)\,dx$. Moreover, for each fixed $p$, $k_1^2(\alpha, p)$ obeys the two-term asymptotic cutoff law
\[k_1^2(\alpha, p) = \frac{2}{\alpha} - \frac{4 + 12p}{5} + O(\alpha) \qquad (\alpha \downarrow 0).\]
\end{theorem}
```

<!-- statement
id: thm-odd
label: PROVED
-->

At the explicit shallow groove $\alpha = 1/100$ for the scalar squared pencil ($p = 0$), where the two-term prediction gives $200 - 4/5 = 199.2$, exact polynomial bounds certify a narrow rational bracket around $k_1^2(1/100, 0)$.

```{=latex}
\begin{theorem}[Certified rational bracket for the scalar model at $\alpha = 1/100$]\label{thm.bracket}
For $p = 0$ and $\alpha = 1/100$, the odd-mode birth threshold $k_1^2(1/100, 0)$ satisfies the strict rational bracket
\[\frac{1989}{10} = 198.9 < k_1^2\!\left(\frac{1}{100}, 0\right) < \frac{1993}{10} = 199.3,\]
which locates the cutoff wavenumber $k_1(1/100, 0)$ within approximately $0.10\%$ relative width (less than $0.101\%$). Specifically, at $z = 1989/10$, the cleared ground-state completion-of-squares polynomial $P(S)$ satisfies
\[\begin{aligned}
P(S) &= \frac{3}{500} + \frac{583}{125000}S - \frac{233709}{25000000}S^2 + \frac{56871}{200000000}S^3 \\
&\qquad - \frac{741299}{250000000000}S^4 + \frac{63}{6250000000}S^5 \ge \frac{328168701}{250000000000} > 0
\end{aligned}\]
on $S \in [0, 1]$, which together with the affine $z$-shift comparison at $z = 198.95$ yields $z_1(1/100, 0) \ge 198.95 > 198.9$; at $z = 1993/10$, the tapered $\tanh x$ upper test limit on $\tau = \tanh x \in [0, 1]$ ($h = 1 - \alpha(1 - \tau^2)$) gives
\[\int_0^1 \tau^2 \Bigl(4 h^3 (1 - \tau^2) + 4 z h^3 - z^2 \alpha h(1 + h)\Bigr)\,d\tau = -\frac{353288027}{2707031250} < 0.\]
\end{theorem}
```

<!-- statement
id: thm-bracket
label: PROVED
-->

Figure 1 summarizes the numerical dispersion behavior in both parity sectors, showing the universal even trapping converging to $(1-\alpha)^2$ as $z \to \infty$ alongside the approach of $k_1^2(\alpha, p) - 2/\alpha$ with $O(\alpha)$ error toward the Poisson-dependent intercept $-(4 + 12p)/5$.

![Universal even trapping and two-term odd-mode cutoff scaling. Panel (a) shows the normalized even ground-state level $\lambda_{0,\mathrm{even}}(\alpha, p, z)/z^2$ versus $z = k^2$ at physical Poisson parameter $p = 0.7$ ($\nu = 0.3$) for $\alpha \in \{0.1, 0.3, 0.5\}$, remaining strictly below the continuum edge $1$ and descending toward the asymptotic limits $(1 - \alpha)^2$ (dashed lines). Panel (b) plots the odd-mode cutoff shift $k_1^2(\alpha, p) - 2/\alpha$ against groove depth $\alpha$ across $p \in \{0.0, 0.7, 1.3\}$ from second-order finite-difference checks on $0 \le x \le 30$, converging to the exact two-term intercepts $-(4 + 12p)/5$ (stars and dashed lines).](figures/fig1_even_dispersion_and_cutoff.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots normalized even ground-state eigenvalue lambda_0/z^2 versus z = k^2 on a logarithmic axis from 0.5 to 200 at p = 0.7 for groove depths alpha = 0.1 (blue), 0.3 (teal), and 0.5 (red), staying strictly below the dotted continuum line at 1 and descending toward dashed asymptotes at (1-alpha)^2 = 0.81, 0.49, and 0.25. Panel (b) plots the odd-mode cutoff shift k_1^2 - 2/alpha versus alpha from 0 to 0.10 for p = 0.0 (blue circles), p = 0.7 (teal squares), and p = 1.3 (red triangles), approaching stars on the y-axis at -(4+12p)/5 = -0.80, -2.48, and -3.92.
-->

In the remaining sections we establish the self-adjoint formulation and essential spectrum, prove Theorems 1.1, 1.2, and 1.3 in turn, and summarize the formal Lean 4 and C99 interval checks.

# Bending energy, self-adjointness, and essential spectrum {#sec.formulation}

For a plate occupying $\{(x, y, \zeta) \in \mathbb{R}^3 : |\zeta| \le H_0 h(x)/2\}$, the dimensionless Kirchhoff-Love bending energy of a monochromatic plane-wave fiber $\Psi(x, y) = w(x) e^{iky}$ along the unbounded groove coordinate $y \in \mathbb{R}$ (with squared frequency spectral parameter $\lambda$) is
$$\mathcal{E}_{\alpha, p, z}[w] = \int_{\mathbb{R}} D(x)\left[|w'' - z w|^2 - 2(1-\nu)\Bigl(\Re\bigl(w''(-z\bar{w})\bigr) - z|w'|^2\Bigr)\right]dx,$$
where $z = k^2 > 0$, $D = h^3$, and $p = 1 - \nu$. Simplifying the integrand gives $D\bigl(|w''|^2 - 2\nu z \Re(w''\bar{w}) + 2(1-\nu)z|w'|^2 + z^2 |w|^2\bigr)$. Using $2\Re(w''\bar{w}) = (|w|^2)'' - 2|w'|^2$, integration by parts for $w \in H^2(\mathbb{R})$ yields
$$\int_{\mathbb{R}} (-2\nu z D \Re(w''\bar{w}))\,dx = -\nu z \int_{\mathbb{R}} D'' |w|^2\,dx + 2\nu z \int_{\mathbb{R}} D|w'|^2\,dx.$$
Combining the $|w'|^2$ coefficients eliminates $\nu$ from the first-derivative term ($2(1-\nu) + 2\nu = 2$) and replaces $-\nu$ with $p - 1$, yielding
$$\mathcal{E}_{\alpha, p, z}[w] = \int_{\mathbb{R}} \Bigl(D|w''|^2 + 2z D|w'|^2 + \bigl(z^2 D + (p-1)z D''\bigr)|w|^2\Bigr)\,dx.$$
For $p = 0$ ($\nu = 1$), this agrees identically with $\int_{\mathbb{R}} D|w'' - zw|^2\,dx$, the quadratic form of the scalar squared operator $(d_x^2 - z)(D(d_x^2 - z)w)$. On the odd half-line $V_{\mathrm{odd}} \cong H^2(0, \infty) \cap H_0^1(0, \infty)$, the boundary condition $w(0) = 0$ implies both $|w(0)|^2 = 0$ and $(|w|^2)'(0) = 2\Re(w'(0)\overline{w(0)}) = 0$, so the same integration by parts holds on $(0, \infty)$ with zero boundary terms and halved integrals. By elliptic regularity, if $w \in H^2(\mathbb{R})$ satisfies $(Dw'')'' \in L^2(\mathbb{R})$ distributionally, then $Dw'' \in H^2(\mathbb{R})$ by Fourier transformation (since lower-order derivatives lie in $L^2$), and since $1/D \in C_b^\infty(\mathbb{R})$ we have $w \in H^4(\mathbb{R})$; conversely, integration by parts shows that the operator domain is $H^4(\mathbb{R})$ and the eigenvalue problem $\mathcal{E}_{\alpha, p, z}[w, \eta] = \lambda \int_{\mathbb{R}} h w \bar{\eta}\,dx$ reads
$$(D w'')'' - 2z (D w')' + \bigl(z^2 D + (p-1)z D''\bigr)w = \lambda h(x) w(x),$$
with natural boundary condition $w''(0) = 0$ supplementing $w(0) = 0$ in the odd sector (because $D(0) = (1-\alpha)^3 > 0$ and $\eta'(0)$ is unconstrained in $H^2(0, \infty) \cap H_0^1(0, \infty)$).

```{=latex}
\begin{lemma}[Self-adjointness and essential spectrum]\label{lem.ess}
For every $\alpha \in (0, 1)$, $p \in \mathbb{R}$, and $z > 0$, the symmetric form $\mathcal{E}_{\alpha, p, z}$ with form domain $H^2(\mathbb{R})$ is closed and bounded below in $L^2(\mathbb{R}, h\,dx)$, defining a unique self-adjoint operator $L_{\alpha, p, z}$ whose essential spectrum is $[z^2, \infty)$.
\end{lemma}
```

<!-- statement
id: lem-ess
label: PROVED
-->

```{=latex}
\begin{proof}
Since $1 - \alpha \le h(x) \le 1$, we have $(1-\alpha)^3 \le D(x) \le 1$, and since $S = \mathrm{sech}^2 x$ is smooth with exponential decay, $D'' \in L^\infty(\mathbb{R}) \cap L^1(\mathbb{R})$. Thus $\mathcal{E}_{\alpha, p, z}[w] \ge (1-\alpha)^3\|w''\|_2^2 - |p-1|z\|D''\|_\infty \|w\|_2^2$, while $L^2(\mathbb{R}, h\,dx)$ is equivalent to $L^2(\mathbb{R}, dx)$, so $\mathcal{E}_{\alpha, p, z}$ is bounded below on $H^2(\mathbb{R})$ and closed (coercive after a constant shift $C\|w\|_2^2$ on $H^2(\mathbb{R})$ via $\|w'\|_2^2 \le \|w\|_2\|w''\|_2$).

To show $[z^2, \infty) \subset \sigma_{\mathrm{ess}}(L_{\alpha, p, z})$, let $\lambda = (\xi^2 + z)^2 \ge z^2$ ($\xi \ge 0$) and pick $\eta \in C_c^\infty((1, 2))$ with $\|\eta\|_2 = 1$. Setting $w_n(x) = n^{-1/2}\eta((x - x_n)/n)e^{i\xi x}$ with $x_n \ge 3n$ (so $\mathrm{supp}\,w_n \subset (x_n + n, \infty)$ moves cleanly to infinity), we have $\|w_n\|_{L^2(h\,dx)} \to 1$, $w_n \rightharpoonup 0$ weakly, and $\|(L_{\alpha,p,z} - \lambda)w_n\|_{L^2(h\,dx)} \to 0$ because $1 - h$, $1 - D$, $D'$, and $D''$ vanish uniformly on $\mathrm{supp}\,w_n$ as $n \to \infty$. By Weyl's criterion, $\lambda \in \sigma_{\mathrm{ess}}(L_{\alpha, p, z})$.

For the reverse inclusion, fix $\varepsilon \in (0, 1/3)$ and choose $R > 0$ large enough that for all $|x| \ge R$, $h(x) \ge 1 - \varepsilon$, $D(x) \ge 1 - \varepsilon$, $|(p-1)D''(x)| \le \varepsilon z$, and $z^2(h(x) - D(x)) \le \varepsilon z^2$. Let $V_R := \{w \in H^2(\mathbb{R}) : w(\pm R) = w'(\pm R) = 0\}$, which has codimension four in $H^2(\mathbb{R})$. Every $w \in V_R$ decomposes orthogonally as $w = w_{\mathrm{in}} + w_{\mathrm{out}}$ with $w_{\mathrm{in}} \in H_0^2(-R, R)$ and $w_{\mathrm{out}} \in H_0^2((-\infty, -R) \cup (R, \infty))$. On $(-R, R)$, Rellich-Kondrachov compactness gives compact resolvent for the shifted coercive Dirichlet form, so $\mathcal{E}_{\alpha, p, z}[w_{\mathrm{in}}] \ge z^2 \int_{-R}^R h|w_{\mathrm{in}}|^2\,dx$ holds on a finite-codimension subspace of $H_0^2(-R, R)$. On $\{|x| > R\}$, dropping the nonnegative derivative terms and using $h - 2\varepsilon \ge 1 - 3\varepsilon \ge (1 - 3\varepsilon)h$ yields
\[\mathcal{E}_{\alpha, p, z}[w_{\mathrm{out}}] \ge \int_{|x| > R} z^2\bigl(h - 2\varepsilon\bigr)|w_{\mathrm{out}}|^2\,dx \ge z^2(1 - 3\varepsilon)\int_{|x|>R} h|w_{\mathrm{out}}|^2\,dx.\]
Hence $\mathcal{E}_{\alpha, p, z}[w] \ge z^2(1 - 3\varepsilon)\|w\|_{L^2(h\,dx)}^2$ on a finite-codimension subspace of $H^2(\mathbb{R})$. By the min-max characterization of the essential spectrum bottom, $\inf\sigma_{\mathrm{ess}}(L_{\alpha, p, z}) \ge z^2(1 - 3\varepsilon)$; letting $\varepsilon \downarrow 0$ completes the proof.
\end{proof}
```

# Proof of Theorem 1.1: universal even trapping and dispersion bracket {#sec.even}

Recall that for $\alpha \in (0, 1)$ and $S \in (0, 1]$, we have $h(x) = 1 - \alpha S \in [1-\alpha, 1)$, so $h - D = h(1 - h)(1 + h) = \alpha S h(1 + h) > 0$ pointwise (verified algebraically in Lean 4 as `PlateGroove.h_sub_D_pos`).

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.even}]
By reflection invariance $x \mapsto -x$, $L_{\alpha, p, z}$ preserves the orthogonal splitting $H^2(\mathbb{R}) = H^2_{\mathrm{even}} \oplus H^2_{\mathrm{odd}}$, and the essential bottom of each sector is at least $z^2$ by Lemma~\ref{lem.ess}. To prove universal even trapping, fix an even cutoff $\chi \in C_c^\infty(\mathbb{R})$ with $0 \le \chi \le 1$, $\chi(t) = 1$ for $|t| \le 1$, and $\chi(t) = 0$ for $|t| \ge 2$, and set $w_\varepsilon(x) := \chi(\varepsilon x) \in H^2_{\mathrm{even}}(\mathbb{R})$ for $\varepsilon > 0$. Scaling gives
\[\frac{1}{z}\int_{\mathbb{R}} D|w_\varepsilon''|^2\,dx \le \frac{\varepsilon^3}{z}\|\chi''\|_2^2 \to 0, \qquad 2\int_{\mathbb{R}} D|w_\varepsilon'|^2\,dx \le 2\varepsilon\|\chi'\|_2^2 \to 0 \qquad (\varepsilon \downarrow 0).\]
Since $D'' \in L^1(\mathbb{R})$ and $\int_{\mathbb{R}} D''\,dx = [D']_{-\infty}^\infty = 0$, dominated convergence gives $\int_{\mathbb{R}} D''|w_\varepsilon|^2\,dx \to 0$, whereas $\int_{\mathbb{R}} (h - D)|w_\varepsilon|^2\,dx \to \int_{\mathbb{R}} (h - D)\,dx > 0$. Thus
\[\lim_{\varepsilon \downarrow 0} Q_{\alpha, p, z}[w_\varepsilon] = -z\int_{\mathbb{R}} (h - D)\,dx < 0,\]
so $Q_{\alpha, p, z}[w_\varepsilon] < 0$ for sufficiently small $\varepsilon > 0$. By the Rayleigh-Ritz principle, $\lambda_0(\alpha, p, z) \le \lambda_{0,\mathrm{even}}(\alpha, p, z) < z^2$.

For the lower dispersion bound, dropping the nonnegative terms $D|w''|^2 + 2zD|w'|^2 \ge 0$ in $\mathcal{E}_{\alpha, p, z}[w]$ and factoring $h(x) \ge 1 - \alpha$ yields
\[\mathcal{E}_{\alpha, p, z}[w] \ge \int_{\mathbb{R}} \left(z^2 h^2 + (p-1)z\frac{D''}{h}\right) h|w|^2\,dx \ge \Bigl(z^2(1-\alpha)^2 - |p-1|z\left\|\frac{D''}{h}\right\|_\infty\Bigr)\int_{\mathbb{R}} h|w|^2\,dx.\]
Note that $D''/h = 6(h')^2 + 3h h''$ is smooth and bounded on $\mathbb{R}$. Dividing by $z^2 \int_{\mathbb{R}} h|w|^2\,dx$ and minimizing over nonzero $w \in H^2(\mathbb{R})$ (and over $H^2_{\mathrm{even}}(\mathbb{R})$) gives the stated lower bound on $\lambda_0/z^2 \le \lambda_{0,\mathrm{even}}/z^2$.

For the high-wavenumber limit $z \to \infty$, choose a fixed nonzero even $\phi \in C_c^\infty(\mathbb{R})$ and set $\psi_z(x) := \phi(z^{1/4}x)$. Substituting $u = z^{1/4}x$ gives $\int_{\mathbb{R}} h|\psi_z|^2\,dx = z^{-1/4}(1-\alpha)\|\phi\|_2^2 + O(z^{-3/4})$, while
\[\int_{\mathbb{R}} D|\psi_z''|^2\,dx = O(z^{3/4}), \quad 2z\int_{\mathbb{R}} D|\psi_z'|^2\,dx = O(z^{5/4}), \quad (p-1)z\int_{\mathbb{R}} D''|\psi_z|^2\,dx = O(z^{3/4}),\]
and $\int_{\mathbb{R}} z^2 D|\psi_z|^2\,dx = z^2 \int_{\mathbb{R}} h(z^{-1/4}u)^2 h(z^{-1/4}u)|\phi(u)|^2 z^{-1/4}\,du = z^{7/4}(1-\alpha)^3\|\phi\|_2^2 + O(z^{5/4})$ since $h(x)^2 = (1-\alpha)^2 + O(x^2)$ near $x = 0$. Consequently,
\[\frac{\lambda_0(\alpha, p, z)}{z^2} \le \frac{\lambda_{0,\mathrm{even}}(\alpha, p, z)}{z^2} \le \frac{\mathcal{E}_{\alpha, p, z}[\psi_z]}{z^2 \int_{\mathbb{R}} h|\psi_z|^2\,dx} = (1 - \alpha)^2 + O(z^{-1/2}) \qquad (z \to \infty),\]
which combines with the lower bound to establish $\lim_{z\to\infty} \lambda_0/z^2 = \lim_{z\to\infty} \lambda_{0,\mathrm{even}}/z^2 = (1-\alpha)^2$.
\end{proof}
```

Table 1 illustrates the even-sector trapping and convergence to $(1 - \alpha)^2$ computed independently by second-order finite differences on $0 \le x \le 30$ ($N = 400$ intervals).

| $\alpha$ | $p$ | $z = 0.5$ | $z = 10.0$ | $z = 200.0$ | Limit $(1-\alpha)^2$ |
|:---:|:---:|---------:|----------:|-----------:|---------------------:|
| 0.10 | 0.0 | 0.987276 | 0.920300 | 0.844489 | 0.810000 |
| 0.10 | 0.7 | 0.990140 | 0.927545 | 0.845794 | 0.810000 |
| 0.10 | 1.3 | 0.991175 | 0.932955 | 0.846907 | 0.810000 |
| 0.30 | 0.0 | 0.881375 | 0.654055 | 0.533212 | 0.490000 |
| 0.30 | 0.7 | 0.948144 | 0.697982 | 0.537127 | 0.490000 |
| 0.30 | 1.3 | 0.965266 | 0.731932 | 0.540478 | 0.490000 |
| 0.50 | 0.0 | 0.639598 | 0.386679 | 0.284280 | 0.250000 |
| 0.50 | 0.7 | 0.891312 | 0.470196 | 0.289566 | 0.250000 |
| 0.50 | 1.3 | 0.944744 | 0.537950 | 0.294097 | 0.250000 |

: Normalized even ground-state eigenvalues $\lambda_{0,\mathrm{even}}(\alpha, p, z)/z^2$ across groove depth $\alpha$, Poisson parameter $p = 1 - \nu$, and $z = k^2$.

Notice in Table 1 that for each sampled groove depth $\alpha$ and Poisson parameter $p$, the normalized even level lies strictly below unity at $z = 0.5$ and decreases across the sampled $z$ values toward $(1 - \alpha)^2$.

# Proof of Theorem 1.2: odd-mode birth threshold and two-term cutoff law {#sec.odd}

In the odd sector $V_{\mathrm{odd}} \cong H^2(0, \infty) \cap H_0^1(0, \infty)$, the halved divided edge-subtracted form reads
$$Q_{\alpha, p, z}^+[w] = \frac{A[w]}{z} + C_p[w] - z M[w],$$
where $A[w] = \int_0^\infty D|w''|^2\,dx$, $M[w] = \int_0^\infty (h - D)|w|^2\,dx$, and $C_p[w] = \int_0^\infty (2D|w'|^2 + (p-1)D''|w|^2)\,dx$.

```{=latex}
\begin{lemma}[Variational birth threshold and strict positivity]\label{lem.threshold}
For every $\alpha \in (0, 1)$ and $p \in \mathbb{R}$, let $z_1(\alpha, p) := \inf_{w \in V_{\mathrm{odd}} \setminus \{0\}} z_*(w)$ with $z_*(w) = (C_p[w] + \sqrt{C_p[w]^2 + 4A[w]M[w]})/(2M[w])$. Then $z_1(\alpha, p) > 0$, and the odd sector possesses an eigenvalue strictly below $z^2$ if and only if $z > z_1(\alpha, p)$.
\end{lemma}
```

<!-- statement
id: lem-threshold
label: PROVED
-->

```{=latex}
\begin{proof}
For every nonzero $w \in V_{\mathrm{odd}}$, $A[w] > 0$ and $M[w] > 0$, so $z \mapsto Q_{\alpha, p, z}^+[w]$ is strictly decreasing on $(0, \infty)$ with $\lim_{z\downarrow 0} Q^+ = +\infty$ and $\lim_{z\to\infty} Q^+ = -\infty$. Its unique positive root is $z_*(w)$, with $Q_{\alpha, p, z}^+[w] < 0 \iff z > z_*(w)$ and $Q_{\alpha, p, z}^+[w] > 0 \iff 0 < z < z_*(w)$.

If $z > z_1(\alpha, p)$, there exists nonzero $w \in V_{\mathrm{odd}}$ with $z_*(w) < z$, hence $Q_{\alpha, p, z}^+[w] < 0$, so by Lemma~\ref{lem.ess} and min-max an odd eigenvalue lies strictly below $z^2$. Conversely, if an odd eigenvalue $\lambda < z^2$ exists with eigenfunction $w_1 \in V_{\mathrm{odd}} \setminus \{0\}$, then $Q_{\alpha, p, z}^+[w_1] = (\lambda - z^2)z^{-1}\int_0^\infty h|w_1|^2\,dx < 0$, forcing $z > z_*(w_1) \ge z_1(\alpha, p)$. Hence a subedge odd mode exists iff $z > z_1(\alpha, p)$.

To prove $z_1(\alpha, p) > 0$ for arbitrary $\alpha \in (0, 1)$ and $p \in \mathbb{R}$ without assuming sign definiteness of $2D|w'|^2 + (p-1)D''|w|^2$, observe that for any $w \in V_{\mathrm{odd}}$ and $x \ge 0$, $w' \in H^1(0, \infty)$ implies $|w'(x)|^2 = -2\int_x^\infty \Re(w'\overline{w''})\,dt \le 2\|w'\|_2\|w''\|_2$, so $\|w'\|_\infty^2 \le 2\|w'\|_2\|w''\|_2$. Because $w(0) = 0$, we also have $|w(x)| \le x\|w'\|_\infty$ and $|w(x)|^2 \le x\|w'\|_2^2$. Writing $C_p[w] = 2\|w'\|_2^2 + 2\int_0^\infty (D-1)|w'|^2\,dx + (p-1)\int_0^\infty D''|w|^2\,dx$, the two localized error integrals satisfy
\[\begin{aligned}
\left|2\int_0^\infty (D-1)|w'|^2\,dx\right| &\le 4\|1 - D\|_{L^1(0, \infty)}\|w'\|_2\|w''\|_2, \\
\left|(p-1)\int_0^\infty D''|w|^2\,dx\right| &\le 2|p-1|\,\|x^2 D''\|_{L^1(0, \infty)}\|w'\|_2\|w''\|_2.
\end{aligned}\]
Setting $K_{\alpha, p} := 4\|1-D\|_{L^1(0, \infty)} + 2|p-1|\|x^2 D''\|_{L^1(0, \infty)} < \infty$ and $M_1(\alpha) := \int_0^\infty x(h - D)\,dx < \infty$, Young's inequality gives $C_p[w] \ge \|w'\|_2^2 - \frac{1}{4}K_{\alpha, p}^2\|w''\|_2^2$ and $M[w] \le M_1(\alpha)\|w'\|_2^2$. Since $A[w] \ge (1-\alpha)^3\|w''\|_2^2$,
\[Q_{\alpha, p, z}^+[w] \ge \left(\frac{(1-\alpha)^3}{z} - \frac{K_{\alpha, p}^2}{4}\right)\|w''\|_2^2 + \bigl(1 - z M_1(\alpha)\bigr)\|w'\|_2^2.\]
Whenever $0 < z < \min\{4(1-\alpha)^3 / K_{\alpha, p}^2,\, 1/M_1(\alpha)\}$, we obtain $Q_{\alpha, p, z}^+[w] > 0$ for all nonzero $w \in V_{\mathrm{odd}}$, so $z_1(\alpha, p) \ge \min\{4(1-\alpha)^3/K_{\alpha, p}^2,\, 1/M_1(\alpha)\} > 0$.
\end{proof}
```

To obtain the two-term asymptotic expansion as $\alpha \downarrow 0$, we complete the square twice in the odd-sector form $Q_{\alpha, p, z}^+$.

```{=latex}
\begin{lemma}[Ground-state completion of squares and cleared residual cancellation]\label{lem.square}
Let $c(x)$ be any smooth positive bounded function on $[0, \infty)$, let $d \in \mathbb{R}$, and let $g(x) := T(x)(1 + d\alpha S(x))$ satisfy $1 + d\alpha S(x) > 0$ on $[0, \infty)$ ($S = \mathrm{sech}^2 x$, $T = \tanh x$). For every real smooth compactly supported $w \in C_c^\infty([0, \infty))$ with $w(0) = 0$, setting $u := w/g \in C_c^\infty([0, \infty))$ yields the exact identity
\[Q_{\alpha, p, z}^+[w] = \int_0^\infty \left[\frac{D}{z}\Bigl(w'' + z\Bigl(\frac{c}{D} - 1\Bigr)w\Bigr)^2 + 2c g^2 (u')^2 + R(x)w^2\right]dx,\]
where $R(x) := -2(c g')'/g + p D'' - c'' + z(2c - h - c^2/D)$. Moreover, choosing $c(x) = 1 - 2\alpha S(x)$ and $d = (24 - 18p)/20$, and writing $H(S) := c S(1 - 2d\alpha + 3d\alpha S)$, the cleared residual
\[\begin{aligned}
R_{\mathrm{cl}}(\alpha, p, z, S) &:= D(1 + d\alpha S) R(x) \\
&\phantom{:}= 4 S D H'(S) + (p D'' - c'')D(1 + d\alpha S) \\
&\qquad + z\bigl((2c - h)D - c^2\bigr)(1 + d\alpha S)
\end{aligned}\]
is a polynomial in $S$ divisible by $S$ (where $f'' = 4S^2(1-S)\partial_S^2 f + (4S - 6S^2)\partial_S f$ for any smooth function of $S$). At $z = 2/\alpha - (4 + 12p)/5$, every $\alpha^{-1}$, $\alpha^0$, and $\alpha^1$ term cancels identically for all $p$ and $S$:
\[R_{\mathrm{cl}}\!\left(\alpha, p, \frac{2}{\alpha} - \frac{4 + 12p}{5}, S\right) = \alpha^2 S^2 Q(\alpha, p, S),\]
where $Q(\alpha, p, S)$ is an explicit polynomial in $(\alpha, p, S)$.
\end{lemma}
```

<!-- statement
id: lem-square
label: PROVED
-->

```{=latex}
\begin{proof}
Expanding $\frac{D}{z}(w'' + z(c/D - 1)w)^2 = \frac{D}{z}(w'')^2 + 2(c-D)w''w + z(c^2/D - 2c + D)w^2$ and integrating $2(c-D)w''w$ by parts on $(0, \infty)$ gives zero boundary contribution at $x = 0$ (since $w(0) = 0$) and produces $-2(c-D)(w')^2 + (c'' - D'')w^2$. Expressing $Q_{\alpha, p, z}^+[w]$ in terms of this completed square flips the cross-term sign from $-2(c-D)(w')^2$ to $+2(c-D)(w')^2$, combining with $2D(w')^2 + (p-1)D'' w^2 - z(h-D)w^2$ to yield
\[\begin{aligned}
Q_{\alpha, p, z}^+[w] = \int_0^\infty \biggl[\frac{D}{z}\Bigl(w'' + z\Bigl(\frac{c}{D} - 1\Bigr)w\Bigr)^2 &+ 2c(w')^2 \\
&+ \Bigl(p D'' - c'' + z\Bigl(2c - h - \frac{c^2}{D}\Bigr)\Bigr)w^2\biggr]\,dx.
\end{aligned}\]
Because $g(0) = 0$ and $g'(0) = 1 + d\alpha \neq 0$, $u = w/g$ is smooth on $[0, \infty)$ with compact support, and $2c(w')^2 = 2c g^2(u')^2 + 2cgg'(u^2)' + 2c(g')^2 u^2$. Integrating $2cgg'(u^2)'$ by parts vanishes at $x = 0$ (since $g(0) = 0$) and leaves $-2(cg')'g u^2 = -2((cg')'/g)w^2$, establishing the square-completed form of $Q_{\alpha, p, z}^+[w]$.

Using $T' = S$ and $S' = -2ST$, we have $g' = S(1 - 2d\alpha + 3d\alpha S)$, so $cg' = H(S)$ and $(cg')' = -2 S T H'(S)$; dividing by $g = T(1 + d\alpha S)$ cancels $T$ cleanly and yields $-2(cg')'/g = 4 S H'(S)/(1 + d\alpha S)$. Multiplying by $D(1 + d\alpha S)$ gives $R_{\mathrm{cl}}(\alpha, p, z, S)$. Substituting $c = 1 - 2\alpha S$, $d = (24 - 18p)/20$, and $z = 2/\alpha - (4 + 12p)/5$ produces the exact polynomial identity $R_{\mathrm{cl}} = \alpha^2 S^2 Q(\alpha, p, S)$ (verified formally in Lean 4 and SymPy).
\end{proof}
```

We now assemble Theorem 1.2 by pairing the lower bound from Lemma~\ref{lem.square} with a tapered $T(x)$ upper test.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.odd}]
Lemma~\ref{lem.threshold} gives the exact variational birth threshold $z_1(\alpha, p) > 0$. Fix $p \in \mathbb{R}$ and restrict to small $\alpha > 0$ so that $c = 1 - 2\alpha S \ge 1 - 2\alpha > 0$ and $1 + d\alpha S > 0$.

For the lower bound, set $z = 2/\alpha - (4 + 12p)/5 - K\alpha$ with $K > 0$. Since $(2c - h)D - c^2 = -2\alpha S + \alpha^2 S^2(8 - 10\alpha S + 3\alpha^2 S^2)$, subtracting $K\alpha$ from $z$ adds $-K\alpha((2c-h)D - c^2)(1 + d\alpha S) = 2K\alpha^2 S + O_p(K\alpha^3 S^2)$ to $R_{\mathrm{cl}}$. By Lemma~\ref{lem.square}, at $K = 0$ the cleared residual equals $\alpha^2 S^2 Q(\alpha, p, S)$, which is bounded below on $S \in [0, 1]$ by $-C_0(p)\alpha^2 S$ for a constant $C_0(p) > 0$ uniform in small $\alpha$. Choosing $K = K_-(p) > C_0(p)/2$ therefore ensures $R_{\mathrm{cl}} \ge 0$ (hence $R(x) \ge 0$) on $[0, \infty)$ for all sufficiently small $\alpha > 0$. Since $C_c^\infty([0, \infty)) \cap \{w(0) = 0\}$ is dense in $V_{\mathrm{odd}}$ (by cutting off at infinity, reflecting oddly to $\mathbb{R}$, and convolving with an even mollifier), $Q_{\alpha, p, z}^+[w] \ge 0$ holds for all $w \in V_{\mathrm{odd}}$, giving $z_1(\alpha, p) \ge 2/\alpha - (4 + 12p)/5 - K_-(p)\alpha$.

For the matching upper bound, fix a smooth cutoff $\eta \in C_c^\infty([0, \infty))$ with $\eta(t) = 1$ on $[0, 1]$ and $\eta(t) = 0$ on $[2, \infty)$, and take $w_L(x) := T(x)\eta(x/L) \in V_{\mathrm{odd}}$. As $L \to \infty$, $w_L' \to T' = S$ and $w_L'' \to T'' = -2ST$ in $L^2(0, \infty)$ (the first-derivative cutoff error has $L^2$ norm $O(L^{-1/2})$, so its squared integral vanishes as $O(L^{-1})$, and the second-derivative error has $L^2$ norm $O(L^{-3/2})$ plus exponentially small tails), while $w_L \to T$ boundedly on $[0, \infty)$ against the $L^1$ weights $D''$ and $h - D$. Thus $z Q_{\alpha, p, z}^+[w_L] \to z Q_\infty(\alpha, p, z)$, where changing variable to $\tau = T(x) \in [0, 1]$ ($dx = d\tau/(1 - \tau^2)$, $S = 1 - \tau^2$) and integrating the $(1-p)$ part of $2zD(T')^2 + (p-1)z D'' T^2$ by parts gives
\[\begin{aligned}
z Q_\infty(\alpha, p, z) = \int_0^1 \Bigl(4 \tau^2 h^3 (1 - \tau^2) &+ 4(1-p)z \tau^2 h^3 \\
&+ 2p z h^3 (1 - \tau^2) - z^2 \alpha h(1+h)\tau^2\Bigr)\,d\tau,
\end{aligned}\]
with $h = 1 - \alpha(1 - \tau^2)$. Evaluating this exact polynomial integral in $\tau$ and substituting $z = 2/\alpha - (4 + 12p)/5 + K\alpha$ yields
\[z Q_\infty\!\left(\alpha, p, \frac{2}{\alpha} - \frac{4 + 12p}{5} + K\alpha\right) = \alpha\left(\frac{416p + 32}{175} - \frac{4}{3}K\right) + O(\alpha^2) \qquad (\alpha \downarrow 0).\]
Choosing $K = K_+(p) > (312p + 24)/175$ makes $z Q_\infty < 0$ for all sufficiently small $\alpha > 0$. Fixing $L$ sufficiently large then gives $Q_{\alpha, p, z}^+[w_L] < 0$, so $z_1(\alpha, p) < 2/\alpha - (4 + 12p)/5 + K_+(p)\alpha$. Together, the two bounds establish $k_1^2(\alpha, p) = 2/\alpha - (4 + 12p)/5 + O(\alpha)$.
\end{proof}
```

Table 2 compares independent second-order finite-difference calculations of $k_1^2(\alpha, p)$ on $0 \le x \le 30$ ($N = 600$ intervals, Neumann outer boundary condition) against the two-term asymptotic prediction $2/\alpha - (4 + 12p)/5$.

| $p$ | $\alpha$ | $k_1^2(\alpha, p)$ (FD) | $2/\alpha - (4+12p)/5$ | $(k_1^2 - \mathrm{asymp})/\alpha$ |
|:---:|:---:|----------------:|----------------------:|--------------------------:|
| 0.0 | 0.10 | 19.11406 | 19.20000 | -0.8594 |
| 0.0 | 0.05 | 39.15132 | 39.20000 | -0.9736 |
| 0.0 | 0.02 | 99.16616 | 99.20000 | -1.6918 |
| 0.0 | 0.01 | 199.15789$^*$ | 199.20000 | -4.2106 |
| 0.7 | 0.10 | 17.63609 | 17.52000 | +1.1609 |
| 0.7 | 0.05 | 37.57243 | 37.52000 | +1.0486 |
| 0.7 | 0.02 | 97.52686 | 97.52000 | +0.3429 |
| 0.7 | 0.01 | 197.49846$^*$ | 197.52000 | -2.1542 |
| 1.3 | 0.10 | 16.32827 | 16.08000 | +2.4827 |
| 1.3 | 0.05 | 36.19801 | 36.08000 | +2.3603 |
| 1.3 | 0.02 | 96.11316 | 96.08000 | +1.6580 |
| 1.3 | 0.01 | 196.07177$^*$ | 196.08000 | -0.8229 |

: Comparison of finite-difference odd-mode cutoffs $k_1^2(\alpha, p)$ on $0 \le x \le 30$ ($N = 600$) against the two-term law $2/\alpha - (4 + 12p)/5$.

*Note:* Entries marked with $*$ at $\alpha = 0.01$ reflect second-order mesh discretization sensitivity on $0 \le x \le 30$ (separately fixing $L = 30$ while doubling to $N = 1200$ at $p = 0$ moves $199.15789$ to $199.18313$, whereas fixing the step $h_x = 0.05$ and extending the domain from $L = 30$ to $L = 45$ preserves $199.15789$); Theorem 1.3 certifies $198.9 < k_1^2(1/100, 0) < 199.3$ on the full half-line $(0, \infty)$.

# Proof of Theorem 1.3: certified scalar bracket {#sec.bracket}

We now specialize to the scalar squared pencil ($p = 0$) at $\alpha = 1/100$, where $c = 1 - S/50 > 0$, $d = 24/20 = 6/5$, and $1 + d\alpha S = 1 + 3S/250 > 0$ on $S \in [0, 1]$.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.bracket}]
For the lower bound, set $z = 1989/10 = 198.9$. Exact rational expansion of the cleared residual $R_{\mathrm{cl}}(1/100, 0, 1989/10, S) = S P(S)$ (verified in Lean 4 and by exact rational convolution) yields the degree-five polynomial
\[\begin{aligned}
P(S) &= \frac{3}{500} + \frac{583}{125000}S - \frac{233709}{25000000}S^2 \\
&\qquad + \frac{56871}{200000000}S^3 - \frac{741299}{250000000000}S^4 + \frac{63}{6250000000}S^5.
\end{aligned}\]
For every $S \in [0, 1]$, we have $S \ge S^2$, $S^3 \ge 0$, $S^5 \ge 0$, $S^4 \le 1$, and $S^2 \le 1$. Because $c_1 = 583/125000 > 0$, $c_3 > 0$, $c_5 > 0$, $c_4 = -741299/250000000000 < 0$, and $c_1 + c_2 = -117109/25000000 < 0$, it follows that
\[\begin{aligned}
P(S) &\ge \frac{3}{500} + \left(\frac{583}{125000} - \frac{233709}{25000000}\right) S^2 - \frac{741299}{250000000000} \\
&\ge \frac{3}{500} + \frac{583}{125000} - \frac{233709}{25000000} - \frac{741299}{250000000000} = \frac{328168701}{250000000000} > 0,
\end{aligned}\]
certified formally in Lean 4 and independently confirmed across 1,000 directed-rounding binary64 subintervals covering $\lbrack 0, 1 \rbrack$. By Lemma~\ref{lem.square} and density of $C_c^\infty(\lbrack 0, \infty)) \cap \{w(0) = 0\}$ in $V_{\mathrm{odd}}$, this already gives $Q_{1/100, 0, z_0}^+[w] \ge (328168701/253000000000)\int_0^\infty S |w|^2\,dx > 0$ for every nonzero $w \in V_{\mathrm{odd}}$ (so $z_*(w) > z_0$ pointwise). To promote $z_1(1/100, 0) \ge z_0$ to a strict lower bound above $z_0 = 198.9$, note that $B(t) := (2c - h)D - c^2 = -2t + 8t^2 - 10t^3 + 3t^4$ with $t = \alpha S \in [0, 1/100]$ satisfies $0 \le -B(t) = t(2 - t(8 - 10t + 3t^2)) \le 2t = \frac{1}{50}S$. Since $R_{\mathrm{cl}}$ is affine in $z$ with coefficient $B(\alpha S)(1 + \frac{3}{250}S) \ge -\frac{253}{12500}S$, shifting $z$ from $z_0$ to $z_0' := z_0 + \frac{1}{20} = \frac{3979}{20} = 198.95$ yields, for all $S \in [0, 1]$,
\[\frac{R_{\mathrm{cl}}(1/100, 0, 198.95, S)}{S} \ge \frac{328168701}{250000000000} - \frac{253}{250000} = \frac{75168701}{250000000000} > 0.\]
Applying Lemma~\ref{lem.square} and density at $z_0' = 198.95$ therefore forces $Q_{1/100, 0, 198.95}^+[w] \ge 0$ for all $w \in V_{\mathrm{odd}}$, proving $k_1^2(1/100, 0) = z_1(1/100, 0) \ge 198.95 > 198.9$.

For the upper bound, set $z = 1993/10 = 199.3$. In the upper-test limit of Theorem~\ref{thm.odd} at $p = 0$, with $h(\tau) = 1 - \frac{1}{100}(1 - \tau^2)$, the integrand $I_{1993/10}(\tau) := \tau^2(4 h^3(1 - \tau^2) + 4 z h^3 - z^2 \alpha h(1 + h))$ expands to
\[I_{1993/10}(\tau) = -\frac{512981469}{100000000} \tau^2 + \frac{391989079}{50000000} \tau^4 + \frac{8062391}{100000000} \tau^6 - \frac{967}{2500000} \tau^8 - \frac{1}{250000} \tau^{10}\]
as verified in Lean 4. Integrating termwise via $\int_0^1 \tau^j\,d\tau = 1/(j+1)$ gives
\[\int_0^1 I_{1993/10}(\tau)\,d\tau = -\frac{353288027}{2707031250} < 0\]
(confirmed in Lean 4 and by exact rational and interval evaluation). Choosing $L$ sufficiently large in the tapered test $w_L(x) = T(x)\eta(x/L) \in V_{\mathrm{odd}}$ yields $Q_{1/100, 0, 1993/10}^+[w_L] < 0$, proving $k_1^2(1/100, 0) < 1993/10$.
\end{proof}
```

Table 3 collects the exact rational certificates for Theorem 1.3.

| Component | $z$ | Exact rational quantity | Decimal value |
|:--------------------------|--------:|-----------------------:|----------------:|
| Lower $P(S)$ coeff $c_0$ | $1989/10$ | $3/500$ | $+0.006000000000$ |
| Lower $P(S)$ coeff $c_1$ | $1989/10$ | $583/125000$ | $+0.004664000000$ |
| Lower $P(S)$ coeff $c_2$ | $1989/10$ | $-233709/25000000$ | $-0.009348360000$ |
| Lower $P(S)$ coeff $c_3$ | $1989/10$ | $56871/200000000$ | $+0.000284355000$ |
| Lower $P(S)$ coeff $c_4$ | $1989/10$ | $-741299/250000000000$ | $-0.000002965196$ |
| Lower $P(S)$ coeff $c_5$ | $1989/10$ | $63/6250000000$ | $+0.000000010080$ |
| Lower floor ($0 \le S \le 1$) | $1989/10$ | $328168701/250000000000$ | $+0.001312674804$ |
| Shifted lower floor ($0 \le S \le 1$) | $3979/20$ | $75168701/250000000000$ | $+0.000300674804$ |
| Upper integral ($0 \le \tau \le 1$) | $1993/10$ | $-353288027/2707031250$ | $-0.130507553986$ |

: Exact rational certificates for the scalar squared pencil ($p = 0$) at $\alpha = 1/100$.

Figure 2 displays the positive lower polynomial $P(S)$ alongside the sign change of the tapered upper-test integrand across $\lbrack 198.9, 199.3 \rbrack$.

![Certified rational bracket $198.9 < k_1^2(1/100, 0) < 199.3$ for the scalar model ($p = 0, \alpha = 1/100$). Panel (a) plots the cleared lower polynomial $10^3 P(S)$ on $S = \mathrm{sech}^2 x \in (0, 1\rbrack$ at $z = 198.9$ strictly above the certified rational floor $328168701/250000000000$ (dashed amber line). Panel (b) compares the tapered upper-test integrand $I_z(\tau)$ on $\tau = \tanh x \in \lbrack 0, 1)$ at $z = 199.3$ (solid red curve, exact integral $-353288027/2707031250 < 0$) against $z = 198.9$ (dashed blue curve, exact integral $+153925751/386718750 > 0$).](figures/fig2_certified_bracket.pdf)

<!-- audio-description
Two-panel figure for the scalar model at p = 0 and alpha = 0.01. Panel (a) plots 10^3 P(S) against S in [0, 1] as a solid blue curve with translucent teal fill above the dashed amber certified floor line near 1.313, staying strictly positive everywhere above zero. Panel (b) plots the upper-test integrand I_z(tau) against tau in [0, 1] for z = 199.3 (solid red curve with negative red-shaded dip giving integral -0.1305) and z = 198.9 (dashed blue curve giving integral +0.3980).
-->

Together, the certified rational polynomial floor at $z = 198.9$ (extended by exact affine shift to $z = 198.95$) and the negative moment integral at $z = 199.3$ enclose the scalar birth threshold within an interval of width $0.4$.

# Concluding remarks {#sec.concluding}

We have established universal even trapping and the two-term odd-mode cutoff structure for the fourth-order Kirchhoff-Love elastic plate waveguide with smooth groove $h(x) = 1 - \alpha \mathrm{sech}^2 x$. Even flexural modes exist below the continuum edge $\lambda_{\mathrm{ess}} = z^2$ for every groove depth $\alpha \in (0, 1)$, physical Poisson parameter $p = 1 - \nu$ (as well as $p = 0$), and longitudinal wavenumber $k > 0$, with normalized even ground level converging to $(1-\alpha)^2$ as $z \to \infty$. Odd flexural modes instead exhibit a strictly positive birth threshold $k_1^2(\alpha, p) > 0$ governed in the shallow-groove limit $\alpha \downarrow 0$ by the two-term law $k_1^2(\alpha, p) = 2/\alpha - (4 + 12p)/5 + O(\alpha)$, where the Poisson correction $-12p/5$ originates from the curvature potential $p z D'' |w|^2$ produced upon integrating the Kirchhoff-Love mixed bending term by parts.

Two scope boundaries apply to these results. First, Theorems 1.1 and 1.2 govern linear monochromatic modes $w(x)e^{iky}$ of the infinite isotropic Kirchhoff-Love plate with groove $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($0 < \alpha < 1$), focusing on the even ground state and first odd cutoff; higher trapped eigenvalues, multiplicities, embedded modes above $z^2$, Mindlin-Reissner shear corrections, discontinuous step grooves, and nonlinear plate dynamics lie outside the present formulation. Second, the explicit rational bracket $198.9 < k_1^2(1/100, 0) < 199.3$ in Theorem 1.3 is proved specifically for the scalar squared pencil ($p = 0$) at $\alpha = 1/100$, and is not transferred to physical Poisson parameters $p = 1 - \nu \in (1/2, 2)$ where the $O(1)$ intercept shifts by $-12p/5$.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/kirchhoff-love-plate-groove-cutoff-law (DOI: 10.5281/zenodo.25822610).

Verification rests on a standalone Lean 4 formalization (`lean/`), a zero-`libm` C99 interval certifier (`code/plate_groove_cert.c`), and a pure-Python verification suite (`code/verify_plate_groove.py`, SymPy/`Fraction`/`mpmath`/NumPy, no SciPy).

In `lean/`, `PlateGroove.lean` (with statement-audit boundary `Challenge.lean` checked via `AxiomsCheck.lean`, `leanchecker`, and `lean-challenge-check`, where `Challenge.lean` holds intentional statement-only `sorry` placeholders) proves all six algebraic, divisibility, polynomial-positivity, moment-evaluation, and mass-defect theorems in pure Lean 4.36.0 (`Init`/`Std` only) with zero `sorry` in `PlateGroove.lean`, zero `native_decide`, and standard axioms `[propext, Classical.choice, Quot.sound]` only.

The C99 certifier `code/plate_groove_cert.c` builds with zero `libm` linkage under strict IEEE-754 flags:
```bash
gcc -std=c99 -Wall -Wextra -Werror -ffp-contract=off -mno-fma \
    -frounding-math -fno-fast-math -mno-80387 -fno-builtin
```
Disassembly (`objdump -d`) and `nm -u` verify zero FMA, hardware `sqrtsd`, x87 ops, or external math calls. Binary64 interval bounds are computed under MXCSR upward rounding (restoring MXCSR before output formatting) and printed in `%a` hex, while the 1,000-slab cover checks positive lower bounds on $[0, 1]$ at $z = 1989/10$ and $3979/20$ alongside the exact rational floors. Output is byte-identical across `-O0`, `-O2`, and `-O1 -fsanitize=undefined` (GCC 13.3) and across `-O0` and `-O2` (Clang 18.1), archived under `results/`. The self-test accepts the control and rejects all five single-mutation sabotage mutants (shifted `z_lo`, shifted `z_hi`, zeroed $c_0$, $p = 7/10$, bad MXCSR). To reproduce all checks:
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

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Dmitri Gridin, Richard V. Craster, Alexander T. I. Adamou, and Julia Postnova, whose trapped-mode formulations for curved and topographically varying elastic plates in *Trapped modes in curved elastic plates* [GCA05] and *Trapped modes in topographically varying elastic waveguides* [PC07] led us to investigate the sharp odd-mode shallow-groove cutoff law here.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, Lean formalization, checks, figures, literature search and drafting.

# References {#sec.refs .unnumbered}

**[CNBP25]** G. Carta, M. Nieves, M. Brun, and V. Pagneux, *Edge resonance in discrete elastic waveguides and its convergence to isotropic continuous media*, Int. J. Eng. Sci. (2025), doi:10.1016/j.ijengsci.2025.104307.

**[GCA05]** D. Gridin, R. V. Craster, and A. T. I. Adamou, *Trapped modes in curved elastic plates*, Proc. R. Soc. A **461** (2005), 1181-1197, doi:10.1098/rspa.2004.1431 (Correction: Proc. R. Soc. A **461** (2005), 4057-4061, doi:10.1098/rspa.2005.2000).

**[Kry19]** V. V. Krylov, *Localised flexural waves in wedges of power-law profile and their relationship with acoustic black holes*, arXiv:1907.05522 (2019).

**[PC07]** J. Postnova and R. V. Craster, *Trapped modes in topographically varying elastic waveguides*, Wave Motion **44** (2007), 205-221, doi:10.1016/j.wavemoti.2006.10.002.
