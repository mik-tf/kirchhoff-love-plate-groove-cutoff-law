---
title: "How a Shallow Groove Traps Bending Waves in an Elastic Plate"
author: "Michaël Perreault"
description: "A plain-language companion to universal even flexural trapping, the Poisson-dependent two-term odd cutoff law, and the certified rational scalar bracket for a grooved Kirchhoff-Love elastic plate waveguide."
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
header_title: "Shallow grooves in elastic plates"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** If you machine a slight groove down the middle of an elastic metal or glass plate, bending waves traveling along the groove slow down where the plate is thinner and can stay trapped near the groove instead of spreading away across the plate. Surprisingly, symmetric waves trap at every wavelength, whereas antisymmetric waves cannot trap at all until the wavelength along the groove is short enough, with a critical cutoff governed by both the groove depth and the plate's Poisson ratio. It accompanies the research paper *Universal even trapping, two-term odd-mode cutoff law with Poisson dependence, and certified shallow-groove bracket for the fourth-order Kirchhoff-Love elastic plate waveguide*.

**Keywords.** Kirchhoff-Love plate, elastic waveguide, trapped modes, Poisson ratio, odd-mode cutoff, Lean 4.

**MSC 2020.** 35P15, 35P20, 74K20, 74J05.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822610](https://doi.org/10.5281/zenodo.25822610). Preprint. CC BY 4.0.*

# Even versus odd waves along a plate groove {#sec.intro}

In a uniform thin elastic plate governed by the fourth-order Kirchhoff-Love equation, flexural waves with longitudinal wavenumber $k > 0$ along the $y$-axis cannot travel below the squared-frequency continuum edge $\lambda_{\mathrm{ess}} = k^4$. When the plate thickness tapers smoothly across a groove according to $h(x) = 1 - \alpha \mathrm{sech}^2 x$ ($0 < \alpha < 1$), the local flexural rigidity $D(x) = h(x)^3$ drops faster than the inertia $h(x)$. Related elastic-waveguide localization mechanisms in curved constant-thickness plates and topographically varying plane-strain waveguides were studied by Gridin, Craster, and Adamou [GCA05] and Postnova and Craster [PC07], respectively.

By reflection symmetry $x \mapsto -x$, guided bending modes separate cleanly into even modes (symmetric across the groove centerline) and odd modes (antisymmetric, vanishing at $x = 0$). In the even sector, taking a wide flat trial profile keeps transverse derivative costs vanishingly small and cancels the integrated curvature potential ($\int_{\mathbb{R}} D''\,dx = 0$), leaving the divided form relative to the squared-frequency continuum edge strictly negative ($-z\int_{\mathbb{R}}(h - D)\,dx < 0$) and guaranteeing at least one even trapped wave for every groove depth $\alpha \in (0, 1)$, physical Poisson ratio $\nu \in (-1, 1/2)$, and longitudinal wavenumber $k > 0$.

# Why the odd cutoff depends on Poisson's ratio {#sec.poisson}

For an antisymmetric mode ($w(0) = 0$), the center node forces spatial variation away from the origin, costing bending energy even at small longitudinal wavenumbers. Consequently, an odd trapped wave exists if and only if $z = k^2$ exceeds a strictly positive birth threshold $k_1^2(\alpha, p)$, where $p = 1 - \nu$ is the material Poisson parameter ($p = 0$ recovers the simplified scalar squared operator).

Integrating the mixed bending curvature term $-2\nu z D \Re(w''\bar{w})$ by parts transfers Poisson dependence into a sign-changing curvature potential $p z D''(x) |w|^2$ (relative to the scalar square $p = 0$) concentrated inside the groove. Completing the square around the shallow-groove profile $c = 1 - 2\alpha \mathrm{sech}^2 x$ and factoring out the trial mode $g = \tanh x\,(1 + d\alpha \mathrm{sech}^2 x)$ with $d = (24 - 18p)/20$ cancels the residual to order $\alpha^2$ and pins down the exact two-term cutoff law as $\alpha \downarrow 0$:
$$k_1^2(\alpha, p) = \frac{2}{\alpha} - \frac{4 + 12p}{5} + O(\alpha).$$
The Poisson parameter enters directly into the $O(1)$ intercept: for fixed distinct $p$ at sufficiently shallow grooves, larger $p$ (lower $\nu$) gives a lower intercept $-(4 + 12p)/5$ and hence a smaller critical wavenumber $k_1(\alpha, p)$.

![Groove geometry and Poisson-dependent odd-mode cutoff shift. Panel (a) displays the smoothly grooved plate cross section $\pm h(x)/2$ for $\alpha = 0.30$ (teal fill) against the uniform reference thickness $h = 1$ (dashed gray). Panel (b) plots $k_1^2(\alpha, p) - 2/\alpha$ versus $\alpha$ for the scalar pencil ($p = 0$, blue) and two physical Poisson ratios ($\nu = 0.3$ at $p = 0.7$, teal; $\nu = -0.3$ at $p = 1.3$, red), approaching the exact two-term intercepts $-(4 + 12p)/5$ (stars), together with the certified scalar bracket $\lbrack 198.9, 199.3 \rbrack - 200$ (amber bar) at $\alpha = 0.01$.](figures/fig1_plate_groove_intro.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows a symmetric cross section of a thin elastic plate between -0.5 and +0.5 that smoothly thins to +/-0.35 near x = 0 in a sech^2 groove, with teal shading inside the plate and an arrow noting that flexural rigidity D = h^3 drops in the groove. Panel (b) plots k_1^2 - 2/alpha versus groove depth alpha from 0 to 0.10 for three values of p: p = 0.0 (blue circles near -0.80), p = 0.7 (teal squares near -2.48), and p = 1.3 (red triangles near -3.92), each approaching a star on the y-axis at -(4+12p)/5, with a vertical amber bracket bar at alpha = 0.01 spanning [-1.1, -0.7] around the blue curve.
-->

Figure 1 illustrates both the physical mechanism in the groove and the downward shift of the odd-mode cutoff as the Poisson parameter $p$ increases.

# A certified rational bracket at 1% groove depth {#sec.bracket}

At a shallow $1\%$ groove ($\alpha = 1/100$) in the scalar model ($p = 0$), the two-term formula predicts $k_1^2 \approx 200 - 4/5 = 199.2$. Figure 1(b) illustrates how exact rational polynomial bounds lock down the true threshold without relying on floating-point differential equation solvers: at $z = 1989/10 = 198.9$, the cleared fifth-degree completion-of-squares polynomial remains strictly positive across $[0, 1]$ with minimum at least $328168701/250000000000$ (extending by affine comparison to nonnegativity at $z = 198.95$, hence $z_1 \ge 198.95 > 198.9$), while at $z = 1993/10 = 199.3$, the tapered $\tanh x$ trial integral evaluates to $-353288027/2707031250 < 0$. Together they establish $198.9 < k_1^2(1/100, 0) < 199.3$ (less than $0.101\%$ width in $k$), with the algebraic identities and rational polynomial bounds verified in Lean 4 and zero-`libm` C99 interval arithmetic. Notice that the scalar bracket applies strictly to $p = 0$, whereas physical plates with Poisson ratio $\nu \in (-1, 1/2)$ carry the $-12p/5$ shift shown in Figure 1(b).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Dmitri Gridin, Richard V. Craster, Alexander T. I. Adamou, and Julia Postnova, whose trapped-mode formulations for curved and topographically varying elastic plates in *Trapped modes in curved elastic plates* [GCA05] and *Trapped modes in topographically varying elastic waveguides* [PC07] led us to the sharp odd-mode cutoff law on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full proofs, Lean 4 formalization, zero-`libm` C99 interval certifier, and pure-Python spectral verification are presented in the accompanying research paper *Universal even trapping, two-term odd-mode cutoff law with Poisson dependence, and certified shallow-groove bracket for the fourth-order Kirchhoff-Love elastic plate waveguide*.

# References {#sec.refs .unnumbered}

**[GCA05]** D. Gridin, R. V. Craster, and A. T. I. Adamou, *Trapped modes in curved elastic plates*, Proc. R. Soc. A **461** (2005), 1181-1197, doi:10.1098/rspa.2004.1431 (Correction: Proc. R. Soc. A **461** (2005), 4057-4061, doi:10.1098/rspa.2005.2000).

**[PC07]** J. Postnova and R. V. Craster, *Trapped modes in topographically varying elastic waveguides*, Wave Motion **44** (2007), 205-221, doi:10.1016/j.wavemoti.2006.10.002.
