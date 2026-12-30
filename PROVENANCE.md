# Provenance

Author model family: Gemini (Google)
Referee model families: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | `e1bb03a243299e0623ad8b9cc375af17dd2efd86` | Initial formulation, Lean 4 formalization, zero-libm C99 interval certifier, pure-Python verification, manuscript, and companion intro |
| 2026-12-30 | `c0a4a73fe86cbe419031a437c5bdf44626ed15ad` | Applied R1 referee fixes: longitudinal wavenumber phrasing, strict affine shift z = 198.95, corrected B(t) expansion, Table 1/2 reconciliation, Clang C99 parity, and lean_run metadata |
| 2026-12-30 | `02f20e78e4aa2bf1100c0a0cfe031e6c534b0288` | Applied R2 referee fixes: Weyl packet support and 1-3eps exterior bound, C99 shifted 198.95 certifier, SymPy real_roots uniform floor check, narrowed literature disclosure |
| 2026-12-30 | `ab8064f7ea96630951dc00e98f8c08db4790cfa1` | Applied R3 fixes: synced Clang 18.1.3 audit log and replay hardening, Table 2 full-row verification, intro wide-test fix, dated ChatGPT priority audit, and [GCA05] attribution refinement |

## Authorship

- Idea and mathematical direction: Michaël Perreault (ORCID 0009-0003-0017-7658).
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, and `Qwen (Alibaba)`), checked by independent cross-family referees.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Bending form integration by parts and odd-sector natural BC `w''(0) = 0` (Section 2) | new | Sobolev `H^2` / `H^4` boundary trace and integration by parts outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Self-adjointness, Weyl sequence, and finite-codimension exterior form bracketing for `sigma_ess = [z^2, inf)` (Lemma 2.1) | new | Rellich-Kondrachov compactness and Glazman/min-max characterization outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Universal even trapping via wide cutoff `chi(eps*x)` and `z^{-1/4}` dispersion limit `(1 - alpha)^2` (Theorem 1.1) | new | Dominated convergence and scaled `C_c^inf` Rayleigh quotient outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Variational birth threshold `z_1(alpha, p) > 0` via half-line `L^inf` / `L^2` Sobolev inequalities (Lemma 4.1) | new | Unbounded `H^2(0, inf)` Sobolev interpolation and Young bounds outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Two-step completion of squares and density of `C_c^inf([0, inf))` with `w(0) = 0` in `V_odd` (Lemma 4.2, Theorem 1.2) | new | Analytic integration by parts and smooth mollification density outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |
| Tapered `tanh(x)` cutoff limit `L -> inf` for the general-`p` upper bound `k_1^2 <= 2/alpha - (4+12p)/5 + K_+(p)*alpha` (Theorem 1.2) | new | Dominated convergence and `tau = tanh(x)` integral substitution outside Mathlib | ChatGPT (OpenAI), Grok (xAI) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited on 2026-12-30: `GCA05` (`doi:10.1098/rspa.2004.1431`, open Section 2 eqs. (2.1)-(2.2); correction `doi:10.1098/rspa.2005.2000` abstract), `PC07` (`doi:10.1016/j.wavemoti.2006.10.002` abstract and asymptotic reduction summary), `Kry19` (`arXiv:1907.05522` full PDF, 732 extracted lines), and `CNBP25` (`doi:10.1016/j.ijengsci.2025.104307` abstract).
- Coverage by reviewer family: `ChatGPT (OpenAI)` inspected proof bodies and intermediate estimates of the open-access adjacent literature (`Kry19` full arXiv text including geometrical-acoustics wedge dispersion and zero-velocity threshold equations, and `GCA05` Section 2 curved constant-thickness two-potential equations (2.1)-(2.2)), alongside public abstracts of paywalled `PC07` and `CNBP25` (dated priority audit 2026-12-30). Separately, `Grok (xAI)` checked the public abstracts of `GCA05` and `PC07` during Round 1/2 refereeing without accessing paywalled full texts. Automated OpenAlex queries returned HTTP 429, and paywalled full texts of `PC07`, `CNBP25`, and `rspa.2005.2000` could not be retrieved. Within all audited open proof bodies, intermediate estimates, abstracts, and targeted arXiv/Crossref/Zenodo/GitHub/Hexagon/Zulip searches, no prior proof establishes `k_1^2(alpha, p) = 2/alpha - (4 + 12p)/5 + O(alpha)` or certifies a rational bracket for the `sech^2 x` Kirchhoff-Love plate groove.
- Verdict: CLEAR (for audited open-access proof bodies, intermediate estimates, and abstracts; paywalled full texts and unsearched databases disclosed)
