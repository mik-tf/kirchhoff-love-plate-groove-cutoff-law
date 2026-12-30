# Lean 4 Formalization (`PlateGroove`)

Standalone Lean 4 (`v4.36.0`) formalization with zero external package dependencies (`Init` / `Std` only, zero `sorry`, zero `native_decide`, standard axioms only).

## Theorems Formalized

1. `PlateGroove.cleared_residual_identity`: Exact symbolic cancellation of the $\alpha^{-1}$, $\alpha^0$, and $\alpha^1$ terms and $S^2$ divisibility of the cleared ground-state completion-of-squares residual at $d = (24 - 18p)/20$ and $z = 2/\alpha - (4 + 12p)/5$ for general Poisson parameter $p$.
2. `PlateGroove.lower_poly_eq`: Exact rational coefficient identity for $P(S)$ at $p = 0, \alpha = 1/100, z = 1989/10$.
3. `PlateGroove.lower_poly_pos`: Certified global lower bound $P(S) \ge 328168701/250000000000 > 0$ on $S \in [0, 1]$.
4. `PlateGroove.upper_integrand_eq`: Exact polynomial expansion of the tapered $\tanh x$ upper test integrand at $p = 0, \alpha = 1/100, z = 1993/10$.
5. `PlateGroove.upper_moment_neg`: Exact rational moment evaluation $\int_0^1 \cdots\,dy = -353288027/2707031250 < 0$.
6. `PlateGroove.h_sub_D_pos`: Positivity of the mass-defect weight $h - h^3 > 0$ for $\alpha \in (0, 1)$ and $S \in (0, 1]$.

## Verification

```bash
lake build
lake env lean AxiomsCheck.lean
lake env leanchecker PlateGroove
```
