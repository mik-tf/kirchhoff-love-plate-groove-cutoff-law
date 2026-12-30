#!/usr/bin/env python3
"""Independent pure-Python (SymPy + Fractions + mpmath + NumPy, NO scipy)
verification script for the Kirchhoff-Love grooved elastic plate waveguide.

Verifies:
1. Exact symbolic completion-of-squares and O(alpha^2 S^2) cancellation for
   general Poisson parameter p = 1 - nu (and scalar pencil p = 0).
2. Exact symbolic general-p tapered tanh upper test integral and O(alpha^2) slope.
3. Exact Fraction and 50-digit mpmath certificates for Theorem 3 at
   p = 0, alpha = 1/100 (lower bracket z = 198.9, upper bracket z = 199.3).
4. Pure-NumPy (numpy.linalg.eigvalsh + bisection, no scipy) numerical
   verification of:
   - Theorem 1: Universal even trapped mode and dispersion bracket as z -> inf.
   - Theorem 2: Odd-mode cutoff law k_1^2(alpha, p) = 2/alpha - (4 + 12p)/5 + O(alpha)
     across p in {0.0, 0.7, 1.3} and alpha in {0.10, 0.05, 0.02, 0.01}.
5. Saves results/verified_data.json for publication figures.
"""
from fractions import Fraction
import json
from pathlib import Path
import mpmath as mp
import numpy as np
import sympy as sp


def bisect_root(fn, lo, hi, tol=1e-9, max_iter=80):
    flo = fn(lo)
    fhi = fn(hi)
    if flo * fhi > 0:
        raise ValueError(f"Root not bracketed on [{lo}, {hi}]: f(lo)={flo}, f(hi)={fhi}")
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        if hi - lo < tol:
            return mid
        fmid = fn(mid)
        if fmid == 0.0:
            return mid
        if flo * fmid <= 0.0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)


def verify_symbolic():
    print("=== 1. Symbolic Verification (SymPy) ===")
    S, a, p, z, d, y, K = sp.symbols("S a p z d y K")
    h = 1 - a * S
    D = h ** 3
    c = 1 - 2 * a * S
    H = c * S * (1 - 2 * d * a + 3 * d * a * S)

    def d2_spatial(expr):
        return 4 * S ** 2 * (1 - S) * sp.diff(expr, S, 2) + (4 * S - 6 * S ** 2) * sp.diff(expr, S)

    res_cl = sp.expand(
        4 * S * D * sp.diff(H, S)
        + (p * d2_spatial(D) - d2_spatial(c)) * D * (1 + d * a * S)
        + z * ((2 * c - h) * D - c ** 2) * (1 + d * a * S)
    )
    assert sp.expand(res_cl.subs(S, 0)) == 0, "Cleared residual must vanish at S=0"
    P_sym = sp.expand(res_cl / S)
    deg_S = sp.Poly(P_sym, S).degree()
    print(f"  Cleared residual divisible by S: PASS (P degree in S = {deg_S})")

    d_val = (24 - 18 * p) / sp.Integer(20)
    z_two = 2 / a - (4 + 12 * p) / sp.Integer(5)
    res_two = sp.expand(res_cl.subs({d: d_val, z: z_two}))
    Q_exp = sp.expand(res_two / (a ** 2 * S ** 2))
    assert sp.expand(res_two - a ** 2 * S ** 2 * Q_exp) == 0
    # Verify Q_exp is a polynomial in (a, p, S) with no negative powers of a or S
    Q_poly = sp.Poly(Q_exp, a, p, S)
    assert Q_poly.is_Poly
    print("  General-p exact O(a^2 S^2) cancellation at d=(24-18p)/20, z=2/a-(4+12p)/5: PASS")

    # Verify Lean Qpoly expression matches Q_exp / S? Wait: in Lean, clearedResidual = a^2 * S^2 * Qpoly
    # Check Q_exp evaluated at S=0:
    q_s0 = sp.expand(Q_exp.subs(S, 0).subs(a, 0))
    assert q_s0 == sp.Rational(162, 25) * p ** 2 - sp.Rational(72, 25) * p + sp.Rational(1208, 25)
    print(f"  Leading a^2 S^2 coefficient at (a=0, S=0): {q_s0}")

    # Verify shift z = z_two - K*a adds positive O(a^2 S) slack
    res_shift = sp.expand(res_cl.subs({d: d_val, z: z_two - K * a}))
    coeff_a2_S1 = sp.expand(sp.Poly(sp.expand(res_shift / a ** 2), a).coeff_monomial(a ** 0) / S).subs(S, 0)
    assert coeff_a2_S1 == 2 * K
    print(f"  Shifted residual O(a^2 S) coefficient at S=0: {coeff_a2_S1} (PASS)")

    # Verify B(alpha*S) = (2c-h)*D - c^2 full expansion and bound at alpha = 1/100
    B_sym = sp.expand((2 * c - h) * D - c ** 2)
    B_expected = -2 * a * S + (a ** 2) * (S ** 2) * (8 - 10 * a * S + 3 * (a ** 2) * (S ** 2))
    assert sp.expand(B_sym - B_expected) == 0, f"B expansion mismatch: {B_sym}"
    print("  (2c-h)D - c^2 = -2*a*S + a^2*S^2*(8 - 10*a*S + 3*a^2*S^2): PASS")

    # Verify strict lower endpoint shift z = 1989/10 + 1/20 = 198.95 uniformly on S in [0, 1]
    P_shift = sp.Poly(
        sp.expand(res_cl.subs({p: 0, a: sp.Rational(1, 100), d: sp.Rational(24, 20), z: sp.Rational(3979, 20)}) / S),
        S,
    )
    shifted_floor = sp.Rational(75168701, 250000000000)
    P_excess = sp.Poly(P_shift.as_expr() - shifted_floor, S)
    # Verify no roots of P_shift - shifted_floor in [0, 1] and positive value at S = 0
    roots_in_unit = [rt for rt in sp.real_roots(P_excess, S) if 0 <= rt <= 1]
    assert P_excess.eval(0) > 0 and len(roots_in_unit) == 0, f"Shifted polynomial fails floor on [0,1]: {roots_in_unit}"
    assert P_shift.coeff_monomial(S ** 0) == sp.Rational(1, 200)
    assert P_shift.coeff_monomial(S ** 0) + P_shift.coeff_monomial(S ** 1) + P_shift.coeff_monomial(S ** 2) + P_shift.coeff_monomial(S ** 4) >= shifted_floor
    print("  Shifted strict lower endpoint at z=198.95 verified uniformly >= 75168701/250000000000 on [0,1] (0 roots below floor): PASS")

    # Verify D'' / h identity: D'' = h * (6(h')^2 + 3 h h'')
    Dpp_over_h_expected = 6 * (2 * a * S) ** 2 * (1 - S) + 3 * h * (2 * a * S * (3 * S - 2))
    assert sp.expand(d2_spatial(D) - h * Dpp_over_h_expected) == 0
    print("  D''/h = 6(h')^2 + 3 h h'' identity verified: PASS")

    # General-p tapered tanh upper test integral on tau = tanh(x) in [0, 1]
    h_y = 1 - a * (1 - y ** 2)
    D_y = h_y ** 3
    integrand_gen = (
        4 * y ** 2 * D_y * (1 - y ** 2)
        + 4 * (1 - p) * z * y ** 2 * D_y
        + 2 * p * z * D_y * (1 - y ** 2)
        - z ** 2 * a * h_y * (1 + h_y) * y ** 2
    )
    zQ_inf = sp.expand(sp.integrate(integrand_gen, (y, 0, 1)))
    zQ_at_upper = sp.expand(zQ_inf.subs(z, z_two + K * a))
    ser_up = sp.series(zQ_at_upper, a, 0, 3)
    assert sp.simplify(ser_up.coeff(a, -1)) == 0
    assert sp.simplify(ser_up.coeff(a, 0)) == 0
    lead_a1 = sp.expand(ser_up.coeff(a, 1))
    expected_lead = sp.Rational(416, 175) * p + sp.Rational(32, 175) - sp.Rational(4, 3) * K
    assert sp.simplify(lead_a1 - expected_lead) == 0
    print(f"  General-p upper test z*Q_inf at z = 2/a-(4+12p)/5+K*a: 0*a^(-1) + 0*a^0 + a*({lead_a1}) + O(a^2) (PASS)")
    return P_sym, Q_exp


def verify_rational_and_mpmath(P_sym):
    print("\n=== 2. Exact Rational & 50-Digit mpmath Verification ===")
    S, a, p, z, d, y = sp.symbols("S a p z d y")
    P_num = sp.Poly(
        P_sym.subs({p: 0, a: sp.Rational(1, 100), d: sp.Rational(24, 20), z: sp.Rational(1989, 10)}),
        S,
    )
    coeffs = [
        Fraction(P_num.coeff_monomial(S ** k).p, P_num.coeff_monomial(S ** k).q)
        for k in range(P_num.degree() + 1)
    ]
    expected_coeffs = [
        Fraction(3, 500),
        Fraction(583, 125000),
        Fraction(-233709, 25000000),
        Fraction(56871, 200000000),
        Fraction(-741299, 250000000000),
        Fraction(63, 6250000000),
    ]
    assert coeffs == expected_coeffs, f"Coefficient mismatch: {coeffs}"
    min_lower = coeffs[0] + coeffs[1] + coeffs[2] + coeffs[4]
    assert min_lower == Fraction(328168701, 250000000000) and min_lower > 0
    print(f"  Lower polynomial coefficients verified (deg 5); analytic min >= {min_lower} = {float(min_lower):.12f}")

    # Upper test exact Fraction moment integral
    a_up = sp.Rational(1, 100)
    z_up = sp.Rational(1993, 10)
    h_y = 1 - a_up * (1 - y ** 2)
    up_poly = sp.Poly(
        sp.expand(y ** 2 * (4 * h_y ** 3 * (1 - y ** 2) + 4 * z_up * h_y ** 3 - z_up ** 2 * a_up * h_y * (1 + h_y))),
        y,
    )
    up_coeffs = [
        Fraction(up_poly.coeff_monomial(y ** j).p, up_poly.coeff_monomial(y ** j).q)
        for j in range(up_poly.degree() + 1)
    ]
    upper_int = sum(c_j / (j + 1) for j, c_j in enumerate(up_coeffs))
    assert upper_int == Fraction(-353288027, 2707031250) and upper_int < 0
    print(f"  Upper moment integral verified: {upper_int} = {float(upper_int):.12f} < 0")

    # 50-digit mpmath cross-check
    mp.mp.dps = 50
    P_mp_vals = []
    for k in range(1001):
        sv = mp.mpf(k) / 1000
        val = sum(mp.mpf(c.numerator) / mp.mpf(c.denominator) * (sv ** j) for j, c in enumerate(coeffs))
        P_mp_vals.append(val)
    min_mp = min(P_mp_vals)
    assert min_mp >= mp.mpf(328168701) / mp.mpf(250000000000)
    print(f"  50-digit mpmath grid min on [0,1]: {mp.nstr(min_mp, 18)} (at S=1: {mp.nstr(P_mp_vals[-1], 18)})")

    return [float(c) for c in coeffs], float(min_lower), float(upper_int)


def build_fd_matrices(alpha, p_val, L=30.0, N=600, sector="odd"):
    dx = L / N
    x = np.arange(N + 1) * dx
    S_v = 1.0 / (np.cosh(x) ** 2)
    T_v = np.tanh(x)
    h_v = 1.0 - alpha * S_v
    D_v = h_v ** 3
    hp = 2.0 * alpha * S_v * T_v
    hpp = 2.0 * alpha * S_v * (3.0 * S_v - 2.0)
    Dpp_v = 6.0 * h_v * (hp ** 2) + 3.0 * (h_v ** 2) * hpp
    Dpp_over_h_max = float(np.max(np.abs(Dpp_v / h_v)))

    if sector == "odd":
        # Unknowns w_1 .. w_N (M = N), w_0 = 0 (odd), w_{N+1} = w_{N-1} (Neumann outer)
        M = N
        D2 = np.zeros((M, M))
        for i in range(M):
            D2[i, i] = -2.0 / dx ** 2
            if i > 0:
                D2[i, i - 1] = 1.0 / dx ** 2
            if i + 1 < M:
                D2[i, i + 1] = 1.0 / dx ** 2
            else:
                D2[i, i - 1] = 2.0 / dx ** 2
        D1_half = np.zeros((M, M))
        D1_half[0, 0] = 1.0 / dx
        for i in range(1, M):
            D1_half[i, i - 1] = -1.0 / dx
            D1_half[i, i] = 1.0 / dx
        x_half = (np.arange(M) + 0.5) * dx
        D_half = (1.0 - alpha / (np.cosh(x_half) ** 2)) ** 3
        wt = np.ones(M) * dx
        wt[-1] = 0.5 * dx
        A_mat = D2.T @ ((D_v[1:] * wt)[:, None] * D2)
        C_mat = 2.0 * D1_half.T @ ((D_half * dx)[:, None] * D1_half) + np.diag((p_val - 1.0) * Dpp_v[1:] * wt)
        M_mat = np.diag((h_v[1:] - D_v[1:]) * wt)
        H_mat = np.diag(h_v[1:] * wt)
        return A_mat, C_mat, M_mat, H_mat, Dpp_over_h_max
    else:
        # Even sector: unknowns w_0 .. w_N (M = N + 1), w_{-1} = w_1, w_{N+1} = w_{N-1}
        M = N + 1
        D2 = np.zeros((M, M))
        for i in range(M):
            D2[i, i] = -2.0 / dx ** 2
            if i == 0:
                D2[i, 1] = 2.0 / dx ** 2
            elif i == M - 1:
                D2[i, M - 2] = 2.0 / dx ** 2
            else:
                D2[i, i - 1] = 1.0 / dx ** 2
                D2[i, i + 1] = 1.0 / dx ** 2
        D1_half = np.zeros((N, M))
        for i in range(N):
            D1_half[i, i] = -1.0 / dx
            D1_half[i, i + 1] = 1.0 / dx
        x_half = (np.arange(N) + 0.5) * dx
        D_half = (1.0 - alpha / (np.cosh(x_half) ** 2)) ** 3
        wt = np.ones(M) * dx
        wt[0] = 0.5 * dx
        wt[-1] = 0.5 * dx
        A_mat = D2.T @ ((D_v * wt)[:, None] * D2)
        C_mat = 2.0 * D1_half.T @ ((D_half * dx)[:, None] * D1_half) + np.diag((p_val - 1.0) * Dpp_v * wt)
        M_mat = np.diag((h_v - D_v) * wt)
        H_mat = np.diag(h_v * wt)
        return A_mat, C_mat, M_mat, H_mat, Dpp_over_h_max


def verify_numerics():
    print("\n=== 3. Pure-NumPy FD Spectral Verification (NO scipy) ===")
    even_rows = []
    print("  3a. Even trapped mode & dispersion bracket lambda_0 / z^2 -> (1-alpha)^2:")
    for alpha in [0.10, 0.30, 0.50]:
        for p_val in [0.0, 0.7, 1.3]:
            A_m, C_m, M_m, H_m, dpp_h_inf = build_fd_matrices(alpha, p_val, L=30.0, N=400, sector="even")
            h_inv_sqrt = np.diag(1.0 / np.sqrt(np.diag(H_m)))
            for z_val in [0.5, 2.0, 10.0, 50.0, 200.0]:
                # H_shifted = z * Q = A_m + z * C_m - z^2 * M_m = L - z^2 * H_m
                #Wait: Q = A_m/z + C_m - z*M_m = (L - z^2 H_m)/z
                mat = h_inv_sqrt @ (A_m + z_val * C_m + (z_val ** 2) * (H_m - M_m)) @ h_inv_sqrt
                lam0 = float(np.linalg.eigvalsh(mat)[0])
                ratio = lam0 / (z_val ** 2)
                lb = (1.0 - alpha) ** 2 - abs(p_val - 1.0) * dpp_h_inf / z_val
                assert lb - 1e-6 <= ratio < 1.0, f"Even trapping/bracket failed at alpha={alpha}, p={p_val}, z={z_val}"
                even_rows.append({
                    "alpha": alpha,
                    "p": p_val,
                    "z": z_val,
                    "lam0_over_z2": ratio,
                    "lower_bound": lb,
                    "asymptotic_limit": (1.0 - alpha) ** 2,
                })
            print(f"    alpha={alpha:.2f}, p={p_val:.1f}: lam0/z^2(z=0.5)={even_rows[-5]['lam0_over_z2']:.6f}, "
                  f"lam0/z^2(z=200)={even_rows[-1]['lam0_over_z2']:.6f} -> {(1-alpha)**2:.6f}")

    odd_rows = []
    print("\n  3b. Odd-mode cutoff law k_1^2(alpha, p) vs 2/alpha - (4 + 12*p)/5 (L=30, N=600):")
    for p_val in [0.0, 0.7, 1.3]:
        for alpha in [0.10, 0.05, 0.02, 0.01]:
            A_m, C_m, M_m, _, _ = build_fd_matrices(alpha, p_val, L=30.0, N=600, sector="odd")

            def min_ev(zv):
                evs = np.linalg.eigvalsh(A_m / zv + C_m - zv * M_m)
                return float(evs[0])

            z_pred = 2.0 / alpha - (4.0 + 12.0 * p_val) / 5.0
            z_num = bisect_root(min_ev, max(0.5, z_pred - 4.0), z_pred + 4.0, tol=1e-7)
            diff_over_a = (z_num - z_pred) / alpha
            odd_rows.append({
                "p": p_val,
                "alpha": alpha,
                "z_num": z_num,
                "z_two_term": z_pred,
                "diff": z_num - z_pred,
                "diff_over_alpha": diff_over_a,
            })
            print(f"    p={p_val:.1f}, alpha={alpha:.2f}: z_num={z_num:10.5f}, 2-term={z_pred:10.5f}, diff/alpha={diff_over_a:+.4f}")
            if p_val == 0.0 and alpha == 0.01:
                assert 198.9 < z_num < 199.3, f"Numerical value {z_num} outside certified bracket (198.9, 199.3)"

    # Separate mesh refinement (fixed L=30, N=1200) and domain extension (fixed dx=0.05, L=45, N=900)
    A_m, C_m, M_m, _, _ = build_fd_matrices(0.01, 0.0, L=30.0, N=1200, sector="odd")
    z_mesh = bisect_root(lambda zv: float(np.linalg.eigvalsh(A_m / zv + C_m - zv * M_m)[0]), 196.0, 202.0, tol=1e-7)
    A_d, C_d, M_d, _, _ = build_fd_matrices(0.01, 0.0, L=45.0, N=900, sector="odd")
    z_dom = bisect_root(lambda zv: float(np.linalg.eigvalsh(A_d / zv + C_d - zv * M_d)[0]), 196.0, 202.0, tol=1e-7)
    print(f"\n  3c. Separate mesh/domain refinement (p=0, alpha=0.01): "
          f"mesh(L=30,N=1200)={z_mesh:.5f}, domain(L=45,N=900)={z_dom:.5f}")
    assert 198.9 < z_mesh < 199.3 and 198.9 < z_dom < 199.3
    return even_rows, odd_rows, z_mesh, z_dom


def main():
    P_sym, _ = verify_symbolic()
    p_coeffs, min_lower, upper_int = verify_rational_and_mpmath(P_sym)
    even_rows, odd_rows, z_mesh, z_dom = verify_numerics()

    out_path = Path(__file__).resolve().parent.parent / "results" / "verified_data.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "lower_poly_coeffs": p_coeffs,
        "lower_poly_analytic_min": min_lower,
        "upper_moment_integral": upper_int,
        "bracket_p0_alpha001": {
            "z_lo": 198.9,
            "z_hi": 199.3,
            "z_num_N600_L30": next(r["z_num"] for r in odd_rows if r["p"] == 0.0 and r["alpha"] == 0.01),
            "z_num_N1200_L30": z_mesh,
            "z_num_N900_L45": z_dom,
        },
        "even_dispersion": even_rows,
        "odd_cutoff_convergence": odd_rows,
    }
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print("\nSaved verified data to results/verified_data.json")

    paper_md = Path(__file__).resolve().parent.parent / "paper.md"
    if paper_md.is_file():
        ptext = paper_md.read_text(encoding="utf-8")
        for a in [0.10, 0.30, 0.50]:
            for pv in [0.0, 0.7, 1.3]:
                vals = {r["z"]: f"{r['lam0_over_z2']:.6f}" for r in even_rows if abs(r["alpha"] - a) < 1e-9 and abs(r["p"] - pv) < 1e-9}
                row_str = f"| {a:.2f} | {pv:.1f} | {vals[0.5]} | {vals[10.0]} | {vals[200.0]} | {(1 - a) ** 2:.6f} |"
                assert row_str in ptext, f"Table 1 mismatch against paper.md: {row_str}"
        for r in odd_rows:
            star = "$^*$" if abs(r["alpha"] - 0.01) < 1e-9 else ""
            row2 = f"| {r['p']:.1f} | {r['alpha']:.2f} | {r['z_num']:.5f}{star} | {r['z_two_term']:.5f} | {r['diff_over_alpha']:+.4f} |"
            assert row2 in ptext, f"Table 2 full row mismatch against paper.md: {row2}"
        print("Manuscript Table 1 and Table 2 full rows match verified_data.json: PASS")

    print("ALL PYTHON VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
