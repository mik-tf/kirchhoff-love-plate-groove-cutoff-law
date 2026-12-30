/*
 * Zero-libm C99 directed-rounding interval & exact-rational certifier for:
 *   "Universal Even Trapping, Two-Term Odd-Mode Cutoff Law with Poisson Dependence,
 *    and Certified Shallow-Groove Bracket for the Fourth-Order Kirchhoff-Love
 *    Elastic Plate Waveguide"
 *
 * Certifies Theorem 3 (p = 0, alpha = 1/100):
 *   1. Exact rational convolution and directed-rounding binary64 interval cover
 *      (1000 subintervals on [0, 1]) for P(S) >= 328168701/250000000000 > 0
 *      at z_lo = 1989/10 = 198.9.
 *   2. Exact rational moment integration and directed-rounding binary64 interval
 *      evaluation for the tapered tanh upper test at z_hi = 1993/10 = 199.3,
 *      yielding -353288027/2707031250 < 0.
 *   3. Paired control and 5 single-mutation sabotage checks (--selftest / default).
 *
 * Build flags:
 *   gcc -std=c99 -Wall -Wextra -Werror -ffp-contract=off -frounding-math \
 *       -fno-fast-math -mno-fma -mno-80387 -fno-builtin
 * Zero libm, zero FMA, zero hwsqrt, zero x87. All binary64 endpoints printed in %a hex.
 */

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------- Exact 128-bit Rational Arithmetic ---------------- */

typedef struct {
    __int128 num;
    __int128 den; /* strictly > 0 */
} rat_t;

static __int128 i128_abs(__int128 x) {
    return x < 0 ? -x : x;
}

static __int128 i128_gcd(__int128 a, __int128 b) {
    a = i128_abs(a);
    b = i128_abs(b);
    while (b != 0) {
        __int128 t = a % b;
        a = b;
        b = t;
    }
    return a == 0 ? 1 : a;
}

static rat_t rat_make(__int128 num, __int128 den) {
    if (den == 0) {
        fprintf(stderr, "FATAL: zero denominator in rat_make\n");
        exit(2);
    }
    if (den < 0) {
        num = -num;
        den = -den;
    }
    if (num == 0) {
        rat_t r = {0, 1};
        return r;
    }
    __int128 g = i128_gcd(num, den);
    rat_t r = {num / g, den / g};
    return r;
}

static rat_t rat_add(rat_t a, rat_t b) {
    __int128 g = i128_gcd(a.den, b.den);
    __int128 da = a.den / g;
    __int128 db = b.den / g;
    return rat_make(a.num * db + b.num * da, da * b.den);
}

static rat_t rat_sub(rat_t a, rat_t b) {
    __int128 g = i128_gcd(a.den, b.den);
    __int128 da = a.den / g;
    __int128 db = b.den / g;
    return rat_make(a.num * db - b.num * da, da * b.den);
}

static rat_t rat_mul(rat_t a, rat_t b) {
    __int128 g1 = i128_gcd(a.num, b.den);
    __int128 g2 = i128_gcd(b.num, a.den);
    return rat_make((a.num / g1) * (b.num / g2), (a.den / g2) * (b.den / g1));
}

static rat_t rat_div(rat_t a, rat_t b) {
    rat_t inv = rat_make(b.den, b.num);
    return rat_mul(a, inv);
}

static void print_i128(__int128 x) {
    if (x < 0) {
        putchar('-');
        x = -x;
    }
    if (x == 0) {
        putchar('0');
        return;
    }
    char buf[48];
    int idx = 0;
    while (x > 0) {
        buf[idx++] = (char)('0' + (int)(x % 10));
        x /= 10;
    }
    while (idx > 0) {
        putchar(buf[--idx]);
    }
}

static void print_rat(rat_t r) {
    print_i128(r.num);
    if (r.den != 1) {
        putchar('/');
        print_i128(r.den);
    }
}

/* ---------------- x86_64 MXCSR Directed-Rounding Intervals ---------------- */

static uint32_t mxcsr_get(void) {
    uint32_t m = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(m));
    return m;
}

static void mxcsr_set(uint32_t m) {
    __asm__ __volatile__("ldmxcsr %0" : : "m"(m));
}

/* RC bits [14:13]: 00 = nearest, 01 = -inf, 10 = +inf, 11 = zero */
static uint32_t mxcsr_enter_upward(void) {
    uint32_t saved = mxcsr_get();
    uint32_t up = (saved & ~(3u << 13)) | (2u << 13);
    mxcsr_set(up);
    return saved;
}

static double vbarrier(double x) {
    volatile double v = x;
    return v;
}

typedef struct {
    double neg_lo; /* stores -lo, so true lower bound is -neg_lo */
    double hi;
} iv_t;

static iv_t iv_point(double x) {
    iv_t r = {-x, x};
    return r;
}

static double iv_lo(iv_t a) {
    return -a.neg_lo;
}

static iv_t iv_add(iv_t a, iv_t b) {
    iv_t r = {vbarrier(a.neg_lo + b.neg_lo), vbarrier(a.hi + b.hi)};
    return r;
}

static double max4(double a, double b, double c, double d) {
    double m1 = a > b ? a : b;
    double m2 = c > d ? c : d;
    return m1 > m2 ? m1 : m2;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    double al = -a.neg_lo, ah = a.hi;
    double bl = -b.neg_lo, bh = b.hi;
    double p1 = vbarrier(al * bl);
    double p2 = vbarrier(al * bh);
    double p3 = vbarrier(ah * bl);
    double p4 = vbarrier(ah * bh);
    double n1 = vbarrier((-al) * bl);
    double n2 = vbarrier((-al) * bh);
    double n3 = vbarrier((-ah) * bl);
    double n4 = vbarrier((-ah) * bh);
    iv_t r = {max4(n1, n2, n3, n4), max4(p1, p2, p3, p4)};
    return r;
}

/* Outward-rounded reciprocal of strictly positive interval [lo, hi], lo > 0 */
static iv_t iv_inv_pos(iv_t d) {
    double lo = iv_lo(d);
    double hi = d.hi;
    if (lo <= 0.0) {
        fprintf(stderr, "FATAL: iv_inv_pos called with non-positive interval\n");
        exit(2);
    }
    double r_hi = vbarrier(1.0 / lo);
    double r_neg_lo = vbarrier((-1.0) / hi);
    iv_t out = {r_neg_lo, r_hi};
    return out;
}

static iv_t iv_div_pos(iv_t a, iv_t b) {
    return iv_mul(a, iv_inv_pos(b));
}

/* Outward-rounded conversion of rat_t to iv_t (requires upward MXCSR mode) */
static iv_t iv_from_rat(rat_t r) {
    /* For small |num| and den <= 2^52, both integers convert exactly to double */
    int64_t hi53 = (int64_t)1 << 52;
    if (i128_abs(r.num) <= hi53 && r.den <= hi53) {
        double num = (double)r.num;
        double den = (double)r.den;
        double hi = vbarrier(num / den);
        double neg_lo = vbarrier((-num) / den);
        iv_t out = {neg_lo, hi};
        return out;
    }
    /* Guard arbitrary 128-bit denominators and numerators via bit-width scaling */
    if (r.den > hi53) {
        __int128 step = (__int128)1 << 20;
        __int128 d_lo = r.den >> 20;
        __int128 d_hi = d_lo + ((r.den & (step - 1)) != 0 ? 1 : 0);
        if (d_lo <= 0 || d_lo > hi53 || d_hi > hi53) {
            fprintf(stderr, "FATAL: denominator exceeds split range in iv_from_rat\n");
            exit(2);
        }
        iv_t iv_num = iv_from_rat(rat_make(r.num, 1));
        iv_t iv_d = {-((double)d_lo), (double)d_hi};
        iv_t inv_s = iv_inv_pos(iv_point((double)((uint64_t)1 << 20)));
        return iv_mul(iv_div_pos(iv_num, iv_d), inv_s);
    }
    /* Split numerator: num = q * 2^40 + rem */
    __int128 scale = (__int128)1 << 40;
    __int128 q = r.num / scale;
    __int128 rem = r.num % scale;
    iv_t iv_q = iv_from_rat(rat_make(q, r.den));
    iv_t iv_rem = iv_from_rat(rat_make(rem, r.den));
    iv_t iv_s = iv_point((double)((uint64_t)1 << 40));
    return iv_add(iv_mul(iv_q, iv_s), iv_rem);
}

static int check_directed_rounding_sanity(void) {
    /* 1. Verify upward rounding: 1.0 + 1e-17 > 1.0 and (-1.0) - 1e-17 == -1.0 */
    double up = vbarrier(1.0 + 1e-17);
    double dn_neg = vbarrier((-1.0) - 1e-17);
    if (!(up > 1.0) || !(dn_neg == -1.0)) {
        return 0;
    }
    /* 2. R2-R4 reciprocal test at d = 8e-8 (must enclose true 1/d strictly) */
    iv_t iv_d = iv_point(8e-8);
    iv_t inv_d = iv_inv_pos(iv_d);
    if (!(iv_lo(inv_d) <= 12500000.0 && 12500000.0 <= inv_d.hi)) {
        return 0;
    }
    return 1;
}

/* ---------------- Polynomial Convolution & Exact Residual ---------------- */

static void poly_zero(rat_t *p, int maxdeg) {
    for (int i = 0; i <= maxdeg; i++) {
        p[i] = rat_make(0, 1);
    }
}

static void poly_mul(const rat_t *a, int da, const rat_t *b, int db, rat_t *out) {
    poly_zero(out, da + db);
    for (int i = 0; i <= da; i++) {
        for (int j = 0; j <= db; j++) {
            out[i + j] = rat_add(out[i + j], rat_mul(a[i], b[j]));
        }
    }
}

/*
 * Build exact polynomial R_cl(S) = 4*S*D*H'(S) + (p*D'' - c'')*D*(1+d*a*S) + z*((2c-h)*D - c^2)*(1+d*a*S)
 * in ascending powers of S up to degree 10, then divide by S to obtain P(S).
 */
static void build_lower_poly(rat_t a, rat_t p_param, rat_t z, int corrupt_c0, rat_t P_out[10]) {
    rat_t d = rat_div(rat_sub(rat_make(24, 1), rat_mul(rat_make(18, 1), p_param)), rat_make(20, 1));
    rat_t da = rat_mul(d, a);

    /* h(S) = 1 - a*S */
    rat_t h[2] = {rat_make(1, 1), rat_sub(rat_make(0, 1), a)};
    /* h2 = h^2, D = h^3 */
    rat_t h2[3], D[4];
    poly_mul(h, 1, h, 1, h2);
    poly_mul(h2, 2, h, 1, D);

    /* c(S) = 1 - 2*a*S, c2 = c^2 */
    rat_t c[2] = {rat_make(1, 1), rat_mul(rat_make(-2, 1), a)};
    rat_t c2[3];
    poly_mul(c, 1, c, 1, c2);

    /* g1(S) = 1 + d*a*S */
    rat_t g1[2] = {rat_make(1, 1), da};

    /* Hp(S) = (1 - 4*a*S)*(1 - 2*d*a + 3*d*a*S) + (1 - 2*a*S)*S*(3*d*a) */
    rat_t f1[2] = {rat_make(1, 1), rat_mul(rat_make(-4, 1), a)};
    rat_t f2[2] = {rat_sub(rat_make(1, 1), rat_mul(rat_make(2, 1), da)), rat_mul(rat_make(3, 1), da)};
    rat_t tA[3];
    poly_mul(f1, 1, f2, 1, tA);
    rat_t f3[3] = {rat_make(0, 1), rat_mul(rat_make(3, 1), da), rat_mul(rat_mul(rat_make(-6, 1), a), da)};
    rat_t Hp[3];
    for (int i = 0; i <= 2; i++) {
        Hp[i] = rat_add(tA[i], f3[i]);
    }

    /* term1 = 4*S*D*Hp (deg <= 6) */
    rat_t DHp[6];
    poly_mul(D, 3, Hp, 2, DHp);
    rat_t term1[10];
    poly_zero(term1, 9);
    for (int i = 0; i <= 5; i++) {
        term1[i + 1] = rat_mul(rat_make(4, 1), DHp[i]);
    }

    /* D'' = 4*S^2*(1-S)*(6*a^2*(1-a*S)) + (4*S - 6*S^2)*(-3*a*(1-a*S)^2) (deg <= 4) */
    rat_t s2_1ms[4] = {rat_make(0, 1), rat_make(0, 1), rat_make(4, 1), rat_make(-4, 1)};
    rat_t six_a2_h[2] = {rat_mul(rat_make(6, 1), rat_mul(a, a)), rat_mul(rat_make(-6, 1), rat_mul(a, rat_mul(a, a)))};
    rat_t d2D_a[5];
    poly_mul(s2_1ms, 3, six_a2_h, 1, d2D_a);

    rat_t s4_m6s2[3] = {rat_make(0, 1), rat_make(4, 1), rat_make(-6, 1)};
    rat_t m3a_h2[3] = {
        rat_mul(rat_make(-3, 1), rat_mul(a, h2[0])),
        rat_mul(rat_make(-3, 1), rat_mul(a, h2[1])),
        rat_mul(rat_make(-3, 1), rat_mul(a, h2[2]))
    };
    rat_t d2D_b[5];
    poly_mul(s4_m6s2, 2, m3a_h2, 2, d2D_b);

    rat_t d2D[5];
    for (int i = 0; i <= 4; i++) {
        d2D[i] = rat_add(d2D_a[i], d2D_b[i]);
    }

    /* c'' = (4*S - 6*S^2)*(-2*a) */
    rat_t d2c[5];
    poly_zero(d2c, 4);
    d2c[1] = rat_mul(rat_make(-8, 1), a);
    d2c[2] = rat_mul(rat_make(12, 1), a);

    /* p*D'' - c'' */
    rat_t pd2D_mc2[5];
    for (int i = 0; i <= 4; i++) {
        pd2D_mc2[i] = rat_sub(rat_mul(p_param, d2D[i]), d2c[i]);
    }

    /* D * (1 + d*a*S) (deg <= 4) */
    rat_t Dg1[5];
    poly_mul(D, 3, g1, 1, Dg1);

    /* term2 = (p*D'' - c'') * D * (1 + d*a*S) (deg <= 8) */
    rat_t term2[10];
    poly_zero(term2, 9);
    poly_mul(pd2D_mc2, 4, Dg1, 4, term2);

    /* (2c - h)*D - c^2 */
    rat_t two_c_mh[2] = {
        rat_sub(rat_mul(rat_make(2, 1), c[0]), h[0]),
        rat_sub(rat_mul(rat_make(2, 1), c[1]), h[1])
    };
    rat_t prod_D[5];
    poly_mul(two_c_mh, 1, D, 3, prod_D);
    for (int i = 0; i <= 2; i++) {
        prod_D[i] = rat_sub(prod_D[i], c2[i]);
    }
    rat_t tmp3[6];
    poly_mul(prod_D, 4, g1, 1, tmp3);
    rat_t term3[10];
    poly_zero(term3, 9);
    for (int i = 0; i <= 5; i++) {
        term3[i] = rat_mul(z, tmp3[i]);
    }

    rat_t R_cl[10];
    for (int i = 0; i < 10; i++) {
        R_cl[i] = rat_add(term1[i], rat_add(term2[i], term3[i]));
    }
    if (R_cl[0].num != 0) {
        fprintf(stderr, "FATAL: cleared residual constant term nonzero\n");
        exit(2);
    }
    poly_zero(P_out, 9);
    for (int i = 0; i < 9; i++) {
        P_out[i] = R_cl[i + 1];
    }
    if (corrupt_c0) {
        P_out[0] = rat_make(0, 1);
    }
}

/* ---------------- Certify Lower Polynomial Positivity on [0, 1] ---------------- */

static int certify_lower_case(
    const char *label,
    rat_t a,
    rat_t p_param,
    rat_t z_lo,
    int corrupt_c0,
    int corrupt_rounding,
    int verbose
) {
    rat_t P_rat[10];
    build_lower_poly(a, p_param, z_lo, corrupt_c0, P_rat);

    uint32_t saved_mxcsr = mxcsr_enter_upward();
    if (corrupt_rounding) {
        mxcsr_set(saved_mxcsr & ~(3u << 13)); /* sabotage: revert to round-to-nearest */
    }
    if (!check_directed_rounding_sanity()) {
        mxcsr_set(saved_mxcsr);
        if (verbose) printf("  [%s] REJECTED: directed-rounding sanity check failed\n", label);
        return 1;
    }

    /* Assert higher-degree terms vanish before degree-5 interval truncation for p == 0 */
    if (p_param.num == 0) {
        for (int i = 6; i < 10; i++) {
            assert(P_rat[i].num == 0);
        }
    } else {
        /* General p has degree up to 7 in P(S) and differs structurally from the scalar case */
        for (int i = 8; i < 10; i++) {
            assert(P_rat[i].num == 0);
        }
    }

    /* Convert P_rat[0..7] to outward-rounded intervals */
    iv_t P_iv[8];
    for (int i = 0; i < 8; i++) {
        P_iv[i] = iv_from_rat(P_rat[i]);
    }

    /* Analytic lower check when scalar degree<=5 and signs match: c0>0, c1>0, c3>0, c5>0, c4<0, c1+c2<0 */
    rat_t r_min = rat_add(P_rat[0], rat_add(P_rat[1], rat_add(P_rat[2], P_rat[4])));
    int analytic_signs_ok =
        (P_rat[6].num == 0 && P_rat[7].num == 0 &&
         P_rat[0].num > 0 && P_rat[1].num > 0 && P_rat[3].num > 0 &&
         P_rat[5].num > 0 && P_rat[4].num < 0 &&
         rat_add(P_rat[1], P_rat[2]).num < 0 && r_min.num > 0);

    /* Directed-rounding binary64 interval subdivision over [0, 1] in 1000 slabs */
    const int N_SLABS = 1000;
    double global_min_lo = 1e300;
    iv_t inv_n = iv_from_rat(rat_make(1, N_SLABS));
    int iv_ok = 1;
    for (int k = 0; k < N_SLABS; k++) {
        iv_t kl = iv_point((double)k);
        iv_t kr = iv_point((double)(k + 1));
        iv_t sl_lo = iv_mul(kl, inv_n);
        iv_t sl_hi = iv_mul(kr, inv_n);
        iv_t S_iv = {sl_lo.neg_lo, sl_hi.hi};
        /* Horner evaluation over full P_iv[0..7] in S_iv */
        iv_t acc = P_iv[7];
        for (int deg = 6; deg >= 0; deg--) {
            acc = iv_add(P_iv[deg], iv_mul(S_iv, acc));
        }
        double lo = iv_lo(acc);
        if (lo < global_min_lo) {
            global_min_lo = lo;
        }
        if (lo <= 0.0) {
            iv_ok = 0;
        }
    }

    mxcsr_set(saved_mxcsr);

    if (verbose) {
        printf("  [%s] Lower P(S) coefficients:\n", label);
        for (int i = 0; i < 6; i++) {
            printf("    S^%d: ", i);
            print_rat(P_rat[i]);
            putchar('\n');
        }
        printf("    Analytic lower bound on [0,1]: ");
        print_rat(r_min);
        printf(" (slab binary64 min_lo = %.17a > 0)\n", global_min_lo);
    }

    if (!analytic_signs_ok || !iv_ok) {
        if (verbose) {
            printf("  [%s] REJECTED lower bound (analytic_ok=%d, iv_ok=%d, min_lo=%.17a)\n",
                   label, analytic_signs_ok, iv_ok, global_min_lo);
        }
        return 1;
    }
    return 0;
}

/* ---------------- Certify Upper Moment Integral on y in [0, 1] ---------------- */

static int certify_upper_case(
    const char *label,
    rat_t a,
    rat_t z_hi,
    int corrupt_rounding,
    int verbose
) {
    /* h(y) = 1 - a*(1 - y^2) = (1 - a) + a*y^2 */
    rat_t h[3] = {rat_sub(rat_make(1, 1), a), rat_make(0, 1), a};
    rat_t h2[5], h3[7];
    poly_mul(h, 2, h, 2, h2);
    poly_mul(h2, 4, h, 2, h3);

    /* 1 - y^2 */
    rat_t onemy2[3] = {rat_make(1, 1), rat_make(0, 1), rat_make(-1, 1)};
    rat_t t1[9];
    poly_mul(h3, 6, onemy2, 2, t1); /* 4*h^3*(1-y^2) without factor 4 */

    /* 1 + h = (2 - a) + a*y^2 */
    rat_t oneph[3] = {rat_sub(rat_make(2, 1), a), rat_make(0, 1), a};
    rat_t h_oneph[5];
    poly_mul(h, 2, oneph, 2, h_oneph);

    rat_t z2a = rat_mul(rat_mul(z_hi, z_hi), a);
    rat_t four_z = rat_mul(rat_make(4, 1), z_hi);

    /* inner(y) = 4*h^3*(1-y^2) + 4*z*h^3 - z^2*a*h*(1+h), deg <= 8 */
    rat_t inner[9];
    poly_zero(inner, 8);
    for (int i = 0; i <= 8; i++) {
        inner[i] = rat_mul(rat_make(4, 1), t1[i]);
    }
    for (int i = 0; i <= 6; i++) {
        inner[i] = rat_add(inner[i], rat_mul(four_z, h3[i]));
    }
    for (int i = 0; i <= 4; i++) {
        inner[i] = rat_sub(inner[i], rat_mul(z2a, h_oneph[i]));
    }

    /* Multiply by y^2 -> deg <= 10 */
    rat_t full[11];
    poly_zero(full, 10);
    for (int i = 0; i <= 8; i++) {
        full[i + 2] = inner[i];
    }

    /* Exact rational moment integral int_0^1 sum c_j y^j dy = sum c_j / (j+1) */
    rat_t moment_rat = rat_make(0, 1);
    for (int j = 0; j <= 10; j++) {
        if (full[j].num != 0) {
            moment_rat = rat_add(moment_rat, rat_div(full[j], rat_make(j + 1, 1)));
        }
    }

    /* Outward-rounded binary64 interval check of the moment sum */
    uint32_t saved_mxcsr = mxcsr_enter_upward();
    if (corrupt_rounding) {
        mxcsr_set(saved_mxcsr & ~(3u << 13));
    }
    if (!check_directed_rounding_sanity()) {
        mxcsr_set(saved_mxcsr);
        if (verbose) printf("  [%s] REJECTED: directed-rounding sanity check failed\n", label);
        return 1;
    }

    iv_t moment_iv = iv_point(0.0);
    for (int j = 0; j <= 10; j++) {
        if (full[j].num != 0) {
            iv_t term = iv_div_pos(iv_from_rat(full[j]), iv_point((double)(j + 1)));
            moment_iv = iv_add(moment_iv, term);
        }
    }
    mxcsr_set(saved_mxcsr);

    if (verbose) {
        printf("  [%s] Upper moment integral exact: ", label);
        print_rat(moment_rat);
        printf(" (interval [%.17a, %.17a])\n", iv_lo(moment_iv), moment_iv.hi);
    }

    if (moment_rat.num >= 0 || moment_iv.hi >= 0.0) {
        if (verbose) {
            printf("  [%s] REJECTED upper bound (rat_num=%lld, iv_hi=%.17a)\n",
                   label, (long long)moment_rat.num, moment_iv.hi);
        }
        return 1;
    }
    return 0;
}

static int run_control(int verbose) {
    rat_t a = rat_make(1, 100);
    rat_t p0 = rat_make(0, 1);
    rat_t z_lo = rat_make(1989, 10);
    rat_t z_shift = rat_make(3979, 20); /* z_lo + 1/20 = 198.95 strict shift */
    rat_t z_hi = rat_make(1993, 10);
    int r1 = certify_lower_case("CONTROL-LOWER-198.9", a, p0, z_lo, 0, 0, verbose);
    int r1s = certify_lower_case("CONTROL-SHIFT-198.95", a, p0, z_shift, 0, 0, verbose);
    int r2 = certify_upper_case("CONTROL-UPPER-199.3", a, z_hi, 0, verbose);
    return (r1 == 0 && r1s == 0 && r2 == 0) ? 0 : 1;
}

static int run_selftest(void) {
    printf("=== Paired Control and Sabotage Selftest ===\n");
    rat_t a = rat_make(1, 100);
    rat_t p0 = rat_make(0, 1);
    rat_t z_lo = rat_make(1989, 10);

    int rc_control = run_control(0);
    assert(rc_control == 0);
    if (rc_control != 0) {
        fprintf(stderr, "FAIL: unsabotaged control failed (rc=%d)\n", rc_control);
        return 1;
    }
    printf("  [PASS] unsabotaged control accepted (rc=0)\n");

    /* Mutant 1: shift z_lo above cutoff (1995/10 = 199.5) */
    int rc_m1 = certify_lower_case("SABOTAGE-1-ZLO-HIGH", a, p0, rat_make(1995, 10), 0, 0, 0);
    assert(rc_m1 != 0);
    if (rc_m1 == 0) {
        fprintf(stderr, "FAIL: sabotage mutant 1 (z_lo=199.5) unexpectedly passed\n");
        return 1;
    }
    printf("  [PASS] sabotage mutant 1 (z_lo=199.5) rejected (rc=%d)\n", rc_m1);

    /* Mutant 2: shift z_hi below cutoff (1985/10 = 198.5) */
    int rc_m2 = certify_upper_case("SABOTAGE-2-ZHI-LOW", a, rat_make(1985, 10), 0, 0);
    assert(rc_m2 != 0);
    if (rc_m2 == 0) {
        fprintf(stderr, "FAIL: sabotage mutant 2 (z_hi=198.5) unexpectedly passed\n");
        return 1;
    }
    printf("  [PASS] sabotage mutant 2 (z_hi=198.5) rejected (rc=%d)\n", rc_m2);

    /* Mutant 3: corrupt c0 constant term to 0 */
    int rc_m3 = certify_lower_case("SABOTAGE-3-CORRUPT-C0", a, p0, z_lo, 1, 0, 0);
    assert(rc_m3 != 0);
    if (rc_m3 == 0) {
        fprintf(stderr, "FAIL: sabotage mutant 3 (corrupt_c0) unexpectedly passed\n");
        return 1;
    }
    printf("  [PASS] sabotage mutant 3 (corrupt_c0) rejected (rc=%d)\n", rc_m3);

    /* Mutant 4: physical Poisson parameter p = 7/10 (nu = 0.3) with scalar z_lo = 198.9 */
    int rc_m4 = certify_lower_case("SABOTAGE-4-WRONG-POISSON", a, rat_make(7, 10), z_lo, 0, 0, 0);
    assert(rc_m4 != 0);
    if (rc_m4 == 0) {
        fprintf(stderr, "FAIL: sabotage mutant 4 (p=0.7 at z_lo=198.9) unexpectedly passed\n");
        return 1;
    }
    printf("  [PASS] sabotage mutant 4 (p=0.7 at z_lo=198.9) rejected (rc=%d)\n", rc_m4);

    /* Mutant 5: disable upward MXCSR rounding */
    int rc_m5 = certify_lower_case("SABOTAGE-5-BAD-MXCSR", a, p0, z_lo, 0, 1, 0);
    assert(rc_m5 != 0);
    if (rc_m5 == 0) {
        fprintf(stderr, "FAIL: sabotage mutant 5 (bad MXCSR) unexpectedly passed\n");
        return 1;
    }
    printf("  [PASS] sabotage mutant 5 (bad MXCSR) rejected (rc=%d)\n", rc_m5);

    printf("ALL CONTROL AND SABOTAGE CHECKS PASSED (1 control passed, 5/5 mutants rejected).\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc > 1 && strcmp(argv[1], "--selftest") == 0) {
        return run_selftest();
    }
    printf("=== Kirchhoff-Love Plate Groove C99 Certificate (p=0, alpha=1/100) ===\n");
    if (run_control(1) != 0) {
        fprintf(stderr, "FAIL: certificate control failed\n");
        return 1;
    }
    printf("Certified bracket (via shifted nonnegativity at 3979/20 = 198.95): 1989/10 < 3979/20 <= k_1^2(1/100, 0) < 1993/10\n\n");
    return run_selftest();
}
