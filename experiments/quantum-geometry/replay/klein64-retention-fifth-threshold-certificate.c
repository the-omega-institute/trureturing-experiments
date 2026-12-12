/*
 * Interval-arithmetic certificate for Appendix J.5.24 ("the pure-state
 * threshold up to retention 1/5", full eight-dimensional model).
 *
 * WHAT IS VERIFIED
 *   Section 7 of the page ("Certificate") lists, for each of three segments of
 *   the retention c and each of three regions, scalar inequalities that must
 *   hold at every point of the region satisfying the window constraints
 *   (W1)-(W4) and (W7) of Lemma 7.  This program checks exactly that list
 *   ("case split" in Section 6):
 *     region 1:  [R/(x y^2) + C_Q phi + L max(min(BL_-, S2), 0)/(x y^2)]/c^2 >= 0,
 *                C_Q >= 0,  BL_- >= 0;
 *     region 2:  C_Q (1 - 12 xi^2 + 12 m^2/y^2) + R/y^2 >= 0,  C_Q >= 0;
 *     region 3:  C_Q + R/y^2 >= 0,  C_Q >= 0;
 *     all regions:  2(w-m) >= 0,  den > 0,  and S2 := 2 - g nu + L/4 >= 0
 *                (the page proves S2 >= 0 by hand from (S2); it is checked
 *                here as well, as the page says of its second implementation).
 *   Here x = breve x, y = tilde y, theta = theta_perp, L = 4(w-1), and R, C_Q,
 *   BL_-, den, phi, p, d, zeta_hat, F_Q, j_0, j_1, j_2, y_1, y_2, y_+, a_G,
 *   a_Y, Cre are the quantities of Section 4 of the page (which takes them
 *   from Sections 3 to 6 of Appendix J.5.23), written as functions of seven
 *   variables with
 *     nu_beta = 1 + 4x^2,  nu = nu_beta + nu_o  (nu is used in g nu, C_Q,
 *     BL_-, a_G, den, Cre and b c^2 (.)/nu),  a_Y = h12 k c^3 x p,
 *     varpi = w + 1 + 3m,  |r|^2 = y^2 (1 - theta^2)/2,  ||R_perp|| = theta y,
 *     p^2 = varpi^2 + |r|^2.
 *   The constants b, k, g, ell, h12 are those of the table in Section 7 (the
 *   same for the three segments); the initial boxes are computed here, with
 *   outward rounding, from the formulas in Sections 6 and 7.
 *
 *   What the certificate proves: these scalar inequalities hold on the listed
 *   regions.  The theorem of the page also needs the paper arguments of the
 *   page, which this program does NOT check: Facts 1 to 3, Lemmas 1 to 9 and
 *   the proof in Section 8 (that E >= E_beta + BS s + BN s' bounds the true
 *   one-beat difference, that (W1)-(W8) hold in the window, that the three
 *   regions and the degenerate points cover all states, and the induction),
 *   nor the scalar certificate and the side conditions (S1)-(S5).  The
 *   identities, the scalar certificate and the side conditions are replayed
 *   separately by klein64-retention-fifth-threshold-identities.py.
 *   Before the boxes, the program checks the parts of (S1) on which the
 *   initial boxes and the region split rely: ell^2 >= 12, 12 - 21 cbar^2 > 0,
 *   48 - 138 cbar^2 > 0 (cbar = right end of the segment), b >= 1/2, g > 1,
 *   and z_max - 1/(2b) > 0 for the range of nu_o.
 *
 * VARIABLES AND INITIAL BOXES (page, Section 7)
 *   region 1: c, w-1, xh = x/c, s = m/x (varsigma), psi = y/x, theta, nu_o;
 *             w-1 in [0, L_Q(cbar)/4], xh in [0, sqrt(w_max)], s in [-1,1],
 *             psi in [0, ell], theta in [0,1], nu_o in [-s_max(cbar), 0].
 *   region 2: c, w-1, yh = y/c, xi = x/y, mh = m/c, theta, nu_o;
 *             yh in [0, yh_max], xi in [0, 1/ell], mh in [-mh_max, mh_max];
 *             xh = xi*yh is intersected with xh <= sqrt(w).
 *   region 3: c, w-1, xh, mh, psi, theta, nu_o, with the ranges above.
 *   w_max = 1 + L_Q(cbar)/4,
 *   yh_max^2 = 225/(48 - 138 cbar^2) (1 + 4 cbar^2 w_max) + 12 w_max,
 *   mh_max^2 = 225/(48 - 138 cbar^2) (1 + 4 cbar^2 w_max)/12 + w_max,
 *   s_max(c) = L_Q(c) (1 + c^2 z_max)/(z_max - 1/(2b)),  z_max = 4 + L_Q(c)
 *   (the coefficient 1/2 is that of breve s in the potential).
 *   L_Q(c) = r_Q(c) - 4 with
 *   r_Q = (48 - 30c^2 + sqrt((48-30c^2)^2 + 36c^2(12-21c^2))) / (2(12-21c^2)).
 *   All of these are evaluated in interval arithmetic; the upper end is used.
 *   The upper end of c is rounded up; L_Q is increasing (Fact 2), 48 - 138c^2
 *   is decreasing and s_max is increasing in c (Section 6 of the page), so
 *   the bounds only get larger.  Where the ranges come from:
 *     w-1:      (W1), L <= L_Q(c) <= L_Q(cbar);
 *     xh:       (W2), xh^2 <= w <= w_max;
 *     yh, mh:   (W4) with Q_beta = 12(m^2 - x^2) + y^2 gives
 *               12 m^2 <= L_Q nu_beta + 12 x^2 and y^2 <= L_Q nu_beta + 12 x^2;
 *               Fact 2 gives L_Q(c) <= 225 c^2/(48 - 138 c^2), (W7) gives
 *               nu_beta <= 1 + 4 c^2 w, (W2) gives x^2 <= c^2 w; divide by c^2;
 *     s, psi:   definition of region 1 (|m| <= x, y <= ell x);
 *     xi:       definition of region 2 (y >= ell x);
 *     theta:    theta = ||R_perp||/y with y^2 = 2|r|^2 + ||R_perp||^2;
 *     nu_o:     (W7), nu_o in [-s_max(c), 0], s_max(c) <= s_max(cbar).
 *
 * DISCARDING EMPTY BOXES
 *   A box is discarded when the interval upper end of one of the following
 *   quantities is negative; each is >= 0 at every admissible point:
 *     (W1)  L_Q(c) - L,                       L = 4(w-1);
 *     (W2)  w - xh^2                          (x^2 <= c^2 w);
 *     (W3)  w + 3m - 4x^2/c                   (computed as w + 3m - 4 c xh^2);
 *     (W4)  L_Q(c) nu_beta - 2L - L^2/4 - Q_beta,
 *           nu_beta = 1 + 4x^2, Q_beta = 12(m^2 - x^2) + y^2 (Fact 3);
 *     region 2: sqrt(w) - xh                  (from (W2));
 *     region 3: mh^2 - xh^2                   (region 3 is |m| > x).
 *   No other constraint is used; in particular (W4) uses nu_beta, not nu, so
 *   nu_o is not used to discard boxes.  The ranges of s, psi, xi and nu_o are
 *   built into the boxes.
 *
 * PASSING
 *   A box passes when the lower end of every required quantity is >= 0 and
 *   the lower end of den is > 0.  Otherwise it is bisected in one variable and
 *   both halves are processed (depth limit 80).  The certificate holds when
 *   every box ends as passed or discarded; any box at the depth limit, or any
 *   box that cannot be bisected, is counted as a failure.
 *   In region 1, phi/c^2 is bounded below by min(k/b, max(Q_beta,0)/(c^2 x y^2))
 *   (= max(Q_beta/x^2,0)/(c^3 xh psi^2)), and by k/b when Q_beta < 0 on the
 *   whole box; it is bounded above by k/b (and by Q_beta/(c^2 x y^2) where
 *   Q_beta >= 0 on the whole box; this only matters in point mode).  The new
 *   term L max(min(BL_-, S2), 0)/(c^2 x y^2) = 4(w-1) max(min(BL_-, S2), 0) /
 *   (c^5 psi^2 xh^3) is bounded below by 4 (w-1)_lo min(BL_lo, S2_lo) /
 *   (c^5 psi^2 xh^3)_hi when min(BL_lo, S2_lo) >= 0, and by -infinity
 *   otherwise (the box then fails on BL_- or S2 anyway).  In region 2,
 *   1 - 12 xi^2 + 12 mh^2/yh^2 is bounded below by max(0, lower end), since it
 *   is >= 1 - 12/ell^2 >= 0 on region 2.  The bisection direction affects only
 *   the number of boxes.
 *
 * INTERVAL ARITHMETIC
 *   Endpoints are IEEE 754 binary64 numbers.  The whole program runs in the
 *   rounding mode "toward +infinity" (fesetround(FE_UPWARD), checked at start);
 *   an upper end a op b is computed directly, a lower end as -((-a) op b),
 *   which is rounded toward -infinity.  Square roots do not rely on the
 *   accuracy of the library sqrt: the hardware result is moved one floating
 *   point number outward on each side and then checked by squaring with
 *   directed rounding (and moved further if the check fails; the number of
 *   such extra moves is printed).  Square roots are taken only of quantities
 *   whose true value is >= 0 (listed in the code); a negative lower end is
 *   raised to 0, a negative upper end gives NaN, and the box then fails.
 *   A product with a NaN (0 times infinity) and a quotient by an interval that
 *   contains 0 give (-inf, +inf).  A NaN lower end of a requirement fails the
 *   box.  The constants b, k, g, ell, h12 are dyadic and exact; the program
 *   checks that.  Other constants (2/3, sqrt(2/3), sqrt 6, 1/(2b), ...) and
 *   the segment ends are enclosed by outward rounding.
 *
 * BUILD AND RUN
 *   cc -O2 -frounding-math -ffp-contract=off \
 *      -o klein64-retention-fifth-threshold-certificate \
 *      klein64-retention-fifth-threshold-certificate.c -lm
 *   ./klein64-retention-fifth-threshold-certificate
 *   Requirements: IEEE 754 binary64 with directed rounding, double expressions
 *   evaluated in double precision (FLT_EVAL_METHOD == 0, e.g. x86-64 SSE2 or
 *   AArch64), a compiler that honours the run-time rounding mode
 *   (-frounding-math) and does not fuse multiplications and additions
 *   (-ffp-contract=off).  Do not use -ffast-math.  The run-time rounding mode
 *   is checked at start; the absence of fused operations is not, and is the
 *   responsibility of the build command.
 *   Exit status: 0 when all 9 runs (3 segments x 3 regions) pass, 1 when a
 *   box fails or a check at start fails, 2 on a usage error.  The program
 *   stops after the first failing run.
 *
 *   Point mode, for comparison with an independent evaluation:
 *     ./klein64-retention-fifth-threshold-certificate --point SEG REGION
 *   reads lines of seven numbers (the region's variables, decimal or C99 hex
 *   floats; hex is exact) from standard input and prints, for each line, the
 *   intervals of the required quantities as hex floats:
 *     main_lo main_hi C_Q_lo C_Q_hi BL_lo BL_hi 2(w-m)_lo 2(w-m)_hi
 *     den_lo den_hi S2_lo S2_hi
 *   (BL_- is printed as 0 0 outside region 1).  SEG is 1..3, REGION 1..3.
 */
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#pragma STDC FENV_ACCESS ON

#if !defined(FLT_EVAL_METHOD) || FLT_EVAL_METHOD != 0
#error "double expressions must be evaluated in double precision (FLT_EVAL_METHOD == 0)"
#endif

#define NVAR 7
#define NSEG 3

/* ---------------------------------------------------------------- intervals */

typedef struct { double lo, hi; } Ivl;

static inline Ivl iv(double lo, double hi) { Ivl r = {lo, hi}; return r; }
static inline Ivl ipt(double a) { return iv(a, a); }

/* lower ends: x op y rounded toward -inf, valid while the mode is FE_UPWARD */
static inline double add_dn(double a, double b) { return -((-a) - b); }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_dn(double a, double b) { return -((-a) / b); }

static inline Ivl iadd(Ivl a, Ivl b) { return iv(add_dn(a.lo, b.lo), a.hi + b.hi); }
static inline Ivl isub(Ivl a, Ivl b) { return iv(-(b.hi - a.lo), a.hi - b.lo); }
static inline Ivl ineg(Ivl a) { return iv(-a.hi, -a.lo); }

static inline Ivl imul(Ivl a, Ivl b) {
    double u1 = a.lo * b.lo, u2 = a.lo * b.hi, u3 = a.hi * b.lo, u4 = a.hi * b.hi;
    double d1 = mul_dn(a.lo, b.lo), d2 = mul_dn(a.lo, b.hi);
    double d3 = mul_dn(a.hi, b.lo), d4 = mul_dn(a.hi, b.hi);
    if (isnan(u1) || isnan(u2) || isnan(u3) || isnan(u4) ||
        isnan(d1) || isnan(d2) || isnan(d3) || isnan(d4))
        return iv(-INFINITY, INFINITY);
    return iv(fmin(fmin(d1, d2), fmin(d3, d4)), fmax(fmax(u1, u2), fmax(u3, u4)));
}

/* square of an interval (tighter than imul(a, a) when a contains 0) */
static inline Ivl isq(Ivl a) {
    if (a.lo >= 0) return iv(mul_dn(a.lo, a.lo), a.hi * a.hi);
    if (a.hi <= 0) return iv(mul_dn(a.hi, a.hi), a.lo * a.lo);
    double t = fmax(-a.lo, a.hi);
    return iv(0.0, t * t);
}

static inline Ivl idiv(Ivl a, Ivl b) {
    if (!(b.lo > 0 || b.hi < 0)) return iv(-INFINITY, INFINITY);
    double u1 = a.lo / b.lo, u2 = a.lo / b.hi, u3 = a.hi / b.lo, u4 = a.hi / b.hi;
    double d1 = div_dn(a.lo, b.lo), d2 = div_dn(a.lo, b.hi);
    double d3 = div_dn(a.hi, b.lo), d4 = div_dn(a.hi, b.hi);
    if (isnan(u1) || isnan(u2) || isnan(u3) || isnan(u4) ||
        isnan(d1) || isnan(d2) || isnan(d3) || isnan(d4))
        return iv(-INFINITY, INFINITY);
    return iv(fmin(fmin(d1, d2), fmin(d3, d4)), fmax(fmax(u1, u2), fmax(u3, u4)));
}

static long long sqrt_extra_moves = 0;

/* largest checked s with s^2 <= a (a >= 0) */
static double sqrt_down(double a) {
    if (a <= 0) return 0.0;
    double s = nextafter(sqrt(a), -INFINITY);
    if (s < 0) s = 0;
    while (s > 0 && s * s > a) {          /* s*s rounded up: s*s <= a is proved */
        s = nextafter(s, -INFINITY);
        sqrt_extra_moves++;
    }
    return s;
}

/* checked s with s^2 >= a (a >= 0) */
static double sqrt_up(double a) {
    if (a == INFINITY) return INFINITY;
    if (a <= 0) return 0.0;
    double s = nextafter(sqrt(a), INFINITY);
    while (mul_dn(s, s) < a) {            /* s*s rounded down: s*s >= a is proved */
        s = nextafter(s, INFINITY);
        sqrt_extra_moves++;
    }
    return s;
}

/* square root of a quantity whose true value is known to be >= 0 */
static Ivl isqrt_nonneg(Ivl a) {
    if (!(a.hi >= 0)) return iv(NAN, NAN);
    return iv(a.lo > 0 ? sqrt_down(a.lo) : 0.0, sqrt_up(a.hi));
}

static inline Ivl iabs(Ivl a) {
    if (a.lo >= 0) return a;
    if (a.hi <= 0) return ineg(a);
    return iv(0.0, fmax(-a.lo, a.hi));
}

/* raise a negative lower end to 0; only for quantities known to be >= 0 */
static inline Ivl nonneg(Ivl a) { return iv(a.lo > 0 ? a.lo : 0.0, a.hi); }

static inline Ivl iscale(double k, Ivl a) { return imul(ipt(k), a); }   /* k exact */
static Ivl ifrac(long p, long q) { return idiv(ipt((double)p), ipt((double)q)); }

/* ---------------------------------------------------------------- constants */

typedef struct {
    long c_lo_n, c_lo_d, c_hi_n, c_hi_d;     /* segment [c_lo, c_hi] */
} Segment;

typedef struct {
    long b_n, b_d, k_n, k_d, g_n, g_d, l_n, l_d, h12_n, h12_d;
    long s_n, s_d;                           /* coefficient of breve s in the potential */
} Constants;

/* Table of Section 7 of the page: three segments, one set of constants. */
static const Segment SEGMENTS[NSEG] = {
    {0, 1, 1, 10},
    {1, 10, 3, 20},
    {3, 20, 1, 5},
};
static const Constants CONST = {11, 16, 20, 1, 33, 32, 4, 1, 9, 4, 1, 2};

static Ivl SQRT_2_3, SQRT_6, ONE_3, TWO_3, FOUR_3, EIGHT_3;
static Ivl B_C, K_C, G_C, ELL_C, H12_C, INV_B, K_OVER_B, S_COEF;

static void set_shared_constants(void) {
    SQRT_2_3 = isqrt_nonneg(ifrac(2, 3));
    SQRT_6 = isqrt_nonneg(ipt(6));
    ONE_3 = ifrac(1, 3);
    TWO_3 = ifrac(2, 3);
    FOUR_3 = ifrac(4, 3);
    EIGHT_3 = ifrac(8, 3);
}

/* returns 0 if b, k, g, ell, h12 are exactly representable */
static int set_constants(const Constants *s) {
    B_C = ifrac(s->b_n, s->b_d);
    K_C = ifrac(s->k_n, s->k_d);
    G_C = ifrac(s->g_n, s->g_d);
    ELL_C = ifrac(s->l_n, s->l_d);
    H12_C = ifrac(s->h12_n, s->h12_d);
    S_COEF = ifrac(s->s_n, s->s_d);
    INV_B = idiv(ipt(1), B_C);
    K_OVER_B = idiv(K_C, B_C);
    return !(B_C.lo == B_C.hi && K_C.lo == K_C.hi && G_C.lo == G_C.hi &&
             ELL_C.lo == ELL_C.hi && H12_C.lo == H12_C.hi);
}

/* L_Q(c) = r_Q(c) - 4, r_Q the positive root of (12-21c^2) r^2 - (48-30c^2) r - 9c^2 */
static Ivl L_Q(Ivl c) {
    Ivl c2 = isq(c);
    Ivl lead = isub(ipt(12), iscale(21, c2));
    Ivl mid = isub(ipt(48), iscale(30, c2));
    Ivl disc = iadd(isq(mid), imul(iscale(36, c2), lead));     /* > 0 */
    Ivl r = idiv(iadd(mid, isqrt_nonneg(disc)), iscale(2, lead));
    return isub(r, ipt(4));
}

/* s_max(c) = L_Q (1 + c^2 z_max)/(z_max - s_coef/b), z_max = 4 + L_Q (Section 6) */
static Ivl s_max_of(Ivl c) {
    Ivl LQ = L_Q(c);
    Ivl z = iadd(LQ, ipt(4));
    Ivl u = imul(isq(c), z);
    return idiv(imul(LQ, iadd(ipt(1), u)), isub(z, idiv(S_COEF, B_C)));
}

/* ---------------------------------------------------------- page quantities */

/* Quantities shared by the three regions, from the page variables
 * c, w, x (= breve x), m, y (= tilde y), theta (= theta_perp), nu_o.         */
typedef struct {
    Ivl w, nu, g_nu, r2y;      /* r2y = |r|^2/y^2 = (1 - theta^2)/2           */
    Ivl d2y;                   /* d/y^2 = r2y/2 - theta^2/4                   */
    Ivl p;                     /* p = sqrt(varpi^2 + |r|^2)                   */
    Ivl a_G;                   /* b (1 - c^2) nu                              */
    Ivl den;                   /* a_G - a_Y eps^2,  a_Y = h12 k c^3 x p       */
    Ivl F_Q;                   /* (2w + 2m)^2 - x^2                           */
    Ivl C_Q;                   /* 1 - g nu b + b c^2 F_Q / nu                 */
    Ivl BL;                    /* BL_- = 1 + w - 1/b - c^2 F_Q / nu           */
    Ivl S2;                    /* 2 - g nu + L/4 = 1 + w - g nu               */
    Ivl two_w_m;               /* 2(w - m)                                    */
    Ivl yplus_y2;              /* (y_+/y)^2                                   */
} Common;

static Common common(Ivl c, Ivl wm1, Ivl x, Ivl m, Ivl y, Ivl theta, Ivl nu_o) {
    Common o;
    Ivl w = iadd(wm1, ipt(1));
    Ivl c2 = isq(c), eps = isub(ipt(1), c), th2 = isq(theta);
    Ivl nu = iadd(iadd(iscale(4, isq(x)), ipt(1)), nu_o);      /* nu_beta + nu_o */
    Ivl r2y = nonneg(iscale(0.5, isub(ipt(1), th2)));          /* theta <= 1 */
    Ivl ry = isqrt_nonneg(r2y);                                 /* |r|/y      */
    Ivl y2 = isq(y);
    Ivl r2 = imul(y2, r2y);                                     /* |r|^2      */
    Ivl varpi = iadd(iadd(w, ipt(1)), iscale(3, m));
    Ivl p2 = iadd(isq(varpi), r2);
    Ivl p = isqrt_nonneg(p2);                                   /* p^2 >= 0   */
    Ivl zeta = iadd(iadd(iscale(2, imul(w, m)), iscale(2, isq(m))), isq(x));
    Ivl d2y = isub(iscale(0.5, r2y), iscale(0.25, th2));
    Ivl zeta_hat = iadd(zeta, imul(ONE_3, imul(y2, d2y)));
    Ivl B = iscale(2, iadd(w, m));                              /* 2w + 2m    */
    /* j_1/y = (|r|/y) (B (varpi^2 - |r|^2) - 4 zeta_hat varpi) / p^2          */
    Ivl j1y = idiv(imul(ry, isub(imul(B, isub(isq(varpi), r2)),
                                 iscale(4, imul(zeta_hat, varpi)))), p2);
    /* j_2/y = y (|r|^2/y^2) (4 zeta_hat - 2 varpi B) / p^2                    */
    Ivl j2y = idiv(imul(imul(y, r2y), isub(iscale(4, zeta_hat),
                                           iscale(2, imul(varpi, B)))), p2);
    /* j_0 = (3 zeta_hat varpi^2 + 2 B varpi |r|^2 - zeta_hat |r|^2) / p^2     */
    Ivl j0 = idiv(isub(iadd(iscale(3, imul(zeta_hat, isq(varpi))),
                            iscale(2, imul(imul(B, varpi), r2))),
                       imul(zeta_hat, r2)), p2);
    Ivl two_w_m = iscale(2, isub(w, m));
    /* y_1^2/y^2 = 2 (j1/y)^2 + 2/3 (j2/y)^2 + (2w-2m)^2 theta^2
     *           + 8/3 (2w-2m) sqrt(2/3) theta y (|r|^2/y^2) |j_0| / p^2       */
    Ivl y1y2 = iadd(iadd(iscale(2, isq(j1y)), imul(TWO_3, isq(j2y))),
                    imul(isq(two_w_m), th2));
    y1y2 = iadd(y1y2, idiv(imul(imul(EIGHT_3, two_w_m), imul(imul(SQRT_2_3, theta),
                                                            imul(imul(y, r2y), iabs(j0)))), p2));
    /* y_2/y = y sqrt(4/3 theta^2 r2y + (sqrt(2/3) r2y + theta^2/sqrt 6)^2)    */
    Ivl f = iadd(imul(SQRT_2_3, r2y), idiv(th2, SQRT_6));
    Ivl y2y = imul(y, isqrt_nonneg(iadd(imul(FOUR_3, imul(th2, r2y)), isq(f))));
    /* y_1^2 >= 0 holds when 2(w-m) >= 0, which a passing box guarantees       */
    Ivl yplus_y = iadd(isqrt_nonneg(nonneg(y1y2)), y2y);
    Ivl a_G = imul(imul(B_C, isub(ipt(1), c2)), nu);
    Ivl a_Y_eps2 = imul(H12_C, imul(imul(imul(imul(K_C, imul(c2, c)), x), p), isq(eps)));
    Ivl F_Q = isub(isq(B), isq(x));
    o.w = w; o.nu = nu; o.g_nu = imul(G_C, nu); o.r2y = r2y; o.d2y = d2y; o.p = p;
    o.a_G = a_G;
    o.den = isub(a_G, a_Y_eps2);
    o.F_Q = F_Q;
    o.C_Q = iadd(isub(ipt(1), imul(o.g_nu, B_C)), idiv(imul(imul(B_C, c2), F_Q), nu));
    o.BL = isub(isub(iadd(ipt(2), wm1), INV_B), idiv(imul(c2, F_Q), nu));   /* 1 + w = 2 + (w-1) */
    o.S2 = iadd(isub(ipt(2), o.g_nu), wm1);                     /* 2 - g nu + L/4 */
    o.two_w_m = two_w_m;
    o.yplus_y2 = isq(yplus_y);
    return o;
}

/* Cre / (k c^2 x y^2) = h12 c^3 p a_G (y_+/y)^2 / (den nu^2) */
static Ivl cre_unit(Ivl c, const Common *o) {
    Ivl c3 = imul(isq(c), c);
    return imul(H12_C, idiv(imul(imul(imul(c3, o->p), o->yplus_y2), o->a_G),
                            imul(o->den, isq(o->nu))));
}

/* The bracket of R divided by y^2:
 *   -(20wm + 4m^2 + x^2) theta^2 + (8wm + 8m^2 - 6x^2) |r|^2/y^2
 *   - (12w + 4m) sqrt(2/3) theta y |r|^2/y^2 - (4w - 4m) theta^3 y / sqrt 6
 *   + 4/3 y^2 (d/y^2)^2                                                       */
static Ivl bracket_over_y2(const Common *o, Ivl x, Ivl m, Ivl y, Ivl theta) {
    Ivl w = o->w, th2 = isq(theta);
    Ivl t1 = ineg(imul(iadd(iadd(iscale(20, imul(w, m)), iscale(4, isq(m))), isq(x)), th2));
    Ivl t2 = imul(isub(iadd(iscale(8, imul(w, m)), iscale(8, isq(m))), iscale(6, isq(x))), o->r2y);
    Ivl t3 = ineg(imul(imul(iadd(iscale(12, w), iscale(4, m)), SQRT_2_3),
                       imul(imul(theta, y), o->r2y)));
    Ivl t4 = ineg(idiv(imul(iscale(4, isub(w, m)), imul(imul(th2, theta), y)), SQRT_6));
    Ivl t5 = imul(FOUR_3, imul(isq(y), isq(o->d2y)));
    return iadd(iadd(iadd(iadd(t1, t2), t3), t4), t5);
}

/* The same bracket divided by x y^2, in region-1 variables (m = s x, y = psi x):
 *   -(20 w s + 4 s^2 x + x) theta^2 + (8 w s + 8 s^2 x - 6x) |r|^2/y^2
 *   - (12w + 4m) sqrt(2/3) theta psi |r|^2/y^2 - (4w - 4m) theta^3 psi/sqrt 6
 *   + 4/3 psi^2 x (d/y^2)^2                                                   */
static Ivl bracket_over_xy2(const Common *o, Ivl x, Ivl m, Ivl s, Ivl psi, Ivl theta) {
    Ivl w = o->w, th2 = isq(theta);
    Ivl t1 = ineg(imul(iadd(iadd(iscale(20, imul(w, s)), iscale(4, imul(isq(s), x))), x), th2));
    Ivl t2 = imul(isub(iadd(iscale(8, imul(w, s)), iscale(8, imul(isq(s), x))), iscale(6, x)), o->r2y);
    Ivl t3 = ineg(imul(imul(iadd(iscale(12, w), iscale(4, m)), SQRT_2_3),
                       imul(imul(theta, psi), o->r2y)));
    Ivl t4 = ineg(idiv(imul(iscale(4, isub(w, m)), imul(imul(th2, theta), psi)), SQRT_6));
    Ivl t5 = imul(FOUR_3, imul(imul(isq(psi), x), isq(o->d2y)));
    return iadd(iadd(iadd(iadd(t1, t2), t3), t4), t5);
}

typedef struct { Ivl main, C_Q, BL, two_w_m, den, S2; int has_BL; } Req;

static int REGION;   /* 1, 2, 3 */

/* region 1: v = (c, w-1, xh, s, psi, theta, nu_o);
 * main = [R/(x y^2) + C_Q phi + L max(min(BL_-, S2), 0)/(x y^2)]/c^2          */
static Req region1(const Ivl *v) {
    Ivl c = v[0], wm1 = v[1], xh = v[2], s = v[3], psi = v[4], th = v[5];
    Ivl x = imul(c, xh), m = imul(s, x), y = imul(psi, x);
    Common o = common(c, wm1, x, m, y, th, v[6]);
    /* R/(x y^2 c^2) = b/nu * bracket/(x y^2) + g nu k - k Cre/(k c^2 x y^2) */
    Ivl val = iadd(imul(idiv(B_C, o.nu), bracket_over_xy2(&o, x, m, s, psi, th)),
                   isub(imul(o.g_nu, K_C), imul(K_C, cre_unit(c, &o))));
    /* phi/c^2: k/b where Q_beta < 0, min(k/b, Q_beta/(c^2 x y^2)) where Q_beta >= 0;
     * Q_beta/x^2 = 12(s^2 - 1) + psi^2, c^2 x y^2/x^2 = c^3 xh psi^2           */
    Ivl Qx = iadd(iscale(12, isub(isq(s), ipt(1))), isq(psi));
    Ivl dd = imul(imul(isq(psi), xh), imul(isq(c), c));
    double ratio_lo = 0.0;
    if (Qx.lo > 0 && dd.hi > 0) ratio_lo = div_dn(Qx.lo, dd.hi);
    if (Qx.lo > 0 && dd.hi == 0) ratio_lo = INFINITY;     /* degenerate box */
    double phi_lo = fmin(K_OVER_B.lo, ratio_lo);
    if (Qx.hi < 0) phi_lo = K_OVER_B.lo;
    /* upper end: k/b, or Q_beta/(c^2 x y^2) <= Qx.hi/dd.lo where Q_beta >= 0 */
    double phi_hi = K_OVER_B.hi;
    if (Qx.lo >= 0 && dd.lo > 0) phi_hi = fmin(phi_hi, Qx.hi / dd.lo);
    Ivl phi = iv(phi_lo, phi_hi);
    /* lower end C_Q.lo * phi.lo is valid when C_Q >= 0 and phi >= 0 on the box;
     * otherwise the box fails on C_Q and the lower end is set to -inf          */
    Ivl cphi = imul(o.C_Q, phi);
    cphi.lo = o.C_Q.lo >= 0 ? mul_dn(o.C_Q.lo, phi.lo) : -INFINITY;
    /* L term / c^2 = 4 (w-1) max(min(BL_-, S2), 0) / (c^5 psi^2 xh^3);
     * every factor is >= 0 (w-1 >= 0 on the box)                             */
    Ivl dd5 = imul(imul(isq(psi), imul(isq(xh), xh)), imul(isq(isq(c)), c));
    double mn_lo = fmin(o.BL.lo, o.S2.lo);
    double mn_hi = fmax(fmin(o.BL.hi, o.S2.hi), 0.0);
    Ivl Lt;
    if (mn_lo >= 0 && dd5.hi > 0) Lt.lo = div_dn(mul_dn(4.0 * wm1.lo, mn_lo), dd5.hi);
    else if (mn_lo >= 0) Lt.lo = 0.0;
    else Lt.lo = -INFINITY;                 /* the box fails on BL_- or S2 */
    Lt.hi = dd5.lo > 0 ? (4.0 * wm1.hi * mn_hi) / dd5.lo : INFINITY;
    if (isnan(Lt.hi)) Lt.hi = INFINITY;
    Req r;
    r.main = iadd(iadd(val, cphi), Lt);
    r.C_Q = o.C_Q; r.BL = o.BL; r.two_w_m = o.two_w_m; r.den = o.den; r.S2 = o.S2; r.has_BL = 1;
    return r;
}

/* x/c in region 2, intersected with x/c <= sqrt(w) */
static Ivl region2_xh(Ivl w, Ivl yh, Ivl xi) {
    Ivl xh = imul(xi, yh);
    Ivl cap = isqrt_nonneg(w);
    if (xh.hi > cap.hi) xh.hi = cap.hi;
    if (xh.lo > xh.hi) xh.lo = xh.hi;   /* only on boxes already discarded */
    return xh;
}

/* region 2: v = (c, w-1, yh, xi, mh, theta, nu_o);
 * main = C_Q (1 - 12 xi^2 + 12 mh^2/yh^2) + R/y^2                           */
static Req region2(const Ivl *v) {
    Ivl c = v[0], w = iadd(v[1], ipt(1)), yh = v[2], xi = v[3], mh = v[4], th = v[5];
    Ivl xh = region2_xh(w, yh, xi);
    Ivl y = imul(c, yh), x = imul(c, xh), m = imul(c, mh);
    Common o = common(c, v[1], x, m, y, th, v[6]);
    Ivl kc2 = imul(K_C, isq(c));
    /* R/y^2 = b c^2/nu * bracket/y^2 + k c^2 x (g nu - Cre/(k c^2 x y^2)) */
    Ivl Ry = iadd(imul(idiv(imul(B_C, isq(c)), o.nu), bracket_over_y2(&o, x, m, y, th)),
                  imul(imul(kc2, x), isub(o.g_nu, cre_unit(c, &o))));
    /* q = 1 - 12 xi^2 + 12 mh^2/yh^2 >= 1 - 12/ell^2 >= 0 on region 2 */
    Ivl mh2 = isq(mh), yh2 = isq(yh);
    double ratio_lo = 0.0, ratio_hi = INFINITY;
    if (mh2.lo > 0 && yh2.hi > 0) ratio_lo = div_dn(mul_dn(12.0, mh2.lo), yh2.hi);
    if (ratio_lo < 0) ratio_lo = 0;
    if (yh2.lo > 0) ratio_hi = (12.0 * mh2.hi) / yh2.lo;
    Ivl base = isub(ipt(1), iscale(12, isq(xi)));
    Ivl q = iv(add_dn(base.lo, ratio_lo), base.hi + ratio_hi);
    if (q.lo < 0) q.lo = 0;
    Ivl cq = imul(o.C_Q, q);
    cq.lo = o.C_Q.lo >= 0 ? mul_dn(o.C_Q.lo, q.lo) : -INFINITY;   /* q.lo >= 0 */
    Req r;
    r.main = iadd(cq, Ry);
    r.C_Q = o.C_Q; r.two_w_m = o.two_w_m; r.den = o.den; r.S2 = o.S2; r.has_BL = 0; r.BL = iv(0, 0);
    return r;
}

/* region 3: v = (c, w-1, xh, mh, psi, theta, nu_o); main = C_Q + R/y^2 */
static Req region3(const Ivl *v) {
    Ivl c = v[0], xh = v[2], mh = v[3], psi = v[4], th = v[5];
    Ivl x = imul(c, xh), m = imul(c, mh), y = imul(psi, x);
    Common o = common(c, v[1], x, m, y, th, v[6]);
    Ivl kc2 = imul(K_C, isq(c));
    Ivl Ry = iadd(imul(idiv(imul(B_C, isq(c)), o.nu), bracket_over_y2(&o, x, m, y, th)),
                  imul(imul(kc2, x), isub(o.g_nu, cre_unit(c, &o))));
    Req r;
    r.main = iadd(o.C_Q, Ry);
    r.C_Q = o.C_Q; r.two_w_m = o.two_w_m; r.den = o.den; r.S2 = o.S2; r.has_BL = 0; r.BL = iv(0, 0);
    return r;
}

static Req evaluate(const Ivl *v) {
    return REGION == 1 ? region1(v) : REGION == 2 ? region2(v) : region3(v);
}

/* 1 if the box contains no admissible point (see the header) */
static int is_empty(const Ivl *v) {
    Ivl c = v[0], wm1 = v[1], w = iadd(wm1, ipt(1));
    Ivl xh, x, m, y;
    if (REGION == 1) {
        xh = v[2]; x = imul(c, xh); m = imul(v[3], x); y = imul(v[4], x);
    } else if (REGION == 2) {
        Ivl xh0 = imul(v[3], v[2]);
        if (isub(isqrt_nonneg(w), xh0).hi < 0) return 1;            /* sqrt(w) - xh */
        xh = region2_xh(w, v[2], v[3]);
        x = imul(c, xh); m = imul(c, v[4]); y = imul(c, v[2]);
    } else {
        xh = v[2]; x = imul(c, xh); m = imul(c, v[3]); y = imul(v[4], x);
        if (isub(isq(v[3]), isq(xh)).hi < 0) return 1;              /* mh^2 - xh^2 */
    }
    Ivl LQ = L_Q(c);
    Ivl L = iscale(4, wm1);
    if (isub(LQ, L).hi < 0) return 1;                                /* (W1) */
    if (isub(w, isq(xh)).hi < 0) return 1;                           /* (W2) */
    if (isub(iadd(w, iscale(3, m)), iscale(4, imul(c, isq(xh)))).hi < 0) return 1;  /* (W3) */
    Ivl nu_beta = iadd(iscale(4, isq(x)), ipt(1));
    Ivl Qb = iadd(iscale(12, isub(isq(m), isq(x))), isq(y));
    Ivl w4 = isub(isub(isub(imul(LQ, nu_beta), iscale(2, L)), iscale(0.25, isq(L))), Qb);
    if (w4.hi < 0) return 1;                                         /* (W4) */
    return 0;
}

/* smallest lower end among the requirements (den counted as required > 0) */
static double score(const Ivl *v, int *pass) {
    Req r = evaluate(v);
    double t[6] = { r.main.lo, r.C_Q.lo, r.two_w_m.lo, r.den.lo,
                    r.has_BL ? r.BL.lo : INFINITY, r.S2.lo };
    double s = INFINITY;
    for (int i = 0; i < 6; i++) { double z = isnan(t[i]) ? -INFINITY : t[i]; if (z < s) s = z; }
    *pass = (r.main.lo >= 0) && (r.C_Q.lo >= 0) && (r.two_w_m.lo >= 0) && (r.den.lo > 0) &&
            (!r.has_BL || r.BL.lo >= 0) && (r.S2.lo >= 0);
    return s;
}

/* -------------------------------------------------------------- initial box */

typedef struct { Ivl v[NVAR]; int depth; } Box;

/* returns 0 on success, 1 if a precondition from (S1) fails */
static int initial_box(const Segment *sg, Box *b0, double bounds[5]) {
    Ivl c_lo = ifrac(sg->c_lo_n, sg->c_lo_d), c_hi = ifrac(sg->c_hi_n, sg->c_hi_d);
    Ivl c_seg = iv(c_lo.lo, c_hi.hi);                  /* outward */
    Ivl cbar = ipt(c_hi.hi);                           /* >= right end */
    Ivl cbar2 = isq(cbar);
    if (!(isq(ELL_C).lo >= 12)) { printf("  precondition ell^2 >= 12 fails\n"); return 1; }
    if (!(isub(ipt(12), iscale(21, cbar2)).lo > 0)) { printf("  precondition 12 - 21 c^2 > 0 fails\n"); return 1; }
    if (!(isub(ipt(48), iscale(138, cbar2)).lo > 0)) { printf("  precondition 48 - 138 c^2 > 0 fails\n"); return 1; }
    if (!(B_C.lo >= 0.5)) { printf("  precondition b >= 1/2 fails\n"); return 1; }
    if (!(G_C.lo > 1)) { printf("  precondition g > 1 fails\n"); return 1; }
    Ivl zden = isub(iadd(L_Q(cbar), ipt(4)), idiv(S_COEF, B_C));
    if (!(zden.lo > 0)) { printf("  precondition z_max - 1/(2b) > 0 fails\n"); return 1; }
    Ivl wm1_max = iscale(0.25, L_Q(cbar));             /* L_Q increasing: Fact 2 */
    Ivl w_max = iadd(ipt(1), ipt(wm1_max.hi));
    Ivl xh_max = isqrt_nonneg(w_max);
    Ivl lq_c2 = idiv(ipt(225), isub(ipt(48), iscale(138, cbar2)));   /* >= L_Q(c)/c^2: Fact 2 */
    Ivl nu_max = iadd(ipt(1), imul(iscale(4, cbar2), w_max));
    Ivl mh_max = isqrt_nonneg(iadd(idiv(imul(lq_c2, nu_max), ipt(12)), w_max));
    Ivl yh_max = isqrt_nonneg(iadd(imul(lq_c2, nu_max), iscale(12, w_max)));
    Ivl s_max = s_max_of(cbar);                        /* s_max increasing: Section 6 */
    Ivl inv_ell = idiv(ipt(1), ELL_C);
    b0->depth = 0;
    b0->v[0] = c_seg;
    b0->v[1] = iv(0, wm1_max.hi);
    b0->v[5] = iv(0, 1);
    b0->v[6] = iv(-s_max.hi, 0);
    if (REGION == 1) {
        b0->v[2] = iv(0, xh_max.hi); b0->v[3] = iv(-1, 1); b0->v[4] = iv(0, ELL_C.hi);
    } else if (REGION == 2) {
        b0->v[2] = iv(0, yh_max.hi); b0->v[3] = iv(0, inv_ell.hi); b0->v[4] = iv(-mh_max.hi, mh_max.hi);
    } else {
        b0->v[2] = iv(0, xh_max.hi); b0->v[3] = iv(-mh_max.hi, mh_max.hi); b0->v[4] = iv(0, ELL_C.hi);
    }
    bounds[0] = wm1_max.hi; bounds[1] = xh_max.hi; bounds[2] = yh_max.hi; bounds[3] = mh_max.hi;
    bounds[4] = s_max.hi;
    return 0;
}

/* ------------------------------------------------------------ branch and bound */

typedef struct { long long evaluated, passed, empty, failed; int max_depth; } Stats;

#define MAX_DEPTH 80

static Stats run(const Box *b0) {
    Stats st = {0, 0, 0, 0, 0};
    double w0[NVAR];
    for (int i = 0; i < NVAR; i++) w0[i] = b0->v[i].hi - b0->v[i].lo;
    if (w0[6] == 0) w0[6] = 1;
    size_t cap = 1 << 16, n = 0;
    Box *stack = malloc(cap * sizeof(Box));
    if (!stack) { fprintf(stderr, "out of memory\n"); exit(1); }
    stack[n++] = *b0;
    while (n) {
        Box B = stack[--n];
        if (B.depth > st.max_depth) st.max_depth = B.depth;
        st.evaluated++;
        if (is_empty(B.v)) { st.empty++; continue; }
        int pass;
        double sc = score(B.v, &pass);
        if (pass) { st.passed++; continue; }
        if (B.depth >= MAX_DEPTH) {
            st.failed++;
            if (st.failed <= 3) {
                printf("  FAILED box (smallest lower end %.3g):", sc);
                for (int i = 0; i < NVAR; i++) printf(" [%.10g, %.10g]", B.v[i].lo, B.v[i].hi);
                printf("\n");
            }
            if (st.failed >= 20) break;
            continue;
        }
        /* split direction: by default the widest variable relative to the
         * initial box; at even depth try all seven and keep the one whose
         * worse half has the largest smallest lower end                        */
        int dir = 0;
        double best_rel = -1;
        for (int j = 0; j < NVAR; j++) {
            double rel = (B.v[j].hi - B.v[j].lo) / w0[j];
            if (rel > best_rel) { best_rel = rel; dir = j; }
        }
        if (B.depth % 2 == 0) {
            double best = -INFINITY;
            for (int j = 0; j < NVAR; j++) {
                if (B.v[j].hi - B.v[j].lo <= 0) continue;
                double mid = 0.5 * (B.v[j].lo + B.v[j].hi);
                Box h1 = B, h2 = B;
                h1.v[j].hi = mid; h2.v[j].lo = mid;
                int p1, p2;
                double s1 = is_empty(h1.v) ? INFINITY : score(h1.v, &p1);
                double s2 = is_empty(h2.v) ? INFINITY : score(h2.v, &p2);
                st.evaluated += 2;
                double worse = fmin(s1, s2) + 1e-12 * (B.v[j].hi - B.v[j].lo) / w0[j];
                if (worse > best) { best = worse; dir = j; }
            }
        }
        double mid = 0.5 * (B.v[dir].lo + B.v[dir].hi);
        if (!(mid > B.v[dir].lo && mid < B.v[dir].hi)) {      /* cannot bisect */
            st.failed++;
            if (st.failed >= 20) break;
            continue;
        }
        Box h1 = B, h2 = B;
        h1.v[dir].hi = mid; h2.v[dir].lo = mid;
        h1.depth = h2.depth = B.depth + 1;
        if (n + 2 > cap) {
            cap *= 2;
            Box *t = realloc(stack, cap * sizeof(Box));
            if (!t) { fprintf(stderr, "out of memory\n"); exit(1); }
            stack = t;
        }
        stack[n++] = h1;
        stack[n++] = h2;
    }
    free(stack);
    return st;
}

/* ------------------------------------------------------------------ checks */

static int rounding_mode_ok(void) {
    volatile double one = 1.0, three = 3.0, tiny = 1e-300;
    double up = one / three, dn = div_dn(one, three);
    double s_up = one + tiny, s_dn = add_dn(one, -tiny);
    return fegetround() == FE_UPWARD && up != dn && up > dn && s_up > 1.0 && s_dn < 1.0;
}

static void print_frac(long n, long d) {
    if (d == 1) printf("%ld", n); else printf("%ld/%ld", n, d);
}

static int point_mode(int seg, int region) {
    if (seg < 1 || seg > NSEG || region < 1 || region > 3) return 2;
    (void)seg;                      /* the constants are the same on all segments */
    REGION = region;
    if (set_constants(&CONST)) return 1;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        double z[NVAR];
        char *p = line, *e;
        int k;
        for (k = 0; k < NVAR; k++) {
            z[k] = strtod(p, &e);
            if (e == p) break;
            p = e;
        }
        if (k < NVAR) continue;
        Ivl v[NVAR];
        for (int i = 0; i < NVAR; i++) v[i] = ipt(z[i]);
        Req r = evaluate(v);
        printf("%a %a %a %a %a %a %a %a %a %a %a %a\n", r.main.lo, r.main.hi, r.C_Q.lo, r.C_Q.hi,
               r.has_BL ? r.BL.lo : 0.0, r.has_BL ? r.BL.hi : 0.0,
               r.two_w_m.lo, r.two_w_m.hi, r.den.lo, r.den.hi, r.S2.lo, r.S2.hi);
    }
    return 0;
}

int main(int argc, char **argv) {
    if (fesetround(FE_UPWARD) != 0 || !rounding_mode_ok()) {
        fprintf(stderr, "error: the rounding mode toward +infinity is not in effect; "
                        "build with -frounding-math -ffp-contract=off on IEEE 754 hardware\n");
        return 1;
    }
    set_shared_constants();
    if (argc == 4 && !strcmp(argv[1], "--point"))
        return point_mode(atoi(argv[2]), atoi(argv[3]));
    if (argc != 1) {
        fprintf(stderr, "usage: %s            (run the certificate)\n"
                        "       %s --point SEG REGION   (points from standard input)\n",
                argv[0], argv[0]);
        return 2;
    }
    printf("Interval certificate of Appendix J.5.24, Section 7: 3 segments x 3 regions\n");
    printf("rounding mode toward +infinity: checked\n");
    if (set_constants(&CONST)) {
        printf("constants are not exactly representable\n");
        printf("summary: CERTIFICATE FAILS\n");
        return 1;
    }
    printf("constants: b = "); print_frac(CONST.b_n, CONST.b_d);
    printf("  k = "); print_frac(CONST.k_n, CONST.k_d);
    printf("  g = "); print_frac(CONST.g_n, CONST.g_d);
    printf("  ell = "); print_frac(CONST.l_n, CONST.l_d);
    printf("  h12 = "); print_frac(CONST.h12_n, CONST.h12_d);
    printf("  (coefficient of breve s: "); print_frac(CONST.s_n, CONST.s_d); printf(")\n");
    clock_t t_all = clock();
    int runs = 0, runs_passed = 0, stop = 0;
    long long total_boxes = 0;
    for (int s = 0; s < NSEG && !stop; s++) {
        const Segment *sg = &SEGMENTS[s];
        printf("segment [");
        print_frac(sg->c_lo_n, sg->c_lo_d); printf(", "); print_frac(sg->c_hi_n, sg->c_hi_d);
        printf("]\n");
        for (int reg = 1; reg <= 3; reg++) {
            REGION = reg;
            Box b0;
            double bnd[5];
            runs++;
            if (initial_box(sg, &b0, bnd)) {
                printf("  region %d: FAIL (precondition)\n", reg);
                stop = 1;
                break;
            }
            if (reg == 1)
                printf("  initial box upper ends: w-1 %.16g  x/c %.16g  y/c %.16g  m/c %.16g  "
                       "-nu_o %.16g\n", bnd[0], bnd[1], bnd[2], bnd[3], bnd[4]);
            clock_t t0 = clock();
            Stats st = run(&b0);
            double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
            int ok = st.failed == 0;
            total_boxes += st.evaluated;
            if (ok) runs_passed++;
            printf("  region %d: boxes %lld, passed leaves %lld, empty leaves %lld, "
                   "max depth %d, failed %lld, %.1f s  %s\n",
                   reg, st.evaluated, st.passed, st.empty, st.max_depth, st.failed, secs,
                   ok ? "PASS" : "FAIL");
            fflush(stdout);
            if (!ok) { stop = 1; break; }
        }
    }
    if (stop) printf("stopped after the first failing run\n");
    double secs = (double)(clock() - t_all) / CLOCKS_PER_SEC;
    printf("square-root enclosures moved beyond the neighbouring floats: %lld times\n",
           sqrt_extra_moves);
    int all = runs_passed == runs && runs == 3 * NSEG;
    printf("summary: %d of %d runs pass, %lld boxes in total, %.1f s: %s\n",
           runs_passed, 3 * NSEG, total_boxes, secs,
           all ? "CERTIFICATE HOLDS" : "CERTIFICATE FAILS");
    return all ? 0 : 1;
}
