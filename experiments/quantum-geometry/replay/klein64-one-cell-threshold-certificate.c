/*
 * Interval-arithmetic certificate for Appendix J.5.23 ("one cell in the
 * second share: the pure-state threshold up to retention 7/20").
 *
 * WHAT IS VERIFIED
 *   Section 7 of the page ("Certificate") lists, for each of five segments of
 *   the retention c and each of three regions, scalar inequalities that must
 *   hold at every point of the region satisfying the window constraints
 *   (W1)-(W4) of Lemma 5.  This program checks exactly that list:
 *     region 1:  [R/(x y^2) + C_Q phi]/c^2 >= 0,  C_Q >= 0,  BL_- >= 0,
 *                2(w-m) >= 0,  den > 0;
 *     region 2:  C_Q (1 - 12 xi^2 + 12 m^2/y^2) + R/y^2 >= 0,  C_Q >= 0,
 *                2(w-m) >= 0,  den > 0;
 *     region 3:  C_Q + R/y^2 >= 0,  C_Q >= 0,  2(w-m) >= 0,  den > 0.
 *   Here x = breve x, y = tilde y, theta = theta_perp, and R, C_Q, BL_-, den,
 *   phi, nu, varpi, p, d, zeta_hat, F_Q, j_0, j_1, j_2, y_1, y_2, y_+, a_G,
 *   a_Y, Cre are the quantities of Sections 3 to 6 of the page, written as
 *   functions of six variables with
 *     nu = 1 + 4x^2,  varpi = w + 1 + 3m,  |r|^2 = y^2 (1 - theta^2)/2,
 *     ||R_perp|| = theta y,  p^2 = varpi^2 + |r|^2.
 *   The constants b, k, g, ell of the five segments are those of the table in
 *   Section 7; the initial boxes are computed here, with outward rounding,
 *   from the formulas at the end of Section 6 and in Section 7.
 *
 *   What the certificate proves: these scalar inequalities hold on the listed
 *   regions.  The theorem of the page also needs the paper arguments of the
 *   page, which this program does NOT check: Facts 1 to 4, Lemmas 1 to 6 and
 *   the proof in Section 8 (that the scalar lower bound E_- of Lemma 4 bounds
 *   the true one-beat difference, that (W1)-(W4) hold along a trajectory that
 *   stays in the window, that the three regions cover all points, the side
 *   conditions (A1)-(A3) other than the parts listed below, and the induction).
 *   The identities of Lemmas 1-3 and Fact 4 and the exact side conditions are
 *   replayed separately by klein64-one-cell-threshold-identities.py.
 *   Before the boxes, the program checks the parts of (A1) on which the
 *   initial boxes and the region split rely: ell^2 >= 12, 12 - 21 cbar^2 > 0,
 *   48 - 138 cbar^2 > 0 (cbar = right end of the segment), b >= 1/2, g > 1.
 *
 * VARIABLES AND INITIAL BOXES (page, Section 7)
 *   region 1: c, w-1, xh = x/c, s = m/x (varsigma), psi = y/x, theta;
 *             w-1 in [0, L_Q(cbar)/4], xh in [0, sqrt(w_max)], s in [-1,1],
 *             psi in [0, ell], theta in [0,1].
 *   region 2: c, w-1, yh = y/c, xi = x/y, mh = m/c, theta;
 *             yh in [0, yh_max], xi in [0, 1/ell], mh in [-mh_max, mh_max];
 *             xh = xi*yh is intersected with xh <= sqrt(w).
 *   region 3: c, w-1, xh, mh, psi, theta, with the ranges above.
 *   w_max = 1 + L_Q(cbar)/4,
 *   yh_max^2 = 225/(48 - 138 cbar^2) (1 + 4 cbar^2 w_max) + 12 w_max,
 *   mh_max^2 = 225/(48 - 138 cbar^2) (1 + 4 cbar^2 w_max)/12 + w_max.
 *   L_Q(c) = r_Q(c) - 4 with
 *   r_Q = (48 - 30c^2 + sqrt((48-30c^2)^2 + 36c^2(12-21c^2))) / (2(12-21c^2)).
 *   All of these are evaluated in interval arithmetic; the upper end is used.
 *   The upper end of c is rounded up, and L_Q is increasing (Fact 3 (i)),
 *   48 - 138c^2 decreasing, so the bounds only get larger.
 *
 * DISCARDING EMPTY BOXES
 *   A box is discarded when the interval upper end of one of the following
 *   quantities is negative; each is >= 0 at every admissible point:
 *     (W1)  L_Q(c) - L,                 L = 4(w-1);
 *     (W2)  w - xh^2                    (x^2 <= c^2 w);
 *     (W3)  w + 3m - 4x^2/c             (computed as w + 3m - 4 c xh^2);
 *     (W4)  L_Q(c) nu - 2L - L^2/4 - Q, Q = 12(m^2 - x^2) + y^2 (Lemma 2);
 *     region 2: sqrt(w) - xh            (from (W2));
 *     region 3: mh^2 - xh^2             (region 3 is |m| > x).
 *   No other constraint is used.  Region 1 (|m| <= x, y <= ell x) and the
 *   ranges xi <= 1/ell, psi <= ell are built into the boxes.
 *
 * PASSING
 *   A box passes when the lower end of every required quantity is >= 0 and
 *   the lower end of den is > 0.  Otherwise it is bisected in one variable and
 *   both halves are processed (depth limit 80).  The certificate holds when
 *   every box ends as passed or discarded; any box at the depth limit, or any
 *   box that cannot be bisected, is counted as a failure.
 *   In region 1, phi/c^2 is bounded below by min(k/b, max(Q,0)/(c^2 x y^2))
 *   (= max(Q/x^2,0)/(c^3 xh psi^2)), and by k/b when Q < 0 on the whole box;
 *   it is bounded above by k/b (and by Q/(c^2 x y^2) where Q >= 0 on the
 *   whole box; this only matters in point mode).  In region 2, 1 - 12 xi^2 + 12 mh^2/yh^2 is
 *   bounded below by max(0, lower end), since it is >= 1 - 12/ell^2 >= 0 on
 *   region 2.  The bisection direction affects only the number of boxes.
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
 *   box.  The constants b, k, g, ell are dyadic and exact; the program checks
 *   that.  Other constants (2/3, sqrt(2/3), sqrt 6, ...) and the segment ends
 *   are enclosed by outward rounding.
 *
 * BUILD AND RUN
 *   cc -O2 -frounding-math -ffp-contract=off \
 *      -o klein64-one-cell-threshold-certificate \
 *      klein64-one-cell-threshold-certificate.c -lm
 *   ./klein64-one-cell-threshold-certificate
 *   Requirements: IEEE 754 binary64 with directed rounding, double expressions
 *   evaluated in double precision (FLT_EVAL_METHOD == 0, e.g. x86-64 SSE2 or
 *   AArch64), a compiler that honours the run-time rounding mode
 *   (-frounding-math) and does not fuse multiplications and additions
 *   (-ffp-contract=off).  Do not use -ffast-math.  The run-time rounding mode
 *   is checked at start; the absence of fused operations is not, and is the
 *   responsibility of the build command.
 *   Exit status: 0 when all 15 runs (5 segments x 3 regions) pass, 1 when a
 *   box fails or a check at start fails, 2 on a usage error.  The program
 *   stops after the first failing run.
 *
 *   Point mode, for comparison with an independent evaluation:
 *     ./klein64-one-cell-threshold-certificate --point SEG REGION
 *   reads lines of six numbers (the region's variables, decimal or C99 hex
 *   floats; hex is exact) from standard input and prints, for each line, the
 *   intervals of the required quantities as hex floats:
 *     main_lo main_hi C_Q_lo C_Q_hi BL_lo BL_hi 2(w-m)_lo 2(w-m)_hi den_lo den_hi
 *   (BL_- is printed as 0 0 outside region 1).  SEG is 1..5, REGION 1..3.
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
    long b_n, b_d, k_n, k_d, g_n, g_d, l_n, l_d;
} Segment;

/* Table of Section 7 of the page. */
static const Segment SEGMENTS[5] = {
    {0, 1, 1, 10,     11, 16, 40, 1, 33, 32, 4, 1},
    {1, 10, 1, 4,     11, 16, 40, 1, 33, 32, 4, 1},
    {1, 4, 3, 10,     11, 16, 40, 1, 33, 32, 4, 1},
    {3, 10, 33, 100,  25, 32, 36, 1, 65, 64, 4, 1},
    {33, 100, 7, 20,  51, 64, 34, 1, 129, 128, 7, 2},
};

static Ivl SQRT_2_3, SQRT_6, ONE_3, TWO_3, FOUR_3, EIGHT_3;
static Ivl B_C, K_C, G_C, ELL_C, INV_B, K_OVER_B;   /* b, k, g, ell, 1/b, k/b */

static void set_shared_constants(void) {
    SQRT_2_3 = isqrt_nonneg(ifrac(2, 3));
    SQRT_6 = isqrt_nonneg(ipt(6));
    ONE_3 = ifrac(1, 3);
    TWO_3 = ifrac(2, 3);
    FOUR_3 = ifrac(4, 3);
    EIGHT_3 = ifrac(8, 3);
}

/* returns 0 if all four constants are exactly representable */
static int set_segment_constants(const Segment *s) {
    B_C = ifrac(s->b_n, s->b_d);
    K_C = ifrac(s->k_n, s->k_d);
    G_C = ifrac(s->g_n, s->g_d);
    ELL_C = ifrac(s->l_n, s->l_d);
    INV_B = idiv(ipt(1), B_C);
    K_OVER_B = idiv(K_C, B_C);
    return !(B_C.lo == B_C.hi && K_C.lo == K_C.hi && G_C.lo == G_C.hi && ELL_C.lo == ELL_C.hi);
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

/* ---------------------------------------------------------- page quantities */

/* Quantities shared by the three regions, from the page variables
 * c, w, x (= breve x), m, y (= tilde y), theta (= theta_perp).               */
typedef struct {
    Ivl w, nu, g_nu, r2y;      /* r2y = |r|^2/y^2 = (1 - theta^2)/2           */
    Ivl d2y;                   /* d/y^2 = r2y/2 - theta^2/4                   */
    Ivl p;                     /* p = sqrt(varpi^2 + |r|^2)                   */
    Ivl a_G;                   /* b (1 - c^2) nu                              */
    Ivl den;                   /* a_G - a_Y eps^2,  a_Y = k c^3 x p           */
    Ivl F_Q;                   /* (2w + 2m)^2 - x^2                           */
    Ivl C_Q;                   /* 1 - g nu b + b c^2 F_Q / nu                 */
    Ivl BL;                    /* BL_- = 1 + w - 1/b - c^2 F_Q / nu           */
    Ivl two_w_m;               /* 2(w - m)                                    */
    Ivl yplus_y2;              /* (y_+/y)^2                                   */
} Common;

static Common common(Ivl c, Ivl w, Ivl x, Ivl m, Ivl y, Ivl theta) {
    Common o;
    Ivl c2 = isq(c), eps = isub(ipt(1), c), th2 = isq(theta);
    Ivl nu = iadd(iscale(4, isq(x)), ipt(1));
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
    Ivl a_Y_eps2 = imul(imul(imul(imul(K_C, imul(c2, c)), x), p), isq(eps));
    Ivl F_Q = isub(isq(B), isq(x));
    o.w = w; o.nu = nu; o.g_nu = imul(G_C, nu); o.r2y = r2y; o.d2y = d2y; o.p = p;
    o.a_G = a_G;
    o.den = isub(a_G, a_Y_eps2);
    o.F_Q = F_Q;
    o.C_Q = iadd(isub(ipt(1), imul(o.g_nu, B_C)), idiv(imul(imul(B_C, c2), F_Q), nu));
    o.BL = isub(isub(iadd(ipt(1), w), INV_B), idiv(imul(c2, F_Q), nu));
    o.two_w_m = two_w_m;
    o.yplus_y2 = isq(yplus_y);
    return o;
}

/* Cre / (k c^2 x y^2) = c^3 p a_G (y_+/y)^2 / (den nu^2) */
static Ivl cre_unit(Ivl c, const Common *o) {
    Ivl c3 = imul(isq(c), c);
    return idiv(imul(imul(imul(c3, o->p), o->yplus_y2), o->a_G), imul(o->den, isq(o->nu)));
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

typedef struct { Ivl main, C_Q, BL, two_w_m, den; int has_BL; } Req;

static int REGION;   /* 1, 2, 3 */

/* region 1: v = (c, w-1, xh, s, psi, theta); main = [R/(x y^2) + C_Q phi]/c^2 */
static Req region1(const Ivl *v) {
    Ivl c = v[0], w = iadd(v[1], ipt(1)), xh = v[2], s = v[3], psi = v[4], th = v[5];
    Ivl x = imul(c, xh), m = imul(s, x), y = imul(psi, x);
    Common o = common(c, w, x, m, y, th);
    /* R/(x y^2 c^2) = b/nu * bracket/(x y^2) + g nu k - k Cre/(k c^2 x y^2) */
    Ivl val = iadd(imul(idiv(B_C, o.nu), bracket_over_xy2(&o, x, m, s, psi, th)),
                   isub(imul(o.g_nu, K_C), imul(K_C, cre_unit(c, &o))));
    /* phi/c^2: k/b where Q < 0, min(k/b, Q/(c^2 x y^2)) where Q >= 0;
     * Q/x^2 = 12(s^2 - 1) + psi^2, c^2 x y^2/x^2 = c^3 xh psi^2              */
    Ivl Qx = iadd(iscale(12, isub(isq(s), ipt(1))), isq(psi));
    Ivl dd = imul(imul(isq(psi), xh), imul(isq(c), c));
    double ratio_lo = 0.0;
    if (Qx.lo > 0 && dd.hi > 0) ratio_lo = div_dn(Qx.lo, dd.hi);
    if (Qx.lo > 0 && dd.hi == 0) ratio_lo = INFINITY;     /* degenerate box */
    double phi_lo = fmin(K_OVER_B.lo, ratio_lo);
    if (Qx.hi < 0) phi_lo = K_OVER_B.lo;
    /* upper end: k/b, or Q/(c^2 x y^2) <= Qx.hi/dd.lo where Q >= 0 on the box */
    double phi_hi = K_OVER_B.hi;
    if (Qx.lo >= 0 && dd.lo > 0) phi_hi = fmin(phi_hi, Qx.hi / dd.lo);
    Ivl phi = iv(phi_lo, phi_hi);
    /* lower end C_Q.lo * phi.lo is valid when C_Q >= 0 and phi >= 0 on the box;
     * otherwise the box fails on C_Q and the lower end is set to -inf          */
    Ivl cphi = imul(o.C_Q, phi);
    cphi.lo = o.C_Q.lo >= 0 ? mul_dn(o.C_Q.lo, phi.lo) : -INFINITY;
    Req r;
    r.main = iadd(val, cphi);
    r.C_Q = o.C_Q; r.BL = o.BL; r.two_w_m = o.two_w_m; r.den = o.den; r.has_BL = 1;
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

/* region 2: v = (c, w-1, yh, xi, mh, theta);
 * main = C_Q (1 - 12 xi^2 + 12 mh^2/yh^2) + R/y^2                           */
static Req region2(const Ivl *v) {
    Ivl c = v[0], w = iadd(v[1], ipt(1)), yh = v[2], xi = v[3], mh = v[4], th = v[5];
    Ivl xh = region2_xh(w, yh, xi);
    Ivl y = imul(c, yh), x = imul(c, xh), m = imul(c, mh);
    Common o = common(c, w, x, m, y, th);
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
    r.C_Q = o.C_Q; r.two_w_m = o.two_w_m; r.den = o.den; r.has_BL = 0; r.BL = iv(0, 0);
    return r;
}

/* region 3: v = (c, w-1, xh, mh, psi, theta); main = C_Q + R/y^2 */
static Req region3(const Ivl *v) {
    Ivl c = v[0], w = iadd(v[1], ipt(1)), xh = v[2], mh = v[3], psi = v[4], th = v[5];
    Ivl x = imul(c, xh), m = imul(c, mh), y = imul(psi, x);
    Common o = common(c, w, x, m, y, th);
    Ivl kc2 = imul(K_C, isq(c));
    Ivl Ry = iadd(imul(idiv(imul(B_C, isq(c)), o.nu), bracket_over_y2(&o, x, m, y, th)),
                  imul(imul(kc2, x), isub(o.g_nu, cre_unit(c, &o))));
    Req r;
    r.main = iadd(o.C_Q, Ry);
    r.C_Q = o.C_Q; r.two_w_m = o.two_w_m; r.den = o.den; r.has_BL = 0; r.BL = iv(0, 0);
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
    Ivl nu = iadd(iscale(4, isq(x)), ipt(1));
    Ivl Q = iadd(iscale(12, isub(isq(m), isq(x))), isq(y));
    Ivl w4 = isub(isub(isub(imul(LQ, nu), iscale(2, L)), iscale(0.25, isq(L))), Q);
    if (w4.hi < 0) return 1;                                         /* (W4) */
    return 0;
}

/* smallest lower end among the requirements (den counted as required > 0) */
static double score(const Ivl *v, int *pass) {
    Req r = evaluate(v);
    double t[5] = { r.main.lo, r.C_Q.lo, r.two_w_m.lo, r.den.lo, r.has_BL ? r.BL.lo : INFINITY };
    double s = INFINITY;
    for (int i = 0; i < 5; i++) { double z = isnan(t[i]) ? -INFINITY : t[i]; if (z < s) s = z; }
    *pass = (r.main.lo >= 0) && (r.C_Q.lo >= 0) && (r.two_w_m.lo >= 0) && (r.den.lo > 0) &&
            (!r.has_BL || r.BL.lo >= 0);
    return s;
}

/* -------------------------------------------------------------- initial box */

typedef struct { Ivl v[6]; int depth; } Box;

/* returns 0 on success, 1 if a precondition from (A1) fails */
static int initial_box(const Segment *sg, Box *b0, Ivl *c_seg, double bounds[4]) {
    Ivl c_lo = ifrac(sg->c_lo_n, sg->c_lo_d), c_hi = ifrac(sg->c_hi_n, sg->c_hi_d);
    *c_seg = iv(c_lo.lo, c_hi.hi);                     /* outward */
    Ivl cbar = ipt(c_hi.hi);                           /* >= right end */
    Ivl cbar2 = isq(cbar);
    if (!(isq(ELL_C).lo >= 12)) { printf("  precondition ell^2 >= 12 fails\n"); return 1; }
    if (!(isub(ipt(12), iscale(21, cbar2)).lo > 0)) { printf("  precondition 12 - 21 c^2 > 0 fails\n"); return 1; }
    if (!(isub(ipt(48), iscale(138, cbar2)).lo > 0)) { printf("  precondition 48 - 138 c^2 > 0 fails\n"); return 1; }
    if (!(B_C.lo >= 0.5)) { printf("  precondition b >= 1/2 fails\n"); return 1; }
    if (!(G_C.lo > 1)) { printf("  precondition g > 1 fails\n"); return 1; }
    Ivl wm1_max = iscale(0.25, L_Q(cbar));             /* L_Q increasing: Fact 3 (i) */
    Ivl w_max = iadd(ipt(1), ipt(wm1_max.hi));
    Ivl xh_max = isqrt_nonneg(w_max);
    Ivl lq_c2 = idiv(ipt(225), isub(ipt(48), iscale(138, cbar2)));   /* >= L_Q(c)/c^2: Fact 3 (ii) */
    Ivl nu_max = iadd(ipt(1), imul(iscale(4, cbar2), w_max));
    Ivl mh_max = isqrt_nonneg(iadd(idiv(imul(lq_c2, nu_max), ipt(12)), w_max));
    Ivl yh_max = isqrt_nonneg(iadd(imul(lq_c2, nu_max), iscale(12, w_max)));
    Ivl inv_ell = idiv(ipt(1), ELL_C);
    b0->depth = 0;
    b0->v[0] = *c_seg;
    b0->v[1] = iv(0, wm1_max.hi);
    b0->v[5] = iv(0, 1);
    if (REGION == 1) {
        b0->v[2] = iv(0, xh_max.hi); b0->v[3] = iv(-1, 1); b0->v[4] = iv(0, ELL_C.hi);
    } else if (REGION == 2) {
        b0->v[2] = iv(0, yh_max.hi); b0->v[3] = iv(0, inv_ell.hi); b0->v[4] = iv(-mh_max.hi, mh_max.hi);
    } else {
        b0->v[2] = iv(0, xh_max.hi); b0->v[3] = iv(-mh_max.hi, mh_max.hi); b0->v[4] = iv(0, ELL_C.hi);
    }
    bounds[0] = wm1_max.hi; bounds[1] = xh_max.hi; bounds[2] = yh_max.hi; bounds[3] = mh_max.hi;
    return 0;
}

/* ------------------------------------------------------------ branch and bound */

typedef struct { long long evaluated, passed, empty, failed; int max_depth; } Stats;

#define MAX_DEPTH 80

static Stats run(const Box *b0) {
    Stats st = {0, 0, 0, 0, 0};
    double w0[6];
    for (int i = 0; i < 6; i++) w0[i] = b0->v[i].hi - b0->v[i].lo;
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
                for (int i = 0; i < 6; i++) printf(" [%.10g, %.10g]", B.v[i].lo, B.v[i].hi);
                printf("\n");
            }
            if (st.failed >= 20) break;
            continue;
        }
        /* split direction: by default the widest variable relative to the
         * initial box; at even depth try all six and keep the one whose worse
         * half has the largest smallest lower end                              */
        int dir = 0;
        double best_rel = -1;
        for (int j = 0; j < 6; j++) {
            double rel = (B.v[j].hi - B.v[j].lo) / w0[j];
            if (rel > best_rel) { best_rel = rel; dir = j; }
        }
        if (B.depth % 2 == 0) {
            double best = -INFINITY;
            for (int j = 0; j < 6; j++) {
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
    if (seg < 1 || seg > 5 || region < 1 || region > 3) return 2;
    REGION = region;
    if (set_segment_constants(&SEGMENTS[seg - 1])) return 1;
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        double z[6];
        char *p = line, *e;
        int k;
        for (k = 0; k < 6; k++) {
            z[k] = strtod(p, &e);
            if (e == p) break;
            p = e;
        }
        if (k < 6) continue;
        Ivl v[6];
        for (int i = 0; i < 6; i++) v[i] = ipt(z[i]);
        Req r = evaluate(v);
        printf("%a %a %a %a %a %a %a %a %a %a\n", r.main.lo, r.main.hi, r.C_Q.lo, r.C_Q.hi,
               r.has_BL ? r.BL.lo : 0.0, r.has_BL ? r.BL.hi : 0.0,
               r.two_w_m.lo, r.two_w_m.hi, r.den.lo, r.den.hi);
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
    printf("Interval certificate of Appendix J.5.23, Section 7: 5 segments x 3 regions\n");
    printf("rounding mode toward +infinity: checked\n");
    clock_t t_all = clock();
    int runs = 0, runs_passed = 0, stop = 0;
    long long total_boxes = 0;
    for (int s = 0; s < 5 && !stop; s++) {
        const Segment *sg = &SEGMENTS[s];
        if (set_segment_constants(sg)) {
            printf("segment %d: constants are not exactly representable\n", s + 1);
            runs += 3;
            stop = 1;
            continue;
        }
        printf("segment [");
        print_frac(sg->c_lo_n, sg->c_lo_d); printf(", "); print_frac(sg->c_hi_n, sg->c_hi_d);
        printf("]  b = "); print_frac(sg->b_n, sg->b_d);
        printf("  k = "); print_frac(sg->k_n, sg->k_d);
        printf("  g = "); print_frac(sg->g_n, sg->g_d);
        printf("  ell = "); print_frac(sg->l_n, sg->l_d);
        printf("\n");
        for (int reg = 1; reg <= 3; reg++) {
            REGION = reg;
            Box b0;
            Ivl c_seg;
            double bnd[4];
            runs++;
            if (initial_box(sg, &b0, &c_seg, bnd)) {
                printf("  region %d: FAIL (precondition)\n", reg);
                stop = 1;
                break;
            }
            if (reg == 1)
                printf("  initial box upper ends: w-1 %.16g  x/c %.16g  y/c %.16g  m/c %.16g\n",
                       bnd[0], bnd[1], bnd[2], bnd[3]);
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
    printf("summary: %d of 15 runs pass, %lld boxes in total, %.1f s: %s\n",
           runs_passed, total_boxes, secs,
           runs_passed == runs && runs == 15 ? "CERTIFICATE HOLDS" : "CERTIFICATE FAILS");
    return runs_passed == runs && runs == 15 ? 0 : 1;
}
