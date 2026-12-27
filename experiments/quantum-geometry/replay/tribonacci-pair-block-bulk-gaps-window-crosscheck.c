/* Second, independent check of the cone inclusions of tribonacci-pair-block-bulk-gaps-window-certificate.py
 * (rows of the main table).
 *
 * Different method and different arithmetic: the block matrices are multiplied out by the substitution rule
 *     M(A_{n+1}) = M(B_n) M(A_n),  M(B_{n+1}) = M(C_n) M(A_n),  M(C_{n+1}) = M(A_n),
 * and an inclusion M K_Y in int K_X is accepted when the four numbers
 *     det(M v_Y, w_X), det(v_X, M v_Y), det(M w_Y, w_X), det(v_X, M w_Y)
 * all have the same strict sign.  Here (v, w) span the cone and det(v, w) > 0.  The four numbers are, up to the
 * factor det(v_X, w_X) > 0, the entries of M in the bases (v_Y, w_Y) and (v_X, w_X).  Equal strict signs mean that
 * M maps the whole closed cone, not only its two sides, into the interior of the target cone.
 *
 * Parameters: rho and s = E - (0.1556 - 1.557 rho), |s| <= 1/100.  Boxes are bisected until they pass.  On a box
 * every number f is enclosed by the mean value form f(centre) + f_rho(box) (rho - centre) + f_s(box) (s - centre).
 * Intervals are pairs of doubles, lower ends stored with opposite sign, all rounding upwards.
 *
 * The rounding mode is set once, before any arithmetic, and never changed; -frounding-math keeps the compiler from
 * folding constants or moving signs through products.
 *
 * Build and run (F is this file):  gcc -O2 -frounding-math -o /tmp/window-crosscheck F -lm && /tmp/window-crosscheck
 * Arguments: "one" or "family" run one of the two parts, "control" the two controls.  Last line RESULT.
 */
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double n, h; } iv;               /* the interval [-n, h] */
static inline double mx(double a, double b) { return a > b ? a : b; }
static inline iv add(iv a, iv b) { iv r = {a.n + b.n, a.h + b.h}; return r; }
static inline iv sub(iv a, iv b) { iv r = {a.n + b.h, a.h + b.n}; return r; }
static inline iv neg(iv a) { iv r = {a.h, a.n}; return r; }
static inline iv mul(iv a, iv b) {
    iv r;                                         /* four end point products, each bounded from above */
    r.n = mx(mx((-a.n) * b.n, a.n * b.h), mx(a.h * b.n, (-a.h) * b.h));
    r.h = mx(mx(a.n * b.n, (-a.n) * b.h), mx(a.h * (-b.n), a.h * b.h));
    return r;
}
static inline iv inv(iv a) {                      /* a > 0 */
    if (!(a.n < 0)) { puts("division by an interval that is not positive"); exit(2); }
    iv r; r.h = 1.0 / (-a.n); r.n = (-1.0) / a.h; return r;
}
static inline iv pt(double x) { iv r = {-x, x}; return r; }
static iv dec(const char *s) {                    /* encloses the decimal number s */
    double x = strtod(s, 0);
    iv r; r.h = nextafter(x, INFINITY); r.n = -nextafter(x, -INFINITY); return r;
}

typedef struct { iv a, b, c, d; } mat;
static inline mat mm(mat P, mat Q) {
    mat R = {add(mul(P.a, Q.a), mul(P.b, Q.c)), add(mul(P.a, Q.b), mul(P.b, Q.d)),
             add(mul(P.c, Q.a), mul(P.d, Q.c)), add(mul(P.c, Q.b), mul(P.d, Q.d))};
    return R;
}
static inline mat ma(mat P, mat Q) { mat R = {add(P.a, Q.a), add(P.b, Q.b), add(P.c, Q.c), add(P.d, Q.d)}; return R; }
typedef struct { mat m, r, s; } jet;              /* value, derivative in rho at fixed s, derivative in s */
static jet jj(jet P, jet Q) {
    jet R = {mm(P.m, Q.m), ma(mm(P.r, Q.m), mm(P.m, Q.r)), ma(mm(P.s, Q.m), mm(P.m, Q.s))};
    return R;
}

static iv c0, c1;                                 /* centre line of the energy */
static jet letter(iv rho, iv E, int k) {          /* t = rho^k */
    iv z = pt(0), t = k == 0 ? pt(1) : k == 1 ? rho : mul(rho, rho);
    iv dt = k == 0 ? z : k == 1 ? pt(1) : mul(pt(2), rho), ti = inv(t), dti = neg(mul(dt, mul(ti, ti)));
    jet J = {{mul(E, ti), neg(ti), t, z}, {add(mul(c1, ti), mul(E, dti)), neg(dti), dt, z}, {ti, z, z, z}};
    return J;
}

typedef struct { iv x, y; } vec;
static inline iv det(vec p, vec q) { return sub(mul(p.x, q.y), mul(p.y, q.x)); }
static inline vec app(mat M, vec v) {
    vec r = {add(mul(M.a, v.x), mul(M.b, v.y)), add(mul(M.c, v.x), mul(M.d, v.y))};
    return r;
}
static vec V[3], W[3];                            /* cones of A, B, C */
static int N, npairs, PY[5], PX[5];               /* level and adjacencies: block PY followed by block PX */
static void four(mat M, int y, int x, iv e[4]) {
    vec p = app(M, V[y]), q = app(M, W[y]);
    e[0] = det(p, W[x]); e[1] = det(V[x], p); e[2] = det(q, W[x]); e[3] = det(V[x], q);
}

static int test(double ra, double rb, double sa, double sb) {
    double rm = ra + (rb - ra) / 2, sm = sa + (sb - sa) / 2;
    if (rm < ra || rm > rb || sm < sa || sm > sb) return 0;
    iv rho = {-ra, rb}, s = {-sa, sb}, R0 = pt(rm), S0 = pt(sm), dr = sub(rho, R0), ds = sub(s, S0);
    iv E = add(add(c0, mul(c1, rho)), s), E0 = add(add(c0, mul(c1, R0)), S0);
    jet A = letter(rho, E, 2), B = letter(rho, E, 1), C = letter(rho, E, 0);
    mat a = letter(R0, E0, 2).m, b = letter(R0, E0, 1).m, c = letter(R0, E0, 0).m;
    for (int i = 0; i < N; i++) {
        jet A2 = jj(B, A), B2 = jj(C, A); C = A; A = A2; B = B2;
        mat a2 = mm(b, a), b2 = mm(c, a); c = a; a = a2; b = b2;
    }
    jet J[3] = {A, B, C}; mat M[3] = {a, b, c};
    for (int k = 0; k < npairs; k++) {
        iv e[4], er[4], es[4]; int plus = 1, minus = 1;
        four(M[PX[k]], PY[k], PX[k], e); four(J[PX[k]].r, PY[k], PX[k], er); four(J[PX[k]].s, PY[k], PX[k], es);
        for (int i = 0; i < 4; i++) {
            iv t = add(e[i], add(mul(er[i], dr), mul(es[i], ds)));
            plus &= t.n < 0; minus &= t.h < 0;
        }
        if (!plus && !minus) return 0;
    }
    return 1;
}

static long boxes, budget;
static int cover(double ra, double rb, double sa, double sb) {
    if (--budget < 0) return 0;
    if (test(ra, rb, sa, sb)) { boxes++; return 1; }
    if ((rb - ra) * 2 > sb - sa) {
        double m = ra + (rb - ra) / 2;
        if (m <= ra || m >= rb) return 0;
        return cover(ra, m, sa, sb) && cover(m, rb, sa, sb);
    }
    double m = sa + (sb - sa) / 2;
    if (m <= sa || m >= sb) return 0;
    return cover(ra, rb, sa, m) && cover(ra, rb, m, sb);
}

static void arc(int i, const char *a, const char *b) {   /* from a up to b, through infinity if a > b */
    V[i].x = pt(1); V[i].y = dec(a);
    if (strtod(a, 0) < strtod(b, 0)) { W[i].x = pt(1); W[i].y = dec(b); }
    else { W[i].x = pt(-1); W[i].y = neg(dec(b)); }
}
static void set_pairs(int one) {
    int py[5] = {0, 0, 0, 1, 2}, px[5] = {0, 1, 2, 0, 0};
    npairs = one ? 3 : 5; memcpy(PY, py, sizeof py); memcpy(PX, px, sizeof px);
}

static const char *ROW[6][4] = {{"0.470", "0.475", "-0.247", "-0.371"}, {"0.475", "0.480", "-0.250", "-0.374"},
                                {"0.480", "0.485", "-0.252", "-0.377"}, {"0.485", "0.490", "-0.254", "-0.381"},
                                {"0.490", "0.495", "-0.257", "-0.384"}, {"0.495", "0.500", "-0.259", "-0.388"}};

static int run(int one) {
    int good = 1;
    set_pairs(one); N = one ? 6 : 8;
    for (int i = 0; i < 6; i++) {
        clock_t t = clock();
        if (one) for (int k = 0; k < 3; k++) arc(k, ROW[i][2], ROW[i][3]);
        else { arc(0, "0.2", "-1"); arc(1, ROW[i][2], "1"); arc(2, "-1", ROW[i][3]); }
        /* rho range and s range enlarged by at least one unit in the last place */
        iv r0 = dec(ROW[i][0]), r1 = dec(ROW[i][1]), h = dec("0.01");
        double lo = -r0.n, hi = r1.h; int ok = 1; boxes = 0; budget = 2000000000L;
        for (int k = 0; k < 50 && ok; k++) {
            double a = k == 0 ? lo : lo + (hi - lo) * k / 50, b = k == 49 ? hi : lo + (hi - lo) * (k + 1) / 50;
            ok = cover(a, b, -h.h, h.h);
        }
        printf("[%s] %s, n = %d, rho in [%s, %s], |s| <= 1/100: %ld boxes, %.0f s\n", ok ? "ok" : "FAIL",
               one ? "one common arc" : "cone family", N, ROW[i][0], ROW[i][1], boxes, (double)(clock() - t) / CLOCKS_PER_SEC);
        fflush(stdout); good &= ok;
    }
    return good;
}

static int control(void) {
    int good = 1;                                 /* both controls must be rejected */
    set_pairs(1); N = 6; for (int k = 0; k < 3; k++) arc(k, "28", "-0.19");
    budget = 200000; boxes = 0; int r = cover(0.49999, 0.5, -0.0001, 0.0001);
    printf("[%s] control: the short common arc [28, -0.19] is rejected\n", r ? "FAIL" : "ok"); good &= !r;
    set_pairs(0); N = 8; arc(0, "0.2", "-1"); arc(1, "-0.259", "1"); arc(2, "-1", "-0.388");
    budget = 2000000; boxes = 0; r = cover(0.49999, 0.5, 0.0110, 0.0115);
    printf("[%s] control: energies across the upper gap edge are rejected\n", r ? "FAIL" : "ok"); good &= !r;
    return good;
}

int main(int argc, char **argv) {
    const char *what = argc > 1 ? argv[1] : "all";
    if (fesetround(FE_UPWARD)) { puts("RESULT: FAILED"); return 1; }
    /* the rounding mode must be active and the compiler must not have merged x*(-y) with -(x*y): an inexact
       product or quotient has to come out as an interval of positive width, for all signs of the factors */
    volatile double x = 0.1, y = 0.3;
    for (int k = 0; k < 4; k++) {
        iv p = mul(pt(k & 1 ? -x : x), pt(k & 2 ? -y : y)), q = inv(pt(y)), r = add(pt(k & 1 ? -x : x), pt(k & 2 ? -y : y));
        volatile double wp = p.n + p.h, wq = q.n + q.h, wr = r.n + r.h;
        if (!(wp > 0 && wq > 0 && wr >= 0)) { puts("directed rounding inactive\nRESULT: FAILED"); return 1; }
    }
    c0 = dec("0.1556"); c1 = dec("-1.557");
    int good = 1, all = !strcmp(what, "all");
    if (all || !strcmp(what, "one")) good &= run(1);
    if (all || !strcmp(what, "family")) good &= run(0);
    if (all || !strcmp(what, "control")) good &= control();
    puts(good ? "RESULT: as stated" : "RESULT: FAILED");
    return !good;
}
