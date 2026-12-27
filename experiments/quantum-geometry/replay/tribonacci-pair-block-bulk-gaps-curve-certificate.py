#!/usr/bin/env python3
"""The two pair-block gaps of the bulk Tribonacci chain on 0.47 <= rho < 1, along energy curves.

Put x = 1 - rho.  A gap is given by its label (a, b, c): the integrated density of states (IDS) in the gap is
nu = a beta^-1 + b beta^-2 + c beta^-3.  The curves are

    E(x) = 2 cos(theta0) + x (p(x) + shift),   theta0 = pi (1 - nu),   p a cubic with rational coefficients,

    G1: label (-1, 2, 1), nu = beta^-3 + beta^-5,          p = 2.195 - 0.628 x + 0.804 x^2 - 1.220 x^3,
    G2: label (1, -1, 1), nu = beta^-2 + beta^-3 - beta^-5, p = 0.7816 - 1.623 x + 0.283 x^2 + 2.248 x^3.

Claim: for shift = 0, +w, -w (w = 1/100 for G1, 1/50 for G2) and every 0 < x <= 0.53 there are a level n and one
closed arc K that the transfer matrices of the three level-n blocks sigma^n(A), sigma^n(B), sigma^n(C) at
(rho, E) = (1 - x, E(x)) map into its interior.  By Theorem A of the note tribonacci-pair-block-bulk-gaps.md, E(x) is then
outside the spectrum of the bulk operator of every word of the hull.

Frame.  At x = 0 every bond matrix is [[E/t, -1/t], [t, 0]] with t = 1, E = 2 cos(theta0); in the basis given by
F = [[1, 0], [cos, sin]] it is the rotation by theta0.  All matrices below are F^-1 M F.

Part 1 (boxes), x_* <= x <= 0.53.  For a box |x - x0| <= r the block matrix is enclosed by
    M(x) = M(x0) + (x - x0) M'(x0) + Rem,   |Rem| <= r^2/2 sup |M''|,
in the operator norm.  M(x0) and M'(x0) come from the substitution rule for 1-jets, and sup |M|, sup |M'|, sup |M''|
over the box from the product rule, where the first two are improved by |M'| <= |M'(x0)| + r sup |M''| and
|M| <= |M(x0)| + r sup |M'|.  The inclusion M K in int K is accepted when det(Mv, w), det(v, Mv), det(Mw, w),
det(v, Mw) have the same strict sign for all x in the box.  Boxes are bisected until they pass.

Part 2 (tail), 0 < x <= x_*.  The tail lemma (Lemma 6 of the note) covers all levels n >= N0 at once: at level n it
treats c1/|A_{n+1}| < x <= c1/|A_n| with the cone of opening 45 degrees around one fixed direction.  The program
verifies the finitely many hypotheses of the lemma, and in addition tests its conclusion at sample points.  The
constants called sigma, K and K' here are c_2, Gamma and Gamma' in the note.

Ball arithmetic: python-flint (arb), 320 bits.  Nothing is written, no subprocess, no network.  Floating-point numbers
only propose cones and appear in the printed text.  Usage: no argument for both gaps, or G1 or G2.
Last line 'RESULT: as stated' or 'RESULT: FAILED'.
"""
import importlib
import sys
import time
from collections import Counter, namedtuple
from fractions import Fraction
from math import atan2, cos, degrees, radians, sin
from random import Random

from flint import arb, ctx, fmpq

ctx.prec = 320
CHECKS = {"ok": 0, "FAIL": 0}
ARCS = "tribonacci-pair-block-bulk-gaps-window-certificate"             # module with the integer arcs


def report(name, got, want=True):
    tag = "ok" if got == want else "FAIL"
    CHECKS[tag] += 1
    print(f"[{tag}] {name}: {got}" + ("" if tag == "ok" else f"   (expected {want})"), flush=True)


def info(text):
    print(f"      {text}", flush=True)


def q(text):
    f = Fraction(text)
    return fmpq(f.numerator, f.denominator)


def upper(z):
    """An exact number >= every number in the ball z."""
    return arb(z.upper())


def power(z, k):
    """z^k for an integer k >= 0 by repeated multiplication (python-flint's ** gives nan for a ball centred at 0)."""
    out = arb(1)
    for _ in range(k):
        out = out * z
    return out


def modulus(*z):
    """Upper bound of the Euclidean length."""
    return upper(upper(sum((t * t for t in z), arb(0))).sqrt())


def largest(values):
    """Largest of several exact numbers; nan is an error."""
    values = list(values)
    top = values[0]
    for v in values[1:]:
        top = v if v > top else top
    if not all(v <= top for v in values):
        raise RuntimeError("comparison failed")
    return top


# ------------------------------------------------------------------------------------------------ constants
def tribonacci_constant(steps=330):
    lo, hi = fmpq(3, 2), fmpq(2)                     # x^3 - x^2 - x - 1 increases on [3/2, 2]
    f = lambda z: z * z * z - z * z - z - 1
    if not (f(lo) < 0 < f(hi)):
        raise RuntimeError("root not bracketed")
    for _ in range(steps):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return arb((lo + hi) / 2) + arb(0, upper(arb(hi - lo)))


BETA = tribonacci_constant()
HOP = {"A": 2, "B": 1, "C": 0}                       # hoppings (1 - x)^k
Curve = namedtuple("Curve", "label nu cos sin poly")
Gap = namedtuple("Gap", "label poly width start level c1 sigma")
# start: levels are tried from the first n with x |A_n| > start.  level, c1, sigma: constants of the tail lemma.
GAPS = {"G1": Gap((-1, 2, 1), ("2.195", "-0.628", "0.804", "-1.220"), "0.01", "2", 21, "4", "0.0032"),
        "G2": Gap((1, -1, 1), ("0.7816", "-1.623", "0.283", "2.248"), "0.02", "0.7", 19, "1.5", "0.028")}


def curve(gap, shift="0"):
    a, b, c = gap.label
    nu = a / BETA + b / power(BETA, 2) + c / power(BETA, 3)
    theta = arb.pi() * (1 - nu)
    poly = [q(t) for t in gap.poly]
    poly[0] += q(shift)
    return Curve(dict(zip("ABC", gap.label)), nu, theta.cos(), theta.sin(), poly)


def energy(c, x):
    return 2 * c.cos + x * sum((arb(a) * power(x, i) for i, a in enumerate(c.poly)), arb(0))


def lengths(n):
    a = b = c = 1
    for _ in range(n):
        a, b, c = a + b, a + c, a
    return {"A": a, "B": b, "C": c}


# --------------------------------------------------------------------------------------- 2x2 ball matrices
def mul(P, Q):
    a, b, c, d = P
    e, f, g, h = Q
    return a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h


def add(P, Q):
    return tuple(x + y for x, y in zip(P, Q))


def norm(M):
    """Upper bound of the operator norm: M is the sum of a conformal and an anticonformal map, and its norm is the
    sum of their moduli."""
    a, b, c, d = M
    return upper((modulus(a + d, c - b) + modulus(a - d, b + c)) / 2)


def det(p, r):
    return p[0] * r[1] - p[1] * r[0]


def apply(M, v):
    return M[0] * v[0] + M[1] * v[1], M[2] * v[0] + M[3] * v[1]


def smaller(x, y):
    return x if x < y else y


# ------------------------------------------------------------------------------- jets of the bond matrices
def bond(c, y, k):
    """F^-1 M F for the hopping t = (1 - y)^k at the energy E(y), with its first and second derivative in y.
    With e = E - cos(theta0) the entries are e/t, -sin/t, (t - cos e/t)/sin, cos/t."""
    e, e1, e2 = c.cos, arb(0), arb(0)
    for i, a in enumerate(c.poly):
        e += arb(a) * power(y, i + 1)
        e1 += arb(a) * (i + 1) * power(y, i)
        if i:
            e2 += arb(a) * (i + 1) * i * power(y, i - 1)
    o = 1 - y
    if k:
        T, T1, T2 = 1 / power(o, k), k / power(o, k + 1), k * (k + 1) / power(o, k + 2)      # 1/t
    else:
        T, T1, T2 = arb(1), arb(0), arb(0)
    t, t1, t2 = [(arb(1), arb(0), arb(0)), (o, arb(-1), arb(0)), (o * o, -2 * o, arb(2))][k]
    a0, a1, a2 = e * T, e1 * T + e * T1, e2 * T + 2 * e1 * T1 + e * T2
    return ((a0, -c.sin * T, (t - c.cos * a0) / c.sin, c.cos * T),
            (a1, -c.sin * T1, (t1 - c.cos * a1) / c.sin, c.cos * T1),
            (a2, -c.sin * T2, (t2 - c.cos * a2) / c.sin, c.cos * T2))


def blocks(c, x0, r, n):
    """For the three level-n blocks: M(x0), M'(x0), and bounds of |M|, |M'|, |M''| on [x0 - r, x0 + r]."""
    centre, R = arb(x0), upper(arb(r))
    box = centre + arb(0, R)
    jet = {}
    for name, k in HOP.items():
        c0, c1, _ = bond(c, centre, k)
        s0, s1, s2 = bond(c, box, k)
        jet[name] = (c0, c1, norm(s0), norm(s1), norm(s2))

    def product(V, U):                               # U is crossed first, then V
        c0, c1 = mul(V[0], U[0]), add(mul(V[1], U[0]), mul(V[0], U[1]))
        m2 = upper(V[4] * U[2] + 2 * V[3] * U[3] + V[2] * U[4])
        m1 = smaller(upper(V[3] * U[2] + V[2] * U[3]), upper(norm(c1) + R * m2))
        m0 = smaller(upper(V[2] * U[2]), upper(norm(c0) + R * m1))
        return c0, c1, m0, m1, m2

    for _ in range(n):
        jet = {"A": product(jet["B"], jet["A"]), "B": product(jet["C"], jet["A"]), "C": jet["A"]}
    return jet


def one_cone(jet, r, v, w):
    """True only if every block matrix maps the closed cone of v, w into its interior, for all x in the box."""
    v, w = tuple(map(arb, v)), tuple(map(arb, w))
    if not det(v, w) > 0:
        return False
    R = upper(arb(r))
    nv, nw = modulus(*v), modulus(*w)
    for c0, c1, _, _, m2 in jet.values():
        rest = upper(R * R * m2 / 2)
        cv, cw, dv, dw = apply(c0, v), apply(c0, w), apply(c1, v), apply(c1, w)
        four = ((det(cv, w), det(dv, w), nv * nw), (det(v, cv), det(v, dv), nv * nv),
                (det(cw, w), det(dw, w), nw * nw), (det(v, cw), det(v, dw), nv * nw))
        four = [a + arb(0, upper(R * upper(abs(b)) + rest * z)) for a, b, z in four]
        if not (all(t > 0 for t in four) or all(t < 0 for t in four)):
            return False
    return True


# ------------------------------------------------------------------------------------------------- part 1
OPENING = (45, 30, 20, 12, 6, 3, 1.5)


def contracted_direction(M):
    """Angle in degrees of the direction that the float matrix M contracts most: an eigenvector if M is clearly
    hyperbolic, else the singular vector."""
    a, b, c, d = (float(t.mid()) for t in M)
    tr = a + d
    if abs(tr) > 2.05:
        big = (tr + (1 if tr > 0 else -1) * (tr * tr - 4 * (a * d - b * c)) ** 0.5) / 2
        small = (a * d - b * c) / big
        rows = ((a - small, b), (c, d - small))
        r = max(rows, key=lambda t: abs(t[0]) + abs(t[1]))
        return degrees(atan2(-r[0], r[1]))
    p, s, m = a * a + c * c, a * b + c * d, b * b + d * d
    return degrees(atan2(2 * s, p - m) / 2) + 90


def propose(jet):
    """Cones around the complement of the contracted direction s: all directions from s + d to s + 180 - d."""
    s = contracted_direction(jet["A"][0])
    vector = lambda deg: tuple(fmpq(round(1000 * f(radians(deg))), 1000) for f in (cos, sin))
    return [(vector(s + d), vector(s + 180 - d)) for d in OPENING]


def try_box(c, start, lo, hi):
    x0, r = (lo + hi) / 2, (hi - lo) / 2
    n0 = next(n for n in range(200) if x0 * lengths(n)["A"] > start)
    for n in range(n0, n0 + 7):
        jet = blocks(c, x0, r, n)
        for v, w in propose(jet):
            if one_cone(jet, r, v, w):
                return n, v, w
    return None


def cover(c, start, lo, hi, depth=14):
    """Adaptive bisection of [lo, hi].  Returns how many boxes were accepted at each level n, or None."""
    stack, used = [(lo, hi, 0)], Counter()
    while stack:
        a, b, k = stack.pop()
        hit = try_box(c, start, a, b)
        if hit:
            used[hit[0]] += 1
        elif k == depth:
            return None
        else:
            m = (a + b) / 2
            stack += [(m, b, k + 1), (a, m, k + 1)]
    return used


def stage_boxes(name, c, start, bottom):
    marks = [q("0.53"), q("0.5"), q("0.45"), q("0.4"), q("0.35"), q("0.3"), q("0.25"), q("0.2"), q("0.15"), q("0.1")]
    while marks[-1] > bottom:
        marks.append(marks[-1] / 2 if marks[-1] / 2 > bottom else bottom)
    t0, large, small, bad = time.time(), Counter(), Counter(), []
    for hi, lo in zip(marks, marks[1:]):
        used = cover(c, start, lo, hi)
        if used is None:
            bad.append((str(lo), str(hi)))
        else:
            (large if lo >= q("0.1") else small).update(used)
    span = lambda u: f"{sum(u.values())} boxes, levels {min(u)} to {max(u)}" if u else "none"
    report(f"{name}, part 1: intervals of [x_*, 0.53] without a cover", bad, [])
    info(f"[0.1, 0.53]: {span(large)}; [{float(bottom):.3g}, 0.1]: {span(small)}; {time.time() - t0:.1f} s")


# ------------------------------------------------------------------------------------------------- part 2
def tail_constants(c, level):
    """The numbers in the tail lemma; bounds that hold for all n >= level are exact upper ends."""
    cmul = lambda z, w: (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])
    # eigenvalue lam of S = [[1,1,0],[1,0,1],[1,0,0]] with |lam|^2 = 1/beta; left and right eigenvectors
    lam = ((1 - BETA) / 2, (4 / BETA - power(BETA - 1, 2)).sqrt() / 2)
    inv = (lam[0] * BETA, -lam[1] * BETA)
    left = [inv, cmul(inv, inv), cmul(inv, cmul(inv, inv))]
    right = [lam, (1 + inv[0], inv[1]), (arb(1), arb(0))]
    pair = [cmul(z, w) for z, w in zip(left, right)]
    s = (sum((p[0] for p in pair), arb(0)), sum((p[1] for p in pair), arb(0)))
    scale, rate = upper(1 / (s[0] * s[0] + s[1] * s[1]).sqrt()), (1 / BETA).sqrt()

    def later(vector):
        """Bounds of |(S^n vector)_U| rate^-n, U = A, B, C, for all n, for a vector without beta component."""
        z = [sum((v * l[i] for v, l in zip(vector, left)), arb(0)) for i in (0, 1)]
        return [upper(2 * modulus(*w) * scale * modulus(*z)) for w in right]

    shrink = upper(power(rate, level))
    # rotation defects Delta(U) = nu |U| - (levels per block)
    defect = [upper(t * shrink) for t in later([c.nu - c.label[u] for u in "ABC"])]
    # generators G = M(0)^-1 M'(0) = omega J + sym(z)
    omega, z, trace_zero = {}, {}, True
    for name, k in HOP.items():
        g = mul((c.cos, c.sin, -c.sin, c.cos), bond(c, arb(0), k)[1])
        trace_zero &= bool((g[0] + g[3]).contains(0))
        omega[name], z[name] = (g[2] - g[1]) / 2, ((g[0] - g[3]) / 2, (g[1] + g[2]) / 2)
    eta = omega["A"] / BETA + omega["B"] / power(BETA, 2) + omega["C"] / power(BETA, 3)
    fluct = [upper(t * shrink) for t in later([omega[u] - eta for u in "ABC"])]
    size, below = {u: 1 for u in "ABC"}, dict(c.label)
    for _ in range(level):
        phi = 2 * arb.pi() * (c.nu * size["A"] - below["A"])
        turn = (phi.cos(), phi.sin())
        join = lambda u, v: tuple(a + b for a, b in zip(z[u], cmul(turn, z[v])))
        z = {"A": join("A", "B"), "B": join("A", "C"), "C": z["A"]}
        size, below = ({"A": t["A"] + t["B"], "B": t["A"] + t["C"], "C": t["A"]} for t in (size, below))
    zeta = tuple(arb((t / size["A"]).mid()) for t in z["A"])
    amp = (zeta[0] * zeta[0] + zeta[1] * zeta[1]).sqrt()
    tau0 = largest(modulus(z[u][0] / size[u] - zeta[0], z[u][1] / size[u] - zeta[1]) for u in "ABC")
    tau = upper(tau0 + arb.pi() * amp * defect[0] / (1 - rate))
    spin = largest(upper(abs(eta) + f / size[u]) for f, u in zip(fluct, "ABC"))
    return dict(size=size, delta=largest(defect), eta=eta, zeta=zeta, amp=amp, tau=tau, eps=upper(tau + spin),
                trace_zero=trace_zero)


def tail_inequalities(k, c1, sigma):
    """(i) K'^2 + c1 K' sigma / 2 <= sigma closes the induction |M_U''| <= sigma |U|^2 on [0, c1/|A_n|], n >= N0;
    (ii) 4 pi |Delta| (1 + c1 K)/c1 + eps + sigma c1/2 < |zeta| and c1 |zeta| < 1 is the cone condition."""
    c1, sigma = arb(q(c1)), arb(q(sigma))
    K = upper(k["amp"] + k["eps"])
    K1 = upper(K + c1 * sigma)
    first = bool(K1 * K1 + c1 * K1 * sigma / 2 <= sigma)
    loss = upper(4 * arb.pi() * k["delta"] * (1 + c1 * K) / c1 + k["eps"] + sigma * c1 / 2)
    return first, bool(loss < k["amp"]) and bool(c1 * k["amp"] < 1), K, K1, loss


def stage_tail(name, c, gap):
    k = tail_constants(c, gap.level)
    size, c1 = k["size"], q(gap.c1)
    first, second, K, K1, loss = tail_inequalities(k, gap.c1, gap.sigma)
    half = c1 / (2 * size["A"])
    jet = blocks(c, half, half, gap.level)
    ratio = {u: upper(jet[u][4] / arb(size[u] * size[u])) for u in "ABC"}
    third = all(bool(t <= arb(q(gap.sigma))) for t in ratio.values())
    order = all(m["C"] <= m["B"] <= m["A"] <= 2 * m["C"] for m in (size, lengths(gap.level + 1)))
    report(f"{name}, part 2: generators have trace zero, |C| <= |B| <= |A| <= 2|C|, inequalities (i), (ii), (iii)",
           (k["trace_zero"], order, first, second, third), (True,) * 5)
    info(f"N0 = {gap.level}, |A| = {size['A']}, c1 = {gap.c1}, sigma = {gap.sigma}, x_* = c1/|A| = {float(2 * half):.3g}; "
         f"|zeta| = {float(k['amp']):.6f}, eta = {float(k['eta']):.2e}, |Delta| <= {float(k['delta']):.2e}, "
         f"tau <= {float(k['tau']):.2e}")
    info(f"K = {float(K):.5f}, K' = {float(K1):.5f}; left side of (i) {float(K1 * K1 + arb(c1) * K1 * arb(q(gap.sigma)) / 2):.6f}, "
         f"of (ii) {float(loss):.6f}, of (iii) {float(largest(ratio.values())):.6f}")
    tail_samples(name, c, gap, k)
    return 2 * half


def tail_samples(name, c, gap, k, levels=30, points=100):
    """The lemma tested directly: (iii) at the next levels, and the cone it names at sample points x < x_*."""
    c1, bad = q(gap.c1), 0
    for n in range(gap.level, gap.level + levels):
        size = lengths(n)
        half = c1 / (2 * size["A"])
        jet = blocks(c, half, half, n)
        bad += not all(bool(jet[u][4] <= arb(q(gap.sigma)) * size[u] * size[u]) for u in "ABC")
    axis = degrees(atan2(float(k["zeta"][1]), float(k["zeta"][0]))) / 2
    v, w = (tuple(fmpq(round(1000 * f(radians(axis + t))), 1000) for f in (cos, sin)) for t in (-45, 45))
    rnd, missed = Random(2), 0
    for i in range(points):
        x = c1 / k["size"]["A"] * fmpq(rnd.randrange(500, 1001), 1000) / 2 ** (i % 40)
        n = next(n for n in range(gap.level, 200) if x * lengths(n + 1)["A"] > c1)
        missed += not one_cone(blocks(c, x, q("0"), n), q("0"), v, w)
    report(f"{name}, part 2, direct test: levels N0..N0+{levels - 1} that violate (iii), and points among {points} in "
           "(0, x_*] where the cone of the lemma fails", (bad, missed), (0, 0))


# ------------------------------------------------------------------------------- link, spot checks, controls
def stage_link(name, gap):
    """At x = 1/2 the arcs program computes the IDS from half turns, at the energies of the three curves rounded down
    to multiples of 10^-30.  This is a cross-check: the note obtains the IDS on the curves from the limit x -> 0."""
    arcs = importlib.import_module(ARCS)
    F, S = Fraction, arcs.S
    ids = arcs.z_lin(*((k, arcs.z_pow(-i)) for i, k in zip((1, 2, 3), gap.label)))
    known = {"G1": arcs.z_lin((1, arcs.z_pow(-3)), (1, arcs.z_pow(-5))),
             "G2": arcs.z_lin((1, arcs.z_pow(-2)), (1, arcs.z_pow(-3)), (-1, arcs.z_pow(-5)))}[name]
    report(f"{name}: nu = beta^-3 + beta^-5 (G1) or beta^-2 + beta^-3 - beta^-5 (G2), exactly in Z[beta]", ids, known)
    half, energies, grid = q("0.5"), [], lambda z: int((z * S).mid().floor().unique_fmpz())
    for shift in ("0", gap.width, "-" + gap.width):
        c = curve(gap, shift)
        n, v, w = try_box(c, q(gap.start), half, half)
        cone = tuple(grid(c.cos + c.sin * arb(z[1] / z[0])) for z in (v, w))
        e = F(grid(energy(c, arb(half))), S)
        cones = {u: cone for u in "ABC"}
        ok = arcs.accept(cones, n, [arcs.make_box(F(1, 2), F(1, 2), e, e)], arcs.two_letter_factors())[0]
        energies.append((float(e), ok and arcs.ids_label(cones, n, F(1, 2), e) == known))
    report(f"{name}: at rho = 1/2 the energies of the three curves, rounded down to 10^-30, pass the integer arcs and have IDS nu",
           [t for _, t in energies], [True] * 3)
    info("energies " + ", ".join(f"{e:.6f}" for e, _ in energies))


def stage_points(name, gap, count=60):
    """Independent spot check: at rational x and a rational energy within 10^-29 of E(x), the cone accepted here is
    written in the coordinate w/u and tested with the integer arcs, bond by bond."""
    arcs = importlib.import_module(ARCS)
    rnd, F, hits = Random(3), Fraction, 0
    grid = lambda z: int((z * arcs.S).mid().floor().unique_fmpz())
    c = curve(gap)
    for i in range(count):
        x = F(53, 100) * F(rnd.randrange(1, 10 ** 6), 10 ** 6) / 2 ** (i % 8)
        n, v, w = try_box(c, q(gap.start), q(x), q(x))
        e = F(grid(energy(c, arb(q(x)))), arcs.S)
        cone = tuple(grid(c.cos + c.sin * arb(z[1] / z[0])) for z in (v, w))
        hits += arcs.accept({u: cone for u in "ABC"}, n, [arcs.make_box(1 - x, 1 - x, e, e)], arcs.two_letter_factors())[0]
    report(f"{name}: spot check with integer arcs, points of the curve whose inclusions hold", hits, count)


def stage_controls(name, gap, outside):
    """Curves that leave the gap according to the first-order prediction must be refused.  Only the refusal is checked
    here, not the position of the energies."""
    for shift in (outside, "-" + outside):
        c = curve(gap, shift)
        report(f"{name}, control: with p + {shift} inequality (ii) fails and [0.001, 0.0011] has no cover to depth 5",
               (tail_inequalities(tail_constants(c, gap.level), gap.c1, gap.sigma)[1],
                cover(c, q(gap.start), q("0.001"), q("0.0011"), 5) is None), (False, True))


def main():
    sys.dont_write_bytecode = True
    sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
    t0 = time.time()
    for name in sys.argv[1:] or ["G1", "G2"]:
        gap = GAPS[name]
        for shift in ("0", gap.width, "-" + gap.width):
            c, title = curve(gap, shift), f"{name}, shift {shift}"
            stage_boxes(title, c, q(gap.start), stage_tail(title, c, gap))
        stage_link(name, gap)
        stage_points(name, gap)
        stage_controls(name, gap, {"G1": "0.05", "G2": "0.25"}[name])
    print(f"{CHECKS['ok']} checks ok, {CHECKS['FAIL']} failed, {time.time() - t0:.1f} s")
    good = CHECKS["FAIL"] == 0
    print("RESULT: as stated" if good else "RESULT: FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
