#!/usr/bin/env python3
"""Cone certificate for the first pair-block gap G1 of the bulk Tribonacci chain, 0.47 <= rho <= 1/2.

Bonds follow the Tribonacci word (A -> AB, B -> AC, C -> A) with hoppings t_A = rho^2, t_B = rho, t_C = 1 and
zero diagonal.  At energy E the state before bond j is (u_j, w_j) with w_j = t_{j-1} u_{j-1}.  Crossing a bond
with hopping t multiplies it by M_t = [[E/t, -1/t], [t, 0]], det M_t = 1.  On the projective line we use
z = w/u in R u {oo}; there M_t acts as z -> t^2/(E - z).

What the program proves (the note tribonacci-pair-block-bulk-gaps.md derives the statement about the spectrum from it):
for every box [rho_a, rho_b] x [E_a, E_b] of the tables below and EVERY point (rho, E) of the box, the
transfer matrix of the level-n block X maps the arc K_Y into the interior of the arc K_X, for each of the five
adjacencies "Y followed by X" of the Tribonacci word.

Arithmetic: an arc is an ordered pair (lo, hi); it runs from lo upwards to hi, through infinity when lo > hi.
End points are integers in units of 10^-30.  One bond is applied to a whole arc for all t^2 and E of the box at
once, rounding lo down and hi up.  Because whole arcs are followed bond by bond, an image cannot wrap around the
projective line unnoticed: this would make the end points cross, and then the step raises Full.

Only the Python standard library is used.  Nothing is read or written, no subprocess, no network.
The last line is 'RESULT: as stated' (exit status 0) or 'RESULT: FAILED' (exit status 1).
"""
import sys
import time
from fractions import Fraction as F
from math import atan, degrees
from random import Random

S = 10 ** 30
SUB = {"A": "AB", "B": "AC", "C": "A"}
COUNT = {"ok": 0, "FAIL": 0}


def report(name, got, want=True, evidence="exact"):
    tag = "ok" if got == want else "FAIL"
    COUNT[tag] += 1
    tail = "" if tag == "ok" else f"   (expected {want})"
    print(f"[{tag}] {name}: {got}{tail} ({evidence})", flush=True)


def info(text):
    print(f"      {text}", flush=True)


def need(condition, text):
    if not condition:
        raise RuntimeError(text)


# ------------------------------------------------------------------------------------------------- the word
def sigma(word, n=1):
    for _ in range(n):
        word = "".join(SUB[c] for c in word)
    return word


def two_letter_factors():
    """Length-2 factors of the fixed point W = A B A C ...: every one lies in sigma(xy) for a length-2 factor
    xy, because every letter has a non-empty image.  AB is the prefix of W, so the closure of {AB} is complete."""
    found = {"AB"}
    while True:
        new = set(found)
        for xy in found:
            image = sigma(xy)
            new.update(image[i:i + 2] for i in range(len(image) - 1))
        if new == found:
            return tuple(sorted(found))
        found = new


# ------------------------------------------------------------------------------------ arcs on R u {infinity}
class Full(Exception):
    """The enclosing arc has closed up to the whole projective line."""


def down(x):
    x = F(x)
    return (x.numerator * S) // x.denominator


def up(x):
    x = F(x)
    return -((-x.numerator * S) // x.denominator)


def make_box(rho_a, rho_b, e_a, e_b):
    """Outward-rounded ranges of t^2 for the three letters, and of the energy."""
    return ({"A": (down(rho_a ** 4), up(rho_b ** 4)), "B": (down(rho_a ** 2), up(rho_b ** 2)), "C": (S, S)},
            down(e_a), up(e_b))


def cross_bond(lo, hi, t2, e_a, e_b):
    """Arc that contains t^2/(E - z) for all z in the arc (lo, hi), all t^2 in t2 = (ta, tb), ta > 0, and all E in
    [e_a, e_b].  The map is composed of z -> z - E, x -> -1/x and y -> t^2 y.  All three preserve the orientation
    of the circle R u {oo}.  Adding a number fixes infinity and multiplying by t^2 > 0 fixes 0 and infinity, so
    widening can only close the arc if the end points of an arc through infinity cross; this is tested."""
    ta, tb = t2
    through = lo > hi
    lo, hi = lo - e_b, hi - e_a
    if lo == 0:
        lo = -1
    if hi == 0:
        hi = 1
    if through and lo <= hi:
        raise Full
    if (lo < 0) == (hi < 0):
        through = lo > hi            # -1/x increases on each side of 0
    else:
        through = lo < 0             # then -1/lo > 0 > -1/hi
    new_lo = (-(ta if lo < 0 else tb) * S) // lo
    new_hi = -(((tb if hi < 0 else ta) * S) // hi)
    if through and new_lo <= new_hi:
        raise Full
    return new_lo, new_hi


def push(arc, word, box):
    t2, e_a, e_b = box
    lo, hi = arc
    for letter in word:
        lo, hi = cross_bond(lo, hi, t2[letter], e_a, e_b)
    return lo, hi


def strictly_inside(inner, outer):
    """inner is contained in the interior of outer; both are arcs (lo, hi)."""
    lo, hi = inner
    a, b = outer
    if a < b:                        # outer is the bounded interval [a, b]
        return lo <= hi and a < lo and hi < b
    if lo <= hi:                     # outer contains infinity, inner does not
        return lo > a or hi < b
    return lo > a and hi < b


def cone(a, b):
    """Arc with exactly representable rational end points a != b."""
    a, b = F(a), F(b)
    need(a != b and (a * S).denominator == 1 and (b * S).denominator == 1, "end points of an arc")
    return int(a * S), int(b * S)


def margin(inner, outer):
    """Smaller of the two angles, in degrees, between the ends of the image and the ends of the cone (floating)."""
    ang = [atan(x / S) for x in (*inner, *outer)]
    return degrees(min((ang[0] - ang[2]) % 3.141592653589793, (ang[3] - ang[1]) % 3.141592653589793))


MARGIN = {"last": 180.0}


def verify(cones, n, boxes, pairs):
    """All inclusions 'image of K_Y under block X inside int K_X' for the listed pairs YX, in all boxes.
    Returns (True, number of checked inclusions) or (False, where it failed)."""
    words = {x: sigma(x, n) for x in "ABC"}
    done, MARGIN["last"] = 0, 180.0
    for i, box in enumerate(boxes):
        for y, x in pairs:
            try:
                image = push(cones[y], words[x], box)
            except Full:
                return False, f"box {i}, {y}{x}: the image closes up"
            if not strictly_inside(image, cones[x]):
                return False, f"box {i}, {y}{x}: image [{image[0] / S:.6f}, {image[1] / S:.6f}] not inside"
            done += 1
            MARGIN["last"] = min(MARGIN["last"], margin(image, cones[x]))
    return True, done


def accept(cones, n, boxes, pairs):
    """The certificate: refuses an incomplete list of adjacencies before it looks at any inclusion."""
    if set(pairs) != set(two_letter_factors()):
        missing = sorted(set(two_letter_factors()) - set(pairs))
        return False, f"list of adjacencies incomplete, missing {missing}"
    return verify(cones, n, boxes, pairs)


# ---------------------------------------------------------------------------------------------- the tables
def centre(rho):
    return F("0.1556") - F("1.557") * rho


HALF_WIDTH = F(1, 100)
SUBBOXES = 100
# rho from, rho to, lower end of K_B, upper end of K_C.  K_A = [0.2, -1], K_B = [a, 1], K_C = [-1, b].
ROWS = (("0.470", "0.475", "-0.247", "-0.371"),
        ("0.475", "0.480", "-0.250", "-0.374"),
        ("0.480", "0.485", "-0.252", "-0.377"),
        ("0.485", "0.490", "-0.254", "-0.381"),
        ("0.490", "0.495", "-0.257", "-0.384"),
        ("0.495", "0.500", "-0.259", "-0.388"))
# rho = 1/2: E from, E to, single arc K = [a, b] through infinity, level n.
SHARP = (("-0.6341575", "-0.6340", "0.5", "-0.392", 10),
         ("-0.6340", "-0.6335", "0.182", "-0.392", 8),
         ("-0.6335", "-0.632", "-0.17", "-0.39", 8),
         ("-0.632", "-0.628", "-0.25", "-0.39", 8),
         ("-0.628", "-0.62", "-0.27", "-0.38", 8),
         ("-0.62", "-0.615", "-0.26", "-0.37", 8),
         ("-0.615", "-0.6125", "-0.26", "-0.37", 8),
         ("-0.6125", "-0.6119", "-0.255", "-0.365", 8),
         ("-0.6119", "-0.6117", "-0.253", "-0.367", 8),
         ("-0.6117", "-0.61165", "-0.252", "-0.371", 9),
         ("-0.61165", "-0.611646", "-0.252", "-0.371", 9))
# rho = 1/2: energies just outside, and m so that the open chain with bond word sigma^m(A) has at least 3 levels there.
EDGE = (("-0.634158", "-0.6341575", 14), ("-0.611646", "-0.611645", 13))
# Two boxes of the older certificate (chains with at least 40 bonds): rho from, rho to, E1, E2.
OLD = (("6015751/12800000", "6016001/12800000", "-0.583097673", "-0.582798227"),
       ("3034063/6400000", "6068251/12800000", "-0.589373464", "-0.589335307"))
RHO1 = F(6068251, 12800000)


def row_boxes(r0, r1, k=SUBBOXES, h=HALF_WIDTH):
    """k boxes; the box over [ra, rb] has all energies from centre(rb) - h to centre(ra) + h.  The centre line
    decreases, so for every rho in [ra, rb] the box contains centre(rho) + [-h, h]."""
    r0, r1 = F(r0), F(r1)
    out = []
    for i in range(k):
        ra, rb = r0 + (r1 - r0) * F(i, k), r0 + (r1 - r0) * F(i + 1, k)
        out.append(make_box(ra, rb, centre(rb) - h, centre(ra) + h))
    return out


def family(a, b):
    return {"A": cone("0.2", "-1"), "B": cone(a, "1"), "C": cone("-1", b)}


def single(a, b):
    k = cone(a, b)
    return {"A": k, "B": k, "C": k}


# ---------------------------------------------------------------------------- integrated density of states
# Elements of Z[beta], beta^3 = beta^2 + beta + 1, as integer triples (c0, c1, c2).
def z_mul(p, q):
    c = [0] * 5
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            c[i + j] += x * y
    for k in (4, 3):                 # beta^k = beta^(k-1) + beta^(k-2) + beta^(k-3)
        for m in (1, 2, 3):
            c[k - m] += c[k]
        c[k] = 0
    return tuple(c[:3])


def z_pow(n):
    base, out = ((0, 1, 0) if n >= 0 else (-1, -1, 1)), (1, 0, 0)
    for _ in range(abs(n)):
        out = z_mul(out, base)
    return out


def z_lin(*terms):
    return tuple(sum(k * p[i] for k, p in terms) for i in range(3))


FREQ = {"AB": z_pow(-2), "BA": z_pow(-2), "AC": z_pow(-3), "CA": z_pow(-3),
        "AA": z_lin((1, z_pow(-1)), (-1, z_pow(-2)), (-1, z_pow(-3)))}


def half_turns(cones, n, rho, e, y, x):
    """Integer k with (lift of block X)(lift of K_Y) inside (lift of K_X) + k pi, at one rational point.  The lift
    of an arc (a, b) starts in the angle range (-pi/2, pi/2) at arctan a.  Each bond adds a half turn exactly
    when z > E, that is when u changes sign.  Exact rational arithmetic."""
    t2 = {"A": rho ** 4, "B": rho ** 2, "C": F(1)}
    z, turns = F(cones[y][0], S), 0
    for letter in sigma(x, n):
        if z == e:
            raise ZeroDivisionError("the sample point hits infinity; choose another one")
        turns += z > e
        z = t2[letter] / (e - z)
    a, b = F(cones[x][0], S), F(cones[x][1], S)
    if a < b:
        need(a < z < b, "the image of the end point is not in the cone")
        return turns
    need(z > a or z < b, "the image of the end point is not in the cone")
    return turns if z > a else turns - 1


def ids_label(cones, n, rho, e):
    """1 - IDS = beta^-n * sum over the adjacencies YX of (half turns) * (frequency of YX); returns IDS."""
    total = z_lin(*((half_turns(cones, n, rho, e, y, x), FREQ[y + x]) for y, x in two_letter_factors()))
    return z_lin((1, (1, 0, 0)), (-1, z_mul(total, z_pow(-n))))


# --------------------------------------------------------------------------- eigenvalue counts of open chains
def levels_below(word, rho, e, grid=10 ** 60):
    """Number of eigenvalues below E of the open chain with this bond word (Sylvester).  Pivots d_0 = -E,
    d_{j+1} = -E - t_j^2/d_j are enclosed in outward-rounded intervals; every one must avoid 0."""
    t2 = {"A": rho ** 4, "B": rho ** 2, "C": F(1)}
    num = {c: (v * grid).numerator // (v * grid).denominator for c, v in t2.items()}
    need(all((v * grid).denominator == 1 for v in t2.values()) and (e * grid).denominator == 1, "grid too coarse")
    ee = int(e * grid)
    lo = hi = -ee
    count = 0
    for letter in word + "|":
        if lo <= 0 <= hi:
            raise ZeroDivisionError("a pivot interval contains 0")
        count += hi < 0
        if letter == "|":
            return count
        q = num[letter] * grid       # -t^2/d increases on each side of 0
        lo, hi = -ee + (-q) // lo, -ee - (q // hi)


def levels_in(word, rho, e_a, e_b):
    return levels_below(word, rho, F(e_b)) - levels_below(word, rho, F(e_a))


# -------------------------------------------------------------------------------------------------- stages
def stage_word():
    pairs = two_letter_factors()
    report("length-2 factors of the Tribonacci word", pairs, ("AA", "AB", "AC", "BA", "CA"))
    report("block lengths |A_n|, |B_n|, |C_n| for n = 6, 8",
           tuple(tuple(len(sigma(x, n)) for x in "ABC") for n in (6, 8)), ((44, 37, 24), (149, 125, 81)))


def stage_family():
    pairs = two_letter_factors()
    t0, total, small = time.time(), 0, 180.0
    for r0, r1, a, b in ROWS:
        ok, what = accept(family(a, b), 8, row_boxes(r0, r1), pairs)
        small = min(small, MARGIN["last"])
        report(f"cone family, n = 8, rho in [{r0}, {r1}], |E - centre| <= 1/100, K_A = [0.2, -1], K_B = [{a}, 1], "
               f"K_C = [-1, {b}]: inclusions checked", (ok, what), (True, 500))
        total += what if ok else 0
    covered = all(p[1] == q[0] for p, q in zip(ROWS, ROWS[1:])) and F(ROWS[0][0]) < RHO1 < F(ROWS[-1][1]) == F(1, 2)
    report("the rows cover [0.47, 1/2] without holes and overlap (0, rho_1]", covered)
    info(f"{total} inclusions in {len(ROWS) * SUBBOXES} boxes, {time.time() - t0:.1f} s; smallest angle between an end of an "
         f"image and an end of its cone: {small:.3f} degrees (float)")


def stage_single():
    pairs = two_letter_factors()
    t0, small = time.time(), 180.0
    for r0, r1, a, b in ROWS:
        ok, what = accept(single(a, b), 6, row_boxes(r0, r1), pairs)
        small = min(small, MARGIN["last"])
        report(f"one common arc K = [{a}, {b}] through infinity, n = 6, rho in [{r0}, {r1}]: inclusions checked",
               (ok, what), (True, 500))
    info(f"with one common arc the five inclusions reduce to three; {time.time() - t0:.1f} s; smallest angle "
         f"{small:.3f} degrees (float)")


def stage_sharp():
    pairs, half = two_letter_factors(), F(1, 2)
    for e_a, e_b, a, b, n in SHARP:
        ok, what = accept(single(a, b), n, [make_box(half, half, F(e_a), F(e_b))], pairs)
        report(f"rho = 1/2, E in [{e_a}, {e_b}], one arc [{a}, {b}], n = {n}", (ok, what), (True, 5))
    chained = all(p[1] == q[0] for p, q in zip(SHARP, SHARP[1:]))
    report("rho = 1/2: these energies cover", (chained, SHARP[0][0], SHARP[-1][1]), (True, "-0.6341575", "-0.611646"))
    for e_a, e_b, m in EDGE:
        word = sigma("A", m)
        report(f"rho = 1/2: eigenvalues in ({e_a}, {e_b}) of the open chain with bond word sigma^{m}(A), "
               f"{len(word) + 1} sites (three or more force bulk spectrum there)", levels_in(word, half, e_a, e_b), 7)


def stage_label():
    pairs_in_order = two_letter_factors()
    want = z_lin((1, z_pow(-3)), (1, z_pow(-5)))
    report("beta^-3 + beta^-5 = -beta^-1 + 2 beta^-2 + beta^-3 in Z[beta]",
           want, z_lin((-1, z_pow(-1)), (2, z_pow(-2)), (1, z_pow(-3))))
    turns = {(y + x, half_turns(single(a, b), 6, (F(r0) + F(r1)) / 2, centre((F(r0) + F(r1)) / 2), y, x))
             for r0, r1, a, b in ROWS for y, x in two_letter_factors()}
    report("one common arc, n = 6, centres of the six rows: half turns per block (blocks A_6, B_6, C_6 have 44, 37, 24 "
           "bonds, so a block contributes 9, 8, 5 to the number of levels below)", sorted(turns), [("AA", 35), ("AB", 29), ("AC", 19), ("BA", 35), ("CA", 35)])
    report("9 beta^-1 + 8 beta^-2 + 5 beta^-3 = beta^6 (beta^-3 + beta^-5)",
           z_lin((9, z_pow(-1)), (8, z_pow(-2)), (5, z_pow(-3))), z_mul(z_pow(6), want))
    for r0, r1, a, b in ROWS:
        rho = (F(r0) + F(r1)) / 2
        got = (ids_label(family(a, b), 8, rho, centre(rho)), ids_label(single(a, b), 6, rho, centre(rho)))
        report(f"IDS at rho = {float(rho)}, E = {float(centre(rho)):.7f} from half turns (family n = 8, one arc n = 6), "
               "as (c0, c1, c2) in Z[beta]", got, (want, want))
    for e_a, e_b, a, b, n in SHARP:
        e = (F(e_a) + F(e_b)) / 2
        if ids_label(single(a, b), n, F(1, 2), e) != want:
            report(f"IDS on [{e_a}, {e_b}] at rho = 1/2", False)
            break
    else:
        report(f"the {len(SHARP)} energy pieces at rho = 1/2 carry the same IDS", True)
    r0, r1, a, b = ROWS[-1]
    rho, below, count = (F(r0) + F(r1)) / 2, [], []
    for y, x in pairs_in_order:
        left, block = sigma(y, 8), sigma(x, 8)
        below.append(len(block) - half_turns(family(a, b), 8, rho, centre(rho), y, x))
        both = left + block
        count.append(block.count("C") + sum(both[i - 2:i + 1] == "BAB" for i in range(len(left), len(both))))
    report("family n = 8: block length minus half turns for AA, AB, AC, BA, CA equals #C + #BAB of the block X after Y "
           "(BAB counted at its last letter)", (below, below == count), ([31, 26, 16, 31, 32], True))
    word = sigma("A", 12)
    bab = sum(word[i:i + 3] == "BAB" for i in range(len(word) - 2))
    got = levels_below(word, F(1, 2), F("-0.6229"))
    report(f"cross-check: open chain sigma^12(A), {len(word) + 1} sites, rho = 1/2: levels below -0.6229 minus "
           "(#C + #BAB) is at most 1 in absolute value", abs(got - word.count("C") - bab) <= 1)


def stage_overlap():
    for ra, rb, e1, e2 in OLD:
        ra, rb, e1, e2 = F(ra), F(rb), F(e1), F(e2)
        lo = max(ra, F("0.47"))
        inside = all(abs(e - centre(r)) <= HALF_WIDTH for e in (e1, e2) for r in (lo, rb))
        report(f"older box rho in [{float(ra):.8f}, {float(rb):.8f}] with energies [{float(e1)}, {float(e2)}] lies in the "
               "window |E - centre| <= 1/100 (for rho >= 0.47)", inside)


def sample_check(rounds=60):
    """Spot check of the arc arithmetic: exact images of random points of K_Y at random points of the boxes."""
    rnd, pairs = Random(1), two_letter_factors()
    for _ in range(rounds):
        r0, r1, a, b = rnd.choice(ROWS)
        cones, n = (family(a, b), 8) if rnd.random() < .5 else (single(a, b), 6)
        i = rnd.randrange(SUBBOXES)
        ra = F(r0) + (F(r1) - F(r0)) * F(i, SUBBOXES)
        rb = F(r0) + (F(r1) - F(r0)) * F(i + 1, SUBBOXES)
        rho = ra + (rb - ra) * F(rnd.randrange(101), 100)
        e_a, e_b = centre(rb) - HALF_WIDTH, centre(ra) + HALF_WIDTH
        e = e_a + (e_b - e_a) * F(rnd.randrange(101), 100)
        y, x = rnd.choice(pairs)
        lo, hi = cones[y]
        if lo < hi:
            z = F(lo + (hi - lo) * rnd.randrange(101) // 100, S)
        else:                        # a point of the arc through infinity
            z = F(lo, S) + F(rnd.randrange(1000), 7) if rnd.random() < .5 else F(hi, S) - F(rnd.randrange(1000), 7)
        t2 = {"A": rho ** 4, "B": rho ** 2, "C": F(1)}
        for letter in sigma(x, n):
            z = t2[letter] / (e - z)
        image = push(cones[y], sigma(x, n), make_box(ra, rb, e_a, e_b))
        q = z * S
        contained = (image[0] <= q <= image[1]) if image[0] <= image[1] else (q >= image[0] or q <= image[1])
        if not contained:
            return False
    return True


# ------------------------------------------------------------------------------------------------ controls
# For every omitted adjacency: a level n, energies E1, E2 at rho = 1/2, and arcs that satisfy the other four
# inclusions for all E in [E1, E2], although there is bulk spectrum in (E1, E2); m names the chain sigma^m(A) whose
# eigenvalue count shows this.
OMIT = {
    "AB": (0, "-0.640", "-0.638", {"A": ("-0.15", "0.11"), "B": ("-0.15", "0.11"), "C": ("-2.08", "-1.30")}, 10),
    "BA": (0, "-0.640", "-0.638", {"A": ("-0.15", "0.11"), "B": ("-0.52", "-0.31"), "C": ("-2.08", "-1.30")}, 10),
    "AC": (0, "-1.078", "-1.076", {"A": ("-0.1", "0"), "B": ("-0.3", "-0.2"), "C": ("-0.1", "0")}, 9),
    "CA": (0, "-1.078", "-1.076", {"A": ("-0.1", "0"), "B": ("-0.3", "-0.2"), "C": ("-1.1", "-0.9")}, 9),
    "AA": (5, "-0.5132", "-0.5131", {"A": ("6.26", "17.50"), "B": ("-1.83", "-1.47"), "C": ("-0.82", "-0.67")}, 12),
}


def repelling_point(n, rho, e, start=F(-1, 3), rounds=3):
    """Approximate common repelling point of the level-n blocks: a few exact inverse steps z -> E - t^2/z along
    sigma^n(A), rounded to 10^-30 after every bond.  Only used to propose arcs."""
    t2 = {"A": rho ** 4, "B": rho ** 2, "C": F(1)}
    z = start
    for _ in range(rounds):
        for letter in reversed(sigma("A", n)):
            z = F(down(e - t2[letter] / z), S) if z else F(1)
    return z


def search_single(n, rho, e_a, e_b, depth=14):
    """Try all arcs [s + 2^-i, s - 2^-j] through infinity, 1 <= i, j <= depth, s the repelling point at mid-energy."""
    s, box = repelling_point(n, rho, (e_a + e_b) / 2), make_box(rho, rho, e_a, e_b)
    s, pairs = F(down(s), S), two_letter_factors()
    for i in range(1, depth + 1):
        for j in range(1, depth + 1):
            a, b = down(s + F(1, 2 ** i)), down(s - F(1, 2 ** j))
            if b < a and accept({x: (a, b) for x in "ABC"}, n, [box], pairs)[0]:
                return i, j
    return None


def stage_controls():
    half, pairs = F(1, 2), two_letter_factors()
    # 1. one common arc: the arc on the short side fails, the other one passes
    e = F("-0.6229")
    box = [make_box(half, half, e, e)]
    # n = 8: the attracting directions lie near 29.0 (A), -0.197 (B), -0.412 (C); the shortest arc covering them
    # runs from 29.0 through infinity to -0.197 and contains the common repelling direction near -0.34.
    fam = {"A": cone("28", "30"), "B": cone("-0.20", "-0.19"), "C": cone("-0.42", "-0.40")}
    report("control 1: narrow family at rho = 1/2, E = -0.6229, n = 8 passes", accept(fam, 8, box, pairs), (True, 5))
    got = [accept(single("28", "-0.19"), n, box, pairs)[0] for n in range(4, 13)]
    report("control 1: the shortest common arc [28, -0.19] around these three arcs, n = 4..12", got, [False] * 9)
    got = [accept(single("-0.33", "-0.35"), n, box, pairs)[0] for n in range(4, 13)]
    report("control 1: the complementary choice, the common arc [-0.33, -0.35] that avoids the repelling direction, "
           "n = 4..12", got, [False] + [True] * 8)
    # 2. one adjacency left out
    for omit in pairs:
        n, e_a, e_b, arcs, m = OMIT[omit]
        rest = tuple(p for p in pairs if p != omit)
        cones, boxes = {x: cone(*arcs[x]) for x in "ABC"}, [make_box(half, half, F(e_a), F(e_b))]
        four = verify(cones, n, boxes, rest)
        refused = accept(cones, n, boxes, rest)
        all_five = verify(cones, n, boxes, pairs)[0]
        levels = levels_in(sigma("A", m), half, e_a, e_b)
        report(f"control 2: without {omit} the other four inclusions hold for all E in [{e_a}, {e_b}] (n = {n}), the "
               f"certificate refuses, the full list fails, and sigma^{m}(A) has at least 3 levels there",
               (four, refused, all_five, levels >= 3),
               ((True, 4), (False, f"list of adjacencies incomplete, missing ['{omit}']"), False, True))
    # 3. energies at the edges of the gap
    tables = [family(r[2], r[3]) for r in ROWS] + [single(r[2], r[3]) for r in ROWS] + [single(r[2], r[3]) for r in SHARP]

    def attempts(e_a, e_b):
        """Levels 4..11: does the search for one common arc succeed, and how many arcs of the tables are accepted."""
        found = [search_single(n, half, F(e_a), F(e_b)) is not None for n in range(4, 12)]
        return any(found), sum(accept(c, n, [make_box(half, half, F(e_a), F(e_b))], pairs)[0]
                               for n in range(4, 12) for c in tables)

    found = [search_single(n, half, e, e) is not None for n in range(5, 12)]
    report("control 3: the arc search succeeds at E = -0.6229 for n = 5..11", found, [True] * 7)
    for e_a, e_b, m in EDGE:
        report(f"control 3: E in [{e_a}, {e_b}], where there is bulk spectrum, n = 4..11: search, accepted table arcs",
               attempts(e_a, e_b), (False, 0))
    for e in ("-0.63416", "-0.611645"):
        report(f"control 3: single energy {e} at the floating gap edge, n = 4..11: search, accepted table arcs",
               attempts(e, e), (False, 0))
    # 4. an energy in another gap: the inclusions hold, the label tells the gaps apart
    e = F("-0.6345")
    i, j = search_single(8, half, e, e)
    s = F(down(repelling_point(8, half, e)), S)
    cones = {x: (down(s + F(1, 2 ** i)), down(s - F(1, 2 ** j))) for x in "ABC"}
    g1 = z_lin((1, z_pow(-3)), (1, z_pow(-5)))
    label = ids_label(cones, 8, half, e)
    report("control 4: at E = -0.6345 one arc passes (n = 8), but the IDS is -2 - 8 beta + 5 beta^2, not that of G1",
           (accept(cones, 8, [make_box(half, half, e, e)], pairs)[0], label, label == g1), (True, (-2, -8, 5), False))


def main():
    t0 = time.time()
    stage_word()
    stage_family()
    stage_single()
    stage_sharp()
    stage_label()
    stage_overlap()
    report("spot check: 60 exact images of random points lie in the computed arcs", sample_check(), True)
    stage_controls()
    print(f"{COUNT['ok']} checks ok, {COUNT['FAIL']} failed, {time.time() - t0:.1f} s")
    good = COUNT["FAIL"] == 0
    print("RESULT: as stated" if good else "RESULT: FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
