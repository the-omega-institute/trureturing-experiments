#!/usr/bin/env python3
"""Second reader: the ranges of rho in the note tribonacci-pair-block-bulk-gaps.md.  Exact arithmetic (Fractions, Z[beta])
except where a ball is named.  The older certificate tribonacci-pair-block-gaps-certificate.py is read from this directory.

1. the tables of the older certificate: boxes adjacent, r_a < r_b, E1 < E2, end points, gap index, minimal chain length;
2. at every joint between two pieces a common rho is taken and the energy intervals of both pieces are compared;
3. Theorem 3 against the older boxes on [0.47, rho_1] (G1) and [0.47, 1/2] (G2), and against J_rho at rho = 1/2;
4. the pieces cover (0, 1) for both gaps;
5. labels: #C+#BAB and #B+#C-#BAB per site give the two values of nu in Z[beta]; the mirror labels."""
import importlib
import sys
from fractions import Fraction as Q

sys.dont_write_bytecode = True
OLD = importlib.import_module("tribonacci-pair-block-gaps-certificate")
V = importlib.import_module("tribonacci-pair-block-bulk-gaps-second-reader-cover")

ok = True


def note(c, t):
    global ok
    ok &= bool(c)
    print("[%s] %s" % ("ok" if c else "FAIL", t), flush=True)


def hand(gap, r):
    return ((-r - r**2 / 2 + r**4, -r - Q(8, 5) * r**3) if gap == 1 else (-r + Q(3, 2) * r**4, -r + r**2 / 2 - Q(11, 10) * r**3))


def thm3(gap, r):
    """rational inner bounds of [E(x) - w x, E(x) + w x] at rational rho"""
    g = "G%d" % gap
    c, _ = V.frame(g)
    x = 1 - r
    e = 2 * c + V.rat(x * sum(Q(t) * x**i for i, t in enumerate(V.PCOEF[g])))
    m = Q(int((e * 10**20).floor().unique_fmpz()), 10**20)
    w = V.WID[g] * x
    return m + Q(1, 10**20) - w, m + w


def box_at(tab, r):
    return [(e1, e2) for a, b, e1, e2, _ in tab["boxes"] if a <= r <= b]


def main():
    tb = OLD.box_tables()
    want = {n: None for n in tb}
    for n, t in tb.items():
        b = t["boxes"]
        good = b[0][0] == t["start"] and all(p[1] == q[0] for p, q in zip(b, b[1:])) and all(p[0] < p[1] and p[2] < p[3] for p in b)
        note(good, "table %-12s gap G%d, chains with >= %2d bonds: %3d adjacent boxes, rho from %s to %s (%.9f), smallest E2-E1 = %.2e" % (
            n, t["gap"], t["L0"], len(b), b[0][0], b[-1][1], float(b[-1][1]), float(min(p[3] - p[2] for p in b))))
    # neighbouring boxes have overlapping energy intervals? (not needed for the argument; reported only)
    for n, t in tb.items():
        b = t["boxes"]
        gaps = sum(not (max(p[2], q[2]) < min(p[3], q[3])) for p, q in zip(b, b[1:]))
        print("      %s: neighbouring boxes whose energy intervals do not overlap: %d of %d (the count n_i identifies the gap anyway)" % (n, gaps, len(b) - 1))
    rho1 = Q(6068251, 12800000)
    half = Q(1, 2)
    name = {}
    for n, t in tb.items():
        name.setdefault(t["gap"], []).append((t["boxes"][0][0], t["boxes"][-1][1], n))
    for gap, r0, top in ((1, Q(1, 4), rho1), (2, Q(3, 10), half)):
        rows = sorted(name[gap])
        print("G%d pieces: (0, %s] by hand; %s; Theorem 3 on [47/100, 1)" % (gap, r0, ", ".join("[%s, %s] %s" % t for t in rows)))
        reach = r0
        for a, b, n in rows:
            note(a <= reach, "G%d: piece %s starts at %s <= %s" % (gap, n, a, reach))
            r = a                                       # a common rho of this piece and what is before it
            before = hand(gap, r) if r <= r0 else None
            if before is None:
                for a2, b2, n2 in rows:
                    if n2 != n and a2 <= r <= b2:
                        before = box_at(tb[n2], r)[0]
                        break
            here = box_at(tb[n], r)[0]
            print("      joint at rho = %s: energies before [%.7f, %.7f], here [%.7f, %.7f], overlap: %s" % (
                r, float(before[0]), float(before[1]), float(here[0]), float(here[1]), max(before[0], here[0]) < min(before[1], here[1])))
            reach = max(reach, b)
        note(reach == top, "G%d: hand derivation and older boxes cover (0, %s]" % (gap, top))
        note(Q(47, 100) < top, "G%d: overlap with Theorem 3 is [47/100, %.9f]" % (gap, float(top)))
        # inclusion of the older intervals in the window of Theorem 3 on the overlap, or at least an overlap
        inside = meet = tot = 0
        for a, b, n in rows:
            for ra, rb, e1, e2, _ in tb[n]["boxes"]:
                for r in (ra, rb):
                    if Q(47, 100) <= r <= top:
                        lo, hi = thm3(gap, r)
                        tot += 1
                        inside += lo <= e1 and e2 <= hi
                        meet += max(lo, e1) < min(hi, e2)
        print("      G%d: box ends with rho in the overlap: %d; older interval inside the window of Theorem 3: %d; meets it: %d" % (gap, tot, inside, meet))
        # the same for EVERY rho of the overlap: E(x) - w x increases with x, so on a box its minimum is at the right end r_b;
        # E_2 < E(1-r_b) - w (1-r_b) then puts the whole older interval below the window for all rho of the box
        p = [Q(t) for t in V.PCOEF["G%d" % gap]]
        w = V.WID["G%d" % gap]
        # derivative p0 - w + 2 p1 x + 3 p2 x^2 + 4 p3 x^3 on [1/2, 53/100]: lower bound term by term
        a, b = Q(1, 2), Q(53, 100)
        low = p[0] - w + sum(min((i + 1) * p[i] * a**i, (i + 1) * p[i] * b**i) for i in (1, 2, 3))
        sel = [(ra, rb, e2) for x0, x1, n in rows for ra, rb, e1, e2, _ in tb[n]["boxes"] if rb > Q(47, 100)]
        note(low > 0 and all(e2 < thm3(gap, rb)[0] - Q(2, 10**20) for _, rb, e2 in sel),
             "G%d: for every rho in [47/100, %.6f] the older interval lies strictly below the window of Theorem 3 (%d boxes; slope of the lower curve >= %.3f)" % (
                 gap, float(top), len(sel), float(low)))
    lo, hi = thm3(1, half)
    note(Q("-0.6329") < lo and hi < Q("-0.6129"), "G1 at rho = 1/2: window of Theorem 3 [%.6f, %.6f] inside J_{1/2} = [-0.6329, -0.6129]" % (float(lo), float(hi)))
    # J_rho = [e(rho) - 1/100, e(rho) + 1/100], e(rho) = 0.1556 - 1.557 rho, on [0.47, 1/2]
    good = True
    for k in range(0, 61):
        r = Q(47, 100) + Q(3, 100) * k / 60
        lo, hi = thm3(1, r)
        e = Q("0.1556") - Q("1.557") * r
        good &= e - Q(1, 100) < lo and hi < e + Q(1, 100)
    note(good, "G1: window of Theorem 3 inside J_rho at 61 values of rho in [0.47, 1/2] (e(rho) = 0.1556 - 1.557 rho, half width 1/100)")
    # the same for EVERY rho in [0.47, 1/2]: on each of 3000 pieces of x = 1 - rho in [1/2, 53/100], ball arithmetic gives
    # |E(x) - e(1 - x)| + w x < 1/100; and the older interval lies in J_rho for every rho of its box (e decreases with rho)
    from flint import arb
    c, _ = V.frame("G1")
    cf = [V.rat(Q(t)) for t in V.PCOEF["G1"]]
    pieces, ok_all, worst = 3000, True, 0.0
    for k in range(pieces):
        a = Q(1, 2) + Q(3, 100) * Q(k, pieces)
        b = Q(1, 2) + Q(3, 100) * Q(k + 1, pieces)
        x = arb(V.rat((a + b) / 2), V.rat((b - a) / 2))
        d = 2 * c + x * (cf[0] + x * (cf[1] + x * (cf[2] + x * cf[3]))) - V.rat(Q(1556, 10000)) + V.rat(Q(1557, 1000)) * (1 - x)
        t = abs(d) + V.rat(V.WID["G1"]) * x
        ok_all &= bool(t < V.rat(Q(1, 100)))
        worst = max(worst, float(t.upper()))
    note(ok_all, "G1: window of Theorem 3 inside J_rho for EVERY rho in [0.47, 1/2] (3000 pieces; |E - e| + w x <= %.6f < 0.01)" % worst)
    e = lambda r: Q(1556, 10000) - Q(1557, 1000) * r
    old = [(ra, rb, e1, e2) for n in ("LONG_G1_L10", "LONG_G1_L20", "LONG_G1_L40") for ra, rb, e1, e2, _ in tb[n]["boxes"] if rb > Q(47, 100)]
    note(bool(old) and all(e(max(ra, Q(47, 100))) - Q(1, 100) < e1 and e2 < e(rb) + Q(1, 100) for ra, rb, e1, e2 in old),
         "G1: older interval inside J_rho for every rho in [0.47, rho_1] (%d boxes); so both lie in one interval without spectrum" % len(old))
    # labels
    f = {"A": V.zb_pow(-1), "B": V.zb_pow(-2), "C": V.zb_pow(-3), "BAB": V.zb_pow(-5)}
    add = lambda *t: tuple(sum(s * z[i] for s, z in t) for i in range(3))
    nu1, nu2 = add((1, f["C"]), (1, f["BAB"])), add((1, f["B"]), (1, f["C"]), (-1, f["BAB"]))
    lab = lambda g: add(*[(q, V.zb_pow(-1 - i)) for i, q in enumerate(V.LAB[g])])
    note(nu1 == lab("G1") and nu2 == lab("G2"), "labels in Z[beta] (basis 1, beta, beta^2): G1 %s, G2 %s" % (nu1, nu2))
    one = (1, 0, 0)
    m1, m2 = add((1, one), (-1, nu1)), add((1, one), (-1, nu2))
    note(m1 == add((2, f["A"]), (-1, f["B"])) and m2 == add((2, f["B"]),), "mirror labels 1 - nu: G1 -> 2/beta - 1/beta^2, G2 -> 2/beta^2")
    vals = [float(sum(c * V.BETA**i for i, c in enumerate(z)).mid()) for z in (nu1, nu2, m2, m1)]
    note(len(set(round(v, 6) for v in vals)) == 4, "the four values of the IDS are different: %s; dimer gaps have %.6f and %.6f" % (
        ["%.6f" % v for v in vals], float(V.BI.mid()), 1 - float(V.BI.mid())))
    print("RESULT:", "as expected" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
