"""Check the single-endpoint rule for the minimum of a zero-gate Robin ray.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/single-endpoint-ray-error.py

For every q in (5040, 40000] the program chooses V and j as in the note,
locates the true ray minimum by direct evaluation and checks that it lies at
j or j+1 and that R(64^j q) exceeds it by at most delta.  It then rechecks
the numbers of the example q = 3^292.
"""

import sys

from flint import arb, ctx, fmpz

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def margin(n, c):
    n = fmpz(n)
    return c * arb(n).log().log() - arb(n.divisor_sigma(1)) / n


def main():
    ctx.prec = 200
    c = arb.const_euler().exp()
    h = arb(64).log()
    worst_ratio = arb(0)
    bad = at_j = at_next = 0
    for q in range(5041, 40001):
        a = (q & -q).bit_length() - 1
        m = q >> a
        x = arb(q).log() / h
        big_a = arb(fmpz(m).divisor_sigma(1)) / (m * 2**a)
        w = 63 * x * big_a / (64 * c)
        bits = q.bit_length()
        v = w.upper()  # an upper bound within a factor 1 + 2^-150 of W
        if not (v >= w and v <= w * (1 + arb(1) / bits)):
            bad += 1
            continue
        j = 0
        while not arb(64)**j >= v:
            if not arb(64)**j < v:
                raise AssertionError("unresolved choice of j")
            j += 1
        values = [margin(64**k * q, c) for k in range(j + 4)]
        # strict decrease before j, strict increase from j+1 on (checked to j+3)
        ok = all(values[k + 1] < values[k] for k in range(j))
        ok = ok and all(values[k + 1] > values[k] for k in range(j + 1, j + 3))
        delta = c * (j + arb(1) / 2) / (x * (x + j + arb(1) / 2))
        if values[j] < values[j + 1]:
            at_j += 1
        elif values[j + 1] < values[j]:
            at_next += 1
            excess = values[j] - values[j + 1]
            ok = ok and excess <= delta
            if ok and excess / delta > worst_ratio:
                worst_ratio = excess / delta
        else:
            ok = False
        if not ok:
            bad += 1
    check("q in (5040, 40000]: minima in {j, j+1}, excess at most delta", bad == 0)
    check("both cases occur: minimum at j and minimum at j+1", at_j > 0 and at_next > 0)
    print("     largest excess / delta on this range:", worst_ratio.str(6), f"({at_j} at j, {at_next} at j+1)")

    q = 3**292
    check("3^292 has 463 bits and 64^77 <= q < 2*64^77",
          q.bit_length() == 463 and 64**77 <= q < 2 * 64**77)
    x = arb(q).log() / h
    big_a = arb(3 * q - 1) / (2 * q)
    w = 63 * x * big_a / (64 * c)
    check("63.94709925876025 < W < 63.94709925876027",
          w > arb("63.94709925876025") and w < arb("63.94709925876027"))
    v = arb(1279) / 20
    check("V = 63.95 satisfies W <= V <= (1 + 1/463) W", v >= w and v <= w * (1 + arb(1) / 463))
    check("smallest j with 64^j >= 63.95 is j = 1", 64**0 < v and 64**1 >= v)
    r1, r2 = margin(64 * q, c), margin(64**2 * q, c)
    r0, r3 = margin(q, c), margin(64**3 * q, c)
    check("R(q) > R(64 q) > R(64^2 q) < R(64^3 q): minimum at frame 2", r0 > r1 > r2 and r3 > r2)
    excess = r1 - r2
    delta = c * (arb(3) / 2) / (x * (x + arb(3) / 2))
    check("excess R(64q) - R(64^2 q) in (0.00042106960136, 0.00042106960138)",
          excess > arb("0.00042106960136") and excess < arb("0.00042106960138"))
    check("delta in (0.00044046076398, 0.00044046076400)",
          delta > arb("0.00044046076398") and delta < arb("0.00044046076400"))
    check("excess / delta in (0.95597, 0.95598)",
          excess / delta > arb("0.95597") and excess / delta < arb("0.95598"))
    check("both margins are positive", r1 > 0 and r2 > 0)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
