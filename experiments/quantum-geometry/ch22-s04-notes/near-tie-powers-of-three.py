"""Powers of 3 inside a prefix whose two candidate frames nearly tie.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/near-tie-powers-of-three.py

For n = 3^b every quantity is a closed form in b, so n is never written out.
The program checks the four tabulated examples and then runs the
construction of the note for k = 6, ..., 14 inside the prefixes 1 and 72.
"""

import sys

from flint import arb, ctx

CHECKS = 0


def check(label, condition):
    global CHECKS
    CHECKS += 1
    print(("ok   " if condition else "FAIL ") + label)
    if not condition:
        sys.exit(1)


def setup():
    c = arb.const_euler().exp()
    h = arb(64).log()
    l3 = arb(3).log()
    return c, h, l3


def delta(b, k, c, h, l3):
    """R(64^(k+1) 3^b) - R(64^k 3^b) as an Arb ball."""
    x = k * h + b * l3
    return c * (h / x).log1p() - arb(189) / 128 / arb(64)**k * (1 - (-(b + 1) * l3).exp())


def prefix_frames(b, big_h, l3, h):
    """Return r with big_h 64^r <= 3^b < (big_h+1) 64^r, or None if it fails."""
    y = b * l3 / h
    d = big_h.bit_length() // 6
    r = int(y.floor().unique_fmpz()) - d
    f = y - r
    lo, hi = arb(big_h).log() / h, arb(big_h + 1).log() / h
    if f > lo and f < hi:
        return r
    if f < lo or f >= hi:
        return None
    raise AssertionError("prefix test unresolved")


def minimum_frame(b, c, h, l3):
    """First k with delta_k > 0; by the note this is the unique minimizer."""
    k = 0
    while True:
        dk = delta(b, k, c, h, l3)
        if dk > 0:
            return k
        if not dk < 0:
            raise AssertionError("sign unresolved")
        k += 1


def main():
    ctx.prec = 256
    c, h, l3 = setup()
    table = [
        (1, 76609351, 20237158, 4, "3.77e-15", "3.78e-15", 4),
        (1, 76609366, 20237162, 4, "-1.35e-14", "-1.34e-14", 5),
        (72, 313791984898, 82891421514, 6, "4.95e-22", "4.96e-22", 6),
        (72, 313791986575, 82891421957, 6, "-1.15e-19", "-1.14e-19", 7),
    ]
    for big_h, b, r, k, lo, hi, where in table:
        check(f"H={big_h}, b={b}: 3^b begins with H followed by r={r} frames",
              prefix_frames(b, big_h, l3, h) == r)
        d = delta(b, k, c, h, l3)
        check(f"H={big_h}, b={b}: Delta_{k} in ({lo}, {hi})", d > arb(lo) and d < arb(hi))
        check(f"H={big_h}, b={b}: unique minimum after {where} frames", minimum_frame(b, c, h, l3) == where)
        floor_margin = c * (b * l3).log().log() - 3
        check(f"H={big_h}, b={b}: every margin on the ray is at least e^gamma ln ln n - 3 > 0",
              floor_margin > 0)
    check("H=72, b=313791984898: frame 7 minus frame 6 is (4.95, 4.96) x 10^-22, minimum at frame 6",
          minimum_frame(313791984898, c, h, l3) == 6)

    worst = arb(0)
    for big_h in (1, 72):
        for k in range(6, 15):
            d0 = arb(189) / 128 / arb(64)**k
            beta = h / (l3 * ((d0 / c).exp() - 1)) - k * h / l3
            centre = int(beta.floor().unique_fmpz())
            minus = centre - 1
            while prefix_frames(minus, big_h, l3, h) is None:
                minus -= 1
            plus = centre + 2
            while prefix_frames(plus, big_h, l3, h) is None:
                plus += 1
            dm, dp = delta(minus, k, c, h, l3), delta(plus, k, c, h, l3)
            ok = dm > 0 and dp < 0
            ok = ok and minimum_frame(minus, c, h, l3) == k and minimum_frame(plus, c, h, l3) == k + 1
            scaled = max(abs(dm), abs(dp)) * arb(64)**(2 * k)
            ok = ok and scaled < 10**4
            if scaled > worst:
                worst = scaled
            check(f"H={big_h}, k={k}: b-={minus}, b+={plus} give minima at k and k+1, "
                  f"|Delta| 64^(2k) <= {scaled.str(3)}", ok)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
