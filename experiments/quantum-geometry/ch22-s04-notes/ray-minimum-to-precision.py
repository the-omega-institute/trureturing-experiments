"""Enclose the least Robin margin of a zero-gate ray from one endpoint.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/ray-minimum-to-precision.py

The program runs the rule of the note on every q in (5040, 20000] for
p = 0, 6, 20, 50, compares the returned interval with the minimum found by
direct evaluation, and rechecks the numbers of the example q = 3^292.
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


def candidates(q, odd_ratio_times_power, c):
    """Return x, W, B and j of the single-endpoint rule (V = upper end of W)."""
    x = arb(q).log() / arb(64).log()
    w = 63 * x * odd_ratio_times_power / (64 * c)
    v = w.upper()
    j = 0
    while not arb(64)**j >= v:
        j += 1
    return x, w, q.bit_length(), j


def choose(x, w, bits, j, p, c):
    """Return (chosen frame, number of terms s, allowed excess 11 C b_s / 20, z)."""
    ell = (arb(bits + 2 + 6 * j) / 3).log() / arb(2).log()
    ell = int(ell.floor().unique_fmpz())
    assert ell >= 2
    s = max(1, -(-(p + 1) // (2 * ell)))
    u = 1 / (2 * (x + j) + 1)
    eta = w / (x * arb(64)**j)
    t = sum(2 * u**(2 * i + 1) / (2 * i + 1) for i in range(s))
    b = 2 * u**(2 * s + 1) / ((2 * s + 1) * (1 - u**2))
    z_ball = t + b / 2 - eta
    assert z_ball.rad() <= (b / 20).lower()
    z = arb(z_ball.mid())
    frame = j if z >= 0 else j + 1
    return frame, s, 11 * c * b / 20, z_ball, b


def main():
    ctx.prec = 300
    c = arb.const_euler().exp()
    failures = 0
    total = 0
    for q in range(5041, 20001):
        a = (q & -q).bit_length() - 1
        m = q >> a
        ratio = arb(fmpz(m).divisor_sigma(1)) / (m * 2**a)
        x, w, bits, j = candidates(q, ratio, c)
        lowest = min((margin(64**k * q, c) for k in (j, j + 1)), key=lambda r: r.mid())
        for p in (0, 6, 20, 50):
            total += 1
            frame, s, allowed, _, _ = choose(x, w, bits, j, p, c)
            half = arb(2)**(-(p + 1))
            if not allowed <= half:
                failures += 1
                continue
            r = margin(64**frame * q, c)
            if not (r - lowest <= allowed + arb(2)**-250):
                failures += 1
                continue
            # an enclosure of width at most 2^-(p+1), then the returned interval
            lo, hi = r.lower(), r.upper()
            if not (hi - lo) <= half:
                failures += 1
                continue
            big_l, big_u = lo - half, hi
            if not (big_l <= lowest and lowest <= big_u and big_u - big_l <= 2 * half):
                failures += 1
    check(f"{total} runs (q in (5040, 20000], p = 0, 6, 20, 50): interval width <= 2^-p and "
          "it contains the ray minimum; chosen frame exceeds it by at most 11 C b_s / 20", failures == 0)

    q = 3**292
    x = arb(q).log() / arb(64).log()
    w = 63 * x * (arb(3 * q - 1) / (2 * q)) / (64 * c)
    v = arb(1279) / 20
    check("V = 63.95 is admissible for 3^292 and gives j = 1",
          v >= w and v <= w * (1 + arb(1) / 463) and 1 < v <= 64)
    j = 1
    bits = q.bit_length()
    u = 1 / (2 * (x + j) + 1)
    eta = w / (x * arb(64)**j)
    t1 = 2 * u
    b1 = 2 * u**3 / (3 * (1 - u**2))
    z = t1 + b1 / 2 - eta
    check("one term: T_1 + b_1/2 - eta in (-0.00023650, -0.00023649), so frame 2 is chosen",
          z > arb("-0.00023650") and z < arb("-0.00023649"))
    check("b_1 < 1.7140e-7", b1 < arb("1.7140e-7"))
    bounds = []
    for s in (1, 2, 3):
        b = 2 * u**(2 * s + 1) / ((2 * s + 1) * (1 - u**2))
        bounds.append(11 * c * b / 20)
    check("allowed excess 11 C b_s / 20 below 1.6790e-7, 4.0730e-12, 1.1770e-16 for s = 1, 2, 3",
          bounds[0] < arb("1.6790e-7") and bounds[1] < arb("4.0730e-12") and bounds[2] < arb("1.1770e-16"))
    check("frame 2 is indeed the lowest frame of 3^292", margin(64**2 * q, c) < margin(64 * q, c))
    ell = int(((arb(bits + 2 + 6 * j) / 3).log() / arb(2).log()).floor().unique_fmpz())
    check("for 3^292, ell = 7 and u <= 2^-ell", ell == 7 and u <= arb(2)**(-ell))
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
