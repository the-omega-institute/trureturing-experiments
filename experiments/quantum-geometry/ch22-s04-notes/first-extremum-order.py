"""Order of the first absolute minimum and the first relative minimum on a ray.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/first-extremum-order.py

For every b in (5040, 60000] the program finds j (first minimum of R) and
i (first minimum of R / (e^gamma ln ln n)) directly, compares them with the
threshold description of the note, and checks the example b = 5042.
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


def strictly_less(u, v):
    if u < v:
        return True
    if u > v:
        return False
    raise AssertionError("comparison unresolved")


def ray(b, c, frames):
    out = []
    for k in range(frames):
        n = fmpz(64)**k * b
        big_l = c * arb(n).log().log()
        big_d = arb(n.divisor_sigma(1)) / n
        out.append((big_l, big_d))
    return out


def first_min(values):
    best = 0
    for k in range(1, len(values)):
        if strictly_less(values[k], values[best]):
            best = k
    return best


def main():
    ctx.prec = 200
    c = arb.const_euler().exp()
    h = arb(64).log()
    check("ln 5041 > 2 ln 64, so Q_k / Q_(k+1) > 32 on every ray", arb(5041).log() > 2 * h)
    frames = 8
    bad = 0
    count_i_gt_j = count_equal = count_i_lt_j = 0
    for b in range(5041, 60001):
        data = ray(b, c, frames)
        r = [big_l - big_d for big_l, big_d in data]
        rel = [(big_l - big_d) / big_l for big_l, big_d in data]
        t = [big_d / big_l for big_l, big_d in data]
        q = [(data[k + 1][1] - data[k][1]) / (data[k + 1][0] - data[k][0]) for k in range(frames - 1)]
        j, i = first_min(r), first_min(rel)
        # the minima must be interior to the computed window
        if max(i, j) >= frames - 2:
            bad += 1
            continue
        j_threshold = next(k for k in range(frames - 1) if not strictly_less(1, q[k]))
        i_threshold = next(k for k in range(frames - 1) if not strictly_less(t[k], q[k]))
        ratios_ok = all(q[k] > 32 * q[k + 1] for k in range(frames - 2))
        if not (j == j_threshold and i == i_threshold and ratios_ok and all(x < 2 for x in t)):
            bad += 1
        if i > j:
            count_i_gt_j += 1
            if not r[j] > 0:
                bad += 1
        elif i == j:
            count_equal += 1
        else:
            count_i_lt_j += 1
            if not (j == i + 1 and r[j] < 0):
                bad += 1
    check("b in (5040, 60000]: j = first k with Q_k <= 1, i = first k with Q_k <= T_k, "
          "Q_k > 32 Q_(k+1), T_k < 2, and the sign rules hold", bad == 0)
    print(f"     i > j: {count_i_gt_j}, i = j: {count_equal}, i < j: {count_i_lt_j}")
    check("the case i > j occurs on this range", count_i_gt_j > 0)

    b = 64 * (64 + 14) + 50
    data = ray(b, c, frames)
    r = [big_l - big_d for big_l, big_d in data]
    rel = [(big_l - big_d) / big_l for big_l, big_d in data]
    check("gates 14, 50 from the sentinel give b = 5042", b == 5042)
    check("b = 5042: absolute margin lowest at frame 0", first_min(r) == 0)
    check("b = 5042: relative margin lowest at frame 1", first_min(rel) == 1)
    check("b = 5042: the whole ray is strictly positive", all(x > 0 for x in r))
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
