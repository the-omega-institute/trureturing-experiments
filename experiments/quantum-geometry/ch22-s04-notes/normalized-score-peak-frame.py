"""Peak frame of the normalized Robin score on zero-gate rays of odd parents.

Run from the repository root with python-flint 0.9.0:
python3 experiments/quantum-geometry/ch22-s04-notes/normalized-score-peak-frame.py

The program compares the threshold rule of the note with direct evaluation,
checks the inequalities used in the proof, and lists the depths t <= 3000
at which odd parents of one depth do not share a peak frame.  The exact
first such depth among multiples of three is computed by
replay/robin-hurwitz-products.py (check_first_score_split).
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


def big_f(y, h):
    return 1 + arb(63) / 64 * y.log() / (h / y).log1p()


def peak_by_rule(y, h):
    k = 0
    while True:
        g = big_f(y + k * h, h) - 2 * arb(64)**k
        if g <= 0:
            return k
        if not g > 0:
            raise AssertionError("threshold comparison unresolved")
        k += 1


def peak_direct(q, c, frames=6):
    scores = []
    for k in range(frames):
        n = fmpz(64)**k * q
        scores.append(arb(n.divisor_sigma(1)) / (n * c * arb(n).log().log()))
    best = 0
    for k in range(1, frames):
        if scores[k] > scores[best]:
            best = k
        elif not scores[k] < scores[best]:
            raise AssertionError("score comparison unresolved")
    assert best < frames - 2
    return best


def main():
    ctx.prec = 300
    c = arb.const_euler().exp()
    h = arb(64).log()
    bad = 0
    for q in range(64**3 + 1, 64**3 + 40001, 2):
        if peak_direct(q, c) != peak_by_rule(arb(q).log(), h):
            bad += 1
    check("odd q in (64^3, 64^3 + 40000]: first score peak = first k with F(ln q + k ln64) <= 2*64^k",
          bad == 0)
    check("F(3 ln64) > 2, so no ray stops at frame 0 from depth 3 on", big_f(3 * h, h) > 2)
    check("(1 + 2/3)^2 = 25/9 < 32 and (1 + 1/3)^2 = 16/9 < 64", arb(25) / 9 < 32 and arb(16) / 9 < 64)
    ok = True
    for i in range(1, 400):
        y = 3 * h + arb(i) / 4
        for v in (arb(1) / 3, h, 2 * h, 5 * h):
            ok = ok and big_f(y + v, h) <= big_f(y, h) * (1 + v / y)**2
            ok = ok and big_f(y + v, h) > big_f(y, h)
    check("F increases and F(y+v) <= (1+v/y)^2 F(y) on a grid of y >= 3 ln64", ok)

    splits = []
    for t in range(3, 3001):
        y_min = t * h + (arb(1) / arb(64)**t).log1p()
        y_max = t * h + arb(2).log() + (-(arb(1) / arb(64)**t) / 2).log1p()
        lo, hi = peak_by_rule(y_min, h), peak_by_rule(y_max, h)
        if not 0 <= hi - lo <= 1:
            raise AssertionError("monotone step property failed")
        if hi != lo:
            splits.append((t, lo, hi))
    print("     split depths t <= 3000 (t, smallest odd parent, largest odd parent):", splits)
    bound = (arb(3000) * arb(3000).log()).log() / h
    check("at most log_64(X ln X) + 2 split depths up to X = 3000", len(splits) <= bound + 2)
    check("no split depth up to 3000 is a multiple of 3", all(t % 3 for t, _, _ in splits))
    check("each split frame occurs at most once", len({lo for _, lo, _ in splits}) == len(splits))

    # For each frame k the crossing F(y) = 2*64^k happens at one y; a depth t
    # splits at frame k exactly when y - k ln64 falls in [t ln64, t ln64 + ln 2).
    found = []
    for k in range(1, 13):
        target = 2 * arb(64)**k
        lo_y, hi_y = 3 * h, 3 * h
        while big_f(hi_y, h) < target:
            hi_y = 2 * hi_y
        for _ in range(200):
            mid = (lo_y + hi_y) / 2
            if big_f(mid, h) < target:
                lo_y = mid
            else:
                hi_y = mid
        t = int(((hi_y - k * h) / h).floor().unique_fmpz())
        y_min = t * h + (arb(1) / arb(64)**t).log1p()
        y_max = t * h + arb(2).log() + (-(arb(1) / arb(64)**t) / 2).log1p()
        a, b = peak_by_rule(y_min, h), peak_by_rule(y_max, h)
        neighbours_same = all(peak_by_rule(u * h + arb(1) / 10**6, h) == peak_by_rule(u * h + arb(2).log() - arb(1) / 10**6, h)
                              for u in (t - 1, t + 1))
        if not neighbours_same:
            raise AssertionError("split outside the predicted depth")
        if a != b:
            found.append((k, t, a, b))
    print("     splits for frames k = 1..12 (k, depth, peak frames):", found)
    check("every split found at frame k has peak frames (k, k+1)", all(a == k and b == k + 1 for k, _, a, b in found))
    check("no split depth for frames k <= 12 is a multiple of 3", all(t % 3 for _, t, _, _ in found))
    check("at least one split occurs for frames k <= 12", len(found) > 0)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
