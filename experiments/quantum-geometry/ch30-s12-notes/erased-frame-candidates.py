#!/usr/bin/env python3
"""Records with erased frames that keep a common-factor candidate
(section 30.12 of Geometric Intuition for Quantum Computing).

An address of depth s is q = 64^s + sum of frame values, 64^s <= q < 2*64^s
(the leading 1 is the sentinel).  Erase w consecutive frames at a fixed place.
Let n be the largest product of consecutive odd primes 3*5*7*... with
n <= 64^s, b(q) = n/gcd(q, n) and Z = 64^w - 1.  A completion q of a record
passes when Z*b(q)^2 < n.  H is the number of records with a passing
completion.

Checks:
  * depth 2: n = 1155, passing addresses are 385k for 11 <= k <= 21, the gates
    seen when the first or the last frame is kept, and H/64 = 11/64 for both;
  * depths 2 and 3, every window: no record has two passing completions, and
    H equals the number of passing addresses, so H does not depend on the
    window; depth 3 gives 217/4096 for one erased frame and 13/64 for two;
  * the maximally mixed single-measurement probabilities of section 30.12:
    conditioned on the positive octant, keeping the first frame gives about
    0.15594746 and keeping the last frame about 0.19244332, and for the pure
    state (0,-1,0) the first frame is more likely.  These use Arb balls.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/quantum-geometry/ch30-s12-notes/erased-frame-candidates.py
"""
import sys
from math import gcd
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def odd_primorial_up_to(limit):
    n, p = 1, 3
    while True:
        if all(p % d for d in range(3, int(p ** 0.5) + 1, 2)):
            if n * p > limit:
                return n
            n *= p
        p += 2


def passing(s, w):
    x = 64 ** s
    n = odd_primorial_up_to(x)
    z = 64 ** w - 1
    return n, [q for q in range(x, 2 * x) if z * (n // gcd(q, n)) ** 2 < n]


def record_counts(s, w, passed):
    """For each window place j (frames after the window), count records."""
    out = []
    for j in range(s - w + 1):
        low = 64 ** j
        window = 64 ** w
        records = {}
        for q in passed:
            key = (q // (low * window), q % low)
            records[key] = records.get(key, 0) + 1
        out.append((max(records.values()), len(records)))
    return out


def main():
    ctx.prec = 140
    # Depth two.
    n, passed = passing(2, 1)
    check("depth 2: n = 1155", n == 1155)
    check("depth 2, one erased frame: passing addresses are 385k, 11<=k<=21",
          passed == [385 * k for k in range(11, 22)])
    first = sorted({(q - 4096) // 64 for q in passed})
    last = sorted({q % 64 for q in passed})
    check("depth 2: first-frame gates 2,8,...,62", first == list(range(2, 63, 6)))
    check("depth 2: last-frame gates 11,...,21", last == list(range(11, 22)))
    for (most, h), name in zip(record_counts(2, 1, passed), ("last kept", "first kept")):
        check(f"depth 2, {name}: at most one passing completion, H = 11", most == 1 and h == 11)

    # Depth three.
    for w, expected in ((1, 217), (2, 13)):
        n, passed = passing(3, w)
        check(f"depth 3, w={w}: n = 255255", n == 255255)
        check(f"depth 3, w={w}: {expected} passing addresses", len(passed) == expected)
        for j, (most, h) in enumerate(record_counts(3, w, passed)):
            check(f"depth 3, w={w}, {j} frames after the window: unique completion, H = {expected}",
                  most == 1 and h == expected)

    # One spin-coherent direction measurement at depth two.
    geometry = run_path(str(Path(__file__).resolve().parents[1] / "replay" / "first-frame-qubit-minimum.py"))
    children, effect = geometry["children"], geometry["effect"]
    root = ((1, 0, 0), (0, 1, 0), (0, 0, 1))

    def cell(digits):
        v = root
        for d in digits:
            v = children(v)[d]
        return v

    def frame_digits(gate):
        return [gate // 16, gate // 4 % 4, gate % 4]

    def total(cells):
        area, moment = arb(0), [arb(0)] * 3
        for c in cells:
            a, m = effect(c)
            area += a
            moment = [x + y for x, y in zip(moment, m)]
        return area, moment

    octant = effect(root)
    n, passed = passing(2, 1)
    head = total(cell(frame_digits(g)) for g in first)
    tail = total(cell(frame_digits(a) + frame_digits(b)) for a in range(64) for b in last)

    def prob(event, r):
        num = event[0] + sum(x * y for x, y in zip(r, event[1]))
        den = octant[0] + sum(x * y for x, y in zip(r, octant[1]))
        return num / den

    check("octant area is pi/2", abs(octant[0] - arb.pi() / 2) < arb("1e-30"))
    p_head = prob(head, (0, 0, 0))
    p_tail = prob(tail, (0, 0, 0))
    print("     Pr(first kept | O) =", p_head.str(12), " Pr(last kept | O) =", p_tail.str(12))
    check("maximally mixed, first frame kept: 0.15594745 < P < 0.15594747",
          arb("0.15594745") < p_head < arb("0.15594747"))
    check("maximally mixed, last frame kept: 0.19244331 < P < 0.19244333",
          arb("0.19244331") < p_tail < arb("0.19244333"))
    check("book rounding 0.15594746 and 0.19244332",
          abs(p_head - arb("0.15594746")) < arb("5e-9") and abs(p_tail - arb("0.19244332")) < arb("5e-9"))
    diff = prob(tail, (0, -1, 0)) - prob(head, (0, -1, 0))
    print("     pure (0,-1,0): Pr(last) - Pr(first) =", diff.str(10))
    check("pure state (0,-1,0): the first frame is more likely", diff < 0)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
