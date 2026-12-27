#!/usr/bin/env python3
"""An eight-level phase reader that recognizes all-zero blocks of up to 56
frames (section 30.12 of Geometric Intuition for Quantum Computing).

Prepare the equal superposition phi of the basis states labelled by
A = {0,1,3,13,32,36,43,52}.  A zero gate does nothing; every nonzero gate
multiplies the term a by exp(2 pi i a/57).  Project onto phi at the end and
report "all zero" on a click.

Checks:
  * the 56 ordered differences a - b (a != b in A) are the 56 nonzero
    residues modulo 57, each once;
  * for n = 0 nonzero gates the click is certain, and for 1 <= n <= 56 the
    false "all zero" probability is exactly 7/64 (exact cyclotomic count and
    floating-point evaluation);
  * the counting bound of the note, eps >= (n/d - 1)/(n - 1) for n = L + 1
    prefix states, gives exactly 7/64 at d = 8, L = 56 and 25/228 > 7/64 at
    L = 57;
  * real traceless symmetric 8 x 8 matrices form a space of dimension 35, and
    7/64 < 1/8, so the centered real prefix states have negative inner products.

Standard library only.  Run from the repository root:
    python3 experiments/quantum-geometry/ch30-s12-notes/zero-block-phase-reader.py
"""
import cmath
import sys
from fractions import Fraction

CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def main():
    A = [0, 1, 3, 13, 32, 36, 43, 52]
    diffs = sorted((a - b) % 57 for a in A for b in A if a != b)
    check("the 56 differences are 1..56 modulo 57, each once", diffs == list(range(1, 57)))

    for n in range(0, 57):
        # |sum_a w^(a n)|^2 = 8 + sum over ordered pairs of w^((a-b) n).
        exact = Fraction(8 + (56 if n % 57 == 0 else -1), 64)
        amp = sum(cmath.exp(2j * cmath.pi * a * n / 57) for a in A) / 8
        prob = abs(amp) ** 2
        expected = Fraction(1) if n == 0 else Fraction(7, 64)
        if n in (0, 1, 3, 19, 56) or exact != expected or abs(prob - float(expected)) > 1e-12:
            check(f"n={n} nonzero gates: report-empty probability {expected}",
                  exact == expected and abs(prob - float(expected)) < 1e-12)
    ok = all(Fraction(8 + (56 if n % 57 == 0 else -1), 64) == Fraction(7, 64) for n in range(1, 57))
    check("every 1 <= n <= 56 gives exactly 7/64", ok)

    def bound(d, length):
        n = length + 1
        return (Fraction(n, d) - 1) / (n - 1)

    check("counting bound at d=8, L=56 equals 7/64", bound(8, 56) == Fraction(7, 64))
    check("counting bound at d=8, L=57 equals 25/228 > 7/64",
          bound(8, 57) == Fraction(25, 228) and Fraction(25, 228) > Fraction(7, 64))
    check("real traceless symmetric 8x8 matrices: dimension 8*9/2 - 1 = 35", 8 * 9 // 2 - 1 == 35)
    check("tr(rho_i rho_j) - 1/8 <= 7/64 - 1/8 < 0", Fraction(7, 64) - Fraction(1, 8) < 0)

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        sys.exit(1)
    print(f"PASS {CHECKS} checks")


if __name__ == "__main__":
    main()
