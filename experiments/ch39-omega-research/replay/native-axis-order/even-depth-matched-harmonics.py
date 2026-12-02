"""Enclose one four-phase harmonic of the repeated bilateral orthogonality event.

Use python-flint 0.9.0. For depth d, the two selected phases on each side drive
the first and second imaginary axes. The unused third phase is Haar. The two
sides use the same harmonic orders a,b, with opposite signs in the offset
density. All angles are in radians. The reported coefficient multiplies epsilon
in the probability for starting frame [k] minus that for [1], at zero carrier.

Conventions and the depth-two integer enumeration are in the adjacent
even-depth-frame-harmonics.py. Each depth uses four complex 3-by-3 moments.
"""

import argparse
from itertools import product

from flint import acb, acb_mat, arb, ctx, fmpq, fmpz_mat


SIGNS = tuple(product((1, -1), repeat=2))
CROSS = ((0, 2), (1, 2), (2, 0), (2, 1))
IDENTITY = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])


def twice_mean_rotation(x, y):
    # Average the two signed rotations about (x,y,1) and (x,y,-1).
    return fmpz_mat([[0, x*y, y], [x*y, 0, -x], [-y, x, 0]])


def angle_integral(frequency):
    # Mean of exp(i*frequency*t) on [0, pi], continuous at zero.
    half = arb(frequency / 2)
    return acb(half).exp_pi_i() * half.sinc_pi()


def matched_coefficient(depth, a, b):
    cells = 1 << depth
    moments = {
        (u, v): IDENTITY * (angle_integral(fmpq(u*a, cells))
                            * angle_integral(fmpq(v*b, cells)))
        for u, v in SIGNS
    }
    gates = {s: acb_mat(twice_mean_rotation(*s)) for s in SIGNS}
    for level in range(1, depth + 1):
        denominator = cells >> level
        following = {}
        for u, v in SIGNS:
            value = acb_mat(3, 3)
            for x, y in SIGNS:
                # Undo the folded doubling map on each phase. Its inverse is
                # t'/2 on the positive sign and pi-t'/2 on the negative sign.
                shift = (u*a if x < 0 else 0) + (v*b if y < 0 else 0)
                phase = acb(fmpq(shift, denominator)).exp_pi_i()
                value += (moments[u*x, v*y] * gates[x, y]) * phase
            # Four equiprobable branches and the factor two in gates.
            following[u, v] = value / 8
        moments = following
    cosine_moment = sum(moments.values(), acb_mat(3, 3)).real / 4
    # Plancherel on A4 for conjugation by k = diag(-1,-1,1).
    entries = [cosine_moment[i, j] for i, j in CROSS]
    return sum(entry * entry for entry in entries) / 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("depth", type=int, help="positive even gate depth")
    parser.add_argument("a", type=int, help="harmonic order on primes 2 and 7")
    parser.add_argument("b", type=int, help="harmonic order on primes 3 and 11")
    parser.add_argument("--bits", type=int, default=160, help="Arb working precision")
    args = parser.parse_args()
    if args.depth < 2 or args.depth % 2:
        parser.error("depth must be a positive even integer")
    if min(args.a, args.b) < 1 or max(args.a, args.b).bit_length() > args.depth:
        parser.error("both harmonic orders must lie between 1 and 2^depth-1")
    if args.bits < 2:
        parser.error("Arb requires at least two bits of precision")
    ctx.prec = args.bits
    cells = 1 << args.depth
    numerator = twice_mean_rotation(1, 1)**args.depth
    locked_gap = fmpq(sum(numerator[i, j]**2 for i, j in CROSS), 2*cells**2)
    print("Frame contrast conditional on four all-positive sign cells:", locked_gap)
    print("Matched cosine coefficient for the selected orders:",
          matched_coefficient(args.depth, args.a, args.b))
    # The scale in the existence bound is rational. Keep its pi factor
    # positive even when a coarse precision is requested for the selected mode.
    with ctx.workprec(max(32, args.bits)):
        scale = fmpq(2, cells**2 * (cells-1)**4)
        print("Lower bound on the largest matched coefficient across all orders:",
              arb(scale) / arb.pi()**4)


if __name__ == "__main__":
    main()
