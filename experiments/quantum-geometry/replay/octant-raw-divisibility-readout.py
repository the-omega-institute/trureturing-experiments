"""Certify the one-bit raw-address readout after a corner/center prefix.

The root axes correspond to (Y,Z,X) on the prepared qubit. The observer
gets only the next address's divisibility by 3 after conditioning on E_t.
Use python-flint 0.9.0 for directed spherical integrals.
"""

from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


blueprint = run_path(str(Path(__file__).with_name("blueprint-eight-state-recovery.py")))
frame, root = blueprint["frame"], blueprint["ROOT"]
geometry = blueprint["geometry"]
dot, cross, effect = (geometry[key] for key in ("dot", "cross", "effect"))
CORNER, CENTER = 21, 0


def preparation(a, b):
    # Trace out the two trailing qubits at zero dephasing. Permute (X,Y,Z)
    # into the geometric root axes (Y,Z,X).
    aa, bb = dot(a, a), dot(b, b)
    return (0, Fraction(aa - bb, aa + bb), Fraction(2 * dot(a, b), aa + bb))


def clicks(depth, states):
    parents = [(1, root)]
    for _ in range(depth):
        parents = [(64 * q + d, frame(tri, d)) for q, tri in parents for d in (CORNER, CENTER)]
    denominators = [arb(0) for _ in states]
    numerators = [arb(0) for _ in states]
    for q, tri in parents:
        area, moment = effect(tri)
        for i, r in enumerate(states):
            denominators[i] += area + dot(r, moment)
        for d in range(64):
            if (64 * q + d) % 3 == 0:
                area, moment = effect(frame(tri, d))
                for i, r in enumerate(states):
                    numerators[i] += area + dot(r, moment)
    return [a / b for a, b in zip(numerators, denominators)]


def corner_coefficients():
    # After n=3t corner substeps a local vertex (x,y,z) moves to
    # (x+n(y+z),y,z). A selected cell's relative mass is w/n to first
    # order. Its mean transverse coordinate is the average over vertices
    # of (y-z)/(y+z), divided by n. No selected cell touches the root axis.
    total, transverse = Fraction(0), Fraction(0)
    # The sentinel is 1 mod 3 and both allowed prefix digits are 0 mod 3.
    for d in range(2, 64, 3):
        tri = frame(root, d)
        sums = [y + z for x, y, z in tri]
        assert min(sums) > 0
        w = Fraction(abs(dot(tri[0], cross(tri[1], tri[2]))), prod(sums))
        slope = sum(Fraction(y - z, y + z) for x, y, z in tri) / 3
        total += w
        transverse += w * slope
    return total, transverse


def main():
    ctx.prec = 160
    plus = preparation((1, 1, 1, 0), (-1, 0, 0, 0))
    minus = preparation((1, 0, 0, 0), (1, 1, 1, 0))
    assert plus == (0, Fraction(1, 2), Fraction(-1, 2))
    assert minus == tuple(-v for v in plus)
    states = [tuple(arb(x.numerator) / x.denominator for x in r) for r in (plus, minus)]
    for t in (1, 2):
        p, m = clicks(t, states)
        assert p < m
        print(f"E_{t}: p_plus = {p}, p_minus = {m}, difference = {p - m}")
    u, v = corner_coefficients()
    assert (u, v) == (Fraction(2447, 900), Fraction(-21529, 81000))
    print(f"On a pure corner prefix, mean coefficient U = {u}, difference coefficient V = {v}")


if __name__ == "__main__":
    main()
