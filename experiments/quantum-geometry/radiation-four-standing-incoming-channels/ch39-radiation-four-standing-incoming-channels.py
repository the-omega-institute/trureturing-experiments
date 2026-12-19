"""Exact resonant block and oscillator correction for the four-standing incoming channels."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

INCOMING_SHA = "613531dae8d52848abca39f2767426ed52f13e5c9952559b5386274181680442"

# Use |n> = (a^*/sqrt(2))^n |0>. Every ladder coefficient is rational.
# REAL_D is the coefficient of i in the dilation generator.
L = (2, 2, -1, -3)
M = ((1, 2, 3, 0), (2, 3, -1, 1), (3, -1, 2, 2), (0, 1, 2, -2))
P = ((Q(15, 4), 1, 1, -3), (1, Q(7, 4), 1, 1),
     (1, 1, 2, 1), (-3, 1, 1, -1))


def add(*vectors):
    out = defaultdict(Q)
    for vector in vectors:
        for mode, coefficient in vector.items():
            out[mode] += coefficient
    return {mode: coefficient for mode, coefficient in out.items() if coefficient}


def scale(coefficient, vector):
    return {mode: coefficient*value for mode, value in vector.items() if coefficient*value}


def transverse(matrix, vector):
    out = defaultdict(Q)
    for (i, n), value in vector.items():
        for j, row in enumerate(matrix):
            out[j, n] += row[i]*value
    return add(out)


def longitudinal(letter, vector):
    out = defaultdict(Q)
    for (i, n), coefficient in vector.items():
        for step, entry in letter(n):
            if n+step >= 0:
                out[i, n+step] += entry*coefficient
    return add(out)


def x(n):
    return ((1, 1), (-1, Q(n, 2)))


def real_d(n):
    return ((2, 1), (-2, -Q(n*(n-1), 4)))


def longitudinal_gap(level, vector, inverse=False):
    result = {}
    for (i, n), coefficient in vector.items():
        gap = -2*(n-level)
        if gap:
            result[i, n] = coefficient/gap if inverse else coefficient*gap
    return result


def transverse_gap(vector, inverse=False):
    result = {}
    for (i, n), coefficient in vector.items():
        gap = L[i]-L[0]
        if gap:
            result[i, n] = coefficient/gap if inverse else coefficient*gap
    return result


def resonant_part(vector):
    return {(i, n): value for (i, n), value in vector.items() if L[i] == L[0]}


def verify_channel(level, parity):
    # The prescribed effective block is [[5,3],[3,5]], with eigenvalues 5±3.
    delta = 5+3*parity
    v0 = {(0, level): Q(1), (1, level): Q(parity)}
    mx = longitudinal(x, transverse(M, v0))
    v1 = scale(-1, longitudinal_gap(level, resonant_part(mx), inverse=True))
    v3 = scale(-1, transverse_gap(mx, inverse=True))
    assert not add(longitudinal_gap(level, v1), transverse_gap(v3), mx)

    real_w = add(longitudinal(x, transverse(M, v1)),
                 transverse(P, v0), scale(-delta, v0))
    imag_w = longitudinal(real_d, v0)
    for w in (real_w, imag_w):
        assert not any(n == level and L[i] == L[0] for i, n in w)
        v2 = scale(-1, longitudinal_gap(level, resonant_part(w), inverse=True))
        v4 = scale(-1, transverse_gap(w, inverse=True))
        assert not add(w, longitudinal_gap(level, v2), transverse_gap(v4))

    # The fixture uses a genuinely noncommuting resonant compression.
    assert M[0][0]*P[0][1]+M[0][1]*P[1][1] != P[0][0]*M[0][1]+P[0][1]*M[1][1]
    bare = {(0, level): Q(1)}
    solve = scale(-1, longitudinal_gap(level, longitudinal(x, bare), inverse=True))
    assert longitudinal(x, solve)[0, level] == Q(1, 4)


def separated_windows():
    # Both axes are nonparallel and the chosen linear readout separates them.
    first, second = (Q(3, 2), Q(1, 3)), (Q(3, 2), -Q(1, 3))
    linear = (Q(1, 5), Q(2))
    values = sorted(sum(a*b for a, b in zip(linear, point)) for point in (first, second))
    for h in (Q(1, 3), Q(1, 10), Q(1, 10000)):
        radius = (values[1]-values[0])/(4*h)
        assert values[0]/h+radius < values[1]/h-radius


def main():
    parser = ArgumentParser(description=__doc__)
    siblings = Path(__file__).resolve().parent.parent
    name = "radiation-four-standing-incoming-loss"
    parser.add_argument("--incoming", type=Path, default=siblings/name/f"ch39-{name}.py")
    args = parser.parse_args()
    assert sha256(args.incoming.read_bytes()).hexdigest() == INCOMING_SHA
    for level in range(12):
        for parity in (-1, 1):
            verify_channel(level, parity)
    separated_windows()
    print("24 exact resonant effective matrix and residual checks")
    print("3 exact separated two-ray readout windows")


if __name__ == "__main__":
    main()
