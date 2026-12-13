"""Exact composition of the calibrated native phase histories."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Replay requires assertions.")

native = run_path(str(Path(__file__).with_name("ch39-native-affine-endpoints.py")))
ONE, I, J = (native[name] for name in ("ONE", "I", "J"))
C, D = (native[name] for name in ("C", "D"))
ROTOR, TRIANGLE = (native[name] for name in ("ROTOR", "TRIANGLE"))
PHASE_BASES, SECOND_PHASE = (native[name] for name in ("PHASE_BASES", "SECOND_PHASE"))
HISTORIES, SIGNS = (native[name] for name in ("HISTORIES", "SIGNS"))
multiply, hopf, act, loop, phase, scale, cross = (
    native[name] for name in ("multiply", "hopf", "act", "loop", "phase", "scale", "cross")
)
block_moments, adaptive_blocks = (native[name] for name in ("block_moments", "adaptive_blocks"))


def bloch_with_identity(ray):
    return (1, ray[2], ray[3], ray[1])


def check_composition(lifts, eta):
    n = len(lifts)
    axis = scale(eta, (0, 0, Q(4, 5), Q(3, 5)))
    forward = loop(*TRIANGLE)
    reverse = loop(TRIANGLE[0], TRIANGLE[2], TRIANGLE[1])
    moments = [block_moments(lift, axis) for lift in lifts]
    blocks = [adaptive_blocks(moment) for moment in moments]
    assert all(sum(map(abs, moment)) <= Q(125, 72) * eta for moment in moments)
    atom_floor = ((1 - Q(125, 72) * eta) / 8)**n

    branches = []
    for lift in lifts:
        table = {}
        for b, s, t in HISTORIES:
            middle = act(forward, multiply(lift, phase(PHASE_BASES[b], s)))
            terminal = act(reverse, multiply(middle, phase(SECOND_PHASE, t)))
            table[b, s, t] = (bloch_with_identity(hopf(middle)), bloch_with_identity(hopf(terminal)))
        branches.append(table)

    coordinates = tuple(product(range(4), repeat=n))
    midpoint = dict.fromkeys(coordinates, Q(0))
    endpoint = dict.fromkeys(coordinates, Q(0))
    first = defaultdict(Q)
    second = defaultdict(Q)
    weights = {}
    for history in product(HISTORIES, repeat=n):
        b, s, t = zip(*history)
        independent = prod(w[b_i] for w, b_i in zip(blocks, b))
        parity = prod(s_i * t_i * m[b_i] for s_i, t_i, m, b_i in zip(s, t, moments, b))
        weight = (independent + parity) / 4**n
        assert weight >= atom_floor
        weights[history] = weight
        first[b, s] += weight
        second[t] += weight

        pairs = [table[event] for table, event in zip(branches, history)]
        for indices in coordinates:
            midpoint[indices] += weight * prod(pair[0][i] for pair, i in zip(pairs, indices))
            endpoint[indices] += weight * prod(pair[1][i] for pair, i in zip(pairs, indices))

    unit = (0,) * n
    assert sum(weights.values()) == 1
    assert all(weight == prod(w[i] for w, i in zip(blocks, b)) / 2**n
               for (b, _), weight in first.items())
    assert set(second.values()) == {Q(1, 2**n)}
    assert midpoint[unit] == endpoint[unit] == 1
    target = [bloch_with_identity(cross(axis, hopf(lift))) for lift in lifts]
    for indices in coordinates:
        assert midpoint[indices] == int(indices == unit)
        if all(indices):
            assert endpoint[indices] == prod(branch[i] for branch, i in zip(target, indices))
        elif indices != unit:
            assert endpoint[indices] == 0

    # At a fresh standalone input each phase pair has antipodal rays.
    for lift in lifts:
        a, b = (hopf(act(reverse, multiply(lift, phase(SECOND_PHASE, t)))) for t in SIGNS)
        assert a == scale(-1, b)
    return min(weights.values())


def spectrum_minima(n, eta):
    dimension = 2**n
    coherence = eta**n

    # One opposite-string sector of the density output, the normalized Choi
    # matrix, and the extension by a single spectator qubit.
    return (
        Q(1, dimension) - coherence/2,
        Q(1, dimension**2) - coherence/dimension,
        Q(1, 2*dimension) - coherence/2,
    )


def main():
    eta = Q(9, 16)
    lifts = (ONE, multiply(ROTOR, PHASE_BASES[1]), multiply(J, I))
    for n in (1, 2, 3):
        minimum_weight = check_composition(lifts[:n], eta)
        positivity, choi, spectator = spectrum_minima(n, eta)
        assert positivity >= 0 and choi < 0 and spectator < 0
        print(n, "cells, operators", positivity, choi, spectator, "sample atom minimum", minimum_weight)
    assert spectrum_minima(2, eta) == (Q(47, 512), -Q(17, 1024), -Q(17, 512))
    assert ((1 - Q(125, 72) * eta) / 8)**2 == Q(9, 1048576)
    assert spectrum_minima(3, Q(1, 2))[1:] == (0, 0)
    assert spectrum_minima(4, Q(72, 125))[0] > 0
    assert spectrum_minima(5, Q(72, 125))[0] < 0

    def facet(y, z):
        return (D*y - (1+C)*z)/D**2

    assert facet(D, 0) == 1 and facet(D*C, D**2) == -1
    assert facet(Q(3, 5), -Q(4, 5)) == Q(125, 72)


if __name__ == "__main__":
    main()
