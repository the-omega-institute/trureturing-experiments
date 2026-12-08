#!/usr/bin/env python3
"""Exact shell control for resolvent convergence with divergent cutoff vectors."""

from fractions import Fraction


SHIFT = 3


def weights(cutoff):
    return tuple((n, n**6) for n in range(1, cutoff + 1))


def vacuum_resolvent(cutoff):
    # One normalized direction per shell has coupling n to the vacuum.
    shells = weights(cutoff)
    schur = sum(Fraction(coupling**2, energy + SHIFT) for coupling, energy in shells)
    assert schur < 1
    vacuum = 1 / (SHIFT - schur)
    excited = tuple(-vacuum * Fraction(coupling, energy + SHIFT) for coupling, energy in shells)
    assert SHIFT * vacuum + sum(coupling * value for (coupling, _), value in zip(shells, excited)) == 1
    assert all(coupling * vacuum + (energy + SHIFT) * value == 0
               for (coupling, energy), value in zip(shells, excited))
    return (vacuum, *excited), schur


def check_cutoffs(cutoff):
    larger = 2 * cutoff
    vector, schur = vacuum_resolvent(cutoff)
    answer, larger_schur = vacuum_resolvent(larger)
    assert 0 < larger_schur - schur < Fraction(1, 3 * cutoff**3)
    padded = vector + (0,) * (larger - cutoff)
    distance_squared = sum((new - old) ** 2 for new, old in zip(answer, padded))
    assert 0 < distance_squared < Fraction(1, cutoff**6)

    # The cutoff itself acting on the vacuum has one squared coupling n² per shell.
    raw_norm_squared = sum(coupling**2 for coupling, _ in weights(cutoff))
    assert raw_norm_squared == cutoff * (cutoff + 1) * (2 * cutoff + 1) // 6
    assert raw_norm_squared > Fraction(cutoff**3, 3)

    # A spectator direction beyond the cutoff has no raw energy and retains
    # its free energy in the extended comparison operator.
    outside_energy = (cutoff + 1) ** 6
    raw_tail = Fraction(1, SHIFT)
    free_tail = Fraction(1, outside_energy + SHIFT)
    assert raw_tail - free_tail > Fraction(1, 4)


if __name__ == '__main__':
    for radius in (1, 2, 4, 8, 16, 32):
        check_cutoffs(radius)
    print('exact resolvent tails converge while vacuum cutoff norms increase cubically')
