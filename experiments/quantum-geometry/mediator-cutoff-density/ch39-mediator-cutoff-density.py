#!/usr/bin/env python3
"""Exact cosine-sector replay of the omitted mediator pair."""

from fractions import Fraction as F


def overlap_indices(test, left, right):
    return int(test == abs(left - right)), int(test == left + right)


def derivatives(test, cutoff, omitted, scale, speed, mass_squared, amplitude, momentum, hubble):
    mass_difference, mass_sum = overlap_indices(test, cutoff, omitted)
    momentum_difference, momentum_sum = overlap_indices(test, cutoff - 1, omitted)
    # On a torus of coordinate volume two, each positive cosine has unit norm.
    kinetic = momentum * (momentum_difference + momentum_sum) / (4 * hubble * scale)
    potential = amplitude / (4 * hubble) * (
        scale * mass_squared * (mass_difference + mass_sum)
        + speed ** 2 * cutoff * omitted / scale * (mass_difference - mass_sum)
    )
    return potential, kinetic


def check_sharp_cutoff(cutoff):
    scale, speed, hubble = F(5, 4), F(3, 7), F(2, 3)
    mass, coupling = F(4, 5), F(-2, 7)
    mass_squared = mass ** 2 + coupling ** 2
    amplitude, momentum = F(4, 11), F(7, 9)

    contributions = {}
    for omitted in range(cutoff + 1, 2 * cutoff + 2):
        position1, momentum1 = derivatives(
            1, cutoff, omitted, scale, speed, mass_squared, amplitude, momentum, hubble
        )
        position2, momentum2 = derivatives(
            2, cutoff, omitted, scale, speed, mass_squared, amplitude, momentum, hubble
        )
        contribution = position1 * momentum2 - momentum1 * position2
        if contribution:
            contributions[omitted] = contribution

    expected = amplitude * momentum / (16 * hubble ** 2) * (
        mass_squared + speed ** 2 * cutoff * (cutoff + 1) / scale ** 2
    )
    assert contributions == {cutoff + 1: expected}
    assert expected > 0


if __name__ == '__main__':
    for cutoff in (4, 5, 8, 32, 81):
        check_sharp_cutoff(cutoff)
    print('the single omitted mediator pair gives the marked density residual exactly')
