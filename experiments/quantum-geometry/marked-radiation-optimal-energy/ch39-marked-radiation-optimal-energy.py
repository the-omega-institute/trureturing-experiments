"""Exact band counts and Bose factors for the marked scalar energy estimate.

Run with Python 3 and NumPy. The geometric defect uses speed-one lengths.
The finite occupation controls use one momentum-conserving triad at a time.
"""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import factorial, pi, prod, sqrt

import numpy as np


def integer_below_radical(value, coefficient, radicand):
    """Decide value <= coefficient * sqrt(radicand) by integer operations."""
    if coefficient >= 0:
        return value <= 0 or value**2 <= coefficient**2 * radicand
    return value < 0 and value**2 >= coefficient**2 * radicand


def defect_at_most(q_squared, q_dot_k, k_squared, cap):
    """Decide |q|+|k-q|-|k| <= cap, assuming |q|<=|k|."""
    assert 0 < q_squared <= k_squared
    # Squaring |k-q| <= |k|+cap-|q| first leaves
    # 2(|k|+cap)|q| <= 2 k.q + cap^2 + 2 cap |k|.
    offset = 2 * q_dot_k + cap**2
    if not integer_below_radical(-offset, 2 * cap, k_squared):
        return False
    constant = 4 * q_squared * (k_squared + cap**2) - offset**2 - 4 * cap**2 * k_squared
    radical = 4 * cap * (offset - 2 * q_squared)
    return integer_below_radical(constant, radical, k_squared)


def count_band(incoming, band, caps):
    k_x, k_y, k_z = incoming
    k_squared = sum(value**2 for value in incoming)
    assert (4 * band)**2 <= k_squared
    axis = np.arange(1 - 2 * band, 2 * band, dtype=np.int64)
    y, z = axis[:, None], axis[None, :]
    totals = {cap: [0, 0, 0.] for cap in caps}
    widest = max(caps)
    for x in axis:
        q_squared = x**2 + y**2 + z**2
        q_dot_k = k_x * x + k_y * y + k_z * z
        area_squared = k_squared * q_squared - q_dot_k**2
        candidate = (
            (q_squared >= band**2) & (q_squared < (2 * band)**2)
            & (area_squared <= 4 * band * widest * k_squared)
        )
        for squared, dot, area in zip(q_squared[candidate], q_dot_k[candidate], area_squared[candidate]):
            squared, dot, area = int(squared), int(dot), int(area)
            p_squared = k_squared + squared - 2 * dot
            assert squared <= p_squared and k_squared <= 4 * p_squared <= 16 * k_squared
            for cap in caps:
                if area > 4 * band * cap * k_squared or not defect_at_most(squared, dot, k_squared, cap):
                    continue
                totals[cap][0] += 1
                totals[cap][1] += dot <= 0
                # Square the transverse bound to check it without roundoff:
                # area/k_squared <= 2*sqrt(q_squared)*cap.
                assert area**2 <= 4 * squared * cap**2 * k_squared**2
                # Direct defect controls the sharp geometric inequality.
                p_length, q_length, k_length = sqrt(p_squared), sqrt(squared), sqrt(k_squared)
                longitudinal = dot / k_length
                if area and longitudinal >= 0:
                    transverse_sq = area / k_squared
                    defect = transverse_sq * (
                        1 / (q_length + longitudinal) + 1 / (p_length + k_length - longitudinal)
                    )
                else:
                    defect = p_length + q_length - k_length
                if defect > 0:
                    ratio = area / (2 * k_squared * q_length * defect)
                    assert ratio <= 1 + 2e-12
                    totals[cap][2] = max(totals[cap][2], ratio)

    for cap, (count, backward, _) in totals.items():
        lattice_cell_radius = sqrt(3) / 2
        tube_volume = (
            pi * (sqrt(4 * band * cap) + lattice_cell_radius)**2
            * (4 * band + 2 * lattice_cell_radius)
        )
        assert count <= tube_volume
        assert count <= 145 * band**2 * (1 + cap)
        if cap < band:
            assert backward == 0
    return totals


def compare_exact_counts():
    band = 3
    caps = (0, 1, 3, 6)
    for k in ((17, 0, 0), (17, 12, 2)):
        k_squared = sum(value**2 for value in k)
        expected = {cap: [0, 0] for cap in caps}
        with localcontext() as context:
            context.prec = 70
            for q in product(range(-5, 6), repeat=3):
                q_squared = sum(value**2 for value in q)
                if not band**2 <= q_squared < (2 * band)**2:
                    continue
                p_squared = sum((a - b)**2 for a, b in zip(k, q))
                delta = Decimal(p_squared).sqrt() + Decimal(q_squared).sqrt() - Decimal(k_squared).sqrt()
                for cap in caps:
                    if delta <= Decimal(cap) + Decimal("1e-64"):
                        expected[cap][0] += 1
                        dot = sum(a * b for a, b in zip(k, q))
                        expected[cap][1] += dot <= 0
        actual = count_band(k, band, caps)
        assert expected == {cap: counts[:2] for cap, counts in actual.items()}
    # Integer boundary checks include an antiparallel contribution at cap=2|q|.
    assert defect_at_most(9, 51, 289, 0)
    assert not defect_at_most(9, -51, 289, 5)
    assert defect_at_most(9, -51, 289, 6)
    print("Two complete small lattice counts agree with 70-digit direct distances.")


def check_large_bands():
    for incoming in ((512, 0, 0), (333, 444, 111), (137, 216, 51)):
        print(f"Incoming k={incoming}, |k|={sqrt(sum(value**2 for value in incoming)):.4f}.")
        normalized_counts = []
        for band in (8, 16, 32, 64):
            totals = count_band(incoming, band, (0, 1, 3))
            count = totals[1][0]
            normalized_counts.append(count / band**2)
            assert totals[0][0] <= totals[1][0] <= totals[3][0]
            print(f"M={band:2d}, counts at D=0,1,3 {[totals[cap][0] for cap in (0,1,3)]}, "
                  f"count/M^2 at D=1={count / band**2:.6f}, "
                  f"maximum transverse ratio={totals[1][2]:.7f}.")
        assert max(normalized_counts) / min(normalized_counts) < 1.6
    for incoming in ((128, 0, 0), (80, 57, 33)):
        counts = count_band(incoming, 8, (7, 8, 16))
        assert counts[7][1] == 0 and counts[16][1] > 0
        print(f"Opposite-directed tail k={incoming}, counts at D=7,8,16 "
              f"{[counts[cap][1] for cap in (7,8,16)]}.")


def dyadic_band(mode):
    norm_squared = sum(value**2 for value in mode)
    return (norm_squared.bit_length() - 1) // 2


def monomial_norm_squared(occupations):
    return prod(factorial(amount) for amount in occupations.values())


def check_fock():
    coupling = Fraction(4, 7)
    spectator = (32, 0, 0)
    for first, second in (
        ((7, 0, 0), (1, 0, 0)),
        ((12, 0, 0), (1, 0, 0)),
        ((2, 0, 0), (3, 0, 0)),
        ((3, 0, 0), (3, 0, 0)),
        ((4, 0, 0), (0, 4, 0)),
    ):
        parent = tuple(a + b for a, b in zip(first, second))
        parent_band, first_band, second_band = map(dyadic_band, (parent, first, second))
        assert dyadic_band(spectator) not in (parent_band, first_band, second_band)
        active_factors = []
        for extra in (0, 9, 60):
            source = Counter((parent,) * 4 + (first,) * 3 + (second,) * 2 + (spectator,) * extra)
            target = source.copy()
            target[parent] -= 1
            target.update((first, second))
            amplitude_squared = coupling**2 * source[parent]**2 * Fraction(
                monomial_norm_squared(target), monomial_norm_squared(source)
            )
            occupied_bands = Counter()
            for mode, population in source.items():
                occupied_bands[dyadic_band(mode)] += population
            n_parent = occupied_bands[parent_band]
            n_first = occupied_bands[first_band]
            n_second = occupied_bands[second_band]
            localized_bound = coupling**2 * n_parent * (n_first + 1) * (n_second + 1)
            assert amplitude_squared <= (2 if first == second else 1) * localized_bound
            if len({parent_band, first_band, second_band}) == 3:
                assert amplitude_squared == localized_bound
            active_factors.append((amplitude_squared, localized_bound))
        assert active_factors[0] == active_factors[1] == active_factors[2]
        print(f"Active bands {(parent_band, first_band, second_band)}, repeated daughter {first == second}, "
              f"squared amplitude / local squared bound={active_factors[0][0] / active_factors[0][1]}.")
    print("An unrelated spectator band leaves every tested amplification unchanged.")


if __name__ == "__main__":
    compare_exact_counts()
    check_large_bands()
    check_fock()
