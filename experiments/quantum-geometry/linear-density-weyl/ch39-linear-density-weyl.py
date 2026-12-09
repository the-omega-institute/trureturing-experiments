#!/usr/bin/env python3
"""Exact symplectic projection and cylindrical averaging controls."""

from fractions import Fraction as F


def symplectic(first, second):
    half = len(first) // 2
    return sum(
        first[i] * second[i + half] - first[i + half] * second[i]
        for i in range(half)
    )


def minus_multiple(first, second, multiple):
    return tuple(x - multiple * y for x, y in zip(first, second))


def check_pairs():
    coordinates = tuple(tuple(F(i == j) for i in range(6)) for j in range(6))
    trace_q = coordinates[:2]
    other_q, other_p = coordinates[2], coordinates[5]
    # P_i = T_i + alpha_i z_q + beta_i z_p and a compensating Q cross term.
    row1 = (F(1, 6), F(0), F(2, 3), F(1), F(0), F(3, 5))
    alpha2, beta2 = F(-4, 7), F(5, 9)
    cross_coefficient = row1[2] * beta2 - row1[5] * alpha2
    row2 = (cross_coefficient, F(3, 8), alpha2, F(0), F(1), beta2)
    rows = (row1, row2)
    assert symplectic(row1, row2) == 0
    for i, q in enumerate(trace_q):
        assert tuple(symplectic(q, row) for row in rows) == tuple(F(i == j) for j in range(2))

    projected = []
    for z in (other_q, other_p):
        z_perp = z
        for q, row in zip(trace_q, rows):
            z_perp = minus_multiple(z_perp, q, symplectic(z, row))
        assert all(symplectic(z_perp, row) == 0 for row in rows)
        assert all(symplectic(z_perp, q) == 0 for q in trace_q)
        projected.append(z_perp)
    assert symplectic(*projected) == symplectic(other_q, other_p) == 1


def check_cylindrical_tail():
    # Exact values at zero stand for Schwartz seeds; the normalization
    # cancels each Gaussian ground value algebraically.
    ground_at_zero = F(3, 7)
    left_zero, right_zero = F(2, 5), F(-4, 9)
    expected = left_zero * right_zero / ground_at_zero ** 2
    for extra_rows in (0, 1, 4, 11):
        left_extended = left_zero * ground_at_zero ** extra_rows
        right_extended = right_zero * ground_at_zero ** extra_rows
        normalization = ground_at_zero ** (2 * (extra_rows + 1))
        assert left_extended * right_extended / normalization == expected


if __name__ == '__main__':
    check_pairs()
    check_cylindrical_tail()
    print('linear canonical complement and vacuum-normalized averages verified exactly')
