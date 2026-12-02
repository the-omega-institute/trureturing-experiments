#!/usr/bin/env python3
"""Replay the cover arithmetic and spurion bounds for the charge-three model."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GENERAL = "ch39-general-flat-twists-yukawa-compatible-light-higgs-obstruction"
SPECTRUM = "ch39-instantonic-collision-twist-spectrum"
ADJACENT = "ch39-adjacent-pair-fixed-scale-actual-zero-unification-test"
SOURCES = {
    f"{GENERAL}.md": "26adb693f0764c1417f9ed17e5adbe28a8ead551fc564751b01f4f293a5e6578",
    f"{GENERAL}.py": "88a4125e603c743bc8337949e9d983e0858403957ffa8e27b896448728473bd2",
    f"{SPECTRUM}.md": "ba5272a7f605d3a4b24fd4f66a6f7e5adf28af8a1f0e8a91ad51b42bf669069f",
    f"{ADJACENT}.md": "91be241919249cb0875d6c6a1aff46f6f418ce56c9a73d23ee3543311ebf39ff",
}
PAIRS = tuple(combinations(range(4), 2))
BASIS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def norm_squared(momentum):
    return dot(momentum, momentum) + sum(momentum)**2


def determinant(matrix):
    total = 0
    for perm in permutations(range(len(matrix))):
        inversions = sum(i > j for i, j in combinations(perm, 2))
        total += (-1)**inversions * prod(row[j] for row, j in zip(matrix, perm, strict=True))
    return total


def wedge_pairing(left, right):
    return (
        left[0] * right[5] + left[5] * right[0]
        - left[1] * right[4] - left[4] * right[1]
        + left[2] * right[3] + left[3] * right[2]
    )


def check_double_covers(signs):
    two_forms = tuple(tuple(int(i == j) for i in range(6)) for j in range(6))
    # Evenness over Z follows from the symmetric integral pairing and zero diagonal.
    assert all(wedge_pairing(form, form) == 0 for form in two_forms)
    for bits in signs:
        pivot = bits.index(1)
        deck = BASIS[pivot]
        columns = tuple(
            tuple(2 * x for x in deck) if i == pivot else
            tuple(x - bits[i] * y for x, y in zip(axis, deck, strict=True))
            for i, axis in enumerate(BASIS)
        )
        rows = tuple(zip(*columns, strict=True))
        assert determinant(rows) == 2
        assert all(dot(bits, column) % 2 == 0 for column in columns)
        assert dot(bits, deck) == 1
        assert columns[pivot] == tuple(2 * x for x in deck)
        pullback = tuple(
            tuple(rows[i][k] * rows[j][l] - rows[i][l] * rows[j][k] for k, l in PAIRS)
            for i, j in PAIRS
        )
        for i, j in product(range(6), repeat=2):
            assert wedge_pairing(pullback[i], pullback[j]) == 2 * wedge_pairing(
                two_forms[i], two_forms[j]
            )
        assert 3 * determinant(rows) == 6
    print("15 sign covers: index 2, integral wedge pairing doubles, charge 3 pulls back to 6.")


def lowest_square_in_tenths(shift):
    centered = tuple((x + 5) % 10 - 5 for x in shift)
    assert norm_squared(centered) <= 500
    # Outside this box a single coordinate has absolute value >= 25.
    return min(
        norm_squared(tuple(10 * n + x for n, x in zip(momentum, centered, strict=True)))
        for momentum in product(range(-2, 3), repeat=4)
    )


def check_flat_endomorphism_spectra(signs):
    expected = {1: (50, 50, 30), 2: (50, 50, 30), 3: (100, 20, 80), 4: (100, 20, 80)}
    for bits in signs:
        shift = tuple(5 * bit for bit in bits)
        minima = tuple(
            min(
                lowest_square_in_tenths(tuple(x + drift for x in shift))
                for drift in (0, 4 * j, -4 * j)
            )
            for j in range(3)
        )
        assert minima == expected[sum(bits)]
    assert lowest_square_in_tenths((0, 0, 5, -5)) == 50
    print("Flat End(E) limits: all 15 signs and five j residues have square >= 1/5.")


def check_projection(full, flat):
    b = full["field_coefficients"]
    fields = ((1, 3, 2), (-4, 3, 1), (2, 3, 1), (-3, 1, 2), (6, 1, 1))
    assert tuple(sum(q) for q in ((1, -4, 3), (1, 2, -3), (-3, 6, -3))) == (0, 0, 0)
    fermions = tuple(b(*field, F(4, 3)) for field in fields)
    higgs = b(3, 1, 2, F(1, 3))
    sm = (F(41, 10), -F(19, 6), -7)
    projection = (F(2, 3), -F(6, 5), F(8, 15))
    assert sum(projection) == 0 and dot(projection, sm) == F(14, 5)
    assert dot(projection, higgs) == -F(2, 15)
    assert tuple(15 * dot(projection, row) for row in fermions) == (-24, 16, 8, -8, 8)
    weight = F(16 + 8 + 8, 15)
    assert (F(16, 15) / weight, F(8, 15) / weight) == (F(1, 2), F(1, 4))

    half_turn = (5, 3, -8)
    assert dot(half_turn, sm) == 67 and dot(half_turn, higgs) == 1
    for indices in ((0, 3), (1, 2, 4)):
        assert sum(dot(half_turn, fermions[i]) for i in indices) == 0
    weak_color = sm[1] - sm[2]
    assert weak_color == F(23, 6)
    assert sum(fermions[i][1] - fermions[i][2] for i in (0, 3)) == F(4, 3)
    assert F(3, 4) * (weak_color / 67 - (higgs[1] - higgs[2])) == -F(11, 134)

    baseline = F("2.92990")
    scalar_budget = F(2, 15) * F("43.54")
    lipschitz = F("0.002557")
    pi_lo, pi_hi = flat["PI_LO"], flat["PI_HI"]
    assert -baseline + (scalar_budget + weight * lipschitz * 130) / (2 * pi_lo) < (
        -F("1.5775") * F(6, 5)
    )
    assert -baseline + (scalar_budget + weight * lipschitz * 2310) / (2 * pi_lo) < F("-0.00045")
    bound_lo, bound_hi = (
        (2 * pi * baseline - scalar_budget) / (weight * lipschitz) - 130 for pi in (pi_lo, pi_hi)
    )
    assert F("2180.5271005") < bound_lo < bound_hi < F("2180.5271006")
    print("Projection: h <= 130 gives parallel spread > 1.5775, and a parallel crossing needs h > 2310 GeV.")
    print("Light crossing needs (2*delta_u + delta_d + delta_e)/4 > 2180.5271005 GeV.")


def check_matrix_bound(exp_negative_upper):
    def theta_upper(time):
        decay = exp_negative_upper(F(time))
        return (1 + 2 * decay / (1 - decay))**4

    # E1(x) <= log(1/x) - 3/4 + x - x^2/4 + exp(-1).
    assert exp_negative_upper(F("7.14")) < F(1, 1250)
    x = F(1, 1250)
    integral_upper = F("7.14") - F(3, 4) + x - x*x/4 + exp_negative_upper(F(1))
    assert integral_upper < F("6.77")
    assert 4 * theta_upper(10) < F("4.01")
    s_limit = F(1, 10**6)
    exposure_upper = F("4.01") * integral_upper / (2 * (1 - 10 * s_limit))
    assert exposure_upper < F("13.58") < F("14.08")

    matrix_limit = F(49, 100)
    amplitude_limit = F(50001, 50000)
    assert theta_upper(15) / (1 - 15 * s_limit) < amplitude_limit
    # exp(x) <= (1 - x/8)^(-8) for 0 <= x < 8.
    assert theta_upper(3) / (1 - 3 * matrix_limit / 8)**8 < 9
    lower_energy = F(1, 2) * (1 - 18 * (amplitude_limit - 1))
    upper_energy = (amplitude_limit * (F(7, 10) + 6 * F(1, 1000)))**2
    assert upper_energy < lower_energy
    print("Half-turn periodic Higgs: W_o > 14.08 and a > 800 force s_1(0) < 10^-6.")
    print("There, every nonzero order-two matrix spurion has normalized square > 49/100.")


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's -O flag")
    for name, expected in SOURCES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    source = run_path(str(HERE / f"{GENERAL}.py"))
    source["main"]()
    heat = run_path(str(HERE / f"{source['HEAT']}.py"))
    full = run_path(str(HERE / f"{source['FULL']}.py"))
    flat = run_path(str(HERE / f"{heat['FLAT']}.py"))
    signs = tuple(bits for bits in product((0, 1), repeat=4) if any(bits))
    check_double_covers(signs)
    check_flat_endomorphism_spectra(signs)
    check_projection(full, flat)
    check_matrix_bound(flat["exp_upper"])
    print("Charge-three flat self-twist and spurion replay passed.")


if __name__ == "__main__":
    main()
