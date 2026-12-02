#!/usr/bin/env python3
"""Replay the integer criterion, gap arithmetic and two actual prime-clock examples."""

from fractions import Fraction

from flint import acb, arb, ctx, fmpq, fmpq_mat, fmpz_mat


def require(condition, label):
    if not condition:
        raise RuntimeError(label)


def check_images():
    matrix = fmpz_mat([[2, 0], [0, 1], [2, 1]])
    compatible = fmpz_mat([[2, 0, 1], [0, 1, 1], [2, 1, 2]])
    incompatible = fmpz_mat([[2, 0, 1], [0, 1, 1], [2, 1, 3]])
    relation = fmpz_mat([[-1, -1, 1]])
    require((matrix.rank(), compatible.rank(), incompatible.rank()) == (2, 2, 3),
            "rational rank")
    require(fmpq_mat(matrix) * fmpq_mat([[fmpq(1, 2)], [1]]) == fmpq_mat([[1], [1], [2]]),
            "rational absorbing shift")
    require(relation * compatible == fmpz_mat([[0, 0, 0]]), "compatible left relation")
    require(relation * incompatible == fmpz_mat([[0, 0, 1]]), "obstructing left relation")
    first_obstruction = fmpz_mat([[1, 0], [1, 1]])
    require(first_obstruction.rank() == 2, "shared prime cannot absorb the angle")
    require(fmpz_mat([[1, -1]]) * first_obstruction == fmpz_mat([[0, -1]]),
            "shared-prime character")
    for denominator in (7, 8):
        original = {2 * x % denominator for x in range(denominator)}
        shifted = {(2 * x + 1) % denominator for x in range(denominator)}
        if denominator == 7:
            require(original == shifted, "odd denominator absorbs")
        else:
            require(original.isdisjoint(shifted), "even denominator loses absorption")
    print("integer images: ranks 2/2/3, shared-clock obstruction, grids 7 and 8")


def check_gap_and_witness():
    mass = 2 * 10**16
    cutoff = Fraction("1.874e-9")
    inner = Fraction("93.49e-9")
    gap = mass**4 * Fraction("4.25661") * cutoff**2 / 2
    outer_gap = mass**4 * Fraction("0.0081858") * inner**2
    require(gap == Fraction("1.1958949200288e48"), "strict near-angle gap")
    require(outer_gap == Fraction("1.14475205476128e49") > gap, "far-angle gap")
    angle = Fraction("1e-11")
    strength = Fraction("1e-10")
    pi_upper = Fraction(22, 7)
    require(2 * strength * pi_upper < Fraction("4.25661") * cutoff / 2,
            "weak opposite signs preserve the near matching exclusion")
    require(2 * strength * pi_upper < Fraction("0.0081858") * inner,
            "weak opposite signs preserve the far matching exclusion")
    require(0 < angle < cutoff < inner, "witness lies strictly within the excluded window")
    require(17 * angle**2 < 4 * strength * angle, "opposite signs beat the zero slice")
    print("rational energy: gap 1.1958949200288e48 GeV^4, opposite-sign witness at d=1e-11 below the zero slice")


def check_envelopes():
    angle = arb(1) / 8
    for sign, optimum_shift, expected in (
        (1, arb(1) / 4, -2 * angle.sin_pi()),
        (-1, arb(0), -2 * angle.cos_pi()),
    ):
        phase = optimum_shift - angle / 2
        energy = -(2 * phase).cos_pi() + sign * (2 * (phase + angle)).cos_pi()
        require(abs(energy - expected) < arb("1e-45"), "explicit minimizing phase")
    print("Arb envelopes: opposite and equal signs at d=1/8")


def hardy_sign(height):
    theta = acb(arb(1) / 4, height / 2).lgamma().imag - height * arb.pi().log() / 2
    value = (acb(0, theta).exp() * acb(arb(1) / 2, height).zeta()).real
    require(value > 0 or value < 0, "strict Hardy sign")
    return 1 if value > 0 else -1


def isolate_zero(ordinal, endpoints):
    left, right = map(arb, endpoints)
    require(left.is_exact() and right.is_exact(), "dyadic height endpoints")
    require(left.zeta_nzeros() == ordinal - 1 and right.zeta_nzeros() == ordinal,
            "full-strip ordinal counts")
    sign = hardy_sign(left)
    require(hardy_sign(right) == -sign, "initial Hardy sign change")
    for _ in range(56):
        midpoint = (left + right) / 2
        require(midpoint.is_exact(), "exact dyadic midpoint")
        if hardy_sign(midpoint) == sign:
            left = midpoint
        else:
            right = midpoint
    return left.union(right)


def fractional_part(turns):
    lift = turns.floor().unique_fmpz()
    require(lift is not None, "unique phase lift on the certified height interval")
    return turns - int(lift)


def check_actual_zeros():
    tau = 2 * arb.pi()
    first, middle, last = ((1 - arb(shell) / 1734).acos() for shell in (244, 724, 804))
    cases = (
        (1665780304, 5336817, ("602267490.9375", "602267490.953125")),
        (2852211511, 8877903, ("1001884150.15625", "1001884150.1875")),
    )
    for ordinal, nearest_turn, endpoints in cases:
        height = isolate_zero(ordinal, endpoints)
        u = fractional_part((middle - first) * height / tau)
        angle = nearest_turn - (last - middle) * height / tau
        phase = fractional_part(arb(2).log() * height / tau)
        require(all(abs(u - wall) > arb("0.02") for wall in (arb(0), arb(1) / 2, arb(1))),
                "stable first clock")
        require(arb("93.37e-9") < abs(angle) < arb("93.42e-9"), "outer matching band")
        interaction = -2 * (2 * phase + angle).sin_pi() * angle.sin_pi()
        free_minimum = -2 * abs(angle.sin_pi())
        require(interaction > free_minimum, "an actual ordinal does not realize the phase minimum")
        strength = arb("1e-6")
        require(17 * angle**2 + strength * interaction < 0,
                "the strong opposite-sign term beats the same-flavor zero-angle baseline")
        print(f"n={ordinal}: x_2={phase.str(16)}, d={angle.str(14)}, "
              f"J_-/lambda={interaction.str(14)}, free minimum={free_minimum.str(14)}")


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    check_images()
    check_gap_and_witness()
    check_envelopes()
    check_actual_zeros()
