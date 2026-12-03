"""Replay exact TT probe and mass-gap witnesses using rational matrices."""
import json
from fractions import Fraction as Q


ZERO = ((0, 0), (0, 0))
IDENTITY = ((1, 0), (0, 1))
FIRST = ((1, 0), (0, 0))
SECOND = ((0, 0), (0, 1))
GAMMA = Q(3, 10)
TARGET = Q(20, 9)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def add(left, right):
    return tuple(tuple(a + b for a, b in zip(row, other)) for row, other in zip(left, right))


def scale(scalar, matrix):
    return tuple(tuple(scalar * entry for entry in row) for row in matrix)


def subtract(left, right):
    return add(left, scale(-1, right))


def product(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in zip(*right)) for row in left)


def determinant(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def positive(matrix):
    return (matrix[0][1] == matrix[1][0] and matrix[0][0] >= 0
            and matrix[1][1] >= 0 and determinant(matrix) >= 0)


def rank(matrix):
    return 2 if determinant(matrix) else int(matrix != ZERO)


def moment(atoms, kernel):
    result = ZERO
    for x, weight in atoms:
        result = add(result, scale(kernel(Q(x)), weight))
    return result


def raw_frequency(atoms, frequency, constant, slope, endpoint):
    """Evaluate G(i*frequency) in the original u coordinate, as a pair of matrices."""
    real, imag = add(constant, scale(GAMMA, endpoint)), scale(frequency, slope)
    for x, filtered_weight in atoms:
        u = 1 / (1 + GAMMA * x)
        transfer_weight = scale(u * (x*x + 9), filtered_weight)
        real_denominator = 1 - u
        imag_denominator = GAMMA * u * frequency
        denominator_norm = real_denominator**2 + imag_denominator**2
        real = add(real, scale(GAMMA * real_denominator / denominator_norm, transfer_weight))
        imag = add(imag, scale(-GAMMA * imag_denominator / denominator_norm, transfer_weight))
    return real, imag


def checked_reads(atoms):
    constant = ((2, -1), (-1, 3))
    slope = ((-3, 2), (2, 1))
    endpoint = ((1, 1), (1, 2))
    real_plus, imag_plus = raw_frequency(atoms, 3, constant, slope, endpoint)
    real_minus, imag_minus = raw_frequency(atoms, -3, constant, slope, endpoint)
    require(real_plus == real_minus and imag_plus == scale(-1, imag_minus), "adjoint symmetry")
    intercept = scale(Q(1, 2), add(real_plus, real_minus))
    affine_slope = scale(Q(1, 6), subtract(imag_plus, imag_minus))
    clean_intercept, clean_imag = raw_frequency(atoms, 3, ZERO, ZERO, ZERO)
    require(subtract(intercept, clean_intercept) == add(constant, scale(GAMMA, endpoint)),
            "constant contact and u=0 atom")
    require(subtract(affine_slope, scale(Q(1, 3), clean_imag)) == slope, "linear contact")
    observations = []
    for s in (1, 2):
        real, imag = raw_frequency(atoms, -s, constant, slope, endpoint)
        direct_real = scale(Q(s, 9 - s*s), add(imag, scale(s, affine_slope)))
        direct_imag = scale(Q(-s, 9 - s*s), subtract(real, intercept))
        require(direct_real == moment(atoms, lambda x: s*s / (x*x + s*s)), "real filter kernel")
        require(direct_imag == moment(atoms, lambda x: -s*x / (x*x + s*s)), "imaginary filter sign")
        observations.append((direct_real, direct_imag))
    return observations


def ratio(x):
    return Q(3) * x*x / (4 + x*x)


def conditions(pole, mass, difference, gap):
    slack = subtract(scale(3, mass), difference)
    return (positive(pole), positive(mass), positive(subtract(difference, scale(ratio(gap), mass))),
            positive(slack), rank(slack) == rank(mass))


def noncommuting_cases():
    pole = ((2, 0), (0, 1))
    mass = ((2, 1), (1, 1))
    difference = ((Q(21, 10), Q(3, 2)), (Q(3, 2), Q(3, 2)))
    commutator = subtract(product(mass, difference), product(difference, mass))
    require(commutator == ((0, Q(9, 10)), (Q(-9, 10), 0)), "noncommuting moments")
    require(all(conditions(pole, mass, difference, 1)), "noncommuting feasibility")
    # Reconstruct at x=1 and x=4, using only the matrices above.
    a, t = ratio(1), ratio(4)
    at_gap = scale(1 / (t - a), subtract(scale(t, mass), difference))
    at_four = scale(1 / (t - a), subtract(difference, scale(a, mass)))
    require(positive(at_gap) and positive(at_four), "reconstructed positive weights")
    restored = ((0, pole), (1, scale(2, at_gap)), (4, scale(17, at_four)))
    original = ((0, pole), (1, scale(2, FIRST)), (2, ((5, 5), (5, 5))))
    (first, _), (second, _) = checked_reads(restored)
    require(first == add(pole, mass) and second == add(first, difference), "moment reconstruction")
    require(tuple(read[0] for read in checked_reads(original)) == (first, second),
            "distinct noncommuting realizations")
    singular = conditions(SECOND, FIRST, scale(a, FIRST), 1)
    upper = conditions(SECOND, FIRST, scale(3, FIRST), 1)
    lower = conditions(SECOND, FIRST, ZERO, 1)
    require(all(singular), "singular finite support at the gap")
    require(upper == (True, True, True, True, False), "infinite endpoint exclusion")
    require(lower == (True, True, False, True, True), "gap exclusion")
    require(all(conditions(pole, ZERO, ZERO, 1)), "empty massive spectrum")
    return {"Z": mass, "D": difference, "commutator": commutator, "R1": first, "R2": second,
            "M_at_1": at_gap, "M_at_4": at_four, "finite_singular_conditions": singular,
            "infinite_endpoint_conditions": upper, "below_gap_conditions": lower}


def threshold_case(gap, epsilon, critical, expected_minimum):
    a = ratio(gap)
    require(critical == TARGET * a / (a + 2), "critical radius")
    delta = min(epsilon, critical)
    drained = TARGET - delta - 2 * delta / a
    pole = add(scale(drained, FIRST), scale(TARGET, SECOND))
    mass = scale(2 * delta / a, FIRST)
    atoms = ((0, pole), (gap, scale(1 + gap*gap, mass)))
    (first, _), (second, _) = checked_reads(atoms)
    require(subtract(first, scale(TARGET, IDENTITY)) == scale(-delta, FIRST), "first error")
    require(subtract(second, scale(TARGET, IDENTITY)) == scale(delta, FIRST), "second error")
    require(all(conditions(pole, mass, subtract(second, first), gap)), "threshold feasibility")
    require(9 * drained == expected_minimum and 0 <= drained <= TARGET, "sharp residue minimum")
    require(rank(pole) == (2 if epsilon < critical else 1), "rank transition")
    filtered_massive = scale(1 + gap*gap, mass)
    return {"g": gap, "epsilon": epsilon, "epsilon_critical": critical, "min_residue": 9 * drained,
            "rank": rank(pole), "R1": first, "R2": second, "massive_filtered_weight": filtered_massive}


def replay():
    require(tuple(read[0] for read in checked_reads(((0, scale(TARGET, IDENTITY)),)))
            == (scale(TARGET, IDENTITY),) * 2, "pure Einstein normalization")
    table = [(1, Q(0), Q(20, 39), 20), (1, Q(1, 3), Q(20, 39), 7),
             (1, Q(20, 39), Q(20, 39), 0), (1, Q(3, 4), Q(20, 39), 0),
             (2, Q(1, 2), Q(20, 21), Q(19, 2)), (2, Q(20, 21), Q(20, 21), 0)]
    thresholds = [threshold_case(*row) for row in table]
    # Either one or both polarizations can lose the pole at the same radius.
    all_massive = ((1, scale(Q(400, 117), IDENTITY)),)
    require(tuple(read[0] for read in checked_reads(all_massive)) ==
            (scale(Q(200, 117), IDENTITY), scale(Q(320, 117), IDENTITY)), "rank-zero boundary")
    small_gap = Q(1, 100)
    small = threshold_case(small_gap, Q(20, 240015), Q(20, 240015), 0)
    require(small["epsilon"] < Q(1, 10000), "small-gap rank loss")
    return {"gamma": GAMMA, "target_each": TARGET, "noncommuting": noncommuting_cases(),
            "thresholds": thresholds, "small_gap_example": small,
            "rank_zero_boundary_at_g_1": {"x": 1, "filtered_weight": all_massive[0][1]}}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, default=str))
