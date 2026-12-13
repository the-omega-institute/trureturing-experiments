"""Check the Chapter 39 separating pencil using standard-library rational arithmetic."""
from fractions import Fraction as Q
import json


def transpose(matrix):
    return [list(column) for column in zip(*matrix)]


def multiply(left, right):
    return [[sum(a * b for a, b in zip(row, column))
             for column in zip(*right)] for row in left]


def diagonal(entries):
    return [[value if i == j else Q(0) for j in range(len(entries))]
            for i, value in enumerate(entries)]


def blocks(top_left, top_right, bottom_left, bottom_right):
    return ([a + b for a, b in zip(top_left, top_right)]
            + [a + b for a, b in zip(bottom_left, bottom_right)])


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def positive_quadratic(constant, linear, quadratic):
    discriminant = linear**2 - 4 * constant * quadratic
    assert constant > 0 and quadratic > 0 and discriminant < 0
    return discriminant


d = Q(4, 5)
delta = Q(1, 1000)
e = d - delta
p, q = Q(17, 20), Q(7, 25)
mean, half_gap = (p + q) / 2, (p - q) / 2
a = [[mean, half_gap], [-half_gap, -mean]]
assert p > q > 0 and d**2 + (p / 2)**2 < 1
assert determinant(a) == -p * q
assert sum(entry**2 for row in a for entry in row) == p**2 + q**2
assert multiply(a, a) == diagonal([p * q, p * q])
assert Q(3, 5)**2 + Q(4, 5)**2 == 1

# The coefficient of x^3 is positive and the remaining quadratic is
# positive on the real line, where x = s - 1.
loss = 2 * d * delta * p**2
phase_error = delta * p**2 * (1 + d**2) / (1 - d**2)
assert phase_error < Q(1, 250)
mass = p**2 + q**2
phase_bound = 2 * d * p * q + Q(1, 125)
minus_polynomial = [
    2 * (1 - d) * (1 - d**2),
    2 * ((1 - d**2) + 2 * (1 - d)) - 2 * (mass + phase_bound),
    2 * (3 - d) - (3 * mass + phase_bound),
    2 - mass,
]
assert minus_polynomial[3] > 0
minus_discriminant = positive_quadratic(*minus_polynomial[:3])

# Both directed four-phase estimates, with r = s^2 - 1.
gap = 1 - d**2
directed_discriminant = positive_quadratic(
    gap**2, 2 * gap - p**2 - d**2 * q**2 - loss, 1 - p**2
)

# Undo the orthogonal change of basis to [[0,p],[q,0]] for d I.
# Use the tighter cap s*(1-delta) to allow the diagonal perturbation.
tight = (1 - delta)**2
tight_gap = tight - d**2
assert tight_gap > 0 and tight > p**2
phase_fixed_discriminant = positive_quadratic(
    tight_gap**2,
    tight_gap * (2 * tight - mass)
    - d**2 * ((p - q)**2 + 4 * p * q * Q(4, 5)**2),
    (tight - p**2) * (tight - q**2),
)
assert Q(18, 5)**2 < 13 and Q(83, 80)**2 < Q(14, 13)
assert d + p * Q(5, 18) < Q(83, 80) and p**2 > Q(1, 14)

s = Q(13, 10)
r = s**2 - 1
base = diagonal([d, e])
identity = diagonal([1, 1])
s_identity = diagonal([s, s])
zero = diagonal([0, 0])
inverse_diagonal = diagonal([s / (s**2 - value**2) for value in (d, e)])
inverse_cross = diagonal([-value / (s**2 - value**2) for value in (d, e)])
k = blocks(s_identity, base, base, s_identity)
k_inverse = blocks(inverse_diagonal, inverse_cross, inverse_cross, inverse_diagonal)
assert multiply(k, k_inverse) == diagonal([1, 1, 1, 1])
q_dilation = blocks(zero, a, transpose(a), zero)
defect_charge = multiply(multiply(q_dilation, k_inverse), q_dilation)
# The rows below are sqrt(2) times the minus vector at slot 1 and
# the plus vector at slot 2. The phase of P_1 cancels under eta.
probes = [[1, 0, -1, 0], [0, 1, 0, 1]]
flat_charge = blocks(
    multiply(multiply(a, inverse_diagonal), transpose(a)), zero,
    zero, multiply(multiply(transpose(a), inverse_diagonal), a),
)


def mixed_minor(perpendicular_dimension, power, phase_charge):
    haar_factor = Q(power + 1, power + perpendicular_dimension)
    defect = [[value - r * haar_factor * charge for value, charge in zip(row, charges)]
              for row, charges in zip(k, phase_charge)]
    compressed = multiply(multiply(probes, defect), transpose(probes))
    return [[entry / 2 for entry in row] for row in compressed]


weighted = mixed_minor(4, 256, defect_charge)
unweighted_line = mixed_minor(1, 0, defect_charge)
phase_averaged = mixed_minor(4, 256, flat_charge)
for matrix in (weighted, unweighted_line, phase_averaged):
    assert matrix[0][0] > 0 and matrix[1][1] > 0
    assert matrix[0][1] == matrix[1][0]
assert weighted == [
    [Q(41650552477, 1091480000000), Q(296853239547, 1091480000000)],
    [Q(296853239547, 1091480000000), Q(2056867310317, 1091480000000)],
]
assert determinant(weighted) == -Q(29206598177281, 14189240000000000)
assert determinant(unweighted_line) == -Q(58926770261, 4198000000000)
assert determinant(phase_averaged) == Q(20748497917704747, 98149240000000000)

# At s=5/4 the complex phase z=(3-4i)/5 yields D+(3/4)A.
candidate = [[value + Q(3, 4) * entry for value, entry in zip(row, arm)]
             for row, arm in zip(base, a)]
product = multiply(transpose(candidate), candidate)
cap_defect = [[Q(25, 16) * value - entry for value, entry in zip(row, entries)]
              for row, entries in zip(identity, product)]
assert cap_defect[0][0] > 0
assert determinant(cap_defect) == -Q(4102575759, 640000000000)

result = {
    "all_radius_same_sign_polynomial": [str(value) for value in minus_polynomial],
    "all_radius_same_sign_quadratic_discriminant": str(minus_discriminant),
    "all_radius_directed_discriminant": str(directed_discriminant),
    "all_radius_four_fixed_caps_discriminant": str(phase_fixed_discriminant),
    "full_phase_caps_at_ratios": [13, 14, 15],
    "weighted_minor": [[str(entry) for entry in row] for row in weighted],
    "weighted_determinant": str(determinant(weighted)),
    "single_perpendicular_direction_determinant": str(determinant(unweighted_line)),
    "weighted_phase_averaged_determinant": str(determinant(phase_averaged)),
    "literal_cap_defect_determinant": str(determinant(cap_defect)),
}
print(json.dumps(result, indent=2, sort_keys=True))
