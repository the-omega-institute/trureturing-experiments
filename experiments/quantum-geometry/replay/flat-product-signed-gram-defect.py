from fractions import Fraction
from itertools import combinations, product


def shift(vector):
    return (0, *vector[:-1])


def transpose_shift(vector):
    return (*vector[1:], 0)


def determinant(image):
    # P is zero, so the leading defect entry is one and the off-diagonal is zero.
    return 1 - Fraction(sum(component**2 for component in image), 2)


plus, minus = [], []
for (i, j), sign in product(combinations(range(4), 2), (1, -1)):
    vector = [0] * 5
    vector[i], vector[j] = 1, sign
    plus.append(determinant(shift(vector)))
    minus.append(determinant(transpose_shift(vector)))

half = Fraction(1, 2)
assert len(plus) == len(minus) == 12
assert all(item >= 0 for item in plus + minus)
assert sum(plus) == 0 and sum(minus) == 3 and minus.count(half) == 6
# The compressions are L=I and S=T=diag(1/2,0,0,0).
moment = 4 * half + 2 * half
assert moment == 3 and 2 * sum(minus) == 2 * moment
assert 2 * sum(plus) == moment - abs(moment)
print("12 PSD defects per sign; sums 0 and 3; signed slack 0")


def moment_from_squared_coordinates(atoms, powers):
    return sum(
        weight * squared[0] ** powers[0] * squared[1] ** powers[1]
        * squared[2] ** powers[2] * squared[3] ** powers[3]
        for weight, squared in atoms
    )

atoms = [(Fraction(1, 10), (Fraction(1), 0, 0, 0))]
for i in range(3):
    squares = tuple(Fraction(5, 6) if j == i else 0 for j in range(3))
    atoms.append((Fraction(3, 25), (Fraction(1, 6), *squares)))
atoms.append((Fraction(27, 50), (Fraction(1, 6),) + (Fraction(5, 18),) * 3))
assert sum(weight for weight, _ in atoms) == 1
assert all(sum(squared) == 1 for _, squared in atoms)
for i in range(4):
    for j in range(4):
        powers = tuple(int(k == i) + int(k == j) for k in range(4))
        expected = Fraction(1, 8) if i == j else Fraction(1, 24)
        assert moment_from_squared_coordinates(atoms, powers) == expected
extremal = sum(weight * (squared[0] - Fraction(1, 6)) ** 2 for weight, squared in atoms)
assert extremal == Fraction(5, 72)
assert (1 - Fraction(1, 6)) ** 2 == 10 * extremal
print("exact dimension-four quartic moments and sharp point-to-average constant 10")


# The normalized product bound is 6(1+c)^2/(1+2c^2) <= 9.
# Check the coefficients of 9(1+2c^2)-6(1+c)^2 = 3(2c-1)^2.
assert (9 - 6, -12, 18 - 6) == (3, -12, 12)

# Project e1 and e2 onto the four-plane y1+y2+y3 = 0 in R^5.
row_norm_square = 1 - Fraction(1, 3)
row_dot = -Fraction(1, 3)
assert abs(row_dot) / row_norm_square == half
product_average = (row_norm_square**2 + 2 * row_dot**2) / 24
# At (e1-e2)/sqrt(2), both squared coordinates are 1/2.
product_value = half**2
assert product_average == Fraction(1, 36) and product_value == 9 * product_average
print("commuting slices: factor 9 for each mixed quartic, attained by a quartic summand")
