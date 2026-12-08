"""Verify a rank-three reference with all 48 strict six-phase scores."""

from itertools import product
from math import prod

from sympy import I, Matrix, Poly, Rational, Symbol, eye, kronecker_product, rem, symbols


axes = (eye(2), Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), Matrix([[1, 0], [0, -1]]))
labels = list(product(range(4), repeat=2))[1:]
paulis = [kronecker_product(axes[a], axes[b]) for a, b in labels]
initial = Matrix([
    -237802434, -713407302, 237802434, -237802434, 205942948,
    365951018, 251877830, 237802434, 251877827, -365951020,
    205942949, 237802434, -222163081, -268097962, 222163083,
])
direction = Matrix([0, -2, 0, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0])
scale = 10**9
score = Rational(205942948, scale)


def density(parameter):
    values = (initial + parameter * direction) / scale
    return (eye(4) + sum(
        (value * pauli for value, pauli in zip(values, paulis)), 0 * eye(4)
    )) / 4


def transpose_second_factor(matrix):
    return Matrix(4, 4, lambda i, j: matrix[2*(i//2) + j%2, 2*(j//2) + i%2])


left, right = density(0), density(10)
for endpoint in (left, right):
    assert endpoint.H == endpoint and endpoint.trace() == 1
    assert all(endpoint[:size, :size].det() > 0 for size in range(1, 4))
assert left.det() > 0 > right.det()

parameter = Symbol("s", real=True)
family = density(parameter)
determinant = Poly(family.det(), parameter)
assert determinant.count_roots(0, 10) == determinant.count_roots(1, 2) == 1
assert determinant.eval(1) > 0 > determinant.eval(2)
partial_transpose_det = Poly(transpose_second_factor(family).det(), parameter)
assert partial_transpose_det.eval(0) < 0 and partial_transpose_det.count_roots(0, 10) == 0

def quaternion_product(left, right):
    w, x, y, z = left
    a, b, c, d = right
    coefficients = (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
                    w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)
    assert all(value % 2 == 0 for value in coefficients)
    return tuple(value // 2 for value in coefficients)


def negative(unit):
    return tuple(-value for value in unit)


def inverse_unit(unit):
    return (unit[0], *negative(unit[1:]))


def signed_representative(pair):
    return min(pair, tuple(negative(unit) for unit in pair))


def spin_matrix(unit):
    return (unit[0] * axes[0] - I * sum(
        (value * axis for value, axis in zip(unit[1:], axes[1:])), 0 * axes[0]
    )) / 2


def overlap(pair, state):
    spin_left, spin_right = map(spin_matrix, pair)
    return (state * kronecker_product(spin_left, spin_right.conjugate())).trace().expand()


trigrams = list(product((-1, 1), repeat=3))
primes = (2, 3, 5, 7, 11, 13)
common_moves = {}
guard = Rational(1, 2)
for first, second in product(trigrams, repeat=2):
    if sum(a != b for a, b in zip(first, second)) != 1:
        continue
    pair = ((1, *first), (1, *second))
    left_overlap, right_overlap = overlap(pair, left), overlap(pair, right)
    if left_overlap == right_overlap == guard:
        address = prod(prime for prime, sign in zip(primes, first + second) if sign == 1)
        common_moves[address] = pair
    else:
        a, b = (left_overlap - guard).as_real_imag()
        c, d = (right_overlap - guard).as_real_imag()
        assert a*c > 0 or b*d > 0
assert set(common_moves) == {2, 130, 165, 182, 231, 15015}

layer = {signed_representative(((2, 0, 0, 0),) * 2)}
signed_counts, projective_counts = [1], [1]
for _ in range(5):
    layer = {
        signed_representative(tuple(map(quaternion_product, pair, move)))
        for pair, move in product(layer, common_moves.values())
    }
    signed_counts.append(len(layer))
    projective_counts.append(len({
        tuple(min(unit, negative(unit)) for unit in pair) for pair in layer
    }))
assert signed_counts == [1, 6, 27, 68, 93, 96]
assert projective_counts == [1, 6, 25, 48, 48, 48]

# For each relative move h and signed prefix P, the literal move is
# P h P^-1. Both factors remain in the 64-address alphabet. The exact
# product relation g P = P h holds before signed representative choice.
for prefix, move in product(layer, common_moves.values()):
    updated = tuple(map(quaternion_product, prefix, move))
    literal = tuple(map(quaternion_product, updated, map(inverse_unit, prefix)))
    assert all(unit[0] == 1 and all(abs(value) == 1 for value in unit[1:]) for unit in literal)
    assert tuple(map(quaternion_product, literal, prefix)) == updated

def phase_scores(value):
    real, imaginary = value.as_real_imag()
    return [(real, 0), (-real, 0)] + [
        (a * real / 2, b * imaginary / 2) for a, b in product((-1, 1), repeat=2)
    ]


def clears_score(rational, radical):
    offset = rational - score
    if offset >= 0:
        return radical >= 0 or offset**2 >= 3 * radical**2
    return radical > 0 and 3 * radical**2 >= offset**2


for pair in layer:
    left_overlap, right_overlap = overlap(pair, left), overlap(pair, right)
    assert any(
        clears_score(*first) and clears_score(*second)
        for first, second in zip(phase_scores(left_overlap), phase_scores(right_overlap))
    )

# XX has a real positive overlap up to sign and is constant along the segment.
xx_index = labels.index((1, 1))
signed_xx = signed_representative(((0, 2, 0, 0),) * 2)
assert signed_xx in layer
assert overlap(signed_xx, left) == overlap(signed_xx, right) == score
assert initial[xx_index] == score * scale and direction[xx_index] == 0
assert score**2 > 3 * Rational(118901, 10**6)**2
print(f"PASS. The unique rank-three boundary point attains six-phase score {score}.")

# Keep the active Pauli and half-unit phase inequalities at equality. This
# gives a three-parameter affine family with an exact rank-three optimum.
m, u, v, radical = symbols("m u v k", real=True)
parameters = (m, u, v)
variables = (*parameters, radical)
center = tuple(map(Rational, ("0.205942949254405", "-0.268097959897906", "0.222163081440142")))
radius = Rational(1, 10**13)
radical_box = tuple(map(Rational, ("1.7320508075688772", "1.7320508075688774")))
assert radical_box[0]**2 < 3 < radical_box[1]**2
box = tuple((mid - radius, mid + radius) for mid in center) + (radical_box,)
local_value = 2 * m * radical / 3
coordinates = (
    -local_value, -3*local_value, local_value, -local_value,
    m, 1-2*m-v, 5*m+v-1, local_value, m-u-v, -2*m-u-v,
    m, local_value, 4*m+u+v-1, u, v,
)
affine = eye(4) + sum(
    (value * pauli for value, pauli in zip(coordinates, paulis)), 0 * eye(4)
)


def reduce_radical(expression):
    return rem(expression.expand(), radical**2 - 3, radical).expand()


def interval(expression):
    lower = upper = Rational(0)
    for exponents, coefficient in Poly(reduce_radical(expression), *variables).terms():
        term = (coefficient, coefficient)
        for (a, b), exponent in zip(box, exponents):
            for _ in range(exponent):
                products = [x * y for x, y in product(term, (a, b))]
                term = min(products), max(products)
        lower += term[0]
        upper += term[1]
    return lower, upper


objective_det = reduce_radical(affine.det(method="berkowitz"))
assert not objective_det.has(radical)
conditions = Matrix([objective_det, objective_det.diff(u), objective_det.diff(v)])
jacobian = conditions.jacobian(parameters)
substitution = dict(zip(parameters, center))
inverse = jacobian.subs(substitution).inv()
displacement = max(abs(value) for value in inverse * conditions.subs(substitution))
derivative = eye(3) - inverse * jacobian
lipschitz = max(sum(max(map(abs, interval(value))) for value in derivative.row(i)) for i in range(3))
assert lipschitz < Rational(1, 10**6)
assert displacement + lipschitz * radius < radius
for size in range(1, 4):
    assert interval(affine[:size, :size].det(method="berkowitz"))[0] > 0
assert interval(transpose_second_factor(affine).det(method="berkowitz"))[1] < 0

strict_score = Rational(1, 5)
reference = affine.subs({m: strict_score, u: -Rational(27, 100), v: Rational(11, 50)})
assert strict_score < center[0] - radius
assert all(interval(reference[:size, :size].det(method="berkowitz"))[0] > 0 for size in range(1, 5))
assert center[0] - radius > Rational(205942949254, 10**12) > score

for move in common_moves.values():
    assert reduce_radical(overlap(move, affine / 4) - guard) == 0
for pair in layer:
    amplitude = overlap(pair, affine / 4)
    assert any(interval(rational + radical*coefficient - m)[0] >= 0
               for rational, coefficient in phase_scores(amplitude))
assert overlap(signed_xx, affine / 4) == m
print(f"PASS. The affine-family optimum is rank three and lies in [{center[0]-radius}, {center[0]+radius}].")
