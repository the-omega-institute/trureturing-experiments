"""Outward interval certificate that a single allowed purifier can realize any fourth-power phase."""

from pathlib import Path
from runpy import run_path

from mpmath import iv


iv.dps = 45
source = run_path(str(Path(__file__).with_name('native-quotient-two-parameter-optimum-replay.py')))
sympy = source['sp']
radical_reduce = source['reduce_radical']
source_interval = source['interval']


def rational_interval(bounds):
    lower, upper = (iv.mpf(x.numerator) / x.denominator for x in bounds)
    return iv.mpf([lower.a, upper.b])


def enclose(expression):
    real, imag = radical_reduce(sympy.expand(expression)).as_real_imag()
    return iv.mpc(rational_interval(source_interval(real)), rational_interval(source_interval(imag)))


def conjugate(value):
    return iv.mpc(value.real, -value.imag)


def adjoint(matrix):
    return iv.matrix([[conjugate(matrix[j, i]) for j in range(matrix.rows)] for i in range(matrix.cols)])


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.rows))


density = source['matrix'] / 4
pauli = source['pauli']


def spin(signs):
    return (sympy.eye(2) - sympy.I * sum((c * p for c, p in zip(signs, pauli)), sympy.zeros(2))) / 2


gate = sympy.kronecker_product(spin((1, -1, -1)), spin((-1, -1, -1)).conjugate())
rho = iv.matrix([[enclose(density[i, j]) for j in range(4)] for i in range(4)])
gate_interval = iv.matrix([[enclose(gate[i, j]) for j in range(4)] for i in range(4)])

# The source proves rank three and positivity of the first three leading minors.
# The first three columns of the Cholesky algorithm therefore factor rho=L L*.
factor = iv.matrix(4, 3)
for column in range(3):
    pivot = (rho[column, column] - sum(
        factor[column, k] * conjugate(factor[column, k]) for k in range(column))).real
    assert pivot.a > 0
    factor[column, column] = iv.sqrt(pivot)
    for row in range(column + 1, 4):
        residual = rho[row, column] - sum(
            factor[row, k] * conjugate(factor[column, k]) for k in range(column))
        factor[row, column] = residual / factor[column, column]

overlap = adjoint(factor) * gate_interval * factor

# Each row is an interval for tan(t/2), of denominator 120, a Gaussian-integer
# fixed eigenvector, and the exponents of i for the three assigned eigenvalues.
cover = (
    (-50, -36, ((-1, 1), (-3, 3), (3, 3)), (2, 0, 1)),
    (-36, -20, ((-3, -2), (1, -1), (1, 1)), (0, 1, 2)),
    (-20, 0, ((-3, -2), (1, -1), (1, 1)), (0, 1, 3)),
    (0, 6, ((-1, 1), (0, 2), (-3, 3)), (1, 0, 3)),
    (6, 20, ((-1, 0), (-3, -3), (-1, -2)), (1, 0, 3)),
    (20, 50, ((0, 0), (-2, -3), (-2, -1)), (1, 0, 3)),
)
assert (iv.mpf(17) / 12) ** 2 > 2  # 5/12 > sqrt(2) - 1.
assert cover[0][0] == -50 and cover[-1][1] == 50
assert all(left[1] == right[0] for left, right in zip(cover, cover[1:]))
roots = (iv.mpc(1), iv.j, iv.mpc(-1), -iv.j)
worst_ratio = iv.mpf(0)

for start, stop, vector, powers in cover:
    assert len(set(powers)) == 3
    v = iv.matrix([iv.mpc(real, imag) for real, imag in vector])
    size_square = sum(x * x + y * y for x, y in vector)
    projector = (v * adjoint(v)) / size_square
    plane = iv.eye(3) - projector
    r0, r1, r2 = (roots[index] for index in powers)
    compression = plane * overlap * plane
    center = r0 * trace(projector * overlap) + (r1 + r2) * trace(compression) / 2
    scaled = (r1 - r2) * compression / 2
    centered = scaled - trace(scaled) * plane / 2
    real_form = (centered + adjoint(centered)) / 2
    imag_form = (centered - adjoint(centered)) / (2 * iv.j)

    # In a Pauli basis of the two-dimensional plane the rows of the ellipse map
    # have Gram entries 2 Tr(A^2), 2 Tr(A B), 2 Tr(B^2).
    gram_real = 2 * trace(real_form * real_form).real
    gram_off = 2 * trace(real_form * imag_form).real
    gram_imag = 2 * trace(imag_form * imag_form).real
    determinant = gram_real * gram_imag - gram_off ** 2
    assert gram_real.a > 0 and determinant.a > 0

    for index in range(start, stop):
        parameter = iv.mpf([index, index + 1]) / 120
        square = parameter ** 2
        target_real = (1 - square) / (2 * (1 + square))
        target_imag = -parameter / (1 + square)
        real_gap = target_real - center.real
        imag_gap = target_imag - center.imag
        numerator = gram_imag * real_gap ** 2 - 2 * gram_off * real_gap * imag_gap + gram_real * imag_gap ** 2
        ratio = numerator / determinant
        assert ratio.b < 1, (index, ratio)
        worst_ratio = max(worst_ratio, ratio.b)

assert worst_ratio < iv.mpf(124) / 125
print('PASS. Six fixed eigenvector choices cover the entire target arc in 100 interval cells.')
print('Upper bound on squared ellipse radius:', worst_ratio)
