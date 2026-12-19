#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact negative-ray replay for prescribed complex right kernels."""

import json
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import isqrt, prod


# Preserve the original bit positions when appending real square roots.
# The related rank-two replay is archived in trureturing-experiments PR #3708.
GENERATORS = (2, 3, 5, 33, -1, 46, 41)
GENERATOR_BITS = tuple(1 << bit for bit in range(len(GENERATORS)))
I_BIT = 1 << GENERATORS.index(-1)
SQUARES = tuple(
    prod(d for bit, d in zip(GENERATOR_BITS, GENERATORS) if mask & bit)
    for mask in range(1 << len(GENERATORS))
)


@dataclass(frozen=True)
class Exact:
    terms: tuple

    @staticmethod
    def scalar(value):
        if isinstance(value, Exact):
            return value
        return Exact(((0, Q(value)),)) if value else ZERO

    @staticmethod
    def from_dict(terms):
        return Exact(tuple(sorted((mask, value) for mask, value in terms.items() if value)))

    def __bool__(self):
        return bool(self.terms)

    def __add__(self, other):
        if isinstance(other, Poly):
            return NotImplemented
        terms = dict(self.terms)
        for mask, value in self.scalar(other).terms:
            terms[mask] = terms.get(mask, 0) + value
        return self.from_dict(terms)

    __radd__ = __add__

    def __neg__(self):
        return Exact(tuple((mask, -value) for mask, value in self.terms))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Poly):
            return NotImplemented
        terms = {}
        for left, a in self.terms:
            for right, b in self.scalar(other).terms:
                mask = left ^ right
                terms[mask] = terms.get(mask, 0) + a * b * SQUARES[left & right]
        return self.from_dict(terms)

    __rmul__ = __mul__

    def conjugate(self, mask=I_BIT):
        return Exact(tuple((key, -a if key & mask else a) for key, a in self.terms))

    def __truediv__(self, other):
        numerator, denominator = self, self.scalar(other)
        for mask in reversed(GENERATOR_BITS):
            if any(key & mask for key, _ in denominator.terms):
                factor = denominator.conjugate(mask)
                numerator *= factor
                denominator *= factor
        return numerator * (1 / denominator.rational())

    def __pow__(self, exponent):
        assert exponent >= 0
        value = ONE
        for _ in range(exponent):
            value *= self
        return value

    def rational(self):
        assert all(mask == 0 for mask, _ in self.terms)
        return self.terms[0][1] if self.terms else Q(0)

    def sign(self):
        assert all(not mask & I_BIT for mask, _ in self.terms)
        if not self:
            return 0
        scale = 1
        while True:
            lower = upper = Q(0)
            for mask, value in self.terms:
                square = SQUARES[mask]
                root = isqrt(square * scale * scale)
                lo = Q(root, scale)
                hi = lo if root * root == square * scale * scale else Q(root + 1, scale)
                lower += min(value * lo, value * hi)
                upper += max(value * lo, value * hi)
            if lower > 0 or upper < 0:
                return 1 if lower > 0 else -1
            scale *= 16

    def __str__(self):
        def term(mask, coefficient):
            factors = [f"sqrt({d})" if d > 0 else "i"
                       for bit, d in enumerate(GENERATORS) if mask & (1 << bit)]
            if not factors or abs(coefficient) != 1:
                factors.insert(0, str(abs(coefficient)))
            return ("-" if coefficient < 0 else "+") + "*".join(factors)

        return "".join(term(mask, value) for mask, value in self.terms).lstrip("+") or "0"


ZERO = Exact(())
ONE = Exact(((0, Q(1)),))
SQRT2, SQRT3, SQRT5, SQRT33, I, SQRT46, SQRT41 = (
    Exact(((bit, Q(1)),)) for bit in GENERATOR_BITS
)


class Poly:
    """Sparse polynomials in five variables, with a Laurent phase coordinate."""

    origin = (0, 0, 0, 0, 0)

    def __init__(self, terms):
        self.terms = {degree: coefficient for degree, coefficient in terms.items() if coefficient}

    @classmethod
    def scalar(cls, value):
        return value if isinstance(value, cls) else cls({cls.origin: Exact.scalar(value)})

    @classmethod
    def variable(cls, index, power=1):
        return cls({tuple(power if i == index else 0 for i in range(len(cls.origin))): ONE})

    def __bool__(self):
        return bool(self.terms)

    def __eq__(self, other):
        return self.terms == self.scalar(other).terms

    def __add__(self, other):
        terms = self.terms.copy()
        for degree, value in self.scalar(other).terms.items():
            terms[degree] = terms.get(degree, ZERO) + value
        return Poly(terms)

    __radd__ = __add__

    def __neg__(self):
        return Poly({degree: -value for degree, value in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        terms = {}
        for left, a in self.terms.items():
            for right, b in self.scalar(other).terms.items():
                degree = tuple(i + j for i, j in zip(left, right))
                terms[degree] = terms.get(degree, ZERO) + a * b
        return Poly(terms)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        assert exponent >= 0
        value = self.scalar(1)
        for _ in range(exponent):
            value *= self
        return value

    def derivative(self, index):
        terms = {}
        for degree, value in self.terms.items():
            if degree[index]:
                new_degree = tuple(v - int(i == index) for i, v in enumerate(degree))
                terms[new_degree] = degree[index] * value
        return Poly(terms)

    def evaluate(self, index, value):
        value = self.scalar(value)
        total = self.scalar(0)
        for degree, coefficient in self.terms.items():
            remaining = tuple(v if i != index else 0 for i, v in enumerate(degree))
            total += Poly({remaining: coefficient}) * value**degree[index]
        return total

    def constant(self):
        assert all(degree == self.origin for degree in self.terms)
        return self.terms.get(self.origin, ZERO)


def matrix(rows, columns, entry):
    return tuple(tuple(entry(i, j) for j in range(columns)) for i in range(rows))


def square(size, entry):
    return matrix(size, size, entry)


def identity(size):
    return square(size, lambda i, j: int(i == j))


def add(left, right):
    return matrix(len(left), len(left[0]), lambda i, j: left[i][j] + right[i][j])


def scale(coefficient, value):
    return matrix(len(value), len(value[0]), lambda i, j: coefficient * value[i][j])


def adjoint(value):
    return matrix(len(value[0]), len(value), lambda i, j: value[j][i].conjugate())


def multiply(left, right):
    assert len(left[0]) == len(right)
    return matrix(len(left), len(right[0]), lambda i, j: sum(
        a * b for a, b in zip(left[i], (row[j] for row in right)) if a and b))


def kronecker(left, right):
    height, width = len(right), len(right[0])
    return matrix(len(left) * height, len(left[0]) * width, lambda i, j:
                  left[i // height][j // width] * right[i % height][j % width])


def matrix_unit(i, j):
    return square(4, lambda a, b: int((a, b) == (i, j)))


def inner(left, right):
    return sum(a.conjugate() * b for a, b in zip(left, right))


def matvec(value, vec):
    return tuple(sum(a * b for a, b in zip(row, vec)) for row in value)


def vec(value):
    # Canonical Matrix.vec orders (column, row).
    return tuple(value[a][r] for r, a in product(range(4), repeat=2))


def outer(left, right):
    return matrix(len(left), len(right), lambda i, j: left[i] * right[j].conjugate())


def negative_score_matrix():
    signed = square(4, lambda i, j: (-1 if i == 0 else 1) if i == j else 0)
    base = vec(signed)
    e00 = vec(matrix_unit(0, 0))
    sector = add(outer(base, base), scale(-4, outer(e00, e00)))
    for j in range(1, 4):
        mixed = vec(add(matrix_unit(0, j), matrix_unit(j, 0)))
        sector = add(sector, outer(mixed, mixed))
    for j, k in combinations(range(1, 4), 2):
        skew = vec(add(matrix_unit(j, k), scale(-1, matrix_unit(k, j))))
        sector = add(sector, scale(-1, outer(skew, skew)))
    return scale(Q(-1, 2), sector)


H = negative_score_matrix()
X = Poly.variable(0)


def factors(x, tau, sigma, rho):
    n = 2*x**2 + (2*tau-1)*x - 1
    cubic = (x**3 + 2*(1-tau)*x**2
             + (tau**2 - 4*tau + Q(3, 4) + (tau*(1-tau) + rho)*Q(1, 2))*x
             - tau**2)
    j = 2*x**3 + (5-6*tau)*x**2 - (1+4*tau)*x + 2 - 4*tau
    f = 4*n*cubic + (tau**2-sigma)*j
    return n, f, x**4 * (x-1) * n * f * Q(1, 16)


def characteristic(value):
    """Faddeev–LeVerrier recurrence, descending coefficients."""
    eye = identity(len(value))
    coefficients = [ONE]
    accumulator = eye
    for k in range(1, len(value) + 1):
        power = multiply(value, accumulator)
        coefficient = -Q(1, k) * sum(power[i][i] for i in range(len(value)))
        coefficients.append(Exact.scalar(coefficient))
        accumulator = add(power, scale(coefficient, eye))
    return coefficients


def polynomial(coefficients):
    value = Poly.scalar(0)
    for coefficient in coefficients:
        value = value * X + coefficient
    return value


def full_characteristic(x):
    return x**8 * (x-1)**3 * (x+1)**3 * (x**2-3)


def resolvent_numerators(x):
    """D times entries of the four-dimensional compressed resolvent."""
    d_over_x = (x**2-1) * (x**2-3)
    d_over_quad = x * (x**2-1)
    s = Q(1, 2) * d_over_quad
    t = Q(-1, 2) * (x-1) * (x**2-3)
    k = Q(-1, 2) * (x+1) * (x**2-3)
    j = Q(1, 3) * ((x-Q(3, 2))*d_over_quad - d_over_x)
    singlet_correction = (x+Q(3, 2))*d_over_quad - d_over_x
    return d_over_x, s, t, k, j, singlet_correction


def symbolic_checks():
    x = X
    assert adjoint(H) == H
    assert polynomial(characteristic(H)) == full_characteristic(x)
    powers = [identity(16), H]
    for _ in range(3):
        powers.append(multiply(powers[-1], H))
    divisor = x * (x**2-1) * (x**2-3)
    coefficients = (x**4-4*x**2+3, x**3-4*x, x**2-4, x, 1)
    numerator = square(16, lambda i, j: sum(
        coefficient * power[i][j] for coefficient, power in zip(coefficients, powers)))
    assert multiply(add(scale(x, identity(16)), scale(-1, H)), numerator) == scale(
        divisor, identity(16))

    a, b, c, z = (Poly.variable(i) for i in range(1, 5))
    zstar = Poly.variable(4, -1)
    q, qstar = (a, z*b, I*z*c, 0), (a, zstar*b, -I*zstar*c, 0)
    v, vbar = q[1:], qstar[1:]
    norm = a**2 + b**2 + c**2
    mass = b**2 + c**2
    r = matrix(4, 16, lambda i, j: q[j//4] if i == j%4 else 0)
    rstar = matrix(16, 4, lambda i, j: qstar[i//4] if j == i%4 else 0)
    assert multiply(r, rstar) == scale(norm, identity(4))
    d_over_x, s, t, k, j, singlet_correction = resolvent_numerators(x)
    h_raw = d_over_x*norm + t*a**2 - k*mass
    d_raw = d_over_x*norm + singlet_correction*a**2 + t*mass

    def expected_entry(row, col):
        if row == col == 0:
            return d_raw
        if col == 0:
            return a*(s*v[row-1] + t*vbar[row-1])
        if row == 0:
            return a*(s*vbar[col-1] + t*v[col-1])
        return (h_raw*int(row == col) + j*v[row-1]*vbar[col-1]
                + k*vbar[row-1]*v[col-1])

    compressed_numerator = multiply(multiply(r, numerator), rstar)
    assert compressed_numerator == square(4, expected_entry)
    raw_w = b**2 - c**2
    raw_cross = a**2 * s*t * raw_w * (z**2+zstar**2)
    raw_lower_det = h_raw**2+h_raw*mass*(j+k)+j*k*(mass**2-raw_w**2)
    raw_cross_norm = a**2*(s**2+t**2)*mass + raw_cross
    raw_v_star = a**2*(s**2*mass**2+t**2*raw_w**2) + mass*raw_cross
    raw_v_trans = a**2*(t**2*mass**2+s**2*raw_w**2) + mass*raw_cross
    assert determinant(compressed_numerator) == h_raw*(
        d_raw*raw_lower_det - (h_raw+mass*(j+k))*raw_cross_norm
        + j*raw_v_star + k*raw_v_trans)
    # Independent invariant variables for the determinant and scalar identities.
    tau, sigma, rho = (Poly.variable(i) for i in range(1, 4))
    h = d_over_x + t*(1-tau) - k*tau
    d = d_over_x + singlet_correction*(1-tau) + t*tau
    lower_det = h**2 + h*tau*(j+k) + j*k*(tau**2-sigma)
    cross_norm = (1-tau)*(s**2+t**2)*tau + 2*s*t*rho
    v_star_cross = (1-tau)*(s**2*tau**2+t**2*sigma) + 2*s*t*tau*rho
    v_trans_cross = (1-tau)*(t**2*tau**2+s**2*sigma) + 2*s*t*tau*rho
    resolvent_det = h*(d*lower_det - (h+tau*(j+k))*cross_norm
                       + j*v_star_cross + k*v_trans_cross)
    n, f, p = factors(x, tau, sigma, rho)
    assert full_characteristic(x)*resolvent_det == divisor**4*p
    assert p.derivative(3) == x**5*(x-1)*n**2*Q(1, 8)
    f_one = 2*(7*sigma*tau-4*sigma+2*rho*tau-9*tau**3-18*tau**2+15*tau)
    assert f.evaluate(0, 1) == f_one
    rhs = 8*((tau**2-sigma)*(5*tau**2+tau+5) + sigma*(2*(tau-1)**2+6))
    assert 2*tau*f.derivative(0).evaluate(0, 1) - (3+4*tau)*f_one == rhs

    # The worst feasible phase gives a separate certificate of the sharp floor.
    d, w = Poly.variable(1), Poly.variable(2)
    slope = 1 + SQRT2*Q(1, 2)
    _, floor_factor, _ = factors(Poly.scalar(slope), 1-d, w**2, -d*w)
    lower = (Q(55, 2)+30*SQRT2)*d + Q(7, 2)*w**2
    remainder = ((Q(249, 2)+74*SQRT2)*d*(1-d) + (19+8*SQRT2)*d**3
                 + (17+8*SQRT2)*d*(1-w**2) + (11+8*SQRT2)*d*(1-w)
                 + (6+4*SQRT2)*d**2*w)
    assert floor_factor == lower + remainder
    assert ONE / (4*slope) == (2-SQRT2)*Q(1, 4)

    return {
        "ambient_characteristic": "x^8*(x-1)^3*(x+1)^3*(x^2-3)",
        "compressed_resolvent_chart": ["a", "z*b", "i*z*c", "0"],
        "formal_conjugation": "z -> z^-1, i -> -i",
        "clearing_divisor": "x*(x^2-1)*(x^2-3)",
        "resolvent_entry_differences": [0]*16,
        "direct_resolvent_determinant_difference": 0,
        "cleared_characteristic_difference": 0,
        "phase_derivative_difference": 0,
        "F_at_one_difference": 0,
        "threshold_derivative_difference": 0,
        "worst_phase_floor_certificate_difference": 0,
        "worst_phase_floor_lower_bound": "(55/2+30*sqrt(2))*d + (7/2)*w^2",
    }


def invariants(ray):
    q = tuple(map(Exact.scalar, ray))
    a, *v = q
    norm = inner(q, q)
    if not norm:
        raise ValueError("the prescribed right-kernel ray must be nonzero")
    mass = inner(v, v)
    w = sum(entry**2 for entry in v)
    cross = a.conjugate()**2 * w
    return mass/norm, w*w.conjugate()/norm**2, (cross+cross.conjugate())/(2*norm**2)


def compression(ray):
    q = tuple(map(Exact.scalar, ray))
    norm = inner(q, q)
    right_support = add(identity(4), scale(-ONE/norm, outer(q, q)))
    # In column-major coordinates, right multiplication requires a transpose.
    projector = kronecker(tuple(zip(*right_support)), identity(4))
    projector_defect = add(multiply(projector, projector), scale(-1, projector))
    assert all(not value for row in projector_defect for value in row)
    assert projector == adjoint(projector)
    assert sum(projector[i][i] for i in range(16)) == Exact.scalar(12)
    return multiply(multiply(projector, H), projector)


def exact_cases():
    base = (ONE/SQRT3, ONE/SQRT2, I/(SQRT2*SQRT3), ZERO)

    def phase(z):
        return (base[0], *(z*entry for entry in base[1:]))

    # Reflection in the plane perpendicular to (1,2,2) has rational entries.
    real_rotation = add(identity(3), scale(Q(-2, 9), outer((1, 2, 2), (1, 2, 2))))
    assert multiply(real_rotation, adjoint(real_rotation)) == identity(3)
    oblique = phase((3+4*I)*Q(1, 5))
    common_phase = (3-4*I)*Q(1, 5)
    rotated = tuple(common_phase*entry for entry in (oblique[0], *matvec(real_rotation, oblique[1:])))
    bracket_oblique = (Q(133, 125), Q(533, 500))
    one = ONE
    fixtures = [
        ("interior negative endpoint", phase(I), (Q(107, 100), Q(27, 25))),
        ("interior midpoint", phase((1+I)/SQRT2), (Q(53, 50), Q(531, 500))),
        ("interior positive endpoint", base, (Q(26, 25), Q(21, 20))),
        ("interior oblique phase", oblique, bracket_oblique),
        ("oblique phase with common phase and all triplet entries nonzero", rotated, bracket_oblique),
        ("axial negative endpoint on plateau", (1, I, 0, 0), one),
        ("axial positive endpoint on plateau", (1, 1, 0, 0), one),
        ("axial negative endpoint above one", (3, 4*I, 0, 0), (Q(36, 35), Q(575, 559))),
        ("axial positive endpoint on plateau at the same latitude", (3, 4, 0, 0), one),
        ("circular triplet with singlet", (SQRT2, 1, I, 0), one),
        ("same circular invariants after phase shift", (SQRT2, I, -1, 0), one),
        ("pure singlet", (1, 0, 0, 0), one),
        ("pure axial triplet", (0, 1, 0, 0), (1+SQRT33)*Q(1, 4)),
        ("pure circular triplet", (0, 1, -I, 0), 1+SQRT2*Q(1, 2)),
        ("double eigenvalue at threshold", (SQRT3, I*SQRT5, 0, 0), one),
        ("Gaussian-integer witness kernel", (1, 2*I, 0, 0), (Q(33, 25), Q(4, 3))),
    ]
    results = {}
    separator_cases = {row[0] for row in fixtures[:4]}
    for label, raw_ray, expected in fixtures:
        tau, sigma, rho = invariants(raw_ray)
        _, f, p = factors(X, tau, sigma, rho)
        ambient = characteristic(compression(raw_ray))
        assert ambient[-4:] == [ZERO]*4
        actual = polynomial(ambient[:-4])
        assert actual == p
        assert not actual.evaluate(0, 1)
        derivative = actual
        multiplicity = 0
        while not derivative.evaluate(0, 1):
            multiplicity += 1
            derivative = derivative.derivative(0)
        f_one = f.evaluate(0, 1).constant()
        f_prime = f.derivative(0).evaluate(0, 1).constant()
        item = {
            "kernel_ray": [str(entry) for entry in raw_ray],
            "tau_sigma_rho": [str(value) for value in (tau, sigma, rho)],
            "characteristic_coefficients_descending": [str(c.rational()) for c in ambient[:-4]],
            "F_at_one": str(f_one),
            "F_prime_at_one": str(f_prime),
            "multiplicity_at_one": multiplicity,
        }
        if isinstance(expected, tuple):
            lower, upper = expected
            assert 1 < lower < upper and f_one.sign() == -1
            bracket = [actual.evaluate(0, point).constant() for point in expected]
            assert [value.sign() for value in bracket] == [-1, 1], label
            item["score_open_interval"] = list(map(str, expected))
            item["P_at_bracket"] = list(map(str, bracket))
        else:
            assert not actual.evaluate(0, expected)
            if expected == ONE:
                assert f_one.sign() >= 0
            else:
                assert (expected-1).sign() == 1 and f_one.sign() == -1
            item["score"] = str(expected)
        if label in separator_cases:
            separator_value = actual.evaluate(0, Q(17, 16)).constant()
            item["P_at_17_over_16"] = str(separator_value)
            item["sharp_pairing_sign_at_u_4_over_17"] = separator_value.sign()
            item["sharp_pairing_open_interval_at_u_4_over_17"] = [
                str(Q(1, 16)-score/17) for score in reversed(expected)]
        results[label] = item

    assert results[fixtures[0][0]]["P_at_17_over_16"] == "-60253336208047/22799473113563136"
    assert results[fixtures[2][0]]["P_at_17_over_16"] == "79019323754065/22799473113563136"
    phases_in_order = [results[fixtures[i][0]] for i in (0, 3, 1, 2)]
    for earlier, later in zip(phases_in_order, phases_in_order[1:]):
        assert Q(earlier["tau_sigma_rho"][2]) < Q(later["tau_sigma_rho"][2])
        assert Q(later["score_open_interval"][1]) < Q(earlier["score_open_interval"][0])
    for key in ("tau_sigma_rho", "characteristic_coefficients_descending", "score_open_interval"):
        assert results[fixtures[3][0]][key] == results[fixtures[4][0]][key]
    for key in ("tau_sigma_rho", "characteristic_coefficients_descending"):
        assert results[fixtures[9][0]][key] == results[fixtures[10][0]][key]
    boundary = results["double eigenvalue at threshold"]
    assert boundary["multiplicity_at_one"] == 2 and boundary["score"] == "1"
    assert boundary["F_at_one"] == "0" and boundary["F_prime_at_one"] == "1005/64"
    return results


def singlet_limit():
    """Certify the exact-rank-three limiting family at a pure singlet kernel."""
    epsilon = Poly.variable(1)
    # The triplet block is diag-block([[0,1],[-1,0]],epsilon).
    test = add(add(matrix_unit(1, 2), scale(-1, matrix_unit(2, 1))),
               scale(epsilon, matrix_unit(3, 3)))
    coordinates = vec(test)
    norm = sum(entry*entry for entry in coordinates)
    score_numerator = sum(a*b for a, b in zip(coordinates, matvec(H, coordinates)))
    triplet = tuple(row[1:] for row in test[1:])
    assert all(not row[0] for row in test)
    assert determinant(triplet) == epsilon
    assert norm == 2+epsilon**2 and score_numerator == 2-Q(1, 2)*epsilon**2
    return {
        "kernel": ["1", "0", "0", "0"],
        "triplet_minor": "epsilon",
        "score_at_nonzero_epsilon": "(2-epsilon^2/2)/(2+epsilon^2)",
        "limiting_score": "1",
    }


def commutator(left, right):
    return add(multiply(left, right), scale(-1, multiply(right, left)))


def physical_model(cyclic):
    pauli = (((0, 1), (1, 0)), ((0, -I), (I, 0)), ((1, 0), (0, -1)))
    left = [kronecker(axis, identity(2)) for axis in pauli]
    right = [kronecker(identity(2), axis) for axis in pauli]
    singlet = (0, 1, -1, 0)
    columns = (singlet, *(matvec(axis, singlet) for axis in left))
    frame = tuple(zip(*columns))
    if cyclic:
        rotate = add(identity(4), scale(I, add(add(left[0], left[1]), left[2])))
        frame = multiply(rotate, frame)
    frame_norm = 8 if cyclic else 2
    gram_difference = add(multiply(adjoint(frame), frame), scale(-frame_norm, identity(4)))
    assert all(not value for row in gram_difference for value in row)
    products = {}
    for r, s in product(range(4), repeat=2):
        block = square(4, lambda i, j: ZERO)
        for axis in range(3):
            block = add(block, commutator(
                left[axis], commutator(right[(axis+cyclic) % 3], matrix_unit(r, s))))
        products[r, s] = block
    indices = list(product(range(4), repeat=2))
    slope = square(16, lambda i, j: products[indices[i][0], indices[j][0]][indices[i][1]][indices[j][1]])
    assert slope == adjoint(slope)
    lift = scale(Q(1, frame_norm), kronecker(
        matrix(4, 4, lambda i, j: frame[i][j].conjugate()), frame))
    difference = add(multiply(multiply(adjoint(lift), slope), lift), scale(4, H))
    assert all(not value for row in difference for value in row)
    return frame, frame_norm, slope


def determinant(value):
    size = len(value)
    total = ZERO
    for permutation in permutations(range(size)):
        term = ONE
        for i, j in enumerate(permutation):
            term *= value[i][j]
        inversions = sum(a > b for a, b in combinations(permutation, 2))
        total += (-1)**inversions * term
    return total


def rank_three_on_ray(value, ray):
    assert all(not entry for entry in matvec(value, ray))
    minors = combinations(range(4), 3)
    assert any(determinant(tuple(tuple(value[i][j] for j in columns) for i in rows))
               for rows, columns in product(minors, combinations(range(4), 3)))


def exact_witness(value, ray, scales, models):
    value = tuple(tuple(map(Exact.scalar, row)) for row in value)
    ray = tuple(map(Exact.scalar, ray))
    rank_three_on_ray(value, ray)
    sector_vec = vec(value)
    norm = inner(sector_vec, sector_vec)
    numerator = inner(sector_vec, matvec(H, sector_vec))
    score = numerator/norm
    pairings_by_orientation = []
    for frame, frame_norm, slope in models:
        physical = scale(Q(1, frame_norm), multiply(multiply(frame, value), adjoint(frame)))
        physical_ray = matvec(frame, ray)
        rank_three_on_ray(physical, physical_ray)
        physical_vec = vec(physical)
        assert inner(physical_vec, physical_vec) == norm
        physical_slope = inner(physical_vec, matvec(slope, physical_vec))/norm
        assert physical_slope == -4*score
        pairings = {}
        for u in scales:
            choi = scale(Q(1, 16), add(identity(16), scale(u, slope)))
            pairing = inner(physical_vec, matvec(choi, physical_vec))/norm
            assert pairing == (1-4*u*score)*Q(1, 16)
            pairings[str(u)] = pairing
        pairings_by_orientation.append(pairings)
    return {
        "kernel_ray": list(map(str, ray)),
        "sector_matrix": [list(map(str, row)) for row in value],
        "rank": 3,
        "frob_sq_before_normalization": str(norm),
        "score_numerator": str(numerator),
        "score": str(score),
        "pairings_by_orientation": [{u: str(pairing) for u, pairing in orientation.items()}
                                    for orientation in pairings_by_orientation],
    }, score, [pairing for orientation in pairings_by_orientation for pairing in orientation.values()]


def witnesses(models):
    simple, score, pairings = exact_witness(
        ((4, 2*I, 0, 0), (0, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)),
        (1, 2*I, 0, 0), (Q(1, 5),), models)
    assert score == Exact.scalar(Q(14, 11)) and pairings == [Exact.scalar(Q(-1, 880))]*2
    root6 = SQRT2*SQRT3
    phase, _, pairings = exact_witness(
        ((-2*root6*I/3, 1, -SQRT3*I/3, 0),
         (Q(-39, 140), -root6*I/7, 3*SQRT2/20, 0),
         (3*SQRT3*I/40, -SQRT2/5, -root6*I/8, 0),
         (0, 0, 0, -root6*I/8)),
        (ONE/SQRT3, I/SQRT2, -ONE/root6, 0), (Q(4, 17),), models)
    assert pairings == [Exact.scalar(Q(-218527, 289767312))]*2
    half_weight = (2-SQRT2)/2
    cutoff = (2-SQRT2)/4
    canonical, score, pairings = exact_witness(
        ((1+SQRT2, 0, 0, 0), (0, half_weight, -I*half_weight, 0),
         (0, I*half_weight, half_weight, 0), (0, 0, 0, SQRT2-1)),
        (0, 1, -I, 0), (Q(0), Q(1, 8), cutoff, Q(1, 4)), models)
    assert score == 1+SQRT2/2
    assert canonical["frob_sq_before_normalization"] == "12-4*sqrt(2)"
    assert canonical["score_numerator"] == "8+2*sqrt(2)"
    assert [pairing.sign() for pairing in pairings] == [1, 1, 0, -1]*2
    return {
        "orientations": [False, True],
        "slope_transport_entry_differences": [0, 0],
        "entries_checked_per_orientation": 256,
        "gaussian_integer_witness": simple,
        "R449_phase_separator_witness": phase,
        "canonical_rank_three_attainer": canonical,
        "canonical_slope": str(score),
        "canonical_cutoff_magnitude": str(cutoff),
    }


def axial_phase_sensitivity():
    endpoint_fences = (
        (Q(4, 25), Q(6399, 5000), Q(12799, 10000)),
        (-Q(4, 25), Q(13271, 10000), Q(1659, 1250)),
    )
    labels = ("real", "imaginary")
    evaluations = {}
    for label, (rho, lower, upper) in zip(labels, endpoint_fences):
        _, f, _ = factors(X, Q(4, 5), Q(16, 25), rho)
        bounds = tuple(f.evaluate(0, x).constant().rational() for x in (lower, upper))
        assert bounds[0] < 0 < bounds[1]
        evaluations[label] = {"scores": [str(lower), str(upper)], "F_values": list(map(str, bounds))}

    def response(x, y):
        divisor = 2 * (x + y) + Q(4, 5) + Q(32, 25) / (x * y)
        return 1 / (21 * divisor)

    low, high = endpoint_fences[0][1], endpoint_fences[1][2]
    crossing = Q(21, 16)
    assert 1 < low < crossing < high
    assert 2 - Q(32, 25) / low**3 > 0
    span = (response(high, high), response(low, low))
    assert Q(6966, 1000000) < span[0] < span[1] < Q(7107, 1000000)
    derivative = response(crossing, crossing)
    assert derivative == Q(2100, 299573)
    return {
        "endpoint_fences": evaluations,
        "all_pair_response_interval": list(map(str, span)),
        "above_zero_response_interval": list(map(str, (derivative, response(low, crossing)))),
        "below_zero_response_interval": list(map(str, (response(crossing, high), derivative))),
        "derivative_at_zero": str(derivative),
    }


def axial_phase_crossing(models):
    tau, sigma = Q(4, 5), Q(16, 25)
    threshold = Q(21, 16)
    rho_zero = -Q(4037, 67200)
    phase_variable = Poly.variable(1)
    n, f, _ = factors(X, tau, sigma, phase_variable)
    expected = 4 * n.evaluate(0, threshold) * Q(21, 32) * (phase_variable - rho_zero)
    assert f.evaluate(0, threshold) == expected
    assert expected.evaluate(1, rho_zero) == 0
    cos_double = Q(25, 4) * rho_zero
    tan_squared = (1 - cos_double) / (1 + cos_double)
    assert cos_double == -Q(4037, 10752) and tan_squared == Q(14789, 6715)
    assert Q(1101, 500) < tan_squared < Q(2203, 1000)

    controls = []
    for half_angle_tangent, sign in ((Q(0), 1), (Q(53, 100), 1), (Q(54, 100), -1), (Q(1), -1)):
        square = half_angle_tangent ** 2
        phase = (1 - square + 2 * half_angle_tangent * I) / (1 + square)
        ray = (1, 2 * phase, 0, 0)
        actual_tau, actual_sigma, rho = invariants(ray)
        assert actual_tau == Exact.scalar(tau) and actual_sigma == Exact.scalar(sigma)
        _, f, expected = factors(X, actual_tau, actual_sigma, rho)
        ambient = characteristic(compression(ray))
        assert ambient[-4:] == [ZERO] * 4 and polynomial(ambient[:-4]) == expected
        f_value = f.evaluate(0, threshold).constant()
        assert f_value.sign() == (rho - rho_zero).sign() == sign
        controls.append({
            "half_angle_tangent": str(half_angle_tangent),
            "relative_phase": str(rho),
            "F_at_threshold": str(f_value),
            "minimized_pairing_sign": sign,
        })

    witness, score, pairings = exact_witness(
        ((16, 8 * I, 0, 0), (-4 * I, 2, 0, 0), (0, 0, 3, 0), (0, 0, 0, 3)),
        (1, 2 * I, 0, 0), (Q(4, 21),), models,
    )
    assert score == Exact.scalar(Q(236, 179))
    assert pairings == [Exact.scalar(Q(-17, 60144))] * 2
    return {
        "triplet_mass": str(tau),
        "squared_triplet_bilinear_overlap": str(sigma),
        "coupling": "-4/21",
        "score_threshold": str(threshold),
        "zero_relative_phase": str(rho_zero),
        "zero_cos_double_angle": str(cos_double),
        "zero_tan_squared": str(tan_squared),
        "exact_matrix_controls": controls,
        "imaginary_endpoint_rank_three_witness": witness,
    }


def nonaxial_rank_three_attainment(models):
    r, s = SQRT46, SQRT41
    h = r * s
    z = (2*r + I*s) / 15
    assert z * z.conjugate() == ONE
    q_star = (5, 6*z, 3*I*z, 0)
    q_one = (5, 6, 3*I, 0)
    tau, sigma, rho_star = Q(9, 14), Q(729, 4900), Q(429, 4900)
    phase = Poly.variable(1)
    _, phase_factor, _ = factors(X, tau, sigma, phase)
    assert phase_factor.evaluate(0, 1) == Q(18, 7) * (phase - rho_star)
    phases = {}
    for name, ray, rho, multiplicity in (
        ("q_star", q_star, rho_star, 2),
        ("q_one", q_one, Q(27, 196), 1),
    ):
        assert inner(ray, ray) == Exact.scalar(70)
        assert invariants(ray) == tuple(map(Exact.scalar, (tau, sigma, rho)))
        n, f, expected = factors(X, tau, sigma, rho)
        assert n.evaluate(0, X + 1) == 2*X**2 + (3 + 2*tau)*X + 2*tau
        shifted = f.evaluate(0, X + 1)
        coefficients = [shifted.terms.get((k, 0, 0, 0, 0), ZERO).rational()
                        for k in range(6)]
        assert all(c > 0 for c in coefficients[1:])
        assert (coefficients[0] == 0 if multiplicity == 2 else coefficients[0] > 0)
        ambient = characteristic(compression(ray))
        assert ambient[-4:] == [ZERO] * 4 and polynomial(ambient[:-4]) == expected
        phases[name] = {
            "relative_phase": str(rho),
            "F_at_one_plus_y_ascending": list(map(str, coefficients)),
            "top_eigenvalue_multiplicity": multiplicity,
            "exact_rank_three_infimum_attained_for_u_positive": multiplicity == 2,
        }

    rank_three = (
        (4377+6*I*h, -400*r+170*I*s, 85*s+200*I*r, 0),
        (72*r-54*I*s, 311+8*I*h, 4*h+1112*I, 0),
        (-27*s-36*I*r, 4*h-448*I, 1141-2*I*h, 0),
        (0, 0, 0, 975),
    )
    assert matvec(compression(q_star), vec(rank_three)) == vec(
        tuple(tuple(map(Exact.scalar, row)) for row in rank_three)
    )
    assert inner(vec(rank_three), vec(rank_three)) == Exact.scalar(34329750)
    assert determinant(tuple(tuple(rank_three[i][j] for j in (0, 1, 3))
                             for i in (0, 1, 3))) == Q(975**3, 625) * (1459 + 2*I*h)
    witness, score, pairings = exact_witness(rank_three, q_star, (Q(3, 20), Q(1, 4)), models)
    assert score == ONE and pairings == [Exact.scalar(Q(1, 40)), ZERO] * 2

    k = ((0, 0, 0, 0), (0, 0, 0, -I/2), (0, 0, 0, 1), (0, I/2, -1, 0))
    d = add(matrix_unit(0, 0), scale(-Q(5, 6), matrix_unit(0, 1)))
    assert all(not entry for entry in matvec(k, q_one) + matvec(d, q_one))
    k_vec, d_vec = (tuple(map(Exact.scalar, vec(value))) for value in (k, d))
    assert matvec(H, k_vec) == k_vec
    assert inner(k_vec, k_vec) == Exact.scalar(Q(5, 2))
    assert inner(k_vec, d_vec) == ZERO
    assert inner(d_vec, d_vec) == Exact.scalar(Q(61, 36))
    assert inner(d_vec, matvec(H, d_vec)) == Exact.scalar(Q(83, 72))
    # The last three rows have rank two. The (0,2,3) minor adds the first
    # row of d only, so the minor of k + epsilon*d equals epsilon.
    assert all(not (entry + I*other/2) for entry, other in zip(k[1], k[2]))
    assert determinant(((k[2][2], k[2][3]), (k[3][2], k[3][3]))) == ONE
    trial = add(k, d)
    assert determinant(tuple(tuple(trial[i][j] for j in (0, 2, 3))
                             for i in (0, 2, 3))) == ONE
    return {
        "triplet_mass": str(tau),
        "squared_triplet_bilinear_overlap": str(sigma),
        "phases": phases,
        "sharp_pairing_each_for_u_positive": "(1-4*u)/16",
        "nonnegative_iff_for_u_positive": "u <= 1/4",
        "q_star_rank_three_witness": witness,
        "q_one_rank_two_minimizing_line": [list(map(str, row)) for row in k],
        "q_one_rank_three_limit": {
            "matrix": "K + epsilon*(E00 - 5*E01/6)",
            "minor_023": "epsilon",
            "score_after_normalization": "(5/2 + 83*epsilon^2/72)/(5/2 + 61*epsilon^2/36)",
        },
    }


def main():
    models = [physical_model(False), physical_model(True)]
    print(json.dumps({
        "schema_version": 2,
        "arithmetic": "Python standard library, rational and multiquadratic arithmetic",
        "sources": {
            "landed_choi_model": {
                "repository": "https://github.com/the-omega-institute/trureturing",
                "commit": "81bb20ab84c94d8e65c469f0ed50b587105288c8",
                "path": "D5/S3/Quantum/QuantumChannels/CyclicPauli/CyclicChoiModel.lean",
                "git_blob": "dfcd40472a783feb955943fb0a4e817d3a964f20",
            },
            "landed_negative_floor_proof": {
                "repository": "https://github.com/the-omega-institute/trureturing-experiments",
                "commit": "7007d4b13ff916915eeec6df4e16c6b1b74d9a71",
                "path": "experiments/ch39-omega-research/replay/ch39-cyclic-qutrit-amplification/negative-ray.md",
                "git_blob": "9a98383aa5f8b6a13bb2addc61bde36123fd9d54",
            },
            "qutrit_formalization": "https://github.com/the-omega-institute/trureturing/issues/43916",
            "signed_qubit_formalization": "https://github.com/the-omega-institute/trureturing/issues/43911",
        },
        "symbolic_checks": symbolic_checks(),
        "exact_matrix_cases": exact_cases(),
        "exact_rank_three_singlet_limit": singlet_limit(),
        "physical_choi_checks": witnesses(models),
        "axial_phase_crossing": axial_phase_crossing(models),
        "axial_phase_sensitivity": axial_phase_sensitivity(),
        "nonaxial_rank_three_attainment": nonaxial_rank_three_attainment(models),
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
