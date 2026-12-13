"""Exact 4x4 test replay for the two calibrated Choi matrices.

Field coordinates are indexed by bit masks of sqrt(13), sqrt(2), and i.
A test is represented as X/sqrt(frob_sq(X)). Quadratic expressions
are evaluated by dividing their numerator on X by frob_sq(X).
"""
from hashlib import sha256
import json
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import isqrt


RADICANDS = (13, 2, -1)
BASIS_PRODUCTS = (1, 13, 2, 26, -1, -13, -2, -26)
ZERO_TAIL = (Q(0),) * 7


@dataclass(frozen=True)
class Exact:
    coefficients: tuple

    @classmethod
    def scalar(cls, value):
        return value if isinstance(value, cls) else cls((Q(value), *ZERO_TAIL))

    def __add__(self, other):
        other = self.scalar(other)
        return Exact(tuple(a + b for a, b in zip(self.coefficients, other.coefficients)))

    __radd__ = __add__

    def __neg__(self):
        return Exact(tuple(-a for a in self.coefficients))

    def __sub__(self, other):
        return self + -self.scalar(other)

    def __rsub__(self, other):
        return self.scalar(other) + -self

    def __mul__(self, other):
        other = self.scalar(other)
        terms = [Q(0)] * 8
        for j, a in enumerate(self.coefficients):
            if a:
                for k, b in enumerate(other.coefficients):
                    if b:
                        terms[j ^ k] += BASIS_PRODUCTS[j & k] * a * b
        return Exact(tuple(terms))

    __rmul__ = __mul__

    def conjugate(self, mask=4):
        return Exact(tuple(-a if (j & mask).bit_count() % 2 else a
                           for j, a in enumerate(self.coefficients)))

    def __truediv__(self, other):
        numerator, denominator = self, self.scalar(other)
        for mask in (4, 2, 1):
            if any(a for j, a in enumerate(denominator.coefficients) if j & mask):
                factor = denominator.conjugate(mask)
                numerator *= factor
                denominator *= factor
        assert not any(denominator.coefficients[1:])
        return numerator * (1 / denominator.coefficients[0])

    def square(self):
        return self * self

    def nonzero(self):
        return any(self.coefficients)

    def sign(self):
        """Determine the sign of a real field element by rational enclosures."""
        assert not any(self.coefficients[4:])
        if not self.nonzero():
            return 0
        scale = 1
        while True:
            lo = hi = self.coefficients[0]
            for radical, coefficient in zip(RADICANDS[:2] + (26,), self.coefficients[1:4]):
                root_floor = isqrt(radical * scale * scale)
                low = Q(root_floor, scale)
                high = Q(root_floor + 1, scale)
                lo += min(coefficient * low, coefficient * high)
                hi += max(coefficient * low, coefficient * high)
            if lo > 0:
                return 1
            if hi < 0:
                return -1
            scale *= 16

    def real_coordinates(self):
        assert not any(self.coefficients[4:])
        return [str(a) for a in self.coefficients[:4]]


def basis(bit):
    return Exact(tuple(Q(j == bit) for j in range(8)))


ZERO = Exact.scalar(0)
ONE = Exact.scalar(1)
SQRT13, SQRT2, I = (basis(1), basis(2), basis(4))
GAMMA = (3 + SQRT13) / 4
TWICE = 2 * GAMMA
D = TWICE.square() + 1
CUT = (SQRT13 - 3) / 4
WEIGHT_GAP = 2 * GAMMA - Q(3, 2)


def matrix(size, fn):
    return tuple(tuple(Exact.scalar(fn(i, j)) for j in range(size)) for i in range(size))


def identity(size):
    return matrix(size, lambda i, j: int(i == j))


def add(left, right):
    return matrix(len(left), lambda i, j: left[i][j] + right[i][j])


def scale(coefficient, value):
    return matrix(len(value), lambda i, j: coefficient * value[i][j])


def adjoint(value):
    return matrix(len(value), lambda i, j: value[j][i].conjugate())


def multiply(left, right):
    return matrix(len(left), lambda i, j: sum(a * b for a, b in zip(left[i], (r[j] for r in right))))


def kronecker(left, right):
    width = len(right)
    return matrix(len(left) * width, lambda i, j:
                  left[i // width][j // width] * right[i % width][j % width])


def matrix_unit(i, j):
    return matrix(4, lambda a, b: int((a, b) == (i, j)))


def commutator(left, right):
    return add(multiply(left, right), scale(-1, multiply(right, left)))


def physical_model(cyclic):
    """Build slope4 from the double commutator on every matrix unit."""
    pauli = (((0, 1), (1, 0)), ((0, -I), (I, 0)), ((1, 0), (0, -1)))
    pauli = [matrix(2, lambda i, j: p[i][j]) for p in pauli]
    left = [kronecker(p, identity(2)) for p in pauli]
    right = [kronecker(identity(2), p) for p in pauli]
    singlet = tuple(map(Exact.scalar, (0, 1, -1, 0)))
    columns = [singlet, *(tuple(sum(a * b for a, b in zip(row, singlet)) for row in p)
                          for p in left)]
    frame = matrix(4, lambda i, j: columns[j][i])
    if cyclic:
        rotate = identity(4)
        for p in left:
            rotate = add(rotate, scale(I, p))
        frame = multiply(rotate, frame)
    frame_norm = 8 if cyclic else 2
    assert multiply(adjoint(frame), frame) == scale(frame_norm, identity(4))
    products = {}
    for r, s in product(range(4), repeat=2):
        output = scale(0, identity(4))
        for axis in range(3):
            output = add(output, commutator(
                left[axis], commutator(right[(axis + cyclic) % 3], matrix_unit(r, s))))
        products[r, s] = output
    # Lean vec uses coordinate (r,a) -> A[a,r].
    indices = list(product(range(4), repeat=2))
    slope = matrix(16, lambda j, k: products[indices[j][0], indices[k][0]][indices[j][1]][indices[k][1]])
    assert adjoint(slope) == slope
    return frame, Q(1, frame_norm), slope


def inner(left, right):
    return sum(a.conjugate() * b for a, b in zip(left, right))


def flatten(value):
    return tuple(value[a][r] for r, a in product(range(4), repeat=2))


def frob_sq(value):
    entries = flatten(value)
    return inner(entries, entries)


def support(value):
    """Compute rank and the actual orthogonal right-support projector."""
    orthogonal = []
    for row in value:
        vector = tuple(a.conjugate() for a in row)
        for old, norm in orthogonal:
            coefficient = inner(old, vector) / norm
            vector = tuple(a - coefficient * b for a, b in zip(vector, old))
        norm = inner(vector, vector)
        if norm.nonzero():
            orthogonal.append((vector, norm))
    projector = matrix(4, lambda i, j: sum(v[i] * v[j].conjugate() / norm
                                            for v, norm in orthogonal))
    assert adjoint(projector) == projector
    assert multiply(projector, projector) == projector
    assert multiply(value, projector) == value
    return len(orthogonal), projector


def norm_ratio(value, from_value):
    return frob_sq(value) / frob_sq(from_value)


def sector_f(value):
    alpha = value[0][0]
    trace = sum(value[j][j] for j in range(1, 4))
    mixed = sum((value[0][j] + value[j][0]) * (value[0][j] + value[j][0]).conjugate()
                for j in range(1, 4))
    skew = sum((value[i][j] - value[j][i]) * (value[i][j] - value[j][i]).conjugate()
               for i in range(1, 4) for j in range(i + 1, 4))
    cross = alpha.conjugate() * trace
    return (3 * alpha * alpha.conjugate() + cross + cross.conjugate()
            - trace * trace.conjugate() - mixed + skew) / 2


def angle(parameter):
    return (1 - parameter**2) / (1 + parameter**2), 2 * parameter / (1 + parameter**2)


def dyad(real, imaginary):
    vector = (ZERO, Exact.scalar(real), I * imaginary, ZERO)
    return matrix(4, lambda i, j: vector[i] * vector[j].conjugate() / 2)


def check(model, value, rank_expected, tau_expected, residual_expected, distance_expected):
    frame, frame_scale, slope = model
    exact_norm = frob_sq(value)
    assert exact_norm.sign() == 1
    assert sector_f(value) / exact_norm == GAMMA - residual_expected
    rank, projector = support(value)
    assert rank == rank_expected and projector[0][0] == Exact.scalar(tau_expected)
    if rank <= 2:
        assert (residual_expected - (GAMMA - 1) * (1 - projector[0][0])).sign() >= 0
    physical = scale(frame_scale, multiply(multiply(frame, value), adjoint(frame)))
    assert frob_sq(physical) == exact_norm
    physical_rank, physical_support = support(physical)
    assert physical_rank == rank
    assert physical_support == scale(frame_scale, multiply(multiply(frame, projector), adjoint(frame)))
    vector = flatten(physical)
    multiplied = tuple(sum(a * b for a, b in zip(row, vector)) for row in slope)
    physical_slope = inner(vector, multiplied) / exact_norm
    if distance_expected is not None:
        candidate = add(scale(TWICE, matrix_unit(0, 0)), dyad(1, 1))
        # Analytic maximal overlap proves this candidate realizes the orbit distance.
        assert exact_norm == D and frob_sq(candidate) == D
        difference = add(value, scale(-1, candidate))
        assert norm_ratio(difference, value) == Exact.scalar(distance_expected)
    gaps = {}
    for name, u in (("zero", ZERO), ("tiny", CUT / 2**20), ("half", CUT / 2),
                    ("endpoint", CUT), ("twice", 2 * CUT)):
        pairing = ONE / 16 + u * physical_slope / 16
        floor = (1 - 4 * u * GAMMA) / 16
        gap = pairing - floor
        assert gap == u * residual_expected / 4
        gaps[name] = gap.real_coordinates()
    return {"rank": rank, "tau": projector[0][0].real_coordinates(),
            "delta": residual_expected.real_coordinates(), "Delta": gaps}


def run():
    assert 4 * CUT * GAMMA == ONE
    e00, e03 = matrix_unit(0, 0), matrix_unit(0, 3)
    e12, e21, e33 = matrix_unit(1, 2), matrix_unit(2, 1), matrix_unit(3, 3)
    circular = dyad(1, 1)
    witness = add(scale(TWICE, e00), circular)
    weight = add(e00, scale(-TWICE, circular))
    skew = add(e12, scale(-1, e21))
    qutrit = add(add(scale(1 + SQRT2, e00), scale(2 - SQRT2, circular)), scale(SQRT2 - 1, e33))
    qutrit_residual = GAMMA - 1 - SQRT2 / 2
    assert qutrit_residual.sign() == -1
    rows = {}
    for orientation in (False, True):
        model = physical_model(orientation)
        data = {}
        for name, value, rank, tau, deficit in (
                ("rank_one", e00, 1, 1, GAMMA - Q(3, 2)),
                ("sharp_overlap", skew, 2, 0, GAMMA - 1),
                ("qutrit", qutrit, 3, 1, qutrit_residual),
                ("trace_zero", add(e00, scale(Q(1, 128), e12)), 2, 1, GAMMA - Q(3, 2) + Q(1, 16385)),
                ("global_minus", scale(-1, witness), 2, 1, ZERO),
                ("global_i", scale(I, witness), 2, 1, ZERO)):
            data[name] = check(model, value, rank, tau, deficit, None)
        for parameter in (Q(0), Q(1, 8), Q(1, 16), Q(1, 256), Q(1, 65536), Q(1, 2**32)):
            c, s = angle(parameter)
            assert c >= s >= 0 and (c - TWICE * s).sign() == 1
            tilt_row = add(scale(c, e00), scale(s, e03))
            tilt = add(scale(TWICE, tilt_row), circular)
            ellipse = add(scale(TWICE, e00), dyad(c + s, c - s))
            weighted = add(scale(c, witness), scale(s, weight))
            data[str(parameter)] = {
                "tilt": check(model, tilt, 2, c**2,
                              (8 * GAMMA.square() * s**2 + 2 * GAMMA * (1 - c)) / D,
                              2 * TWICE.square() * (1 - c) / D),
                "ellipse": check(model, ellipse, 2, 1, Exact.scalar(2 * c**2 * s**2) / D, 2 * Exact.scalar(s**2) / D),
                "weight": check(model, weighted, 2, 1, WEIGHT_GAP * s**2, 2 * (1 - c)),
            }
        rows[str(orientation)] = data
    assert rows["True"] == rows["False"]
    receipt = json.dumps({"arithmetic": "exact rational field coordinates in basis 1,sqrt(13),sqrt(2),sqrt(26)",
                      "orientations": rows, "status": "pass"}, indent=2) + "\n"
    assert sha256(receipt.encode()).hexdigest() == "65d15ed335db5d8ed51e13c267414935ac39be22fd610327091bcf2573688078"
    print("Exact cyclic rank-two stability fixtures verified.")


if __name__ == "__main__":
    run()
