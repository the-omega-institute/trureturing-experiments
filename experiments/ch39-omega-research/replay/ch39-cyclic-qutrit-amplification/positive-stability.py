# SPDX-License-Identifier: Apache-2.0
"""Exact standard-library replay of R449/R450 positive cyclic qutrit stability.

Field and matrix helpers adapted from the landed negative rank-two replay
(trureturing-experiments PR #3708, db9bac12e38c55f6d30118560fd429161925c128).
Field coordinates use bit masks of sqrt(33), sqrt(3), and i.
Represent a unit test as X/sqrt(frob_sq(X)) and cancel that radical in
quadratic expressions.
"""
import json
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import isqrt


BASIS_PRODUCTS = (1, 33, 3, 99, -1, -33, -3, -99)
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

    def __rtruediv__(self, other):
        return self.scalar(other) / self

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
            for radical, coefficient in zip(BASIS_PRODUCTS[1:4], self.coefficients[1:4]):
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
        assert not any(self.coefficients[2:])
        return [str(a) for a in self.coefficients[:2]]


def basis(bit):
    return Exact(tuple(Q(j == bit) for j in range(8)))


ZERO = Exact.scalar(0)
ONE = Exact.scalar(1)
SQRT33, SQRT3, I = (basis(1), basis(2), basis(4))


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


def positive_score(value):
    alpha = value[0][0]
    trace = sum(value[j][j] for j in range(1, 4))
    mixed = sum((value[0][j] + value[j][0]) * (value[0][j] + value[j][0]).conjugate()
                for j in range(1, 4))
    skew = sum((value[i][j] - value[j][i]) * (value[i][j] - value[j][i]).conjugate()
               for i in range(1, 4) for j in range(i + 1, 4))
    cross = alpha.conjugate() * trace
    return (-3 * alpha * alpha.conjugate() - cross - cross.conjugate()
            + trace * trace.conjugate() + mixed - skew) / 2


def angle(parameter):
    return (1 - parameter**2) / (1 + parameter**2), 2 * parameter / (1 + parameter**2)


D = (1 + SQRT33) / 2
X = (D + 3) / 4
N = 16 + 2 * D.square()
K_LAT = X - Q(1, 4)
CUTOFF = (7 - SQRT33) / 8
PHASE = (3 + 4 * I) / 5
SEAM = Q(1, 512)
LOCAL = 412
GLOBAL = 1024
PHYSICAL = 4096
AXIS = (1, 0, 0)


def abs_sq(value):
    value = Exact.scalar(value)
    return value * value.conjugate()


def transpose(value):
    return matrix(len(value), lambda i, j: value[j][i])


def orbit(direction):
    def entry(i, j):
        if i == j == 0:
            return -1
        if min(i, j) == 0:
            return I * SQRT3 * direction[max(i, j)-1]
        return D * (i == j) + (3-D) * direction[i-1] * direction[j-1]

    return matrix(4, entry)


def sector_operator():
    e = matrix_unit
    signed_identity = add(identity(4), scale(-2, e(0, 0)))
    vectors = [(1, signed_identity), (-4, e(0, 0))]
    vectors += [(1, add(e(0, j), e(j, 0))) for j in range(1, 4)]
    vectors += [(-1, add(e(j, k), scale(-1, e(k, j))))
                for j in range(1, 4) for k in range(j + 1, 4)]
    dyads = [(weight, flatten(value)) for weight, value in vectors]
    return matrix(16, lambda i, j: sum(weight * v[i] * v[j].conjugate()
                                       for weight, v in dyads))


def transport():
    frame, frame_scale, slope = physical_model(True)
    lift = kronecker(matrix(4, lambda i, j: frame[i][j].conjugate()), frame)
    lifted = scale(frame_scale, lift)
    assert multiply(adjoint(lifted), lifted) == identity(16)
    assert multiply(multiply(adjoint(lifted), slope), lifted) == scale(2, sector_operator())
    return frame, frame_scale, slope


def representer(projector):
    tau = projector[0][0]
    alpha, beta = X - 1 + 3 * tau, X - tau
    return matrix(4, lambda i, j: -projector[0][j] / alpha if i == 0 else
                  projector[i][j] / X + projector[i][0] * projector[0][j] / (X * beta))


def weighted_sq(value):
    return sum((X+2 if i == j == 0 else X-1 if min(i, j) == 0 else X)
               * abs_sq(value[i][j]) for i, j in product(range(4), repeat=2))


def check_completion(value, rank, projector, norm, delta):
    tau = projector[0][0]
    alpha, beta = X - 1 + 3 * tau, X - tau
    support_trace = (rank-1) / X + tau / alpha + (1-tau) / beta
    latitude = tau - Q(1, 4)
    gap = (3-rank) / X + 16 * (X-1) * latitude.square() / ((4*X-1)*alpha*beta)
    z = representer(projector)
    assert multiply(z, projector) == z
    assert weighted_sq(z) == support_trace == 2 - gap
    half_trace = (-value[0][0] + sum(value[j][j] for j in range(1, 4))) / 2
    error = add(value, scale(-half_trace, z))
    skew = add(value, scale(-1, transpose(value)))
    assert norm*delta == weighted_sq(error) + gap*abs_sq(half_trace) + frob_sq(skew)/4
    if (delta - SEAM).sign() <= 0:
        assert rank == 3 and (tau-Q(1, 8)).sign() == (Q(3, 8)-tau).sign() == 1
    return z


def check_scalars():
    assert D.square() == D + 8 and N == 33 + SQRT33
    assert 4 * X * CUTOFF == ONE and CUTOFF.sign() == 1
    assert (X - Q(3, 2)).sign() == (Q(8, 5) - X).sign() == 1
    assert 1 / Q(2) < 16 * Q(1, 2) / (Q(27, 5) * Q(5, 2))
    assert Q(27, 5)**2 / 12 < Q(5, 2)
    assert 1 / (4 * Q(8, 5)) > SEAM == Q(1, 8)**2 / 8
    assert Q(8, 7)**2 + Q(8, 9)**2 + Q(9, 16)**2 < 4
    assert 2 * Q(3, 4)**2 >= 1 and 2**2 * 2 <= 3**2
    assert Q(3, 5)*Q(8, 7)*Q(4, 5) < 1
    assert Q(4, 7)*(Q(2, 3)+3*Q(4, 5)) < 2
    assert Q(4, 9)*(Q(2, 3)+Q(4, 5)) < 1
    assert Q(1, 2)*Q(4, 5)/4 < 1
    assert sum(v*v for v in (1, 2, 1, 1)) < 3**2
    assert 2 * (7**2 * 2 + 3**2 * 4 + 6**2 * 2) == LOCAL < GLOBAL
    assert GLOBAL * SEAM == 2 and 4*GLOBAL == PHYSICAL

    # After clearing denominators the latitude identity has degree at most two in tau.
    assert 2 - 2/X == 1/K_LAT
    for tau in (Q(0), Q(1, 4), Q(1)):
        alpha, beta = X-1+3*tau, X-tau
        lhs = alpha*beta - K_LAT*(tau*beta+(1-tau)*alpha)
        assert lhs == 4*(X-1)*(tau-Q(1, 4))**2

    # The phase bound uses 2(1-v^2)-2(1-v) = 2v(1-v) for 0 <= v <= 1.
    # R450 bounds the real and imaginary parts for every real unit direction.
    assert (D-Q(10, 3)).sign() == (Q(7, 2)-D).sign() == 1
    assert (4+9)*(1+Q(9, 10))+8 > max(21, 12+Q(1, 4))
    assert 150*(1-Q(9, 10)**2) == Q(57, 2) < 63


def rotated(cosine, sine):
    plane = {(0, 0): cosine, (2, 2): cosine, (0, 2): sine, (2, 0): -sine}
    rotation = matrix(4, lambda i, j: plane.get((i, j), int(i == j)))
    return multiply(orbit(AXIS), rotation)


def quadratic_directions():
    """Return the ten nodes that determine a quadratic in three variables."""
    directions = [(0, 0, 0)]
    directions += [tuple(sign*int(i == j) for i in range(3))
                   for j, sign in product(range(3), (-1, 1))]
    directions += [tuple(int(i in pair) for i in range(3)) for pair in ((0, 1), (0, 2), (1, 2))]
    return directions


def check_family_identities():
    # The overlap and its claimed formulas are affine in (cosine, sine),
    # so the three affine nodes suffice even off the circle.
    directions = quadratic_directions()
    for cosine, sine in ((0, 0), (1, 0), (0, 1)):
        raw = rotated(cosine, sine)
        maximum = (4+D.square())*(1+cosine)+8
        for n1, n2, n3 in directions:
            overlap = inner(flatten(orbit((n1, n2, n3))), flatten(raw))
            real_gap = 3*(1+cosine)*(1-n1) + (D-3)*((D*cosine-3)*n2**2+(D-3)*n3**2)
            real = maximum - real_gap + (9-3*D)*(n1**2+n2**2+n3**2-1)
            imaginary = SQRT3 * sine * n2 * (1+D+(3-D)*n1)
            assert overlap == real + I*imaginary
    # The score identity becomes a polynomial of degree at most four after
    # a rational-circle substitution and multiplication by (1+t^2)^2.
    for t in (Q(-2), Q(-1), Q(0), Q(1, 2), Q(1)):
        cosine, sine = angle(t)
        expected = (1-cosine)*(D.square()+4*D+7+cosine)
        assert X*N - positive_score(rotated(cosine, sine)) == expected


def check_fixture(model, value):
    """Check a sector fixture and its physical transport before normalization."""
    frame, frame_scale, slope = model
    norm = frob_sq(value)
    assert norm.sign() == 1
    rank, projector = support(value)
    delta = X - positive_score(value) / norm
    check_completion(value, rank, projector, norm, delta)
    frame_adjoint = adjoint(frame)
    physical = scale(frame_scale, multiply(multiply(frame, value), frame_adjoint))
    physical_rank, physical_projector = support(physical)
    assert physical_rank == rank and frob_sq(physical) == norm
    assert physical_projector == scale(frame_scale, multiply(multiply(frame, projector), frame_adjoint))
    vec = flatten(physical)
    slope_vec = tuple(sum(a*b for a, b in zip(row, vec)) for row in slope)
    slope_coefficient = inner(vec, slope_vec)/norm
    # This coefficient identity verifies the excess for every real u.
    assert slope_coefficient == 4*(X-delta)
    return rank, projector, norm, delta, slope_coefficient


def check_test(model, value, expected_rank, expected_tau, delta, distance, label):
    rank, projector, _, actual_delta, slope_coefficient = check_fixture(model, value)
    assert rank == expected_rank and projector[0][0] == Exact.scalar(expected_tau)
    assert actual_delta == delta
    gaps = {}
    for name, u in (("zero", ZERO), ("tiny", CUTOFF/2**20), ("half_cutoff", CUTOFF/2),
                    ("cutoff", CUTOFF), ("twice_cutoff", 2*CUTOFF)):
        pairing = (1-u*slope_coefficient)/16
        floor = (1-4*u*X)/16
        excess = pairing - floor
        assert excess == u*delta/4
        assert excess.sign() >= 0
        if isinstance(distance, Exact):
            assert (PHYSICAL*excess-u*distance).sign() >= 0
        else:
            # The singlet distance is strictly below 2.
            assert (PHYSICAL*excess-2*u).sign() >= 0
        gaps[name] = excess.real_coordinates()
    return {"case": label, "rank": rank, "tau": str(expected_tau),
            "delta": delta.real_coordinates(),
            "distance_squared": distance.real_coordinates() if isinstance(distance, Exact) else distance,
            "excess": gaps}


def run():
    if not __debug__:
        raise SystemExit("Run without Python optimization so exact checks are enabled.")
    check_scalars()
    check_family_identities()
    model = transport()
    endpoint = orbit(AXIS)
    assert frob_sq(endpoint) == N and positive_score(endpoint) == X*N
    for direction in (AXIS, (Q(2, 7), Q(3, 7), Q(6, 7))):
        representative = orbit(direction)
        rank, projector = support(representative)
        assert rank == 3 and projector[0][0] == Exact.scalar(Q(1, 4))
        assert frob_sq(representative) == N and positive_score(representative) == X*N
        assert scale(4*K_LAT, representer(projector)) == representative

    results = []
    for t in (Q(0), Q(1, 2**16), Q(1, 100), Q(-1, 100), Q(1, 5)):
        cosine, sine = angle(t)
        assert cosine >= Q(9, 10) and cosine**2+sine**2 == 1
        raw = rotated(cosine, sine)
        value = scale(PHASE, raw)
        assert abs_sq(PHASE) == ONE and frob_sq(value) == N
        assert multiply(value, adjoint(value)) == multiply(endpoint, adjoint(endpoint))
        gram_change = multiply(adjoint(value), value)[0][0] - 4
        assert gram_change == (D.square()-4)*sine**2
        assert gram_change.nonzero() == (t != 0)
        tau = 1-Q(3, 4)*cosine**2
        kernel = (SQRT3*cosine/2, -I/2, SQRT3*sine/2, ZERO)
        assert inner(kernel, kernel) == ONE
        assert all(sum(a*b for a,b in zip(row, kernel)) == ZERO for row in value)
        delta = (1-cosine)*(D.square()+4*D+7+cosine)/N
        distance = 2*(4+D.square())*(1-cosine)/N
        maximum = (4+D.square())*(1+cosine)+8
        overlap = inner(flatten(endpoint), flatten(value))
        assert overlap == PHASE*maximum and maximum.sign() == 1
        assert distance == 2*(1-maximum/N)
        line_residual = 1 - abs_sq(overlap/N)
        assert (2*line_residual-distance).sign() >= 0
        difference = add(value, scale(-PHASE, endpoint))
        assert frob_sq(difference)/N == distance
        assert (LOCAL*delta-distance).sign() == int(t != 0)
        branch = "orbit" if t == 0 else "local" if abs(t) < Q(1, 5) else "coarse"
        assert (delta-SEAM).sign() == (1 if branch == "coarse" else -1)
        row = check_test(model, value, 3, tau, delta, distance, str(t))
        row.update(branch=branch, cosine=str(cosine), sine=str(sine),
                   closest_direction=[1, 0, 0], closest_phase=["3/5", "4/5"])
        results.append(row)

    skew = add(matrix_unit(2, 3), scale(-1, matrix_unit(3, 2)))
    assert transpose(skew) == scale(-1, skew) and frob_sq(skew) == Exact.scalar(2)
    assert inner(flatten(endpoint), flatten(skew)) == ZERO
    results.append(check_test(model, skew, 2, 0, X+1, Exact.scalar(2), "all_phase_and_direction_tie"))
    singlet = matrix_unit(0, 0)
    assert frob_sq(singlet) == ONE and (N-1).sign() == 1
    assert inner(flatten(endpoint), flatten(singlet)) == -ONE
    results.append(check_test(model, singlet, 1, 1, X+Q(3, 2),
                              "2-2/sqrt(33+sqrt(33))", "all_direction_tie_phase_minus_one"))
    assert ((1-4*X*CUTOFF)/16).sign() == 0
    assert ((1-4*X*(2*CUTOFF))/16).sign() == -1

    print(json.dumps({
        "status": "pass",
        "arithmetic": "Python standard library, exact Q(sqrt(33),sqrt(3),i)",
        "real_coordinate_basis": ["1", "sqrt(33)"],
        "transport_entries": 256,
        "family_overlap_coefficient_checks": 30,
        "family_score_polynomial_nodes": 5,
        "positive_choi_cutoff": CUTOFF.real_coordinates(),
        "positive_choi_floor": "(1-4*u*x)/16",
        "excess_identity": "u*delta/4",
        "constants": {"local_sector": LOCAL, "global_sector": GLOBAL, "physical": PHYSICAL},
        "cases": results,
    }, indent=2))


if __name__ == "__main__":
    run()
