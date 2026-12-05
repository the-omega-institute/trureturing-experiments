"""Certify the two possible native comparison slots for automatic angular chords."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, eye, expand, gcd, symbols


SCAN = run_path(str(Path(__file__).with_name("native-angular-bridge-address-scan.py")))
CERT = SCAN["CERT"]
S, Z = CERT["SQRT_6"], symbols("z")
I = eye(3)
GATES = dict(SCAN["gate_rotations"]())
N = CERT["N"]
D = (101 + 36 * S) / 194
H, K = GATES[1155], GATES[546]
P = K * H


def leading_candidates():
    automatic = [(h, k) for (h, first), (k, last) in product(GATES.items(), repeat=2)
                 if N.T * (last * first - I) == N.T * 0]
    inverse = [(h, k) for h, k in automatic if GATES[k] * GATES[h] == I]
    angular = [(h, k) for h, k in automatic
               if (h, k) not in inverse and GATES[h] * N == N]
    assert len(inverse) == 8 and set(angular) == {(1, 1), (30030, 30030)}
    mixed = set(automatic) - set(inverse) - set(angular)
    addresses = {tuple(rotation): code for code, rotation in GATES.items()}
    orbit = set()
    for turn in (I, P, P.T):
        first, last = turn * H * turn.T, turn * K * turn.T
        orbit.add((addresses[tuple(first)], addresses[tuple(last)]))
        orbit.add((addresses[tuple(last.T)], addresses[tuple(first.T)]))
    assert len(mixed) == 6 and mixed == orbit

    expected = {
        2: (Z**3 - D * Z**2 - D * Z + D, Z + 1),
        7: (Z**3 + D * Z**2 - D * Z - D, Z - 1),
        10: (Z - D, Z - 1),
        11: (Z + D, Z + 1),
    }
    candidates = {}
    for index, rotation in enumerate(CERT["tetrahedral_actions"]()):
        pencil = H - rotation - Z * (P - I)
        determinant = expand(pencil.det())
        if determinant:
            polynomial = Poly(determinant, Z).sqf_part()
            assert Poly(Z * (Z - 1) * (Z + 1), Z).rem(polynomial).is_zero
            continue
        crosses = [pencil.row(x).cross(pencil.row(y)).T for x, y in combinations(range(3), 2)]
        rank_drop = Poly(gcd([entry for cross in crosses for entry in cross]), Z).sqf_part()
        assert Poly(Z, Z).rem(rank_drop).is_zero
        seed = next(cross for cross in crosses if any(cross))
        divisor = Poly(gcd(list(seed)), Z)
        seed = seed.applyfunc(lambda x: Poly(x, Z).exquo(divisor).as_expr())
        assert (pencil * seed).applyfunc(expand) == Matrix.zeros(3, 1)
        a, c = (H - I) * seed, (P - H) * seed
        right = Poly(a.dot(CERT["G"] * c), Z, domain=SCAN["FIELD"]).monic()
        if index in expected:
            polynomial, boundary = expected[index]
            assert right == Poly(polynomial * boundary, Z, domain=SCAN["FIELD"]).monic()
            candidates[index] = seed, rotation
        else:
            assert right.degree() == 0
    assert candidates.keys() == expected.keys()
    return candidates


SCALE = 2**128


class Box:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo * SCALE // 1, SCALE)
        hi = lo if hi is None else hi
        self.hi = Q(-((-hi * SCALE) // 1), SCALE)

    def __add__(self, other):
        other = other if isinstance(other, Box) else Box(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = other if isinstance(other, Box) else Box(other)
        corners = [a * b for a, b in product((self.lo, self.hi), (other.lo, other.hi))]
        return Box(min(corners), max(corners))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = other if isinstance(other, Box) else Box(other)
        assert other.lo * other.hi > 0, (other.lo, other.hi)
        return self * Box(1 / other.hi, 1 / other.lo)

    def sqrt(self):
        assert self.lo >= 0
        lower = isqrt(self.lo * SCALE**2 // 1)
        upper = isqrt(self.hi * SCALE**2 // 1) + 1
        return Box(Q(lower, SCALE), Q(upper, SCALE))


SQRT_6 = Box(6).sqrt()
RATIO = (101 + 36 * SQRT_6) / 194
METRIC = (5 - 2 * SQRT_6) / 6


def cubic_root():
    # For negative z the polynomial at z=-x has a single sign change.
    # For z in [0,1], z^3+d(1-z-z^2)>0 for 0<d<1, using d=1 as
    # the lower bound when the parenthesis is negative.
    assert 0 < RATIO.lo <= RATIO.hi < 1
    lo, hi = Q(-1), Q(0)
    for _ in range(85):
        mid = (lo + hi) / 2
        value = mid**3 + RATIO * (1 - mid**2 - mid)
        if value.hi < 0:
            lo = mid
        else:
            assert value.lo > 0
            hi = mid
    return Box(lo, hi)


def point(polynomial, parameter):
    coefficients = Poly(polynomial, Z).all_coeffs()
    result = Box(0)
    for value in coefficients:
        result = parameter * result + Q(int(value.p), int(value.q))
    return result


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(a, value):
    return tuple(x * value for x in a)


def sub(a, b):
    return add(a, scale(b, -1))


def act(matrix, vector):
    return tuple(sum(int(matrix[i, j]) * vector[j] for j in range(3)) for i in range(3))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def angular(a, b):
    return dot(a, b) - sum(a) * sum(b) / 3


def metric(a, b):
    return METRIC * angular(a, b) + sum(a) * sum(b) / 6


def metric_push(a):
    return tuple(METRIC * x + (Q(1, 2) - METRIC) * sum(a) / 3 for x in a)


def cross(a, b):
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
                 for i in range(3))


def derivative(w, a, b):
    return ((SQRT_6 - 2) * sum(w) * angular(a, b)
            + (SQRT_6 - 1) * (sum(b) * angular(w, a) + sum(a) * angular(w, b))) / 9


def connection(a, b):
    return derivative(a, a, b) - derivative(b, a, a) / 2


def length(chord, correction, x, y):
    return (metric(chord, correction) + derivative(scale(add(x, y), Q(1, 2)), chord, chord) / 2
            ) / metric(chord, chord).sqrt()


def residual(seed, rotation, slot, first=H, last=K):
    product = last * first
    x, end, y = act(first, seed), act(product, seed), act(rotation, seed)
    a, c, p, q = sub(x, seed), sub(end, x), sub(y, seed), sub(end, y)
    normal = cross(metric_push(a), metric_push(c))
    meridian = scale((Box(1),) * 3, -Box(Q(2, 3)).sqrt())
    curvature = (Box(1) / (2 * METRIC).sqrt() - 1) * (Box(-2) / (SQRT_6 - 2))
    # The axial cubic Spin equation fixes the signed middle displacement.
    delta = scale(normal, (metric(a, a) - metric(c, c)) * curvature * metric(normal, meridian)
                  / (3 * metric(normal, normal)))
    middle = metric(delta, delta).sqrt()
    assert middle.lo > 0

    def corrections(seed1):
        x1 = act(first, seed1)
        end1 = act(last, add(x1, delta))
        y1 = act(rotation, seed1) if slot == "first" else act(rotation * product.T, end1)
        return sub(x1, seed1), sub(sub(end1, x1), delta), sub(y1, seed1), sub(end1, y1)

    def equations(seed1):
        a1, c1, p1, q1 = corrections(seed1)
        right = metric(p, q1) + metric(q, p1) + derivative(y, p, q)
        right += (connection(q, p) - connection(p, q)) / 2
        clock = dot(a, a1) + dot(c, c1) - dot(p, p1) - dot(q, q1)
        return right, clock

    assert seed[0].lo * seed[0].hi > 0
    r0, c0 = equations((Box(0),) * 3)
    r1, c1 = sub(equations((Box(0), Box(1), Box(0))), (r0, c0))
    r2, c2 = sub(equations((Box(0), Box(0), Box(1))), (r0, c0))
    det = r1 * c2 - r2 * c1
    seed1 = (Box(0), (r2 * c0 - r0 * c2) / det, (r0 * c1 - r1 * c0) / det)
    a1, c1, p1, q1 = corrections(seed1)
    outer = length(a, a1, seed, x) + length(c, c1, x, end)
    outer -= length(p, p1, seed, y) + length(q, q1, y, end)
    return outer + middle, -outer + middle


def main():
    negative = cubic_root()
    parameters = {2: negative, 7: -negative, 10: RATIO, 11: -RATIO}
    for index, (seed, rotation) in leading_candidates().items():
        enclosed_seed = tuple(point(coordinate, parameters[index]) for coordinate in seed)
        for slot in ("first", "last"):
            for sign, bound in zip((1, -1), residual(enclosed_seed, rotation, slot)):
                lo = Q(bound.lo * 1000 // 1, 1000)
                hi = Q(-((-bound.hi * 1000) // 1), 1000)
                assert lo * hi > 0
                print(index, slot, sign, lo, hi)


if __name__ == "__main__":
    main()
