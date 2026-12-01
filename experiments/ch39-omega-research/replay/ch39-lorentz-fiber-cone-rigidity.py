"""Check the cone-slope identities against exact coordinate curvature."""

import json
from dataclasses import dataclass
from fractions import Fraction
from itertools import product


BASE = range(2)
FIBER = range(2, 4)
Q = Fraction


@dataclass(frozen=True)
class Jet:
    """A scalar's value, gradient and symmetric Hessian in base coordinates."""

    value: Fraction
    dx: Fraction = Q(0)
    dy: Fraction = Q(0)
    dxx: Fraction = Q(0)
    dxy: Fraction = Q(0)
    dyy: Fraction = Q(0)

    def gradient(self):
        return (self.dx, self.dy)

    def second(self):
        return ((self.dxx, self.dxy), (self.dxy, self.dyy))

    def __add__(self, other):
        return Jet(self.value + other.value, self.dx + other.dx, self.dy + other.dy,
                   self.dxx + other.dxx, self.dxy + other.dxy, self.dyy + other.dyy)

    def scale(self, factor):
        return Jet(self.value * factor, self.dx * factor, self.dy * factor,
                   self.dxx * factor, self.dxy * factor, self.dyy * factor)

    def __mul__(self, other):
        return Jet(
            self.value * other.value,
            self.dx * other.value + self.value * other.dx,
            self.dy * other.value + self.value * other.dy,
            self.dxx * other.value + 2 * self.dx * other.dx + self.value * other.dxx,
            self.dxy * other.value + self.dx * other.dy + self.dy * other.dx + self.value * other.dxy,
            self.dyy * other.value + 2 * self.dy * other.dy + self.value * other.dyy,
        )

    def reciprocal(self):
        slope = -self.value**-2
        second = 2 * self.value**-3
        return Jet(
            1 / self.value, slope * self.dx, slope * self.dy,
            slope * self.dxx + second * self.dx**2,
            slope * self.dxy + second * self.dx * self.dy,
            slope * self.dyy + second * self.dy**2,
        )


ZERO = Jet(Q(0))
ONE = Jet(Q(1))
FLAT = ((ONE, ZERO), (ZERO, ONE))


def inverse(matrix):
    indices = range(len(matrix))
    rows = [list(row) + [Q(i == j) for j in indices] for i, row in enumerate(matrix)]
    for i in indices:
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [entry / rows[i][i] for entry in rows[i]]
        for j in indices:
            if j != i:
                rows[j] = [entry - rows[j][i] * basis for entry, basis in zip(rows[j], rows[i])]
    return tuple(tuple(row[len(rows):]) for row in rows)


def coordinate_geometry(metric):
    """Compute Christoffels and Ricci from dense metric jets in a coordinate frame."""
    indices = range(len(metric))
    values = tuple(tuple(Q(entry.value) for entry in row) for row in metric)
    g_inv = inverse(values)
    gradient = [[entry.gradient() for entry in row] for row in metric]
    second = [[entry.second() for entry in row] for row in metric]

    def first(a, i, j):
        return gradient[i][j][a] if a in BASE else Q(0)

    def second_derivative(a, b, i, j):
        return second[i][j][a][b] if a in BASE and b in BASE else Q(0)

    lowered = {
        (l, j, k): (first(j, l, k) + first(k, l, j) - first(l, j, k)) / Q(2)
        for l, j, k in product(indices, repeat=3)
    }
    gamma = {
        (i, j, k): sum(g_inv[i][l] * lowered[l, j, k] for l in indices)
        for i, j, k in product(indices, repeat=3)
    }
    derivative = {}
    for a, i, j, k in product(indices, repeat=4):
        # Differentiate g_{li} Gamma^i_{jk} before raising l again.
        derivative[a, i, j, k] = sum(
            g_inv[i][l] * (
                (second_derivative(a, j, l, k) + second_derivative(a, k, l, j)
                 - second_derivative(a, l, j, k)) / Q(2)
                - sum(first(a, l, m) * gamma[m, j, k] for m in indices)
            ) for l in indices
        )

    ricci = tuple(
        tuple(
            sum(derivative[i, i, j, k] - derivative[k, i, j, i] for i in indices)
            + sum(gamma[i, i, l] * gamma[l, j, k] - gamma[i, k, l] * gamma[l, j, i]
                  for i, l in product(indices, repeat=2))
            for k in indices
        )
        for j in indices
    )
    assert all(ricci[i][j] == ricci[j][i] for i, j in product(indices, repeat=2))
    return g_inv, gamma, ricci


def block_metric(base, fiber):
    return (
        (*base[0], ZERO, ZERO), (*base[1], ZERO, ZERO),
        (ZERO, ZERO, *fiber[0]), (ZERO, ZERO, *fiber[1]),
    )


def fiber_metric(scale, plus, minus):
    cross = (scale * (plus + minus)).scale(Q(-1, 2))
    return (((scale * plus) * minus, cross), (cross, scale))


def contract(matrix, left, right):
    return sum(matrix[i][j] * left[i] * right[j] for i, j in product(range(len(matrix)), repeat=2))


def hessian(scalar, gamma, i, j):
    return scalar.second()[i][j] - sum(gamma[k, i, j] * scalar.gradient()[k] for k in BASE)


def laplacian(scalar, h_inv, gamma):
    return sum(h_inv[i][j] * hessian(scalar, gamma, i, j) for i, j in product(BASE, repeat=2))


def vertical_null_values(ricci, plus, minus):
    return tuple(contract(ricci, (0, 0, 1, slope), (0, 0, 1, slope)) for slope in (plus, minus))


def check_slopes(base, scale, plus, minus):
    fiber = fiber_metric(scale, plus, minus)
    metric = block_metric(base, fiber)
    values = tuple(tuple(entry.value for entry in row) for row in metric)
    _, _, ricci = coordinate_geometry(metric)
    h_inv, base_gamma, _ = coordinate_geometry(base)
    fiber_inv = inverse(tuple(tuple(Q(entry.value) for entry in row) for row in fiber))
    assert scale.value > 0 and plus.value > minus.value
    assert all(ricci[i][a] == 0 for i, a in product(BASE, FIBER))

    gap = plus.value - minus.value
    slope_sum = (plus + minus).gradient()
    log_rho = tuple(
        ds / scale.value + (dp - dm) / gap
        for ds, dp, dm in zip(scale.gradient(), plus.gradient(), minus.gradient())
    )
    for a, b in product(BASE, repeat=2):
        entry = fiber[a][b]
        quadratic = sum(
            h_inv[i][j] * fiber[a][c].gradient()[i] * fiber_inv[c][d] * fiber[d][b].gradient()[j]
            for i, j, c, d in product(BASE, repeat=4)
        )
        assert 2 * ricci[a + 2][b + 2] == (
            -laplacian(entry, h_inv, base_gamma) - contract(h_inv, log_rho, entry.gradient()) + quadratic
        )

    parts = []
    for slope, signed_gap in ((plus, gap), (minus, -gap)):
        null = (0, 0, 1, slope.value)
        assert contract(values, null, null) == 0
        second_order = laplacian(slope, h_inv, base_gamma)
        scale_drift = contract(h_inv, scale.gradient(), slope.gradient()) / scale.value
        cone_drift = -contract(h_inv, slope_sum, slope.gradient()) / signed_gap
        assert contract(ricci, null, null) == scale.value * signed_gap / Q(2) * (
            second_order + scale_drift + cone_drift
        )
        parts.append((second_order, scale_drift, cone_drift))
    return ricci, parts


def check_conformal(base):
    warp = Jet(Q(5, 4), Q(2, 3), Q(-1, 4), Q(1, 2), Q(3, 5), Q(-4, 7))
    reciprocal = warp.reciprocal()
    scale = warp * warp
    plus, minus = Jet(Q(3, 2)), Jet(Q(-1, 2))
    ricci, _ = check_slopes(base, scale, plus, minus)
    assert vertical_null_values(ricci, plus.value, minus.value) == (0, 0)

    optical = tuple(tuple((entry * reciprocal) * reciprocal for entry in row) for row in base)
    _, optical_gamma, optical_ricci = coordinate_geometry(optical)
    h_inv, base_gamma, base_ricci = coordinate_geometry(base)
    # T = partial_t + partial_z/2 is unit timelike for the constant G0.
    constant_fiber = tuple(tuple(entry.value for entry in row) for row in fiber_metric(ONE, plus, minus))
    assert contract(constant_fiber, (1, Q(1, 2)), (1, Q(1, 2))) == -1
    time_contraction = contract(ricci, (0, 0, 1, Q(1, 2)), (0, 0, 1, Q(1, 2)))
    fiber_factor = (laplacian(warp, h_inv, base_gamma) / warp.value
                    + contract(h_inv, warp.gradient(), warp.gradient()) / scale.value)
    assert time_contraction == scale.value * fiber_factor
    projected = tuple(
        tuple(ricci[i][j] + optical[i][j].value * time_contraction for j in BASE)
        for i in BASE
    )
    for i, j in product(BASE, repeat=2):
        assert projected[i][j] == (
            base_ricci[i][j] - 2 * hessian(warp, base_gamma, i, j) / warp.value
            + base[i][j].value * fiber_factor
        )
        assert projected[i][j] == optical_ricci[i][j] + 2 * hessian(reciprocal, optical_gamma, i, j) / reciprocal.value
    assert projected[0][0] < 0
    return projected


def check_twist(sine, cosine):
    # g = dx^2 + dy^2 - dt^2 + (dz - cos(x) dy - m(x) dt)^2.
    epsilon = Q(1, 32)
    shift = Jet(epsilon * sine**4, 4 * epsilon * sine**3 * cosine, Q(0),
                epsilon * (12 * sine**2 * cosine**2 - 4 * sine**4))
    connection = Jet(-cosine, sine, Q(0), cosine)
    mixed_base_fiber = (shift * connection).scale(-1)
    metric = (
        (ONE, ZERO, ZERO, ZERO),
        (ZERO, ONE + connection * connection, mixed_base_fiber, connection),
        (ZERO, mixed_base_fiber, shift * shift + ONE.scale(-1), shift.scale(-1)),
        (ZERO, connection, shift.scale(-1), ONE),
    )
    _, _, ricci = coordinate_geometry(metric)
    slopes = (shift.value + 1, shift.value - 1)
    measured = vertical_null_values(ricci, *slopes)
    expected = tuple(sign * shift.dxx - shift.dx**2 + sine**2 / 2 for sign in (1, -1))
    assert measured == expected
    assert all(value >= Q(7, 64) * sine**2 for value in measured)
    return measured


def verify():
    # Neither block is in normal coordinates. Both slopes and H have nonzero gradients.
    cross = Jet(Q(1, 3), Q(2, 5), Q(-3, 7), Q(2, 9), Q(5, 8), Q(1, 4))
    base = ((Jet(Q(2), Q(1, 2), Q(-2, 3), Q(3, 5), Q(1, 7), Q(2, 9)), cross),
            (cross, Jet(Q(4, 3), Q(-5, 7), Q(1, 6), Q(3, 8), Q(-4, 5), Q(4, 9))))
    scale = Jet(Q(5, 4), Q(3, 7), Q(-2, 5), Q(1, 6), Q(3, 8), Q(-4, 9))
    plus = Jet(Q(3, 2), Q(4, 5), Q(-1, 4), Q(7, 9), Q(-3, 8), Q(1, 5))
    minus = Jet(Q(-1, 3), Q(-2, 7), Q(3, 5), Q(-4, 9), Q(2, 7), Q(5, 6))
    ricci, parts = check_slopes(base, scale, plus, minus)
    assert all(value != 0 for branch in parts for value in branch)
    generic_values = vertical_null_values(ricci, plus.value, minus.value)

    ricci, _ = check_slopes(FLAT, ONE, Jet(Q(1), dxx=Q(2)), Jet(Q(-1), dxx=Q(2)))
    sign_values = vertical_null_values(ricci, 1, -1)
    assert sign_values == (2, -2)

    # A constant upper slope gives zero even with a moving lower slope and nonconstant H.
    ricci, _ = check_slopes(base, scale, Jet(plus.value), minus)
    stationary_values = vertical_null_values(ricci, plus.value, minus.value)
    assert stationary_values[0] == 0 and stationary_values[1] != 0

    # a=2+x+y^2, b=3+2y+x^2 with the two diagonal warps -a^2 and b^2.
    a = Jet(Q(2), dx=Q(1), dyy=Q(2))
    b = Jet(Q(3), dy=Q(2), dxx=Q(2))
    ratio = a * b.reciprocal()
    ricci, _ = check_slopes(FLAT, b * b, ratio, ratio.scale(-1))
    diagonal_values = vertical_null_values(ricci, ratio.value, -ratio.value)
    assert diagonal_values == (Q(4, 3), Q(4, 3))

    projected = check_conformal(base)

    # Rotating G=[[-cos(x), sin(x)], [sin(x), cos(x)]] at three rational trigonometric pairs.
    for sine, cosine in ((Q(0), Q(1)), (Q(0), Q(-1)), (Q(3, 5), Q(4, 5))):
        c = Jet(cosine, -sine, dxx=-cosine)
        s = Jet(sine, cosine, dxx=-sine)
        _, _, ricci = coordinate_geometry(block_metric(FLAT, ((c.scale(-1), s), (s, c))))
        assert all(ricci[a][b] == 0 for a, b in product(FIBER, repeat=2))
        assert (ricci[0][0], ricci[0][1], ricci[1][1]) == (Q(1, 2), 0, 0)

    # The flat-holonomy example with G=diag(-exp(2x), 1) at x=0.
    _, _, ricci = coordinate_geometry(block_metric(FLAT, ((Jet(Q(-1), Q(-2), dxx=Q(-4)), ZERO), (ZERO, ONE))))
    holonomy_values = vertical_null_values(ricci, 1, -1)
    assert holonomy_values == (1, 1)

    twist_values = [check_twist(s, c) for s, c in ((Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(1), Q(0)))]
    assert twist_values[-1] == (Q(3, 8), Q(5, 8))
    return {
        "general_block_null_ricci": list(map(str, generic_values)),
        "general_slope_laplacian_scale_drift_cone_drift": [list(map(str, branch)) for branch in parts],
        "second_derivative_signs": list(map(str, sign_values)),
        "one_constant_slope": list(map(str, stationary_values)),
        "two_distinct_diagonal_warps": list(map(str, diagonal_values)),
        "conformal_mixed_null_tensor": [list(map(str, row)) for row in projected],
        "rotating_fiber_zero_ricci_jets": 3,
        "flat_holonomy_null_ricci_at_x_zero": list(map(str, holonomy_values)),
        "twisted_metrics_null_ricci": [list(map(str, pair)) for pair in twist_values],
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, sort_keys=True))
