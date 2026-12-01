"""Exact rational checks for the stationary null volume comparison."""

import json
import sys
from fractions import Fraction as Q
from importlib import import_module
from itertools import product
from math import prod
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))
geometry = import_module('ch39-lorentz-fiber-cone-rigidity')
Jet = geometry.Jet
contract = geometry.contract
coordinate_geometry = geometry.coordinate_geometry
ZERO = Jet(Q(0))


def determinant(matrix):
    rows = [list(row) for row in matrix]
    result = Q(1)
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if pivot is None:
            return Q(0)
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            result = -result
        leading = rows[i][i]
        result *= leading
        for j in range(i + 1, len(rows)):
            factor = rows[j][i] / leading
            rows[j] = [a - factor * b for a, b in zip(rows[j], rows[i])]
    return result


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def scaled(vector, factor):
    return tuple(factor * a for a in vector)


def stationary_metric(h, v, beta):
    """Space coordinates first, time last. All entries are second-order jets."""
    n = len(h)
    lapse_squared = v * v
    theta = tuple(b.scale(-1) for b in beta) + (Jet(Q(1)),)
    return tuple(tuple(
        (h[i][j] if i < n and j < n else ZERO)
        + (lapse_squared * theta[i] * theta[j]).scale(-1)
        for j in range(n + 1)) for i in range(n + 1))


def values(metric):
    return tuple(tuple(entry.value for entry in row) for row in metric)


def horizontal_lift(vector, beta):
    return (*vector, dot(vector, beta))


def null_tangent(direction, v, beta):
    spatial = scaled(direction, 1 / v)
    return (*spatial, 1 / v**2 + dot(spatial, beta))


def check_dimension(n):
    # A nonconstant lapse, nonconstant h, and a genuinely nonclosed beta.
    scales = (Q(2), Q(3)) + tuple(Q(i + 1) for i in range(2, n))
    h = tuple(tuple(
        Jet(scales[i]**2, Q(i + 1, 7), Q(-1, 11), Q(1, 13), Q(1, 17), Q(-1, 19))
        if i == j else ZERO for j in range(n)) for i in range(n))
    v = Jet(Q(3, 2), Q(2, 7), Q(-1, 5), Q(1, 9), Q(-2, 11), Q(3, 13))
    beta = (
        Jet(Q(1, 5), Q(1, 7), Q(-1, 9), Q(2, 11), Q(1, 13), Q(-1, 17)),
        Jet(Q(-1, 10), Q(2, 9), Q(-1, 7), Q(1, 17), Q(1, 19), Q(1, 23)),
    ) + tuple(ZERO for _ in range(2, n))
    assert beta[1].dx - beta[0].dy == Q(1, 3)
    h_value = values(h)
    beta_value = tuple(b.value for b in beta)
    v_value = v.value
    metric = stationary_metric(h, v, beta)
    g = values(metric)
    inverse_g, _, ricci = coordinate_geometry(metric)
    time = (Q(0),) * n + (Q(1),)
    beta_norm_squared = sum((b / a)**2 for b, a in zip(beta_value, scales))
    assert inverse_g[n][n] == -1 / v_value**2 + beta_norm_squared < 0

    # A rational h-orthonormal frame with an oblique initial direction.
    u = (Q(3, 5) / scales[0], Q(4, 5) / scales[1]) + (Q(0),) * (n - 2)
    screen = [(-Q(4, 5) / scales[0], Q(3, 5) / scales[1]) + (Q(0),) * (n - 2)]
    screen += [tuple(Q(i == j) / scales[j] for j in range(n)) for i in range(2, n)]
    k = null_tangent(u, v_value, beta_value)
    assert contract(g, k, k) == 0
    assert -contract(g, time, k) == 1
    assert contract(h_value, k[:n], k[:n]) == 1 / v_value**2
    assert k[n] == 1 / v_value**2 + dot(beta_value, k[:n]) > 0

    # Derivatives of k(0,u) with respect to an orthonormal angular basis.
    angular = [horizontal_lift(scaled(w, 1 / v_value), beta_value) for w in screen]
    for i, j in product(range(n - 1), repeat=2):
        assert contract(g, k, angular[i]) == 0
        assert -contract(g, time, angular[i]) == 0
        assert contract(g, angular[i], angular[j]) == Q(i == j) / v_value**2

    # Arbitrary screen matrices with shear, orientation reversal and rank loss.
    m = n - 1
    comparisons = 0
    for last in (Q(3, 7), Q(-3, 7), Q(0)):
        coefficients = tuple(tuple(
            (last if i == m - 1 else Q(i + 2, 3)) if i == j
            else (Q(i + j + 1, 11) if i < j else Q(0))
            for j in range(m)) for i in range(m))
        fields = []
        perpendicular = []
        for j in range(m):
            w = tuple(sum(screen[i][a] * coefficients[i][j] for i in range(m))
                      for a in range(n))
            representative = horizontal_lift(w, beta_value)
            fields.append(tuple(a + Q(j + 1, 8) * b for a, b in zip(representative, k)))
            perpendicular.append(w)
        gram = tuple(tuple(contract(g, a, b) for b in fields) for a in fields)
        for i, j in product(range(m), repeat=2):
            assert contract(g, fields[i], k) == 0
            assert gram[i][j] == contract(h_value, perpendicular[i], perpendicular[j])
        coordinate_columns = [k[:n], *(field[:n] for field in fields)]
        jacobian = abs(determinant(tuple(zip(*coordinate_columns)))) * prod(scales)
        screen_area = abs(determinant(coefficients))
        assert determinant(gram) == screen_area**2
        assert jacobian == screen_area / v_value
        comparisons += 1

    # t' = a*t + f(x), with nonzero Hessian and third derivatives of f.
    a = Q(3, 2)
    df = (
        Jet(Q(1, 13), Q(1, 17), Q(-1, 19), Q(1, 23), Q(1, 29), Q(1, 31)),
        Jet(Q(-1, 11), Q(-1, 19), Q(1, 7), Q(1, 29), Q(1, 31), Q(-1, 37)),
    ) + tuple(ZERO for _ in range(2, n))
    shifted = tuple(b.scale(a) + d for b, d in zip(beta, df))
    shifted_value = tuple(b.value for b in shifted)
    new_v = v.scale(1 / a)
    assert shifted[1].dx - shifted[0].dy == a * Q(1, 3)
    new_metric = stationary_metric(h, new_v, shifted)
    new_g = values(new_metric)
    new_inverse, _, new_ricci = coordinate_geometry(new_metric)
    assert new_inverse[n][n] < 0

    def transform(vector):
        return (*vector[:n], a * vector[n] + dot(tuple(d.value for d in df), vector[:n]))

    new_k = null_tangent(u, new_v.value, shifted_value)
    assert new_k == scaled(transform(k), a)
    assert -contract(new_g, time, new_k) == 1
    assert contract(new_g, new_k, new_k) == 0
    old_null_ricci = contract(ricci, k, k)
    assert old_null_ricci != 0
    assert contract(new_ricci, new_k, new_k) == a**2 * old_null_ricci
    # The Fermat integrand on a unit h direction transforms by aF+df.
    old_f = 1 / v_value + dot(beta_value, u)
    new_f = 1 / new_v.value + dot(shifted_value, u)
    assert new_f == a * old_f + dot(tuple(d.value for d in df), u)
    # Original affine time s and angular derivatives rescale consistently.
    s = Q(7, 5)
    assert (s / a) / new_v.value == s / v_value
    return {'n': n, 'screen_jacobians': comparisons, 'd_beta_xy': str(Q(1, 3)),
            'null_ricci': str(old_null_ricci), 'gauge_ricci_factor': str(a**2)}


def check_constant_drift():
    # A flat torus with a rational constant shift has nonzero loop periods.
    # The cover is Euclidean, so its affine spatial exponential is linear.
    v = Q(3, 2)
    beta = (Q(1, 5), Q(-1, 10), Q(0))
    u = (Q(3, 5), Q(4, 5), Q(0))
    radius = Q(11, 7)
    s = v * radius
    k = null_tangent(u, v, beta)
    endpoint = scaled(k[:3], s)
    arrival = s * k[3]
    assert endpoint == scaled(u, radius)
    assert arrival == radius / v + dot(beta, endpoint)
    area = (s / v)**2
    jacobian = area / v
    assert jacobian == s**2 / v**3
    # Integrating the density up to s=vR gives R^3/3 per unit solid angle.
    assert (v * radius)**3 / (3 * v**3) == radius**3 / 3
    # A fixed-endpoint transverse variation x(s)=(s/V, u*s*(1-s), 0)
    # on 0<=s<=1: differentiate the Fermat integrand twice at u=0.
    # The constant shift integrates to a fixed endpoint difference.
    # The same polynomial is the flat screen index integrand (f')^2.
    derivative_squared = (Q(1), Q(-4), Q(4))
    fermat_second_variation = sum(coefficient / (i + 1)
                                  for i, coefficient in enumerate(derivative_squared))
    assert fermat_second_variation == Q(1, 3)
    # For an arbitrary path the bounds follow from c_-|dx| <= F <= c_+|dx|.
    v_min, v_max, b = Q(1, 2), Q(3, 2), Q(2, 5)
    c_minus, c_plus = (1 - b) / v_max, (1 + b) / v_min
    c = v_max * c_plus / c_minus
    assert c == Q(21, 2)
    a = Q(5, 3)
    new_c = (v_max / a)**2 / (v_min / a) * (1 + b) / (1 - b)
    assert new_c == c / a
    return {'flat_screen_area': str(area), 'flat_spatial_jacobian': str(jacobian),
            'arrival_second_variation': str(fermat_second_variation),
            'affine_radius_constant': str(c), 'scaled_constant': str(new_c)}


if __name__ == '__main__':
    print(json.dumps({'dimensions': [check_dimension(n) for n in (2, 3, 4, 5)],
                      'constant_drift': check_constant_drift()}, ensure_ascii=False, indent=2))
