#!/usr/bin/env python3
"""Arb replay of the two-clock positive-projector metric and finite 4-simplices."""
import argparse
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path
from types import ModuleType

from flint import acb, acb_mat, arb, arb_mat, ctx


SOURCE = 'c40e36226e4f2e0722976b8e8a91f5f5522f6d93'
SOURCE_NAME = 'ch39-magnetic-cubic-family-index.py'
SOURCE_SHA256 = 'e26e25bad2d7e82a3350b1bfe28685dd55c103bbad6f4102c60f533880ee8945'
PRECISION = 384
SIZE = 6


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pinned_model(path):
    data = path.read_bytes()
    require(sha256(data).hexdigest() == SOURCE_SHA256, 'pinned shell source SHA-256')
    model = ModuleType('pinned_cubic')
    exec(compile(data, str(path), 'exec'), model.__dict__)
    return model


def adjoint(matrix):
    return matrix.conjugate().transpose()


def hs(left, right):
    return sum((a.real * b.real + a.imag * b.imag
                for a, b in zip(left.entries(), right.entries())), arb(0))


def norm(matrix):
    return sum((a.real.abs_upper()**2 + a.imag.abs_upper()**2
                for a in matrix.entries()), arb(0)).sqrt().upper()


def squared_norm(vector):
    return sum(x**2 for x in vector)


def angle_factor(k, angles):
    return acb(0, sum(x * y for x, y in zip(k, angles))).exp()


def fourier_product(left, right):
    result = {}
    for (a, b), matrix in left.items():
        for (c, d), other in right.items():
            key = a+c, b+d
            result.setdefault(key, acb_mat(matrix.nrows(), other.ncols()))
            result[key] += matrix * other
    return result


def clock_coefficients(geometry):
    live, orbits, edges, degrees, _, _ = geometry
    indices = {x: i for i, x in enumerate(live)}
    sqrt3 = arb(3).sqrt()
    omega = acb(-arb(1)/2, sqrt3/2)
    basis = acb_mat(len(live), SIZE)
    for j, orbit in enumerate(orbits):
        for k, vertex in enumerate(orbit):
            basis[indices[vertex], j] = omega**(-k) / sqrt3
    matrices = {key: acb_mat(len(live), len(live))
                for key in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))}
    for x in live:
        i = indices[x]
        matrices[0, 0][i, i] = degrees[x]
    for (x, y), (u, v, a, b) in edges.items():
        if x in indices and y in indices:
            matrices[a, b][indices[x], indices[y]] = (
                -acb(u, sqrt3*v) / arb(u*u + 3*v*v).sqrt())
    return {k: adjoint(basis) * matrix * basis for k, matrix in matrices.items()}


def evaluate(coefficients, angles, derivative=None):
    result = acb_mat(SIZE, SIZE)
    for k, matrix in coefficients.items():
        factor = angle_factor(k, angles)
        if derivative is not None:
            factor *= acb(0, k[derivative])
        result += matrix * factor
    return result


def positive_projection(operator, derivatives=()):
    values, vectors = operator.eig(right=True, algorithm='rump')
    require(all(value.imag.contains(0) for value in values), 'real spectrum')
    eigenvalues = [value.real for value in values]
    require(all(not (a-b).contains(0) for j, a in enumerate(eigenvalues)
                for b in eigenvalues[:j]), 'separated eigenvalues')
    signs = [int(value > 0) for value in eigenvalues]
    require(sum(signs) == 3 and sum(value < 0 for value in eigenvalues) == 3,
            'three positive and three negative eigenvalues')
    inverse = vectors.inv()
    indicator = acb_mat(SIZE, SIZE)
    for i, sign in enumerate(signs):
        indicator[i, i] = sign
    projector = vectors * indicator * inverse
    differentials = []
    for derivative in derivatives:
        block = inverse * derivative * vectors
        for i in range(SIZE):
            for j in range(SIZE):
                if signs[i] == signs[j]:
                    block[i, j] = 0
                else:
                    block[i, j] *= (signs[i]-signs[j]) / (eigenvalues[i]-eigenvalues[j])
        differentials.append(vectors * block * inverse)
    return projector, differentials, eigenvalues


def gram(edges):
    return arb_mat([[hs(a, b) for b in edges] for a in edges])


def reachability_coefficients(a_coeff, common):
    u = acb_mat(SIZE, 1)
    u[common, 0] = 1
    left = {(0, 0): u}
    right = {k: (matrix-a_coeff[-k[0], -k[1]])*u for k, matrix in a_coeff.items()}
    for column in right.values():
        require(column[common, 0].contains(0), 'central diagonal is clock independent')
        column[common, 0] = 0
    result = {}
    for j in range(3):
        for side, coefficients in enumerate((left, right)):
            for k, column in coefficients.items():
                matrix = result.setdefault(k, acb_mat(SIZE, SIZE))
                for i in range(SIZE):
                    matrix[i, 2*j+side] = column[i, 0]
        if j < 2:
            left = fourier_product(a_coeff, left)
            right = fourier_product(a_coeff, right)
    return result


def curve_derivative_bound(order, derivatives, gap):
    # Coefficient of s^order in sum_{m=1}^order (sum_j L_j s^j/j!)^m / gap^m.
    polynomial = [arb(0)] + [derivatives[j-1] / (factorial(j)*gap)
                             for j in range(1, order+1)]
    power = [arb(1)] + [arb(0)]*order
    coefficient = arb(0)
    for _ in range(order):
        power = [sum((power[i-j]*polynomial[j] for j in range(1, i+1)), arb(0))
                 for i in range(order+1)]
        coefficient += power[order]
    return arb(SIZE).sqrt()*factorial(order)*coefficient/2


def box(value, decimal_exponent):
    scale = arb(10)**(-decimal_exponent)
    value *= scale
    return [int(value.lower().floor().unique_fmpz()),
            int(value.upper().ceil().unique_fmpz())]


def simplex(coefficients, angles, center, offsets, radius, m1, m2, curve_bound=None):
    require(all(squared_norm(offset) <= radius**2 for offset in offsets), 'offset in chart')
    edges = []
    for offset in offsets:
        operator = evaluate(coefficients, [a + b for a, b in zip(angles, offset)])
        projector, _, _ = positive_projection(operator)
        edges.append(projector-center)
    # Both changes of edge columns have determinant one.
    if curve_bound is None:
        edges[1] += edges[0]
        edges[3] += edges[2]
    else:
        edges = [sum(((-1)**(k-j)*comb(k, j)*edges[j-1] for j in range(1, k+1)),
                     acb_mat(SIZE, SIZE)) for k in range(1, 5)]
    determinant = gram(edges).det()
    require(determinant > 0, 'strictly positive finite Hilbert–Schmidt Gram determinant')
    volume = determinant.sqrt()/24
    tangent = m1*radius
    remainder = m2*radius**2/2
    upper = (6*tangent**2*remainder**2 + 4*tangent*remainder**3 + remainder**4)/24
    require(volume < upper, 'finite simplex obeys angular Taylor bound')
    if curve_bound is not None:
        require(volume < curve_bound, 'finite simplex obeys curve divided-difference bound')
    return {'volume': volume, 'taylor_upper': upper}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).with_name(SOURCE_NAME))
    args = parser.parse_args()
    ctx.prec = PRECISION
    model = pinned_model(args.source)
    geometry = model.shell()

    _, original = model.certify_zero(1, 2**50, [15914285720325187, 15914285720325188])
    denominator = 2**192
    ticks = model.rational_box(acb.zeta_zero(1).imag, denominator)
    zero_record, height = model.certify_zero(1, denominator, ticks)
    require(original.contains(height), 'refined first-zero bracket in pinned bracket')
    speeds = [model.clock_angle(d) - model.clock_angle(244) for d in model.CLOCK_CHORDS]
    # Use a local lift with angles in (0, 2*pi). The second angle wraps here.
    angles = [speeds[0]*height, speeds[1]*height]
    angles[1] -= 2*arb.pi()

    a_coeff = clock_coefficients(geometry)
    a_cube = fourier_product(fourier_product(a_coeff, a_coeff), a_coeff)
    # The pinned mirror identity makes B(phi) = A(-phi).
    d_coeff = {k: a_cube[k] - a_cube[-k[0], -k[1]] for k in a_cube if k != (0, 0)}
    a_anchor, b_anchor = model.character_matrices(geometry, height)
    require(evaluate(a_coeff, angles).overlaps(a_anchor), 'original A at first zero')
    require(evaluate(a_coeff, [-x for x in angles]).overlaps(b_anchor), 'original B at first zero')
    anchor = evaluate(d_coeff, angles)
    require(anchor.overlaps(a_anchor**3-b_anchor**3), 'original cubic at first zero')
    partials = [evaluate(d_coeff, angles, j) for j in range(2)]
    center, differentials, eigenvalues = positive_projection(anchor, partials)
    metric = gram(differentials)
    metric_det = metric.det()
    require(metric[0, 0] > 0 and metric_det > 0, 'positive definite angular metric')
    metric_lower = metric_det / (metric[0, 0]+metric[1, 1])

    global_bounds = [
        sum((norm(matrix) * arb(squared_norm(k)).sqrt()**order
             for k, matrix in d_coeff.items()), arb(0)).upper()
        for order in range(1, 5)
    ]
    chart_radius = arb(1)/2**20
    require(all(chart_radius < angle < 2*arb.pi()-chart_radius for angle in angles),
            'closed Euclidean ball in a single angular lift')
    first_at_center = sum((norm(matrix)**2 for matrix in partials), arb(0)).sqrt()
    local_first = (first_at_center + global_bounds[1]*chart_radius).upper()
    derivative_bounds = [local_first, *global_bounds[1:]]
    c_coeff = reachability_coefficients(a_coeff, geometry[4])
    c_anchor = evaluate(c_coeff, angles)
    inverse = c_anchor.inv()
    relative_c = {k: inverse*matrix for k, matrix in c_coeff.items() if k != (0, 0)}
    relative_first = sum((norm(evaluate(relative_c, angles, j))**2 for j in range(2)),
                         arb(0)).sqrt()
    relative_second = sum((norm(matrix)*squared_norm(k)
                           for k, matrix in relative_c.items()), arb(0))
    reachability_error = (relative_first*chart_radius
                          + relative_second*chart_radius**2/2).upper()
    require(reachability_error < 1, 'preconditioned reachability on entire angular chart')
    det_lower = c_anchor.det().abs_lower()*(1-reachability_error)**SIZE
    positive_values = sorted((value for value in eigenvalues if value > 0),
                             key=lambda value: value.lower())
    require(all(a < b for a, b in zip(positive_values, positive_values[1:])),
            'center positive spectrum in increasing order')
    perturbation = local_first*chart_radius
    gap = (det_lower / ((positive_values[1]+perturbation)
                       * (positive_values[2]+perturbation))).lower()
    require(gap > 0, 'positive gap on entire angular chart')
    m1 = (arb(SIZE).sqrt()*local_first/(2*gap)).upper()
    m2 = (arb(SIZE).sqrt()*(global_bounds[1]/(2*gap)
          + 2*local_first**2/(arb.pi()*gap**2))).upper()
    speed_norm = arb(squared_norm(speeds)).sqrt()
    curve_speed_sq = sum((speeds[i]*metric[i,j]*speeds[j]
                          for i in range(2) for j in range(2)), arb(0))
    require(curve_speed_sq > 0, 'positive shared-height metric at the first zero')
    curve_bounds = [curve_derivative_bound(k, derivative_bounds, gap)*speed_norm**k
                    for k in range(1, 5)]

    angular_rows = []
    curve_rows = []
    for denominator in (2**21, 2**22):
        step = arb(1)/denominator
        offsets = [(step, arb(0)), (-step, arb(0)), (arb(0), step), (arb(0), -step)]
        angular = simplex(d_coeff, angles, center, offsets, step, m1, m2)
        angular_rows.append({
            'step_denominator': denominator,
            'volume_ticks_1e_minus_50': box(angular['volume'], -50),
            'normalized_volume_ticks_1e_minus_20': box(angular['volume']/step**4, -20),
            'taylor_upper_ticks_1e_plus_13': box(angular['taylor_upper'], 13),
        })
        denominator *= 2
        step = arb(1)/denominator
        offsets = [tuple(j*step*x for x in speeds) for j in range(1, 5)]
        curve_radius = (4*step*speed_norm).upper()
        require(curve_radius <= chart_radius, 'whole height segment in chart')
        # For equally spaced knots 0,s,2s,3s,4s, Vandermonde = 288*s^10.
        bound = 288*step**10/24
        for k, derivative_bound in enumerate(curve_bounds, 1):
            bound *= derivative_bound/factorial(k)
        curve = simplex(d_coeff, angles, center, offsets, curve_radius, m1, m2, bound)
        curve_rows.append({
            'step_denominator': denominator,
            'volume_ticks_1e_minus_90': box(curve['volume'], -90),
            'normalized_volume_ticks_1e_minus_55': box(curve['volume']/step**4, -55),
            'divided_difference_upper_ticks_1e_plus_12': box(bound, 12),
        })

    result = {
        'model_commit': SOURCE,
        'model_source_sha256': SOURCE_SHA256,
        'precision_bits': PRECISION,
        'first_zero': zero_record,
        'angles_ticks_1e_minus_10': [box(angle, -10) for angle in angles],
        'clock_rate_ticks_1e_minus_10': [box(speed, -10) for speed in speeds],
        'spectrum_ticks_1e_minus_10': [box(value, -10) for value in
                                      sorted(eigenvalues, key=lambda value: value.lower())],
        'angular_metric_hs_ticks_1e_minus_10': [
            [box(metric[i, j], -10) for j in range(2)] for i in range(2)],
        'metric_det_ticks_1e_minus_10': box(metric_det, -10),
        'metric_lower_via_det_over_trace_ticks_1e_minus_10': box(metric_lower, -10),
        'height_metric_hs_ticks_1e_minus_10': box(curve_speed_sq, -10),
        'angular_chart_radius_denominator': 2**20,
        'chart_reachability_error_upper_ticks_1e_minus_10': box(reachability_error, -10),
        'chart_gap_ticks_1e_minus_10': box(gap, -10),
        'operator_directional_norm_upper_ticks_1e_minus_6': [
            box(value, -6) for value in derivative_bounds],
        'projector_directional_hs_norm_upper_ticks_1e_minus_4': [
            box(value, -4) for value in (m1, m2)],
        'height_derivative_hs_upper_ticks_1e_minus_4': [
            box(value, -4) for value in curve_bounds],
        'angular_simplices': angular_rows,
        'height_simplices': curve_rows,
    }
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == '__main__':
    main()
