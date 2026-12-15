#!/usr/bin/env python3
"""Independently check the R649 finite Gram channel with exact rationals."""

import argparse
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import comb, lcm, prod
from pathlib import Path
import sys

K = 37
SECTORS = tuple(range(37, 18, -2))
RETENTION = Q(4118, 4165)
SLOPES = (Q(21, 50), Q(1), Q(50, 21))
AXES = ((12, 5), (1, 1), (5, 12))
FALLBACK = (Q(1, 2),) * 3
CHOICES = tuple(product(range(4), repeat=3))
SIGNS = tuple(product((-1, 1), repeat=6))
CERTIFICATE_SHA = 'e5fb315f595f8bff82dd93d081a92b9e7f3a7243f71f04fe5f436214342bb324'


def inner(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def spectrum(slope, axis):
    a = 1 / (1 + slope**2)
    b = a * RETENTION * slope
    d = a * slope**2
    x, y = axis
    perp = (-y, x)
    assert inner((a*x + b*y, b*x + d*y), perp) == 0
    p = inner((a*x + b*y, b*x + d*y), axis) / (x*x + y*y)
    q = 1 - p
    assert 0 < q < p < 1
    squared = (a*a + b*b, b*(a+d), b*b + d*d)
    target = tuple(entry / (squared[0] + squared[2]) for entry in squared)
    return p, q, target, q*q / (p*p + q*q)


def tensor_polynomial(size, excitations, axis):
    # A coefficient is the sum of the amplitudes of all words at one weight.
    # Thus the inner product of coefficient vectors uses 1 / binom(size, j).
    x, y = axis
    polynomial = [1]
    factors = [(x, y)] * (size - excitations) + [(-y, x)] * excitations
    for constant, linear in factors:
        polynomial = [constant*a + linear*b for a, b in zip(
            polynomial + [0], [0] + polynomial, strict=True,
        )]
    # Each choice of excitation positions contributes the same polynomial.
    return tuple(comb(size, excitations) * coefficient for coefficient in polynomial)


def sector_basis(size):
    metric = tuple(Q(1, comb(size, j)) for j in range(size + 1))
    basis = tuple(tensor_polynomial(size, h, axis) for axis in AXES for h in (0, 1))
    dual = tuple(tuple(c * m for c, m in zip(vector, metric, strict=True)) for vector in basis)
    gram = tuple(tuple(inner(left, right) for right in basis) for left in dual)
    return metric, basis, dual, gram


def principal_minors(matrix):
    """Bareiss elimination on an integer multiple of the whole matrix."""
    common = lcm(*(value.denominator for row in matrix for value in row))
    rows = [[int(value * common) for value in row] for row in matrix]
    previous = 1
    minors = []
    for j in range(len(rows)):
        diagonal = rows[j][j]
        minors.append(Q(diagonal, common**(j + 1)))
        if diagonal <= 0:
            break  # Sylvester's criterion already fails.
        for i in range(j + 1, len(rows)):
            for h in range(j + 1, len(rows)):
                numerator = diagonal * rows[i][h] - rows[i][j] * rows[j][h]
                quotient, remainder = divmod(numerator, previous)
                assert remainder == 0
                rows[i][h] = quotient
        previous = diagonal
    return tuple(minors)


def inverse(matrix):
    rank = len(matrix)
    rows = [list(row) + [Q(i == j) for j in range(rank)] for i, row in enumerate(matrix)]
    for j in range(rank):
        pivot = rows[j][j]
        assert pivot > 0  # Gram matrices here are positive definite.
        pivot_row = [value / pivot for value in rows[j]]
        rows[j] = pivot_row
        for i in range(rank):
            if i != j:
                multiple = rows[i][j]
                rows[i] = [a - multiple*b for a, b in zip(rows[i], pivot_row, strict=True)]
    return tuple(tuple(row[rank:]) for row in rows)


def projected_ensembles(cases):
    """Project the spectral lines and accumulate their coefficient outer products."""
    totals = [[[Q(0) for _ in range(6)] for _ in range(6)] for _ in AXES]
    remainder = [Q(0) for _ in AXES]
    all_trace = [Q(0) for _ in AXES]
    weight_counts = [0] * (K + 1)
    dimensions = 0
    projections = 0
    grams = {}
    multiplicity_previous = 0
    for ell, size in enumerate(range(K, 0, -2)):
        multiplicity = comb(K, ell) - multiplicity_previous
        multiplicity_previous = comb(K, ell)
        assert multiplicity > 0
        dimensions += (size + 1) * multiplicity
        if size in SECTORS:
            metric, basis, dual, gram = sector_basis(size)
            gram_inverse = inverse(gram)
            grams[size] = gram
        for h in range(size + 1):
            weight = ell + h
            weight_counts[weight] += multiplicity
            for label, (axis, (p, q, _, _)) in enumerate(zip(AXES, cases, strict=True)):
                mass = multiplicity * p**(K - weight) * q**weight
                all_trace[label] += mass
                if size not in SECTORS:
                    remainder[label] += mass
                    continue
                vector = tensor_polynomial(size, h, axis)
                overlaps = tuple(inner(left, vector) for left in dual)
                coeff = tuple(inner(row, overlaps) for row in gram_inverse)
                residual = [v - inner(row, coeff) for v, row in zip(
                    vector, zip(*basis, strict=True), strict=True,
                )]
                assert all(inner(row, residual) == 0 for row in dual)
                norm = inner(vector, (m*v for m, v in zip(metric, vector, strict=True)))
                outside = sum(m*v*v for m, v in zip(metric, residual, strict=True))
                assert norm == comb(size, h) * inner(axis, axis)**size and outside >= 0
                assert norm == inner(coeff, overlaps) + outside
                if h < 2:
                    assert outside == 0 and coeff[2*label + h] == 1 and sum(map(abs, coeff)) == 1
                remainder[label] += mass * outside / norm
                for i in range(6):
                    for j in range(6):
                        totals[label][i][j] += mass * coeff[i] * coeff[j] * gram[i][j] / norm
                projections += 1
    assert dimensions == 2**K and weight_counts == [comb(K, n) for n in range(K + 1)]
    assert all_trace == [1, 1, 1]
    assert all(sum(map(sum, state)) + residual == 1 for state, residual in zip(totals, remainder, strict=True))
    return grams, totals, remainder, projections, dimensions


def rotation(q, choice):
    t = q * (-1, 1, -3, 3)[choice] / 4
    return (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)


def channel_directions(cases, choice):
    directions = []
    for (x, y), (_, q, _, _), local_choice in zip(AXES, cases, choice, strict=True):
        c, s = rotation(q, local_choice)
        directions.extend([(c*x - s*y, s*x + c*y)] * 2)
    return tuple(directions)


def local_corner_weights(q, minority, off_sign, pop_sign):
    directions = tuple(rotation(q, i) for i in range(4))
    low, high = directions[0][1]**2, directions[2][1]**2
    desired_pop = minority * (1 + Q(pop_sign, 2))
    desired_off = off_sign * q / 4
    high_mass = (desired_pop - low) / (high - low)
    low_mass = 1 - high_mass
    unsigned_off = low_mass * prod(directions[1]) + high_mass * prod(directions[3])
    positive_fraction = (1 + desired_off / unsigned_off) / 2
    weights = tuple(mass * sign_weight for mass in (low_mass, high_mass)
                    for sign_weight in (1 - positive_fraction, positive_fraction))
    assert min(weights) > 0 and sum(weights) == 1
    assert inner(weights, [prod(v) for v in directions]) == desired_off
    assert inner(weights, [v[1]**2 for v in directions]) == desired_pop
    assert desired_pop * (1 - desired_pop) - desired_off**2 > 0
    return weights


def environment(gram, out_gram):
    return tuple(tuple(g/o for g, o in zip(row, output_row, strict=True))
                 for row, output_row in zip(gram, out_gram, strict=True))


def exact_output(state, residual, directions, out_gram):
    out = tuple(sum(state[i][j] * directions[i][a] * directions[j][b] / out_gram[i][j]
                    for i in range(6) for j in range(6)) + residual * FALLBACK[0]
                for a, b in product(range(2), repeat=2))
    assert out[1] == out[2]
    return out[0], out[1], out[3]


def density_determinant(state):
    a, b, d = state
    assert a + d == 1 and a > 0 and d > 0 and a*d > b*b
    return a*d - b*b


def integer_columns(rows):
    """Clear one common denominator per column for large exact convex sums."""
    columns = []
    for column in zip(*rows, strict=True):
        denominator = lcm(*(value.denominator for value in column))
        numerators = tuple(value.numerator * (denominator // value.denominator) for value in column)
        columns.append((numerators, denominator))
    return columns


def mix(weights, columns):
    denominator = lcm(*(weight.denominator for weight in weights))
    numerators = tuple(w.numerator * (denominator // w.denominator) for w in weights)
    return tuple(Q(inner(numerators, column), denominator*divisor) for column, divisor in columns)


def scaled_coordinates(state, cases):
    coords = []
    for label, ((u, v), (_, q, _, minority)) in enumerate(zip(AXES, cases, strict=True)):
        a, b, d = state[3*label:3*label+3]
        density_determinant((a, b, d))
        perpendicular_image = (-a*v + b*u, -b*v + d*u)
        norm = u*u + v*v
        off = inner((u, v), perpendicular_image) / norm
        population = inner((-v, u), perpendicular_image) / norm
        coords.extend((off / (q/4), (population - minority) / (minority/2)))
    return tuple(coords)


def audit(data):
    assert data['copies'] == K and data['minimum_symmetric_size'] == min(SECTORS)
    assert Q(data['x']) == 1 and Q(data['retention']) == RETENTION
    assert tuple(map(Q, data['slopes'])) == SLOPES and tuple(data['symmetric_sizes']) == SECTORS
    assert tuple(tuple(map(Q, axis)) for axis in data['input_directions']) == AXES
    cases = tuple(spectrum(t, axis) for t, axis in zip(SLOPES, AXES, strict=True))
    grams, totals, remainder, projections, dimensions = projected_ensembles(cases)
    assert remainder == list(map(Q, data['complement_weights']))
    controls = {size: sector_basis(size)[3] for size in (15, 16, 17, 18)}
    failures = dict.fromkeys(controls, 0)
    strict_failures = dict.fromkeys(controls, 0)
    output_minors = []
    outputs = []
    for choice, entry, recorded_output in zip(CHOICES, data['pure_direction_channels'],
                                              data['pure_channel_outputs_00_01_11_by_label'], strict=True):
        assert tuple(entry['choices']) == choice
        assert set(entry['environment_pivots']) == set(map(str, SECTORS))
        directions = channel_directions(cases, choice)
        out_gram = tuple(tuple(inner(w, v) for v in directions) for w in directions)
        assert all(entry > 0 for row in out_gram for entry in row)
        for size, gram in grams.items():
            env = environment(gram, out_gram)
            minors = principal_minors(env)
            assert len(minors) == 6 and min(minors) > 0
            pivots = tuple(m/p for m, p in zip(minors, (Q(1),) + minors[:-1], strict=True))
            assert pivots == tuple(map(Q, entry['environment_pivots'][str(size)]))
            assert tuple(tuple(a*b for a, b in zip(e, o, strict=True)) for e, o in
                         zip(env, out_gram, strict=True)) == gram
        for size, gram in controls.items():
            minors = principal_minors(environment(gram, out_gram))
            failures[size] += minors[-1] <= 0
            strict_failures[size] += minors[-1] < 0
        states = [exact_output(state, residual, directions, out_gram)
                  for state, residual in zip(totals, remainder, strict=True)]
        determinants = [density_determinant(state) for state in states]
        assert determinants == list(map(Q, entry['output_determinants']))
        output_minors.extend(determinants)
        flat = tuple(value for state in states for value in state)
        assert flat == tuple(map(Q, recorded_output))
        outputs.append(flat)
    assert failures == strict_failures == {15: 64, 16: 64, 17: 40, 18: 0}

    columns = integer_columns(outputs)
    vertex_weights = tuple(map(Q, data['convex_vertex_weights']))
    assert len(vertex_weights) == len(SIGNS) and min(vertex_weights) > 0 and sum(vertex_weights) == 1
    tilt = tuple(inner(vertex_weights, sign_axis) for sign_axis in zip(*SIGNS, strict=True))
    assert vertex_weights == tuple((1 + inner(sign, tilt)) / len(SIGNS) for sign in SIGNS)
    local_choices = []
    vertices = []
    peak = Q(0)
    for sign, listed_sign, recorded_coord in zip(SIGNS, data['ideal_vertex_signs'],
                                                data['scaled_vertex_coordinates'], strict=True):
        assert sign == tuple(listed_sign)
        labels = [local_corner_weights(q, minority, *sign[2*i:2*i+2])
                  for i, (_, q, _, minority) in enumerate(cases)]
        weights = tuple(prod(labels[i][selected] for i, selected in enumerate(choice)) for choice in CHOICES)
        assert min(weights) > 0 and sum(weights) == 1
        local_choices.append(weights)
        vertex = scaled_coordinates(mix(weights, columns), cases)
        assert vertex == tuple(map(Q, recorded_coord))
        peak = max(peak, max(abs(a-b) for a, b in zip(vertex, sign, strict=True)))
        vertices.append(vertex)
    assert peak == Q(data['maximum_scaled_vertex_error']) and Q(302, 1000) < peak < Q(303, 1000)
    assert mix(vertex_weights, integer_columns(vertices)) == (Q(0),)*6
    weights = mix(vertex_weights, integer_columns(local_choices))
    assert min(weights) > 0 and sum(weights) == 1
    assert weights == tuple(map(Q, data['combined_pure_channel_weights']))
    targets = tuple(case[2] for case in cases)
    assert targets == tuple(tuple(map(Q, row)) for row in data['exact_targets_00_01_11'])
    assert tuple(density_determinant(target) for target in targets) == tuple(map(Q, data['target_determinants']))
    assert mix(weights, columns) == tuple(v for target in targets for v in target)
    assert data['exact_interpolation'] is True
    return {
        'copies': K, 'x': '1', 'retention': str(RETENTION), 'slopes': list(map(str, SLOPES)),
        'symmetric_sizes': SECTORS, 'full_schur_sectors': (K + 1) // 2,
        'full_input_dimension': dimensions, 'schur_multiplicity_polynomial_checked': True,
        'exact_projection_checks': projections, 'directions': len(CHOICES),
        'positive_definite_environment_grams': len(CHOICES) * len(grams),
        'positive_leading_environment_minors': 6 * len(CHOICES) * len(grams),
        'environment_gram_dimension': 6, 'strictly_positive_conditional_outputs': len(output_minors),
        'strict_negative_leading_minor_controls': strict_failures, 'vertex_count': len(SIGNS),
        'maximum_scaled_vertex_error_strict_bounds': ['151/500', '303/1000'],
        'positive_normalized_vertex_weights': len(vertex_weights),
        'positive_normalized_common_channel_weights': len(weights),
        'common_exact_interpolation': True, 'exact_targets_00_01_11': targets,
        'minimum_conditional_output_determinant_exceeds': '1/1000000',
        'certificate_sha256': CERTIFICATE_SHA,
    }, min(output_minors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    opts = parser.parse_args()
    sys.set_int_max_str_digits(0)
    raw = opts.certificate.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CERTIFICATE_SHA
    report, minimum = audit(json.loads(raw)['three_label_gram'])
    assert minimum > Q(report['minimum_conditional_output_determinant_exceeds'])
    print(json.dumps(report, indent=2, default=str))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without Python optimization')
    main()
