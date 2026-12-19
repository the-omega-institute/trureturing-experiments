#!/usr/bin/env python3
"""Exact Schur-sector, Gram, and Hermite certificates for #8453."""

import argparse
import json
import sys
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod

ZERO = Q(0)
ONE = Q(1)
ENTRIES = ((0, 0), (0, 1), (1, 1))
PLUS_STATE = (Q(1, 2),) * 3


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def transpose(rows):
    return list(zip(*rows, strict=True))


def ldl(matrix):
    """Return a rational unit-lower factor and positive diagonal pivots."""
    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    assert matrix == [list(row) for row in transpose(matrix)]
    lower = [[Q(i == j) for j in range(n)] for i in range(n)]
    pivots = []
    for j in range(n):
        pivot = matrix[j][j] - sum(lower[j][k] ** 2 * pivots[k] for k in range(j))
        if pivot <= 0:
            raise ValueError(f"nonpositive Gram pivot at index {j}")
        pivots.append(pivot)
        for i in range(j + 1, n):
            previous = sum(lower[i][k] * lower[j][k] * pivots[k] for k in range(j))
            lower[i][j] = (matrix[i][j] - previous) / pivot
    return lower, pivots


def solve_ldl(factor, rhs):
    lower, diagonal = factor
    forward = []
    for row, value in zip(lower, rhs, strict=True):
        forward.append(value - dot(row[:len(forward)], forward))
    result = [ZERO] * len(rhs)
    for i in reversed(range(len(rhs))):
        result[i] = forward[i] / diagonal[i] - sum(
            lower[j][i] * result[j] for j in range(i + 1, len(rhs))
        )
    return result


def solve(matrix, rhs):
    rows = [list(row) + [value] for row, value in zip(matrix, rhs, strict=True)]
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [entry / rows[i][i] for entry in rows[i]]
        for j in range(len(rows)):
            if j != i and rows[j][i]:
                scale = rows[j][i]
                rows[j] = [a - scale * b for a, b in zip(rows[j], rows[i], strict=True)]
    return [row[-1] for row in rows]


def determinant(matrix):
    rows = [list(row) for row in matrix]
    result = ONE
    for i in range(len(rows)):
        j = next(j for j in range(i, len(rows)) if rows[j][i])
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            result = -result
        pivot = rows[i][i]
        result *= pivot
        for j in range(i + 1, len(rows)):
            scale = rows[j][i] / pivot
            rows[j] = [a - scale * b for a, b in zip(rows[j], rows[i], strict=True)]
    return result


def perpendicular(u):
    return -u[1], u[0]


def rotate(u, half_angle):
    scale = 1 + half_angle**2
    cos = (1 - half_angle**2) / scale
    sin = 2 * half_angle / scale
    return cos * u[0] - sin * u[1], sin * u[0] + cos * u[1]


def pure_state(u):
    return tuple(u[a] * u[b] / dot(u, u) for a, b in ENTRIES)


def density_determinant(state):
    a, b, d = state
    assert a + d == 1 and a > 0 and d > 0
    result = a * d - b * b
    assert result > 0
    return result


def spectral_case(retention, t, u):
    a, b, d = ONE / (1 + t*t), retention*t / (1 + t*t), t*t / (1 + t*t)
    top = pure_state(u)
    p = dot((a, 2*b, d), top)
    q = 1 - p
    assert 0 < q < p < 1
    assert (a, b, d) == tuple(
        p * first + q * second
        for first, second in zip(top, pure_state(perpendicular(u)), strict=True)
    )
    factor = a*a + 2*b*b + d*d
    target = ((a*a+b*b)/factor, b*(a+d)/factor, (b*b+d*d)/factor)
    minority = q*q / (p*p + q*q)
    assert target == tuple(
        (1-minority) * first + minority * second
        for first, second in zip(top, pure_state(perpendicular(u)), strict=True)
    )
    return (p, q, u, target, minority)


def excitation_overlap(s, h, left, right):
    """Overlaps of an unnormalized zero/one pair with excitation h."""
    same = dot(left, right)
    tilted = dot(left, perpendicular(right))
    top = same**(s-h) * tilted**h
    tangent = ZERO
    if h < s:
        tangent -= (s-h) * same**(s-h-1) * tilted**(h+1)
    if h:
        tangent += h * same**(s-h+1) * tilted**(h-1)
    return comb(s, h) * top, comb(s, h) * tangent


def projected_inputs(k, minimum_size, cases):
    """Compute projected spectral moments with the full Schur weights."""
    directions = [case[2] for case in cases]
    rank = 2 * len(cases)
    moments = [[[ZERO] * rank for _ in range(rank)] for _ in cases]
    complements = [ZERO for _ in cases]
    traces = [ZERO for _ in cases]
    sector_grams = {}
    for ell in range(k//2 + 1):
        s = k - 2*ell
        multiplicity = comb(k, ell) - (comb(k, ell-1) if ell else 0)
        if s >= minimum_size:
            gram_columns = [
                [v for left in directions for v in excitation_overlap(s, h, left, right)]
                for right in directions for h in (0, 1)
            ]
            gram = [list(row) for row in transpose(gram_columns)]
            factor = ldl(gram)
            sector_grams[s] = gram
            for i, direction in enumerate(directions):
                scale = dot(direction, direction)**s
                assert gram[2*i][2*i] == scale
                assert gram[2*i+1][2*i+1] == s * scale
                assert gram[2*i][2*i+1] == 0
        for i, (p, q, right, _, _) in enumerate(cases):
            for h in range(s+1):
                mass = multiplicity * p**(k-ell-h) * q**(ell+h)
                traces[i] += mass
                if s < minimum_size:
                    complements[i] += mass
                    continue
                overlaps = [v for left in directions for v in excitation_overlap(s, h, left, right)]
                coefficients = solve_ldl(factor, overlaps)
                assert [dot(row, coefficients) for row in gram] == overlaps
                norm = comb(s, h) * dot(right, right)**s
                outside = norm - dot(coefficients, overlaps)
                assert outside >= 0
                if h < 2:
                    assert outside == 0
                    assert coefficients == [Q(a == 2*i+h) for a in range(rank)]
                complements[i] += mass * outside / norm
                for a in range(rank):
                    for b in range(a, rank):
                        entry = mass * coefficients[a] * coefficients[b] * gram[a][b] / norm
                        moments[i][a][b] += entry
                        if a != b:
                            moments[i][b][a] += entry
    assert traces == [1] * len(cases)
    assert all(sum(map(sum, matrix)) + complement == 1
               for matrix, complement in zip(moments, complements, strict=True))
    return sector_grams, moments, complements


def weighted_states(weights, states):
    return tuple(dot(weights, coordinate) for coordinate in transpose(states))


def local_vertices(q, minority):
    """Express the four ideal box corners as mixtures of four rational directions."""
    magnitudes = (q / 4, 3*q / 4)
    local_directions = [rotate((ONE, ZERO), sign * h) for h in magnitudes for sign in (-1, 1)]
    pure = [pure_state(u) for u in local_directions]
    low, high = pure[0][2], pure[2][2]
    vertices = {}
    for off_sign, pop_sign in product((-1, 1), repeat=2):
        population = minority * (1 + Q(pop_sign, 2))
        off_diagonal = off_sign * q / 4
        high_weight = (population - low) / (high - low)
        off_scale = (1-high_weight) * pure[1][1] + high_weight * pure[3][1]
        bias = off_diagonal / off_scale
        weights = [(1-high_weight)*(1-bias)/2, (1-high_weight)*(1+bias)/2,
                   high_weight*(1-bias)/2, high_weight*(1+bias)/2]
        target = 1-population, off_diagonal, population
        density_determinant(target)
        assert sum(weights) == 1 and min(weights) > 0
        assert weighted_states(weights, pure) == target
        vertices[off_sign, pop_sign] = weights
    return local_directions, vertices


def gram_channel(k, minimum_size, retention, t_values, directions):
    cases = [spectral_case(retention, t, u) for t, u in zip(t_values, directions, strict=True)]
    grams, moments, complements = projected_inputs(k, minimum_size, cases)
    local = [local_vertices(case[1], case[4]) for case in cases]
    m = len(cases)
    choices = list(product(range(4), repeat=m))
    channel_outputs = []
    channel_certificates = []
    for choice in choices:
        output = []
        for i, (a, b) in enumerate(directions):
            cos, sin = local[i][0][choice[i]]
            output.extend([(cos*a - sin*b, sin*a + cos*b)] * 2)
        overlaps = [[dot(a, b) for b in output] for a in output]
        assert all(v > 0 for row in overlaps for v in row)
        pivots = {}
        for s, gram in grams.items():
            env = [[v/g for v, g in zip(row, overlap_row, strict=True)]
                   for row, overlap_row in zip(gram, overlaps, strict=True)]
            pivots[s] = ldl(env)[1]
            assert all(env[a][b] * overlaps[a][b] == gram[a][b]
                       for a in range(2*m) for b in range(2*m))
        states = [
            tuple(sum(matrix[a][b] * output[a][row] * output[b][col] / overlaps[a][b]
                      for a in range(2*m) for b in range(2*m)) + remainder * fallback
                  for (row, col), fallback in zip(ENTRIES, PLUS_STATE, strict=True))
            for matrix, remainder in zip(moments, complements, strict=True)
        ]
        channel_outputs.append([entry for state in states for entry in state])
        channel_certificates.append({"choices": choice, "environment_pivots": pivots,
                                     "output_determinants": [density_determinant(state) for state in states]})
    signs = list(product((-1, 1), repeat=2*m))
    coordinates = []
    vertices = []
    vertex_mix = []
    peak_error = ZERO
    for sign in signs:
        mix = [prod(local[i][1][sign[2*i:2*i+2]][choice[i]] for i in range(m))
               for choice in choices]
        assert min(mix) > 0 and sum(mix) == 1
        state_tuple = weighted_states(mix, channel_outputs)
        vertex_mix.append(mix)
        vertices.append(state_tuple)
        coordinate = []
        for i, (_, q, u, _, minority) in enumerate(cases):
            a, b, d = state_tuple[3*i:3*i+3]
            density_determinant((a, b, d))
            x, y = u
            norm = dot(u, u)
            off = (x*y*(d-a) + (x*x-y*y)*b) / norm
            pop = (y*y*a - 2*x*y*b + x*x*d) / norm
            coordinate += [off/(q/4), (pop-minority)/(minority/2)]
        peak_error = max(peak_error, max(abs(value - ideal) for value, ideal in zip(coordinate, sign)))
        coordinates.append(coordinate)
    assert peak_error < Q(1, 2), "realized vertex exceeds half a side in scaled coordinates"
    count = len(signs)
    center = [sum(row)/count for row in transpose(coordinates)]
    matrix = [[dot(axis, sign)/count for sign in transpose(signs)] for axis in transpose(coordinates)]
    tilt = solve(matrix, [-v for v in center])
    weights = [(1 + dot(sign, tilt))/count for sign in signs]
    assert min(weights) > 0 and sum(weights) == 1
    assert weighted_states(weights, coordinates) == (ZERO,) * (2*m)
    combined_pure_weights = weighted_states(weights, vertex_mix)
    assert min(combined_pure_weights) > 0 and sum(combined_pure_weights) == 1
    mixed = weighted_states(combined_pure_weights, channel_outputs)
    targets = [case[3] for case in cases]
    flattened = tuple(entry for state in targets for entry in state)
    assert mixed == weighted_states(weights, vertices) == flattened
    return {
        "copies": k,
        "minimum_symmetric_size": minimum_size,
        "x": ONE,
        "retention": retention,
        "slopes": t_values,
        "input_directions": directions,
        "symmetric_sizes": list(grams),
        "complement_weights": complements,
        "pure_direction_channels": channel_certificates,
        "pure_channel_outputs_00_01_11_by_label": channel_outputs,
        "ideal_vertex_signs": signs,
        "scaled_vertex_coordinates": coordinates,
        "maximum_scaled_vertex_error": peak_error,
        "convex_vertex_weights": weights,
        "combined_pure_channel_weights": combined_pure_weights,
        "exact_targets_00_01_11": targets,
        "target_determinants": [density_determinant(state) for state in targets],
        "exact_interpolation": True,
    }


def multiply(left, right):
    result = [ZERO] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    return result


def evaluate(poly, point):
    value = ZERO
    for coefficient in reversed(poly):
        value = value * point + coefficient
    return value


def derivative(poly):
    return [j*v for j, v in enumerate(poly) if j]


def hermite_and_cutoff(m):
    """Use an exact integer point on the general-m copy scale."""
    d = 2*m-1
    grid = 32
    scale = 256
    x = Q(1, grid**d)
    s = scale * grid**(2*d-2)
    cutoff = 2*d
    nodes = [Q(i, 2) for i in range(1, m+1)]
    values = [node + (-1)**i * x/4 for i, node in enumerate(nodes)]
    lagrange = []
    value_basis = []
    derivative_basis = []
    for node in nodes:
        poly = [ONE]
        for other in nodes:
            if other != node:
                poly = multiply(poly, [-other/(node-other), ONE/(node-other)])
        lagrange.append(poly)
        square = multiply(poly, poly)
        tilt = evaluate(derivative(poly), node)
        value_basis.append(multiply(square, [1+2*tilt*node, -2*tilt]))
        derivative_basis.append(multiply(square, [-node, ONE]))
    hermite = [dot(values, row) for row in transpose(value_basis)]
    assert all(evaluate(hermite, b) == v and evaluate(derivative(hermite), b) == 0
               for b, v in zip(nodes, values, strict=True))
    alpha = [poly[d] for poly in value_basis]
    beta = [poly[d] for poly in derivative_basis]
    assert min(beta) > 0 and dot(alpha, nodes) == -sum(beta)
    for j in range(d+1):
        derivative_values = [j*b**(j-1) for b in nodes] if j else [ZERO] * m
        assert dot(alpha, [b**j for b in nodes]) + dot(beta, derivative_values) == int(j == d)
    leading = -sum(beta) + dot(alpha, [v-b for v, b in zip(values, nodes, strict=True)])
    assert hermite[d] == leading
    confluent = [[entry for b in nodes for entry in (b**j, j*b**(j-1))] for j in range(d+1)]
    confluent_det = determinant(confluent)
    assert confluent_det == prod((b-a)**4 for i, a in enumerate(nodes) for b in nodes[i+1:])

    # In the unnormalized Dicke basis the metric is binomial and L_s is a unit shift.
    metric = [comb(s, j) for j in range(cutoff+1)]
    flag_amplitudes = [x*x*Q(i, 2) for i in range(1, m+1)]
    operators = [[coefficient*x for coefficient in hermite]] + [
        [amplitude*coefficient for coefficient in poly]
        for amplitude, poly in zip(flag_amplitudes, lagrange, strict=True)
    ]
    maps = [
        [[poly[j-i]/x**(j-i) if 0 <= j-i < len(poly) else ZERO
          for j in range(cutoff+1)] for i in range(cutoff+1)]
        for poly in operators
    ]
    for i, node in enumerate(nodes):
        z = x*node
        vec = [z**j for j in range(cutoff+1)]
        tangent = [j*z**(j-1) for j in range(cutoff+1)]
        retained = cutoff-d+1
        assert [dot(row, vec) for row in maps[0][:retained]] == [x*values[i]*v for v in vec[:retained]]
        assert [dot(row, tangent) for row in maps[0][:retained]] == [x*values[i]*v for v in tangent[:retained]]
        for j, op in enumerate(maps[1:]):
            retained = cutoff-(m-1)+1
            assert [dot(row, vec) for row in op[:retained]] == [
                flag_amplitudes[j]*int(i == j)*v for v in vec[:retained]
            ]
    adjoint_products = [
        [[sum(metric[h]*op[h][i]*op[h][j] for h in range(cutoff+1))
          for j in range(cutoff+1)] for i in range(cutoff+1)]
        for op in maps
    ]
    radicand_form = [
        [metric[i]*int(i == j) - sum(matrix[i][j] for matrix in adjoint_products)
         for j in range(cutoff+1)] for i in range(cutoff+1)
    ]
    pivots = ldl(radicand_form)[1]
    # Outside the cutoff the shifts vanish, so only constant coefficients act.
    tail_eigenvalue = 1 - sum(poly[0]**2 for poly in operators)
    assert tail_eigenvalue > 0
    return {
        "labels": m, "degree": d, "copy_scale_constant": scale, "x": x, "symmetric_size": s,
        "size_times_x_squared": s*x*x, "nodes": nodes, "values": values,
        "hermite_coefficients": hermite, "derivative_values": [ZERO]*m,
        "leading_coefficient_functional_alpha": alpha,
        "leading_coefficient_functional_beta": beta,
        "leading_coefficient_for_unperturbed_values": -sum(beta),
        "lower_bound_constant_to_power_d": factorial(d)*sum(beta)**2,
        "confluent_determinant": confluent_det,
        "cutoff": cutoff, "lagrange_coefficients": lagrange, "flag_amplitudes": flag_amplitudes,
        "radicand_form_positive_pivots": pivots, "radicand_tail_eigenvalue": tail_eigenvalue,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--copies", type=int, default=37)
    parser.add_argument("--minimum-symmetric-size", type=int, default=19)
    args = parser.parse_args()
    if not 5 <= args.minimum_symmetric_size <= args.copies:
        parser.error("require 5 <= minimum symmetric size <= copies")
    if not __debug__:
        raise RuntimeError("run without Python optimization so the exact checks execute")
    sys.set_int_max_str_digits(0)
    report = {
        "arithmetic": "Python fractions.Fraction",
        "three_label_gram": gram_channel(
            args.copies, args.minimum_symmetric_size, Q(4118, 4165),
            (Q(21, 50), ONE, Q(50, 21)), ((Q(12), Q(5)), (ONE, ONE), (Q(5), Q(12))),
        ),
        "r648_hermite_and_flag_checks": [hermite_and_cutoff(m) for m in (2, 3, 4)],
    }
    print(json.dumps(report, indent=2, default=str))


if __name__ == "__main__":
    main()
