#!/usr/bin/env python3
"""Exact arithmetic certificate and evaluable nine-component Berry projector."""

import cmath
import json
from fractions import Fraction
from itertools import combinations, product
from math import comb, cos, exp, floor, pi, sin, sqrt, tau


SOURCE_COMMIT = "9b0fe5ddf6388e86805415db2d6674058e20fb7f"
# A pair lists (component, mode). The two weights have mean mode x.
PAIRS = (
    ((0, -1), (1, 1)),
    ((2, 0), (1, 1)),
    ((0, 0), (1, 1)),
    ((0, 0), (2, 1)),
    ((0, 0), (1, 2)),
)
WINDOWS = tuple((Fraction(start, 10), Fraction(stop, 10))
                for start, stop in ((1, 2), (3, 4), (6, 7), (8, 9)))
PLANES = tuple(combinations(range(4), 2))


def weights(pair, x):
    low, high = (mode for _, mode in pair)
    return (high - x) / (high - low), (x - low) / (high - low)


def phase_angle(position):
    first = exp(-1 / position)
    second = exp(-1 / (1 - position))
    return (pi / 2) * (first / (first + second))


def pair_amplitudes(pair, x):
    return {component: (mode, sqrt(weight))
            for (component, mode), weight in zip(pair, weights(pair, x))}


def blend_amplitudes(left, right, angle):
    old_scale, new_scale = cos(angle), sin(angle)
    result = {component: (mode, old_scale * amplitude)
              for component, (mode, amplitude) in left.items()}
    for component, (mode, amplitude) in right.items():
        incoming = new_scale * amplitude
        if component in result:
            old_mode, outgoing = result[component]
            assert old_mode == mode
            incoming = sqrt(outgoing**2 + incoming**2)
        result[component] = mode, incoming
    return result


def frame_2d(x, y, flux):
    """Unit frame on the cover, with x-shift multiplier exp(-2*pi*i*flux*y)."""
    x = Fraction(x)
    turns = floor(x)
    x -= turns
    for (start, stop), left, right in zip(WINDOWS, PAIRS, PAIRS[1:]):
        if x <= start:
            amplitudes = pair_amplitudes(left, x)
            break
        if x < stop:
            angle = phase_angle((x - start) / (stop - start))
            amplitudes = blend_amplitudes(pair_amplitudes(left, x),
                                          pair_amplitudes(right, x), angle)
            break
    else:
        amplitudes = pair_amplitudes(PAIRS[-1], x)
    frame = [0j] * 3
    for component, (mode, amplitude) in amplitudes.items():
        frame[component] = amplitude * cmath.exp(-1j * tau * flux * (mode + turns) * y)
    return tuple(frame)


def projector(x1, x2, x3, x4, *, sign=1):
    """Projector at period-one coordinates, with z=sign*(e12+3*e34)."""
    frame = tuple(a * b for a, b in product(frame_2d(x1, x2, sign),
                                            frame_2d(x3, x4, 3 * sign)))
    return tuple(tuple(a * b.conjugate() for b in frame) for a in frame)


def verify_atlas():
    uses = tuple(zip((Fraction(0), *(start for start, _ in WINDOWS)),
                     (*(stop for _, stop in WINDOWS), Fraction(1))))
    smallest_weight = min(weight for pair, use in zip(PAIRS, uses)
                          for endpoint in use for weight in weights(pair, endpoint))
    assert smallest_weight == Fraction(1, 10)
    assert all(stop < start for (_, stop), (start, _) in zip(WINDOWS, WINDOWS[1:]))

    common = []
    for left, right in zip(PAIRS, PAIRS[1:]):
        overlap = dict(left).keys() & dict(right).keys()
        assert len(overlap) == 1
        component = overlap.pop()
        mode = dict(left)[component]
        assert dict(right)[component] == mode
        common.append((component, mode))

    # Rebuild the affine coefficients from values at 0 and 1. Each switch
    # uses squared weights (1-t)*left + t*right in total and mode moment.
    # Verify the coefficients of 1, x, t, x*t for both identities.
    identities = []
    for left, right in zip(PAIRS, PAIRS[1:]):
        for moment in (0, 1):
            moments = []
            for pair in (left, right):
                coefficients = [mode if moment else 1 for _, mode in pair]
                moments.append(tuple(sum(c * w for c, w in zip(coefficients, weights(pair, x)))
                                     for x in (Fraction(0), Fraction(1))))
            (left_0, left_1), (right_0, right_1) = moments
            constant, slope = left_0, left_1 - left_0
            actual = (constant, slope, right_0 - constant, right_1 - right_0 - slope)
            expected = (0, 1, 0, 0) if moment else (1, 0, 0, 0)
            assert actual == expected
            identities.append(expected)

    assert PAIRS[-1] == tuple((component, mode + 1) for component, mode in PAIRS[0])
    # Equality at two arguments verifies the seam formula for affine weights.
    for x in (Fraction(0), Fraction(1)):
        assert weights(PAIRS[0], x) == weights(PAIRS[-1], x + 1)
    return {"switch_windows": [list(map(str, window)) for window in WINDOWS],
            "shared_component_and_mode": common, "minimum_active_pair_weight": str(smallest_weight),
            "affine_and_bilinear_identities": len(identities), "seam_mode_increment": 1}


def cup(left, right):
    total = 0
    for ((i, j), a), ((k, l), b) in product(zip(PLANES, left), zip(PLANES, right)):
        order = i, j, k, l
        if len(set(order)) == 4:
            inversions = sum(first > second for first, second in combinations(order, 2))
            total += (-1)**inversions * a * b
    return total


def verify_curvature_and_chern_numbers():
    lengths = (1, 1, 1, 3)
    certificates = {}
    for sign in (-1, 1):
        fluxes = (sign, 3 * sign)
        z = (fluxes[0], 0, 0, 0, 0, fluxes[1])
        square = cup(z, z)
        assert square == 2 * fluxes[0] * fluxes[1] == 6

        # Entries of F/(2*pi) in the orthonormal coframe of the diagonal metric.
        u = Fraction(fluxes[0], lengths[0] * lengths[1])
        v = Fraction(fluxes[1], lengths[2] * lengths[3])
        assert (u, v) == (sign, sign)  # Hodge star interchanges these entries.
        stress = tuple(value - (u**2 + v**2) / 2 for value in (u**2, u**2, v**2, v**2))
        assert stress == (0, 0, 0, 0)
        certificates[sign] = {"periods": z, "chern_square": square,
                              "dirac_index": square // 2,
                              "normalized_stress_diagonal": tuple(map(int, stress))}

    z_square = certificates[1]["chern_square"]
    target_h_square = 1  # Integral of h^2 on CP^2.
    covering_degree = z_square // target_h_square
    tangent_chern = (1, 0, 0)
    normal_chern_cp3 = (1, 4, 0)  # c1 = 4 f*h, with no c2 for a line.
    split_c2_cp3 = z_square * sum(tangent_chern[i] * normal_chern_cp3[2 - i]
                                 for i in range(3))
    c2_cp3 = comb(4, 2) * z_square
    c2_cp4 = comb(5, 2) * z_square
    assert (covering_degree, c2_cp3, split_c2_cp3, c2_cp4) == (6, 36, 0, 60)
    assert len(frame_2d(0, 0, 1))**2 == 9
    return {"metric_lengths": lengths, "by_flux_sign": certificates,
            "cp2_map_degree_if_immersed": covering_degree,
            "cp3_euler_sequence_c2_number": c2_cp3, "cp3_split_c2_number": split_c2_cp3,
            "cp4_euler_sequence_c2_number": c2_cp4, "ambient_dimension_upper_bound": 9}


def verify_projector_evaluator():
    tolerance = 1e-12
    samples = (0, Fraction(3, 20), Fraction(7, 20), Fraction(1, 2),
               Fraction(13, 20), Fraction(17, 20), Fraction(99, 100))
    count = 0
    for sign, x, y in product((-1, 1), samples, (Fraction(2, 7),)):
        local = frame_2d(x, y, sign)
        shifted = frame_2d(x + 1, y, sign)
        multiplier = cmath.exp(-1j * tau * sign * y)
        assert max(abs(a - multiplier * b) for a, b in zip(shifted, local)) < tolerance
        point = (x, y, 1 - x, 2 * y)
        matrix = projector(*point, sign=sign)
        trace = sum(matrix[i][i] for i in range(len(matrix)))
        assert abs(trace - 1) < tolerance
        for i, j in product(range(len(matrix)), repeat=2):
            assert abs(matrix[i][j] - matrix[j][i].conjugate()) < tolerance
            entry = sum(matrix[i][k] * matrix[k][j] for k in range(len(matrix)))
            assert abs(entry - matrix[i][j]) < tolerance
        for axis in range(4):
            periodic_point = tuple(value + (i == axis) for i, value in enumerate(point))
            periodic = projector(*periodic_point, sign=sign)
            assert all(abs(a - b) < tolerance for row, other in zip(matrix, periodic)
                       for a, b in zip(row, other))
        count += 1
    return count


def main():
    certificate = {"input_commit": SOURCE_COMMIT, "atlas": verify_atlas(),
                   "curvature_and_chern_numbers": verify_curvature_and_chern_numbers(),
                   "floating_point_evaluator_checks": verify_projector_evaluator()}
    print(json.dumps(certificate, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
