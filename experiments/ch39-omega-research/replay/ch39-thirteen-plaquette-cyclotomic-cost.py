"""用标准库精确复算五步方格、割圆滤波、首变分与应力。"""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


BASE = "230bdac434e472ee53883b3248662a42b920140e"
PAIRS = tuple(combinations(range(4), 2))
FACES = tuple(combinations(range(5), 2))
STEPS = tuple(tuple(int(i == j) for j in range(4)) for i in range(4)) + ((-1,) * 4,)
SHORT = (1, 0, 0, 0, 0, 0)
LONG = (0, 1, -1, 1, -1, 3)
FORMS = (SHORT, LONG, tuple(-a - b for a, b in zip(SHORT, LONG)))
QUARTER_HOLONOMIES = ((0, 0, 1, 0), (1, 0, 0, 0), (-1, 0, -1, 0))
EXPECTED_FACES = (
    (1, 0, -1), (0, 1, -1), (0, -1, 1), (-1, 0, 1), (0, 1, -1),
    (0, -1, 1), (1, 0, -1), (0, 3, -3), (0, -1, 1), (0, 1, -1),
)


def face_exponent(form, left, right):
    return sum(value * (left[i] * right[j] - left[j] * right[i])
               for (i, j), value in zip(PAIRS, form))


def check_periodic_plaquettes(mesh):
    # 相位分子以 1/(4 L²) 周为单位。每条边是直线积分减去换框相位。
    affine_data = []
    for step in STEPS:
        edge_data = []
        for form, quarter in zip(FORMS, QUARTER_HOLONOMIES):
            gradient = tuple(4 * sum(value * step[j]
                                     for (i, j), value in zip(PAIRS, form) if i == axis)
                             for axis in range(4))
            offset = sum(a * b for a, b in zip(gradient, step)) // 2
            offset += mesh * sum(a * b for a, b in zip(quarter, step))
            edge_data.append((gradient, offset))
        affine_data.append(edge_data)

    links = {}
    for site in product(range(mesh), repeat=4):
        edges = []
        for step, edge_data in zip(STEPS, affine_data):
            wraps, end = zip(*(divmod(x + direction, mesh) for x, direction in zip(site, step)))
            transition = tuple(4 * mesh * wraps[i] * end[j] for i, j in PAIRS)
            phase = tuple(sum(a * b for a, b in zip(gradient, site)) + offset
                          - sum(a * b for a, b in zip(form, transition))
                          for form, (gradient, offset) in zip(FORMS, edge_data))
            assert sum(phase) == 0
            edges.append((end, phase))
        links[site] = edges

    modulus = 4 * mesh**2
    for edges in links.values():
        for (i, j), expected in zip(FACES, EXPECTED_FACES):
            end_i, phase_i = edges[i]
            end_j, phase_j = edges[j]
            end_ij, phase_ij = links[end_i][j]
            end_ji, phase_ji = links[end_j][i]
            assert end_ij == end_ji
            loop = tuple((a + b - c - d) % modulus
                         for a, b, c, d in zip(phase_i, phase_ij, phase_j, phase_ji))
            assert loop == tuple(4 * value % modulus for value in expected)
    return len(links) * len(FACES)


def at_primitive_root(terms, prime, step):
    """在 Q[X]/Φ_(p m) 中求值，terms 给出分子系数。"""
    order = prime * step
    degree = order - step
    result = defaultdict(int)
    for power, coefficient in terms:
        residue = power % order
        if residue < degree:
            result[residue] += coefficient
        else:
            for digit in range(prime - 1):
                result[residue % step + digit * step] -= coefficient
    return {power: coefficient for power, coefficient in result.items() if coefficient}


def cyclic_coefficients(terms, order):
    result = defaultdict(int)
    for power, coefficient in terms:
        result[power % order] += coefficient
    return {power: coefficient for power, coefficient in result.items() if coefficient}


def intensity_tangent(intensity, left, right):
    """逐幂求导，返回 δW_ab 的系数所对应的 Laurent 分子。"""
    for power, coefficient in intensity.items():
        for k in range(max(0, power)):
            yield k * left + (power - 1 - k) * right, coefficient
        for k in range(max(0, -power)):
            yield -(k + 1) * left + (power + k) * right, -coefficient


def check_filter(prime, exponent):
    mesh = prime**exponent
    order = mesh**2
    step = order // prime
    degree = order - step
    amplitude = {j * step: 1 for j in range(prime)}
    balanced = {power - degree // 2: coeff for power, coeff in amplitude.items()}
    intensity = defaultdict(int)
    for left, right in product(balanced, repeat=2):
        intensity[left - right] += balanced[left] * balanced[right]
    assert tuple(sorted(intensity.items())) == tuple((j * step, prime - abs(j))
                                                     for j in range(1 - prime, prime))
    assert len(amplitude) == len(balanced) == prime
    assert max(amplitude) == max(map(abs, intensity)) == degree
    assert max(map(abs, balanced)) == degree // 2
    assert cyclic_coefficients(intensity.items(), order) == dict.fromkeys(amplitude, prime)

    # 正负两个完整平移块都存在，系数可以带符号。
    signed = [(power, 2) for power in amplitude] + [(power + 1, -1) for power in amplitude]
    assert sum(coefficient for _, coefficient in signed) == prime
    assert not at_primitive_root(signed, prime, step)
    assert all(len(cyclic_coefficients(((power + shift, 1) for power in amplitude), order)) == prime
               for shift in (0, 1, step - 1, order - 1))

    moments = [defaultdict(int), defaultdict(int)]
    for power, coefficient in intensity.items():
        moments[0][power % order] += coefficient
        moments[1][power % order] += power * coefficient
    assert all(moments[0][power] == prime and moments[1][power] == 0 for power in amplitude)
    assert sum(intensity.values()) == prime**2
    assert sum(power * power * coeff for power, coeff in intensity.items()) * 6 == (
        prime**2 * step**2 * (prime**2 - 1)
    )

    samples = range(order) if mesh == 13 else (0, 1, -1, 3, -3, prime, -prime)
    for q in samples:
        peak = q % prime == 0
        assert at_primitive_root(((q * r, a) for r, a in balanced.items()), prime, step) == (
            {0: prime} if peak else {}
        )
        assert at_primitive_root(((q * r, a) for r, a in intensity.items()), prime, step) == (
            {0: prime**2} if peak else {}
        )
        assert not at_primitive_root(((q * r, r * a) for r, a in intensity.items()), prime, step)
        if not peak:
            jet = [(q * r, r * a) for r, a in amplitude.items()]
            identity = [(power + q * step, coeff) for power, coeff in jet] + [
                (power, -coeff) for power, coeff in jet
            ] + [(0, -prime * step)]
            assert at_primitive_root(jet, prime, step)
            assert not at_primitive_root(identity, prime, step)

    sampled_exponents = (0, 1, -1, 3, -3)
    for left, right in product(sampled_exponents, repeat=2):
        tangent = list(intensity_tangent(intensity, left, right))
        expected = prime**2 * (int(left == 0) - int(right == 0))
        relation = [(power + left, coeff) for power, coeff in tangent] + [
            (power + right, -coeff) for power, coeff in tangent
        ] + [(0, -expected)]
        assert not at_primitive_root(relation, prime, step)
        assert bool(at_primitive_root(tangent, prime, step)) == bool(expected)

    return dict(mesh=mesh, root_order=order, amplitude_terms=prime,
                nonnegative_winding=degree, balanced_winding=degree // 2,
                intensity_terms=len(intensity), intensity_winding=degree)


def stress(form):
    metric = tuple(tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(4)) for i in range(4))
    inverse = tuple(tuple(int(i == j) + 1 for j in range(4)) for i in range(4))
    skew = [[0] * 4 for _ in range(4)]
    for (i, j), value in zip(PAIRS, form):
        skew[i][j], skew[j][i] = value, -value
    square = tuple(sum(skew[i][a] * inverse[a][b] * skew[j][b]
                       for a, b in product(range(4), repeat=2))
                   for i, j in product(range(4), repeat=2))
    trace = sum(inverse[i][j] * square[4 * i + j] for i, j in product(range(4), repeat=2))
    return tuple(square[4 * i + j] - metric[i][j] * Fraction(trace, 4)
                 for i, j in product(range(4), repeat=2))


def check_background():
    faces = tuple(tuple(face_exponent(form, STEPS[i], STEPS[j]) for form in FORMS) for i, j in FACES)
    assert faces == EXPECTED_FACES
    assert {q for row in faces for q in row} == {0, -1, 1, -3, 3}
    counts = tuple(column.count(0) for column in zip(*faces))
    weights = tuple(1 + 2 * value**2 for value in counts)
    assert counts == (7, 3, 0) and weights == (99, 19, 1)
    short_weight, long_weight, third_weight = weights
    cartan = ((short_weight + third_weight, third_weight),
              (third_weight, long_weight + third_weight))
    assert cartan == ((100, 1), (1, 20))
    assert tuple(sum(weight * count**degree for weight, count in zip((1, -5, -4), counts))
                 for degree in range(3)) == (-8, -8, 4)
    short, long, third = map(stress, FORMS)
    assert any(short) and long == tuple(-5 * entry for entry in short)
    assert third == tuple(-4 * entry for entry in short)
    assert all(sum(w * value for w, value in zip(weights, row)) == 0
               for row in zip(short, long, third))
    assert tuple(a * f - b * e + c * d for a, b, c, d, e, f in FORMS) == (0, 0, 3)
    lower_bounds = []
    for form, quarter, cycle, length_squared in zip(
        FORMS, QUARTER_HOLONOMIES, (STEPS[2], (1, -1, 0, 0)), (Fraction(4, 5), 2)
    ):
        assert all(face_exponent(form, cycle, coordinate) == 0 for coordinate in STEPS[:4])
        assert sum(value * cycle[i] * cycle[j] for (i, j), value in zip(PAIRS, form)) == 0
        assert sum(x**2 for x in cycle) - Fraction(sum(cycle)**2, 5) == length_squared
        bare_turns = Fraction(sum(a * b for a, b in zip(quarter, cycle)), 4)
        for sign, spin in product((-1, 1), product((0, Fraction(1, 2)), repeat=4)):
            phase = (sign * bare_turns + sum(a * b for a, b in zip(spin, cycle))) % 1
            assert min(phase, 1 - phase) == Fraction(1, 4)
        lower_bounds.append((2 * bare_turns)**2 / length_squared)
    assert lower_bounds == [Fraction(5, 16), Fraction(1, 8)]
    face_13, face_34 = faces[FACES.index((0, 2))], faces[FACES.index((2, 3))]
    assert tuple(4 * large + small for large, small in zip(face_34, face_13)) == (0, 13, -13)
    return counts, weights, cartan, lower_bounds


def main():
    if not __debug__:
        raise SystemExit("请以未启用 -O 的 Python 运行，使断言参与复算。")
    counts, weights, cartan, lower_bounds = check_background()
    print(json.dumps({
        "base": BASE,
        "plaquettes_checked": check_periodic_plaquettes(13),
        "zero_counts": counts,
        "flavor_weights": weights,
        "cartan_kinetic": cartan,
        "null_line_D_squared_lower_over_pi_squared": list(map(str, lower_bounds)),
        "filter_cases": [check_filter(p, k) for p, k in ((13, 1), (5, 1), (5, 2), (7, 2))],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
