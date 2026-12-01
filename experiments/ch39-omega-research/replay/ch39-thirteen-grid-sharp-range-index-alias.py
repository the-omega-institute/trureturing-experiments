"""Exact certificates for the four-band thirteen-grid alias and its gapped phases."""

import json
from math import comb, gcd, lcm


GRID_SIDE = 13
BERNSTEIN_CELLS = 128


def support(coefficients):
    return {mode: coefficient for mode, coefficient in coefficients.items() if coefficient}


def on_grid(coefficients):
    residues = {}
    for mode, coefficient in coefficients.items():
        residue = mode % GRID_SIDE
        residues[residue] = residues.get(residue, 0) + coefficient
    return support(residues)


def check_full_matrix_alias(a, b):
    # Coefficients of b*p_t, where t=a/b. The second axis is the only
    # modified Pauli factor, and only its x and z components change.
    p = support({3: b, 6: a, -7: -a})
    modes = p.keys() | {-mode for mode in p}
    twice_real = support({mode: p.get(mode, 0) + p.get(-mode, 0) for mode in modes})
    twice_i_imag = support({mode: p.get(mode, 0) - p.get(-mode, 0) for mode in modes})
    assert on_grid(twice_real) == on_grid({3: b, -3: b})
    assert on_grid(twice_i_imag) == on_grid({3: b, -3: -b})
    return max(abs(mode) for mode in modes)


def cayley(polynomial):
    """Return (1-s)^degree P((1+s)/(1-s)), in ascending order."""
    degree = max(polynomial)
    coefficients = [0] * (degree + 1)
    for power, coefficient in polynomial.items():
        for plus in range(power + 1):
            for minus in range(degree - power + 1):
                coefficients[plus + minus] += (
                    coefficient * comb(power, plus) * comb(degree - power, minus)
                    * (-1)**minus
                )
    assert coefficients[-1] != 0  # P(-1) != 0.
    return coefficients


def disk_count(a, b, c):
    polynomial = support({13: a, 10: b, 7: -b * c, 0: -a})
    coefficients = cayley(polynomial)
    descending = coefficients[::-1]
    upper = descending[::2]
    lower = descending[1::2]
    lower += [0] * (len(upper) - len(lower))
    pivots = [upper[0], lower[0]]
    for _ in range(len(coefficients) - 2):
        pivot = lower[0]
        assert pivot != 0
        sign = 1 if pivot > 0 else -1
        row = [
            sign * (pivot * upper_entry - upper[0] * lower_entry)
            for upper_entry, lower_entry in zip(upper[1:], lower[1:])
        ] + [0]
        assert row[0] != 0
        divisor = gcd(*row)
        upper, lower = lower, [entry // divisor for entry in row]
        pivots.append(lower[0])
    signs = ''.join('+' if pivot > 0 else '-' for pivot in pivots)
    right_half_plane = sum(left != right for left, right in zip(signs, signs[1:]))
    return len(coefficients) - 1 - right_half_plane, signs


def norm_squared_polynomial(a, b, c):
    """Return |b*(p_t-c)|^2 as an integer polynomial in x=z+z^(-1)."""
    coefficients = {3: b, 6: a, -7: -a, 0: -b * c}
    laurent = [0] * 14
    for left, left_coefficient in coefficients.items():
        for right, right_coefficient in coefficients.items():
            if left >= right:
                laurent[left - right] += left_coefficient * right_coefficient

    polynomial = [laurent[0]] + [0] * 13
    previous, current = [2], [0, 1]  # z^n + z^(-n), for n=0 and n=1.
    for coefficient in laurent[1:]:
        for power, value in enumerate(current):
            polynomial[power] += coefficient * value
        following = [0] + current
        for power, value in enumerate(previous):
            following[power] -= value
        previous, current = current, following
    return polynomial


def minimum_scaled_bernstein_coefficient(polynomial):
    layers = BERNSTEIN_CELLS
    degree = len(polynomial) - 1
    binomials = [comb(degree, power) for power in range(degree + 1)]
    scale = lcm(*binomials)
    minimum_by_cell = []
    for cell in range(layers):
        left = -2 * layers + 4 * cell
        # Substitute x=(left+4u)/layers, then clear layers**degree.
        powers = [
            sum(
                polynomial[k] * comb(k, j) * left**(k - j) * layers**(degree - k)
                for k in range(j, degree + 1)
            ) * 4**j
            for j in range(degree + 1)
        ]
        minimum_by_cell.append(min(
            sum(powers[j] * comb(i, j) * (scale // binomials[j]) for j in range(i + 1))
            for i in range(degree + 1)
        ))
    return min(minimum_by_cell)


def check_transitions():
    # (cos(7u)/cos(u))-2 = (x+1)(x^2-2x)-1, x=2*cos(2u).
    # On -1<=x<=0, (1-y)(y+2)y <= 3y(1-y) <= 3/4, y=-x.
    # At z=-1, p_t=-1+2t, giving endpoint crossings at 1/2 and 3/2.
    # The other positive crossing has 1/t = 2*cos(2*pi/7).
    def scaled_transition_polynomial(numerator, denominator):
        return (
            numerator**3 + 2 * numerator**2 * denominator
            - numerator * denominator**2 - denominator**3
        )

    assert scaled_transition_polynomial(801, 1000) < 0
    assert scaled_transition_polynomial(802, 1000) > 0
    assert 2 * 1000 < 3 * 801 < 3 * 802 < 3 * 1000


def main():
    assert len({mode % GRID_SIDE for mode in range(-6, 7)}) == GRID_SIDE
    assert 6 % GRID_SIDE == -7 % GRID_SIDE and 6 != -7

    witnesses = []
    for a, b, gap_denominator, expected_counts in (
        (0, 1, 1, (10, 7)),
        (2, 3, 16, (9, 7)),
        (1, 1, 16, (7, 7)),
        (2, 1, 5, (7, 6)),
    ):
        coordinate_range = check_full_matrix_alias(a, b)
        assert coordinate_range == (7 if a else 3)
        counts, routh_signs = zip(*(disk_count(a, b, c) for c in (0, 2)))
        assert counts == expected_counts
        # For t=0 the nearest-neighbor norm bound gives the exact gap 2.
        bernstein_minima = []
        if a:
            for c in (0, 2):
                polynomial = [
                    gap_denominator**2 * coefficient
                    for coefficient in norm_squared_polynomial(a, b, c)
                ]
                polynomial[0] -= b**2
                minimum = minimum_scaled_bernstein_coefficient(polynomial)
                assert minimum > 0
                bernstein_minima.append(minimum)
        windings = [count - 7 for count in counts]
        degree = windings[0] - windings[1]
        witnesses.append({
            't': f'{a}/{b}' if b != 1 else str(a),
            'coordinate_range': coordinate_range,
            'disk_counts_at_0_and_2': counts,
            'routh_first_column_signs_at_0_and_2': routh_signs,
            'scaled_bernstein_minima_at_0_and_2': bernstein_minima,
            'windings_about_0_and_2': windings,
            'ground_line_chern_periods_12_and_34': [1, degree],
            'first_chern_class_square_integral': 2 * degree,
            'spin_dirac_index': degree,
            'ground_gap_bound': f'>{2}/{gap_denominator}' if a else '=2',
        })

    check_transitions()
    print(json.dumps({
        'grid_shape': [GRID_SIDE] * 4,
        'identical_full_sampled_hamiltonians': True,
        'last_unique_coordinate_range': 6,
        'first_ambiguous_coordinate_range': 7,
        'bernstein_cells': BERNSTEIN_CELLS,
        'transitions': [
            {'t': '1/2', 'k3': ['pi'], 'k4': '0'},
            {'t': 't*', 'k3': ['-3*pi/7', '3*pi/7'], 'k4': '0'},
            {'t': '3/2', 'k3': ['pi'], 'k4': 'pi'},
        ],
        't*_polynomial': 't^3 + 2*t^2 - t - 1',
        't*_isolating_interval': ['801/1000', '802/1000'],
        'gapped_intervals': ['[0, 1/2)', '(1/2, t*)', '(t*, 3/2)', '(3/2, 2]'],
        'witnesses': witnesses,
    }, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
