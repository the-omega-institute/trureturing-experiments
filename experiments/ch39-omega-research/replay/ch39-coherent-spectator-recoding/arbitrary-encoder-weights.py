"""Exact endpoint and public-weight certificate for arbitrary CPTP branches."""

import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations, permutations, product

PAYLOAD = range(4)
CUT = range(8)
PAULIS = (1, 2, 3)
POWERS_I = ((1, 0), (0, 1), (-1, 0), (0, -1))
COEFFICIENTS = (Q(6, 41), Q(6, 41), Q(23, 164))
H = (-30, 64, 64, 66)
MU = Q(5, 11)
C = 1 - MU**2
SINGLET = Q(153, 328)
SCALAR_CAP = Q(73, 128)
P_MAX = Q(13967, 100000)
R_MIN = 1 - 2 * P_MAX
LOW_PLANE = (Q(89889, 250000), Q(13967, 50000), Q(-1469, 25000))
HIGH_PLANE = (SCALAR_CAP, Q(0), Q(-7, 25))
GAP_LOWER = Q(1, 130000)

# Evaluated from the pinned #3689 physical_target and #3701 pauli_target.
PAYLOAD_NUMERATORS_SHA256 = "660180c8cab051fb4460cd4f21d078b6b33fb472d2b5bd02dd0b2e30df83652b"
DECODED_OUTPUTS_SHA256 = "3caab113ef80c975e85317c70ca3697bc42e8e8865e57ff920625f4cfec30e0c"


def pauli_action(axis, bit_position, index):
    """Return the output basis index and power of i on a computational ket."""
    bit = (index >> bit_position) & 1
    if axis == 3:
        return index, 2 * bit
    return index ^ (1 << bit_position), (1 + 2 * bit) if axis == 2 else 0


def calibrated_bell_columns():
    # Each column has an implicit factor 1/sqrt(2). Values are powers of i.
    singlet = {1: 3, 2: 1}
    bell = [singlet]
    for axis in PAULIS:
        column = {}
        for index, exponent in singlet.items():
            row, phase = pauli_action(axis, 0, index)
            column[row] = (exponent + phase - 1) % 4
        bell.append(column)
    return bell


def payload_choi(bell):
    signs = {}
    for axis, bit, x, a in product(PAULIS, range(2), PAYLOAD, PAYLOAD):
        terms = []
        for index, exponent in bell[x].items():
            row, phase = pauli_action(axis, bit, index)
            if row in bell[a]:
                terms.append(POWERS_I[(exponent + phase - bell[a][row]) % 4])
        assert sum(term[0] for term in terms) == 0
        imaginary_twice = sum(term[1] for term in terms)
        assert abs(imaginary_twice) == 2 * int(a == (x ^ axis))
        if a == (x ^ axis):
            signs[axis, bit, x] = imaginary_twice // 2

    choi = [[Q(int(row == col), 4) for col in range(16)] for row in range(16)]
    for axis, coefficient in zip(PAULIS, COEFFICIENTS):
        for x, y in product(PAYLOAD, repeat=2):
            left_x, left_y = signs[axis, 1, x], signs[axis, 1, y]
            right_x, right_y = signs[axis, 0, x], signs[axis, 0, y]
            # The Paulis are i times real skew matrices L,R in the Bell chart.
            # Apply the real correction +coefficient * [L,[R,|x><y|]] / 4.
            choi[5 * x][5 * y] -= coefficient * (left_x * right_x + left_y * right_y) / 4
            row, col = 4 * x + (x ^ axis), 4 * y + (y ^ axis)
            choi[row][col] += coefficient * (left_x * right_y + right_x * left_y) / 4
    return choi


def determinant(block, subset):
    total = 0
    for columns in permutations(subset):
        inversions = sum(first > second for first, second in combinations(columns, 2))
        term = (-1)**inversions
        for row, col in zip(subset, columns):
            term *= block[row][col]
        total += term
    return total


def choi_sector_ranks(choi):
    for (x, a), (y, b) in product(product(PAYLOAD, repeat=2), repeat=2):
        value = choi[4 * x + a][4 * y + b]
        assert value == choi[4 * y + b][4 * x + a]
        if (x ^ a) != (y ^ b):
            assert value == 0
    ranks = []
    for shift in PAYLOAD:
        indices = [4 * x + (x ^ shift) for x in PAYLOAD]
        block = [[choi[row][col] for col in indices] for row in indices]
        rank = 0
        for size in range(1, 5):
            minors = [determinant(block, subset) for subset in combinations(PAYLOAD, size)]
            assert min(minors) >= 0
            if max(minors) > 0:
                rank = size
        ranks.append(rank)
    return ranks


def decoded_cut_outputs(choi, bell):
    """Transform the Choi action to physical matrix units and tensor with id_S."""
    bell_rows = [
        [(column, entries[row]) for column, entries in enumerate(bell) if row in entries]
        for row in PAYLOAD
    ]
    payload_outputs = {}
    for x, y, a, b in product(PAYLOAD, repeat=4):
        real, imaginary = Q(0), Q(0)
        for (i, phase_x), (j, phase_y), (k, phase_a), (l, phase_b) in product(
            bell_rows[x], bell_rows[y], bell_rows[a], bell_rows[b]
        ):
            # U^dagger |x><y| U on input and U (...) U^dagger on output.
            re, im = POWERS_I[(-phase_x + phase_y + phase_a - phase_b) % 4]
            entry = choi[4 * i + k][4 * j + l] / 4
            real += re * entry
            imaginary += im * entry
        assert imaginary == 0
        payload_outputs[x, y, a, b] = str(real)

    return [
        [
            payload_outputs[x // 2, y // 2, a // 2, b // 2]
            if (x % 2, y % 2) == (a % 2, b % 2) else "0"
            for a, b in product(CUT, repeat=2)
        ]
        for x, y in product(CUT, repeat=2)
    ]


def verify_endpoint():
    bell = calibrated_bell_columns()
    choi = payload_choi(bell)
    numerators = [[328 * value for value in row] for row in choi]
    assert all(value.denominator == 1 for row in numerators for value in row)
    canonical_payload = [[int(value) for value in row] for row in numerators]
    payload_bytes = json.dumps(canonical_payload, separators=(",", ":")).encode()
    assert hashlib.sha256(payload_bytes).hexdigest() == PAYLOAD_NUMERATORS_SHA256
    assert all(sum(choi[4 * x + a][4 * y + a] for a in PAYLOAD) == int(x == y)
               for x, y in product(PAYLOAD, repeat=2))
    assert all(sum(row[5 * x] * H[x] for x in PAYLOAD) == 0 for row in choi)
    ranks = choi_sector_ranks(choi)
    assert ranks == [3, 4, 4, 4] and choi[0][0] == SINGLET

    decoded_outputs = decoded_cut_outputs(choi, bell)
    decoded_bytes = json.dumps(decoded_outputs).encode()
    assert hashlib.sha256(decoded_bytes).hexdigest() == DECODED_OUTPUTS_SHA256
    return {
        "sites_ABS": [0, 32, 16],
        "payload_choi_entries_checked": 256,
        "payload_choi_numerators_denominator": 328,
        "payload_choi_numerators_sha256": PAYLOAD_NUMERATORS_SHA256,
        "payload_xor_sector_ranks": ranks,
        "payload_choi_rank": sum(ranks),
        "bell_kernel": list(H),
        "singlet_return": str(choi[0][0]),
        "decoded_matrix_units_checked": len(decoded_outputs),
        "spectator_off_diagonal_units": sum(x % 2 != y % 2 for x, y in product(CUT, repeat=2)),
        "decoded_matrix_unit_outputs_sha256": DECODED_OUTPUTS_SHA256,
    }


def f(t):
    return (1 - t) / (1 - C * t)


def verify_r450(target):
    assert MU == abs(Q(H[0], 66)) and max(map(abs, H)) == 66
    assert C == Q(96, 121)
    assert (1 + MU**2) / (1 + MU)**2 == SCALAR_CAP
    intercept = SCALAR_CAP - Q(1, 4)
    linear = Q(1, 4) - C * intercept - 1
    quadratic = 1 - C / 4
    assert (quadratic, linear, intercept) == (Q(97, 121), Q(-243, 242), Q(41, 128))
    discriminant = linear**2 - 4 * quadratic * intercept
    assert quadratic > 0 and discriminant == Q(-8825, 468512)
    p = Q(13, 100)
    assert (1 - p) * f(Q(1, 2)) / 4 > SCALAR_CAP / 4
    upper = SCALAR_CAP / 2 + 7 * p / 8 + p**2 / 2 + p * f(Q(1, 2) - p) / 2
    assert upper == Q(159103049, 341920000)
    assert target - upper == Q(15994991, 14018720000)
    return {
        "pair_scalar_cap_per_dimension": str(SCALAR_CAP),
        "endpoint_quadratic_discriminant": str(discriminant),
        "excluded_weight_at_or_below": str(p),
        "singlet_upper_in_excluded_range": str(upper),
        "target_minus_upper": str(target - upper),
    }


def edge_polynomials(ratio, plane):
    a, b, c = plane
    edges = (
        (1 + ratio * MU**2, a, b),
        (ratio + MU**2, a + b, -b),
        (1, a + c, b - c),
        (ratio, a + c, -c),
    )
    # Multiply the affine majorant minus k*t*f(t) by 1-C*t.
    return [(k - C * slope, slope - C * intercept - k, intercept)
            for k, intercept, slope in edges]


def shifted_gap_polynomial(target, p):
    a, b, c = LOW_PLANE
    da, db, dc = ((high - low) / (1 - R_MIN)
                  for low, high in zip(LOW_PLANE, HIGH_PLANE))
    intercept, slope = a + c * p, da + dc * p
    constant = 4 * R_MIN * (1 - p) * (target - p - b / 4) - (1 + R_MIN) * intercept
    linear = (4 * (1 - p) * (target - p) - (1 - p) * (b + R_MIN * db)
              - intercept - (1 + R_MIN) * slope)
    return constant, linear, -(1 - p) * db - slope


def verify_r451(target):
    discriminants = []
    for ratio, plane in ((R_MIN, LOW_PLANE), (Q(1), HIGH_PLANE)):
        polynomials = edge_polynomials(ratio, plane)
        disc = [linear**2 - 4 * quad * constant for quad, linear, constant in polynomials]
        assert all(quad > 0 for quad, _, _ in polynomials) and max(disc) <= 0
        discriminants.append(list(map(str, disc)))

    assert 0 < R_MIN < 1
    assert min(plane[0] + plane[2] for plane in (LOW_PLANE, HIGH_PLANE)) > 0
    correction = P_MAX**2 / ((1 - P_MAX) * (1 + R_MIN))
    constant, linear, quadratic = shifted_gap_polynomial(target - correction, P_MAX)
    assert quadratic > 0 and linear**2 < 4 * quadratic * constant
    gap = (constant - linear**2 / (4 * quadratic)) / (4 * (1 - P_MAX))
    assert gap > GAP_LOWER
    assert 16 * P_MAX > 2
    return {
        "excluded_weight_at_or_below": str(P_MAX),
        "complement_ratio_lower": str(R_MIN),
        "edge_discriminants_by_ratio_endpoint": discriminants,
        "operator_correction_upper": str(correction),
        "gap_polynomial_coefficients_constant_first": list(map(str, (constant, linear, quadratic))),
        "certified_gap_lower": str(GAP_LOWER),
        "singlet_upper_on_excluded_range": str(target - GAP_LOWER),
    }


def verify_compressed_trine(target):
    # The off-diagonal coordinate is in units of sqrt(3).
    trine = (
        (Q(1), Q(0), Q(0)),
        (Q(1, 4), Q(-1, 4), Q(3, 4)),
        (Q(1, 4), Q(1, 4), Q(3, 4)),
    )
    assert tuple(map(sum, zip(*trine))) == (Q(3, 2), Q(0), Q(3, 2))
    for diagonal_a, off_diagonal, diagonal_b in trine:
        assert diagonal_a + diagonal_b == 1
        assert diagonal_a * diagonal_b == 3 * off_diagonal**2
        assert min(diagonal_a, diagonal_b) >= 0

    probability = Q(1, 3)
    encoder_active = Q(2, 3)
    assert 2 * encoder_active == 4 * probability
    outcomes = {}
    for mix, expected_return in ((Q(71, 82), target), (Q(1), Q(1, 2))):
        active = (1 + mix) / 3
        inactive = (1 - mix) / 3
        assert 0 <= inactive <= active <= 1 <= 4 * probability
        assert active <= f(encoder_active) and inactive <= f(Q(0))
        assert encoder_active <= f(active)
        assert 2 * (active + inactive) == 4 * probability
        overlap = 2 * encoder_active * active
        singlet_return = 3 * overlap / (16 * probability)
        assert singlet_return == expected_return
        outcomes[str(mix)] = str(singlet_return)
    return outcomes


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    endpoint = verify_endpoint()
    target = Q(endpoint["singlet_return"])
    receipt = {
        "endpoint": endpoint,
        "r450": verify_r450(target),
        "r451": verify_r451(target),
        "compressed_trine": verify_compressed_trine(target),
    }
    print(json.dumps(receipt, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
