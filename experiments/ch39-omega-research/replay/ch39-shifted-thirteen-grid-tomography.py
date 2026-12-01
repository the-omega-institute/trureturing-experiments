"""Exact replay for range-seven tomography on shifted thirteen grids."""

from collections import Counter, defaultdict
from itertools import combinations, product
import json
from math import comb, gcd


SIDE = 13
WEIGHTS = (1, 2, 4, 8)
SHIFTS = 16


def root_sum(order, exponents):
    """Return integer coefficients in the power basis modulo Phi_order."""
    counts = [0] * order
    for exponent in exponents:
        counts[exponent % order] += 1
    if order == SIDE:  # Phi_13(x) = 1 + x + ... + x^12.
        return tuple(count - counts[-1] for count in counts[:-1])
    assert order == SHIFTS  # Phi_16(x) = x^8 + 1.
    return tuple(counts[i] - counts[i + 8] for i in range(8))


def check_tomography():
    for difference in range(SIDE):
        total = root_sum(SIDE, (m * difference for m in range(SIDE)))
        assert total == ((SIDE if difference == 0 else 0),) + (0,) * 11

    blocks = defaultdict(list)
    for mode in product(range(-7, 8), repeat=4):
        residue = tuple((n + 6) % SIDE - 6 for n in mode)
        column = sum(w * ((n - r) // SIDE) for n, r, w in zip(mode, residue, WEIGHTS))
        blocks[residue].append(column % SHIFTS)

    gram = []
    for difference in range(SHIFTS):
        total = root_sum(SHIFTS, (j * difference for j in range(SHIFTS)))
        assert total == ((SHIFTS if difference == 0 else 0),) + (0,) * 7
        gram.append(total)
    for columns in blocks.values():
        for a, left in enumerate(columns):
            for b, right in enumerate(columns):
                assert gram[(right - left) % SHIFTS] == gram[0 if a == b else 1]

    sizes = Counter(map(len, blocks.values()))
    assert sizes == {1: 14641, 2: 10648, 4: 2904, 8: 352, 16: 16}
    columns = blocks[(6,) * 4]
    conjugate_columns = blocks[(-6,) * 4]
    assert set(columns) == {(-column) % SHIFTS for column in conjugate_columns}
    # On the first fifteen grids use c_q = zeta_16^(-15 * column).
    for row in range(SHIFTS):
        value = root_sum(SHIFTS, ((row - 15) * column for column in columns))
        assert value == ((SHIFTS if row == 15 else 0),) + (0,) * 7
    return sizes


def cayley_routh_counts():
    """Give integer Routh signs and disk counts for P_c at t=1."""
    degree = 13
    results = []
    for c in (0, 2):
        # P_c(z) = z^13 + z^10 - c*z^7 - 1.
        coefficients = [0] * (degree + 1)
        for power, coefficient in ((13, 1), (10, 1), (7, -c), (0, -1)):
            for plus in range(power + 1):
                for minus in range(degree - power + 1):
                    coefficients[plus + minus] += (
                        coefficient * comb(power, plus) * comb(degree - power, minus)
                        * (-1)**minus
                    )
        assert coefficients[-1] != 0  # P_c(-1) is nonzero.
        assert sum(coefficients) == 2**degree  # No spurious root at s=1.
        descending = coefficients[::-1]
        upper, lower = descending[::2], descending[1::2]
        pivots = [upper[0], lower[0]]
        for _ in range(degree - 1):
            pivot = lower[0]
            assert pivot
            direction = 1 if pivot > 0 else -1
            row = [
                direction * (pivot * u - upper[0] * v)
                for u, v in zip(upper[1:], lower[1:])
            ] + [0]
            assert row[0]
            divisor = gcd(*row)
            upper, lower = lower, [entry // divisor for entry in row]
            pivots.append(lower[0])
        signs = "".join("+" if pivot > 0 else "-" for pivot in pivots)
        changes = sum(a != b for a, b in zip(signs, signs[1:]))
        results.append((signs, degree - changes))
    assert results == [("+-+++++-++-+++", 7), ("--+++-+---+++-", 7)]
    return results


def check_index_bounds():
    # The corner residue (6,6) and its conjugate each have four modes.
    corner = set(product((6, -7), repeat=2))
    reflected = {(-x, -y) for x, y in corner}
    assert len(corner) == 4 and corner.isdisjoint(reflected)
    assert {(x % SIDE, y % SIDE) for x, y in corner} == {(6, 6)}
    assert {(x % SIDE, y % SIDE) for x, y in reflected} == {(7, 7)}

    # Values of the unperturbed mass and the oriented Jacobian at sin x=sin y=0.
    corners = [(cx + cy - 2, cx * cy) for cx, cy in product((1, -1), repeat=2)]
    assert corners == [(0, 1), (-2, -1), (-2, -1), (-4, 1)]

    masks = [mask for mask in product((0, 1), repeat=4) if sum(mask) <= 2]
    assert len(masks) == 11
    for i, j in combinations(range(4), 2):
        face = [mask for mask in masks if sum(mask) == mask[i] + mask[j]]
        nodes = {
            (2 * m_i + mask[i], 2 * m_j + mask[j])
            for mask in face
            for m_i, m_j in product(range(SIDE), repeat=2)
        }
        assert nodes == set(product(range(2 * SIDE), repeat=2))
    assert len({mode % (2 * SIDE) for mode in range(-7, 8)}) == 15
    return [len(corner), len(masks)]


def main():
    sizes = check_tomography()
    # Reduce z^6 - z^-7 on grids with z^13 = 1 or -1.
    quotient, residue = divmod(-7, SIDE)
    assert (quotient, residue) == (-1, 6)
    # z^6 - z^-7 reduces to the following multiples of z^6.
    unshifted, half_twist = (1 - twist**(-quotient) for twist in (1, -1))
    assert 2 * 6 + 1 == SIDE  # m_3=6 gives the sample z=-1.
    assert unshifted == 0 and half_twist == 2
    # At k_1=k_2=k_4=0, H_11=1+Re(p_t) and z=-1.
    assert 1 + (-1)**3 == 0 and (-1)**residue == 1

    routh = cayley_routh_counts()
    at_zero = (10, 7)  # z^7(z^3-c), for c=0 and c=2.
    at_one = tuple(count for _, count in routh)
    indices = [counts[0] - counts[1] for counts in (at_zero, at_one)]
    assert indices == [3, 0]
    print(json.dumps({
        "alias_size_histogram": sizes,
        "grids_for_matrix_recovery": SHIFTS,
        "twist_direction": WEIGHTS,
        "squared_singular_value": SHIFTS * SIDE**4,
        "matrix_recovery_condition_number": 1,
        "family_grids": 1,
        "family_diagonal_slope_at_half_twist": half_twist,
        "family_unshifted_witness_indices_at_t_0_and_1": indices,
        "family_t_1_routh_signs_and_disk_counts": routh,
        "general_lowest_line_index_grid_bounds": check_index_bounds(),
    }, indent=2))


if __name__ == "__main__":
    main()
