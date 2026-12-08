import json
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt, lcm
from pathlib import Path

import numpy as np


identity = np.eye(2, dtype=complex)
axes = [identity, np.array([[0, 1], [1, 0]]),
        np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
labels = list(product(range(4), repeat=2))[1:]
pauli = np.array([np.kron(axes[left], axes[right]) for left, right in labels])
unit = np.eye(4, dtype=complex)
contexts = []
for a, b, c in combinations(range(15), 3):
    for sign in (-1, 1):
        if np.array_equal(pauli[a] @ pauli[b], sign * pauli[c]):
            contexts.append((a, b, c, sign))
assert len(contexts) == 15

# The sum is four times the sum of all forbidden joint projections.
# The entries in this initial assembly are Gaussian integers of small magnitude.
sign_patterns = np.array(list(product((-1, 1), repeat=15)), dtype=np.int64)
forbidden = np.zeros((len(sign_patterns), 4, 4), dtype=complex)
for a, b, c, sign in contexts:
    bad = sign_patterns[:, a] * sign_patterns[:, b] * sign_patterns[:, c] != sign
    sign_a = sign_patterns[bad, a, None, None]
    sign_b = sign_patterns[bad, b, None, None]
    forbidden[bad] += unit - sign_a * pauli[a] - sign_b * pauli[b] + sign * sign_a * sign_b * pauli[c]
real = forbidden.real.astype(np.int64)
imag = forbidden.imag.astype(np.int64)
assert np.array_equal(forbidden, real + 1j * imag)

# Compute Hermitian determinants in integer real and imaginary parts.
def determinants(real, imag):
    det_real = np.zeros(len(real), dtype=real.dtype)
    det_imag = np.zeros_like(det_real)
    for order in permutations(range(real.shape[1])):
        parity = (-1) ** sum(a > b for a, b in combinations(order, 2))
        term_real = np.ones_like(det_real)
        term_imag = np.zeros_like(det_real)
        for row, column in enumerate(order):
            a = real[:, row, column]
            b = imag[:, row, column]
            term_real, term_imag = term_real * a - term_imag * b, term_real * b + term_imag * a
        det_real += parity * term_real
        det_imag += parity * term_imag
    assert not det_imag.any()
    return det_real


det_real = determinants(real, imag)
assert (det_real >= 0).all()
singular = {tuple(row) for row in sign_patterns[det_real == 0]}
bad_counts = np.trace(real[det_real > 0], axis1=1, axis2=2) // 4
scaled_real = 8 * real[det_real > 0] - bad_counts[:, None, None] * np.eye(4, dtype=np.int64)
scaled_imag = 8 * imag[det_real > 0]
for size in range(1, 5):
    assert (determinants(scaled_real[:, :size, :size], scaled_imag[:, :size, :size]) > 0).all()
print('PASS. For a nonsingular sum with n forbidden results, its fourfold sum has least eigenvalue above n/8.')

# The Hadamard numerator is used with squared normalization two.
hadamard = np.array([[1, 1], [1, -1]])
phase = np.diag([1, 1j])
cnot = unit[:, (0, 1, 3, 2)]
cliffords = [(np.kron(gate, identity), norm) for gate, norm in ((hadamard, 2), (phase, 1))]
cliffords += [(np.kron(identity, gate), norm) for gate, norm in ((hadamard, 2), (phase, 1))]
cliffords.append((cnot, 1))
permutations_with_sign = []
for gate, norm in cliffords:
    permutation = []
    for word in pauli:
        image = gate @ word @ gate.conj().T / norm
        match = [(target, sign) for target, other in enumerate(pauli) for sign in (-1, 1)
                 if np.array_equal(image, sign * other)]
        assert len(match) == 1
        permutation.append(match[0])
    permutations_with_sign.append(permutation)

initial_signs = (1,) * 15
initial_high = tuple(0 in label for label in labels)
orbit = {initial_signs: initial_high}
search = [initial_signs]
for signs in search:
    high = orbit[signs]
    for transform in permutations_with_sign:
        next_signs = [0] * 15
        next_high = [False] * 15
        for source, (target, sign) in enumerate(transform):
            next_signs[target] = sign * signs[source]
            next_high[target] = high[source]
        key = tuple(next_signs)
        if key in orbit:
            assert orbit[key] == tuple(next_high)
        else:
            orbit[key] = tuple(next_high)
            search.append(key)
assert len(orbit) == 640 and set(orbit) == singular

# Express all possible first-letter overlaps using b in [1,sqrt(3)].
# Every Pauli expectation is its assigned sign times either 1/3 or b/3.
trigrams = list(product((-1, 1), repeat=3))
letters = [(left, right) for left, right in product(trigrams, repeat=2)
           if left[0] == 1 and sum(a != b for a, b in zip(left, right)) == 1]
guard_cases = set()
for signs, high in orbit.items():
    for left, right in letters:
        reflected = (right[0], -right[1], right[2])
        low_real = high_real = low_imag = high_imag = 0
        high_real_count = high_imag_count = 0
        for (a, b), sign, is_high in zip(labels, signs, high):
            if a and b:
                term = sign * left[a - 1] * reflected[b - 1]
                if is_high:
                    high_real += term
                    high_real_count += 1
                else:
                    low_real += term
            else:
                term = sign * (reflected[b - 1] if b else -left[a - 1])
                if is_high:
                    high_imag += term
                    high_imag_count += 1
                else:
                    low_imag += term

        case = ((high_real, 3 - low_real, high_real_count, 9),
                (high_imag, -low_imag, high_imag_count, 6))
        guard_cases.add(case)


def guard_interval(case, radii):
    lower, upper = Fraction(1), Fraction(2)
    for (slope, offset, _, _), radius in zip(case, radii):
        if slope == 0:
            if abs(offset) > radius:
                return None
            continue
        start, finish = sorted(((offset - radius) / slope, (offset + radius) / slope))
        lower, upper = max(lower, start), min(upper, finish)
    return (lower, upper) if lower <= upper and lower**2 <= 3 else None


assert all(guard_interval(case, (Fraction(99, 100),) * 2) is None for case in guard_cases)
print('PASS. All 640 saturation families stay farther than 33/400 from the guard in at least one quadrature.')


def square_root_upper(value):
    denominator = 10**6
    numerator = isqrt((value.numerator * denominator**2) // value.denominator)
    return Fraction(numerator + 1, denominator)


def weakened_guard_intervals(delta, guard_tolerance):
    intervals = {}
    for case in guard_cases:
        radii = [3 * square_root_upper(count * (12 * delta + 22 * delta**2))
                 + 6 * (terms - count) * delta + 12 * guard_tolerance
                 for _, _, count, terms in case]
        intervals[case] = guard_interval(case, radii)
    return intervals


delta = Fraction(1, 400)
guard_tolerance = Fraction(1, 300)
assert 3 * delta < Fraction(1, 8)
assert all(interval is None for interval in weakened_guard_intervals(delta, guard_tolerance).values())
print('PASS. No common first letter within 1/300 in both quadratures when all Pauli magnitudes are at least 1/3 - 1/400.')

# A common orthogonal Clifford rotation takes any of the 24 admissible
# trigram pairs at the registered lift to the pair at address 2.
guard_pairs = {(left, right) for left, right in product(trigrams, repeat=2)
               if sum(a != b for a, b in zip(left, right)) == 1}
canonical_left, canonical_right = (1, -1, -1), (-1, -1, -1)
oriented_images = set()
for order in permutations(range(3)):
    parity = (-1) ** sum(a > b for a, b in combinations(order, 2))
    for flips in trigrams:
        if flips[0] * flips[1] * flips[2] != parity:
            continue
        oriented_images.add(tuple(tuple(flips[j] * vector[order[j]] for j in range(3))
                                  for vector in (canonical_left, canonical_right)))
assert oriented_images == guard_pairs

reflected_right = (-1, 1, -1)
guard_coefficients = np.zeros((2, 15), dtype=np.int64)
for index, (a, b) in enumerate(labels):
    if a and b:
        guard_coefficients[0, index] = canonical_left[a-1] * reflected_right[b-1]
    else:
        guard_coefficients[1, index] = reflected_right[b-1] if b else -canonical_left[a-1]

certificate = json.loads(Path(__file__).with_name('native-quotient-first-guard-duals.json').read_text())
precision = certificate['precision']
rows = np.array(certificate['rows'], dtype=np.int64)
assert precision == 1000000 and rows.shape == (640, 18)
mask, shifts, weights = rows[:, 0], rows[:, 1:3], rows[:, 3:]
assert len(set(mask)) == len(mask) and set(mask) == {
    sum(int(sign == 1) << j for j, sign in enumerate(pattern)) for pattern in orbit}
assert (weights >= 0).all() and (weights.sum(axis=1) == precision).all()
signs = 2 * ((mask[:, None] >> np.arange(15)) & 1) - 1
coefficients = weights * signs + shifts @ guard_coefficients
trace_slack = 3 * precision // 10 + shifts[:, 0]
# Multiplying by 625 allows a guard tolerance of 1/1250 in each quadrature.
matrix_real = -625 * np.einsum('bi,ijk->bjk', coefficients, pauli.real.astype(np.int64))
matrix_imag = -625 * np.einsum('bi,ijk->bjk', coefficients, pauli.imag.astype(np.int64))
diagonal = 625 * trace_slack - 2 * abs(shifts).sum(axis=1)
matrix_real += diagonal[:, None, None] * np.eye(4, dtype=np.int64)
for size in range(1, 5):
    assert (determinants(matrix_real[:, :size, :size].astype(object),
                         matrix_imag[:, :size, :size].astype(object)) > 0).all()
assert 3 * (Fraction(1, 3) - Fraction(3, 10)) < Fraction(1, 8)
print('PASS. All sign patterns exclude minimum Pauli magnitude 3/10, with 1/1250 first-guard error in each quadrature.')

# Six-phase calibration of a purely imaginary local Pauli overlap
# requires its magnitude to exceed 23/20 times the desired real score.
assert 23**2 * 3 < 40**2
local = np.array([0 in label for label in labels], dtype=np.int64)
context_count = np.trace(real, axis1=1, axis2=2) // 4
mixed_count = np.zeros(len(sign_patterns), dtype=np.int64)
for a, b, c, multiplier in contexts:
    local_count = local[a] + local[b] + local[c]
    assert local_count in (0, 2)
    if local_count:
        mixed_count += sign_patterns[:, a] * sign_patterns[:, b] * sign_patterns[:, c] != multiplier
score_ceiling = 40 * context_count - 21 * mixed_count
score_real = 250 * real - score_ceiling[:, None, None] * np.eye(4, dtype=np.int64)
score_imag = 250 * imag
excluded = np.ones(len(sign_patterns), dtype=bool)
for size in range(1, 5):
    excluded &= determinants(score_real[:, :size, :size], score_imag[:, :size, :size]) > 0
assert {tuple(row) for row in sign_patterns[~excluded]} == singular


def opposite(unit):
    return tuple(-value for value in unit)


def projective_quaternion_product(left, right):
    w, x, y, z = left
    a, b, c, d = right
    scaled = (w*a - x*b - y*c - z*d, w*b + x*a + y*d - z*c,
              w*c - x*d + y*a + z*b, w*d + x*c - y*b + z*a)
    assert all(value % 2 == 0 for value in scaled)
    unit = tuple(value // 2 for value in scaled)
    return min(unit, opposite(unit))


def closure(indices):
    identity_pair = ((-2, 0, 0, 0),) * 2
    seen = {identity_pair}
    queue = [identity_pair]
    for left, right in queue:
        for index in indices:
            a, b = letters[index]
            endpoint = (projective_quaternion_product(left, (1, *a)),
                        projective_quaternion_product(right, (1, *b)))
            if endpoint not in seen:
                seen.add(endpoint)
                queue.append(endpoint)
    return seen


assert all(len(closure(pair)) == 12 for pair in combinations(range(12), 2))
generating = set()
for triple in combinations(range(12), 3):
    size = len(closure(triple))
    assert size in (12, 48)
    if size == 48:
        generating.add(triple)
assert len(generating) == 188

pair_index = {pair: i for i, pair in enumerate(letters)}
rotations = []
for order in permutations(range(3)):
    parity = (-1) ** sum(a > b for a, b in combinations(order, 2))
    for flips in trigrams:
        if flips[0] * flips[1] * flips[2] != parity:
            continue
        transformed = []
        for pair in letters:
            image = tuple(tuple(flips[j] * vector[order[j]] for j in range(3)) for vector in pair)
            if image[0][0] == -1:
                image = tuple(opposite(vector) for vector in image)
            transformed.append(pair_index[image])
        rotations.append(transformed)

remaining = set(generating)
representatives = []
while remaining:
    triple = min(remaining)
    representatives.append(triple)
    orbit_of_triple = {tuple(sorted(rotation[i] for i in triple)) for rotation in rotations}
    assert orbit_of_triple <= generating
    remaining -= orbit_of_triple
assert len(representatives) == 10

certificate = json.loads(Path(__file__).with_name('native-quotient-generating-guard-duals.json').read_text())
assert certificate['precision'] == precision
assert [tuple(triple) for triple, _ in certificate['triples']] == representatives
for triple, entries in certificate['triples']:
    guards = np.zeros((6, 15), dtype=np.int64)
    for k, index in enumerate(triple):
        left, right = letters[index]
        right = (right[0], -right[1], right[2])
        for j, (a, b) in enumerate(labels):
            if a and b:
                guards[2*k, j] = left[a-1] * right[b-1]
            else:
                guards[2*k+1, j] = right[b-1] if b else -left[a-1]

    rows = np.array(entries, dtype=np.int64)
    assert rows.shape == (640, 22) and set(rows[:, 0]) == set(mask)
    signs = 2 * ((rows[:, :1] >> np.arange(15)) & 1) - 1
    shifts, weights = rows[:, 1:7], rows[:, 7:]
    assert (weights >= 0).all() and (weights.sum(axis=1) > 0).all()
    coefficients = weights * signs + shifts @ guards
    matrix_real = -2500 * np.einsum('bi,ijk->bjk', coefficients, pauli.real.astype(np.int64))
    matrix_imag = -2500 * np.einsum('bi,ijk->bjk', coefficients, pauli.imag.astype(np.int64))
    diagonal = (35 * (weights @ (20 + 3*local)) + 2500 * shifts[:, ::2].sum(axis=1)
                - 4 * abs(shifts).sum(axis=1))
    matrix_real += diagonal[:, None, None] * np.eye(4, dtype=np.int64)
    for size in range(1, 5):
        assert (determinants(matrix_real[:, :size, :size].astype(object),
                             matrix_imag[:, :size, :size].astype(object)) > 0).all()

print('PASS. All 188 generating triples exclude six-phase score 7/25 with guard tolerance 1/2500 per quadrature.')

# Retain more sign patterns for the tighter threshold. Some certificates
# then require a phase choice at a half-unit label in addition to Pauli bounds.
def possible_sign_masks(threshold, local_factor=Fraction(23, 20)):
    general = 1 - 3*threshold
    mixed_discount = 2 * (local_factor - 1) * threshold
    denominator = lcm(general.denominator, mixed_discount.denominator)
    entry_bound = denominator * (int(np.max(abs(real) + abs(imag)))
                                 + 3 * int(context_count.max()))
    dtype = object if 24 * entry_bound**4 >= 2**63 else np.int64
    ceiling = (int(denominator * general) * context_count.astype(dtype)
               - int(denominator * mixed_discount) * mixed_count.astype(dtype))
    score_real = denominator * real.astype(dtype) - ceiling[:, None, None] * np.eye(4, dtype=dtype)
    score_imag = denominator * imag.astype(dtype)
    excluded = np.ones(len(sign_patterns), dtype=bool)
    for size in range(1, 5):
        excluded &= determinants(score_real[:, :size, :size], score_imag[:, :size, :size]) > 0
    return ((sign_patterns[~excluded] + 1) // 2) @ (1 << np.arange(15))


def trigram_coefficients(left, right):
    reflected = (right[0], -right[1], right[2])
    coefficients = np.zeros((2, 15), dtype=np.int64)
    for i, (a, b) in enumerate(labels):
        if a and b:
            coefficients[0, i] = left[a-1] * reflected[b-1]
        else:
            coefficients[1, i] = reflected[b-1] if b else -left[a-1]
    return coefficients


def sign_product(trigram):
    return trigram[0] * trigram[1] * trigram[2]


half_unit_labels = [(left, right) for left, right in product(trigrams, repeat=2)
                    if sign_product(left) != sign_product(right)]
assert len(half_unit_labels) == 32


def rational_phase_branches(root_upper):
    assert root_upper > 0 and root_upper**2 > 3
    numerator, denominator = root_upper.numerator, root_upper.denominator
    branches = []
    for left, right in half_unit_labels:
        real_part, imag_part = trigram_coefficients(left, right)
        branches.append([(2*denominator, 2*denominator*real_part),
                         (-2*denominator, -2*denominator*real_part)] + [
            (denominator*a, denominator*a*real_part + numerator*b*imag_part)
            for a, b in product((-1, 1), repeat=2)])
    return branches, 8*denominator


def full_score_matrix(sign_mask, guards, shifts, weights, branch_weights, path, threshold, tolerance,
                      local_factor, phase_rule):
    assert len(shifts) == 6 and len(weights) == 15 and len(branch_weights) == len(path)
    shifts, weights, branch_weights = (np.asarray(row, dtype=np.int64)
                                       for row in (shifts, weights, branch_weights))
    assert (weights >= 0).all() and (branch_weights >= 0).all()
    signs = 2 * ((sign_mask >> np.arange(15)) & 1) - 1
    phase_branches, phase_scale = phase_rule
    local_threshold = threshold * local_factor
    denominator = lcm(threshold.denominator, local_threshold.denominator, phase_scale,
                      (4*tolerance).denominator)
    # Relative guard entries have magnitude at most one. Bound the full
    # Gaussian-integer entries before using fixed-width matrix assembly.
    weight_mass, guard_mass, phase_mass = (
        sum(abs(int(value)) for value in row) for row in (weights, shifts, branch_weights)
    )
    assert max(abs(guards).flat) <= 1
    assert 0 < threshold <= 1 and 0 <= tolerance <= Fraction(1, 4)
    assert weight_mass + phase_mass > 0
    use_bigints = 32 * denominator * (weight_mass + guard_mass + phase_mass) >= 2**63
    dtype = object if use_bigints else np.int64
    if use_bigints:
        weights, shifts, branch_weights = (row.astype(object) for row in (weights, shifts, branch_weights))
    coefficients = denominator * (weights * signs + shifts @ guards)
    diagonal = (int(denominator * threshold) * (weights.sum() + branch_weights.sum())
                + int(denominator * (local_threshold - threshold)) * (weights @ local)
                + denominator * shifts[::2].sum()
                - int(denominator * 4 * tolerance) * abs(shifts).sum())
    for (edge, phase), weight in zip(path, branch_weights):
        constant, terms = phase_branches[edge][phase]
        coefficients += (denominator // phase_scale) * weight * terms.astype(dtype, copy=False)
        diagonal -= (denominator // phase_scale) * weight * constant
    matrix_real = -(coefficients @ pauli.real.astype(np.int64).reshape(15, 16)).reshape(4, 4)
    matrix_imag = -(coefficients @ pauli.imag.astype(np.int64).reshape(15, 16)).reshape(4, 4)
    matrix_real += diagonal * np.eye(4, dtype=dtype)
    return matrix_real, matrix_imag


def full_score_tree_matrices(sign_mask, guards, tree, path, threshold, tolerance, local_factor, phase_rule,
                             verify_algebraic):
    if tree == ['algebraic']:
        assert verify_algebraic is not None
        verify_algebraic(sign_mask, guards, path)
        return
    if len(tree) == 3:
        yield full_score_matrix(sign_mask, guards, *tree, path, threshold, tolerance, local_factor, phase_rule)
        return
    assert len(tree) == 2
    edge, branches = tree
    assert 0 <= edge < len(phase_rule[0]) and len(branches) == 6
    for phase, branch in enumerate(branches):
        yield from full_score_tree_matrices(sign_mask, guards, branch, [*path, (edge, phase)],
                                            threshold, tolerance, local_factor, phase_rule, verify_algebraic)


def verify_full_score(filename, threshold, tolerance, sign_count, *, local_factor=Fraction(23, 20),
                      root_upper=Fraction(7, 4), weight_precision=precision, verify_algebraic=None):
    assert 1 <= local_factor and 3 * local_factor**2 < 4
    phase_rule = rational_phase_branches(root_upper)
    possible_masks = possible_sign_masks(threshold, local_factor)
    assert len(possible_masks) == sign_count
    certificate = json.loads(Path(__file__).with_name(filename).read_text())
    assert certificate['precision'] == weight_precision
    assert [tuple(triple) for triple, _, _ in certificate['triples']] == representatives
    for triple, root_witnesses, branched_witnesses in certificate['triples']:
        guards = np.vstack([trigram_coefficients(*letters[index]) for index in triple])
        covered = np.zeros(len(possible_masks), dtype=bool)
        matrices = []
        for selected, shifts, weights in root_witnesses:
            care = sum(1 << i for i, weight in enumerate(weights) if weight)
            assert selected & ~care == 0
            covered |= (possible_masks & care) == selected
            matrices.append(full_score_matrix(selected, guards, shifts, weights, [], [], threshold, tolerance,
                                              local_factor, phase_rule))
        for selected, tree in branched_witnesses:
            assert selected in possible_masks
            covered |= possible_masks == selected
            matrices.extend(full_score_tree_matrices(selected, guards, tree, [], threshold, tolerance,
                                                     local_factor, phase_rule, verify_algebraic))
        assert covered.all()
        matrix_real, matrix_imag = np.array(matrices).transpose(1, 0, 2, 3)
        for size in range(1, 5):
            assert (determinants(matrix_real[:, :size, :size].astype(object),
                                 matrix_imag[:, :size, :size].astype(object)) > 0).all()
    if verify_algebraic is None:
        print(f'PASS. Full phase branches exclude six-phase score {threshold}, '
              f'with {tolerance} guard tolerance per quadrature.')
    else:
        print(f'PASS. Integer leaves and algebraic leaves cover all {sign_count} surviving sign masks.')


verify_full_score('native-quotient-full-score-duals.json', Fraction(13, 50), Fraction(1, 300), 6976)
verify_full_score('native-quotient-full-score-6-25-duals.json', Fraction(6, 25), Fraction(1, 4000), 10816)
verify_full_score('native-quotient-full-score-11-50-duals.json', Fraction(11, 50), Fraction(1, 6000), 17152)
verify_full_score('native-quotient-full-score-21-100-duals.json', Fraction(21, 100), Fraction(1, 8000), 19456)
verify_full_score('native-quotient-full-score-26-125-duals.json', Fraction(26, 125), Fraction(1, 10_000), 19456)
verify_full_score('native-quotient-full-score-207-1000-duals.json', Fraction(207, 1000), Fraction(1, 10_000), 20608)
verify_full_score('native-quotient-full-score-103-500-duals.json', Fraction(103, 500), Fraction(1, 200_000), 24640,
                  local_factor=Fraction(11547, 10_000), root_upper=Fraction(1351, 780))
verify_full_score('native-quotient-full-score-205943-1000000-duals.json',
                  Fraction(205943, 10**6), Fraction(1, 250_000_000), 24640,
                  local_factor=Fraction(1154700538, 10**9), root_upper=Fraction(18817, 10864),
                  weight_precision=10**9)
