"""Enumerate the complete signed first-control sieve at 431."""

import json
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

import numpy as np


ROOT = Path(__file__).resolve().parent
SEED = (874225, 98960400)
MARK = (935, 420, 252)
SECTORS = ((-1, 1, 1), (1, 1, 1), (1, 1, -1))
SIGNS = (-1, 1)
REPLY_SIGNS = tuple((a, b, 1, d, e) for a, b, d, e in product(SIGNS, repeat=4))
ORIENTED_TARGET = (1,)*3
ORIENTED_REPLY = (1,)*5


def orient(edges, axes, signs):
    return tuple((c, k*s) for (c, s), k in zip(edges, signs, strict=True)), tuple(
        tuple(k*x for x in axis) for axis, k in zip(axes, signs, strict=True))


def make_control(circle, vertex, direction, prime, side):
    controls = []
    for c, s in circle:
        point = tuple((c*a+side*s*b) % prime for a, b in zip(vertex, direction, strict=True))
        normal = tuple((-side*s*a+c*b) % prime for a, b in zip(vertex, direction, strict=True))
        controls.append((c, s, point, normal))
    return controls


def middle_frames(first, last, incoming, circle, prime):
    """Retain exactly the reset candidates, including the zero-q stratum."""
    # The longest un-reduced product has five factors smaller than prime.
    assert prime**5 < 2**63
    first_c = np.array([row[0] for row in first], dtype=np.int64)
    last_c = np.array([row[0] for row in last], dtype=np.int64)
    y = np.array([row[2] for row in first], dtype=np.int64)
    t = np.array([row[3] for row in first], dtype=np.int64)
    w = np.array([row[2] for row in last], dtype=np.int64)
    u = np.array([row[3] for row in last], dtype=np.int64)
    c = t @ u.T % prime
    q_squared = (1-c*c) % prime
    reset_numerator = (-(first_c[:, None]*last_c)*c*(y @ u.T % prime)*(t @ w.T % prime)) % prime
    roots = [[] for _ in range(prime)]
    for q in range(prime):
        roots[q*q % prime].append((q, pow(q, -1, prime) if q else 0))
    square = np.array([bool(options) for options in roots])

    def candidates(reset):
        good = square[q_squared] & (reset_numerator == reset*q_squared % prime)
        for i, j in np.argwhere(good):
            ca, _, vertex, tangent = first[i]
            cd, _, end_vertex, normal = last[j]
            middle_cosine = int(c[i, j])
            for q, inverse in roots[q_squared[i, j]]:
                if q:
                    axis = tuple((b-middle_cosine*a)*inverse % prime for a, b in zip(tangent, normal, strict=True))
                    opposite = tuple((q*a-middle_cosine*b) % prime for a, b in zip(tangent, axis, strict=True))
                    yield first[i], last[j], middle_cosine, q, axis, opposite
                    continue
                assert normal == tuple(middle_cosine*a % prime for a in tangent)
                for a, b in circle:
                    axis = tuple((a*x+b*y) % prime for x, y in zip(vertex, incoming, strict=True))
                    opposite = tuple(-middle_cosine*x % prime for x in axis)
                    second = sum(x*y for x, y in zip(vertex, axis, strict=True))
                    fourth = sum(x*y for x, y in zip(end_vertex, opposite, strict=True))
                    if (-ca*cd*middle_cosine*second*fourth-reset) % prime == 0:
                        yield first[i], last[j], middle_cosine, q, axis, opposite
    return candidates


def check_matching_jacobian(signed, start_basis, edges, axes, prime):
    """Recover the local Cayley charts and verify the actual five readings."""
    matrix_product, transpose = signed['matrix_product'], signed['transpose']
    right_turn = signed['TURN']
    turns = (right_turn, transpose(right_turn))
    identity = signed['IDENTITY']
    frame = identity
    normals = [tuple(sum(a*b for a, b in zip(axis, vector, strict=True)) % prime
                     for vector in start_basis) for axis in axes]
    controls, phase_signs, word_turns = [], [], []

    def frame_normal(matrix):
        return tuple(matrix[i] for i in (2, 5, 8))

    for index, ((c, s), normal) in enumerate(zip(edges, normals, strict=True)):
        c, s = c % prime, s % prime
        sign, = [sign for sign in SIGNS if tuple(sign*x % prime for x in normal) == frame_normal(frame)]
        controls.append(sign*s*pow(1+c, -1, prime) % prime)
        phase_signs.append(sign)
        frame = matrix_product(frame, signed['rotation']((c, sign*s % prime), prime), prime)
        if index != len(edges)-1:
            expected = {tuple(sign*x % prime for x in normals[index+1]) for sign in SIGNS}
            for turn in turns:
                next_frame = matrix_product(frame, turn, prime)
                if frame_normal(next_frame) in expected:
                    frame = next_frame
                    word_turns.append(turn)
                    break
            else:
                raise AssertionError((edges, axes, index))

    modulus = prime*prime

    def readings(changed):
        angles = []
        terminal = identity
        for index, control in enumerate(controls):
            value = control + prime*(index == changed)
            inverse = pow(1+value*value, -1, modulus)
            angle = ((1-value*value)*inverse % modulus, 2*value*inverse % modulus)
            angles.append(angle)
            terminal = matrix_product(terminal, signed['rotation'](angle, modulus), modulus)
            if index < len(word_turns):
                terminal = matrix_product(terminal, word_turns[index], modulus)
        return (*terminal, *signed['phase'](angles, phase_signs, modulus), prod(c for c, _ in angles) % modulus)

    base = readings(None)
    assert tuple(x % prime for x in base[:9]) == frame
    inverse = transpose(frame)
    columns = []
    for index in range(len(edges)):
        change = tuple((x-y) % modulus for x, y in zip(readings(index), base, strict=True))
        assert all(x % prime == 0 for x in change)
        change = tuple(x//prime for x in change)
        variation = matrix_product(change[:9], inverse, prime)
        phase_tangent = (base[9]*change[10]-base[10]*change[9]) % prime
        columns.append((variation[7], variation[2], variation[3], phase_tangent, change[11]))
    assert signed['fmpz_mat'](columns).det() % prime != 0


def scan(model, signed, prime, marks, *, regularity=False):
    source = model['SCREEN']
    exact = source['EXACT']
    start, end, (incoming, target) = source['GEOMETRY'](model['ORDER'], model['MOUNTING'], exact['core'])
    start, end, incoming, target = (tuple(model['residue'](x, prime) for x in vector)
                                    for vector in (start, end, incoming, target))
    phase, joint = signed['phase'], signed['joint']
    circle = model['circle_residues'](prime)
    cross = source['CROSS']
    start_basis = (start, cross(start, incoming), tuple(-x for x in incoming))
    first = make_control(circle, start, cross(start, incoming), prime, 1)
    result, regular = {}, {}
    for index, radius in marks:
        cos, sin = circle[index]
        edges, axes, transported = source['target_geometry'](
            start, end, target, incoming, cos, sin, radius,
            lambda a, b: a*pow(b, -1, prime) % prime)
        transported = tuple(x % prime for x in transported)
        reset = prod(c for c, _ in edges) % prime
        target_readings = {}
        for sector in SECTORS:
            oriented_edges, oriented_axes = orient(edges, axes, sector)
            target_phase = phase(oriented_edges, ORIENTED_TARGET, prime)
            target_joint = joint(oriented_edges, oriented_axes, ORIENTED_TARGET, prime)
            target_readings.setdefault(target_phase, {}).setdefault(target_joint, set()).add(sector)
        last = make_control(circle, end, cross(end, transported), prime, -1)
        accepted, nonsingular = set(), set()
        for first_control, last_control, c, q, axis, opposite in middle_frames(first, last, incoming, circle, prime)(reset):
            for first_sign, last_sign in product(SIGNS, repeat=2):
                reply, reply_axes = source['reply_edge_data'](incoming, transported, first_control, last_control,
                                                              c, q, axis, opposite, first_sign, last_sign)
                for signs in REPLY_SIGNS:
                    oriented_edges, oriented_axes = orient(reply, reply_axes, signs)
                    same_phase = target_readings.get(phase(oriented_edges, ORIENTED_REPLY, prime))
                    if same_phase:
                        same_joint = same_phase.get(joint(oriented_edges, oriented_axes, ORIENTED_REPLY, prime))
                        if same_joint:
                            accepted.update(same_joint)
                            if regularity and not same_joint <= nonsingular and all(s % prime for _, s in oriented_edges):
                                if signed['lift_rank'](oriented_edges, oriented_axes, ORIENTED_REPLY, prime):
                                    check_matching_jacobian(signed, start_basis, oriented_edges, oriented_axes, prime)
                                    nonsingular.update(same_joint)
            if len(nonsingular if regularity else accepted) == len(SECTORS):
                break
        result[index, radius] = accepted
        regular[index, radius] = nonsingular
    return result, regular


def check_small_prime(model, signed):
    prime = 19
    marks = marked_halves(model, prime)
    results, _ = scan(model, signed, prime, marks)
    for sector in SECTORS:
        control = model['SCREEN']['screen'](model['ORDER'], model['MOUNTING'], 1, prime, target_signs=sector)
        assert {label: sector in found for label, found in results.items()} == control
    print(f'All {len(marks)*len(SECTORS)} signed decisions at {prime} match the reference screen.', flush=True)


def marked_halves(model, prime):
    return model['exact_marked_halves'](prime, Q(748, 1025), Q(3, 5), SEED, MARK)


def translate_labels(model, prime, torsion):
    half_to_label = {half: label for label, half in marked_halves(model, prime).items()}
    powers = model['multiples'](model['reduce_point'](SEED, prime), prime)
    shifts = [model['reduce_point'](point, prime) for point in torsion]
    return tuple(tuple(half_to_label[model['reduced_add'](point, shift, model['CURVE'], prime)]
                       for point in powers) for shift in shifts)


def count_classes(model, signed, results):
    data = json.loads((ROOT/'waist-three-five-mordell-constraints.json').read_text())
    add = run_path(str(ROOT/'waist-pinned-genus-one.py'))['add_rational']
    generator = Q(1395025), Q(468728400)
    shift = Q(0), Q(0)
    curve = model['CURVE']
    unshifted = generator, add(generator, generator, curve), (generator[0], -generator[1])
    torsion = (None, *unshifted, shift, *(add(point, shift, curve) for point in unshifted))
    at_431 = translate_labels(model, 431, torsion)
    at_71 = translate_labels(model, 71, torsion)
    coverage_71, _ = scan(model, signed, 71, marked_halves(model, 71))
    shared_period, old_period = 142800, 428400
    assert len(at_431[0]) == 102 and len(at_71[0]) == 18
    assert shared_period % 102 == 0 and old_period % 18 == 0
    expected_counts = ((191820, 575460, 0, 0), (191820, 575460, 0, 0), (184860, 554580, 1240, 3720))
    for signs, expected in zip(SECTORS, expected_counts, strict=True):
        prior = data[str(signs)]
        assert prior['shared_modulus'] == shared_period and prior['old_modulus'] == old_period
        restrictions = [(row['period'], list(map(set, row['allowed']))) for row in prior['projected_constraints']]
        positive_shared = positive_full = excluded_shared = excluded_full = 0
        for index in range(len(torsion)):
            for exponent in range(int(index >= 4), shared_period, 2):
                if not all(exponent % modulus in allowed[index] for modulus, allowed in restrictions):
                    continue
                excluded = signs not in results[at_431[index][exponent % 102]]
                lifts = sum(signs in coverage_71[at_71[index][(exponent+k*shared_period) % 18]]
                            for k in range(old_period//shared_period))
                assert lifts > 0
                positive_shared += 1
                positive_full += lifts
                excluded_shared += excluded
                excluded_full += excluded*lifts
        assert (positive_shared, positive_full, excluded_shared, excluded_full) == expected
        print(signs, 'positive-radius shared period', positive_shared, 'removed', excluded_shared,
              'remaining', positive_shared-excluded_shared, flush=True)
        print(signs, 'positive-radius original period', positive_full, 'removed', excluded_full,
              'remaining', positive_full-excluded_full, flush=True)


def main():
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    signed = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    check_small_prime(model, signed)
    prime = 431
    marks = marked_halves(model, prime)
    assert len(marks) == 408
    results, regular = scan(model, signed, prime, marks, regularity=True)
    old_empty = ((358, 61), (124, 61), (124, 370))
    for signs, label in zip(SECTORS, old_empty, strict=True):
        assert signs not in results[label]
    output = {str(sector): [label for label, found in results.items() if sector not in found] for sector in SECTORS}
    assert output == {str(sector): [label] for sector, label in zip(SECTORS, old_empty, strict=True)}
    assert regular == results
    print(json.dumps(output, sort_keys=True), flush=True)
    for sector in SECTORS:
        need_review = [label for label, found in results.items() if sector in found and sector not in regular[label]]
        print(sector, 'matched', sum(sector in found for found in results.values()),
              'regular matches', sum(sector in found for found in regular.values()),
              'without regular witness', need_review, flush=True)
    count_classes(model, signed, results)


if __name__ == '__main__':
    main()
