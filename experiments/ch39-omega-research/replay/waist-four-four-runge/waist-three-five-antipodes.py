"""Replay the antipodal symmetry of signed right-turn matching."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
SIGNS = (-1, 1)
ALL_POSITIVE = (1, 1, 1)


def conjugate_joint(value, prime):
    real, imaginary = value
    return tuple(x % prime for x in real), tuple(-x % prime for x in imaginary)


def flip_edges(edges, vertices, prime):
    signs = [1] * (len(edges)+1)
    for index in vertices:
        signs[index] = -1
    return tuple(((signs[index]*signs[index+1]*c) % prime,
                  (signs[index]*signs[index+1]*s) % prime)
                 for index, (c, s) in enumerate(edges))


def terminal_twist(signed, value, endpoint, prime, sign=1):
    factor = ((0, *(sign*x % prime for x in endpoint)), (0, 0, 0, 0))
    return signed['joint_product'](factor, value, prime)


def verify_target(model, signed, prime):
    source = model['SCREEN']
    start, end, (reply, target) = source['GEOMETRY'](model['ORDER'], model['MOUNTING'], source['EXACT']['core'])
    start, end, reply, target = (tuple(model['residue'](x, prime) for x in vector)
                                 for vector in (start, end, reply, target))
    circle = model['circle_residues'](prime)
    seed = (874225, 98960400)
    labels = model['exact_marked_halves'](prime, Q(748, 1025), Q(3, 5), seed, (935, 420, 252))
    circle_index = {tuple(x % prime for x in point): index for index, point in enumerate(circle)}
    curve, add = model['CURVE'], model['reduced_add']
    torsion = (model['B'] % prime, 0)
    negative_seed = model['reduce_point']((seed[0], -seed[1]), prime)
    reflection_center = add(torsion, negative_seed, curve, prime)

    def readings(index, radius, sector):
        edges, axes, transport = source['target_geometry'](
            start, end, target, reply, *circle[index], radius, lambda a, b: a*pow(b, -1, prime) % prime)
        oriented = tuple((c % prime, sign*s % prime) for (c, s), sign in zip(edges, sector, strict=True))
        normals = tuple(tuple(sign*x % prime for x in axis) for axis, sign in zip(axes, sector, strict=True))
        return oriented, normals, tuple(x % prime for x in transport)

    for index, radius in labels:
        cosine, sine = circle[index]
        opposite = circle_index[-cosine % prime, -sine % prime]
        half = labels[index, radius]
        negative_half = None if half is None else (half[0], -half[1] % prime)
        assert labels[opposite, radius] == add(half, torsion, curve, prime)
        assert labels[index, -radius % prime] == add(reflection_center, negative_half, curve, prime)
        base_edges, base_axes, base_transport = readings(index, radius, ALL_POSITIVE)
        base_phase = signed['phase'](base_edges, ALL_POSITIVE, prime)
        base_joint = signed['joint'](base_edges, base_axes, ALL_POSITIVE, prime)
        for changed, changed_radius, sector, vertex, conjugate in (
            (opposite, radius, (-1, 1, 1), 1, True),
            (index, -radius % prime, (1, 1, -1), 2, False),
        ):
            edges, axes, transport = readings(changed, changed_radius, sector)
            start_edges, start_axes = base_edges, base_axes
            phase, joint = base_phase, base_joint
            if conjugate:
                start_edges = tuple((c, -s % prime) for c, s in base_edges)
                start_axes = tuple(tuple(-x % prime for x in axis) for axis in base_axes)
                phase = (phase[0], -phase[1] % prime)
                joint = conjugate_joint(joint, prime)
            assert edges == flip_edges(start_edges, (vertex,), prime) and axes == start_axes
            assert prod(c for c, _ in edges) % prime == prod(c for c, _ in base_edges) % prime
            assert signed['phase'](edges, ALL_POSITIVE, prime) == phase
            computed = signed['joint'](edges, axes, ALL_POSITIVE, prime)
            assert any(computed == terminal_twist(signed, joint, end, prime, sign) for sign in SIGNS)
            assert transport == tuple(-x % prime for x in base_transport)
    print('Target symmetries', prime, 'marks', len(labels), flush=True)


def verify_reply(model, signed, prime):
    source = model['SCREEN']
    matrix_product, transpose = signed['matrix_product'], signed['transpose']
    right_turn = signed['TURN']
    circle = model['circle_residues'](prime)
    selected_angles = [circle[k] for k in (0, 1, 2, prime)]
    orientation = (1,)*5
    samples = 0
    for turns, parity in product(product(SIGNS, repeat=4), SIGNS):
        for choice in product(range(len(selected_angles)), repeat=5):
            edges = tuple((c, s % prime) for c, s in (selected_angles[index] for index in choice))
            frame = signed['IDENTITY']
            axes = []
            for index, edge in enumerate(edges):
                axes.append(tuple(frame[k] for k in (2, 5, 8)))
                frame = matrix_product(frame, signed['rotation'](edge, prime), prime)
                if index < len(turns):
                    turn = right_turn if turns[index] == 1 else transpose(right_turn)
                    frame = matrix_product(frame, turn, prime)
            endpoint = tuple(frame[k] for k in (0, 3, 6))
            signs = tuple(parity if index % 2 else 1 for index in range(len(edges)))
            oriented = tuple((c % prime, sign*s % prime) for (c, s), sign in zip(edges, signs, strict=True))
            axes = tuple(tuple(sign*x % prime for x in axis) for axis, sign in zip(axes, signs, strict=True))
            base_joint = signed['joint'](oriented, axes, orientation, prime)
            base_reset = prod(c for c, _ in oriented) % prime
            base_phase = signed['phase'](oriented, orientation, prime)
            outputs = set()
            for count in (1, 3):
                for vertices in combinations(range(1, 5), count):
                    flipped = flip_edges(oriented, vertices, prime)
                    assert prod(c for c, _ in flipped) % prime == base_reset
                    assert signed['phase'](flipped, orientation, prime) == base_phase
                    outputs.add(signed['joint'](flipped, axes, orientation, prime))
            assert outputs == {terminal_twist(signed, base_joint, endpoint, prime, sign) for sign in SIGNS}
            samples += 1
    print('Reply antipodes', prime, 'words', samples, flush=True)


def verify_screen_transfer(model, signed, prime):
    full = run_path(str(ROOT/'waist-three-five-mordell-431-full.py'))
    labels = full['marked_halves'](model, prime)
    circle = model['circle_residues'](prime)
    indices = {tuple(x % prime for x in point): index for index, point in enumerate(circle)}
    matches, _ = full['scan'](model, signed, prime, labels)
    seeds = []
    for (index, r), sectors in matches.items():
        c, s = circle[index]
        opposite = indices[-c % prime, -s % prime]
        present = ALL_POSITIVE in sectors
        assert ((-1, 1, 1) in matches[opposite, r]) == present
        assert ((1, 1, -1) in matches[index, -r % prime]) == present
        if not present:
            seeds.append((index, r))
    print('Complete signed transfer', prime, 'marks', len(labels), '(+,+,+) empty labels', seeds, flush=True)


if __name__ == '__main__':
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    signed = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    for prime in (19, 359, 431):
        verify_target(model, signed, prime)
    verify_reply(model, signed, 19)
    for prime in (19, 359, 431):
        verify_screen_transfer(model, signed, prime)
