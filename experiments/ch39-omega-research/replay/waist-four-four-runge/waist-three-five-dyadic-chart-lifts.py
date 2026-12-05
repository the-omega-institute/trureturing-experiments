"""Find signed dyadic reply seeds on the short-first valuation-two target charts."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

from flint import fmpz_mat


ROOT = Path(__file__).resolve().parent
HENSEL = run_path(str(ROOT/'waist-three-five-dyadic-hensel.py'))
POSITIONS = HENSEL['POSITIONS']
ARITHMETIC = HENSEL['ARITHMETIC']
EXACT = HENSEL['EXACT']
MODULUS = ARITHMETIC['MODULUS']
LOW_MODULUS = POSITIONS['MODULUS']
MUL = HENSEL['multiply']
TURN = HENSEL['TURN']
TRANSPOSE = HENSEL['transpose']
VALUATION = HENSEL['valuation']


def radius_ratio(value):
    """The root congruent to 1 modulo 4, to the working precision."""
    root = 1
    for bit in range(2, MODULUS.bit_length()-1):
        precision = 1 << (bit+2)
        if (root*root-value) % precision:
            root += 1 << bit
        assert (root*root-value) % precision == 0
    return root


def rotation(cosine, sine):
    return cosine, -sine, 0, sine, cosine, 0, 0, 0, 1


def target_readings(control, signs, mounting):
    start, end, (reply, target) = HENSEL['FIXED']['direct']['geometry'](Q(3,14), mounting, EXACT['core'])
    dot, cross = EXACT['dot'], EXACT['cross']
    h, w, nu = (dot(end, axis) for axis in (start, cross(start, target), target))
    c, s = EXACT['cosine_sine'](Q(control))
    k, ell = h*c+w*s, h*s-w*c
    ratio = radius_ratio(POSITIONS['reduce'](1+(nu/k)**2, 4*MODULUS)) % MODULUS
    middle = pow(ratio, -1, MODULUS)
    edges = ((HENSEL['reduce'](c), HENSEL['reduce'](s)),
             (middle, HENSEL['reduce'](-nu/k)*middle % MODULUS),
             (HENSEL['reduce'](k)*ratio % MODULUS, HENSEL['reduce'](ell)))

    def basis(normal):
        return start, cross(start, normal), tuple(-entry for entry in normal)

    change = tuple(HENSEL['reduce'](dot(a, b)) for a in basis(reply) for b in basis(target))
    frame = ARITHMETIC['frame_product']([rotation(*edge) for edge in edges], TURN)
    frame = MUL(MUL(change, MUL(frame, MUL(TURN, TURN))), TRANSPOSE(change))
    phase = phase_of(edges, signs)
    raw = tuple((c % LOW_MODULUS, s % LOW_MODULUS) for c, s in edges)
    _, normals = POSITIONS['frames'](raw, terminal_turn=False)
    _, joint = POSITIONS['phase_and_joint'](raw, normals, signs)
    joint = POSITIONS['joint_in_frame'](change, joint)
    return frame, phase, prod(c for c, _ in edges) % MODULUS, joint


def phase_of(edges, signs):
    phase = (1, 0)
    for (cosine, sine), sign in zip(edges, signs, strict=True):
        phase = HENSEL['phase_product'](phase, (cosine, sign*sine))
    return phase


def seed_tables():
    circle = POSITIONS['circle'](LOW_MODULUS)
    odd = tuple(point for point in circle if point[0] % 2)
    even = tuple(point for point in circle if point[0] % 8 == 4)
    tails = defaultdict(list)
    prefix = []
    for edges in product(odd, repeat=2):
        frame, normals = POSITIONS['frames'](edges, terminal_turn=True)
        reset = prod(c for c, _ in edges) % LOW_MODULUS
        for signs in product((-1,1), repeat=2):
            phase, joint = POSITIONS['phase_and_joint'](edges, normals, signs)
            prefix.append((frame, reset, phase, joint, edges, signs))
    for edges in product(even, odd, odd):
        frame, normals = POSITIONS['frames'](edges, terminal_turn=False)
        reset = prod(c for c, _ in edges) % LOW_MODULUS
        for signs in product((-1,1), repeat=3):
            phase, joint = POSITIONS['phase_and_joint'](edges, normals, signs)
            tails[frame, phase, reset].append((joint, edges, signs))

    controls = {}
    for n, d in (*((n, 1) for n in range(32)), *((1,d) for d in range(0,32,2))):
        if n*n+d*d:
            angle = (Q(d*d-n*n,n*n+d*d), Q(2*n*d,n*n+d*d))
            key = tuple(POSITIONS['reduce'](value, LOW_MODULUS) for value in angle)
            controls.setdefault(key, tuple(HENSEL['reduce'](value) for value in angle))
    assert set(controls) == set(circle)
    return prefix, tails, controls


def seeds(tables, target):
    prefix, tails, controls = tables
    frame, phase, reset, joint = target
    for first_frame, first_reset, first_phase, first_joint, first_edges, first_signs in prefix:
        last_frame = POSITIONS['frame_product'](TRANSPOSE(first_frame), frame)
        last_phase = POSITIONS['phase_product']((first_phase[0], -first_phase[1]), phase)
        last_reset = reset*pow(first_reset, -1, LOW_MODULUS) % LOW_MODULUS
        for last_joint, last_edges, last_signs in tails.get((last_frame, last_phase, last_reset), ()):
            normalized = POSITIONS['joint_in_frame'](first_frame, last_joint)
            if POSITIONS['joint_product'](normalized, first_joint) == joint:
                yield tuple(controls[edge] for edge in first_edges+last_edges), first_signs+last_signs


def readings(edges, signs, target):
    target_frame, target_phase, target_reset, _ = target
    inverse = TRANSPOSE(target_frame)
    matrices = [rotation(*edge) for edge in edges]
    frame = MUL(ARITHMETIC['frame_product'](matrices, TURN), inverse)
    phase = HENSEL['phase_product'](phase_of(edges, signs), (target_phase[0], -target_phase[1]))
    residual = (frame[7], frame[2], frame[3], phase[1], (prod(c for c, _ in edges)-target_reset) % MODULUS)
    return residual, matrices, inverse, phase[0]


def equations(edges, signs, target):
    residual, matrices, inverse, phase_cosine = readings(edges, signs, target)
    columns = []
    for index, (c,s) in enumerate(edges):
        variations = matrices.copy()
        variations[index] = (-2*s,-2*c,0,2*c,-2*s,0,0,0,0)
        derivative = MUL(ARITHMETIC['frame_product'](variations, TURN), inverse)
        reset_derivative = -2*s*prod(value for j, (value, _) in enumerate(edges) if j != index)
        columns.append((derivative[7], derivative[2], derivative[3], 2*signs[index]*phase_cosine, reset_derivative % MODULUS))
    return residual, fmpz_mat(list(zip(*columns, strict=True)))


def refine(edges, signs, target):
    previous = 0
    for _ in range(8):
        residual, jacobian = equations(edges, signs, target)
        error = min(map(VALUATION, residual))
        determinant = VALUATION(int(jacobian.det()))
        if error > 2*determinant and error-determinant >= 5 and all(VALUATION(s) < error-determinant for _,s in edges):
            return edges, signs, determinant, error
        if error <= previous or determinant >= 16:
            return None
        previous = error
        correction = jacobian.solve(fmpz_mat([[-value] for value in residual]))
        offsets = tuple(Q(int(value.numerator), int(value.denominator)) for value in correction.entries())
        if any(offset.denominator % 2 == 0 or VALUATION(offset.numerator) < 4 for offset in offsets):
            return None
        turns = (tuple(map(HENSEL['reduce'], EXACT['cosine_sine'](offset))) for offset in offsets)
        edges = tuple(HENSEL['phase_product'](edge, turn) for edge, turn in zip(edges, turns, strict=True))
    return None


def verify_derivative(edges, signs, target, residual, jacobian):
    step = 1 << 12
    rotation_step = tuple(map(HENSEL['reduce'], EXACT['cosine_sine'](Q(step))))
    for col, edge in enumerate(edges):
        changed_edges = list(edges)
        changed_edges[col] = HENSEL['phase_product'](edge, rotation_step)
        observed, _, _, _ = readings(changed_edges, signs, target)
        for row, (current, base) in enumerate(zip(observed, residual, strict=True)):
            assert (current-base-step*int(jacobian[row, col])) % (step*step) == 0


def verify_disc(witness, target):
    edges, signs, _, _ = witness
    residual, jacobian = equations(edges, signs, target)
    loss = max(VALUATION(int(entry.denominator)) for entry in jacobian.inv().entries())
    if (loss > 3 or min(map(VALUATION, residual)) < 7
            or any(VALUATION(sine) >= 5 for _, sine in edges)):
        return None
    target_frame, target_phase, target_reset, target_joint = target
    assert all((c*c+s*s-1) % MODULUS == 0 for c, s in edges)
    assert tuple(VALUATION(c) for c, _ in edges) == (0, 0, 2, 0, 0)
    reduced = tuple((c % LOW_MODULUS, s % LOW_MODULUS) for c, s in edges)
    frame, normals = POSITIONS['frames'](reduced, terminal_turn=False)
    phase, joint = POSITIONS['phase_and_joint'](reduced, normals, signs)
    assert frame == tuple(value % LOW_MODULUS for value in target_frame)
    assert phase == tuple(value % LOW_MODULUS for value in target_phase)
    assert prod(c for c, _ in reduced) % LOW_MODULUS == target_reset % LOW_MODULUS
    assert joint == target_joint and any(value % 2 for part in joint for value in part)
    verify_derivative(edges, signs, target, residual, jacobian)
    return loss


if __name__ == '__main__':
    tables = seed_tables()
    cases = tuple(product((-1,1), range(0,64,4), product((-1,1), (1,), (-1,1))))
    for mounting, control, signs in cases:
        target = target_readings(control, signs, mounting)
        for count, (edges, orientations) in enumerate(seeds(tables, target), 1):
            witness = refine(edges, orientations, target)
            if witness is None:
                continue
            loss = verify_disc(witness, target)
            if loss is not None:
                print(mounting, control, signs, 'witness', witness, 'inverse loss', loss, 'seeds tried', count, flush=True)
                break
        else:
            raise AssertionError((mounting, control, signs))
    print('Certified full valuation-two short-first target discs:', len(cases), flush=True)
