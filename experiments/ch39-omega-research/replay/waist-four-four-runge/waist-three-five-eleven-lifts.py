"""Exhaust the five-edge word lifts modulo 121 on the short-positive target."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
PRIME = 11
MODULUS = PRIME**2
SIGN_CASES = ((-1, 1, 1), (1, 1, 1), (1, 1, -1))


def circle_point(chart, parameter, modulus):
    square = parameter * parameter
    inverse = pow(1 + square, -1, modulus)
    cosine = (1-square) * inverse % modulus
    return (-cosine if chart else cosine) % modulus, 2*parameter*inverse % modulus


def indexed_circle(modulus):
    return [circle_point(0, parameter, modulus) for parameter in range(PRIME)] + [circle_point(1, 0, modulus)]


def word_frame(model, edges, turn_signs, modulus):
    frame = model['IDENTITY']
    normals = []
    for index, edge in enumerate(edges):
        normals.append(tuple(frame[coordinate] for coordinate in (2, 5, 8)))
        frame = model['matrix_product'](frame, model['rotation'](edge, modulus), modulus)
        if index < len(turn_signs):
            turn = model['TURN'] if turn_signs[index] == 1 else model['transpose'](model['TURN'])
            frame = model['matrix_product'](frame, turn, modulus)
    return frame, normals


def readings(model, frame, reset, edges, normals, signs, modulus):
    phase = model['phase'](edges, signs, modulus)
    real, imaginary = model['joint'](edges, normals, signs, modulus)
    return (*frame, reset % modulus, *phase, *real, *imaginary)


def reply_edges(indices, increments, modulus):
    return tuple(circle_point(index == PRIME, (0 if index == PRIME else index) + PRIME*increment, modulus)
                 for index, increment in zip(indices, increments, strict=True))


def reply_readings(model, indices, turns, signs, increments, modulus):
    edges = reply_edges(indices, increments, modulus)
    frame, normals = word_frame(model, edges, turns, modulus)
    return readings(model, frame, prod(cosine for cosine, _ in edges), edges, normals, signs, modulus)


def target_readings(model, label, sign, increment, modulus):
    index, old_radius = label
    parameter = (0 if index == PRIME else index) + PRIME*increment
    cosine, sine = circle_point(index == PRIME, parameter, modulus)
    h = model['MORDELL']['residue'](Fraction(748,1025), modulus)
    w = model['MORDELL']['residue'](Fraction(3,5), modulus)
    ell = (w*cosine-h*sine) % modulus
    error = (1-ell*ell-old_radius*old_radius) % modulus
    assert error % PRIME == 0 and old_radius % PRIME
    radius = old_radius + PRIME*((error//PRIME)*pow(2*old_radius,-1,PRIME) % PRIME)
    frame, reset, edges, normals = model['target_data']((0,radius), [(cosine,sine)], modulus)
    return readings(model, frame, reset, edges, normals, sign, modulus)


def field_difference(left, right):
    values = tuple((a-b) % MODULUS for a,b in zip(left,right,strict=True))
    assert all(value % PRIME == 0 for value in values)
    return tuple(value//PRIME for value in values)


def reduce_vector(values, basis):
    values = list(values)
    for pivot, column in sorted(basis.items()):
        coefficient = values[pivot]
        if coefficient:
            values = [(value-coefficient*base) % PRIME for value,base in zip(values,column,strict=True)]
    return values


def reply_lift_image(model, indices, turns, signs):
    zero = (0,)*5
    base = reply_readings(model,indices,turns,signs,zero,MODULUS)
    basis = {}
    for i in range(5):
        perturbed = reply_readings(model,indices,turns,signs,tuple(int(j==i) for j in range(5)),MODULUS)
        vector = reduce_vector(field_difference(perturbed,base),basis)
        if any(vector):
            pivot = next(j for j,value in enumerate(vector) if value)
            scale = pow(vector[pivot],-1,PRIME)
            basis[pivot] = [value*scale % PRIME for value in vector]
    return base,basis


def prefix_suffix_tables(model):
    circle = indexed_circle(PRIME)
    prefixes = []
    for indices in product(range(PRIME+1),repeat=2):
        for turns in product((-1,1),repeat=2):
            frame,_ = word_frame(model,[circle[index] for index in indices],turns,PRIME)
            prefixes.append((frame,indices,turns))
    suffixes = defaultdict(list)
    for indices in product(range(PRIME+1),repeat=3):
        for turns in product((-1,1),repeat=2):
            frame,_ = word_frame(model,[circle[index] for index in indices],turns,PRIME)
            suffixes[frame].append((indices,turns))
    return circle,prefixes,suffixes


def residue_words(model, target, tables):
    circle,prefixes,suffixes = tables
    transport,reset = target[:9],target[9]
    for prefix,start,left_turns in prefixes:
        remaining = model['matrix_product'](model['transpose'](prefix),transport,PRIME)
        for end,right_turns in suffixes.get(remaining,()):
            indices,turns = start+end,left_turns+right_turns
            edges = tuple(circle[index] for index in indices)
            if prod(cosine for cosine,_ in edges) % PRIME != reset:
                continue
            frame,normals = word_frame(model,edges,turns,PRIME)
            assert frame == transport
            for signs in product((-1,1),repeat=5):
                if readings(model,frame,reset,edges,normals,signs,PRIME) == target:
                    yield indices,turns,signs


def main():
    model = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    tables = prefix_suffix_tables(model)
    h, w = 748 * pow(1025, -1, PRIME) % PRIME, 3 * pow(5, -1, PRIME) % PRIME
    labels = [(index, radius) for index,(cosine,sine) in enumerate(tables[0])
              for radius in range(1, PRIME)
              if (radius**2 + (w*cosine-h*sine)**2 - 1) % PRIME == 0]
    assert len(labels) == 16
    excluded = []
    for label in labels:
        for sign in SIGN_CASES:
            targets = [target_readings(model,label,sign,k,MODULUS) for k in range(PRIME)]
            mod_target = tuple(value % PRIME for value in targets[0])
            assert all(tuple(value % PRIME for value in row)==mod_target for row in targets)
            counts = defaultdict(int)
            allowed = set()
            for indices,turns,signs in residue_words(model,mod_target,tables):
                base,basis = reply_lift_image(model,indices,turns,signs)
                counts[len(basis)] += 1
                for k in set(range(PRIME))-allowed:
                    if not any(reduce_vector(field_difference(targets[k],base),basis)):
                        allowed.add(k)
                if len(allowed) == PRIME:
                    break
            assert counts
            if len(allowed) != PRIME:
                excluded.append((label, sign, sorted(set(range(PRIME)) - allowed)))
            print('target',label,sign,'allowed next digits',sorted(allowed),
                  'rank counts (until full cover)',sorted(counts.items()),flush=True)
    expected = [((6,5),(1,1,1),[4,7]), ((6,6),(-1,1,1),[3,5,7,8]),
                ((6,6),(1,1,-1),[4,7]), ((9,5),(-1,1,1),[6,7]),
                ((9,5),(1,1,-1),[0,2,7,10]), ((9,6),(1,1,1),[0,2,7,10])]
    assert excluded == expected
    print('Missing lifts among all', 3*len(labels)*PRIME, 'signed target discs:',
          sum(len(digits) for _,_,digits in excluded), flush=True)
    for label, sign, digits in excluded:
        print('Excluded next digits', label, sign, digits, flush=True)


if __name__ == '__main__':
    main()
