"""Check the new 359 fibres and three physical rational progression witnesses."""

import json
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
CASES = (
    ((-1, 1, 1), (14, 14), (35, 229), (358, 61), 3855607, 4, 575460, 32970),
    ((1, 1, 1), (282, 14), (236, 142), (124, 61), -2141993, 4, 575460, 32970),
    ((1, 1, -1), (282, 345), (268, 299), (124, 370), -6425992, 1, 550860, 51450),
)


def real_witness(model, interval, exponent, torsion, sector):
    source = model['SCREEN']
    exact = source['EXACT']
    seed_x, seed_y = interval['SEED']
    quadratic, linear, _ = model['CURVE']
    point = (arb(seed_x), arb(seed_y if exponent > 0 else -seed_y))
    scalar, total = abs(exponent), None
    while scalar:
        if scalar & 1:
            total = interval['add_points'](total, point, quadratic, linear)
        scalar >>= 1
        if scalar:
            point = interval['add_points'](point, point, quadratic, linear, doubling=True)
    half = interval['add_points'](total, tuple(map(interval['enclose'], torsion)), quadratic, linear)
    ell, radius, k = interval['positive_mark'](model, half)
    h, w = arb(748)/1025, arb(615)/1025
    cosine, sine = (h*k+w*ell)/(h*h+w*w), (w*k-h*ell)/(h*h+w*w)

    start, end, (incoming, one) = source['GEOMETRY'](model['ORDER'], model['MOUNTING'], exact['core'])
    clock = (Q(131873357, 157887925), Q(-14843928, 31577585), Q(203844, 714425))
    assert source['DOT'](clock, clock) == 1
    start, end, incoming, one, clock = (tuple(map(interval['enclose'], vector))
                                       for vector in (start, end, incoming, one, clock))
    add, scale, dot, cross = (source[key] for key in ('ADD', 'SCALE', 'DOT', 'CROSS'))
    first = add(scale(cosine, start), scale(sine, cross(start, one)))
    second = scale(1/radius, add(scale(dot(end, first), first), scale(dot(end, one), one)))
    edges, _, _ = source['target_geometry'](start, end, one, incoming, cosine, sine, radius, lambda a, b: a/b)
    assert all(0 < c < 1 and sign*s > 0 for (c, s), sign in zip(edges, sector, strict=True))
    vertices = start, first, second, end
    overlaps = [dot(clock, vertex) for vertex in vertices]
    assert all(0 < overlap < 1 for overlap in overlaps)
    normals = [dot(clock, cross(a, b)) for a, b in zip(vertices, vertices[1:])]
    assert all(not value.contains(0) for value in normals)
    print(sector, 'exponent', exponent, 't', (sine/(1+cosine)).str(13), 'r', radius.str(13), flush=True)


def main():
    ctx.prec = 448
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    full = run_path(str(ROOT/'waist-three-five-mordell-431-full.py'))
    intervals = run_path(str(ROOT/'waist-three-five-mordell-431-progression.py'))
    signed = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    add = run_path(str(ROOT/'waist-pinned-genus-one.py'))['add_rational']
    curve = model['CURVE']
    generator, shift = (Q(1395025), Q(468728400)), (Q(0), Q(0))
    unshifted = generator, add(generator, generator, curve), (generator[0], -generator[1])
    torsion = (None, *unshifted, shift, *(add(point, shift, curve) for point in unshifted))
    marks = {p: full['marked_halves'](model, p) for p in (71, 359)}
    coverage_71, _ = full['scan'](model, signed, 71, marks[71])
    coverage_359, regular = full['scan'](model, signed, 359, marks[359], regularity=True)
    assert len(marks[359]) == len(model['modular_points'](359)) == 384
    assert coverage_359 == regular
    labels = {p: full['translate_labels'](model, p, torsion) for p in (71, 359, 431)}
    new_seed_order = len(labels[359][0])
    assert new_seed_order == 64
    prior = json.loads((ROOT/'waist-three-five-mordell-constraints.json').read_text())

    for sector, missing, half, at_431, witness, torsion_index, before, removed in CASES:
        assert [label for label, found in coverage_359.items() if sector not in found] == [missing]
        assert marks[359][missing] == half
        data = prior[str(sector)]
        old_period = data['old_modulus']
        new_period = lcm(old_period, new_seed_order)
        assert old_period == 428400 and new_period == 1713600
        restrictions = [(row['period'], list(map(set, row['allowed']))) for row in data['projected_constraints']]

        def passes_older_screen(exponent, index):
            return (exponent % 2 == (index >= 4)
                    and all(exponent % modulus in allowed[index] for modulus, allowed in restrictions)
                    and sector in coverage_71[labels[71][index][exponent % 18]]
                    and labels[431][index][exponent % 102] != at_431)

        assert passes_older_screen(witness, torsion_index)
        assert labels[359][torsion_index][witness % new_seed_order] == missing
        count = excluded = 0
        for index, powers in enumerate(labels[359]):
            for exponent in range(int(index >= 4), old_period, 2):
                if not passes_older_screen(exponent, index):
                    continue
                count += 1
                removed_lifts = sum(powers[(exponent+old_period*k) % new_seed_order] == missing for k in range(4))
                assert removed_lifts <= 1
                excluded += removed_lifts
        assert count == before and excluded == removed
        print(sector, 'empty', missing, 'matched regular', len(marks[359])-1,
              'removed', excluded, 'remaining', 4*count-excluded, flush=True)
        real_witness(model, intervals, witness, torsion[torsion_index], sector)


if __name__ == '__main__':
    main()
