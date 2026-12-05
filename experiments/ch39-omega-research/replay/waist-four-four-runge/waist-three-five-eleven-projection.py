"""Check the positive-radius Mordell–Weil image at precision 121."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent
PRIME = 11
MODULUS = PRIME**2
EXCLUDED_FINITE = {
    (6+11*d, radius)
    for radius, digits in ((5,(4,7)), (6,(3,4,5,7,8))) for d in digits
} | {
    (9+11*d, radius)
    for radius, digits in ((5,(0,2,6,7,10)), (6,(0,2,7,10))) for d in digits
}


def valuation(value):
    assert value
    count = 0
    for number, sign in ((abs(value.numerator), 1), (value.denominator, -1)):
        while number % PRIME == 0:
            count += sign
            number //= PRIME
    return count


def square_root(value):
    root = Q(isqrt(value.numerator), isqrt(value.denominator))
    assert root > 0 and root*root == value
    return root


def mark_labels(model, point):
    base, discriminant = model['B'], model['C']
    x,y = point
    assert 0<x<discriminant and y
    radius = square_root((base-x)/base)
    residue = model['residue']
    assert valuation(radius) == 0
    h,w = Q(748,1025),Q(3,5)
    for sign in (-1,1):
        k = sign*square_root((discriminant-x)/base)
        ell = y/(1025**3*radius*k)
        assert ell*ell == x/base
        c=(h*k+w*ell)/(h*h+w*w)
        s=(w*k-h*ell)/(h*h+w*w)
        assert c*c+s*s == 1 and s
        t=s/(1+c)
        finite = valuation(t) >= 0
        yield (int(not finite), residue(t if finite else 1/t, MODULUS), residue(radius, PRIME))


def check_regular_cover(labels):
    replay = run_path(str(ROOT/'waist-three-five-eleven-lifts.py'))
    frames = run_path(str(ROOT/'waist-three-five-inert-matching-lifts.py'))
    tables = replay['prefix_suffix_tables'](frames)
    for label in sorted(labels):
        for sector in replay['SIGN_CASES']:
            target = replay['target_readings'](frames,label,sector,0,PRIME)
            for indices,turns,signs in replay['residue_words'](frames,target,tables):
                edges = replay['reply_edges'](indices,(0,)*5,PRIME)
                _,normals = replay['word_frame'](frames,edges,turns,PRIME)
                if all(sine for _,sine in edges) and frames['lift_rank'](edges,normals,signs,PRIME):
                    print('Unit matching Jacobian',label,sector,indices,turns,signs,flush=True)
                    break
            else:
                raise AssertionError((label,sector))


def main():
    model = run_path(str(ROOT/'waist-three-five-two-prime-mordell.py'))
    add = run_path(str(ROOT/'waist-pinned-genus-one.py'))['add_rational']
    seed = Q(874225),Q(98960400)
    curve = model['CURVE']
    step = add(seed,seed,curve)
    assert len(model['multiples'](model['reduce_point'](seed,PRIME),PRIME)) == 2
    assert valuation(-step[0]/step[1]) == 1
    assert len(model['modular_points'](PRIME)) == 16
    torsion_start = Q(1395025), Q(468728400)
    nonzero = (torsion_start, add(torsion_start,torsion_start,curve), (torsion_start[0],-torsion_start[1]))
    shift = Q(0), Q(0)
    torsion = (None, *nonzero, shift, *(add(shift,point,curve) for point in nonzero))
    assert len(set(torsion)) == 8
    assert {ell:model['ensure_saturation'](ell,seed,torsion) for ell in (2,3,17)} == {2:19,3:23,17:131}
    print('Saturation checks at 2, 3, and 17 passed at the existing primes 19, 23, and 131.',flush=True)
    items = set()
    point = seed
    for _ in range(2*PRIME):
        shifted = add(point,(Q(model['B']),Q(0)),curve)
        items.update(mark_labels(model,point))
        items.update(mark_labels(model,shifted))
        point = add(point,step,curve)
    finite = {(value,radius) for chart,value,radius in items if chart==0}
    infinite = {(value,radius) for chart,value,radius in items if chart==1}
    assert finite.isdisjoint(EXCLUDED_FINITE)
    assert len(finite) == 33 and len(infinite) == 11
    print('Seed order modulo 121: 22. Finite marked records:',len(finite),
          'reciprocal-chart records:',len(infinite),flush=True)
    print('All projected positive-radius records avoid the excluded second digits.',flush=True)
    labels = {(PRIME if chart else t % PRIME,radius) for chart,t,radius in items}
    assert labels == {(0,3),(1,1),(10,1),(11,3)}
    check_regular_cover(labels)
    print('All four projected residue labels have regular signed replies in all three sign sectors.',flush=True)


if __name__ == '__main__':
    main()
