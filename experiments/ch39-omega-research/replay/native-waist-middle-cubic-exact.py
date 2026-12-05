"""Check the swapped waist branches with a nonzero cubic middle coefficient."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Poly, Rational, eye, expand, sqrt

state = Path(__file__).parent
pencil = run_path(str(state/"native-waist-middle-collapse-pencil.py"))
waist = run_path(str(state/"native-waist-double-collapse-replay.py"))
rotations, I, z, field, D = (pencil[k] for k in ("ROTATIONS", "I", "GEN", "FIELD", "D"))
poly = pencil["pp"]
curvature_difference = 1/D-(4+2*sqrt(2))
metric_second = (1-sqrt(2))/4
pairing_coefficients = waist["pairing_coefficients"]


def reduced(value):
    return field.to_sympy(field.from_sympy(expand(value)))


def square(value, metric):
    return reduced(value.dot(metric*value))


def length_numerator(start, end, start_next, end_next, normal, correction, metric):
    chord = end-start
    height, slope = normal.dot(start), normal.dot(chord)
    starting_projection, round_square = start.dot(chord), chord.dot(chord)
    metric_integral = (
        D*(starting_projection**2+starting_projection*round_square+round_square**2/3)
        + (height**2+height*slope+slope**2/3)*chord.dot(correction*chord)
    )
    return reduced(chord.dot(metric*(end_next-start_next))+metric_integral/2)


def sign(number):
    number = reduced(number)
    if number == 0:
        return 0
    assert number.is_positive is not None
    return 1 if number.is_positive else -1


def certify_length(first, last, first_square, last_square, middle_square):
    first_sq = reduced(first**2/first_square)
    last_sq = reduced(last**2/last_square)
    first_sign, last_sign = sign(first), sign(last)
    if first_sign == last_sign:
        sum_sign = first_sign
    elif not first_sign:
        sum_sign = last_sign
    elif not last_sign:
        sum_sign = first_sign
    else:
        sum_sign = first_sign*sign(first_sq-last_sq)
    if sum_sign >= 0:
        return
    contrast = reduced(middle_square-first_sq-last_sq)
    if reduced(contrast**2-4*first_sq*last_sq) != 0:
        return
    assert sign(contrast) != first_sign*last_sign


def cubic_gap(meridian, triplet, seed, swap):
    H, K, R = (rotations[i] for i in triplet)
    n2 = meridian.dot(meridian)
    unit = meridian/sqrt(n2)
    projector = meridian*meridian.T/n2
    G = D*I+(Rational(1, 2)-D)*projector
    Ginv = I/D+(2-1/D)*projector
    correction = metric_second*I+(Rational(1, 2)-D-metric_second)*projector
    x, y, w, q = seed, H*seed, K*H*seed, R*seed
    a, c = y-x, w-y
    d, p, k = w-x, q-x, w-q
    aa, cc, dd = (square(chord,G) for chord in (a,c,d))
    plane = a.cross(c)
    first_moment = swap*dd*curvature_difference*D**2*meridian.dot(plane)*meridian.dot(x+y)
    delta = (-(first_moment/(12*n2*aa*cc))*Ginv*plane).applyfunc(reduced)
    assert any(delta)
    mid_square = square(delta, G)
    assert mid_square > 0
    coefficient = reduced(pairing_coefficients(unit, x, q, w)[1])
    pivot = next(i for i in range(3) if x[i] != 0)
    other = [i for i in range(3) if i != pivot]

    for first_slot in (True, False):
        def correction_vertices(e):
            return e, H*e, K*(H*e+delta), R*e if first_slot else R*(e+H.T*delta)

        def equations(e):
            xe, ye, we, qe = correction_vertices(e)
            right = p.dot(G*(we-qe))+k.dot(G*(qe-xe))+coefficient
            clock = a.dot(ye-xe)+c.dot(we-ye-delta)-p.dot(qe-xe)-k.dot(we-qe)
            return Matrix([right, clock]).applyfunc(reduced)

        base = equations(Matrix.zeros(3,1))
        jacobian = Matrix.hstack(*(equations(I.col(i))-base for i in other))
        determinant = reduced(jacobian.det())
        assert determinant != 0, (triplet, swap, first_slot)
        solution = (jacobian.adjugate()*(-base)/determinant).applyfunc(reduced)
        e = I.col(other[0])*solution[0]+I.col(other[1])*solution[1]
        xe, ye, we, qe = correction_vertices(e)
        first = (length_numerator(x, y, xe, ye, unit, correction, G)
                 -length_numerator(q, w, qe, we, unit, correction, G))
        last = (length_numerator(y, w, ye+delta, we, unit, correction, G)
                -length_numerator(x, q, xe, qe, unit, correction, G))
        certify_length(first, last, aa, cc, mid_square)


def check():
    pencils = list(pencil["candidate_pencils"]())
    for meridian, expected in ((Matrix([1,0,0]), 32), (Matrix([1,1,0]), 24)):
        G = D*I+(Rational(1, 2)-D)*meridian*meridian.T/meridian.dot(meridian)
        counts = Counter()
        for triplet, H, P, v in pencils:
            a, c = (H-I)*v, (P-H)*v
            d = a+c
            aa, cc = poly(a.dot(G*a)), poly(c.dot(G*c))
            if aa.is_zero or cc.is_zero:
                continue
            left = poly(a.dot(G*c)).gcd(aa-cc-poly(z*d.dot(G*d))).sqf_part()
            left = left.exquo(left.gcd(aa*cc*poly(z*(z**2-1))))
            for factor, _ in left.factor_list()[1]:
                if not pencil["count_open_unit_roots"](factor):
                    continue
                first_moment = poly(meridian.dot(a.cross(c))*meridian.dot(v+H*v))
                if first_moment.rem(factor).is_zero:
                    continue
                assert poly(meridian.dot(d)).rem(factor).is_zero
                assert factor.degree()==1
                swap = reduced(-factor.nth(0)/factor.nth(1))
                seed = v.subs(z,swap).applyfunc(reduced)
                cubic_gap(meridian, triplet, seed, swap)
                counts["nonzero"] += 1
        assert counts["nonzero"] == expected
        print(f"Waist {tuple(meridian)}: excluded {expected} nonzero cubic-middle leading seeds at both slots.", flush=True)


if __name__ == "__main__":
    check()
