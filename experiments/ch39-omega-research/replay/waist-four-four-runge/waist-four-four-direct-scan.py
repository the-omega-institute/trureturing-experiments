"""Check rational four-edge synchronization at the direct signed transport."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx, fmpz, nmod_poly


def certify_even_factor(factor, certified):
    degree = int(factor.degrees()[0])
    assert degree > 0 and degree % 2 == 0 and factor.degrees()[1] == 0
    coefficients = [Q(0)] * (degree + 1)
    terms = factor.to_dict()
    leading = terms[degree, 0]
    for (power, _), value in terms.items():
        monic = value / leading
        coefficients[power] = Q(int(monic.numerator), int(monic.denominator))
    key = tuple(coefficients)
    if key in certified:
        return
    for prime in range(3, 2001, 2):
        if not fmpz(prime).is_prime() or any(c.denominator % prime == 0 for c in coefficients):
            continue
        reduced = nmod_poly(
            [c.numerator*pow(c.denominator, -1, prime) % prime for c in coefficients], prime
        )
        assert reduced.degree() == degree
        if any(piece.degree() % 2 for piece, _ in reduced.factor()[1]):
            continue
        x = nmod_poly([0, 1], prime)
        frobenius = x
        for exponent in range(1, degree):
            frobenius = pow(frobenius, prime, reduced)
            if exponent % 2:
                assert reduced.gcd(frobenius-x).degree() == 0
        certified.add(key)
        return
    raise AssertionError(f"No even-degree reduction certificate for factor of degree {degree}")


def geometry(first, mounting, exact):
    add, scale, dot, cross, circle = (
        exact[name] for name in ("add", "scale", "dot", "cross", "cosine_sine")
    )
    ca, sa = circle(Q(1, 18))
    cb, sb = circle(Q(1, 21))
    cg, sg = circle(Q(11, 24))
    a, d = (ca, Q(0), sa), (cb*cg, sb*cg, sg)
    h = dot(a, d)
    total_cosine = (ca*cb-sa*sb)*cg-(sa*cb+ca*sb)*sg
    last = Q(1, 3) if first == Q(3, 14) else Q(3, 14)
    cp, sp = circle(first)
    cq, _ = circle(last)
    joint = scale(
        1/(1-h*h),
        add(add(scale(cp-h*cq, a), scale(cq-h*cp, d)),
            scale(-mounting*(h-total_cosine), cross(a, d))),
    )
    return a, d, ((sa, Q(0), -ca), scale(1/sp, add(joint, scale(-cp,a))))


def arm_data(start, end, incoming, coordinates, exact, quarter_turn=False):
    add, scale, dot, cross = (exact[name] for name in ("add", "scale", "dot", "cross"))
    start_direction = cross(start, incoming)
    axis = cross(start, end)
    short_cosine = dot(start, end)
    last_direction = add(add(scale(short_cosine,incoming),cross(axis,incoming)),
                         scale(dot(axis,incoming)/(1+short_cosine),axis))
    if quarter_turn:
        last_direction = cross(end,last_direction)

    def rationalise(vector):
        return tuple(fmpq(value.numerator,value.denominator) for value in vector)

    a, d, u, w, p = map(rationalise, (start,end,incoming,start_direction,last_direction))
    numerator, denominator = coordinates
    h = numerator*numerator+denominator*denominator
    cos_num = denominator*denominator-numerator*numerator
    sin_num = 2*numerator*denominator
    y = add(scale(cos_num,a),scale(sin_num,w))
    first_normal = add(scale(-sin_num,a),scale(cos_num,w))
    m, n = dot(first_normal,d), dot(first_normal,p)
    ell = dot(first_normal,cross(d,p))
    square = m*m+n*n
    middle_cosine = dot(u,d)*n-m*dot(u,p)
    middle_sine = dot(y,add(scale(-n,d),scale(m,p)))
    reset_numerator = cos_num*m*(m*dot(y,d)+n*dot(y,p))
    denominator = h*h*square
    return (h,cos_num,sin_num,m,n,ell,square,middle_cosine,middle_sine,
            reset_numerator,denominator)


def phase_data(data, signs):
    first_sine, middle_sine, last_sine = signs
    h,c,s,m,n,ell,square,b0,b1,_,denominator = data
    first_r, first_i = c, first_sine*s
    second_r, second_i = h*b0, middle_sine*b1
    third_r, third_i = m, last_sine*n
    re = first_r*second_r-first_i*second_i
    im = first_i*second_r+first_r*second_i
    return re*third_r-im*third_i, re*third_i+im*third_r, -ell, denominator


def reset_equation(data0, data1):
    return data0[-2]*data1[-1]-data1[-2]*data0[-1]


def phase_equation(data0, data1, signs):
    sine0,middle0,first1,middle1,sine1 = signs
    ar,ai,ell0,den0 = phase_data(data0,(1,middle0,sine0))
    br,bi,ell1,den1 = phase_data(data1,(first1,middle1,sine1))
    ratio_real = den1*(ar*br+ai*bi)
    ratio_imag = den1*(ai*br-ar*bi)
    ratio_denom = den0*(br*br+bi*bi)
    h0,h1 = data0[0],data1[0]
    return ((h1*ratio_real*ell0-h0*ratio_denom*ell1)**2
            -(h1*ratio_imag)**2*data0[6])


def certify_boundary(start,end,incoming,context,exact):
    t,s = context.gens()
    zero, one = context.constant(0), context.constant(1)
    for left,right,axis in (((one,zero),(s,one),1), ((t,one),(one,zero),0)):
        data0,data1 = (arm_data(start,end,u,coords,exact)
                      for u,coords in zip(incoming,(left,right),strict=True))
        reset = reset_equation(data0,data1)
        for signs in product((1,-1),repeat=5):
            common = reset.gcd(phase_equation(data0,data1,signs))
            assert common and common.degrees()[axis] == 0
    data0,data1 = (arm_data(start,end,u,(one,zero),exact) for u in incoming)
    if not reset_equation(data0,data1):
        assert all(phase_equation(data0,data1,signs) for signs in product((1,-1),repeat=5))


def scan(first, inputs, quarter_turn=False, certified=None):
    exact, remove = inputs
    start, end, incoming = geometry(first,-1,exact)
    context = fmpq_mpoly_ctx.get(("t","s"),"lex")
    data0, data1 = (arm_data(start,end,u,(t,1),exact,quarter_turn)
                    for u,t in zip(incoming,context.gens(),strict=True))
    h0,h1 = data0[0],data1[0]
    q0,q1 = data0[6],data1[6]
    nonzero = h0,h1,q0,q1
    reset = remove(reset_equation(data0,data1),nonzero)
    assert reset
    if not quarter_turn:
        dot, cross, add, scale = (exact[name] for name in ("dot", "cross", "add", "scale"))
        axis = cross(start, end)
        alignment = dot(start, end)
        for line in incoming:
            target = add(add(scale(alignment, line), cross(axis, line)),
                         scale(dot(axis, line)/(1+alignment), axis))
            assert dot(line, cross(end, target)) != 0
    for signs in product((1,-1),repeat=5):
        rhs = remove(phase_equation(data0,data1,signs),nonzero)
        elimination = reset.resultant(rhs,"s")
        assert elimination and elimination.degrees()[1] == 0, (first,signs)
        if not quarter_turn:
            assert elimination.degrees()[0] == 192, (first,signs)
        content, factors = elimination.factor()
        reconstructed = content
        for factor, exponent in factors:
            assert factor.degrees() != (1,0), (first,signs,factor)
            if certified is not None:
                certify_even_factor(factor, certified)
            reconstructed *= factor**exponent
        assert reconstructed == elimination
    mode = "quarter-turn" if quarter_turn else "direct"
    print(f"{first}: all 32 {mode} resultants exclude rational roots.",flush=True)
    if not quarter_turn:
        certify_boundary(start,end,incoming,context,exact)
        print(f"{first}: the projective boundary has no rational solution.",flush=True)


if __name__ == "__main__":
    here = Path(__file__).parent
    exact = run_path(str(here/"waist-right-loop-correction.py"))
    prior = run_path(str(here/"waist-four-three-elimination.py"))
    certified = set()
    for first in (Q(3,14),Q(1,3)):
        scan(first,(exact,prior["remove_nonzero_factors"]),certified=certified)
        scan(first,(exact,prior["remove_nonzero_factors"]),quarter_turn=True)
    assert len(certified) == 67
