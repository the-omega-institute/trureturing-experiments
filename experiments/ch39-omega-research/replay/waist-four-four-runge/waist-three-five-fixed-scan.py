"""Eliminate five-edge matches against the displayed rational three-edge returns."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq, fmpq_mpoly_ctx


CASES = (
    (Q(3,14), -1, Q(615,748), -1, Q(4,5)),
    (Q(3,14), 1, Q(8,25), -1, Q(84,205)),
    (Q(1,3), -1, Q(40,187), -1, Q(2805,2813)),
    (Q(1,3), 1, Q(40,187), 1, Q(2805,2813)),
)

CERTIFIED_EVEN_FACTORS = set()
direct = run_path(str(Path(__file__).with_name("waist-four-four-direct-scan.py")))


def certify_even_factor(factor):
    direct["certify_even_factor"](factor, CERTIFIED_EVEN_FACTORS)


def rational(value):
    return fmpq(value.numerator,value.denominator)


def complex_product(left,right):
    a,b = left
    c,d = right
    return a*c-b*d,a*d+b*c


def exact_angle(edges, signs=None):
    if signs is None:
        signs = (1,) * len(edges)
    value = Q(1),Q(0)
    for cosine,sign in zip(edges,signs,strict=True):
        square = 1-cosine*cosine
        sine = Q(isqrt(square.numerator),isqrt(square.denominator))
        assert sine>0 and sine*sine==square
        value = complex_product(value,(cosine,sign*sine))
    return tuple(map(rational,value))


def model(start,end,incoming,target,known_edges,exact):
    add,scale,dot,cross = (exact[name] for name in ("add","scale","dot","cross"))

    def vector(x):
        return tuple(map(rational,x))

    a,d,u,p,w,v = map(vector,(start,end,incoming,target,cross(start,incoming),
                              cross(end,target)))
    rho = rational(prod(known_edges))
    ring = fmpq_mpoly_ctx.get(("t","s"),"lex")
    def coefficients(first,last):
        t0,t1 = first
        s0,s1 = last
        h,g = t0*t0+t1*t1,s0*s0+s1*s1
        ca,sa,cd,sd = t1*t1-t0*t0,2*t0*t1,s1*s1-s0*s0,2*s0*s1
        Y = add(scale(ca,a),scale(sa,w))
        T = add(scale(-sa,a),scale(ca,w))
        W = add(scale(cd,d),scale(-sd,v))
        U = add(scale(sd,d),scale(cd,v))
        c,b,e = dot(T,U),dot(Y,U),dot(T,W)
        f,j = dot(u,U)*h,dot(T,p)*g
        q = h*h*g*g-c*c
        reset = -ca*cd*c*b*e-rho*h*h*g*g*q
        return reset,(h,g,q),(ca,sa,cd,sd,c,b,e,f,j)
    return ring,coefficients


def phase_equation(data,q,target,signs):
    ca,sa,cd,sd,c,b,e,f,j = data
    sign_a,sign_d,sign_f,sign_j = signs
    target_real,target_imag = target
    H = complex_product(complex_product((ca,sign_a*sa),(cd,sign_d*sd)),
                        complex_product((b,sign_f*f),(e,sign_j*j)))
    return target_real*H[0]+target_imag*H[1]+c*q


def affine(ring,coefficients,target,remove,certify_parity=False,allow_zero=False):
    t,s=ring.gens()
    raw_reset,divisors,data=coefficients((t,1),(s,1))
    reset=remove(raw_reset,divisors)
    q=divisors[-1]
    assert reset
    for signs in product((1,-1),repeat=4):
        length = remove(phase_equation(data,q,target,signs),divisors)
        assert length
        result = reset.resultant(length,"s")
        assert result
        content, factors = result.factor()
        reconstruction = content
        for factor, exponent in factors:
            reconstruction *= factor**exponent
            if factor.degrees() == (1,0):
                terms = factor.to_dict()
                root = -terms.get((0,0),0)/terms[(1,0)]
                assert abs(root) == 1 or (allow_zero and root == 0)
            elif certify_parity:
                certify_even_factor(factor)
        assert reconstruction == result


def projective(ring,coefficients,target):
    t,s=ring.gens()
    zero,one=ring.constant(0),ring.constant(1)
    for first,last,axis in (((one,zero),(s,one),1),((t,one),(one,zero),0)):
        reset,divisors,data=coefficients(first,last)
        for signs in product((1,-1),repeat=4):
            common=reset.gcd(phase_equation(data,divisors[-1],target,signs))
            assert common and common.degrees()[axis] == 0
    reset,divisors,data=coefficients((one,zero),(one,zero))
    if not reset:
        assert all(phase_equation(data,divisors[-1],target,signs)
                   for signs in product((1,-1),repeat=4))


def scan(start,end,incoming,target,known_edges,inputs,all_phases=False):
    exact,remove=inputs
    ring,coefficients=model(start,end,incoming,target,known_edges,exact)
    if not all_phases:
        affine(ring,coefficients,exact_angle(known_edges),remove)
        return
    dot=exact["dot"]
    squared=1-dot(incoming,target)**2
    assert squared>0 and (isqrt(squared.numerator)**2!=squared.numerator
                          or isqrt(squared.denominator)**2!=squared.denominator)
    for signs in product((1,-1),repeat=3):
        phase=exact_angle(known_edges,signs)
        affine(ring,coefficients,phase,remove,certify_parity=True)
        projective(ring,coefficients,phase)


def certify_new_target(exact, geometry, remove, clock_direction):
    order, mounting = Q(1, 3), -1
    start, end, (three, one) = geometry(order, mounting, exact["core"])
    vertices, cosines = exact["return_path"](
        start, end, one, Q(10334, 19115), -1, Q(75093987, 81409445))
    clock = clock_direction(start, end, one, order, mounting, exact["core"])
    assert all(exact["dot"](clock, vertex) > Q(1, 2) for vertex in vertices)
    terminal = exact["transport"](vertices, three)
    scan(start, end, three, terminal, cosines, (exact, remove))
    print("Rank-two target -10334/19115: all 16 signs exclude rational markers.", flush=True)


if __name__=="__main__":
    here=Path(__file__).parent
    exact=run_path(str(here/"waist-independent-return.py"))
    phases=run_path(str(here/"waist-four-three-elimination.py"))
    source=run_path(str(here/"waist-four-four-direct-scan.py"))
    for first,mounting,angle,orientation,last in CASES:
        start,end,(u3,u1)=source["geometry"](first,mounting,exact["core"])
        for canonical,outgoing,other,half_angle,sign,cosine in (
            (True,u3,u1,Q(35,86),1,Q(2784,3145)),
            (False,u1,u3,angle,orientation,last),
        ):
            path,edges=exact["return_path"](start,end,outgoing,half_angle,sign,cosine)
            target=exact["transport"](path,other)
            scan(start,end,other,target,edges,
                 (exact,phases["remove_nonzero_factors"]),all_phases=True)
            print(f"{first}, {mounting:+d}, original three-leg arm={canonical}: "
                  "all phase signs and projective boundaries exclude odd-degree matches.",
                  flush=True)
    assert len(CERTIFIED_EVEN_FACTORS) == 547
    clock_direction = run_path(str(here/"waist-four-five-fixed-four.py"))["clock_direction"]
    certify_new_target(exact, source["geometry"], phases["remove_nonzero_factors"],
                       clock_direction)
