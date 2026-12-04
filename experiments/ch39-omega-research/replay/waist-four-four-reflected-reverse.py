"""Verify the quadratic four-edge pairs obtained by reflecting a reversal."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path


CASES = (
    (Q(3,14), -1, Q(1,2), Q(59066622388990801,168322806280140625)),
    (Q(3,14), 1, Q(-1,2), Q(34977560743990321,85136516687640625)),
    (Q(1,3), -1, Q(1,2), Q(690616033369,2193731265625)),
    (Q(1,3), 1, Q(-1,2), Q(2717892167502900512809,6532439788925977515625)),
)

ODD_TRANSPORT_CLASSES = {
    (Q(3, 14), -1): 2*41*277,
    (Q(3, 14), 1): 2*41*197,
    (Q(1, 3), -1): 41,
    (Q(1, 3), 1): 41*197*277,
}


def verify_period_obstruction(a, d, u3, reflected_u1, odd_class, exact):
    dot, cross = (exact[name] for name in ("dot", "cross"))
    terminal_tangent = cross(d, reflected_u1)
    start_tangent = cross(a, u3)
    traces = []
    even_class = odd_class // 2 if odd_class % 2 == 0 else 2*odd_class
    for (line, square_class), sign in product(
        ((reflected_u1, odd_class), (terminal_tangent, even_class)), (-1, 1)
    ):
        trace_plus_one = (
            1 + dot(a, d) + sign*(dot(u3, line) + dot(start_tangent, cross(d, line)))
        )
        assert trace_plus_one > 0
        assert trace_plus_one.numerator % 41 != 0
        assert trace_plus_one.denominator % 41 == 0
        assert trace_plus_one.denominator % 41**2 != 0
        square = trace_plus_one / square_class
        assert isqrt(square.numerator)**2 == square.numerator
        assert isqrt(square.denominator)**2 == square.denominator
        traces.append(trace_plus_one)
    return traces


def certify(case, exact, geometry):
    first, mounting, first_half, expected = case
    add,scale,dot,cross,circle = (
        exact[key] for key in ("add","scale","dot","cross","cosine_sine")
    )
    a,d,(u3,u1) = geometry(first,mounting,exact)
    H = dot(a,d)
    difference = add(a,scale(-1,d))

    def exchange(vector):
        return add(vector,scale(-2*dot(difference,vector)/dot(difference,difference),
                                difference))

    assert exchange(a)==d and exchange(d)==a
    reflected_u1 = exchange(u1)
    odd_class = ODD_TRANSPORT_CLASSES[first, mounting]
    traces = verify_period_obstruction(a, d, u3, reflected_u1, odd_class, exact)
    p = cross(d,reflected_u1)
    w = cross(a,u3)
    ca,sa = circle(first_half)
    y = add(scale(ca,a),scale(sa,w))
    t1 = add(scale(-sa,a),scale(ca,w))
    m,n = dot(t1,d),dot(t1,p)
    square=m*m+n*n
    assert square==expected
    assert (isqrt(square.numerator)**2!=square.numerator
            or isqrt(square.denominator)**2!=square.denominator)
    sign = 1 if m>0 else -1
    w_num = scale(sign,add(scale(m,d),scale(n,p)))
    t4_num = scale(sign,add(scale(-n,d),scale(m,p)))
    z_num = cross(t1,t4_num)
    if dot(y,z_num)<0:
        z_num=scale(-1,z_num)
    path=((a,Q(1)),(y,Q(1)),(z_num,square),(w_num,square),(d,Q(1)))
    reverse=tuple((exchange(vector),size) for vector,size in reversed(path))
    assert dot(path[1][0],u3)==dot(reverse[1][0],u1)==0

    cp,sp = circle(first)
    last = Q(1,3) if first==Q(3,14) else Q(3,14)
    cq,sq = circle(last)
    cb,sb = circle(Q(1,21))
    cg,sg = circle(Q(11,24))
    joint=add(scale(cp,a),scale(sp,u1))
    v1=scale(1/sq,add(scale(cq,d),scale(-1,joint)))
    v3=scale(1/sg,add(scale(cg,d),scale(-1,(cb,sb,0))))
    E=add(scale(H,d),
          scale(-mounting,add(scale(dot(v3,a),cross(d,v1)),
                              scale(dot(cross(d,v3),a),v1))))

    for points in (path,reverse):
        assert all(dot(x,x)==q and dot(E,x)>0 for x,q in points)
        for (x,q),(z,r) in zip(points,points[1:]):
            overlap=dot(x,z)
            assert overlap>0 and overlap*overlap<q*r
        for (x,_),(y,q),(z,_) in zip(points,points[1:],points[2:]):
            assert dot(x,z)*q==dot(x,y)*dot(y,z)
    axis=cross(a,d)
    direct=add(add(scale(H,u3),cross(axis,u3)),
               scale(dot(axis,u3)/(1+H),axis))
    assert dot(direct,p)!=0 and dot(cross(d,direct),p)!=0
    print(f"{first}, {mounting:+d}: verified acute reflected-reverse pair "
          f"over Q(sqrt({square})).")
    print(f"{first}, {mounting:+d}: trace-plus-one values with 41-adic valuation -1: {traces}")


if __name__ == "__main__":
    here=Path(__file__).parent
    core=run_path(str(here/"waist-right-loop-correction.py"))
    source=run_path(str(here/"waist-four-four-direct-scan.py"))
    for case in CASES:
        certify(case,core,source["geometry"])
