"""Integrate signed affine overlap windows exactly over the Haar plane weight."""
from itertools import product
import sympy as sp

half = sp.Rational(1,2)
one = sp.Integer(1)
zero = sp.Integer(0)
rad = sp.sqrt(3)
scalar_parts = [one,zero,half]


def window_segment(first, last, low, high):
    slope = sp.simplify(last-first)
    if slope == 0:
        return (zero,one) if low<=first<=high else (one,zero)
    a,b = (sp.simplify((bound-first)/slope) for bound in (low,high))
    return min(a,b),max(a,b)


def branch_measure(left,right,aperture):
    centre = left*right
    amplitude = sp.sqrt((1-left**2)*(1-right**2))
    x,y = centre-amplitude,centre+amplitude
    endpoints = [(sp.simplify(sp.chebyshevt(n,x)),sp.simplify(sp.chebyshevt(n,y))) for n in (1,2,3)]
    result = [zero,zero]
    for signs in product((-1,1),repeat=2):
        lower,upper = zero,one
        for (first,last),sign in zip(endpoints,signs):
            lo,hi = window_segment(first,last,sign*half-aperture,sign*half+aperture)
            lower,upper = max(lower,lo),min(upper,hi)
        if upper<=lower:
            continue
        first,last = endpoints[2]
        assert first==last and abs(first) in (0,1)
        result[int(abs(first))] += upper-lower
    return [sp.simplify(value) for value in result]


if __name__ == "__main__":
    p = sp.symbols("p", real=True)
    coordinate = [p/4,3*p/4,1-p]
    for eps in [zero,sp.Rational(1,1000),sp.Rational(1,12),sp.Rational(1,3),(rad-1)/2]:
        masses = [zero,zero]
        for i,j in product(range(3),repeat=2):
            values = branch_measure(scalar_parts[i],scalar_parts[j],eps)
            for k,val in enumerate(values):
                masses[k] += coordinate[i]*coordinate[j]*val
        expect = [2*rad*p*(1-p)*eps, p*(1-p)/2+2*(1-p)**2*eps]
        assert all(sp.simplify(left-right)==0 for left,right in zip(masses,expect))
    print("integrated 9 ordered families on 5 exact windows, including both endpoints")
