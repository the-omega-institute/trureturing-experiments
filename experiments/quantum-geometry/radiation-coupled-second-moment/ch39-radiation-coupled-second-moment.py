"""Check the mixed third Moyal coefficient and dilation-square correction."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
from runpy import run_path

import mpmath as mp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "channels": ("radiation-two-standing-quantum-channels", "a4358004e9554ea772968b6143525700cc2a868d3f4c9dcf77741d023c842987"),
    "moving": ("radiation-two-standing-moving-loss", "d80764c66f4bf8b67fa242f63834fd0c13c0f2868fa03cfd803464cff729a0f1"),
}
ZERO = (0,0,0,0)
DILATION = (0,0,1,1)


def add(*terms):
    result = defaultdict(mp.mpc)
    for polynomial, factor in terms:
        for powers, coefficient in polynomial.items():
            result[powers] += factor*coefficient
    return dict(result)


def multiply(left,right):
    result = defaultdict(mp.mpc)
    for p,a in left.items():
        for q,b in right.items():
            result[tuple(i+j for i,j in zip(p,q))] += a*b
    return dict(result)


def star(left,right,order=None):
    """Finite monomial Weyl product, with optional exact Moyal degree."""
    result=defaultdict(mp.mpc)
    for p,a in left.items():
        for q,b in right.items():
            if not a or not b:
                continue
            limits=(min(p[0],q[1]), min(p[1],q[0]), min(p[2],q[3]), min(p[3],q[2]))
            for i,j,k,l in product(*(range(bound+1) for bound in limits)):
                n=i+j+k+l
                if order is not None and n!=order:
                    continue
                forward=(i,j,k,l)
                backward=(j,i,l,k)
                coefficient=a*b*(mp.j/2)**n*(-1)**(j+l)
                for e,h in zip(p,forward):
                    coefficient*=comb(e,h)*factorial(h)
                for e,h in zip(q,backward):
                    coefficient*=comb(e,h)
                powers=tuple(h1+h2-d1-d2 for h1,h2,d1,d2 in zip(p,q,forward,backward))
                result[powers]+=coefficient
    return dict(result)


def bound(poly):
    return max((abs(a) for a in poly.values()),default=mp.mpf(0))


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=root/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    source={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        source[key]=run_path(str(path))
    mp.mp.dps=85
    two,channels,moving=(source[key] for key in PINS)
    moment=Q("0.02746")
    poly=moving["fixed_chart"](channels,two,moment)
    y,_=moving["slope_and_speed"](channels,two,moment)
    g=channels["pure_derivative"](poly,y)
    rows=channels["identity_rows"]()
    rows[3][2]=y
    a=channels["substitute"](poly,rows)
    tol=mp.mpf("1e-65")
    assert abs(a.get((0,0,4,0),0))<tol
    assert abs(a.get((0,0,3,1),0)-g)<tol
    assert abs(a.get((0,0,3,0),0))<tol
    a={key:value for key,value in a.items() if abs(value)>tol}
    B={(i,j,0,0):value for (i,j,k,l),value in a.items()
       if i+j==2 and k==2 and l==0}
    det=B[2,0,0,0]*B[0,2,0,0]-(B.get((1,1,0,0),0)/2)**2
    assert det>0
    J=add(({ZERO:1,(0,0,0,2):g*g},1),(B,-1))
    F=multiply(J,J)
    # All third contractions of the actual polynomial against the quadratic-square model.
    third=add((star(a,F,order=3),mp.j),(star(F,a,order=3),-mp.j))
    predicted=-8*g*g*det
    assert abs(third[DILATION]-predicted)<tol
    assert abs(predicted)>mp.mpf("1e-13")
    assert bound({key:value for key,value in third.items() if key[2]>0 and key!=DILATION})<tol
    print("Nonzero mixed third Moyal dilation coefficient",mp.nstr(predicted,16))

    # Exact quadratic factorization fixture from the x^2 row of a/x^2.
    T={DILATION:1}
    K0={(i,j,0,l):value for (i,j,k,l),value in a.items() if k==2}
    Qsym=add((J,g))
    K=add((T,g),(K0,1))
    TQT=add((star(star(T,Qsym),T),1),(multiply(multiply(T,Qsym),T),-1))
    assert bound({key:value for key,value in TQT.items() if key[2]>0})<tol
    assert bound({key:value for key,value in TQT.items() if sum(key)>2})<tol
    K0QK0=add((star(star(K0,Qsym),K0),1),(multiply(multiply(K0,Qsym),K0),-1))
    assert bound({key:value for key,value in K0QK0.items() if sum(key)>2})<tol
    cross=add((star(star(T,Qsym),K0),1),
              (star(star(K0,Qsym),T),1),
              (multiply(multiply(T,Qsym),K0),-2))
    real_second=add((star(Qsym,K0,order=2),1))
    assert bound({key:value for key,value in real_second.items() if key!=ZERO})<tol
    bounded_cross=add((cross,1),(star(T,real_second),-1),(star(real_second,T),-1))
    assert bound({key:value for key,value in bounded_cross.items() if key[2]>0})<tol
    assert bound({key:value for key,value in bounded_cross.items() if sum(key)>2})<tol
    all_error=add((star(star(K,Qsym),K),1),(multiply(multiply(K,Qsym),K),-1))
    decomposed=add((TQT,g*g),(K0QK0,1),(cross,g))
    assert bound(add((all_error,1),(decomposed,-1)))<tol
    print("Quadratic sandwich and mixed remainder checked; bounded real correction",
          mp.nstr(real_second.get(ZERO,0).real,16))
    print("Actual coefficient Moyal and square-factorization replay passed.")


if __name__=="__main__":
    main()
