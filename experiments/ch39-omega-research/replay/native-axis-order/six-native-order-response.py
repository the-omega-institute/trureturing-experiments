"""Exact native reference-orbit gap for a rationally calibrated seed."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
from math import prod

ops=run_path(str(Path(__file__).with_name("native-axis-frame.py")))
mul,conjugate=ops["mul"],ops["conjugate"]
H=[tuple(Q(s*(i==j)) for i in range(4)) for j in range(4) for s in (-1,1)]
H+= [tuple(Q(t,2) for t in signs) for signs in product((-1,1),repeat=4)]

def disc(q):
    w,x,y,z=q
    return w*x*y*z*prod(w+a*x+b*y+c*z for a,b,c in product((-1,1),repeat=3))

def run():
    p=tuple(Q(t,5) for t in (2,1,4,2))
    orbit={mul(mul(l,p),conjugate(r)) for l,r in product(H,repeat=2)}
    assert len(orbit)==288
    scale=None
    # Clearing (1+t²)^12 leaves a degree at most 24 polynomial in t for the sixth moment.
    for v in range(25):
        t=Q(v,7)
        q=tuple(a/(1+t*t) for a in (t,t*t,1,t))
        lifts=[sum(a*b for a,b in zip(u,q,strict=True)) for u in orbit]
        flipped=[sum(a*b for a,b in zip(u,(*q[:3],-q[3]),strict=True)) for u in orbit]
        for j in range(1,7):
            gap=sum(val**(2*j) for val in lifts)-sum(val**(2*j) for val in flipped)
            gap/=len(orbit)
            if j<6:
                assert gap==0
            elif disc(q):
                quotient=gap/disc(q)
                if scale is None:scale=quotient
                assert quotient==scale
            else:
                assert gap==0
    print("native orbit",len(orbit),"conditional ordered sixth-probability difference over D(Q+)",scale)
    assert scale==Q(-130977,1953125)
    return scale

if __name__=="__main__":
    run()
