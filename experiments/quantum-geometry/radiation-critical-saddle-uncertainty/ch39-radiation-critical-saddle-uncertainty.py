"""Check actual critical scale constants and nonlinear graph bounds."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, log, pi, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}


def force_fixture(a):
    m,M=2.99,3.01
    beta=lambda k:(1+sqrt(1+4*k))/2
    gamma=lambda k:(-1+sqrt(1+4*k))/2
    # Compactly modify F' around q=0 using a smooth cutoff.
    radius=0.00035
    def cutter(x):
        z=abs(x)/radius
        if z<=1:
            return 1.
        if z>=2:
            return 0.
        return 1 - zsmooth(z-1)

    def zsmooth(z):
        b,c=exp(-1/z),exp(-1/(1-z))
        return b/(b+c)

    def perturbation(x):
        return cutter(x)*(3*exp(4*x)-3)

    def force(q):
        bound=max(-2*radius,min(2*radius,q))
        return 3*q+quad(perturbation,0,bound,epsabs=1e-15)[0]

    slopes=(-beta(3),gamma(3))
    for slope in slopes:
        for sign in (-1,1):
            start=sign*1e-6
            initial=slope*start+6*start*start/(3*slope+1)
            result=solve_ivp(lambda q,s:-1+force(q)/s[0],(start,sign*5.),
                             [initial],rtol=1e-11,atol=1e-13,
                             dense_output=True,max_step=.05)
            assert result.success
            nodes=sign*np.geomspace(abs(start),5.,120)
            values=result.sol(nodes)[0]
            ratio=values/nodes
            if slope<0:
                assert np.all((-ratio>=beta(m)) & (-ratio<=beta(M)))
            else:
                assert np.all((ratio>=gamma(m)) & (ratio<=gamma(M)))
    alo,ahi=m/beta(M),M/beta(m)
    blo,bhi=-M/gamma(m),-m/gamma(M)
    gap=(m/beta(M)+1)+(m/gamma(M)-1)
    assert gap>3.5
    # Van der Corput bound for the restricted momentum kernel.
    radius_factor=10.
    alpha=min(1e-8,1e-5*a)
    overlap=6*radius_factor*sqrt(alpha)/(pi*sqrt(2*a*gap))
    lower=radius_factor**2/(1+radius_factor**2)*(1-overlap)
    assert lower>.9
    slope_lower=min(2*alo+1,-2*bhi-1)*lower
    large_loss=max(2*ahi,-2*blo)
    assert slope_lower>1
    print("sampled nonlinear graph slope bounds passed")
    print("projection overlap cap",overlap,"uncertainty lower",lower)
    print("bounded-log mean escape bound",(slope_lower-1)/large_loss)


def scales():
    expected={
        (4,0,0,1):0, (2,2,0,0):0, (2,0,2,0):0,
        (1,3,0,0):Q(1,2), (1,1,2,0):Q(1,2),
        (0,4,0,0):1, (0,2,2,0):1, (0,0,4,0):1,
        (1,0,2,0):Q(3,4),(0,1,2,0):Q(5,4),(2,0,0,0):Q(1,2)
    }
    for (x,eta,trans,coefficient),value in expected.items():
        assert 2-Q(3,4)*x-Q(1,4)*(eta+trans)+coefficient==value
    # Division by h in Heisenberg and h, sqrt(h) commutator parameters.
    errors={j:Q(j)+Q(3-j,2)-1 for j in (1,2,3)}
    assert errors=={1:1,2:Q(3,2),3:2}
    print("actual normal monomial powers and mixed third contractions passed")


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
    actual=source["critical"]["actual_symbol"](source["two"])
    tc,y,kappa,a,_=source["critical"]["threshold_and_shear"](actual)
    assert a>0 and kappa>0
    print("actual threshold t, a, kappa",*(mp.nstr(v,14) for v in (tc,a,kappa)))
    print("recentered longitudinal saddle log position",log(3/(32*float(a*kappa)))/4)
    force_fixture(float(a))
    scales()


if __name__=="__main__":
    main()
