"""Replay coefficient support, critical scales and matrix-correction cancellation."""
from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def finite_band_fixture():
    from math import factorial, prod
    # e < 3, so this rational b is smaller than 1/(200e(C+1)).
    constant = Q(2)
    b = 1 / (600 * (constant + 1))
    for n in (2, 4, 8, 16, 32):
        h = b / n
        cutoff = n
        bound = (constant * h)**n * prod((cutoff + 4*j + 1)**2 for j in range(n)) / factorial(n)
        assert bound <= Q(1, 2)**n
    print("exact finite-band simplex-product fixture passed")


def scale_exponents():
    # Each entry is (longitudinal x power, eta power, transverse
    # degree, coefficient vanishing order, expected h exponent).
    terms = [
        (4,0,0,1,0), (2,2,0,0,0),
        (3,1,0,1,Q(1,2)), (1,3,0,0,Q(1,2)),
        (2,0,2,0,Q(1,2)), (2,0,0,0,Q(1,2)),
        (4,0,0,2,1), (2,2,0,1,1),
        (0,4,0,0,1), (1,1,2,0,1), (1,1,0,0,1),
        (1,0,2,0,Q(5,4)), (1,0,0,0,Q(5,4)),
        (0,2,2,0,Q(3,2)), (0,2,0,0,Q(3,2)),
        (2,0,2,1,Q(3,2)), (3,1,0,2,Q(3,2)),
        (1,3,0,1,Q(3,2)), (2,0,0,1,Q(3,2)),
        (0,1,2,0,Q(7,4)), (0,1,0,0,Q(7,4)),
        (0,0,4,0,2), (0,0,2,0,2), (0,0,0,0,2),
    ]
    for j,k,degree,order,expected in terms:
        assert 2-Q(3,4)*j-Q(1,4)*k+order == expected
    print("exact scaled exponents passed, including h^(5/4) cubic and linear terms")

def matrix_fixture():
    # Rational oscillator gaps and an artificial real symmetric quadratic
    # coupling with n↔n+2. Check the gap cancellation on arbitrary retained
    # columns with two additional levels. The oscillator normalization
    # square roots play no role in the algebra of the cancellation.
    N=17
    omega=Q(7,3)
    x=Q(5,7)
    b=[-omega*(Q(n)+Q(1,2)) for n in range(N+3)]
    for coefficient in (Q(3,11),Q(-5,13)):
        D=lambda m,n: coefficient*(m+n+1) if abs(m-n)==2 else Q(0)
        C=lambda m,n: -D(m,n)/(x*x*(b[m]-b[n])) if m!=n else Q(0)
        for n in range(N+1):
            for m in range(N+3):
                assert C(m,n)==-C(n,m)
                assert D(m,n)+x*x*(b[m]-b[n])*C(m,n)==0
    # A choice of exponent alpha from the allowed growing window.
    alpha=Q(1,8)
    assert Q(3,2)-2*alpha-1==Q(1,4)  # residual divided by h
    assert Q(1,4)-alpha==Q(1,8)      # Q^(1/2) bound
    print("exact finite matrix cancellation and sample channel-growth exponents passed")

def actual_fixture(two,critical):
    with redirect_stdout(StringIO()):
        quartic=two["tables"]()
        cubic=two["trace_coefficients"](Q(2))[0]
    assert all(sum(key[:2]) in (0,2,4) and sum(key[:4])==4 for key in quartic)
    assert all(sum(key[:2])==2 and sum(key[:4])==3 for key in cubic)
    mp.mp.dps=85
    symbol=critical["actual_symbol"](two)
    tc,yc,kappa,a,sheared=critical["threshold_and_shear"](symbol)
    # Mixed transverse second-order coefficient of x² at criticality.
    mixed={}
    for key,value in sheared.items():
        if key[2:4]==(2,0) and sum(key[:2])==2:
            mixed[key[:2]]=mixed.get(key[:2],mp.mpf(0))+value*tc**key[4]
    m00,m01,m11=mixed[2,0],mixed[1,1]/2,mixed[0,2]
    det=m00*m11-m01*m01
    assert m00<0 and m11<0 and det>0
    print("critical conformal clock",mp.nstr(tc,18),"slope",mp.nstr(yc,15))
    print("a",mp.nstr(a,15),"kappa",mp.nstr(kappa,15),
          "negative mixed determinant",mp.nstr(det,15))
    # A conservative rational box at this conformal-clock normalization.
    # The computed critical constants are diagnostic values. The box
    # criterion is exact for any a,kappa satisfying the rational bound.
    assert 0<a and 0<kappa and a+kappa<mp.mpf(1)/16
    L=Q(1,2)
    assert 4*Q(1,16)*L*L<Q(1,8)
    af,kf=float(a),float(kappa)
    def field(t,z):
        x,p=z
        return [-2*af*x*x*p,-4*kf*t*x**3+2*af*x*p*p]
    grid=np.linspace(1.,0.,100)
    for x in (float(L/2),float(5*L/8),float(3*L/4)):
        for p in (-float(L/4),0.,float(L/4)):
            iv=solve_ivp(field,(1.,0.),[x,p],t_eval=grid,rtol=1e-11,atol=1e-13)
            assert iv.success
            assert np.all(iv.y[0]>float(L/4)) and np.all(iv.y[0]<float(L))
            assert np.all(abs(iv.y[1])<float(L/2))
    print("nine numerical backward-flow samples stay in the regular box")

def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=root/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    data={}
    for key,(_,digest) in PINS.items():
        source=getattr(args,key)
        assert sha256(source.read_bytes()).hexdigest()==digest
        data[key]=run_path(str(source))
    finite_band_fixture()
    scale_exponents()
    matrix_fixture()
    actual_fixture(data["two"],data["critical"])

if __name__=="__main__":
    main()
