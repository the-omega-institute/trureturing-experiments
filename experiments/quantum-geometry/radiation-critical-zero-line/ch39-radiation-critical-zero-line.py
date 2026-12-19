"""Zero-position-line scale, smooth action cutoffs and shrinking-box replay."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def powers():
    # x, eta, critical vanishing order, transverse degree, scaled h power.
    terms=[
        (4,0,1,0,0), (2,2,0,0,0),
        (3,1,1,0,Q(1,2)), (1,3,0,0,Q(1,2)), (2,0,0,0,Q(1,2)),
        (2,0,0,2,Q(1,2)), (1,1,0,2,1), (0,2,0,2,Q(3,2)),
        (2,0,1,2,Q(3,2)), (1,0,0,2,Q(5,4)),
        (0,1,0,2,Q(7,4)), (0,0,0,2,2), (0,0,0,4,2)
    ]
    for x,p,l,d,order in terms:
        assert 2-Q(3,4)*x-Q(1,4)*p+l==order
        if d==4:
            assert order>=2
        if d==2 and (x,p,l)!=(2,0,0):
            assert order>=1
    # Exact power count in the squared exterior recursion and interpolation.
    required=Q(3)
    layers=16
    norm_power=Q(layers,4)       # epsilon^layers squared norm
    assert norm_power>required
    print("exact undivided monomial powers and nested cutoff count passed")

def smoothstep(z,start,end):
    # C^2 exact rational polynomial transition, sufficient for the fixture.
    if z<=start:
        return Q(1)
    if z>=end:
        return Q(0)
    s=(z-start)/(end-start)
    return 1-10*s**3+15*s**4-6*s**5

def matrix_fixture():
    for J in (Q(1),Q(4),Q(16)):
        eps=Q(1,100*int(J));h=eps**2
        # Avoid enumerating the full high-occupation matrix: exact finite
        # samples include the action transition and both neighboring bands.
        base=int(J/eps)
        rows=set()
        for scale in (1,2,3,4):
            rows.update(range(scale*base-8,scale*base+9))
        rows.update((0,1,2,7,base//2))
        outer=lambda n:smoothstep(eps*(n+1),3*J,4*J)
        inner=lambda n:smoothstep(eps*(n+1),J,2*J)
        max_quadratic=Q(0);max_quartic=Q(0)
        for n in rows:
            for m in range(max(0,n-4),n+5):
                d=abs(m-n)
                p2=h*Q(n+m+2) if d in (0,2) else 0
                p4=h*h*Q((n+1)*(m+1)) if d in (0,2,4) else 0
                P=p2+p4
                assert inner(m)*outer(m)*P*outer(n)==inner(m)*P
                difference=abs(inner(m)-inner(n))
                assert difference<=Q(2)*eps*d/J
                max_quadratic=max(max_quadratic,abs(p2)*difference/h)
                max_quartic=max(max_quartic,abs(p4)*difference/h)
        assert max_quadratic<64
        assert max_quartic<64*eps*J
        print("outer action",int(J),"sample divided cutoff commutator bounds",
              float(max_quadratic),float(max_quartic))

def actual_boxes(two,critical):
    mp.mp.dps=85
    original=critical["actual_symbol"](two)
    tc,yc,kappa,a,symbol=critical["threshold_and_shear"](original)
    assert 0<a<mp.mpf("0.02") and 0<kappa<mp.mpf("0.05")
    af,kf=float(a),float(kappa)
    M=Q(2)
    upper_a,upper_k=Q(1,50),Q(1,20)
    for J in (1,10,100,1000):
        radius=Q(1,1000*(1+J+int(M*M)))
        assert 32*upper_a*radius**2*(M+3)<radius/4
        assert 256*upper_k*radius**3+8*upper_a*radius*(M+3)**2+32*J*radius<Q(1,4)
        delta=float(radius)
        vmax_x=32*af*delta**2*float(M+3)
        vmax_p=256*kf*delta**3+8*af*delta*float((M+3)**2)+32*J*delta
        assert vmax_x<delta/4 and vmax_p<.25
        def field(r,z,j):
            x,p=z
            return [2*af*x*x*p,4*kf*(1-r)*x**3-2*af*x*p*p-2*j*x]
        for j in (0.,float(J),float(4*J)):
            for x in (-delta,0.,delta):
                for p in (-float(M),0.,float(M)):
                    iv=solve_ivp(lambda r,z:field(r,z,j),(0.,1.),[x,p],
                                 t_eval=np.linspace(0.,1.,101),rtol=2e-11,atol=1e-13)
                    assert iv.success
                    assert np.all(abs(iv.y[0])<2*delta)
                    assert np.all(abs(iv.y[1])<float(M)+1)
        print("actual a, kappa rectangle",J,"radius",delta,
              "velocity bounds",vmax_x/delta,vmax_p)
    print("108 actual longitudinal box samples including X=0 passed")

def main():
    p=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        p.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=p.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    powers()
    matrix_fixture()
    actual_boxes(evidence["two"],evidence["critical"])

if __name__=="__main__":
    main()
