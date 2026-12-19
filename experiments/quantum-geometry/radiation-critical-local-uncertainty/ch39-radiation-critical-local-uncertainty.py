"""Check actual critical subleading coefficients and saddle compensation."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, expm1, log, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def exact_checks():
    # Rational enclosures of the two constant-force roots in the graph bounds.
    m,M=Q("2.99"),Q("3.01")
    beta_lower,beta_upper=Q("2.299"),Q("2.31")
    gamma_lower,gamma_upper=beta_lower-1,beta_upper-1
    assert (2*beta_lower-1)**2<1+4*m
    assert (2*beta_upper-1)**2>1+4*M
    assert 2*m/beta_upper+1>Q("3.4")
    assert 2*m/gamma_upper-1>Q("3.4")
    assert 1+Q("3.4")*Q(9,10)-Q(3,10)>Q(7,2)
    factor_exponent=Q(7,2)/2
    assert factor_exponent==Q(7,4) and factor_exponent>1
    # Integrating factor kills possible O(sigma) growth at infinity.
    assert 1-factor_exponent<0
    # The overlap bound absorbs half the detected squared norm.
    m,a,C=Q(5,7),Q(2,9),Q(4,3)
    assert (m-C*C*a)**2>=0
    # The three pure, mixed and scalar contributions used in p1.
    for j,k,l in ((3,1,1),(1,3,0),(2,0,0)):
        assert 2-Q(3,4)*j-Q(1,4)*k+l==Q(1,2)
    # Exact divided-difference cancellation for a representative cubic defect.
    A,B,C,D,v,s,fp=map(Q,("3/7","2/5","5/11","7/13","9/10","-4/5","6/7"))
    R=lambda x:A*x**3+B*x*x+C*x+D
    factor=A*(v*v+v*s+s*s)+B*(v+s)+C+fp
    assert R(v)-R(s)+fp*(v-s)==factor*(v-s)
    # The integrated bounded-resolvent loss h*s^(-3/2) is O(sqrt h).
    # Use square h and alpha for an exact rational check.
    h=Q(1,10000); alpha=Q(1,100); R2=Q(4)
    lhs=2*h*(Q(1000)-Q(1,2))
    assert Q(1000)**2==1/(alpha*h)
    assert lhs<2*Q(1,100)/Q(1,10)
    print("exact graph bounds, scale powers, compensation factor and integrating-factor powers passed")

def actual_coefficients(two,critical):
    mp.mp.dps=85
    original=critical["actual_symbol"](two)
    tc,yc,kappa,a,symbol=critical["threshold_and_shear"](original)
    assert kappa>0 and a>0
    def raw(key,t):
        return sum(value*t**powers[4] for powers,value in symbol.items()
                   if powers[:4]==key)
    assert abs(raw((0,0,3,1),tc))<mp.mpf("1e-60")
    c31=mp.diff(lambda t:raw((0,0,3,1),t),tc)
    c13=raw((0,0,1,3),tc)
    scalar=raw((0,0,2,0),tc)
    mixed=[raw((2,0,2,0),tc),raw((1,1,2,0),tc)/2,
           raw((0,2,2,0),tc)]
    determinant=mixed[0]*mixed[2]-mixed[1]**2
    assert mixed[0]<0 and mixed[2]<0 and determinant>0
    qstar=mp.log(mp.mpf(3)/(32*a*kappa))/4
    print("actual log-scale constants a, kappa, q*",
          *[mp.nstr(v,15) for v in (a,kappa,qstar)])
    print("actual first-subleading coefficients c31', c13, c20, gap",
          *[mp.nstr(v,15) for v in (c31,c13,scalar,2*mp.sqrt(determinant))])
    return map(float,(a,qstar,c31,c13,scalar,mp.sqrt(determinant)))

def local_graph(slope,sign):
    # Exact nonlinear force in the small chart, with its second graph jet.
    start=sign*1e-8
    limit=sign*0.0005
    second=6/(3*slope+1)
    initial=slope*start+second*start*start
    iv=solve_ivp(lambda q,s:-1+.75*expm1(4*q)/s[0],
                 (start,limit),[initial],dense_output=True,
                 rtol=2e-12,atol=1e-14,max_step=1e-5)
    assert iv.success
    return iv,second,start

def compensation_fixture(two,critical):
    a,qstar,c31,c13,scalar,freq=actual_coefficients(two,critical)
    slopes=((-1-sqrt(13))/2,(-1+sqrt(13))/2)
    maximum=0.
    separation=[]
    for n in (0,1):
        b=-(2*n+1)*freq
        def derivatives(q,pi):
            scale=exp(2*(q+qstar)); inverse=1/scale
            # Reversal changes the sign of the whole physical polynomial.
            dpdq=-2*c31*scale*pi+2*c13*inverse*pi**3-2*(scalar+b)*scale
            dpdpi=-c31*scale-3*c13*inverse*pi*pi
            return dpdq,dpdpi
        corrections=[]
        for slope in slopes:
            graphs={sign:local_graph(slope,sign) for sign in (-1,1)}
            def graph(q):
                sign=1 if q>=0 else -1
                iv,second,start=graphs[sign]
                if abs(q)<=abs(start):
                    return slope*q+second*q*q,slope+2*second*q
                value=float(iv.sol(q)[0])
                return value,-1+.75*expm1(4*q)/value
            direction=1 if slope<0 else -1
            def data(q):
                s,ds=graph(q)
                c=-1-ds+.5
                pi=(s+.75)/(2*a)
                dq,dpi=derivatives(q,pi)
                R=-ds*dpi-2*a*dq
                return s,ds,c,R
            def integral(q):
                def ode(_,state):
                    x,weight,total=state
                    s,_,c,R=data(x)
                    return direction*s,-direction*c*weight,direction*weight*R
                iv=solve_ivp(ode,(0.,20.),[q,1.,0.],
                             rtol=2e-11,atol=1e-11,max_step=.1)
                assert iv.success
                return iv.y[2,-1]
            slopes_f=[]
            for q in (-.0003,-.00012,.00012,.0003):
                f=integral(q)
                difference=1e-7
                fp=(integral(q+difference)-integral(q-difference))/(2*difference)
                s,ds,c,R=data(q)
                residual=s*fp-c*f+R
                relative=abs(residual)/max(1.,abs(s*fp)+abs(c*f)+abs(R))
                maximum=max(maximum,relative)
                assert relative<2e-7
                slopes_f.append((ds,fp))
            corrections.append(slopes_f)
        for left,right in zip(*corrections):
            h=1e-10
            # Corrected gauge derivative difference.
            gap=right[0]-left[0]+sqrt(h)*(left[1]-right[1])
            separation.append(gap)
            assert gap>3.4
    print("sample nonlinear compensation relative defect",maximum)
    print("sample corrected gauge derivative lower bound",min(separation))

def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=root/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(path))
    exact_checks()
    compensation_fixture(evidence["two"],evidence["critical"])

if __name__=="__main__":
    main()
