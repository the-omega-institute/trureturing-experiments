"""Actual pure logarithmic escape and supercritical-radius chart replay."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import exp, log, sqrt

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def exact_identities():
    x,y,d,dy=map(Q,("5/3","2/7","3/11","4/13"))
    for degree in range(1,5):
        xdot=x**(degree-1)*dy
        pdot=-x**(degree-1)*(degree*d-y*dy)
        assert (pdot-y*xdot)/x==-degree*x**(degree-2)*d
    # Use exact rational square-root-free local parameters R=integer, eps.
    eps,R=Q(1,9),Q(45)
    lam=1/(eps*eps*R*R)
    hb=1/(eps*R*R)
    assert hb==eps*lam
    assert R**2/(eps**2*R**4)==lam
    assert 1/(eps*eps*R**4)==hb**2
    assert lam/hb==1/eps
    # Inverse-radius and local residual scaling does not require a lower
    # bound on the small positive lambda.
    for ratio in (Q(1,10),Q(1,10**6)):
        l=eps*ratio
        assert l<=eps and eps*l<=eps**2
        assert l/eps<=1
    print("exact pure slope equation and local escape scales passed")

class ActualRows:
    def __init__(self,symbol,tc):
        self.tc=tc
        self.groups=defaultdict(list)
        for key,value in symbol.items():
            first,degree=key[0]+key[1],key[2]+key[3]
            assert first%2==0
            assert not (first==0 and degree==3)
            self.groups[first,degree,key[0],key[3]].append((key[4],-value))

    def coefficients(self,relative):
        t=self.tc*(1+201*mp.mpf(relative)/self.tc)**(mp.mpf(1)/201)
        discount=(t/self.tc)**(-200)
        return {key:discount*sum(value*t**p for p,value in row)
                for key,row in self.groups.items()}

    @staticmethod
    def polynomial(rows,first,degree,power,y,argument_factor=1):
        v=mp.mpf(0);dy=mp.mpf(0)
        for k in range(degree+1):
            c=rows.get((first,degree,power,k),0)
            v+=c*y**k
            if k:
                dy+=argument_factor*k*c*y**(k-1)
        return v,dy

    def pure_isotropic(self,h,T,s,y,ell):
        hb=mp.mpf(h)/T
        rows=self.coefficients(h-hb*s)
        Y=mp.mpf(y);ell=mp.mpf(ell)
        FY=mp.mpf(0);numerator=mp.mpf(0)
        for degree in (0,1,2,4):
            f,fy=self.polynomial(rows,0,degree,0,Y)
            factor=(hb*ell)**(mp.mpf(4-degree)/2)
            FY+=factor*fy
            numerator+=mp.mpf(degree)/2*factor*f
        return float(FY),float(numerator)

    def local(self,eps,ratio,n,s,Y,ell):
        eps,ratio=mp.mpf(eps),mp.mpf(ratio)
        lam=eps*ratio
        hb=eps*lam
        Y,ell=mp.mpf(Y),mp.mpf(ell)
        rows=self.coefficients(eps**2*(1-ratio*s))
        y=eps*Y
        f,fy=self.polynomial(rows,0,4,0,y,eps)
        f,fy=f/eps**2,fy/eps**2
        c2,c2Y=self.polynomial(rows,0,2,0,y,eps)
        c1,c1Y=self.polynomial(rows,0,1,0,y,eps)
        factor=eps*mp.sqrt(lam)*mp.sqrt(ell)
        def mixed(power):
            b,bY=self.polynomial(rows,2,2,power,y,eps)
            c,cY=self.polynomial(rows,2,1,power,y,eps)
            return b+factor*c,bY+factor*cY,factor*c/2
        a,aY,al=mixed(2)
        b,bY,bl=(x/2 for x in mixed(1))
        c,cY,cl=mixed(0)
        det=a*c-b*b
        assert a>0 and det>0
        freq=mp.sqrt(det)
        freqY=(aY*c+a*cY-2*b*bY)/(2*freq)
        freql=(al*c+a*cl-2*b*bl)/(2*freq)
        eta=(2*n+1)*freq
        etaY=(2*n+1)*freqY
        etal=(2*n+1)*freql
        FY=(fy+lam*ell*(etaY+c2Y)
              +eps*lam**mp.mpf("1.5")*ell**mp.mpf("1.5")*c1Y)
        numerator=(2*f+lam*ell*(eta+c2-etal)
              +mp.mpf(".5")*eps*lam**mp.mpf("1.5")*ell**mp.mpf("1.5")*c1)
        return float(FY),float(numerator)

    def root(self,eps,ratio,s,guess):
        e=mp.mpf(eps)
        rows=self.coefficients(e*e*(1-mp.mpf(ratio)*s))
        return float(mp.findroot(lambda Y:self.polynomial(rows,0,4,0,e*Y)[0],
                                 mp.mpf(guess)))

def pure_samples(rows):
    X0,p0=10.,5.
    for h in (1e-6,1e-8,1e-10):
        T=30*log(1/h)
        ell0=X0**-2
        ell_final=1e-9*sqrt(h)
        def ode(v,state):
            s,y=state
            ell=ell0*exp(-v)
            FY,num=rows.pure_isotropic(h,T,s,y,ell)
            assert FY>0
            return ell/(2*FY),-num/FY
        iv=solve_ivp(ode,(0.,log(ell0/ell_final)),[0.,p0/X0**2],
                     rtol=1e-10,atol=1e-13,dense_output=True)
        assert iv.success
        s,y=iv.y[:,-1]
        assert s<T/2
        assert .1<y/sqrt(h)<10
        print("actual pure sample h",h,"T",T,"tail arrival",s,
              "relative physical reverse duration",s/T,"outgoing slope / sqrt(h)",y/sqrt(h))

def local_samples(rows,omega0,a,kappa):
    eps=.00025
    labels=(39.,40.,41.)
    xis=(-.005,.005)
    ell_final=1e-7
    for ratio in (1e-2,1e-4,1e-8):
        root=rows.root(eps,ratio,0.,sqrt(kappa/a))
        for j_target in (.02,.08):
            n=round((j_target/(eps*omega0)-1)/2)
            FY,_=rows.local(eps,ratio,n,0.,root,0.)
            assert FY>0
            greatest=0.;error=0.
            for xi in xis:
                trajectories=[]
                for A in labels:
                    ell0=A**-2
                    def ode(v,state):
                        s,Y=state
                        ell=ell0*exp(-v)
                        fy,num=rows.local(eps,ratio,n,s,Y,ell)
                        assert fy>0
                        return ell/(2*fy),-num/fy
                    iv=solve_ivp(ode,(0.,log(ell0/ell_final)),[0.,root+xi/A],
                                 rtol=1e-10,atol=1e-12,dense_output=True)
                    assert iv.success
                    trajectories.append(iv)
                for ell in (5e-4,1e-5,ell_final):
                    states=[iv.sol(log(A**-2/ell)) for A,iv in zip(labels,trajectories)]
                    greatest=max(greatest,max(v[0] for v in states))
                    for i in range(2):
                        derivative=(states[i+1][0]-states[i][0])/(labels[i+1]-labels[i])
                        center=(labels[i+1]+labels[i])/2
                        quotient=derivative/(-1/(FY*center**3))
                        assert .7<quotient<1.3
                        error=max(error,abs(quotient-1))
            assert greatest<.1
            assert ratio*greatest<.5
            print("actual annular omega",ratio,"index",n,"normalized action",
                  eps*omega0*(2*n+1),"max time",greatest,"label derivative ratio error",error)

def main():
    p=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        p.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=p.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        source=getattr(args,key)
        assert sha256(source.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(source))
    exact_identities()
    two,critical=evidence["two"],evidence["critical"]
    # Actual signed Fourier contraction fixes the first-mode-even block degrees.
    for X in (Q(0),Q(1),Q(2),Q(3),Q(4)):
        cubic,quartic=two["trace_coefficients"](X)
        assert all(sum(m[:2])==2 and sum(m)==3 for m,c in cubic.items() if c)
        assert all(sum(m[:2]) in (0,2,4) and sum(m)==4 for m,c in quartic.items() if c)
    mp.mp.dps=85
    symbol=critical["actual_symbol"](two)
    tc,_,kappa,a,sheared=critical["threshold_and_shear"](symbol)
    assert kappa>0 and a>0
    rows=ActualRows(sheared,tc)
    critical_rows=rows.coefficients(0.)
    m00=critical_rows[(2,2,2,0)]
    m01=critical_rows[(2,2,1,0)]/2
    m11=critical_rows[(2,2,0,0)]
    omega0=float(mp.sqrt(m00*m11-m01*m01))
    pure_samples(rows)
    local_samples(rows,omega0,float(a),float(kappa))

if __name__=="__main__":
    main()
