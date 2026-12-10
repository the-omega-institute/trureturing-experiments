"""Growing-channel outgoing correction algebra and actual ray samples."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import exp, log, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def mul_complex(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]

def exact_corrections():
    # Nonzero real gap and nonzero real source for inverse-radius correction.
    eps,g,gap,source=map(Q,("1/9","2/7","3/5","11/13"))
    h=eps*eps
    a,b=eps*gap,h*g
    z=(-b*b*source/(a*a+b*b),-a*b*source/(a*a+b*b))
    assert mul_complex((a,b),z)==(Q(0),-b*source)
    assert mul_complex((gap/eps,g),z)==(Q(0),-g*source)
    X=Q(12,5)
    rperp=(Q(7,11),Q(2,9))
    correction=tuple(-eps*X**-2/gap*v for v in rperp)
    assert tuple(eps**-1*X*X*gap*v for v in correction)==tuple(-x for x in rperp)
    # Relative powers at n~eps^{-1}, including the correction's transport.
    assert Q(3,2)-1==Q(1,2)     # phi_1
    assert Q(1,2)+1==Q(3,2)     # zeta
    assert -1+Q(3,2)==Q(1,2)    # correction residual from K-K_inf
    assert Q(1,2)+Q(1,2)==1
    assert -Q(7,2)-1+3==-Q(3,2)  # derivative times X^3
    assert Q(1,2)/2==Q(1,4)   # sqrt(eps) = h^(1/4)
    # The matrix Schur sum is bounded uniformly as the number of columns grows.
    finite_sum=1+2*sum(Q(1,(1+k)**2) for k in range(1,501))
    assert finite_sum+Q(2,501)<3
    print("exact inverse-radius, bounded-residual, scale and Schur identities passed")

def normalize(G):
    values,vectors=np.linalg.eigh(G)
    assert np.min(values)>0
    S=(np.linalg.det(G)**.25)*(vectors@np.diag(values**-.5)@vectors.T)
    w=np.sqrt(np.linalg.det(G))
    assert abs(np.linalg.det(S)-1)<1e-12
    assert np.linalg.norm(S.T@G@S-w*np.eye(2))<1e-12
    return S,w

def actual_tail_coefficients(symbol,tc,a,kappa,critical):
    tau=.6
    for eps in (.025,.0125,.00625):
        n=round(1/eps)
        model=critical["EffectiveHamiltonian"](symbol,tc,eps,n)
        root=model.root(tau,sqrt(float(kappa)*tau/float(a)))
        rows=model.coefficients(tau)
        S=eps*root
        def row(degree,power):
            return float(sum(rows.get((2,degree,power,j),0)*S**j for j in range(degree+1)))
        # Reversed quadratic and reversed cubic transverse coefficient.
        K=-np.array([[row(2,2),row(2,1)/2],[row(2,1)/2,row(2,0)]])
        T=-np.array([[row(1,2),row(1,1)/2],[row(1,1)/2,row(1,0)]])
        frame,omega=normalize(K)
        T=frame.T@T@frame
        _,neg_g,_=model.values(tau,root,0.)
        g=-neg_g
        assert g>0
        phi1=[];zeta=[]
        for sign in (-1,1):
            m=n+2*sign
            if m<0:
                continue
            ladder=sqrt((n+1)*(n+2)) if sign>0 else sqrt(n*(n-1))
            coupling=.5*ladder*(T[0,0]-T[1,1]+2j*sign*T[0,1])
            gap=2*omega*(m-n)
            source=-eps**1.5*coupling/gap
            h=eps**2
            correction=-1j*h*g*source/(eps*gap+1j*h*g)
            assert abs((gap/eps+1j*g)*correction+1j*g*source)<1e-12
            phi1.append(source);zeta.append(correction)
        phi_norm=np.linalg.norm(phi1)
        zeta_norm=np.linalg.norm(zeta)
        assert np.isfinite(phi_norm/np.sqrt(eps)) and np.isfinite(zeta_norm/eps**1.5)
        print("epsilon",eps,"index",n,
              "phi1 / sqrt(eps)",phi_norm/np.sqrt(eps),
              "zeta / eps^(3/2)",zeta_norm/eps**1.5)

def growing_rays(symbol,tc,a,kappa,critical):
    r0=.4
    tau0=1-r0
    labels=(39.,40.,41.)
    xis=(-.005,0.,.005)
    ef=1e-7
    # The fixed critical frequency in physical transverse coordinates.
    def value(key):
        return sum(coefficient*tc**powers[4] for powers,coefficient in symbol.items()
                   if powers[:4]==key)
    w0=float(mp.sqrt(value((2,0,2,0))*value((0,2,2,0))
                     -(value((1,1,2,0))/2)**2))
    for eps in (.00025,.000125):
        for target_j in (.02,.08):
            n=round((target_j/(eps*w0)-1)/2)
            j=eps*w0*(2*n+1)
            assert n>1000 and abs(j-target_j)<eps*w0
            model=critical["EffectiveHamiltonian"](symbol,tc,eps,n)
            root=model.root(tau0,sqrt(float(kappa)*tau0/float(a)))
            _,negative_g,_=model.values(tau0,root,0.)
            g=-negative_g
            max_time=0.
            ratio_error=0.
            for xi in xis:
                solutions=[]
                for A in labels:
                    ell0=A**-2
                    def ode(s,state):
                        r,Y=state
                        ell=ell0*exp(-s)
                        _,FY,numerator=model.values(1-r,Y,ell)
                        FY,numerator=-FY,-numerator
                        assert FY>0 and 0<r<1
                        return ell/(2*FY),-numerator/FY
                    iv=solve_ivp(ode,(0.,log(ell0/ef)),[r0,root+xi/A],
                                 rtol=1e-10,atol=1e-12,dense_output=True)
                    assert iv.success
                    solutions.append(iv)
                for ell in (5e-4,1e-4,1e-5,ef):
                    states=[solution.sol(log(A**-2/ell)) for A,solution in zip(labels,solutions)]
                    for i in range(2):
                        derivative=(states[i+1][0]-states[i][0])/(labels[i+1]-labels[i])
                        center=(labels[i+1]+labels[i])/2
                        ratio=derivative/(-1/(g*center**3))
                        assert .7<ratio<1.3
                        ratio_error=max(ratio_error,abs(ratio-1))
                    max_time=max(max_time,max(state[0] for state in states))
            assert max_time<.6
            print("epsilon",eps,"index",n,"action",j,
                  "max time",max_time,"label derivative ratio error",ratio_error)

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    sources={}
    for key,(_,digest) in PINS.items():
        path=getattr(args,key)
        assert sha256(path.read_bytes()).hexdigest()==digest
        sources[key]=run_path(str(path))
    exact_corrections()
    mp.mp.dps=85
    two,critical=sources["two"],sources["critical"]
    original=critical["actual_symbol"](two)
    tc,_,kappa,a,symbol=critical["threshold_and_shear"](original)
    actual_tail_coefficients(symbol,tc,a,kappa,critical)
    growing_rays(symbol,tc,a,kappa,critical)

if __name__=="__main__":
    main()
