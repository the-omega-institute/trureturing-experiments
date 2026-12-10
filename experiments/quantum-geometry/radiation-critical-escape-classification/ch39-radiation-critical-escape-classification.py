"""Critical-arrival classification and actual reversed escaping-chart diagnostic."""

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

def exact_identities():
    # Hamiltonian identities before the logarithmic coordinates.
    a, k, tau, x, p = map(Q, ("2/7", "3/11", "4/5", "7/3", "5/4"))
    xdot = 2*a*x*x*p
    pdot = 4*k*tau*x**3 - 2*a*x*p*p
    y, ell = p/x, x**-2
    ydot = (pdot*x-p*xdot)/x**2
    elldot = -2*x**-3*xdot
    assert xdot*p + x*pdot == 4*k*tau*x**4
    assert elldot == -4*a*y
    assert ell*(2*y*ydot/elldot) == 2*y*y-2*k*tau/a
    # q_sigma and v_sigma, with exp(4q*)=3/(32ak).
    scale = Q(3,32)/(a*k)
    exponential_q4 = tau**3*x**4/scale
    v = 2*a*tau*x*p-Q(3,4)
    q_sigma = tau*xdot/x-Q(3,4)
    v_sigma = 2*a*(-tau*x*p+tau*tau*(xdot*p+x*pdot))
    assert q_sigma == v
    assert v_sigma == -v+Q(3,4)*(exponential_q4-1)
    # Linearization at the saddle: matrix [[0,1],[3,-1]].
    assert Q(0)-1 == -1 and 0*(-1)-1*3 == -3
    # Fixed-s versus fixed-ell derivative of the leading time of flight.
    A, g, u = Q(23), Q(2,9), Q(1,7)
    derivative_s = -(1-u)/(g*A**3)
    drds = u/(2*g*A*A)
    assert derivative_s-2*drds/A == -1/(g*A**3)
    print("exact reverse compactification, saddle and noncaustic derivative identities passed")

def cutoff_powers():
    # Example differing growing input/compression windows.
    alpha,beta=Q(1,8),Q(1,3)
    assert 0<=alpha<beta<Q(1,2)
    assert Q(1,2)-alpha>0
    assert 1-2*alpha>0
    assert Q(1,4)-alpha/2 > 0
    # Finite moment and nested-cutoff depths for fifth-order errors.
    m=32
    layers=36
    assert m*(beta-alpha)-beta>5
    assert layers*(Q(1,2)-beta)>5
    print("sample transverse leakage and scalar nested localization exponents passed")

def saddle_samples():
    def field(_,z):
        q,v=z
        return v,-v+.75*(exp(4*q)-1)

    def outward_event(_,z):
        return z[0]-3.
    outward_event.terminal=True
    outward_event.direction=1
    plus=solve_ivp(field,(0.,10.),[.2,.05],events=outward_event,
                   rtol=1e-11,atol=1e-13,max_step=.025)
    assert plus.success and len(plus.t_events[0])==1
    minus=solve_ivp(field,(0.,20.),[-.2,-.05],
                    rtol=1e-11,atol=1e-13,max_step=.075)
    assert minus.success
    assert abs(minus.y[1,-1]+.75)<1e-7
    constant=solve_ivp(field,(0.,10.),[0.,0.],rtol=1e-11,atol=1e-13)
    assert np.max(np.abs(constant.y))==0.
    print("outward-positive sample hits q=3 at sigma",plus.t_events[0][0],
          "; outward-negative v+3/4",minus.y[1,-1]+.75)

def actual_tail(two,critical):
    mp.mp.dps=85
    original=critical["actual_symbol"](two)
    tc,yc,kappa,a,symbol=critical["threshold_and_shear"](original)
    assert kappa>0 and a>0
    print("critical conformal clock",mp.nstr(tc,18),"slope",mp.nstr(yc,15),
          "a",mp.nstr(a,15),"kappa",mp.nstr(kappa,15))
    r0=.4
    tau0=1-r0
    labels=(29.,30.,31.)
    xis=(-.01,0.,.01)
    epsilon=.00025
    ell_final=1e-7
    # Use the pinned scalar eigenvalue construction with the exact
    # increasing analytic time and all mixed quadratic/cubic terms.
    for n in (0,1):
        model=critical["EffectiveHamiltonian"](symbol,tc,epsilon,n)
        root=model.root(tau0,sqrt(float(kappa)*tau0/float(a)))
        _,neg_g,_=model.values(tau0,root,0.)
        g=-neg_g
        assert root>0 and g>0
        max_time=0.
        max_ratio_error=0.
        for xi in xis:
            sols=[]
            for A in labels:
                ell0=A**-2
                def ode(s,state):
                    r,Y=state
                    ell=ell0*exp(-s)
                    F,FY,num=model.values(1-r,Y,ell)
                    # All three values change sign in the reversed generator.
                    FY,num=-FY,-num
                    assert FY>0 and 0<r<1
                    return ell/(2*FY),-num/FY
                iv=solve_ivp(ode,(0.,log(ell0/ell_final)),[r0,root+xi/A],
                             dense_output=True,rtol=1e-10,atol=1e-12)
                assert iv.success
                sols.append(iv)
            for ell in (8e-4,1e-4,1e-5,ell_final):
                vals=[iv.sol(log(A**-2/ell)) for A,iv in zip(labels,sols)]
                for i in range(2):
                    deriv=(vals[i+1][0]-vals[i][0])/(labels[i+1]-labels[i])
                    mean=(labels[i]+labels[i+1])/2
                    leading=-1/(g*mean**3)
                    assert deriv<0
                    ratio=deriv/leading
                    assert .7 < ratio < 1.3
                    max_ratio_error=max(max_ratio_error,abs(ratio-1))
                max_time=max(max_time,max(v[0] for v in vals))
        assert max_time<.6
        print("actual reverse outgoing band",n,"max sampled escape time",max_time,
              "leading derivative ratio discrepancy",max_ratio_error)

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
    exact_identities()
    cutoff_powers()
    saddle_samples()
    actual_tail(evidence["two"],evidence["critical"])

if __name__=="__main__":
    main()
