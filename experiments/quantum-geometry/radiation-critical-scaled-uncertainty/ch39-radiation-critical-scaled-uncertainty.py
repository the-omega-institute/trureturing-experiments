"""Uniform modified-force graph and normalized-action uncertainty diagnostic."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import log, sqrt, exp

import mpmath as mp
import numpy as np

PINS = {
    "two": ("radiation-two-standing-drift", "1b4f373395619cbd16c50b764ba3d8803de6584937d550c36e2ff9a8e15b3a0f"),
    "critical": ("radiation-coupled-critical-packets", "8e536a081c459d24c80ec4cf3a3879122644e46f110816352a08c7d9a52a16be"),
}

def exact_checks():
    delta=Q(1,50)
    b_lower,b_upper=Q("3.605"),Q("3.606")
    assert b_lower*b_lower<13<b_upper*b_upper
    positive_lower=(b_lower-1)/2
    negative_abs_lower=(b_lower+1)/2
    k=2*delta/b_lower*max(1/positive_lower,1/negative_abs_lower)
    assert k<1
    slope_perturbation=b_upper*k/(1-2*k)
    assert slope_perturbation<Q(1,20)
    assert b_lower-2*slope_perturbation>Q("3.4")
    assert 1+Q("3.4")*Q(9,10)-Q(3,10)>Q(7,2)
    assert Q(7,2)/2==Q(7,4)>1
    # Leading action-dependent saddle equations, with an exact rational sample.
    a,kappa,j,tau,x,p=map(Q,("2/7","3/11","11/13","4/5","7/3","5/4"))
    xdot=2*a*x*x*p
    pdot=4*kappa*tau*x**3-2*a*x*p*p-2*j*x
    v=2*a*tau*x*p-Q(3,4)
    derivative=2*a*(-tau*x*p+tau*tau*(xdot*p+x*pdot))
    force=Q(3,4)*(Q(32,3)*a*kappa*tau**3*x**4-1)
    assert derivative==-v+force-4*a*j*tau*tau*x*x
    # Uncompensated eps^(3/2) error is divided by sqrt(h)=eps
    # in the capped-log resolvent integral; h^1/4 is the resulting order.
    assert Q(3,2)-1==Q(1,2)
    assert Q(1,2)/2==Q(1,4)
    print("exact integral contraction, slope bounds and action drift passed",
          "k <=",float(k),"slope change <=",float(slope_perturbation))

def actual_coefficients(two,critical):
    mp.mp.dps=85
    original=critical["actual_symbol"](two)
    tc,_,kappa,a,symbol=critical["threshold_and_shear"](original)
    def value(key,t):
        return sum(coefficient*t**powers[4] for powers,coefficient in symbol.items()
                   if powers[:4]==key)
    def matrix_entry(power,y):
        return -sum(value((power,2-power,2-j,j),tc)*y**j for j in range(3))
    def frequency(y):
        return mp.sqrt(matrix_entry(2,y)*matrix_entry(0,y)
                         -(matrix_entry(1,y)/2)**2)
    w0=frequency(0)
    wy=mp.diff(frequency,0)
    assert w0>0
    c31=mp.diff(lambda t:value((0,0,3,1),t),tc)
    c13=value((0,0,1,3),tc)
    scalar=value((0,0,2,0),tc)
    qstar=mp.log(mp.mpf(3)/(32*a*kappa))/4
    print("actual leading frequency",mp.nstr(w0,15),
          "slope derivative ratio",mp.nstr(wy/w0,15))
    print("actual scalar epsilon coefficients c31', c13, c20",
          *[mp.nstr(z,15) for z in (c31,c13,scalar)])
    return float(4*a*mp.exp(2*qstar))

def graph_samples(d):
    lp=((-1+sqrt(13))/2)
    lm=((-1-sqrt(13))/2)
    gap=lp-lm
    radius=.0002
    def cutter(q):
        t=np.clip((abs(q)-radius)/radius,0.,1.)
        # Compact C^2 interpolation for this numerical diagnostic.
        return 1-10*t**3+15*t**4-6*t**5
    def force_remainder(q,j):
        out=np.zeros_like(q)
        mask=abs(q)<2*radius
        local=q[mask]
        out[mask]=cutter(local)*(.75*np.expm1(4*local)-3*local)
        g=np.ones_like(q)
        g[mask]+=cutter(local)*np.expm1(2*local)
        return out-d*j*g
    T,steps=14.,1400
    t=np.linspace(0,T,steps+1)
    step=t[1]-t[0]
    ep,em=exp(-lp*step),exp(lm*step)
    wp,wm=(1-ep)/lp,(1-em)/(-lm)
    # Relative-time integrals with an exponentially small terminal truncation.
    def stable(y,j):
        x=np.zeros_like(t)
        Y=np.exp(lm*t)*y
        actions=j*np.exp(-t/2)
        for iteration in range(20):
            r=force_remainder((x-Y)/gap,actions)
            xx=np.zeros_like(t);yy=np.zeros_like(t)
            yy[0]=y
            for k in range(steps):
                yy[k+1]=em*yy[k]+.5*wm*(r[k]+r[k+1])
            for k in range(steps-1,-1,-1):
                xx[k]=ep*xx[k+1]-.5*wp*(r[k]+r[k+1])
            change=max(np.max(abs(xx-x)),np.max(abs(yy-Y)))
            x,Y=xx,yy
        assert change<1e-13
        q=(x[0]-y)/gap
        return q,y+lp*q
    def unstable(x0,j):
        X=np.exp(-lp*t)*x0
        y=np.zeros_like(t)
        # A bounded extension of the past action, matching its derivative at 0.
        actions=j*np.exp(.5*(1-np.exp(-t)))
        for iteration in range(20):
            r=force_remainder((X-y)/gap,actions)
            xx=np.zeros_like(t);yy=np.zeros_like(t)
            xx[0]=x0
            for k in range(steps):
                xx[k+1]=ep*xx[k]-.5*wp*(r[k]+r[k+1])
            for k in range(steps-1,-1,-1):
                yy[k]=em*yy[k+1]+.5*wm*(r[k]+r[k+1])
            change=max(np.max(abs(xx-X)),np.max(abs(yy-y)))
            X,y=xx,yy
        assert change<1e-13
        q=(x0-y[0])/gap
        return q,x0+lm*q
    points=(-.0004,-.0002,0.,.0002,.0004)
    for action in (0.,.00005,.0001):
        st=[stable(y,action) for y in points]
        un=[unstable(x,action) for x in points]
        slopes_minus=np.diff([v for q,v in st])/np.diff([q for q,v in st])
        slopes_plus=np.diff([v for q,v in un])/np.diff([q for q,v in un])
        assert np.max(abs(slopes_minus-lm))<.05
        assert np.max(abs(slopes_plus-lp))<.05
        print("action",action,"stable slope range",float(np.min(slopes_minus)),float(np.max(slopes_minus)),
              "unstable slope range",float(np.min(slopes_plus)),float(np.max(slopes_plus)),
              "stable centered-coordinate intercept sample",st[2])

def main():
    parser=ArgumentParser(description=__doc__)
    sibling=Path(__file__).resolve().parent.parent
    for key,(name,_) in PINS.items():
        parser.add_argument("--"+key,type=Path,default=sibling/name/("ch39-"+name+".py"))
    args=parser.parse_args()
    evidence={}
    for key,(_,digest) in PINS.items():
        p=getattr(args,key)
        assert sha256(p.read_bytes()).hexdigest()==digest
        evidence[key]=run_path(str(p))
    exact_checks()
    d=actual_coefficients(evidence["two"],evidence["critical"])
    graph_samples(d)

if __name__=="__main__":
    main()
