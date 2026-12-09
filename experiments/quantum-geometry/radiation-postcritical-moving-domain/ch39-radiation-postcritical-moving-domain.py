"""Replay moving simple slopes and the weighted annulus asymptotic."""

from argparse import ArgumentParser
from cmath import exp
from fractions import Fraction as Q
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
from runpy import run_path

QUARTIC_SHA = "3ce4bd32e0cc19716d1738f71d27b52752e89f76d6932111ad2b39c524b08526"


def bisect(f,left,right):
    assert f(left)*f(right)<0
    for _ in range(55):
        middle=(left+right)/2
        if f(left)*f(middle)<=0:
            right=middle
        else:
            left=middle
    return (left+right)/2


def roots_and_derivatives(quartic):
    rows=quartic['ROWS']
    eval_poly=quartic['evaluate']
    for x in (Q(110,1000),Q(1105,10000),Q(111,1000)):
        coeff=quartic['quartic_at'](x)
        f=lambda y: eval_poly(coeff,y)
        lower=bisect(f,.5,1.3567394)
        upper=bisect(f,1.3567394,2.5)
        derivatives=[]
        for root in [lower,upper]:
            dx=eval_poly([eval_poly(quartic['derivative'](row),x) for row in rows],root)
            dy=eval_poly(quartic['derivative'](coeff),root)
            derivatives.append(-dx/dy)
        assert derivatives[0]*derivatives[1]<0
        print(f"X={float(x):.6g}: slopes {lower:.7g}, {upper:.7g}; derivatives {derivatives}")


def midpoint_integral(f,steps):
    return sum(f(1+(i+.5)/steps) for i in range(steps))/steps


def annulus():
    slopes=(1.,-1.)
    speed=(2.,-3.)
    logs=(.4,-.3)
    log_speed=(.2,.1)
    coeff=(1+0.5j,-.5+0.8j)
    coeff_speed=(.3j,.2)
    target=midpoint_integral(lambda x:
          sum(abs(c)**2*abs(exp(1j*v*x*x/2)-1)**2 for c,v in zip(coeff,speed))/x**3,20000)
    errors=[]
    for h in (1/32,1/128,1/512,1/2048):
        def scaled(x):
            q=x/sqrt(h)
            value=0j
            for y,v,mu,mud,c,cd in zip(slopes,speed,logs,log_speed,coeff,coeff_speed):
                old_phase=exp(1j*(y*q*q/2+mu*log(q)))
                change=(c+h*cd)*exp(1j*(v*x*x/2+h*mud*log(q)))-c
                value += old_phase*change
            return abs(value)**2/x**3
        estimate=midpoint_integral(scaled,max(20000,int(1/h)*80))
        errors.append(abs(estimate-target))
        print(f"h={h:.7g}: scaled mass={estimate:.8g} target={target:.8g}")
    assert target>0
    assert errors[-1]<.01 and errors[-1]<errors[0]
    # For the forcing term, integral_q^∞ r^-3 dr = 1/(2q²),
    # giving the q^-1 Cauchy--Schwarz bound exactly.
    for q in (1,2,10):
        assert Q(1,2*q*q)==Q(1,2)/q**2


def main():
    parser=ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    parser.add_argument('quartic',nargs='?',type=Path,
                        default=root/'radiation-single-standing-quartic'/'ch39-radiation-single-standing-quartic.py')
    args=parser.parse_args()
    assert sha256(args.quartic.read_bytes()).hexdigest()==QUARTIC_SHA
    quartic=run_path(str(args.quartic))
    quartic["check_sturm"]()
    roots_and_derivatives(quartic)
    annulus()


if __name__=='__main__':
    main()
