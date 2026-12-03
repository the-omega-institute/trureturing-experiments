"""Bound angular stiffness for all prime phases and finite clock-independent feedback."""
import json
from math import isqrt
from pathlib import Path

from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    pi=arb.pi()
    t=2*pi
    temp=arb(29)/21
    lam=arb(1)/20000000
    tau=temp*lam**2
    d=arb('93.405e-9').union(arb('93.423e-9'))
    s=2*(pi*d).sin()/(temp*lam)
    # Device-independent variance bound for the three Boltzmann levels.
    var=arb(2)*7/6*4/arb(2).exp()
    std=(pi/(pi*d).tan())*var.sqrt()+pi*s
    negative=t**2*lam+tau*std**2
    stiffness=arb('4.2566196')-negative
    book=json.loads((HERE/'ch39-outer-common-action-density.json').read_bytes())
    if not arb(book['any_ground_prime_upper'])<164:
        raise ValueError('prime support')
    count=sum(all(p%q for q in range(2,isqrt(p)+1)) for p in range(2,164))
    eps=arb('1e-18')
    hit=(arb(98)/100)*2*count*2*eps/stiffness
    conditional=hit/arb('3.528e-11')
    if not stiffness>3.75 or not hit<arb('4e-17'):
        raise ArithmeticError((stiffness,hit))
    return dict(angle_nanoturns=['93.405','93.423'],tilted_variance_upper=var.upper().str(17),
                thermal_negative_curvature_cap=negative.upper().str(17),
                pure_prime_angular_stiffness_lower=stiffness.lower().str(17),
                eligible_primes=count,force_tolerance='1e-18',
                conditional_fraction_upper=conditional.upper().str(17),
                actual_zero_density_upper=hit.upper().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
