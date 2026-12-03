"""Certify a finite prime ceiling and two disjoint thermal angular forces throughout the gauge arc."""
import json
from flint import acb,arb,ctx


def certify():
    ctx.prec=160
    pi=arb.pi()
    t=2*pi
    lam=arb(1)/20000000
    temp=arb(29)/21
    d=arb('93.405e-9').union(arb('93.423e-9'))
    rot=acb(0,t*d).exp()
    arm=acb(-2*(pi*d).sin()**2,(t*d).sin())/(temp*lam)
    vel=acb(0,t)*rot/(temp*lam)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    s=abs(arm)
    peak=(7*s.exp()+12*(-s/2).exp())/19
    zmin=6*(s/2).exp()/19
    cap=2*peak/zmin
    def force(z):
        phase=[z*w for w in (1,omega,omega.conjugate())]
        weights=[m*((arm*p).real).exp() for m,p in zip((7,6,6),phase)]
        return -temp*lam**2*sum(w*(vel*p).real for w,p in zip(weights,phase))/sum(weights)
    first,second=force(acb(0,1)),force(acb(0,-1))
    if not cap<170 or not (first>second or second>first):
        raise ArithmeticError(('phase slices',cap,first,second))
    return dict(absolute_angle_nanoturns=['93.405','93.423'],any_ground_prime_upper=cap.upper().str(17),
                angular_derivative_at_plus_i=first.str(17),angular_derivative_at_minus_i=second.str(17),
                difference_magnitude_lower=abs(first-second).lower().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
