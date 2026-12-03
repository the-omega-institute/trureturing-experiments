"""Check strict nonconstancy of the pure-two radial force on the common outer band."""
import json
from flint import arb,ctx

def certify():
    ctx.prec=160
    d=arb('93.405e-9').union(arb('93.4153e-9'))
    radius=arb('-.001').union(arb('.001'))
    t=arb(29)/21
    lam=arb(1)/20000000
    size=radius.exp()*2*(arb.pi()*d).sin()/(t*lam)
    def radial_profile(s):
        heavy=7*s.exp()
        other=12*(-s/2).exp()
        z=(heavy+other)/19
        return 10*z.log()+s*(heavy-other/2)/(heavy+other)
    diff=radial_profile(size)-radial_profile(-size)
    absolute=t*lam**2*(10*radius).exp()*diff
    assert diff>40 and absolute>arb('1.35e-13')
    return dict(angle_nanoturns=['93.405','93.4153'],log_scale=['-.001','.001'],
                dimensionless_difference_lower=diff.lower().str(16),
                normalized_radial_force_difference_lower=absolute.lower().str(16),
                prime_phase_tests=['aligned with the positive arm','opposite to the positive arm'])

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
