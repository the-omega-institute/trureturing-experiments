"""Certify the exact logarithmic label-cost boundary at the actual outer vacuum."""
import json
from pathlib import Path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    source=json.loads((HERE/'ch39-outer-four-wilson-vacuum.json').read_bytes())
    crossing=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    n=source['ordinal']
    if n!=crossing['ordinal']:
        raise ValueError('source ordinal')
    angle=arb(crossing['angle_nanoturns'])/10**9
    gamma=acb.zeta_zero(n).imag
    arm=(acb(0,2*arb.pi()*angle).exp()-1)*20000000*21/29
    s=abs(arm)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    def partition(p):
        v=arm*acb(0,gamma*arb(p).log()).exp()
        return sum(m*((w*v).real).exp() for m,w in zip((7,6,6),(1,omega,omega.conjugate())))/19
    z2=partition(2)
    peak=(7*s.exp()+12*(-s/2).exp())/19
    def cost(z,p):
        return (z/z2).log()/(arb(p)/2).log()
    critical=cost(partition(5),5)
    short=max(cost(partition(p),p) for p in (3,7))
    tail=cost(peak,11)
    quarter=arb(1)/4
    if not short<critical or not 0<tail<critical<quarter:
        raise ArithmeticError('all-prime threshold')
    competitor=max(partition(5)*(arb(2)/5)**quarter,partition(3)*(arb(2)/3)**quarter,
                   partition(7)*(arb(2)/7)**quarter,peak*(arb(2)/11)**quarter)
    energy=(arb(29)/21/20000000**2)*(z2/competitor).log()
    if not energy>0:
        raise ArithmeticError('strict gap')
    return dict(ordinal=n,critical_cost=critical.str(20),unique_tied_competitor=5,
                primes_from_eleven_cost_cap=tail.upper().str(17),dyadic_cost='1/4',
                pure_competitor_gap_lower=energy.lower().str(17))


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
