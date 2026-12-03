"""Bound the negative transfer curvature of the 18 two-prime crossing constructions."""
import json
from hashlib import sha256
from pathlib import Path
from flint import arb, acb, ctx


def certify():
    ctx.prec,ctx.threads=192,1
    data=Path(__file__).with_name('ch39-first-crossing-prime-mixing.json').read_bytes()
    if sha256(data).hexdigest()!='2ffd3fcc561d21b9c71e6c96e1e532d0f8d4e7d2aa7f7782565e4256adf04e31':raise ArithmeticError('wrong two-prime certificate')
    a,b=arb('2.230e-9'),arb('2.241e-9')
    pi=arb.pi()
    temp=arb(29)/15
    lam=arb(1)/20_000_000
    lo,hi=2*(pi*a).sin(),2*(pi*b).sin()
    factor=(arb(9)/19)*(-2*hi/(temp*lam)).exp()*lo**2/temp
    lower=[]
    for w in json.loads(data)['rows']:
        n,p=w['ordinal'],w['other_prime']
        gamma=acb.zeta_zero(n).imag
        # Multiplication by a common unit does not change the chord length.
        delta=abs(1-acb(0,gamma*(arb(p)/2).log()).exp())
        bound=factor*delta**2
        if not bound>0:raise ArithmeticError('coincident phase or uncertain curvature')
        lower.append(dict(ordinal=n,second_prime=p,transfer_curvature_magnitude_lower=bound.lower().str(15)))
    worst=min(arb(w['transfer_curvature_magnitude_lower']).lower() for w in lower)
    if not worst>arb('1e-22'):raise ArithmeticError('weakest certificate inconsistent')
    return dict(temperature='29/15',nt_box=['2.230','2.241'],rows=lower,uniform_lower=worst.str(15))


if __name__=='__main__':print(json.dumps(certify(),indent=2))
