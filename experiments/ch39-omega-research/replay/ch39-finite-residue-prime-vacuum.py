"""Test an unrescaled finite equality trace over two independent residue registers."""
import json
from pathlib import Path

from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent


def certify():
    ctx.prec=160
    old=json.loads((HERE/'ch39-outer-four-wilson-vacuum.json').read_bytes())
    radius=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    if old['ordinal']!=radius['ordinal']:
        raise ValueError('different zero')
    d=arb(radius['angle_nanoturns'])/10**9
    gamma=acb.zeta_zero(old['ordinal']).imag
    temp=arb(29)/21
    lam=arb(1)/20000000
    tau=temp*lam**2
    arm=(acb(0,2*arb.pi()*d).exp()-1)/(temp*lam)
    two=arm*acb(0,gamma*arb(2).log()).exp()
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    Z2=sum(m*((two*w).real).exp() for m,w in zip((7,6,6),(1,omega,omega.conjugate())))/19
    s=abs(arm)
    peak=(7*s.exp()+12*(-s/2).exp())/19
    if not Z2>1211 or not peak<1812 or not 3*1211>2*1812:
        raise ArithmeticError('finite rank comparison')
    gap=tau*(3*Z2/(2*peak)).log()
    shift=12*tau*arb(2).log()
    schur=arb(old['radial_schur_lower'])-shift
    upper=arb(radius['shell_radial_gain'])+arb(radius['scalar_radial_cost_upper'])
    if not gap>0 or not schur>0 or not upper-6*shift<0:
        raise ArithmeticError('absolute normalization and radial curvature')
    return dict(ordinal=old['ordinal'],registers=2,prior_condition='any finite probability vector',
                pure_two_unrescaled=(Z2/2).str(17),every_other_pure_prime_cap=(peak/3).upper().str(17),
                pure_competitor_gap_lower=gap.lower().str(17),radial_curvature_loss=shift.str(17),
                full_radial_schur_lower=schur.lower().str(17),
                six_equalities_radial_upper=(upper-6*shift).upper().str(17))

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
