"""Recheck sensitivity to the prime-two phase and gauge separation at two KK scales."""
from fractions import Fraction
from pathlib import Path
import argparse
import json
from flint import acb,arb,ctx

HERE=Path(__file__).resolve().parent


def certify(source):
    ctx.prec=192
    def load(directory,stem):
        return json.loads((directory/(stem+'.json')).read_bytes())
    gauge=load(source,'ch39-outer-actual-zero-exact-gauge')
    point=load(HERE,'ch39-outer-four-form-stable-crossing')
    shared=load(HERE,'ch39-reflected-shared-radius')
    assert point['ordinal']==shared['ordinal']==2852211511
    record=gauge['actual_zeros'][str(point['ordinal'])]['arithmetic']
    heights=[arb(str(n))*arb(2)**e for n,e in record['height_dyadics']]
    z=acb(0,arb(2).log()*heights[0].union(heights[1])).exp()
    d=arb(point['angle_nanoturns'])/10**9
    turn=2*arb.pi()
    T=arb(29)/21
    lam=arb(1)/20000000
    tau=T*lam**2
    amp=acb(-2*(arb.pi()*d).sin()**2,(turn*d).sin())/(T*lam)
    omega=acb(-arb(1)/2,arb(3).sqrt()/2)
    arms=[amp*z*y for y in (1,omega,omega.conjugate())]
    k=[y.real for y in arms]
    kz=[(acb(0,turn)*y).real for y in arms]
    weights=[n*v.exp() for n,v in zip((7,6,6),k)]
    def mean(v):
        return sum(a*b for a,b in zip(weights,v))/sum(weights)
    cov=mean([a*b for a,b in zip(k,kz)])-mean(k)*mean(kz)
    force_derivative=-tau*(11*mean(kz)+cov)
    c=arb(point['scalar_radial_cost_upper'])
    stiffness=arb(point['shell_radial_gain'])+(-c).union(c)-12*tau*arb(2).log()-48*arb(shared['reference_energy'])
    slope=-force_derivative/stiffness
    assert arb('4.39')<slope and slope<arb('5.58')
    upstream=load(source,'ch39-outer-zeros-shared-low-energy-inputs')
    denom=upstream['tick_denominator']
    minimum=Fraction(upstream['whole_rectangle']['truncated_angle_derivative_ticks'][0],denom)
    assert minimum>Fraction('0.00426374')
    delta=arb('0.0000005')
    lo,hi=arb('93.41522'),arb('93.41524')
    assert hi*delta.exp()<arb(upstream['absolute_angle_closed_interval_nanoturns'][1])
    assert d*10**9>lo and d*10**9<hi and lo>arb(upstream['absolute_angle_closed_interval_nanoturns'][0])
    gap=arb('0.00426374')*lo*delta.expm1()-2*arb('1.2e-14')
    assert gap>arb('1.99e-7')
    return dict(ordinal=point['ordinal'],positive_angle_nanoturns=['93.41522','93.41524'],
                comparison_log_scale='0.0000005',full_gauge_residual_separation_lower=gap.lower().str(17),
                reference_radial_force_derivative_in_prime_turns=force_derivative.str(17),
                reference_equilibrium_log_scale_response=[slope.lower().str(17),slope.upper().str(17)])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path,default=HERE)
    print(json.dumps(certify(cli.parse_args().source),indent=2))
