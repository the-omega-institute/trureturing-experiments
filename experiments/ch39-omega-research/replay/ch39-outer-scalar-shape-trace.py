"""Bound the nine fixed-volume shear curvatures summed over the periodic scalar tower."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import arb, ctx

HERE=Path(__file__).resolve().parent


def ball(value):
    return arb(value.numerator)/value.denominator


def finite_shape_curvatures(diameter):
    # First probe H=P diag(1,-1,0,0,0) P. Second probe H=a b^t+b a^t,
    # with a=e1-e2 and b=e3-e4. Each has trace zero on the zero-sum space.
    moments=defaultdict(lambda:[0]*4)
    for first_zero in range(5):
        for left in product(range(1,diameter+1),repeat=first_zero):
            for right in product(range(diameter+1),repeat=4-first_zero):
                X=(*left,0,*right)
                if not max(X):
                    continue
                total=sum(X)
                q5=5*sum(i*i for i in X)-total*total
                a,b,c,d,_=[5*i-total for i in X]
                h1=a*a-b*b
                j1=5*(a*a+b*b)-(a-b)**2
                h2=2*(a-b)*(c-d)
                j2=10*((a-b)**2+(c-d)**2)
                row=moments[q5]
                row[0]+=h1*h1
                row[1]+=j1
                row[2]+=h2*h2
                row[3]+=j2
    def curvature(i,norm):
        return sum(Fraction(625,q**4)*(Fraction(20*row[i],25*q*q)
                   -Fraction(4*row[i+1],25*q))/norm for q,row in moments.items())
    return ball(curvature(0,Fraction(6,5))),ball(curvature(2,8))


def certify(sources):
    ctx.prec=160
    angle=json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    d=arb(angle['angle_nanoturns'])/10**9
    fields=run_path(str(sources/'ch39-two-fixed-mass-actual-zeros.py'))['FIELDS']
    shells=run_path(str(sources/'ch39-periodic-scalars-all-angle-radial.py'))
    J=shells['DIAMETER']
    bins,count=shells['winding_shells']()
    if J!=12 or count!=122460:
        raise ValueError('incomplete shells')
    S=ball(sum(Fraction(625*sum(freq.values()),q**4) for q,freq in bins.items()))
    D=ball(Fraction(80,J**4)+Fraction(80,3*J**6))
    pi=arb.pi()
    pi2=pi**2
    trace_lower=arb(0)
    for charge,weak,color,copies,mass in fields:
        s=(arb(mass)/(2*10**16))**2
        attenuation=1-s*pi2*max(bins)/20
        cosine=1-(2*pi*abs(charge)*J*d)**2/2
        if min(cosine,attenuation)<=0:
            raise ArithmeticError('near-shell factor')
        trace_lower+=weak*color*copies*(S*cosine*attenuation-D)
    trace_lower*=36/(16*arb(5).sqrt()*pi**8)
    if not trace_lower>0:
        raise ArithmeticError('shape curvature trace')
    eig4,eig5=finite_shape_curvatures(J)
    components=sum(weak*color*copies for _,weak,color,copies,_ in fields)
    mmax=max(row[-1] for row in fields)
    cmax=max(abs(row[0]) for row in fields)
    twist=(2*pi*cmax*J*d)**2/2
    mass=(arb(mmax)/(2*10**16))**2*pi2*max(bins)/5
    # qF' and q^2F'' lose at most mass/4 and mass/5 relative to the free kernels.
    error=S*(24*twist+20*mass/5+4*mass/4)+24*D
    scale=6*components/(16*arb(5).sqrt()*pi**8)
    upper4=scale*(-eig4+error)
    lower5=scale*(-eig5-error)
    if not upper4<0<lower5:
        raise ArithmeticError('scalar shape signature')
    return dict(ordinal=angle['ordinal'],fixed_volume_shears=9,diameter=J,near_count=count,
                scalar_components=sum(weak*color*copies for _,weak,color,copies,_ in fields),
                near_inverse_fourth_sum=S.str(17),negative_trace_magnitude_lower=trace_lower.lower().str(17),
                four_negative_subspace_upper=upper4.upper().str(17),
                five_positive_subspace_lower=lower5.lower().str(17),
                reference_curvatures=[eig4.str(17),eig5.str(17)],
                uniform_error_in_reference_units=error.upper().str(17),
                minimum_shape_eigenvalue_upper=(-trace_lower/9).upper().str(17))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--sources',type=Path,default=HERE)
    print(json.dumps(certify(cli.parse_args().sources),indent=2))
