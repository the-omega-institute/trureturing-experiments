"""Bound the full angular block, radial Schur complement and four flux strengths."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent


def number(q):
    return arb(q.numerator) / q.denominator


def certify(source_dir):
    ctx.prec, ctx.threads = 160, 1
    source = json.loads((HERE/'ch39-outer-four-form-stable-crossing.json').read_bytes())
    selected = json.loads((HERE/'ch39-outer-four-form-prime-selection.json').read_bytes())
    if source['ordinal'] != selected['ordinal'] or selected['unique_prior'] != {'2':1}:
        raise ValueError('upstream witnesses')
    d = arb(source['angle_nanoturns'])/10**9
    shell = run_path(str(source_dir/'ch39-periodic-scalars-all-angle-radial.py'))
    bins, count = shell['winding_shells']()
    J = shell['DIAMETER']
    if J!=12 or count!=122460:
        raise ArithmeticError('diameter shells')
    S = number(sum(Fraction(125*sum(freq.values()),q**3) for q,freq in bins.items()))
    tail = number(Fraction(80,J**2)+Fraction(20,J**4))
    pi = arb.pi()
    lam = arb(1)/20000000
    t = 2*pi
    temp = arb(29)/21
    qmax = arb(max(bins))/5
    light, heavy, fermions = 60, 1194, 960
    C = 6*t**2/(16*arb(5).sqrt()*pi**8)
    atten = 1-lam**2*pi**2*qmax/3
    cosine = 1-(t*6*J*d)**2/2
    hmin = C*((light+heavy*atten)*cosine*S-(light+heavy)*tail-fermions*(S+tail))/4
    hmax = C*(light+heavy+fermions)*(S+tail)/4

    gamma = acb.zeta_zero(source['ordinal']).imag
    rot = acb(0,t*d).exp()
    phase = acb(0,arb(2).log()*gamma).exp()
    omega = acb(-arb(1)/2,arb(3).sqrt()/2)
    arms = [phase*z for z in (acb(1),omega,omega.conjugate())]
    k = [((rot-1)*z).real/(temp*lam) for z in arms]
    v = [(acb(0,t)*rot*z).real/(temp*lam) for z in arms]
    acc = [(-t**2*rot*z).real/(temp*lam) for z in arms]
    weights = [m*u.exp() for m,u in zip((7,6,6),k)]
    def mean(values):
        return sum(w*a for w,a in zip(weights,values))/sum(weights)
    tau = temp*lam**2
    wd = -tau*mean(v)
    wdd = -tau*(mean(acc)+mean([(a-mean(v))**2 for a in v]))
    # The integral character b_3 has squared dual norm (I-J/5)_33=4/5.
    dual = (arb(4)/5).sqrt()
    angular = hmin-abs(wdd)*dual**2
    mixed = (arb(5).sqrt()/2*arb(source['scalar_mixed_upper'])
             +dual*abs(arb(source['shell_mixed'])))
    radial = arb(source['radial_diagonal_lower'])
    schur = radial-mixed**2/angular

    old_low = arb(source['dressed_strength_interval'][0])
    F = old_low*(1-(t*d).sin())*t*(t*d).cos()
    # ||e|| and ||e_i|| are both sqrt(2). U has vanishing gradient at 0.
    coord = 2*hmax*d+abs(wd)
    R = 2*coord/F
    L = 256
    bary = (1-3*R/L)/4
    offset = arb(1)/2-2*d
    strength = F*bary/(2*offset)
    gap = strength*2*d
    if not (0<cosine<1 and angular>0 and schur>0 and bary>0 and 0<offset<arb(1)/2):
        raise ArithmeticError(('full vacuum',angular,schur,bary))
    vectors = [[L*a,L*b,1+L*c,-1+L*c]
               for a,b,c in product((-1,1),repeat=3) if a*b*c==1]
    return dict(ordinal=source['ordinal'],flux_covectors=vectors,selected_charges=[1]*4,
                selected_prime=2,coordinate_gradient_cap=coord.upper().str(16),
                matter_hessian_min=hmin.lower().str(16),matter_hessian_norm=hmax.upper().str(16),
                thermal_second=wdd.str(16),angular_block_min=angular.lower().str(16),
                mixed_dual_norm_cap=mixed.upper().str(16),radial_schur_lower=schur.lower().str(16),
                barycentric_lower=bary.lower().str(16),each_strength_lower=strength.lower().str(16),
                other_charge_vector_gap_lower=gap.lower().str(16))


if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--sources',type=Path,default=HERE)
    print(json.dumps(certify(cli.parse_args().sources),indent=2))
