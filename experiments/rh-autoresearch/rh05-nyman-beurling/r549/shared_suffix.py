"""Joint three-height cotangent suffix and complete omitted-prefix controls.

Python >=3.12, python-flint >=0.8. Written-mathematics diagnostics; no Lean
acceptance, physical endpoints or root exclusion. Inputs are relative to this
file. Every prefix level remains represented in the analytic error bound.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import hashlib
import json
import sys
from flint import arb, acb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PI = arb.pi()
GAMMA = arb.const_euler()
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def chain(h, k):
    assert 0 <= h < k and gcd(h, k) == 1
    result = []
    while h:
        result.append((h, k))
        h, k = k % h, h
    assert k == 1
    return result


def cdirect(h, k):
    if k == 1:
        return arb(0)
    return -sum((arb(m)/k * (PI*((m*h) % k)/k).cot()
                 for m in range(1, k)), arb(0))/k


def elementary(h, k):
    return 1/(PI*h*k) - ((2*PI*arb(h)/k).log()-GAMMA)/(PI*h)


def gdirect(x):
    x = F(x)
    xx = ball(x)
    logx = acb(xx.log())
    def integrand(t, analytic):
        s = acb(-arb(1)/2) + acb(0, 1)*t
        return s.zeta()*(1-s).zeta()*(-s*logx).exp()/(PI*s).sin()/PI
    T = 18
    raw = acb.integral(integrand, -T, T, abs_tol=arb(2)**-62,
                       rel_tol=arb(2)**-62, eval_limit=250000,
                       depth_limit=30)
    tail = (18/PI**2 * xx.sqrt() * (-PI*T).exp()
            * ((T+arb(1)/2)/PI + 1/PI**2))
    check(raw.is_finite(), 'finite_mellin_quadrature')
    check(raw.imag.contains(0), 'mellin_real_reflection')
    result = raw.real + arb(0, tail.upper())
    check(result.rad() < arb(2)**-54, 'complete_g_radius')
    return result, {'argument': str(x), 'value': result.str(45),
                    'quadrature_radius': raw.real.rad().str(22),
                    'complete_tail': tail.str(22)}


def exact_checks():
    # No floating square root: all x_i are exact rationals and v_i=x_i^2.
    for i in range(1, 9):
        x0 = F(i, 10)
        for j in range(1, 7):
            x2 = x0 + (1-x0)*F(j, 8)
            for k in range(1, 7):
                x1 = x2 + (1-x2)*F(k, 8)
                c = lambda x: (x+1/x)/2
                s, u = c(x0)-c(x1), c(x0)-c(x2)
                t = s-u
                A = s/x2-u/x1-t/x0
                B = s*x2-u*x1-t*x0
                factor = (x1-x0)*(x2-x0)*(x1-x2)/(2*x0*x1*x2)
                check(A == factor > 0, 'exact_positive_vandermonde_coefficient')
                check(A+B == 0, 'exact_rank_two_collapse')
                check(s*(x2+1/x2)-u*(x1+1/x1) == 2*t*c(x0) > 0,
                      'dropping_anchor_breaks_rank_two_collapse')
                check(s > u > 0 and t > 0, 'ordered_height_weights')
                for errors in product((-1, 1), repeat=3):
                    signed = A*(-F(errors[0],2001)+F(errors[1],2)-F(errors[2],1000))
                    radius = A*(F(1,2001)+F(1,2)+F(1,1000))
                    check(abs(signed) <= radius, 'joint_error_box_corner')
    for h, k in [(1,2),(2,7),(3,11),(7,19),(2,2001)]:
        check((cdirect(h,k)+cdirect(k-h,k)).contains(0), 'literal_C_oddness')


def geometric_data(y1, y2):
    y1, y2 = F(y1), F(y2)
    assert 0 < y1 < y2
    v1, v2 = [(1000*y+1)/(2001*y+2) for y in (y1,y2)]
    x0 = ball(F(1000,2001)).sqrt()
    x1, x2 = ball(v1).sqrt(), ball(v2).sqrt()
    b1, b2 = [ball(2001*y+2) for y in (y1,y2)]
    delta = ball(y2-y1)
    K2 = 2*(ball((1000*y2+1)*(2001*y2+2))**3).sqrt()
    # No subtracting nearly equal rounded roots or c values.
    s = (1-x0*x1)/(2*2001*b1*x0*x1*(x1+x0))
    us = b1/b2 * x1/x2 * (x1+x0)/(x2+x0) * (1-x0*x2)/(1-x0*x1)
    J = 2*x2**2*b2/(2001*b1*(x2+x0)*(x1+x2)*(1-x0*x1))
    return dict(v1=v1,v2=v2,x0=x0,x1=x1,x2=x2,s=s,us=us,J=J,
                amplification=K2/delta)


def stable_checks():
    for y1, y2 in [(F(2),F(3)),(F(5,2),F(8,3)),(F(100),F(100)+F(1,17)),
                   (F(10**15),F(10**15)+F(1,10**15))]:
        d = geometric_data(y1,y2)
        x0,x1,x2 = d['x0'],d['x1'],d['x2']
        c = lambda x: (x+1/x)/2
        s,u = c(x0)-c(x1),c(x0)-c(x2)
        A = s/x2-u/x1-(s-u)/x0
        check((d['J']-d['amplification']*A/s).contains(0),
              'stable_normalization_matches_direct_control')
        check(d['J'] > 0, 'positive_stable_coefficient')
        b_ratio = ball((2001*y2+2)/(2001*y1+2))
        check(d['J'] >= b_ratio*1000/(2001*1001), 'uniform_coefficient_lower_bound')
        check(d['J'] <= b_ratio/2000, 'uniform_coefficient_upper_bound')


def fixture_data():
    source = ROOT/'r541/signed_secondary_cusp.json'
    d = json.loads(source.read_text())
    p,q = int(d['physical_cusp_numerator']),int(d['physical_cusp_denominator'])
    y1,y2 = F(p,q)+F(4,q*q),F(p,q)+F(6,q*q)
    geom = geometric_data(y1,y2)
    entries = []
    for name,y,x in [('r1',y1,geom['x1']),('r2',y2,geom['x2'])]:
        v = (1000*y+1)/(2001*y+2)
        a,b = v.numerator,v.denominator
        radii=[]
        chains=[]
        for n,k,target in [(a,b,[(2,2001),(1,2)]),(b,a,[(1,1000)])]:
            inv=pow(n,-1,k)
            check((n*inv)%k == 1, 'actual_modular_inverse')
            levels=chain(inv,k)
            J=len(levels)-len(target)
            check(levels[J:] == target, 'actual_entire_retained_suffix')
            signs=[(-1)**j for j in range(J,len(levels))]
            check(signs == ([-1,1] if n==a else [1]), 'actual_suffix_parity')
            check(all(kk > 2**36 for _,kk in levels[:J]), 'discarded_prefix_above_cutoff')
            last=levels[J-1][1]
            rad=arb(2)/last
            radii.append(rad)
            chains.append({'levels':len(levels),'retained':target,'signs':signs,
                           'last_discarded_denominator_bits':last.bit_length(),
                           'last_discarded_denominator_digits':len(str(last)),
                           'complete_prefix_C_radius':rad.str(25)})
        hr=PI/2*(radii[0]/x+x*radii[1])
        entries.append({'name':name,'chains':chains,'prefix_height_radius':hr.str(25)})
    h1,h2 = [arb(e['prefix_height_radius']) for e in entries]
    prefix=geom['amplification']*(h2+geom['us']*h1)
    gA,aout=gdirect(F(2,2001))
    gB,bout=gdirect(F(1,2))
    gC,cout=gdirect(F(1,1000))
    joint=geom['J']*PI/2*(-gA/2001+gB/2-gC/1000)
    joint_budget=abs(geom['J'])*PI/2*(gA.rad()/2001+gB.rad()/2+gC.rad()/1000)
    check(joint.rad() < arb(2)**-65, 'bounded_joint_retained_g_radius')
    check(prefix > arb(10)**8000, 'full_prefix_budget_still_exceeds_unit')
    # Direct small sums avoid Mellin acquisition for the WHOLE common suffix.
    C2,C1=cdirect(2,2001),cdirect(1,1000)
    C2_from_g=elementary(2,2001)-elementary(1,2)+gA/2001-gB/2
    C1_from_g=elementary(1,1000)+gC/1000
    check(C2.overlaps(C2_from_g), 'literal_common_suffix_C2')
    check(C1.overlaps(C1_from_g), 'literal_common_suffix_C1')
    check(cdirect(1999,2001).overlaps(-C2), 'literal_exact_anchor_rewrite')
    whole= -geom['J']*PI/2*(C2+C1)
    check(whole.is_finite(), 'finite_complete_retained_C_block')
    check(abs(geom['J']-arb(1)/2002) < arb(10)**-90,
          'fixture_limit_scale_control')
    return {'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'geometric_J':geom['J'].str(55),
            'J_minus_limit':(geom['J']-arb(1)/2002).str(22),
            'independent_height_amplification':geom['amplification'].str(30),
            'retained_g_normalized_block':joint.str(45),
            'retained_g_joint_radius_budget':joint_budget.str(25),
            'retained_g_outward_radius':joint.rad().str(25),
            'complete_retained_C_normalized_block':whole.str(55),
            'complete_retained_C_block_radius':whole.rad().str(25),
            'complete_normalized_prefix_budget':prefix.str(35),
            'uniform_prefix_C_radius_for_quarter_budget':
                (1/(4*geom['amplification']*(1+geom['us'])*
                    PI/2*(1/geom['x2']+geom['x1']))).str(25),
            'mellin_acquisitions':[aout,bout,cout], 'fixtures':entries,
            'arithmetic_elementary_determinant_certified':False,
            'actual_endpoint_transport_certified':False,
            'physical_root_exclusion_claimed':False}


def main():
    exact_checks()
    stable_checks()
    fixture=fixture_data()
    result={'kind':'directed and exact finite controls; no Lean verification',
            'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
            **fixture}
    (HERE/'shared_suffix.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['total_assertions','geometric_J',
            'retained_g_outward_radius','complete_normalized_prefix_budget',
            'complete_retained_C_normalized_block']},indent=2))


if __name__ == '__main__':
    main()
