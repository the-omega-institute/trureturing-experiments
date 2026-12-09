"""Independent exact algebra and directed finite controls for shared suffixes.

No producer import; no original endpoint or Lean assertion. All complete
cotangent-prefix error charges remain after the suffix is combined.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import gcd
import hashlib
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
COUNTS = Counter()


def ck(ok, name):
    assert ok, name
    COUNTS[name] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def euclid(n, d):
    assert gcd(n, d) == 1 and 0 <= n < d
    ans = []
    while n:
        ans.append((n, d))
        n, d = d % n, n
    assert d == 1
    return ans


def exact_algebra():
    tests = 0
    for den in range(4, 31):
        for n0, n2, n1 in combinations(range(1, den), 3):
            x0, x2, x1 = Q(n0, den), Q(n2, den), Q(n1, den)
            c0, c1, c2 = [(x + 1/x)/2 for x in (x0, x1, x2)]
            s, u, t = c0-c1, c0-c2, c2-c1
            chi = s*x2-u*x1-t*x0
            rhs = -(x1-x0)*(x2-x0)*(x1-x2)/(2*x0*x1*x2)
            ck(chi == rhs and chi < 0, 'exact_rational_curvature_and_sign')
            ck(s/x2-u/x1-t/x0 == -chi, 'exact_inverse_sqrt_coefficient')
            ck(s*c2-u*c1-t*c0 == 0, 'exact_kappa_annihilation')
            if tests % 53 == 0:
                # An arbitrary three-value correction proves coefficient
                # accounting independent of the actual analytic values.
                for ga, gb, gc in product((Q(-3,7), Q(4,9)), repeat=3):
                    A, B = -ga/Q(2001)+gb/2, gc/Q(1000)
                    raw = s*(A/x2+B*x2)-u*(A/x1+B*x1)-t*(A/x0+B*x0)
                    ck(raw == (B-A)*chi, 'exact_arbitrary_shared_analytic_values')
            tests += 1
    return tests


def direct_c(n, d):
    if d == 1:
        return arb(0)
    pi = arb.pi()
    return -sum((arb(m)/d*(pi*((m*n)%d)/d).cot()
                 for m in range(1,d)), arb(0))/d


def boundary_controls():
    for d in range(3, 80):
        for n in range(1, d):
            if gcd(n,d) == 1:
                ck((direct_c(n,d)+direct_c(d-n,d)).contains(0),
                   'literal_finite_sum_oddness')
    for a in range(2,30):
        b = 2*a+1
        ck(pow(a,-1,b) == b-2, 'anchor_exact_first_modular_inverse')
        ck(pow(b,-1,a) == 1, 'anchor_exact_second_modular_inverse')
        ck(euclid(2,b) == [(2,b),(1,2)], 'signed_anchor_chain')
        ck(euclid(b-2,b) != euclid(2,b), 'raw_anchor_mismatch_preserved')
    for y1, y2 in [(Q(1),Q(2)),(Q(7,3),Q(8,3)),(Q(100),Q(101)),
                    (Q(1000000),Q(1000001))]:
        A,B = 1000,2001
        a1,b1 = A*y1+1,B*y1+2
        a2,b2 = A*y2+1,B*y2+2
        v1,v2,w = a1/b1,a2/b2,Q(A,B)
        x0,x1,x2 = aa(w).sqrt(),aa(v1).sqrt(),aa(v2).sqrt()
        c0,c1,c2 = [(x+1/x)/2 for x in (x0,x1,x2)]
        s,u,t = c0-c1,c0-c2,c2-c1
        K2 = 2*aa(a2*b2).sqrt()**3
        naive = (s*x2-u*x1-t*x0)*K2/(s*aa(y2-y1))
        stable = -2*x2**2*aa(b2)/(B*aa(b1)*(x2+x0)*(x1+x2)*(1-x0*x1))
        ck(naive.overlaps(stable), 'moderate_physical_normalization')
        ck(stable < 0, 'moderate_physical_sign')


def physical_controls():
    source = ROOT/'r541/signed_secondary_cusp.json'
    saved = json.loads(source.read_text())
    p,q = int(saved['physical_cusp_numerator']),int(saved['physical_cusp_denominator'])
    cusp = Q(p,q)
    ys = [cusp+Q(4,q*q),cusp+Q(6,q*q)]
    vs = [(1000*y+1)/(2001*y+2) for y in ys]
    x0 = aa(Q(1000,2001)).sqrt()
    x1,x2 = [aa(v).sqrt() for v in vs]
    b1,b2 = [2001*y+2 for y in ys]
    stable = -2*x2**2*aa(b2)/(2001*aa(b1)*(x2+x0)*(x1+x2)*(1-x0*x1))
    ck(stable < 0, 'original_fixture_joint_coefficient_sign')
    ck(abs(stable+aa(Q(1,2002))) < arb('1e-70'), 'fixture_asymptotic_limit_control')
    ehs = []
    shs = []
    chains = []
    for name,v in zip(('r1','r2'),vs):
        a,b = v.numerator,v.denominator
        records=[]
        ers=[]
        sers=[]
        for branch,(n,d),want in zip(('b','a'),((a,b),(b,a)),
                                  ([(2,2001),(1,2)],[(1,1000)])):
            inverse=pow(n,-1,d)
            ck((inverse*n)%d==1,'fixture_actual_modular_inverse')
            nodes=euclid(inverse,d)
            tail=[(i,h,k) for i,(h,k) in enumerate(nodes) if k<=2**36]
            ck([(h,k) for i,h,k in tail]==want,'fixture_exact_retained_suffix')
            ck([(-1)**i for i,h,k in tail]==([-1,1] if branch=='b' else [1]),
               'fixture_exact_signed_retained_suffix')
            prefix=nodes[:tail[0][0]]
            last=prefix[-1][1]
            er=arb(2)/last
            ser=sum(((aa(Q(h,k)).sqrt()/(2*k)) for h,k in prefix),arb(0))
            ck(ser<er,'complete_sqrt_prefix_improves_coarse_envelope')
            for j in range(len(nodes)-2):
                ck(nodes[j][1]>2*nodes[j+2][1],'fixture_all_two_step_growth')
            records.append({'branch':branch,'length':len(nodes),
                            'tail':tail,'coarse_radius':er.str(25),
                            'sqrt_majorant_radius':ser.str(25)})
            ers.append(er);sers.append(ser)
        ehs.append(arb.pi()/2*(ers[0]/aa(v).sqrt()+ers[1]*aa(v).sqrt()))
        shs.append(arb.pi()/2*(sers[0]/aa(v).sqrt()+sers[1]*aa(v).sqrt()))
        chains.append({'name':name,'chains':records})
    # u/s via rationalized square differences, never two close heights.
    w=Q(1000,2001)
    ds=[(v-w)*(1-w*v)/(4*w*v) for v in vs]
    c0=(x0+1/x0)/2
    c1,c2=[(x+1/x)/2 for x in (x1,x2)]
    us=aa(ds[1]/ds[0])*(c0+c1)/(c0+c2)
    K2=2*aa((1000*ys[1]+1)*(2001*ys[1]+2)).sqrt()**3
    amp=K2/aa(ys[1]-ys[0])
    coarse=amp*(ehs[1]+us*ehs[0])
    sharp=amp*(shs[1]+us*shs[0])
    ck(coarse > arb('1e8116'),'complete_coarse_prefix_still_large')
    ck(sharp > arb('1e6700'),'complete_sqrt_prefix_still_large')
    prior=ROOT/'r548/review/independent_tail_check.json'
    prior_data=json.loads(prior.read_text())
    g=[arb(prior_data['independent_mellin_nodes'][x]['g'])
       for x in ('2/2001','1/2','1/1000')]
    coeff=[arb.pi()/2*stable/2001,-arb.pi()/4*stable,arb.pi()/2*stable/1000]
    value=sum((c*v for c,v in zip(coeff,g)),arb(0))
    radius=sum((abs(c)*v.rad() for c,v in zip(coeff,g)),arb(0))
    ck(radius < arb('1e-29'),'inherited_joint_suffix_radius')
    pi=arb.pi()
    kappa=(2*pi).log()-arb.const_euler()
    def elementary(h,k):
        return 1/(pi*h*k)-(kappa+aa(Q(h,k)).log())/(pi*h)
    c2=direct_c(2,2001)
    c1=direct_c(1,1000)
    ck((-c2+direct_c(1999,2001)).contains(0) is False,
       'anchor_wrong_oddness_sign_countercontrol')
    ck((c2+direct_c(1999,2001)).contains(0),'original_anchor_literal_oddness')
    ck((-elementary(2,2001)+elementary(1,2)-g[0]/2001+g[1]/2).overlaps(-c2),
       'whole_b_suffix_literal_cotangent_value')
    ck((elementary(1,1000)+g[2]/1000).overlaps(c1),
       'whole_a_suffix_literal_cotangent_value')
    whole=pi/2*stable*(c2+c1)
    ek=elementary(1,1000)+elementary(2,2001)-elementary(1,2)
    ck((value+pi/2*stable*ek).overlaps(whole),'entire_suffix_including_elementary_terms')
    return {'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'inherited_g_data_sha256':hashlib.sha256(prior.read_bytes()).hexdigest(),
            'normalized_curvature':stable.str(40),
            'normalized_g_coefficients':[c.str(40) for c in coeff],
            'joint_suffix_value':value.str(40),'joint_suffix_radius':radius.str(25),
            'complete_shared_suffix_value':whole.str(45),
            'small_cotangent_values':[c2.str(45),c1.str(45)],
            'complete_coarse_prefix_radius':coarse.str(25),
            'complete_sqrt_prefix_radius':sharp.str(25),'chains':chains}


def main():
    cases=exact_algebra()
    boundary_controls()
    physical=physical_controls()
    out={'scope':'Independent exact algebra and directed controls; no Lean or original endpoints',
         'exact_algebra_cases':cases,'assertions':dict(COUNTS),
         'total_assertions':sum(COUNTS.values()),'physical':physical,
         'limitations':['Elementary terms and all original endpoint transport budgets remain.',
                        'Shared analytic values are inherited directed enclosures, not new quadrature.',
                        'Finite controls do not prove universal analytic statements.']}
    HERE.joinpath('independent_suffix_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
