"""Uniform rotation-block and complete descendant tail controls.

Exact finite diagnostics and directed original-box application; not Lean.
The physical reconstruction and finite reciprocity remain inherited premises.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import hashlib
import json
from math import gcd
from itertools import accumulate
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ctx.prec = 16000
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def frac(x):
    return x - x.numerator // x.denominator


def psi(x):
    return 2*frac(x)-1


def b2(x):
    s = frac(x)
    return s*s-s+Q(1, 6)


def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def exact(x):
    return Q(str(x.fmpq()))


def outer(x):
    return [x.lower().str(110, more=True), x.upper().str(110, more=True)]


def common_cf(left, right):
    ds = []
    while True:
        a, b = left.numerator//left.denominator, right.numerator//right.denominator
        if a != b:
            return ds
        ds.append(a)
        left, right = left-a, right-a
        if left == 0:
            return ds
        left, right = 1/right, 1/left


def exact_block_extrema(v, d):
    # All discontinuity values and their left limits. Ties have their full
    # multiplicity, so rational phases and their seam values remain included.
    offsets = [frac(k*v) for k in range(1, d+1)]
    base = 2*sum(offsets, Q())-d
    thresholds = Counter(frac(-s) for s in offsets)
    values = [base]
    removed = 0
    # At theta=0 the actual formula already includes all zero-phase jumps.
    for theta, mult in sorted(thresholds.items()):
        if theta == 0:
            values.append(base+2*mult)
            continue
        before = base+2*d*theta-2*removed
        after = before-2*mult
        values.extend((before, after))
        removed += mult
    return min(values), max(values)


def finite_checks():
    rng = random.Random(574)
    for d in range(1, 30):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            for t in [Q(-1), Q(-9, 10), Q(0), Q(3, 7), Q(1)]:
                e = t/(d*d)
                v = Q(a, d)+e
                beta = 1+d*(d-1)*abs(e)
                lo, hi = exact_block_extrema(v, d)
                ck(-beta <= lo <= hi <= beta, 'all_block_phase_seams')
                ck(beta <= 2-Q(1,d), 'uniform_block_constant')
                for theta in (Q(0), Q(1, 7), Q(13, 23), Q(1)-e):
                    value = sum((psi(theta+h*v) for h in range(1, d+1)), Q())
                    ck(-beta <= value <= beta, 'actual_block_including_rational_seams')
    for _ in range(1600):
        d = rng.randrange(1, 30)
        a = rng.randrange(d)
        if gcd(a, d) != 1:
            continue
        v = Q(a, d)+Q(rng.randrange(-100, 101), 100*d*d)
        beta = 1+d*(d-1)*abs(v-Q(a,d))
        k = rng.randrange(1, 60)
        m = rng.randrange(k, k+130)
        harmonic = sum((Q(1,h) for h in range(k+1, m+1)), Q())
        tail = sum((psi(h*v)/h for h in range(k+1, m+1)), Q())
        radius = beta/d*harmonic+Q(d-1,k+1)
        ck(abs(tail) <= radius, 'complete_harmonic_tail_at_literal_integer_endpoints')
        if m > k:
            partials = list(accumulate(psi(h*v) for h in range(k+1,m+1)))
            abel = partials[-1]/m+sum((partials[n-k-1]*(Q(1,n)-Q(1,n+1))
                                                     for n in range(k+1,m)), Q())
            ck(abel == tail, 'rebased_abel_with_terminal_endpoint')
            linear = Q(m-k,m)+sum((Q(n-k)*(Q(1,n)-Q(1,n+1))
                                                   for n in range(k+1,m)), Q())
            ck(linear == harmonic, 'exact_abel_linear_majorant')
    weighted = sum((h*b2(Q(1-3*h,4)) for h in range(1,5)), Q())
    ck(weighted == Q(7,24) and weighted != Q(1,12), 'weighted_period_counterexample')
    for q in range(2,25):
        for c in range(1,q):
            if gcd(c,q) != 1:
                continue
            n = rng.randrange(q)
            base = sum((r*b2(Q(n-c*r,q)) for r in range(1,q+1)),Q())
            for m in (0,1,4):
                actual = sum((h*b2(Q(n-c*h,q))
                                 for h in range(m*q+1,(m+1)*q+1)),Q())
                ck(actual == Q(m,6)+base, 'correct_phase_dependent_weighted_block')
    for q in (32,37,55,101):
        for u in (Q(0),Q(1,7),Q(5,8),Q(1)):
            for v in (Q(16),Q(131,8),Q(50,3)):
                for length in (Q(1,2),Q(1,23),Q(1,10000)):
                    a,d=v+u,v+u+length
                    gap=length/(q*q*a*d)
                    inv=1/(2*gap)
                    n=-((-inv.numerator)//inv.denominator)
                    k=(Q(n)/(q*d)).numerator//(Q(n)/(q*d)).denominator
                    mass=(a**-2-d**-2)/2
                    r=a**-3/mass
                    ck(k >= q*a/(4*length), 'literal_terminal_head_uniform_lower_bound')
                    ck(Q(5,4)/a+r/(4*k)+Q(1,4*k)/length < 2/a,
                       'complete_Phi_chord_uniform_error_constant')


def original_box():
    acquired = json.loads((ROOT/'r573/original_root.json').read_text())
    prefix = json.loads((ROOT/'r560/finite_wilton.json').read_text())['original_band']['digits']
    inherited = json.loads((ROOT/'r558/joint_supplier.json').read_text())['physical']
    original = ROOT/'r519/input.json'
    ck(sha(original) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'same_original_fixed_height_input')
    head = acquired['acquired_actual_finite_head']
    ck(head['stage'] == 2773 and head['K'] == 256, 'same_actual_acquired_common_cylinder')
    scale=10**110
    left=exact(arb(head['V'][0]).lower())*scale
    right=exact(arb(head['V'][1]).upper())*scale
    low=Q(left.numerator//left.denominator,scale)
    high=Q(-((-right.numerator)//right.denominator),scale)
    ck(ab(low) <= arb(head['V'][0]).lower() and ab(high) >= arb(head['V'][1]).upper(),
       'outward_decimal_phase_endpoints')
    ds = common_cf(low,high)
    pp,p,qp,q = 1,0,0,1
    all_digits = prefix+acquired['common_cf_after_stage2765']
    for digit in all_digits[:2773]:
        pp,p,qp,q = p,digit*p+pp,q,digit*q+qp
    ck(pp*q-p*qp == -1, 'same_full_physical_odd_denominator')
    u = Q(qp,q)
    amin, amax = low+u,high+u
    cmax = 1/(ab(q)*ab(amin))
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    K = 256
    sabs = max(abs(arb(x)).upper() for x in head['S_K_joint_box'])
    h2 = sum((Q(1,h*h) for h in range(1,K+1)),Q())
    weight = 3*ab(h2)/(4*ab(amin))
    Imax = (ab(high).log()+2)/q
    # Pbar=Pstar-d*C-e, |Pstar|<=log(q), d<4 and e<xi*C.
    # xi<=1/16 implies |Pbar|<=log(q)+5*C.
    # epsilon<23 and delta_cut<1 are distinct complete allowances.
    constant_floor = ab(q).log()+24+Imax+cmax*(13+sabs+weight)
    ck(Y > constant_floor, 'strict_original_target_survives_all_nontail_costs')
    rows=[]
    cn0,cn1,cd0,cd1 = 0,1,1,0
    for a in ds:
        cn0,cn1 = cn1,a*cn1+cn0
        cd0,cd1 = cd1,a*cd1+cd0
        center=Q(cn1,cd1)
        error=max(abs(low-center),abs(high-center))
        if error > Q(1,cd1*cd1):
            continue
        d=cd1
        beta=1+d*(d-1)*error
        ck(beta <= 2-Q(1,d), 'actual_uniform_rational_grid_supplier')
        lower,upper=exact_block_extrema(low,d),exact_block_extrema(high,d)
        ck(min(lower[0],upper[0]) >= -beta and max(lower[1],upper[1]) <= beta,
           'actual_endpoint_phase_extrema')
        residue=Q(d-1,K+1)
        target=(Y-constant_floor-cmax*ab(residue))/(cmax*ab(beta/d))
        # Necessary log(1/Delta)>target, since M/K<=N/(q*Amin*K)
        # and N<1/Delta for the unchanged Delta<1/2.
        threshold=target+(ab(q)*ab(amin)*K).log()
        rows.append({'a':cn1,'d':d,'beta':outer(ab(beta)),
                     'tail_log_coefficient':outer(ab(beta/d)),
                     'initial_residue':str(residue),
                     'phase_endpoint_range':[[outer(ab(v)) for v in lower],[outer(ab(v)) for v in upper]],
                     'necessary_log_inverse_gap_lower':threshold.lower().str(120,more=True),
                     'threshold_log10':outer(threshold.log()/arb(10).log())})
    best=max(rows,key=lambda r: arb(r['necessary_log_inverse_gap_lower']).lower())
    value=arb(best['necessary_log_inverse_gap_lower'])
    old=arb('8.73898556265')*arb(10)**4056
    ck(value > old, 'new_complete_tail_gap_barrier_exceeds_inherited_bound')
    # The literal finite cutoff and prefix processing remain uniformly valid
    # under the old weaker actual-root hypothesis; no enormous N is acquired.
    Tmin=arb(166)*arb(10)**4053
    ck((2*K*q*ab(amax)).log() < Tmin,'same_K_fully_active_for_actual_literal_N')
    ck((256*q*ab(amax)).log() < Tmin,'same_all_interval_prefix_reachability')
    return {'r573_root_data_sha256':sha(ROOT/'r573/original_root.json'),
            'r560_prefix_data_sha256':sha(ROOT/'r560/finite_wilton.json'),
            'r558_physical_data_sha256':sha(ROOT/'r558/joint_supplier.json'),
            'original_input_sha256':sha(original),'stage':2773,
            'V_uniform_box':[str(low),str(high)],'common_absolute_V_cf':ds,
            'full_q':str(q),'full_qprev':str(qp),'log10_q':outer(ab(q).log()/arb(10).log()),
            'Y_log10':outer(Y.log()/arb(10).log()),'rows':rows,'best':best,
            'improvement_factor_over_inherited_Tsharp':outer(value/old),
            'unchanged_fixed_T0_both_root_equations':True,
            'original_gap_cutoff':'ceil(1/(2*Delta))','actual_root_exclusion':False}


def main():
    finite_checks()
    result={'scope':'written universal bounds with exact finite controls and conditional original-box application; not Lean',
            'program_sha256':sha(Path(__file__)), 'actual_box':original_box(),
            'assertions':dict(COUNTS),'total_assertions':sum(COUNTS.values()),
            'verified_metric_delta':0,'Lean_verification_claimed':False}
    (HERE/'denominator_tail.json').write_text(json.dumps(result,indent=2)+'\n')
    best=result['actual_box']['best']
    print(json.dumps({'total_assertions':result['total_assertions'],
                      'a':best['a'],'d':best['d'],
                      'necessary_log_inverse_gap_lower':best['necessary_log_inverse_gap_lower'],
                      'improvement':result['actual_box']['improvement_factor_over_inherited_Tsharp']}))


if __name__=='__main__':
    main()
