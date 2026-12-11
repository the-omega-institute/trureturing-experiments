#!/opt/homebrew/opt/python@3.12/libexec/bin/python3
"""Independent complete left-window conditional sign certificate.

Only listed historical R721/R722 inputs are read. No producer R723 input,
program, oracle, network, Lean, or subprocess participates in this review.
"""
from collections import Counter
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import sys

import flint
from flint import arb, fmpq, ctx

BASE = Path('/Users/macstudio/omega/trureturing-experiments/experiments/rh-autoresearch/rh05-nyman-beurling')
OUT = Path(__file__).parent
INPUTS = {
    'r722/review/collar_review.json': (131072, 'c52498de5714be941ca6452baf9252de7a9a0d66b124cfd27739e955e7d3a83e'),
    'r611/native_child.json': (131072, '05f6af98603a6edfad00f3348201615beb1c637e1fa973da5e7cfa09c3117b98'),
    'r721/review/cutoff_review.json': (65536, '1e83efa289f969cf4f558e46abe43c44a6c986210d7356dbb5c587f60cd8139e'),
    'r519/input.json': (32768, 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'),
    'r519/smooth.json': (8192, '173329cd467b6550b3886fcb77ff2aa78d4a028dc927cd2072de883f08aee298'),
    'r558/joint_supplier.json': (16384, '25522e8ad0bba43c53de71ea0cff1a2314a09a63ad7a1c48ddef18c46726e8c3'),
}


def qball(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def exact(a):
    assert a.is_exact()
    m, e = map(int, a.man_exp())
    return Q(m*(1 << e)) if e >= 0 else Q(m, 1 << -e)


def qr(q):
    q = Q(q)
    return {'numerator': str(q.numerator), 'denominator': str(q.denominator)}


def decimal(q, upper, digits=70):
    q = Q(q)
    if not q:
        return '0', Q(0)
    n, d = abs(q.numerator), q.denominator
    order = len(str(n))-len(str(d))
    power = lambda e: Q(10**e) if e >= 0 else Q(1, 10**-e)
    if Q(n, d) < power(order):
        order -= 1
    place = order-digits+1
    unit = power(place)
    scaled = q/unit
    k = -((-scaled.numerator)//scaled.denominator) if upper else scaled.numerator//scaled.denominator
    s = str(abs(k))
    return ('-' if k < 0 else '')+s[0]+'.'+s[1:]+'e'+str(place+len(s)-1), k*unit


def main():
    assert sys.version_info[:2] == (3, 12)
    sys.set_int_max_str_digits(100000)
    ctx.prec = 28000
    counts = Counter()

    def check(name, cond):
        if not cond:
            raise AssertionError(name)
        counts[name] += 1

    def br(a):
        lo, hi = exact(a.lower()), exact(a.upper())
        ls, lq = decimal(lo, False)
        hs, hq = decimal(hi, True)
        check('exact_decimal_outward', lq <= lo <= hi <= hq)
        return {'arb_enclosure': a.str(75), 'lower_decimal': ls, 'upper_decimal': hs}

    data, hashes = {}, {}
    for name, (limit, sha) in INPUTS.items():
        raw = (BASE/name).read_bytes()
        check('bounded_input', len(raw) <= limit)
        hashes[name] = hashlib.sha256(raw).hexdigest()
        check('pinned_input', hashes[name] == sha)
        data[name] = json.loads(raw)

    old = data['r722/review/collar_review.json']
    previous = data['r721/review/cutoff_review.json']
    original = data['r519/input.json']
    smooth = data['r519/smooth.json']
    physical = data['r558/joint_supplier.json']['physical']
    native = data['r611/native_child.json']
    for name in INPUTS:
        if name != 'r722/review/collar_review.json':
            check('historical_dependency_identity', old['dependency_sha256'][name] == hashes[name])
    check('twenty_original_occurrences', len(previous['all_twenty_occurrences']) == 20
          and all(v == 1 for v in previous['all_twenty_occurrences'].values()))
    check('twenty_preserved_in_old_review', old['retained_complete_point_evidence']['all_twenty_occurrences'] == previous['all_twenty_occurrences'])
    check('sixteen_unchanged_strings', old['retained_complete_point_evidence']['other_sixteen_exact_strings'] == previous['other_sixteen_exact_strings'])
    check('same_original_equations', previous['both_original_equations_retained'] is True
          and native['both_original_equations_and_literal_N_preserved'] is True)
    check('same_literal_N', previous['literal_N'] == 'ceil(1/(2*physical_gap))'
          and previous['literal_N_changed'] is False)
    check('same_original_height', (original['b'], original['d'], original['sigma']) == (1000,2001,1))
    check('no_shift61', previous['shift61_used'] is False)

    c = native['centers'][-1]
    q, qp = int(c['q']), int(c['qprev'])
    r = Q(*map(int, c['r']))
    U0 = r*q
    U1 = (U0*qp+1)/q
    check('native_coordinates_integral', U0.denominator == U1.denominator == 1)
    U0, U1 = int(U0), int(U1)
    D, E = 166884076*q+34305871*qp, 2768313*q+569074*qp
    P, R = 166884076*U0+34305871*U1, 2768313*U0+569074*U1
    check('negative_chart_orientation', P*E-R*D == -1)
    check('positive_denominators_all_positive_v', D > 0 and E > 0)
    delta = Q(1,16384)
    x = lambda v: Q(P*v+R, D*v+E)
    x0, left, right = x(1), x(1+delta), x(1-delta)
    A = D+E
    H = delta/(A*(A-D*delta))
    Hsmall = delta/(A*(A+D*delta))
    check('exact_full_denominator_H', right-x0 == H)
    check('exact_smaller_collar_left_reach', x0-left == Hsmall)
    check('asymmetric_small_patch_issue_real', Hsmall < H)
    check('strict_physical_orientation', left < x0 < right)
    check('unchanged_parent', Q(34874945,169652389) == Q(34305871+569074,166884076+2768313))

    Y = arb(physical['fresh_Y_ball_absolute_precision_retained'])
    yoriginal = Q(int(original['y_num']), int(original['y_den']))
    z_original = arb(smooth['original_window_coordinate'])
    z0 = z_original+Y*qball(x0-yoriginal)
    zl = z_original+Y*qball(left-yoriginal)
    zr = z_original+Y*qball(right-yoriginal)
    check('parent_in_original_W', z0 > -1 and z0 < 1)
    check('collar_endpoints_in_original_W', zl > -1 and zr < 1)
    # The common normalized-coordinate radius exceeds the collar width;
    # order comes from exact chart differences and positive Y, not from
    # comparing independent interval copies of that shared uncertainty.
    check('W_convex_orientation', Y > 0 and left-x0 < 0 and right-x0 > 0)
    width = 2/Y
    check('whole_W_diameter_below_half', width < arb(1)/2)
    check('H_below_whole_window_scale', qball(H) < width)
    # This is the true entire-W leftward reach from x0. Using width instead
    # is sufficient in the universal proof and avoids delicate subtraction.
    entire_left_reach = (z0+1)/Y
    check('entire_left_reach_positive_and_below_half', entire_left_reach > qball(H)
          and entire_left_reach < width and entire_left_reach < arb(1)/2)

    m = Y-1-5/Y
    K = Y+1+5/Y
    hb = qball(H)
    threshold = arb(3)/2-hb.log()
    k = m-threshold
    omega = hb*threshold
    budget = K*hb+omega
    check('lower_slope_dominates_complete_modulus', k > 0)
    check('threshold_below_6750', threshold < 6750)
    check('m_above_4e2631', m > arb('4e2631'))
    pointlo, pointhi = map(arb,previous['parent_bounds'])
    b = pointhi.upper()
    lo = pointlo.lower()
    ub = (b+budget.upper()).upper()
    far_ub = (b-k*hb).upper()
    check('point_strictly_negative', lo < b and b < 0)
    check('small_displacement_patch_uniform_negative', ub < 0)
    check('far_patch_negative_stronger_than_point', far_ub < b)
    check('whole_left_and_collar_same_printed_upper', ub < arb('-4.763786285341663e-296'))
    check('small_patch_symmetric_not_truncated_collar', hb > qball(Hsmall))
    # Diagnostics for the scalar inequalities at varied scales. These are
    # not samples substituted for the universal proof below.
    for j in range(65):
        t = hb+(width-hb)*arb(j)/64
        check('large_patch_t_in_domain', t >= hb.lower() and t < arb(1)/2)
        check('complete_modulus_coefficient_decreases', arb(3)/2-t.log() <= threshold.upper())
        check('large_patch_actual_formula_negative', b-m*t+t*(arb(3)/2-t.log()) < 0)
    for den in [2,3,4,17,1024]:
        t = hb/den
        check('small_patch_complete_modulus_monotone', t*(arb(3)/2-t.log()) < omega)
        check('small_patch_formula_negative', b+K*t+t*(arb(3)/2-t.log()) < 0)
    for v in [Q(1,2),1-delta,1,1+delta,Q(3,2),2,17]:
        xv = x(v)
        check('exact_chart_order_for_all_sample_sides', (xv > right) == (v < 1-delta))
        check('both_denominators_in_difference', xv-right == -(v-(1-delta))/((D*v+E)*(D*(1-delta)+E)))

    vals = {
        'Y':Y, 'whole_W_diameter':width, 'parent_normalized_coordinate':z0,
        'left_collar_normalized_coordinate':zl, 'right_collar_normalized_coordinate':zr,
        'H':hb, 'Hsmall':qball(Hsmall), 'entire_left_reach':entire_left_reach,
        'm':m, 'K':K, 'log_one_over_H':-hb.log(), 'threshold':threshold,
        'slope_margin':k, 'complete_omega_H':omega, 'symmetric_budget':budget,
        'point_lower':lo, 'point_upper':b, 'whole_left_uniform_upper':ub,
        'far_patch_uniform_upper':far_ub,
    }
    result = {
        'round':723,
        'verdict':'PASS: conditional entire left-window negativity and oriented same-pair side selection',
        'independence':{'R723_producer_inputs_read':[], 'R723_producer_code_executed':False,
                        'oracle_called':False,'Lean_run':False,'original_analytic_premises_reproved':False},
        'dependency_sha256':hashes,
        'runtime':{'python':sys.version.split()[0], 'python_flint':flint.__version__, 'Arb_precision_bits':ctx.prec},
        'directed_bounds':{name:br(value) for name,value in vals.items()},
        'exact_H':qr(H), 'exact_Hsmall':qr(Hsmall),
        'retained_all_twenty_occurrences':previous['all_twenty_occurrences'],
        'retained_sixteen_exact_strings':previous['other_sixteen_exact_strings'],
        'written_universal_proof':[
            'Retain the SAME physical F=G-Phi on convex W and the complete Phi modulus omega(t)=t*(3/2+log(1/t)) for 0<t<=1/2, with omega(0)=0.',
            '|G_prime-(Y+s0)|<=5/Y and |s0|<1 imply G_prime>=m=Y-1-5/Y and |G_prime|<=K=Y+1+5/Y. In particular this is a one-sided lower slope, not a lower bound for |G_prime|.',
            'The directed original normalized coordinate puts x0=x60(1) and both collar endpoints inside W. The entire W has diameter 2/Y<1/2.',
            'For x in W, x<=x0, let t=x0-x. If 0<=t<=H, convexity and the symmetric mean-value estimate give F(x)<=b+K*H+omega(H)<0. This covers the segment missed by mistakenly identifying H with the smaller left physical collar reach Hsmall.',
            'For H<=t<=2/Y, the lower slope gives G(x)-G(x0)<=-m*t. Therefore F(x)<=b-m*t+omega(t). Since log(1/t)<=log(1/H) and m>3/2+log(1/H), this is <=b-(m-3/2-log(1/H))*t<b<0.',
            'The two patches cover every x in W with x<=x0. The R722 collar additionally covers [x0,x60(1-delta)] with the same uniform negative upper bound. Thus F(x)<0 for every x in W with x<=x60(1-delta).',
            'Every original root in W must consequently satisfy x>x60(1-delta). With positive chart v and PE-RD=-1, strict decreasing orientation yields v<1-delta. If original y=x60(h), z=x60(l), 0<l<h, then 0<l<h<1-delta.',
            'The side selection needs no gap-barrier premise. The original barrier and literal N remain untouched; two roots on the surviving physical right side are not excluded. No global monotonicity or Phi differentiability is inferred.',
        ],
        'required_retained_premises':[
            'Original-prefix, complete quadrature, Green reconstruction and same physical-source identity are conditional premises, not proved by these diagnostics.',
            'The R721 complete point enclosure, all twenty source occurrences and four signed full-tail replacements remain unchanged.',
            'Both original equations remain F(y)=F(z)=0 with y,z in original W. Side selection applies to their actual legal positive shift60 coordinates only.',
            'N is still ceil(1/(2*(z-y))), 1/2<=N*(z-y)<1; neither physical denominator is replaced. The inherited gap barrier remains available but is unused in this side-selection proof.',
        ],
        'remaining_obligation':'Exclude two original same-pair roots on the surviving physical right side x>x60(1-delta); the present proof supplies no such exclusion.',
        'original_pair_excluded':False, 'gap_barrier_used_for_side_selection':False,
        'Lean_acceptance_claimed':False, 'model_diverse_consensus_claimed':False,
        'checks':dict(sorted(counts.items())), 'total_checks':sum(counts.values()),
        'program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'verification_command':f'/opt/homebrew/opt/python@3.12/libexec/bin/python3 -B {Path(__file__)}',
        'successful_completion_exit_code':0,
    }
    (OUT/'left_window_review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'verdict':result['verdict'],'checks':result['total_checks'],
                      'm':m.str(30),'threshold':threshold.str(30),
                      'uniform_upper':ub.str(30),'result_path':str(OUT/'left_window_review.json')}))


if __name__ == '__main__':
    main()
