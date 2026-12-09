"""Cutoff-local Bernoulli discrepancy and an unchanged physical sign test.

Exact rational controls and Arb enclosures support written mathematics.
The physical reconstruction and smooth-slope supplier remain conditional;
this program asserts no Lean acceptance or original-root uniqueness.
Requires Python >= 3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x, digits=75):
    return [x.lower().str(digits), x.upper().str(digits)]


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bernoulli(u, order):
    return u*u-u+Q(1, 6) if order == 2 else u**3-Q(3, 2)*u*u+u/2


def cf(A, S):
    digits, denominators = [], [1]
    old, new = 0, 1
    while A:
        digit, rem = divmod(S, A)
        digits.append(digit)
        old, new = new, digit*new+old
        denominators.append(new)
        S, A = A, rem
    return digits, denominators


def local_budget(A, S, B):
    """The first q_J strictly above B; no digits beyond J enter D_J."""
    assert 1 <= B < S and gcd(A, S) == 1
    digits, denominators = cf(A, S)
    j = next(j for j in range(1, len(denominators)) if denominators[j] > B)
    D = sum(digits[:j])
    return {'J': j, 'D': D, 'C2': 2*D+Q(1, 6), 'C3': D,
            'first_larger_denominator': denominators[j]}


def exact_prefix_controls():
    for S in range(2, 85):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            digits, qs = cf(A, S)
            mu = Q(1, 6*S*S)
            pref2 = pref3 = Q(0)
            ck(qs[-1] == S, 'exact_canonical_final_denominator')
            for n in range(1, 2*S+1):
                u = Q((n*A) % S, S)
                pref2 += bernoulli(u, 2)-mu
                pref3 += bernoulli(u, 3)
                ck(abs(pref2) <= 2*sum(digits)+Q(1, 6), 'exact_global_B2_prefix')
                ck(abs(pref3) <= sum(digits), 'exact_global_B3_prefix')
                if n < S:
                    budget = local_budget(A, S, n)
                    ck(abs(pref2) <= budget['C2'], 'exact_local_B2_prefix')
                    ck(abs(pref3) <= budget['C3'], 'exact_local_B3_prefix')
                    ck(qs[budget['J']-1] <= n < qs[budget['J']],
                       'exact_strict_cutoff_endpoint')
                if n % S == 0:
                    ck(pref2 == pref3 == 0, 'exact_centered_period_cancellation')


@cache
def complete_sum(A, S, order):
    return sum((ball(bernoulli(Q((A*r) % S, S), order))
                *arb(order).zeta(arb(r)/S)/S**order
                for r in range(1, S+1)), arb(0))


def complete_tail_controls():
    for S in range(3, 24):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            digits, _ = cf(A, S)
            C = {2: Q(2*sum(digits))+Q(1, 6), 3: Q(sum(digits))}
            for K in sorted(set((1, max(1, S//4), S-2))):
                for B in sorted(set((K+1, S-1))):
                    local = local_budget(A, S, B)
                    for order in (2, 3):
                        mean = Q(1, 6*S*S) if order == 2 else Q(0)
                        actual = complete_sum(A, S, order)
                        partial = sum((bernoulli(Q((n*A) % S, S), order)/n**order
                                       for n in range(1, K+1)), Q(0))
                        radius = (2*ball(local['C'+str(order)])/(K+1)**order
                                  +ball(C[order])/(B+1)**order)
                        if order == 2:
                            radius += ball(mean)/K
                        ck(abs(actual-ball(partial)) < radius,
                           'directed_complete_local_tail_with_mean')


def omega(h):
    return h*(-h.log()+arb(3)/2)


def finite_grid_controls():
    for A, S in ((1, 3), (2, 5), (3, 7), (8, 13)):
        mu = Q(1, 6*S*S)
        for K in sorted(set((1, S//2, S-1))):
            local = local_budget(A, S, K)
            for a in (-1, 0, 1):
                terms = [(n, bernoulli(Q(n*A % S, S), 2),
                          bernoulli(Q(n*A % S, S), 3)) for n in range(1, K+1)]
                for h in (Q(1, 4), Q(1)):
                    for M in (1, 7):
                        hb = ball(h)
                        eMh = (-M*hb).exp()
                        bound = (ball(mu)*eMh/2
                                 +ball(local['C2'])*eMh**2/(2*arb(1).exp())
                                 +abs(a)*local['C3']*eMh**3/18)
                        sample = arb(0)
                        depth = 80
                        for j in range(-M-depth, -M):
                            t = (j*hb).exp()
                            H = sum(((n*ball(b2)-a*ball(b3)/3)*(-n*t).exp()
                                     for n, b2, b3 in terms), arb(0))
                            sample += hb*t**3*H/2
                        # Remaining j<-M-depth: |exp(-nt)|<=1 and the
                        # exact finite coefficient sum bounds |H_K(t)|.
                        cap = sum((abs(n*b2-a*b3/3) for n, b2, b3 in terms), Q(0))
                        remaining = (hb*ball(cap)/2*(-3*(M+depth)*hb).exp()
                                     /(3*hb).expm1())
                        ck(abs(sample)+remaining < bound,
                           'directed_exact_weighted_discrete_left_grid')


def convergents(digits):
    pp, p, qp, q = 1, 0, 0, 1
    for a in digits:
        pp, p, qp, q = p, a*p+pp, q, a*q+qp
    return pp, p, qp, q


def physical_acquisition():
    ctx.prec = 22000
    paths = [ROOT/'r519'/name for name in
             ('input.json', 'source704.json', 'smooth.json', 'anchor_exclusion.json')]
    paths += [ROOT/'r558/joint_supplier.json', ROOT/'r560/finite_wilton.json']
    inp, src, sm, geo, inherited, saved = map(read, paths)
    ck(src['input_sha256'] == sm['input_sha256'] == sha(paths[0]),
       'unchanged_source_and_smooth_input')
    ck((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1),
       'unchanged_original_height_parameters')
    K, B = 2**src['K_bits'], 2**383
    A, S = int(inp['A']), int(inp['S'])
    a = Q(int(inp['a_num']), int(inp['a_den']))
    ck(K == 2**367 and K < B < S, 'same_original_K_and_valid_local_range')
    kbud, bbud = local_budget(A, S, K), local_budget(A, S, B)
    digits, _ = cf(A, S)
    D = sum(digits)
    C2, C3, mu = 2*D+Q(1, 6), D, Q(1, 6*S*S)
    ck(D == src['digit_sum'] == 31250, 'same_full_source_CF')
    h, M = Q(8, src['p']+16), src['left']
    ck((h, M, src['right']) == (Q(1, 90), 22804, 562),
       'same_unrerun_log_grid')
    eMh = (-M*ball(h)).exp()
    left_parts = [ball(mu)*eMh/2,
                  ball(kbud['C2'])*eMh**2/(2*arb(1).exp()),
                  abs(ball(a))*kbud['C3']*eMh**3/18]
    left = sum(left_parts, arb(0))
    source_parts = [ball(mu)/K,
                    2*ball(bbud['C2'])/(K+1)**2,
                    ball(C2)/(B+1)**2,
                    abs(ball(a))/3*(2*bbud['C3']/(arb(K)+1)**3
                                    +C3/(arb(B)+1)**3)]
    tail = sum(source_parts, arb(0))
    unchanged = {key: arb(src['error_components'][key])
                 for key in ('discretization', 'right')}
    radius = sum((v.upper() for v in unchanged.values()), arb(0))
    radius += left.upper()+tail.upper()
    ck(left < arb(src['error_components']['left']), 'strict_left_radius_improvement')
    ck(tail < arb(src['error_components']['source']), 'strict_source_radius_improvement')
    ck(radius < arb('3.1e-217'), 'complete_new_analytic_radius')
    finite = arb(src['approximation'])
    ck(finite.rad() >= arb(src['arithmetic_radius']).upper(),
       'retained_serialized_arithmetic_uncertainty')
    source = finite+arb(0, radius.upper())
    scale = arb(10)**sm['smooth_floor_places']
    smooth = (arb(2*int(sm['smooth_floor'])+1)/(2*scale)
              +arb(0, (1/(2*scale)).upper()))
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(x).upper() for x in sm['Green_error_components']), arb(0)).upper())
    F0 = smooth-source+arb(0, green)
    Y = arb(inherited['physical']['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])

    def coordinate(s):
        z = (1+s)/(2+s)
        v = (p+pp*z)/(q+qp*z)
        return integer+(pn+pv*v)/(qc+rc*v)

    star = coordinate(Q(253213163, 1337468359))
    R = Q(1, 2*star.denominator**2)
    prefix = saved['original_band']['digits']+[35, 2]
    pp, p, qp, q = convergents(prefix)
    center = integer+Q(p, q)
    leftpoint = integer+(p+Q(pp, 2))/(q+Q(qp, 2))
    I = [star+6*R, star+14*R]
    ck(len(prefix) == 2767 and pp*q-p*qp == -1,
       'same_odd_stage_and_left_cusp_orientation')
    ck(I[0] < leftpoint < center < I[1], 'entire_selected_cylinder_inside_supplier_band')
    dh = ball(center-yc)
    ck(0 < dh < 1, 'positive_original_anchor_transport')
    Fr = F0+Y*dh+arb(0, (14*dh+omega(dh)).upper())
    width = ball(center-leftpoint)
    cylinder_debit = (Y+14)*width+omega(width)
    lower = Fr.lower()-cylinder_debit.upper()
    ck(Fr > arb('1.11e-216') and Fr < arb('1.72e-216'),
       'original_selected_center_strict_positive')
    ck(lower > arb('1.0e-216'), 'entire_original_selected_cylinder_strict_positive')
    hs = ball(star-yc)
    Fstar = F0+Y*hs+arb(0, (14*hs+omega(hs)).upper())
    ck(Fstar < 0, 'refined_secondary_cusp_still_negative')
    rho = ball(6*R)
    logbound = -rho.log()+arb(3)/2
    root_lo = -Fstar.upper()/(Y.upper()+14+logbound)
    root_hi = -Fstar.lower()/(Y.lower()-14-logbound)
    ck(root_lo > rho and root_hi < ball(14*R), 'refined_all_root_band_valid')
    ck(root_hi > root_lo, 'refined_band_does_not_claim_uniqueness')
    ck(root_hi < ball(leftpoint-star), 'selected_cylinder_disjoint_from_refined_root_band')
    result = {
        'inputs_sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
        'K_bits': src['K_bits'], 'B_bits': 383, 'full_digit_sum': D,
        'local_at_K': {k: str(v) for k, v in kbud.items()},
        'local_at_B': {k: str(v) for k, v in bbud.items()},
        'left_parts': [outer(x) for x in left_parts],
        'source_parts': [outer(x) for x in source_parts],
        'unchanged_errors': {k: outer(v) for k, v in unchanged.items()},
        'old_analytic_radius': src['analytic_radius'],
        'new_analytic_radius': outer(radius),
        'improvement_factor': outer(arb(src['analytic_radius'])/radius),
        'unchanged_finite_serialized_radius': outer(finite.rad()),
        'unchanged_complete_Green_radius': outer(green),
        'conditional_F_at_original_anchor': outer(F0),
        'conditional_F_at_selected_center': outer(Fr),
        'selected_cylinder_transport_debit': outer(cylinder_debit),
        'conditional_F_lower_on_entire_selected_cylinder': outer(lower),
        'selected_center_offset_in_R': outer(ball((center-star)/R)),
        'selected_leftpoint_offset_in_R': outer(ball((leftpoint-star)/R)),
        'refined_all_root_offsets_in_R': [outer(root_lo/ball(R))[0], outer(root_hi/ball(R))[1]],
        'selected_cylinder_excluded_conditional_on_original_suppliers': True,
        'original_root_uniqueness': False,
        'every_forced_later_CF_branch_excluded': False,
        'original_T0_and_both_root_equations_preserved': True,
        'original_actual_gap_cutoff_preserved': True,
        'new_quadrature_executed': False,
        'new_Lean_kernel_evidence': False,
    }
    return result


def main():
    ctx.prec = 256
    exact_prefix_controls()
    complete_tail_controls()
    finite_grid_controls()
    physical = physical_acquisition()
    result = {'scope': 'Supporting controls for a conditional written source/sign certificate; not Lean acceptance',
              'source_sha256': sha(Path(__file__)), 'assertions': dict(COUNTS),
              'total_assertions': sum(COUNTS.values()), 'physical': physical}
    (HERE/'local_discrepancy.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'], 'physical': physical}, indent=2))


if __name__ == '__main__':
    main()
