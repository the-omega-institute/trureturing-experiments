"""Midpoint grid discrepancy with the unchanged complete physical consumer.

Exact rational and directed controls support written mathematics, not Lean
acceptance. Reconstruction and smooth-slope suppliers remain conditional.
Requires Python >= 3.12 and python-flint.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import floor, gcd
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
SCALE = 2**160


def ck(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ball(v):
    v = Q(v)
    return arb(v.numerator)/v.denominator


def outer(v):
    return [v.lower().str(75), v.upper().str(75)]


def rq(v):
    return Q(str(v.fmpq()))


def up(v):
    v = Q(v)
    return Q((v.numerator*SCALE+v.denominator-1)//v.denominator, SCALE)


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fract(v):
    return v-floor(v)


def bern(v, k):
    v = fract(v)
    return v*v-v+Q(1, 6) if k == 2 else v**3-Q(3, 2)*v*v+v/2


def cf_data(x):
    digits, ps, qs = [], [0], [1]
    a, s = x.numerator, x.denominator
    pp, p, qp, q = 1, 0, 0, 1
    while a:
        d, rem = divmod(s, a)
        pp, p, qp, q = p, d*p+pp, q, d*q+qp
        digits.append(d)
        ps.append(p)
        qs.append(q)
        s, a = a, rem
    return digits, ps, qs


def budget(x, B):
    """Upward dyadic block budgets, including the centered rational mean."""
    assert 1 <= B < x.denominator
    ds, _, qs = cf_data(x)
    J = next(j for j in range(1, len(qs)) if qs[j] > B)
    c2 = up(Q(B, 6*x.denominator**2))
    c3 = Q(0)
    for i in range(J):
        q, qnext = qs[i], qs[i+1]
        cap = min(ds[i]-(i == 0), B//q)
        e2 = Q(1, 6*q)+Q(q*q//4, q*qnext)
        e3 = Q(1, 8*q*q)+Q(q*q//4, 2*q*qnext)
        c2 += cap*up(e2)
        c3 += cap*up(e3)
    return {'J': J, 'D': sum(ds[:J]), 'C2': c2, 'C3': c3}


def shifted_block_controls():
    for S in range(2, 42):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            x = Q(A, S)
            ds, ps, qs = cf_data(x)
            for i in range(len(ds)):
                p, q, qnext = ps[i], qs[i], qs[i+1]
                delta = x-Q(p, q)
                ck(abs(delta) <= Q(1, q*qnext), 'exact_convergent_error')
                centered_sum = sum((abs(Q(k)-Q(q+1, 2)) for k in range(1, q+1)), Q(0))
                ck(centered_sum == q*q//4, 'exact_midpoint_distance_sum')
                for theta in (Q(0), Q(1, 7), Q(13, 11)):
                    theta_prime = theta+Q(q+1, 2)*delta
                    for order, lip in ((2, Q(1)), (3, Q(1, 2))):
                        actual = sum((bern(theta+k*x, order) for k in range(1, q+1)), Q(0))
                        grid = sum((bern(theta_prime+Q(k*p, q), order) for k in range(1, q+1)), Q(0))
                        ck(grid == bern(q*theta_prime, order)/q**(order-1),
                           'exact_shifted_grid_multiplication')
                        ck(abs(actual-grid) <= lip*abs(delta)*centered_sum,
                           'exact_shifted_midpoint_lipschitz')
                        amp = Q(1, 6*q) if order == 2 else Q(1, 8*q*q)
                        ck(abs(actual) <= amp+lip*Q(q*q//4, q*qnext),
                           'exact_denominator_aware_block')


def prefix_controls():
    for S in range(2, 70):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            x, mu = Q(A, S), Q(1, 6*S*S)
            ds, _, qs = cf_data(x)
            pref2 = pref3 = Q(0)
            global_budget = budget(x, S-1)
            for n in range(1, 2*S+1):
                pref2 += bern(n*x, 2)-mu
                pref3 += bern(n*x, 3)
                ck(abs(pref2) <= global_budget['C2'], 'exact_global_centered_B2')
                ck(abs(pref3) <= global_budget['C3'], 'exact_global_B3')
                if n < S:
                    b = budget(x, n)
                    ck(abs(pref2) <= b['C2'], 'exact_local_centered_B2')
                    ck(abs(pref3) <= b['C3'], 'exact_local_B3')
                    rem = n
                    for i in range(b['J']-1, -1, -1):
                        copies, rem = divmod(rem, qs[i])
                        cap = min(ds[i]-(i == 0), n//qs[i])
                        ck(copies <= cap, 'exact_largest_index_greedy_cap')
                    ck(rem == 0, 'exact_greedy_exhaustion')
                if n % S == 0:
                    ck(pref2 == pref3 == 0, 'exact_full_period_cancellation')


def shifted_interval_controls():
    for S in range(3, 34):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            x, mu = Q(A, S), Q(1, 6*S*S)
            glob = budget(x, S-1)
            for start in (0, 1, S-1, S+1):
                for length in sorted(set((1, S//2, S-1))):
                    loc = budget(x, length)
                    for order in (2, 3):
                        terms = [bern((start+k)*x, order)-(mu if order == 2 else 0)
                                 for k in range(1, length+1)]
                        ck(abs(sum(terms, Q(0))) <= loc['C'+str(order)],
                           'exact_arbitrary_integer_shift_local_interval')
                        period = sum((bern((start+k)*x, order)-(mu if order == 2 else 0)
                                      for k in range(1, S+1)), Q(0))
                        ck(period == 0, 'exact_integer_shift_centered_full_period')
            K, B = max(1, S//3), S-1
            for order in (2, 3):
                running, P = Q(0), {K: Q(0)}
                direct = Q(0)
                for n in range(K+1, B+1):
                    term = bern(n*x, order)-(mu if order == 2 else 0)
                    running += term
                    P[n] = running
                    direct += term/n**order
                abel = P[B]/B**order+sum((P[n]*(Q(1, n**order)-Q(1, (n+1)**order))
                                           for n in range(K+1, B)), Q(0))
                ck(direct == abel, 'exact_rebased_Abel_with_terminal_B')
                ck(abs(direct) <= glob['C'+str(order)]/(K+1)**order,
                   'exact_rebased_Abel_no_factor_two')


@cache
def complete_sum(x, order):
    A, S = x.numerator, x.denominator
    return sum((ball(bern(Q(A*r, S), order))*arb(order).zeta(arb(r)/S)/S**order
                for r in range(1, S+1)), arb(0))


def analytic_controls():
    for S in range(3, 20):
        for A in range(1, S):
            if gcd(A, S) != 1:
                continue
            x, mu = Q(A, S), Q(1, 6*S*S)
            glob = budget(x, S-1)
            for K in sorted(set((1, max(1, S//4), S-2))):
                B = S-1
                loc = budget(x, B)
                for order in (2, 3):
                    partial = sum((bern(n*x, order)/n**order for n in range(1, K+1)), Q(0))
                    radius = ball(loc['C'+str(order)])/(K+1)**order+ball(glob['C'+str(order)])/(B+1)**order
                    if order == 2:
                        radius += ball(mu)/K
                    ck(abs(complete_sum(x, order)-ball(partial)) < radius,
                       'directed_complete_source_tail')
    for A, S in ((1, 3), (2, 5), (3, 7), (8, 13)):
        x, mu = Q(A, S), Q(1, 6*S*S)
        for K in (1, S//2, S-1):
            loc = budget(x, K)
            for a in (-1, 0, 1):
                coeffs = [(n, n*bern(n*x, 2)-a*bern(n*x, 3)/3) for n in range(1, K+1)]
                cap = sum((abs(v) for _, v in coeffs), Q(0))
                for h in (Q(1, 4), Q(1)):
                    hb = ball(h)
                    for M in (1, 7):
                        t0 = (-M*hb).exp()
                        radius = ball(mu)*t0/2+ball(loc['C2'])*t0**2/(2*arb(1).exp())+abs(a)*ball(loc['C3'])*t0**3/18
                        sample = arb(0)
                        for j in range(-M-80, -M):
                            t = (j*hb).exp()
                            sample += hb*t**3/2*sum((ball(v)*(-n*t).exp() for n, v in coeffs), arb(0))
                        remaining = hb*ball(cap)/2*(-3*(M+80)*hb).exp()/(3*hb).expm1()
                        ck(abs(sample)+remaining < radius, 'directed_complete_discrete_left_grid')


def omega(h):
    return h*(-h.log()+arb(3)/2)


def common_cf(lo, hi):
    ds = []
    while lo > 0:
        rl, rh = 1/hi, 1/lo
        a, b = floor(rl), floor(rh)
        if a != b:
            return ds, [a, b], [rl, rh]
        ds.append(a)
        lo, hi = rl-a, rh-a
    return ds, None, [lo, hi]


def physical():
    ctx.prec = 22000
    paths = [ROOT/'r519'/s for s in ('input.json', 'source704.json', 'smooth.json', 'anchor_exclusion.json')]
    paths += [ROOT/'r558/joint_supplier.json', ROOT/'r560/finite_wilton.json', ROOT/'r562/local_discrepancy.json']
    inp, src, sm, geo, inherited, saved, old = map(read, paths)
    ck(src['input_sha256'] == sm['input_sha256'] == sha(paths[0]), 'unchanged_original_input')
    ck((inp['b'], inp['d'], inp['sigma']) == (1000, 2001, 1), 'unchanged_original_height')
    x = Q(int(inp['A']), int(inp['S']))
    a = Q(int(inp['a_num']), int(inp['a_den']))
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    K, B = 2**367, 2**383
    ck(src['K_bits'] == 367 and K < B < x.denominator, 'unchanged_original_cutoff')
    bk, bb, bg = budget(x, K), budget(x, B), budget(x, x.denominator-1)
    mu = Q(1, 6*x.denominator**2)
    h, M = Q(8, src['p']+16), src['left']
    ck((h, M, src['right']) == (Q(1, 90), 22804, 562), 'unchanged_original_grid')
    t0 = (-M*ball(h)).exp()
    left_parts = [ball(mu)*t0/2, ball(bk['C2'])*t0**2/(2*arb(1).exp()), abs(ball(a))*ball(bk['C3'])*t0**3/18]
    tail_parts = [ball(mu)/K, ball(bb['C2'])/(K+1)**2, ball(bg['C2'])/(B+1)**2,
                  abs(ball(a))/3*(ball(bb['C3'])/(K+1)**3+ball(bg['C3'])/(B+1)**3)]
    right, discretization = (arb(src['error_components'][key]).upper() for key in ('right', 'discretization'))
    radius = sum((v.upper() for v in left_parts+tail_parts), arb(0))+right+discretization
    ck(radius < arb('1e-218'), 'preregistered_analytic_radius_target')
    ck(radius < arb('1.6e-219'), 'rebased_complete_analytic_radius')
    finite = arb(src['approximation'])
    ck(finite.rad() >= arb(src['arithmetic_radius']).upper(), 'serialized_radius_preserved')
    source = finite+arb(0, radius.upper())
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(), sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    F0 = smooth-source+arb(0, green)
    Y = arb(inherited['physical']['fresh_Y_ball_absolute_precision_retained'])
    qc, rc, pn, pv, integer = (int(inp[k]) for k in ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])

    def coordinate(s):
        z = (1+s)/(2+s)
        v = (p+pp*z)/(q+qp*z)
        return integer+(pn+pv*v)/(qc+rc*v)

    star = coordinate(Q(253213163, 1337468359))
    R = Q(1, 2*star.denominator**2)
    I = [star+6*R, star+14*R]
    ck(abs(arb(sm['original_window_coordinate'])) < 1,
       'original_anchor_in_smooth_supplier_interval')
    for endpoint in I:
        ck(abs(arb(sm['original_window_coordinate'])+Y*ball(endpoint-yc)) < 1,
           'entire_original_transport_segment_in_smooth_supplier_interval')
    def residual(z):
        h = ball(abs(z-yc))
        ck(0 < h < 1 and I[0] <= z <= I[1], 'original_physical_transport_domain')
        return F0+Y*ball(z-yc)+arb(0, (14*h+omega(h)).upper())

    Fstar_h = ball(star-yc)
    Fstar = F0+Y*Fstar_h+arb(0, (14*Fstar_h+omega(Fstar_h)).upper())
    rho = ball(6*R)
    logbound = -rho.log()+arb(3)/2
    clo = -Fstar.upper()/(Y.upper()+14+logbound)
    chi = -Fstar.lower()/(Y.lower()-14-logbound)
    ck(Y.lower() > 14+logbound and rho < clo < chi < ball(14*R), 'positive_original_root_tube_denominator')
    loR, hiR = (clo/ball(R)).lower(), (chi/ball(R)).upper()
    ck(loR > arb('9.61721027103') and hiR < arb('10.42424825626'), 'strictly_narrower_inherited_root_band')
    lower, upper = star+rq(loR)*R, star+rq(hiR)*R
    ds, nextdigits, tails = common_cf(lower-integer, upper-integer)
    ck(ds[:2765] == saved['original_band']['digits'], 'same_original_2765_digit_prefix')
    ck(len(ds) == 2767 and ds[2765:] == [34, 17],
       'actual_surviving_CF_branches')
    signs = []
    # Outward rational endpoints enclose the complete candidate band; these
    # source signs do not replace either original root by a center.
    for offset in (floor(rq(loR)*1000)/Q(1000), (floor(rq(hiR)*1000)+1)/Q(1000)):
        z = star+offset*R
        Fz = residual(z)
        ck((Fz < 0) if offset < rq(loR) else (Fz > 0), 'signed_surviving_band_boundary')
        signs.append({'offset_R': str(offset), 'conditional_original_F': outer(Fz), 'sign': -1 if Fz < 0 else 1})
    centers = []
    for digit in (16, 17, 18):
        pp, p, qp, q = 1, 0, 0, 1
        for a_digit in saved['original_band']['digits']+[34, digit]:
            pp, p, qp, q = p, a_digit*p+pp, q, a_digit*q+qp
        ck(pp*q-p*qp == -1, 'surviving_odd_center_orientation')
        center = integer+Q(p, q)
        leftpoint = integer+(p+Q(pp, 2))/(q+Q(qp, 2))
        ck(I[0] < leftpoint < center < I[1], 'entire_surviving_half_cylinder_domain')
        Fr = residual(center)
        width = ball(center-leftpoint)
        debit = (Y+14)*width+omega(width)
        if digit == 16:
            ck(Fr.lower()-debit.upper() > arb('1.36e-219'),
               'conditional_digit16_half_cylinder_strict_positive')
            ck(ball(leftpoint-star) > chi,
               'digit16_half_cylinder_already_outside_refined_band')
        elif digit == 17:
            ck(Fr > 0, 'actual_digit17_center_strict_positive')
            tail_lo = (p-(lower-integer)*q)/((lower-integer)*qp-pp)
            tail_hi = (p-(upper-integer)*q)/((upper-integer)*qp-pp)
            xi_lo, xi_hi = sorted((tail_lo, tail_hi))
            ck(0 < xi_lo < xi_hi < 1, 'actual_stage2767_tail_away_from_both_endpoints')
            ck(-ball(xi_lo).log() < 5,
               'actual_stage2767_cannot_be_forced_huge_log_stage')
            tail_range = [outer(ball(xi_lo))[0], outer(ball(xi_hi))[1]]
        else:
            ck(Fr < 0, 'actual_digit18_center_strict_negative')
        centers.append({'next_digit': digit, 'denominator_bits': q.bit_length(),
                        'center_offset_R': outer(ball((center-star)/R)),
                        'conditional_original_F': outer(Fr),
                        'half_cylinder_transport_debit': outer(debit),
                        'half_cylinder_lower_F': outer(Fr.lower()-debit.upper()),
                        'center_interval_contains_zero': Fr.contains(0)})
    return {'inputs_sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
            'local_at_K': {k: str(v) for k,v in bk.items()}, 'local_at_B': {k: str(v) for k,v in bb.items()},
            'global': {k: str(v) for k,v in bg.items()},
            'left_parts': [outer(v) for v in left_parts], 'source_parts': [outer(v) for v in tail_parts],
            'unchanged_right': outer(right), 'unchanged_discretization': outer(discretization),
            'analytic_radius': outer(radius), 'improvement_over_r562': outer(arb(old['physical']['new_analytic_radius'][1])/radius),
            'serialized_arithmetic_radius': outer(finite.rad()), 'complete_Green_radius': outer(green),
            'conditional_F_at_original_anchor': outer(F0), 'conditional_F_at_secondary_center': outer(Fstar),
            'conditional_all_original_root_offsets_R': [outer(loR)[0], outer(hiR)[1]],
            'conditional_band_width_R': outer(hiR-loR), 'common_cf_length': len(ds),
            'common_cf_after_stage2765': ds[2765:], 'next_partial_quotient_range': nextdigits,
            'signed_band_boundaries': signs, 'surviving_odd_centers': centers,
            'stage2767_geometric_tail_range': tail_range,
            'forced_odd_stage_lower_bound': 2769,
            'both_original_root_equations_and_actual_gap_cutoff_preserved': True,
            'every_forced_later_branch_excluded': False, 'root_uniqueness': False,
            'new_quadrature_executed': False, 'new_Lean_acceptance': False}


def main():
    ctx.prec = 256
    shifted_block_controls()
    prefix_controls()
    shifted_interval_controls()
    analytic_controls()
    result = {'scope': 'Supporting written-math controls; physical conclusions conditional on inherited suppliers',
              'program_sha256': sha(Path(__file__)), 'physical': physical(),
              'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'denominator_discrepancy.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
