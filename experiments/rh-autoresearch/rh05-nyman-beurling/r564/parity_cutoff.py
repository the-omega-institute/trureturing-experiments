"""Finite Wilton parity capacity and its conditional original-gap consumer.

Exact finite controls and directed coefficients; no Lean acceptance or root
uniqueness. The physical reconstruction and smooth-slope suppliers are inherited.
"""
from collections import Counter
from fractions import Fraction as Q
from math import floor
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(50000)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(v):
    v = Q(v)
    return arb(v.numerator)/v.denominator


def outer(v):
    return [v.lower().str(65), v.upper().str(65)]


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fract(v):
    return v-floor(v)


def harmonic(n):
    return sum((Q(1, k) for k in range(1, n+1)), Q(0))


def head(x, n):
    return sum(((2*fract(k*x)-1)/k for k in range(1, n+1)), Q(0))


def orbit(x, n):
    """Keep one extra geometric weight even at finite-cutoff termination."""
    states, sizes, weights, digits, logs = [], [], [Q(1)], [], []
    while x and n:
        states.append(x)
        sizes.append(n)
        a, m = floor(1/x), floor(n*x)
        digits.append(a)
        logs.append(-ball(x).log() if m else arb(n).log())
        weights.append(weights[-1]*x)
        if not m:
            break
        x, n = fract(1/x), m
    return states, sizes, weights, digits, logs


def finite_controls():
    alpha = (arb(5).sqrt()-1)/2
    for q in range(2, 32):
        for p in range(1, q):
            x = Q(p, q)
            for n in (1, 3, 11, 43):
                xs, ns, ws, aa, ell = orbit(x, n)
                J = len(xs)-1
                for j in range(1, J+1):
                    ck(ws[j-1] == aa[j-1]*ws[j]+ws[j+1],
                       'exact_recurrence_with_unprocessed_terminal_weight')
                for L in range(1, J+1):
                    indices = list(range(L, J+1, 2))
                    m = indices[-1]
                    mass = sum((ws[j] for j in indices), Q(0))
                    surplus = sum(((aa[j-1]-1)*ws[j] for j in indices), Q(0))
                    ck(mass+surplus+ws[m+1] == ws[L-1],
                       'exact_parity_mass_surplus_and_terminal_deficit')
                    ck(mass < ws[L-1], 'strict_finite_parity_capacity')
                    ck(all(1 <= ns[j] <= n*ws[L-1] for j in indices),
                       'every_eligible_cutoff_below_original_times_boundary_capacity')
                for j, (t, size, log) in enumerate(zip(xs, ns, ell)):
                    m = floor(size*t)
                    if m:
                        ck(t >= Q(1, size), 'nonterminal_geometric_log_cutoff')
                    else:
                        ck(log.contains(arb(size).log()), 'saturated_log_is_literal_cutoff')
                    ck(ns[j] <= n and size <= n*ws[j]
                       and size >= n*ws[j]-j,
                       'exact_nested_cutoff_transport')
                signed = sum(((-1)**(j+1)*ball(ws[j])*ell[j]
                              for j in range(J+1)), arb(0))
                seam = harmonic(n//x.denominator)/x.denominator
                err = ball(head(x, n)+seam)-signed
                ck(abs(err) < 2*ball(sum(ws[:-1], Q(0))),
                   'direct_original_head_vs_complete_finite_wilton')
                ck(sum(ws[:-1], Q(0)) < 4, 'finite_total_weight_bound')
                odd = sum((ws[j] for j in range(1, J+1, 2)), Q(0))
                ck(odd <= 1, 'positive_log_mass_at_most_initial_weight')
                even = sum((ws[j] for j in range(2, J+1, 2)), Q(0))
                ck(even < x and ball(even) < alpha,
                   'finite_even_mass_below_phase_and_golden_capacity')
                if J >= 2:
                    u = xs[2]
                    suffix = sum((ws[j]/ws[2] for j in range(4, J+1, 2)), Q(0))
                    denom = aa[0]*(aa[1]+u)+1
                    ck(even == (1+suffix)/denom and denom >= 2+u,
                       'exact_two_stage_golden_capacity_recurrence')
                for q0, qp0 in ((1, 0), (1, 1), (7, 3)):
                    ck(ball(even/(q0+qp0*x)) < alpha/(q0+qp0*alpha),
                       'finite_correlated_capacity_with_positive_denominators')
                ck(ball(head(x, n)+seam) < arb(n).log()+8,
                   'finite_head_log_cutoff_consumer')
                # Delta is a real number here, represented exactly. The actual
                # ceil cutoff obeys N<=1/Delta throughout 0<Delta<=1/2.
                delta = Q(1, 2*n)
                ck((1/(2*delta)).__ceil__() == n and n <= 1/delta,
                   'literal_actual_gap_cutoff_control')
                delta = Q(1, 2*n+1)
                ck((1/(2*delta)).__ceil__() <= 1/delta and delta <= Q(1, 2),
                   'nonintegral_ceiling_actual_gap_control')
    x, n = Q(1, 10**9), 7
    ck(-ball(x).log() > arb(n).log(), 'unsaturated_geometric_log_is_invalid_control')
    ck(orbit(x, n)[-1][0].contains(arb(n).log()),
       'saturation_repairs_geometric_log_control')
    sharpness = []
    for depth in (2, 4, 8, 16, 32):
        x = Q(1, 2)
        for _ in range(depth):
            x = 1/(1+x)
        xs, ns, ws, aa, ell = orbit(x, x.denominator)
        mass = sum((ws[j] for j in range(1, len(xs), 2)), Q(0))
        ck(all(aa[j-1] == 1 for j in range(1, len(xs), 2)),
           'sharp_capacity_family_has_no_digit_surplus')
        ck(mass == 1-ws[len(xs)] if len(xs) % 2 == 0 else mass == 1-ws[len(xs)-1],
           'sharp_capacity_family_exact_terminal_deficit')
        sharpness.append([depth, str(mass)])
    ck(Q(sharpness[-1][1]) > Q(999999, 1000000),
       'universal_parity_capacity_cannot_be_reduced_by_fixed_factor')
    return sharpness


def physical():
    ctx.prec = 22000
    paths = [ROOT/'r519/input.json', ROOT/'r519/anchor_exclusion.json',
             ROOT/'r558/joint_supplier.json', ROOT/'r560/finite_wilton.json',
             ROOT/'r563/denominator_discrepancy.json']
    inp, geo, inherited, old, refined = map(read, paths)
    ph = refined['physical']
    ck(ph['both_original_root_equations_and_actual_gap_cutoff_preserved'],
       'same_original_equations_and_cutoff')
    ck(ph['inputs_sha256']['r519/input.json'] == sha(paths[0]),
       'same_original_input_and_physical_error_allocations')
    for rel, digest in ph['inputs_sha256'].items():
        ck(sha(ROOT/rel) == digest, 'all_r563_physical_source_fingerprints_current')
    for rel, digest in old['original_band']['input_sha256'].items():
        ck(sha(ROOT/rel) == digest, 'all_r560_transfer_fingerprints_current')
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, qp = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    ck(pv*qc-pn*rc == 1 and pp*q-p*qp == -1,
       'exact_original_physical_chart_determinants')

    def coordinate(s):
        z = (1+s)/(2+s)
        t = (p+pp*z)/(q+qp*z)
        return integer+(pn+pv*t)/(qc+rc*t)

    star = coordinate(Q(253213163, 1337468359))
    R = Q(1, 2*star.denominator**2)
    lo, hi = ph['conditional_all_original_root_offsets_R']
    offsets = [Q(str(arb(lo).lower().fmpq())), Q(str(arb(hi).upper().fmpq()))]
    points = [star+t*R for t in offsets]
    ck(6 < offsets[0] < offsets[1] < 14, 'retained_original_supplier_window')
    x0 = [t-integer for t in points]
    ck(all(0 < t < 1 for t in x0), 'unchanged_original_integer_parts')
    states, weights, digits = x0[:], [Q(1), Q(1)], []
    prefix, W = arb(0), Q(0)
    cp0, cp1, cq0, cq1 = 1, 0, 0, 1
    weight_min = Q(1)
    for j in range(2767):
        aa = [floor(1/t) for t in states]
        ck(aa[0] == aa[1], 'exact_common_branch_before_tail')
        wl, wh = min(weights), max(weights)
        xl, xh = min(states), max(states)
        term = ball(Q(wh))*ball(xl).log()
        term = term.union(ball(Q(wl))*ball(xh).log())
        prefix += (-1)**j*term
        W += wh
        weights = [w*t for w, t in zip(weights, states)]
        for endpoint, weight in zip(x0, weights):
            ck(weight == abs(cq1*endpoint-cp1), 'exact_affine_correlated_transfer_weight')
        a = aa[0]
        cp0, cp1 = cp1, a*cp1+cp0
        cq0, cq1 = cq1, a*cq1+cq0
        states = [1/t-a for t in states]
        ck(all(0 < t < 1 for t in states), 'positive_common_original_tail')
        weight_min = min(weight_min, *weights)
        digits.append(a)
    ck(digits == old['original_band']['digits']+[34, 17],
       'exact_same_2767_digit_cylinder')
    s = len(digits)
    ws = weights[:]
    tails = states[:]
    ck(-ball(min(tails)).log() < 5, 'original_stage2767_log_is_bounded')
    # The stage s logarithm is processed on the whole cylinder without
    # selecting a common floor(1/x_s). Its correction requires only N_s*x_s>=1.
    wl, wh = min(weights), max(weights)
    xl, xh = min(states), max(states)
    extended_term = (-ball(wh)*ball(xl).log()).union(-ball(wl)*ball(xh).log())
    extended_prefix = prefix+extended_term
    W += wh
    nextweights = [w*t for w, t in zip(weights, states)]
    for endpoint, w in zip(x0, nextweights):
        ck(w == abs(cq1*endpoint-cp1), 'exact_stage2768_weight_without_branch_choice')
    weight_min = min(weight_min, *nextweights)
    # The inherited actual gap lower bound on log(1/Delta) guarantees the
    # symbolic transported cutoffs through stage s+1 are positive.
    inherited_loggap = arb(166*10**4053)
    ck(inherited_loggap-arb(2).log()+ball(weight_min).log() > arb(s+3).log(),
       'actual_cutoff_cannot_saturate_in_processed_prefix')
    Y = arb(inherited['physical']['fresh_Y_ball_absolute_precision_retained'])
    bmax = max(nextweights)
    debit = 2*ball(W)+8*ball(bmax)
    numerator = Y-arb(61)/4-extended_prefix.upper()-debit.upper()
    threshold = numerator/ball(bmax)
    alpha = (arb(5).sqrt()-1)/2
    ck(ball(min(tails)) < alpha < ball(max(tails)),
       'golden_tail_inside_same_original_band')
    sharp_capacity = alpha/(ball(cq1)+ball(cq0)*alpha)
    for v, w in zip(tails, ws):
        ck(w == 1/(cq1+cq0*v), 'exact_full_prefix_denominator_weight_relation')
    ck(0 < sharp_capacity < ball(bmax),
       'golden_cap_improves_correlated_affine_endpoint_capacity')
    sharp_threshold = numerator/sharp_capacity
    cutoff_threshold = sharp_threshold-sharp_capacity.log()
    ck(threshold > 0 and bmax > 0, 'strict_positive_remaining_log_threshold')
    ck(-sharp_capacity.log() > 0,
       'nested_cutoff_adds_positive_boundary_logarithm')
    # This is an outward rational lower bound, not the enormous exp(threshold).
    simple = arb('8.73e4056')
    ck(sharp_threshold > simple, 'conservative_actual_gap_exponent')
    ck(sharp_threshold > inherited_loggap, 'strictly_stronger_original_gap_necessity')
    gain = sharp_threshold/arb('1.43e4055')
    return {
        'inputs_sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
        'conditional_original_offset_band_R': [str(t) for t in offsets],
        'physical_center_denominator_bits': star.denominator.bit_length(),
        'common_digits': len(digits), 'last_two_common_digits': digits[-2:],
        'stage2767_phases': [outer(ball(t)) for t in sorted(tails)],
        'stage2767_weights': [outer(ball(t)) for t in sorted(ws)],
        'stage2768_correlated_weights': [outer(ball(t)) for t in sorted(nextweights)],
        'stage2768_capacity_exact_upper': str(bmax),
        'full_prefix_denominators': [str(cq1), str(cq0)],
        'golden_correlated_parity_capacity': outer(sharp_capacity),
        'prefix_through_stage2766': outer(prefix),
        'prefix_through_stage2767': outer(extended_prefix),
        'complete_prefix_and_tail_error_debit': outer(debit),
        'affine_only_required_later_odd_log_lower': outer(threshold),
        'required_later_odd_charged_log_lower': outer(sharp_threshold),
        'required_original_log_inverse_gap_lower': outer(cutoff_threshold),
        'additional_nested_cutoff_log_gain': outer(-sharp_capacity.log()),
        'required_later_odd_charged_log_log10_lower': outer(sharp_threshold.log()/arb(10).log()),
        'improvement_over_r563_conservative_log_threshold': outer(gain),
        'simple_original_gap_exponent_lower': '8.73e4056',
        'eligible_global_odd_stage_lower': 2769,
        'physical_suppliers_inherited_uncompiled': True,
        'root_uniqueness': False, 'root_pair_excluded': False,
        'no_original_endpoint_replaced_by_rational_center': True,
        'finite_saturation_and_rational_seams_retained': True,
        'new_quadrature_executed': False, 'new_Lean_acceptance': False,
    }


def main():
    sharpness = finite_controls()
    p = physical()
    result = {'scope': 'Exact finite controls and conditional original-pair gap bound; no Lean acceptance',
              'source_sha256': sha(Path(__file__)), 'assertions': dict(COUNTS),
              'total_assertions': sum(COUNTS.values()), 'sharpness_controls': sharpness,
              'physical': p}
    (HERE/'parity_cutoff.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'physical'}, indent=2))
    print(json.dumps({k: v for k, v in p.items() if k not in
        ('conditional_original_offset_band_R', 'stage2768_capacity_exact_upper',
         'full_prefix_denominators')}, indent=2))


if __name__ == '__main__':
    main()
