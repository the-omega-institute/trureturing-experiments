"""Finite right-convention Wilton reciprocity and original-band CF transport.

Exact rational identities and directed scalar checks support the written proof.
No point tested here is asserted to be an original root. Requires Python>=3.12
and python-flint. Original-band containment remains conditional on r558's
analytic suppliers and retains their complete input error allocations.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import ceil, floor
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(45), x.upper().str(45)]


def frac(x):
    return x-floor(x)


@cache
def harmonic(n):
    return sum((Q(1, j) for j in range(1, n+1)), Q(0))


def dhead(x, n):
    return sum(((2*frac(j*x)-1)/j for j in range(1, n+1)), Q(0))


def seams(x, n):
    return harmonic(n//x.denominator)/x.denominator


def dsym(x, n):
    return dhead(x, n)+seams(x, n)


def eps(z):
    # The symmetric convention at a seam enters through H_floor(z), not H_ceil-1.
    return ball(harmonic(floor(z)))-ball(z).log()-arb.const_euler()+ball(frac(z)-Q(1, 2))/ball(z)


def core(x, n):
    m = floor(n*x)
    assert m >= 1
    return (ball(2*n*x-(2*m+1)*harmonic(n))
            +2*arb(m+1).lgamma()-2*m*ball(x).log()+2*m*arb.const_euler()
            +2*sum((eps(Q(k)/x) for k in range(1, m+1)), arb(0)))


def fixtures():
    for q in range(2, 26):
        for p in range(1, q):
            x = Q(p, q)
            for n in (1, 2, 3, 7, 19, 53):
                m = floor(n*x)
                lattice = 2*n*x-(2*m+1)*harmonic(n)+2*sum(
                    (harmonic(ceil(Q(k)/x)-1) for k in range(1, m+1)), Q(0))
                ck(lattice == dhead(x, n), 'exact_ceiling_lattice')
                reciprocal_seams = sum((Q(1, k) for k in range(1, m+1)
                    if (Q(k)/x).denominator == 1), Q(0))
                ck(seams(x, n) == x*reciprocal_seams, 'exact_seam_cancellation')
                if m:
                    a = core(x, n)
                    ck((a-ball(dhead(x, n)+x*dhead(1/x, m)+2*x*reciprocal_seams)).contains(0),
                       'directed_finite_reciprocity')
                    ck(abs(a-ball(x).log()) < 2, 'directed_uniform_core_error')
                else:
                    ck(dhead(x, n) == 2*n*x-harmonic(n), 'exact_terminal_head')
            n = 53
            state, size, weight = x, n, Q(1)
            logs, weights, oddweights = arb(0), Q(0), Q(0)
            j = 0
            while size and state:
                m = floor(size*state)
                ell = -ball(state).log() if m else arb(size).log()
                logs += (-1)**j*ball(weight)*ell
                weights += weight
                if j % 2:
                    oddweights += weight
                a = core(state, size) if m else ball(dhead(state, size))+arb(size).log()
                residual = a-ball(state).log() if m else a
                ck(abs(residual) < 2, 'directed_iteration_local_error')
                if not m:
                    break
                next_state = frac(1/state)
                ck(state*next_state < Q(1, 2), 'exact_two_step_contraction')
                weight *= state
                state, size = next_state, m
                j += 1
            ck(weights < 4, 'exact_total_weight')
            ck(oddweights < 2*x, 'exact_odd_weight')
            ck(abs(ball(dhead(x, n)+seams(x, n))+logs) < 8,
               'directed_complete_finite_wilton_error')
    for k in range(1, 60):
        for j in range(13):
            z = Q(k)+Q(j, 13)
            ck(abs(eps(z)) <= ball(Q(1, 8)/z**2), 'directed_centered_bernoulli_tail')
    for a in range(1, 100):
        x, n = Q(a, 2*a+1), 2*a+1
        ck(dhead(x, n) == harmonic(a)/2-1, 'exact_large_odd_digit_obstruction')


def original_band():
    def read(path):
        return json.loads(path.read_text())
    inp = read(ROOT/'r519'/'input.json')
    geo = read(ROOT/'r519'/'anchor_exclusion.json')
    inherited = read(ROOT/'r558'/'joint_supplier.json')['physical']
    ck(arb(inherited['remaining_root_offset_in_cusp_radii'][0]) > 6
       and arb(inherited['remaining_root_offset_in_cusp_radii'][1]) < 14,
       'conservative_inherited_conditional_root_band')
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, r = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    ck(pv*qc-pn*rc == 1 and pp*q-p*r == -1, 'exact_original_chart_determinants')

    def coordinate(s):
        z = (1+s)/(2+s)
        t = (p+pp*z)/(q+r*z)
        return integer+(pn+pv*t)/(qc+rc*t)

    star = coordinate(Q(253213163, 1337468359))
    radius = Q(1, 2*star.denominator**2)
    endpoints = [star+6*radius, star+14*radius]
    ck(floor(endpoints[0]) == floor(endpoints[1]), 'same_original_integer_phase')
    x0 = [frac(t) for t in endpoints]
    states, weights = x0[:], [Q(1), Q(1)]
    prefix, wbound = arb(0), Q(0)
    digits = []
    cp0, cp1, cq0, cq1 = 1, 0, 0, 1
    min_log_weight = arb(0)
    while min(states) > 0:
        aa = [floor(1/t) for t in states]
        if aa[0] != aa[1]:
            break
        ws, ts = sorted(weights), sorted(states)
        # The logarithm is nonpositive, so endpoint products enclose the full
        # (correlated) interval without asserting endpoint monotonicity.
        low = (ball(ws[1])*ball(ts[0]).log()).lower()
        high = (ball(ws[0])*ball(ts[1]).log()).upper()
        ck(low <= high, 'directed_full_prefix_term_order')
        term = arb((low+high)/2, ((high-low)/2).upper())
        prefix += (-1)**len(digits)*term
        wbound += ws[1]
        digits.append(aa[0])
        weights = [w*t for w, t in zip(weights, states)]
        for endpoint, weight in zip(x0, weights):
            ck(weight == abs(cq1*endpoint-cp1), 'exact_affine_transfer_weight')
        cp0, cp1 = cp1, aa[0]*cp1+cp0
        cq0, cq1 = cq1, aa[0]*cq1+cq0
        states = [1/t-aa[0] for t in states]
        ck(all(0 < t < 1 for t in states), 'exact_common_original_cf_branch')
        min_log_weight = min(min_log_weight, ball(min(weights)).log().lower())
    ck(len(digits) > 0, 'nonempty_original_prefix')
    ck(wbound < 4, 'exact_original_prefix_weight_bound')
    bmin, bmax = min(weights), max(weights)
    # N_j >= N*beta_(j-1)-j. The saved actual gap lower bound on log(1/Delta)
    # is vastly larger than the loss needed to keep all these N_j positive.
    loggap = arb(166*10**4053)
    ck(loggap-arb(2).log()+min_log_weight > arb(len(digits)+2).log(),
       'actual_gap_prevents_prefix_cutoff_termination')
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    numerator = Y-arb(61)/4-prefix.upper()-2*ball(wbound)
    ck(numerator > 0, 'positive_original_tail_threshold')
    tail = (numerator/ball(bmax)).lower()
    giant_log_threshold = ((tail-8)/2).lower()
    ck(len(digits) % 2 == 1, 'negative_original_tail_orientation')
    ck(floor(1/max(states)) >= 31, 'all_original_tail_digits_at_least_thirtyone')
    first_log_upper = -ball(min(states)).log().lower()
    sharp_giant_log_threshold = (16*(tail-8-first_log_upper)).lower()
    ck(sharp_giant_log_threshold > 0, 'positive_deeper_even_digit_threshold')
    # This is a lower bound on log(a+1), not an actual giant integer or a
    # root-exclusion certificate. Tail parity specifies which signed mass.
    return {
        'input_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (ROOT/'r519'/'input.json', ROOT/'r519'/'anchor_exclusion.json',
                      ROOT/'r558'/'joint_supplier.json')},
        'common_cf_digits': len(digits), 'digits': digits,
        'tail_sign': (-1)**len(digits),
        'tail_source_phases': [outer(ball(t)) for t in sorted(states)],
        'tail_transfer_log10': [outer(ball(bmin).log()/arb(10).log()),
                                outer(ball(bmax).log()/arb(10).log())],
        'prefix_signed_log_enclosure': outer(prefix),
        'prefix_correction_radius_upper': outer(2*ball(wbound)),
        'required_signed_tail_log10_lower': outer(tail.log()/arb(10).log()),
        'required_log_partial_quotient_log10_lower': outer(giant_log_threshold.log()/arb(10).log()),
        'required_deeper_log_partial_quotient_log10_lower': outer(sharp_giant_log_threshold.log()/arb(10).log()),
        'coarse_localization_excludes_all_giant_digits': False,
        'actual_root_secant_acquired': False,
        'root_uniqueness': False,
        'all_inherited_physical_acquisition_errors_retained': True,
    }


def main():
    fixtures()
    physical = original_band()
    result = {'scope': 'Finite supporting controls and conditional original-band CF transport; no Lean acceptance',
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values()),
              'original_band': physical}
    (HERE/'finite_wilton.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                     'original_band': {k:v for k,v in physical.items() if k != 'digits'}}, indent=2))


if __name__ == '__main__':
    main()
