"""Independent finite controls for stopped Gauss defects and two-root cusps.

Finite checks support the written proofs. They do not certify original roots,
the inherited source suppliers, or a Lean declaration.
"""
from collections import Counter
from fractions import Fraction as Q
from math import ceil, floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 256
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


def ball(value):
    value = Q(value)
    return arb(value.numerator) / value.denominator


def outer(value):
    return [value.lower().str(60), value.upper().str(60)]


def frac(value):
    return value - floor(value)


def continued_fraction_controls():
    saturated_count = 0
    largest_defect = Q(0)
    # 100/701=[0;7,100] supplies an odd saturated stage with q=7,
    # and 301/702=[0;2,3,100] supplies its even-stage analogue.
    for denominator in list(range(2, 81)) + [701, 702]:
        for numerator in range(1, denominator):
            if gcd(numerator, denominator) != 1:
                continue
            original = Q(numerator, denominator)
            for cutoff in (1, 2, 7, 31, 257, 8191):
                x, n, w, j = original, cutoff, Q(1), 0
                q, qprev = 1, 0
                etas, factors, errors = [Q(0)], [], []
                while x and n:
                    eta = cutoff*w-n
                    largest_defect = max(largest_defect, eta)
                    ck(0 <= eta < 4, 'uniform_cutoff_defect_strict_four')
                    ck(eta == etas[-1], 'defect_recursion_reconstruction')
                    ck(w == 1/(q+qprev*x), 'exact_convergent_weight')
                    ck(q >= max(j, 1), 'denominator_dominates_stage_index')
                    a, m = floor(1/x), floor(n*x)
                    nx = frac(1/x)
                    remainder = frac(n*x)
                    next_eta = x*eta+remainder
                    ck(next_eta == cutoff*w*x-m,
                       'one_step_cutoff_defect_exact')
                    ck(x*nx < Q(1, 2), 'adjacent_gauss_product_strict_half')
                    if not m and x <= Q(1, 16) and q >= 5:
                        # Any Delta with this literal ceiling cutoff satisfies
                        # Delta >= 1/(2N); test two actual cutoff positions.
                        h = x*w/q
                        for delta in (Q(1, 2*cutoff), Q(1, 2*cutoff-1)):
                            ck(ceil(1/(2*delta)) == cutoff,
                               'literal_original_gap_cutoff')
                            ck(h/delta < 2*(1+4*x)/q,
                               'saturated_center_offset_bound')
                            ck(h < delta/2,
                               'saturated_center_before_gap_midpoint')
                            saturated_count += 1
                    factors.append(x)
                    errors.append(remainder)
                    etas.append(next_eta)
                    # Explicitly recover each suffix term; do not assume the
                    # claimed defect bound to reconstruct the recurrence.
                    suffix, reconstructed = Q(1), Q(0)
                    for k in range(len(errors)-1, -1, -1):
                        reconstructed += errors[k]*suffix
                        length = len(errors)-1-k
                        ck(suffix <= Q(1, 2**(length//2)),
                           'reverse_suffix_product_geometric_majorant')
                        suffix *= factors[k]
                    ck(reconstructed == next_eta,
                       'exact_reverse_suffix_defect_sum')
                    w, n, x = w*x, m, nx
                    q, qprev = a*q+qprev, q
                    j += 1
    ck(saturated_count > 0, 'nonempty_saturated_geometry_controls')
    return saturated_count, str(largest_defect)


def crossing_entropy_controls():
    c = (2*arb.pi()).log()-arb.const_euler()-1
    ck(c > 0 and c < 1, 'source_cusp_constant_range')
    ck(c+1 < arb(4).log(), 'half_domain_entropy_margin')
    ck(30*arb(-34).exp() < 1, 'strict_y_minus_seventeen_barrier')
    sampled = 0
    for d in range(2, 40):
        for a in range(1, d):
            tau = Q(a, 2*d)
            for b in range(1, 17):
                lam = Q(b, 34)  # t<s, including positions near midpoint.
                t, s = tau*lam, tau*(1-lam)
                tb, sb, ub = ball(t), ball(s), ball(tau)
                gt = tb*(-tb.log()-c)
                gs = sb*(-sb.log()-c)
                ck(gt < gs, 'same_total_crossing_entropy_sign')
                ck(-ball(t*s).log()-2*(c+1) > 0,
                   'fixed_total_entropy_derivative_positive')
                # Preserve both source-side quadratic error contributions.
                ck((t*t+s*s)/tau <= tau,
                   'complete_two_endpoint_quadratic_allowance')
                # Opposite-side (right-half) case is not silently excluded.
                tp, sp = sb, tb
                positive = (tp*(-tp.log()-c)-sp*(-sp.log()-c))/ub
                upper = (1-2*ball(lam))*(-ub.log()-c)
                ck(positive > 0 and positive <= upper,
                   'right_half_entropy_upper_bound')
                sampled += 1
    return c, sampled


def signed_source_algebra_controls(c):
    # Exact positive h,k and arbitrary signed drift. Arb checks the two
    # original equations' algebra with the same intercept and both signs.
    for q in (2, 5, 11, 97):
        for tau in (Q(1, 5), Q(1, 3), Q(1, 2)):
            for lam in (Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4)):
                t, s = tau*lam, tau*(1-lam)
                h, k = t/(q*q), s/(q*q)
                hb, kb, tb, sb = map(ball, (h, k, t, s))
                drift = ball(Q(17, 11))
                left = -hb*(-hb.log())/q-drift*hb+(c+2*arb(q).log())*hb/q
                right = -kb*(-kb.log())/q+drift*kb+(c+2*arb(q).log())*kb/q
                direct = (right-left)/(hb+kb)-drift
                normalized = (tb*(-tb.log()-c)-sb*(-sb.log()-c))/(q*ball(tau))
                ck((direct-normalized).contains(0),
                   'two_cusp_sides_denominator_logs_cancel')
                # The actual source error is kept at both endpoints.
                direct_error = 30*q*q*(h*h+k*k)/(h+k)
                normalized_error = 30*(t*t+s*s)/tau
                ck(direct_error == normalized_error,
                   'source_error_keeps_original_units')


def main():
    saturation, largest = continued_fraction_controls()
    c, entropy = crossing_entropy_controls()
    signed_source_algebra_controls(c)
    output = {
        'scope': 'independent finite controls; no Lean or original-root certificate',
        'python': sys.version.split()[0],
        'arb_precision_bits': ctx.prec,
        'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'assertions': sum(COUNTS.values()),
        'counts': dict(COUNTS),
        'saturated_offset_cases': saturation,
        'largest_sampled_defect': largest,
        'entropy_cases': entropy,
        'C_enclosure': outer(c),
        'conditional_conclusions': [
            'eta_j=N*w_j-N_j is strictly below four',
            'saturated xi<=1/16 and q>=5 imply r-y<Delta/2',
            'two-root crossing with tau=q^2*Delta<=1/2 and r-y<=Delta/2 forces Y<=log(q)+16+30*tau',
            'with original two-root suppliers, Delta<exp(-L), L>2*Y, exp(-L)<=1/16, q>=5, saturation and log(N_j)>L imply log(q)>Y-17',
        ],
        'limitations': [
            'original physical reconstruction and slope suppliers are inherited',
            'no original-root pair exclusion or residual acquisition',
            'large denominator alternative remains',
        ],
    }
    target = HERE/'crossing_cutoff_check.json'
    target.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'assertions': output['assertions'], 'result': str(target)}))


if __name__ == '__main__':
    main()
