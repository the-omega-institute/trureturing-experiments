"""Exact controls for complete moving-cutoff descendant averages.

Requires Python >=3.12 and python-flint (python -m pip install python-flint).
Finite supporting controls, not physical-root or Lean verification.
"""
from collections import Counter
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path
import argparse
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def outer(x):
    return [x.lower().str(55), x.upper().str(55)]


def continuant(digits):
    pp, p, qp, q = 1, 0, 0, 1
    for digit in digits:
        pp, p, qp, q = p, digit*p+pp, q, digit*q+qp
    return pp, p, qp, q


def point(v, row):
    pp, p, qp, q = row
    return 2+Q(p, q) if v is None else 2+(p*v+pp)/(q*v+qp)


def actual_cutoff(t, N, j):
    x, n = t-floor(t), N
    for _ in range(j):
        ck(x > 0 and n > 0, 'actual_prefix_reached')
        n, x = floor(n*x), 1/x-floor(1/x)
    return x, n


def mass(V, W, u):
    return (1/(V+u)**2-(Q(0) if W is None else 1/(W+u)**2))/2


def weighted_b(n, lo, hi, u):
    """Exact integral (v+u)^-3 b(nv) dv, partitioned at every seam."""
    if hi <= lo:
        return Q(0)
    cuts = [lo]+[Q(k, n) for k in range(floor(n*lo)+1, ceil(n*hi))]+[hi]
    value = Q(0)
    for a, b in zip(cuts, cuts[1:]):
        h = floor(n*(a+b)/2)
        def primitive(v):
            return -2*n/(v+u)+(n*u+Q(2*h+1, 2))/(v+u)**2
        value += primitive(b)-primitive(a)
    return value


def harmonic(k):
    return sum((Q(1, n) for n in range(1, k+1)), Q(0))


def geometry_controls():
    fixtures = []
    for digits in ([32], [33], [2, 3, 6], [2, 1, 2, 1, 8],
                   [3, 2, 5, 1, 1]):
        row = continuant(digits)
        pp, p, qp, q = row
        u = Q(qp, q)
        ck(pp*q-p*qp == -1 and q >= 32, 'odd_prefix_orientation')
        r = point(None, row)
        for V in (Q(16), Q(52, 3), Q(128)):
            for L in (Q(1, 100), Q(1, 2), Q(2), Q(30), None):
                W = None if L is None else V+L
                y, z = point(V, row), point(W, row)
                delta = z-y
                N = ceil(1/(2*delta))
                B = mass(V, W, u)
                C, R = B/(q**3*delta), 1/((V+u)**3*B)
                xi = 1/V
                ck(Q(1, 2) <= N*delta < Q(1, 2)+delta,
                   'literal_ceiling_preserved')
                ck(delta == (1/(V+u)-(Q(0) if W is None else 1/(W+u)))/q**2,
                   'exact_original_interval_jacobian')
                ck(C == q*((r-y)+(r-z))/2,
                   'complete_descendant_weight_mean')
                ck(C == (1/(V+u)+(Q(0) if W is None else 1/(W+u)))/(2*q),
                   'exact_reciprocal_mean')
                ck(0 < C <= xi/q and delta <= xi/q**2,
                   'same_side_geometric_size')
                c_y = 1/(q*(V+u))
                ck(C*R == c_y**3/delta, 'physical_width_expression_for_R')
                expected = 2/(V+u) if W is None else (
                    1/L+2/(V+u)-1/(V+W+2*u))
                ck(R == expected, 'exact_R_width_decomposition')
                if L is None or L >= 2:
                    ck(R <= Q(5, 8), 'broad_reciprocal_interval_R_bound')
                    ck(8+1+R/4 <= Q(293, 32),
                       'broad_complete_descendant_constant')
                K = max(1, ceil(R/4))
                f = lambda k: harmonic(k)+R/(4*k)
                for k in set((1, max(1, K-1), K+1, K+2)):
                    ck(f(K) <= f(k), 'discrete_optimal_harmonic_split')
                ck(R/(4*K) <= 1 and K <= 1+R/4,
                   'coarse_logarithmic_envelope')
                values = ([V+Q(1, 8), V+Q(1, 2), V+2, V+20, V+N]
                          if W is None else [V+(W-V)*Q(s, 17) for s in range(1, 17)])
                for v in values:
                    t = point(v, row)
                    x, n = actual_cutoff(t, N, len(digits))
                    w = v/(q*(v+u))
                    eta = N*w-n
                    A = Q(N, q)/(v+u)
                    k, m = floor(A), floor(n*x)
                    ck(x == 1/v, 'actual_descendant_coordinate')
                    ck(0 <= eta < 4, 'actual_uniform_defect')
                    ck(n*x == A-eta/v, 'literal_moving_cutoff_identity')
                    ck(0 <= k-m <= 1, 'one_frequency_cutoff_replacement')
                    ck(Q(N, q)/(v+u) <= Q(N, q)/(V+u),
                       'ideal_cutoff_is_monotone')
                    if k != m:
                        ck(A-k < eta/v, 'omitted_frequency_endpoint_debit')
                        ck(w*x/k < (1+4*xi)/N,
                           'sharpened_weighted_cutoff_error')
                    else:
                        ck(k == m, 'zero_cutoff_replacement_error')
                fixtures.append(dict(digits=digits, V=str(V), W=str(W),
                    q=q, N=str(N), C=str(C), R=str(R), K=K))
    return fixtures


def primitive_controls():
    for V in (Q(1, 3), Q(16), Q(113, 7)):
        for u in (Q(1, 32), Q(2, 3), Q(31, 32)):
            for L in (Q(1, 11), Q(1, 3), Q(7, 2)):
                for n in (1, 2, 3, 7, 16, 31):
                    integral = weighted_b(n, V, V+L, u)
                    ck(abs(integral) <= 1/(4*n*(V+u)**3),
                       'exact_monotone_Bernoulli_primitive_bound')
                    ck(abs(integral) <= mass(V, V+L, u),
                       'exact_low_frequency_bound')
    for R in (Q(1, 100), Q(1), Q(4), Q(8), Q(33, 4), Q(100)):
        K = max(1, ceil(R/4))
        for k in range(1, 80):
            ck(harmonic(K)+R/(4*K) <= harmonic(k)+R/(4*k),
               'independent_discrete_split_global_minimum')


def divergence_controls():
    samples = []
    q, u, V = 32, Q(1, 32), Q(17)
    row = continuant([q])
    for power in (1, 2, 3, 5, 8, 32, 128, 512, 4096):
        eps = Q(1, 2**power)
        K = 2**power
        for side in (-1, 1):
            lo, hi = ((V-eps, V) if side < 0 else (V, V+eps))
            y, z = point(lo, row), point(hi, row)
            delta, xi = z-y, 1/lo
            N = ceil(1/(2*delta))
            B = mass(lo, hi, u)
            C, R = B/(q**3*delta), 1/((lo+u)**3*B)
            dcut = (1+4*xi)/N
            ck(xi <= Q(1, 16), 'resonant_fixture_small_phase')
            ck(floor(Q(N, q)/(hi+u)) >= K,
               'complete_resonant_low_frequency_head_active')
            ck(R/(4*K) < 1, 'complete_resonant_high_frequency_tail_bounded')
            if power <= 8:
                low = sum((weighted_b(n, lo, hi, u)/n for n in range(1, K+1)), Q(0))/B
                h = harmonic(K)
                ck((-h <= low <= 2-h) if side > 0 else (h-2 <= low <= h),
                   'exact_signed_resonant_head_average')
            if power >= 32:
                # H_K >= log(K+1) certifies the complete conditional lambda
                # divergence without enumerating a growing descendant sum.
                margin = ball(C)*(arb(K+1).log()-11)-ball(dcut)
                ck(margin > 0, 'certified_two_sided_complete_descendant_divergence')
                ck(ball(dcut/C) < arb('1e-5'), 'vanishing_relative_cutoff_debit')
                samples.append(dict(side='positive_left' if side < 0 else 'negative_right',
                    epsilon_power_of_two=-power,
                    signed_magnitude_lower=outer(margin),
                    q_times_signed_magnitude_lower=outer(q*margin)))
    return samples


def inherited_controls():
    root = HERE.parent
    source = json.loads((root/'r567/averaged_stage.json').read_text())['physical']
    for path, expected in source['inputs_sha256'].items():
        ck(hashlib.sha256((root/path).read_bytes()).hexdigest() == expected,
           'unchanged_original_physical_input_fingerprint')
    qmin = int(source['qmin'])
    broad_multiplier = arb(293)/(32*qmin)+arb(5)/(2*qmin*qmin)
    ck(broad_multiplier < arb('3.909e-1425'),
       'original_broad_interval_exponential_multiplier')
    ck(arb('8.73e4056') > arb(2*qmin).log(),
       'original_threshold_is_kept_logarithmic')
    return dict(inputs_sha256=source['inputs_sha256'], qmin=str(qmin),
                broad_interval_multiplier=outer(broad_multiplier),
                interpretation='multiply by exp(-Tsharp); exponential is never rounded to zero')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE/'descendant_average.json')
    args = parser.parse_args()
    fixtures = geometry_controls()
    primitive_controls()
    divergent = divergence_controls()
    inherited = inherited_controls()
    result = dict(scope='finite controls for written conditional mathematics, not Lean acceptance',
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        assertions=dict(COUNTS), total_assertions=sum(COUNTS.values()),
        geometry_fixtures=fixtures, divergence_fixtures=divergent, physical=inherited)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('scope', 'source_sha256', 'total_assertions')}))


if __name__ == '__main__':
    main()
