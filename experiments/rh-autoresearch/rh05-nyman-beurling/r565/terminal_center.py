"""Stopped Gauss cutoffs and original-pair rational crossing constraints.

Exact finite controls and complete rational Bernoulli evaluations support a
written conditional theorem; no Lean acceptance or actual-root uniqueness.
"""
from collections import Counter
from fractions import Fraction as Q
from math import floor, gcd
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(50000)
ctx.prec = 320
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def ck(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(65), x.upper().str(65)]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_text())


spec = importlib.util.spec_from_file_location(
    'source_r561', ROOT/'r561/convergent_root_residual.py')
source = importlib.util.module_from_spec(spec)
spec.loader.exec_module(source)
C = source.C


def gauss_cutoff_controls():
    largest = Q(0)
    saturated = 0
    seeds = [(den, num) for den in range(2, 66) for num in range(1, den)
             if gcd(num, den) == 1]
    for aa in ([7, 100], [2, 3, 4, 100], [2, 3, 4, 1000]):
        pp, p, qp, q = source.convergents(aa)
        seeds.append((q, p))
    for den, num in seeds:
        for N in (1, 2, 7, 31, 257, den*den+1):
            x0 = x = Q(num, den)
            n, w, eta, j = N, Q(1), Q(0), 0
            pp, p, qp, q = 1, 0, 0, 1
            factors = []
            while x and n:
                ck(eta == N*w-n and 0 <= eta < 4,
                   'exact_uniform_cutoff_defect')
                largest = max(largest, eta)
                ck(w == 1/(q+qp*x), 'exact_weight_convergent_denominator')
                r = Q(p, q)
                ck(x0-r == (-1)**j*x*w/q,
                   'exact_full_convergent_center_geometry')
                m = floor(n*x)
                f = n*x-m
                eta_next = x*eta+f
                ck(eta_next == N*w*x-m and 0 <= f < 1,
                   'exact_affine_roundoff_recurrence')
                factors.append(x)
                for k in range(1, len(factors)):
                    ck(factors[k-1]*factors[k] < Q(1, 2),
                       'adjacent_gauss_product_contraction')
                suffix_sum, prod = Q(0), Q(1)
                for k in range(len(factors)):
                    suffix_sum += prod
                    prod *= factors[-1-k]
                ck(eta_next <= suffix_sum < 4,
                   'finite_reverse_product_defect_majorant')
                if not m and j % 2 and q >= 5 and x <= Q(1, 16):
                    for delta in (Q(1, 2*N), Q(2, 4*N-1)):
                        ck((1/(2*delta)).__ceil__() == N,
                           'literal_original_gap_ceiling')
                        h = r-x0
                        ck(0 < h/delta < 2*(1+4*x)/q <= Q(1, 2),
                           'saturated_odd_center_precedes_midpoint')
                        ck(x0 < r < x0+delta,
                           'actual_pair_crosses_same_center')
                        saturated += 1
                a = floor(1/x)
                pp, p, qp, q = p, a*p+pp, q, a*q+qp
                x, n, w, eta, j = 1/x-a, m, w*x, eta_next, j+1
    ck(saturated > 0, 'nonempty_forced_saturation_geometry_controls')
    return {'largest_observed_defect': str(largest),
            'saturated_midpoint_controls': saturated,
            'universal_defect_bound': '4'}


def crossing_controls():
    ck(0 < C < arb(2).log(), 'source_constant_range')
    ck(C+1 < arb(4).log(), 'antisymmetric_cusp_derivative_margin')
    cusp_samples = []
    for den in range(2, 8):
        for p in range(1, den):
            if gcd(p, den) != 1:
                continue
            r = 2+Q(p, den)
            T = source.drift(p, den)
            for tau in (Q(1, 2), Q(1, 8)):
                for theta in (Q(1, 4), Q(1, 2), Q(3, 4)):
                    t, s = tau*theta, tau*(1-theta)
                    h, k = t/(den*den), s/(den*den)
                    y, z, delta = r-h, r+k, h+k
                    def g(v):
                        return ball(v)*(-ball(v).log()-C)
                    model = (g(t)-g(s))/ball(tau)
                    A = (source.phi(z)-source.phi(y))/ball(delta)
                    err = den*(A-T)-model
                    radius = 30*den*ball((t*t+s*s)/tau)
                    ck(abs(err) < radius,
                       'complete_source_two_point_crossing_expansion')
                    ck(abs(A-T-model/den) < 30*ball((t*t+s*s)/tau),
                       'complete_source_crossing_secant_units')
                    ck((t*t+s*s)/tau <= tau,
                       'both_quadratic_source_errors_paid')
                    if theta < Q(1, 2):
                        ck(model < 0, 'left_half_antisymmetric_cusp_sign')
                        ck(A < arb(den).log()+2+30*ball(tau),
                           'complete_source_left_half_secant_upper')
                    elif theta == Q(1, 2):
                        ck(model.contains(0), 'exact_midpoint_cusp_cancellation')
                    else:
                        ck(model > 0, 'right_half_sign_boundary_control')
                    if len(cusp_samples) < 6:
                        cusp_samples.append({'q': den, 'tau': str(tau),
                                             'theta': str(theta),
                                             'actual_secant': outer(A),
                                             'antisymmetric_term': outer(model)})
    # Entire analytic sign lemma on a grid, not a universal proof by sampling.
    for a in range(1, 33):
        tau = Q(a, 64)
        for b in range(1, 33):
            theta = Q(b, 64)
            t, s = tau*theta, tau*(1-theta)
            derivative = -(ball(t)*ball(s)).log()-2*(C+1)
            ck(derivative > 0, 'antisymmetric_derivative_directed_control')
            if b < 32:
                gdiff = ball(t)*(-ball(t).log()-C)-ball(s)*(-ball(s).log()-C)
                ck(gdiff < 0, 'fixed_total_cusp_sign_directed_control')
    # A pointwise monotonicity claim would be false; retain a negative control.
    ck(-ball(Q(1, 2)).log()-C-1 < 0,
       'single_cusp_function_need_not_increase_on_whole_domain')
    # Original right-root center tube: all smooth and cusp radii retained.
    for q in (2, 5, 13, 101):
        for tau in (Q(1, 2), Q(1, 8), Q(1, 64)):
            s = tau*Q(3, 4)
            Y = arb(q).log()+32
            Tupper = arb(q).log()+2
            Fr_upper = ball(s)*(-q*(Y-Tupper)+C+ball(s).log()
                                +q*(14+30*ball(s)))
            ck(Fr_upper < 0, 'signed_original_center_negative_under_crossing_margin')
    return cusp_samples


def physical_controls():
    p564 = ROOT/'r564/parity_cutoff.json'
    # The actual inherited path is carried by the preceding round, not guessed.
    old = load(p564)
    for name, expected in old['physical']['inputs_sha256'].items():
        ck(sha(ROOT/name) == expected, 'unchanged_full_physical_supplier_input')
    matching = [ROOT/key for key in old['physical']['inputs_sha256']
                if key.endswith('r558/common_supplier.json')]
    if not matching:
        matching = [ROOT/key for key in old['physical']['inputs_sha256']
                    if 'r558/' in key]
    ck(len(matching) == 1, 'unique_inherited_absolute_Y_source')
    previous = load(matching[0])
    Y = arb(previous['physical']['fresh_Y_ball_absolute_precision_retained'])
    L = arb(old['physical']['simple_original_gap_exponent_lower'])
    ck(Y > 100 and L > 2*Y+100, 'original_threshold_dominates_twice_fixed_slope')
    ck(L > arb(16).log(), 'forced_saturated_phase_below_one_sixteenth')
    ck(arb(30)*arb(-34).exp() < 1, 'strict_Y_minus_seventeen_denominator_barrier')
    # A coarse numerical certificate for the original symbolic threshold;
    # never subtract 17 from a low-precision enormous ball and claim absolute precision.
    ck(Y-17 > arb('4.57e2631'), 'coarse_original_log_denominator_barrier')
    paths = [p564, matching[0], ROOT/'r561/convergent_root_residual.py']
    return {'inputs_sha256': {str(p.relative_to(ROOT)): sha(p) for p in paths},
            'conditional_saturated_log_denominator_strict_lower': 'Y-17',
            'sharper_symbolic_log_denominator_strict_lower':
                'Y-16-30*exp(2*Y-32-L)',
            'coarse_log_denominator_strict_lower': '4.57e2631',
            'literal_original_gap_cutoff': 'ceil(1/(2*Delta))',
            'fixed_original_T0_preserved': True,
            'all_source_and_smooth_errors_retained': True,
            'new_numerical_quadrature': False,
            'original_root_pair_excluded': False,
            'independent_RH_proof': False,
            'new_Lean_acceptance': False,
            'physical_suppliers_inherited_uncompiled': True}


def main():
    geom = gauss_cutoff_controls()
    samples = crossing_controls()
    phys = physical_controls()
    result = {'scope': 'Finite supporting controls for written original-pair terminal-center theorem',
              'source_sha256': sha(Path(__file__)), 'assertions': dict(COUNTS),
              'total_assertions': sum(COUNTS.values()),
              'cutoff_geometry': geom, 'complete_source_samples': samples,
              'physical': phys}
    (HERE/'terminal_center.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'total_assertions': result['total_assertions'],
                      'cutoff_geometry': geom, 'physical': phys}, indent=2))


if __name__ == '__main__':
    main()
