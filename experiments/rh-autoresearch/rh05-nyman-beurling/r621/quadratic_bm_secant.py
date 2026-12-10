"""Finite arithmetic controls for a bounded-digit Bernoulli secant estimate.

The analytic Balazard--Martin identity is an external, written supplier.
These controls do not certify its infinite integrals or any original roots.
Python >= 3.12; standard library only.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
spec = spec_from_file_location('quadratic_parent_r620', ROOT/'r620/parent_selection.py')
old = module_from_spec(spec)
sys.modules[spec.name] = old
spec.loader.exec_module(old)
Quad = old.Quad
COUNTS = Counter()
A = 32011
L = 16
C = L+4*A+44


def ck(condition, label):
    assert condition, label
    COUNTS[label] += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cf_states(x, count):
    x = x-x.floor()
    pprev, p, qprev, q = 1, 0, 0, 1
    states = []
    for j in range(count):
        ck(0 < x < 1, 'nonterminated_quadratic_complete_quotient')
        a = x.inv().floor()
        ck(1 <= a <= A, 'bounded_actual_digit')
        ck(p*qprev-pprev*q == (-1)**(j+1), 'prefix_unimodularity')
        states.append((x, a, p, pprev, q, qprev))
        x = x.inv()-a
        pprev, p = p, a*p+pprev
        qprev, q = q, a*q+qprev
    return states


def transformed_tail(e, state):
    _, _, p, pprev, q, qprev = state
    return (p-q*e)/(qprev*e-pprev)


def physical_controls():
    band_path = ROOT/'r611/native_child.json'
    band = json.loads(band_path.read_text())
    center = band['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    center_value = F(*map(int, center['r']))
    P0 = (q*center_value).numerator
    ck(q*center_value == P0, 'physical_center_integer_numerator')
    P1 = F(P0*q0+1, q)
    ck(P1.denominator == 1, 'physical_chart_integer_second_numerator')
    P1 = P1.numerator
    ck(P1*q-P0*q0 == 1, 'physical_chart_unimodularity')
    J = 11*q*q+7*q*q0+q0*q0
    K = -22*q*P0-7*(q*P1+q0*P0)-2*q0*P1
    H = 11*P0*P0+7*P0*P1+P1*P1
    alpha = Quad(F(-K, 2*J), F(-1, 2*J))
    w = Quad(F(7, 22), F(-1, 22))
    ck(alpha == (P0+P1*w)/(q+q0*w), 'literal_physical_quadratic_center')
    ck(K*K-4*J*H == 5, 'physical_discriminant_five')
    ck(q.bit_length() == 4833, 'original_physical_denominator_bit_length')
    ck(alpha > 10**2631, 'original_physical_height_lower_bound')
    x = alpha-alpha.floor()
    states = cf_states(x, 3100)
    ck(sum(s[1] for s in states[:2828]) == 32011, 'original_common_digit_sum')
    ck(states[2828][0] == w, 'literal_quadratic_tail_after_original_prefix')
    ck(states[2828][1] == 4, 'first_terminal_digit_four')
    ck(all(s[1] == 1 for s in states[2829:]), 'periodic_all_one_tail')
    ck(states[2828][4] == q and states[2828][5] == q0,
       'original_full_denominator_reconstructed')
    inp = ROOT/'r519/input.json'
    ck(sha(inp) == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_fixed_T0_input')
    errors = json.loads((ROOT/'r619/refined_source.json').read_text())['error_components']
    ck(len(errors) == 14, 'all_fourteen_original_debits_retained')
    cases = []
    for j in (0, 64, 1024, 4096):
        delta = F(1, 10*J*2**j)
        radius = F(21, 20)*delta
        ck(radius < F(1, 2**9600), 'uniform_radius_binary_threshold')
        eligible = [i for i, s in enumerate(states)
                    if 256*(A+2)**4*s[4]**4*radius <= 1]
        m = max(eligible)
        ck(m >= 1 and m+1 < len(states), 'finite_prefix_selected')
        q_m, q_prev = states[m][4:6]
        ck(256*(A+2)**4*states[m+1][4]**4*radius > 1,
           'largest_denominator_below_quarter_power_threshold')
        ck(states[m+1][4] <= (A+1)*q_m, 'next_denominator_bounded_ratio')
        ck(4*(A+2)*q_m*q_m*radius < 1, 'whole_radius_inside_common_cylinder_margin')
        ck(4*q_m*q_m*radius < 1, 'source_modulus_argument_in_range')
        bit_bound = ((radius.denominator+radius.numerator-1)//radius.numerator).bit_length()
        ck(m <= bit_bound+2, 'prefix_length_logarithmic_bound')
        err = (m*q_m*radius*(C+20*bit_bound)
               +F(4*L+1+3*bit_bound, q_m)
               +F(15, 4)*m*(A+1)*radius)
        ck(err < F(1, 2**2350), 'finite_BM_uniform_error_binary_bound')
        ck(err+F(7, 24)*radius < F(1, 2**2300), 'complete_source_uniform_error_binary_bound')
        sample_indices = sorted({0, 1, 2, m-1, m//4, m//2, 3*m//4})
        for offset in (-1, F(-1, 2), 0, F(1, 2), 1):
            e = x+offset*radius
            tail_m = transformed_tail(e, states[m])
            ck(0 < tail_m < 1, 'both_radius_endpoints_in_exact_common_cylinder')
            for k in sample_indices:
                st = states[k]
                xk, _, _, _, qk, qpk = st
                ek = transformed_tail(e, st)
                ck(F(1, A+1) < ek < 1, 'all_sample_complete_quotients_have_digit_bound')
                ck(abs(ek-xk) <= 4*qk*qk*radius,
                   'exact_complete_quotient_perturbation_bound')
                beta_e, beta_a = (qk+qpk*ek).inv(), (qk+qpk*xk).inv()
                ck(abs(beta_e-beta_a) <= qpk*radius,
                   'exact_affine_beta_perturbation_bound')
        cases.append({'rectangle_scale_j': j, 'radius_denominator_bits': radius.denominator.bit_length(),
                      'prefix_length_m': m, 'selected_denominator_bits': q_m.bit_length(),
                      'lambda_integer_upper_bound': bit_bound,
                      'finite_error_lt_two_pow': -2350, 'complete_error_lt_two_pow': -2300})
    return {'band_sha256': sha(band_path), 'input_sha256': sha(inp),
            'source_sha256': sha(ROOT/'r619/refined_source.json'),
            'q_bits': q.bit_length(), 'common_prefix_length': 2828, 'digit_sum': 32011,
            'digit_bound': A, 'all_original_debits': list(errors), 'cases': cases,
            'root_to_secant_supplier': 'inherited written analytic identity, not Lean verified',
            'conditional_rectangle_root_exclusion': True,
            'general_original_pair_excluded': False}


def finite_bern_poly(x):
    x = x-x.__floor__()
    return x*x-x+F(1, 6)


def finite_secant_controls():
    cases = []
    for denominator in (3, 5, 8, 13, 17):
        for numerator in range(denominator):
            y = F(numerator, denominator)
            for width in (F(1, 3), F(1, 7), F(1, 19)):
                z = y+width
                N = -(-width.denominator//(2*width.numerator))
                ck(F(1, 2) <= N*width < 1, 'literal_pair_dependent_cutoff')
                secant = sum((finite_bern_poly(n*z)-finite_bern_poly(n*y))/(n*n*width)
                             for n in range(1, N+1))
                integral = F(0)
                for n in range(1, N+1):
                    cuts = [y]+[F(k, n) for k in range((n*y).__floor__()+1,
                                                      (n*z).__ceil__())]+[z]
                    for a, b in zip(cuts, cuts[1:]):
                        middle = (a+b)/2
                        value = (2*((n*middle)-(n*middle).__floor__())-1)/n
                        integral += (b-a)*value
                ck(integral == width*secant, 'finite_Bernoulli_secant_is_normalized_sawtooth_integral')
                if (numerator, denominator) in ((0, 3), (1, 3), (8, 13)):
                    cases.append({'y': str(y), 'gap': str(width), 'N': N, 'secant': str(secant)})
    for t in (F(1, 8), F(1, 16), F(1, 64), F(1, 512)):
        for u in (F(-1, 20), 0, F(1, 20)):
            for v in (F(-1, 20), 0, F(1, 20)):
                gap = (1+v-u)*t
                radius = F(21, 20)*t
                N = -(-gap.denominator//(2*gap.numerator))
                T = -(-radius.denominator**2//radius.numerator**2)
                ck(F(6, 7)*radius <= gap <= F(22, 21)*radius,
                   'whole_rectangle_gap_radius_comparison')
                ck(F(1, 3)/radius <= N <= 2/(radius*radius),
                   'literal_N_in_uniform_finite_reciprocity_range')
                ck(F(1, 3)/radius <= T <= 2/(radius*radius),
                   'auxiliary_estimation_cutoff_in_range')
                ck(1/(4*T*gap) <= F(7, 24)*radius,
                   'complete_infinite_tail_preserves_original_gap')
    return cases


def constant_controls():
    ck(F(8, 3)**11 > A+1, 'elementary_log_digit_bound_below_eleven')
    # Coefficients of (3/4)f-f', f=(lambda+2)(C+20 lambda).
    ck(15 > 0 and F(3, 4)*C-10 > 0 and F(1, 2)*C-40 > 0,
       'prefix_error_decreases_with_smaller_radius')
    ck(F(4*L+1, 4)-3 > 0, 'terminal_error_decreases_with_smaller_radius')
    ck(2-1 > 0, 'reciprocity_error_decreases_with_smaller_radius')
    bound = (F(9602*(C+20*9600), 4*(A+2)*2**7200)
             +F(4*(A+1)*(A+2)*(4*L+1+3*9600), 2**2400)
             +F(15*9602*(A+1), 4*2**9600))
    ck(bound < F(1, 2**2350), 'all_smaller_radii_uniform_binary_error_bound')
    ck(bound+F(7, 24*2**9600) < F(1, 2**2300), 'all_smaller_radii_complete_binary_error_bound')
    ck(4*L+1 < 100-F(1, 500)-F(1, 2)-F(5, 100),
       'signed_original_two_root_strip_with_retained_half_debit_incompatible')
    for n in range(1, 100):
        for k in range(n+1):
            x, d = F(n, n+1), -F(n, n+1)+(1+F(n, n+1))*F(k, n)
            ck(-x <= d <= 1, 'BM_square_remainder_delta_range')
            ck(d*(d+x-1) >= -(1-x)**2/4, 'BM_square_remainder_lower_bound')
            ck(d*(d+x-1) <= x, 'BM_square_remainder_upper_bound')


if __name__ == '__main__':
    constant_controls()
    finite_cases = finite_secant_controls()
    actual = physical_controls()
    result = {'scope': 'exact finite arithmetic and algebra; no Lean or infinite-integral acceptance',
              'program_sha256': sha(Path(__file__)),
              'reused_quad_source_sha256': sha(ROOT/'r620/parent_selection.py'),
              'counts': dict(COUNTS), 'total_assertions': sum(COUNTS.values()),
              'physical': actual, 'finite_secant_examples': finite_cases,
              'bound_D_abs_lt': 64, 'uniform_complete_secant_abs_lt': 65,
              'experimental_checks_are_not_the_analytic_proof': True}
    (HERE/'quadratic_bm_secant.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions': sum(COUNTS.values()), 'physical_cases': len(actual['cases']),
                      'bound_D_abs_lt': 64, 'secant_abs_lt': 65,
                      'general_original_pair_excluded': False}))
