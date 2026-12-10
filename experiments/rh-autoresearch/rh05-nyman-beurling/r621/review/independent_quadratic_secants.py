#!/usr/bin/env python3
"""Independent finite controls for quadratic-center Bernoulli secants.

The analytic convergence statements are written arguments, not finite tests.
No original roots or Lean acceptance are asserted. Standard library only.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, gcd
from pathlib import Path
import json
import runpy
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
COUNTS = Counter()
Q5 = runpy.run_path(str(ROOT / 'r620/review/independent_parent_selection.py'))['Q5']


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


def qfloor(x):
    if isinstance(x, F):
        return x.numerator // x.denominator
    if isinstance(x, int):
        return x
    lo = min(x.a + 2*x.b, x.a + 3*x.b).__floor__() - 1
    hi = max(x.a + 2*x.b, x.a + 3*x.b).__floor__() + 2
    while hi-lo > 1:
        m = (lo+hi)//2
        if x < m:
            hi = m
        else:
            lo = m
    return lo


def frac(x):
    return x-qfloor(x)


def saw(x):
    return 2*frac(x)-1


def b2(x):
    x = frac(x)
    return x*x-x+F(1, 6)


def harmonic(n):
    return sum((F(1, k) for k in range(1, n+1)), F(0))


def R(x, n):
    return sum((saw(k*x)/k for k in range(1, n+1)), Q5())


def phi(x, n):
    return sum((b2(k*x)/(k*k) for k in range(1, n+1)), Q5())


def convs(x, n):
    p0, p1, q0, q1 = 1, 0, 0, 1
    value = x
    result = []
    for _ in range(n):
        digit = qfloor(1/value)
        p, q = digit*p1+p0, digit*q1+q0
        result.append((digit, p, q))
        value = 1/value-digit
        p0, p1, q0, q1 = p1, p, q1, q
    return result


def grid_controls():
    cases = 0
    for q in range(1, 48):
        numerators = {1, q-1, q//2}
        for p in sorted(numerators):
            if gcd(p, q) != 1:
                continue
            for eta in (F(0), F(1), F(-1), F(19, 10), F(-19, 10)):
                x = F(p, q)+eta/(q*q)
                for u in (F(0), F(1, 7), F(-1, 11), F(q-1, 2*q), F(1, q)):
                    s = sum((saw(u+k*x) for k in range(1, q+1)), F(0))
                    ck(abs(s) <= 11, 'uniform_grid_block_bound_eleven')
                    grid = sum((saw(u+F(k*p, q)) for k in range(1, q+1)), F(0))
                    ck(grid == saw(q*u), 'exact_rational_grid_sum')
                    cases += 1
    return cases


def quadratic_controls():
    cases = 0
    for alpha, A in ((Q5(F(-1, 2), F(1, 2)), 1),
                     (Q5(F(7, 22), F(-1, 22)), 4)):
        for _, p, q in convs(alpha, 5):
            h = F(1, 4*(A+2)*q*q)
            for sign in (-1, 1):
                t = sign*h
                x = alpha+t
                for n in range(1, q+1):
                    ck(qfloor(n*alpha) == qfloor(n*x), 'quadratic_prefix_no_integer_crossing')
                    ck(abs(saw(n*alpha)) <= 1, 'sawtooth_range')
                ck(R(x, q)-R(alpha, q) == Q5(2*q*t), 'exact_prefix_linear_increment')
                B = 11*A*(2*(q.bit_length()-1)+5)
                for u in (F(0), F(1, 7), F(-1, 11)):
                    s = Q5()
                    for n in range(1, q+1):
                        s += saw(u+n*x)
                        ck(abs(s) <= B, 'uniform_partial_rotation_block')
                    ck(abs(s) <= 11, 'perturbed_convergent_full_block')
                M = 8*q+3
                actual = abs(R(x, M)-R(x, q))
                finite_bound = 11*harmonic((M+q-1)//q)/q+F(2*B, q)
                ck(actual <= finite_bound, 'harmonic_block_tail_bound')
                # Finite chord identity retains each actual fractional crossing.
                m = 11
                u, v = alpha-h/20, alpha+21*h/20
                delta = v-u
                ncut = qfloor(1/(2*delta))
                if 1/(2*delta) > ncut:
                    ncut += 1
                ck(F(1, 2) <= ncut*delta < 1, 'literal_pair_cutoff_range')
                direct = (phi(v, m)-phi(u, m))/delta
                unilateral = R(u, m)+m*delta
                crossing = Q5()
                for n in range(1, m+1):
                    au = frac(n*u)
                    eta = n*delta
                    k = qfloor(n*v)-qfloor(n*u)
                    # This identity works with multiple crossings too.
                    piece = (b2(n*v)-b2(n*u))/(n*n*delta)
                    expanded = (2*au-1)/n+delta + (k*k+k-2*k*(au+eta))/(n*n*delta)
                    ck(piece == expanded, 'exact_bernoulli_chord_with_all_crossings')
                    crossing += (k*k+k-2*k*(au+eta))/(n*n*delta)
                ck(direct == unilateral+crossing, 'complete_finite_secant_identity')
                cases += 1
    return cases


def physical_controls():
    path = ROOT / 'r611/native_child.json'
    raw = path.read_bytes()
    data = json.loads(raw)
    rows = {e['stage']: e for e in data['centers']}
    P, q = map(int, rows[2828]['r'])
    P0, q0 = map(int, rows[2827]['r'])
    ck(data['input_sha256'] == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_original_input')
    ck(P0*q-P*q0 == 1, 'original_physical_unimodularity')
    ck(q.bit_length() == 4833 and 2**4832 <= q < 2**4833,
       'physical_denominator_binary_bounds')
    num, den = P % q, q
    digits = []
    while num:
        digit, rem = divmod(den, num)
        digits.append(digit)
        den, num = num, rem
    if len(digits) == 2827:
        digits[-1:] = [digits[-1]-1, 1]
    ck(len(digits) == 2828 and sum(digits) == 32011, 'actual_finite_prefix_digit_sum')
    aa, bb, cc, dd = 1, 0, 0, 1
    for a in digits:
        aa, bb, cc, dd = bb, a*bb+aa, dd, a*dd+cc
    ck(dd == q and cc == q0, 'actual_prefix_and_previous_denominators')
    A = 32011
    ck(max(digits+[4, 1]) <= A and A+2 < 2**15, 'all_quadratic_cf_digits_bounded')
    J = 11*q*q+7*q*q0+q0*q0
    ck(J >= 11*q*q, 'full_physical_quadratic_coefficient')
    for j in range(12):
        delta = F(1, 10*J*2**j)
        radius = F(21, 20)*delta
        ck(radius < F(1, 100*q*q), 'whole_rectangle_radius_bound')
        ck(radius < F(1, 2**9600), 'bm_radius_binary_bound')
        for a in (F(-1, 20), F(0), F(1, 20)):
            for b in (F(19, 20), F(1), F(21, 20)):
                gap = (b-a)*delta
                ck(F(9, 10)*delta <= gap <= F(11, 10)*delta, 'whole_rectangle_gap_bounds')
                ck(abs(a*delta)+abs(b*delta) <= F(11, 9)*gap,
                   'two_point_taylor_to_secant_factor')
                ncut = -((-F(1, 2)/gap).__floor__())
                ck(F(1, 2) <= ncut*gap < 1, 'physical_literal_N_recomputed')
                ck(F(1, 3)/radius <= ncut <= 2/(radius*radius), 'bm_literal_N_in_range')
                T = -((-1/(radius*radius)).__floor__())
                ck(F(1, 3)/radius <= T <= 2/(radius*radius), 'bm_auxiliary_T_in_range')
                ck(1/(4*T*gap) <= F(7, 24)*radius, 'complete_auxiliary_infinite_tail_debit')
    ck(F(56, 81) > F(11, 16), 'exact_log_two_lower_certificate')
    ck(sum((F(11**k, factorial(k)) for k in range(21)), F(0)) > A+1,
       'exact_log_A_plus_one_lt_eleven_certificate')
    ck(65*A < 2_100_000, 'independent_derivative_bound')
    ck(9672 < 10*2**10, 'independent_physical_log_factor')
    ck(8+3*15+10-4832 == -4769, 'independent_taylor_error_exponent')
    ck(F(11, 9) < 2, 'independent_rectangle_error_exponent')
    # Separate BM proof's polynomial envelopes at lambda0=9600 log(2).
    ck(9602 < 2**14, 'bm_prefix_length_envelope')
    ck(16+4*A+44+20*9600 < 2**19, 'bm_prefix_polynomial_envelope')
    ck(4*(A+1)*(A+2) < 2**32, 'bm_terminal_coefficient_envelope')
    ck(4*16+1+3*9600 < 2**15, 'bm_terminal_log_envelope')
    ck(32+15-2400 == -2353, 'bm_terminal_error_exponent')
    ck(14+19-7200 == -7167, 'bm_prefix_error_exponent')
    ck(2+14+15-9600 == -9569, 'bm_finite_reciprocity_error_exponent')
    return {'input_sha256': data['input_sha256'], 'physical_source_sha256': sha256(raw).hexdigest(),
            'prefix_digits': len(digits), 'sum_digits': sum(digits), 'max_digit': max(digits),
            'q_bits': q.bit_length(), 'all_cf_digit_bound': A,
            'independent_full_secant_abs_bound': 2_100_000,
            'independent_rectangle_secant_error_power_two': -4768,
            'bm_finite_reciprocity_error_power_two': -2350}


def main():
    result = {'scope': 'independent finite arithmetic controls; analytic proof remains written and uncompiled',
              'program_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
              'grid_cases': grid_controls(), 'quadratic_cases': quadratic_controls(),
              'physical': physical_controls(), 'original_pair_exclusion_claimed': False,
              'all_r620_rectangles_conditionally_excluded': True,
              'root_existence_claimed': False, 'Lean_verification_claimed': False,
              'owner_r621_files_read': False,
              'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'independent_quadratic_secants.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k != 'assertions'}, indent=2))


if __name__ == '__main__':
    main()
