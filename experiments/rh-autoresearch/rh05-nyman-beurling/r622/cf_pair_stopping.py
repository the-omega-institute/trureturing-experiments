"""Exact controls for finite CF stopping and its indispensable remote branch.

These are finite arithmetic checks, not infinite-source or Lean acceptance.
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
spec = spec_from_file_location('parent_norm_r620', ROOT/'r620/parent_selection.py')
old = module_from_spec(spec)
sys.modules[spec.name] = old
spec.loader.exec_module(old)
Quad = old.Quad
g = Quad(F(-1, 2), F(1, 2))
COUNTS = Counter()


def ck(test, label):
    assert test, label
    COUNTS[label] += 1


def from_prefix(digits, tail=g):
    value = tail
    for digit in reversed(digits):
        value = (digit+value).inv()
    return value


def stop(x, delta, cap):
    """Stop before the first excessive digit, or at a small enough cylinder."""
    integer = x.floor()
    pprev, p, qprev, q = 1, integer, 0, 1
    tail = x-integer
    digits = []
    while True:
        ck(F(1, q*(q+qprev)) > delta, 'previous_cylinder_not_stopped')
        k = len(digits)
        inv = tail.inv()
        digit = inv.floor()
        remainder = inv-digit
        ck(0 < remainder < 1, 'irrational_nontermination')
        ck(p*qprev-pprev*q == (-1)**(k+1), 'prefix_determinant')
        if digit > cap:
            rho = F(p, q)
            distance = abs(x-rho)
            ck(x-rho == (-1)**k*(q*q*(digit+remainder+F(qprev, q))).inv(),
               'signed_parent_distance_with_full_denominator')
            ck(q*q*distance < F(1, digit), 'large_digit_height')
            if 2*distance <= delta:
                kind = 'internal'
                ck(x-delta/2 <= rho <= x+delta/2, 'internal_including_endpoint')
            else:
                far, near = distance+delta/2, distance-delta/2
                ck(q*q*far < F(2, digit), 'external_far_height')
                if 2*distance <= 3*delta:
                    kind = 'comparable'
                    ck(near <= delta and far >= 2*near, 'comparable_external_ratio')
                    if digit >= 7:
                        ck(q*q*far < F(5, 17), 'comparable_collar_height')
                else:
                    kind = 'remote'
                    ck(near > delta and 1 < far/near < 2, 'remote_ratio_below_two')
            return {'kind': kind, 'prefix': digits, 'digit': digit, 'q': q}
        pprev, p = p, digit*p+pprev
        qprev, q = q, digit*q+qprev
        digits.append(digit)
        ell = F(1, q*(q+qprev))
        if ell <= delta:
            alpha = (p+pprev*g)/(q+qprev*g)
            ck(abs(x-alpha) < ell <= delta, 'controlled_center_distance')
            ck(abs(x-delta/2-alpha) < 3*delta/2,
               'left_endpoint_in_comparable_radius')
            ck(abs(x+delta/2-alpha) < 3*delta/2,
               'right_endpoint_in_comparable_radius')
            ck(all(d <= cap for d in digits), 'controlled_finite_prefix_digit_cap')
            ck(max(digits+[1]) <= cap, 'controlled_infinite_all_one_tail_cap')
            return {'kind': 'controlled', 'prefix': digits, 'q': q}
        tail = remainder


def finite_stopping_controls():
    kinds = Counter()
    for digits in ([1], [2, 1], [1, 3, 2], [4, 7, 1], [2, 31], [4, 32012]):
        x = from_prefix(digits)
        for cap in (1, 2, 3, 7, 32, 32011):
            for exponent in (*range(4, 33), 64):
                delta = F(1, 2**exponent)
                result = stop(x, delta, cap)
                kinds[result['kind']] += 1
                native = -(Quad(-F(1, 2*delta))).floor()
                ck(native == (delta.denominator+2*delta.numerator-1)//(2*delta.numerator),
                   'literal_native_cutoff')
                ck(F(1, 2) <= native*delta < 1, 'native_cutoff_product')
    ck(set(kinds) == {'controlled', 'internal', 'comparable', 'remote'},
       'all_four_irrational_stopping_branches_realized')
    return dict(kinds)


def physical_counterfamily():
    band = json.loads((ROOT/'r611/native_child.json').read_text())
    center = band['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    center_value = F(*map(int, center['r']))
    P0 = int(q*center_value)
    P1 = (P0*q0+1)//q
    ck(P1*q-P0*q0 == 1, 'actual_chart_unimodular')
    ck(q.bit_length() == 4833, 'actual_physical_denominator_bits')
    def chart(t):
        return (P0+P1*t)/(q+q0*t)
    U0, U1, Q0, Q1 = 4*P0+P1, P0, 4*q+q0, q
    ck(U1*Q0-U0*Q1 == -1, 'initial_four_orientation_reversal')
    cases = []
    for B in (32012, 64023):
        a, b = B*U0+U1, U0
        c, d = B*Q0+Q1, Q0
        ck(b*c-a*d == 1, 'counterfamily_physical_determinant')
        J = c*c-c*d-d*d
        K = -2*a*c+b*c+a*d+2*b*d
        H = a*a-a*b-b*b
        ck(J > 0 and K*K-4*J*H == 5, 'counterfamily_discriminant_five')
        alpha = (a+b*g)/(c+d*g)
        ck(alpha == chart((4+(B+g).inv()).inv()), 'actual_band_large_digit_center')
        ck(chart(F(1, 5)) < alpha < chart(F(1, 4)), 'counterfamily_in_actual_retained_band')
        ck(J*alpha*alpha+K*alpha+H == Quad(0), 'counterfamily_quadratic_root')
        ck(2*J*alpha+K == Quad(0, 1), 'counterfamily_derivative_sign')
        margin0 = g/(c*(c+d*g))
        margin1 = (1-g)/((c+d)*(c+d*g))
        ck(margin0 > F(1, 12*c*c) and margin1 > F(1, 12*c*c),
           'forbidden_digit_cylinder_boundary_margin')
        for j in (0, 64, 1024):
            delta = F(1, 10*J*2**j)
            native = 5*J*2**j
            ck(native*delta == F(1, 2), 'counterfamily_literal_native_cutoff')
            ck(F(15, 2)*J*delta <= 1, 'all_denominator_parent_norm_radius')
            ck(F(5, 17)*(Quad(0, 1)+F(1, 5)) < 1,
               'all_denominator_parent_norm_contradiction')
            distance = abs(chart(F(1, 4))-alpha)
            ck(2*distance > 3*delta, 'first_excessive_digit_parent_is_remote')
            ck(Q0*Q0*(distance+delta/2) < F(2, B), 'remote_full_physical_height')
            for cover in (1, 10, 1000000):
                if cover*delta < F(1, 12*c*c):
                    ck(cover*delta < margin0 and cover*delta < margin1,
                       'fixed_cap_center_cover_obstruction')
        for h, s in ((1, 5), (1, 4), (2, 9), (3, 14), (4, 17)):
            rho = chart(F(h, s))
            Q = q*s+q0*h
            ck(rho.denominator == Q, 'terminal_denominator_is_physical')
            P = rho.numerator
            norm = J*P*P+K*P*Q+H*Q*Q
            ck(norm != 0, 'sampled_rational_norm_nonzero')
            ck(abs(norm) <= Q*Q*abs(rho-alpha)*(Quad(0, 1)+J*abs(rho-alpha)),
               'sampled_exact_rational_norm_bound')
        cases.append({'B': B, 'J_bits': J.bit_length(), 'remote_Q_bits': Q0.bit_length()})
    inp = ROOT/'r519/input.json'
    ck(hashlib.sha256(inp.read_bytes()).hexdigest() ==
       'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
       'unchanged_fixed_T0_input_hash')
    debits = json.loads((ROOT/'r619/refined_source.json').read_text())['error_components']
    ck(len(debits) == 14, 'all_fourteen_retained_debits')
    return cases


def analytic_constant_controls():
    A, L, lam = 32011, 16, 9600
    C = L+4*A+44
    ck(F(3, 4)*C-10 > 0 and F(C, 2)-40 > 0,
       'quarter_power_bound_monotonicity_coefficients')
    radius = F(1, 2**9600)
    E = ((lam+2)*F(1, 2**7200)*(C+20*lam)/(4*(A+2))
         +4*(A+1)*(A+2)*F(1, 2**2400)*(4*L+1+3*lam)
         +F(15, 4)*(lam+2)*(A+1)*radius)
    ck(E < F(1, 2**2350), 'general_BA_finite_error_binary_bound')
    ck(E+F(3, 8)*radius < F(1, 2**2300), 'general_BA_complete_tail_bound')
    for exponent in (9600, 12000, 18000):
        R = F(1, 2**exponent)
        delta = F(2, 3)*R
        native = (delta.denominator+2*delta.numerator-1)//(2*delta.numerator)
        T = (R.denominator**2+R.numerator**2-1)//R.numerator**2
        ck(F(1, 3*R) <= native <= F(2, R*R), 'general_BA_literal_cutoff_range')
        ck(F(1, 4*T*delta) <= F(3, 8)*R, 'complete_tail_keeps_actual_gap')
    ck(F(100)-F(1, 500)-F(1, 2)-F(5, 100) > 65,
       'retained_original_two_root_secant_separation')


def main():
    branches = finite_stopping_controls()
    physical = physical_counterfamily()
    analytic_constant_controls()
    result = {'assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'finite_branch_cases': branches, 'physical_counterfamilies': physical,
              'lean_verified': False, 'original_roots_acquired': False,
              'analytic_identities': 'external written suppliers; not certified by these controls'}
    (HERE/'cf_pair_stopping.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
