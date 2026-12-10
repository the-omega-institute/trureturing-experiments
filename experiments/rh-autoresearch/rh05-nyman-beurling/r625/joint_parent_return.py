"""Finite checks for the complete fixed-parent two-root return.

The physical reconstruction and its infinite source/smooth suppliers are
conditional inputs. No original root pair or Lean acceptance is asserted.
"""
from collections import Counter
from fractions import Fraction as Rat
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
DATA = HERE.parent
COUNT = Counter()


def check(value, name):
    assert value, name
    COUNT[name] += 1


def read(name):
    return json.loads((DATA/name).read_text())


def ab(value):
    value = Rat(value)
    return arb(value.numerator)/value.denominator


def complete_operator():
    B, v, t, d = sp.symbols('B v t d', positive=True)
    # Arbitrary polynomial source probes check the terminal term, both
    # Volterra contributions, constant annihilation and literal scaling.
    for power in range(9):
        g = t**power
        physical = B**3*(d**3*(B**2*d)**power
                        -6*sp.integrate(t**2*(B**2*t)**power, (t, 0, d))
                        +2*d*sp.integrate(t*(B**2*t)**power, (t, 0, d)))
        normalized = (v**3*g.subs(t, v)
                      -6*sp.integrate(t**2*g, (t, 0, v))
                      +2*v*sp.integrate(t*g, (t, 0, v)))
        check(sp.simplify(B**3*physical.subs(d, v/B**2)-normalized) == 0,
              'complete_operator_physical_scaling')
        if power == 0:
            check(normalized == 0, 'complete_operator_constant_annihilation')
    mass = sp.integrate(2*t*(1-3*t), (t, 0, sp.Rational(1, 3)))
    mass -= sp.integrate(2*t*(1-3*t), (t, sp.Rational(1, 3), 1))
    check(mass == sp.Rational(29, 27), 'complete_kernel_absolute_mass')


def exact_root_returns():
    a, b, B = sp.symbols('a b B', positive=True)
    M, lam, c, e1, e2 = sp.symbols('M lam c e1 e2', real=True)
    h = lambda x: x*(c-sp.log(x))+x*x/(2*B)
    root_minus = M-lam*a+h(a)+e1
    root_plus = M+lam*b+h(b)+e2
    solution = sp.solve([root_minus, root_plus], (M, lam))
    expected_lam = (h(a)-h(b)+e1-e2)/(a+b)
    expected_M = (a*b/(a+b)*(sp.log(a)+sp.log(b)-2*c)
                  -a*b/(2*B)-(b*e1+a*e2)/(a+b))
    check(sp.simplify(solution[lam]-expected_lam) == 0,
          'solve_original_straddle_slope')
    check(sp.simplify(solution[M]-expected_M) == 0,
          'solve_original_straddle_fixed_level')
    for sign in (-1, 1):
        roots = [M+sign*lam*a+h(a)+e1, M+sign*lam*b+h(b)+e2]
        solution = sp.solve(roots, (M, lam))
        level = a*b/(2*B)-a*b*(sp.log(b)-sp.log(a))/(b-a)
        level += (a*e2-b*e1)/(b-a)
        check(sp.simplify(solution[M]-level) == 0,
              'solve_original_same_side_level')
        slope = -(h(b)-h(a)+e2-e1)/(b-a)
        check(sp.simplify(sign*solution[lam]-slope) == 0,
              'solve_original_same_side_slope')
    p, rho = sp.symbols('p rho', positive=True)
    entropy_return = ((2*p-1)*(c-sp.log(rho)+rho/(2*B))
                      -p*sp.log(p)+(1-p)*sp.log(1-p))
    actual = ((h(a)-h(b))/(a+b)).subs({a: p*rho, b: (1-p)*rho})
    check(sp.simplify(sp.expand_log(actual-entropy_return, force=True)) == 0,
          'exact_shared_entropy_ratio_identity')
    check(sp.factor(sp.Rational(1, 8)-p*(1-p)*(p*p+(1-p)**2))
          == (2*p-1)**4/8, 'sharp_weighted_complete_Green_error')
    for den in range(2, 30):
        gap = Rat(1, den**4)
        literal_N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
        check(Rat(1, 2) <= literal_N*gap < 1, 'literal_N_preserved')


def actual_parent():
    ctx.prec = 60000
    native = read('r611/native_child.json')
    parent = read('r624/absolute_level_envelope.json')
    source = read('r619/refined_source.json')
    phys = read('r558/joint_supplier.json')['physical']
    fixed_sha = 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7'
    digest = lambda name: hashlib.sha256((DATA/name).read_bytes()).hexdigest()
    check(digest('r519/input.json') == parent['input_sha256'] == fixed_sha,
          'unchanged_original_T0_input')
    for name, value in parent['supplier_sha256'].items():
        check(digest(name) == value, 'unchanged_consumed_supplier')
    check(len(source['error_components']) == 14, 'fourteen_allowances_preserved')
    for value in source['error_components'].values():
        check(arb(value) > 0, 'nonzero_retained_allowance')
    center = native['centers'][-1]
    q, q0 = int(center['q']), int(center['qprev'])
    u0 = int(Rat(*map(int, center['r']))*q)
    u1 = (u0*q0+1)//q
    check(u1*q-u0*q0 == 1, 'original_unimodular_chart')
    A, B, Q = 5*u0+u1, 5*q+q0, 4*q+q0
    alpha, xi = Rat(A, B), Rat(4*u0+u1, Q)
    check(alpha.denominator == B and (A*q) % B == 1, 'physical_parent_inverse')
    check(xi-alpha == Rat(1, Q*B), 'exact_physical_parent_displacement')
    original_arg = Rat(1000*A+B, 2001*A+2*B)
    check(len(str(B)) == 1456 and len(str(original_arg.denominator)) == 4091,
          'complete_original_denominator_sizes')
    Y = arb(phys['fresh_Y_ball_absolute_precision_retained'])
    eps, logB = 5/Y, arb(B).log()
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    old = arb('3.42656959977568e4086')
    check(-1 < c < 0, 'entropy_constant_range')
    check(c+arb(4).log()-1 > 0, 'quarter_radius_monotonic_entropy')
    check(c+arb(2).log()-1 < 0, 'half_radius_shortcut_rejected')
    check(old > 2*logB+arb(4).log(), 'inherited_gap_implies_rho_below_quarter')
    check(B*eps < ab(Rat(1, 4)), 'small_smooth_error_after_scaling')
    check(B*(Y-2-logB) > B*eps+ab(Rat(1, 32)),
          'orientation_and_boundary_positivity_margin')
    U = B*(Y-2-eps-logB)+2*logB-c-1
    K = -2*logB+c+arb(2).log()+B*eps+1
    check(U+K > 1, 'logarithmic_level_envelope_decreases_after_U')
    log_inverse_level = U+(2*arb(B)).log()-(U+K).log()
    threshold = arb('1.77557081634494e4087')
    check(U > threshold, 'directed_straddle_log_gap_bound')
    check(log_inverse_level > threshold, 'directed_negative_level_log_bound')
    check(arb('5.1817') < U/old < arb('5.1818'), 'necessary_gap_gain_factor')
    mlo = arb(parent['rational_parents']['1/5']['lower'])
    mhi = arb(parent['rational_parents']['1/5']['upper'])
    check(mlo < 0 < mhi, 'actual_fixed_parent_sign_still_unresolved')
    out = {
        'conditions': 'Original infinite physical reconstruction, BBLS source, complete error and smooth suppliers remain conditional; no Lean acceptance.',
        'input_sha256': fixed_sha,
        'supplier_sha256': parent['supplier_sha256'],
        'B_digits': len(str(B)),
        'original_autocorrelation_denominator_digits': len(str(original_arg.denominator)),
        'B_times_Y': (B*Y).str(100, more=True),
        'B_epsilon': (B*eps).str(100, more=True),
        'U': U.str(100, more=True),
        'U_over_old_gap_barrier': (U/old).str(100, more=True),
        'lower_log_inverse_negative_level': log_inverse_level.str(100, more=True),
        'strict_straddle_requires_negative_parent_level': True,
        'left_endpoint_alpha_branch_excluded': True,
        'right_endpoint_alpha_branch_unresolved': True,
        'same_side_correlated_remainder_unresolved': True,
        'all_fourteen_allowances_preserved': True,
        'original_T0_changed': False, 'literal_N_changed': False,
        'original_pair_excluded': False, 'root_uniqueness_proved': False,
        'source_nodes_acquired': 0, 'verified_metric_delta': 0,
    }
    return out


if __name__ == '__main__':
    complete_operator()
    exact_root_returns()
    result = actual_parent()
    result['assertions'] = dict(COUNT)
    result['total_assertions'] = sum(COUNT.values())
    (HERE/'joint_parent_return.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('total_assertions', 'U',
                      'U_over_old_gap_barrier', 'lower_log_inverse_negative_level')}, indent=2))
