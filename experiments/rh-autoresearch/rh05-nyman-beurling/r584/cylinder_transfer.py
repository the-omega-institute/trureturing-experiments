"""Signed complete-cylinder transfer and original first-fan acquisition.

Python >=3.12; dependencies python-flint and sympy. Run with python -B.
All original physical conclusions retain the inherited analytic suppliers.
This is finite supporting arithmetic, not Lean or fixed-height exclusion.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

import sympy as sp
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = Counter()


def check(value, name):
    assert value, name
    COUNTS[name] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ball(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def exact(x):
    return Q(str(x.fmpq()))


def outer(x):
    return [x.lower().str(100), x.upper().str(100)]


def main():
    ctx.prec = 512
    a, R, D, p, e0, e1, P, T, C = sp.symbols('a R D p e0 e1 P T C', real=True)
    u = a / R
    dchild = R**3*(D-u*sp.log(u)+p*u+e0)-a**3*P
    bchild = R*(p+e1-sp.log(u)-1)+a*T-3*a*a*P/R
    check(sp.expand(dchild-a*R*bchild-(R**3*D+a*R**2
          +R**3*(e0-u*e1)-a*a*R*T+2*a**3*P)) == 0,
          'joint_slope_elimination_identity')
    lam = sp.symbols('lambda', real=True)
    check(sp.expand(dchild.subs(e0, e0+lam*u*u)-dchild-lam*a*a*R) == 0,
          'unchanged_parent_jet_descendant_value_variation')
    check(sp.expand(bchild.subs(e1, e1+2*lam*u)-bchild-2*lam*a) == 0,
          'unchanged_parent_jet_descendant_slope_variation')
    # Both scaling logarithms cancel at a rational tail with denominator a.
    v = sp.symbols('v', positive=True)
    ap, Rp = sp.symbols('ap Rp', positive=True)
    check(sp.expand_log(sp.log(v/Rp**2)-2*sp.log(ap/Rp)+2*sp.log(ap)
                        -sp.log(v)) == 0,
          'full_cusp_log_normalization')

    M = arb.pi()**2/36
    actual_C = (2*arb.pi()).log()-arb.const_euler()-1
    check(0 < M < ball(Q(7, 25)), 'literal_complete_source_amplitude')
    check(0 < actual_C < ball(Q(1, 3)), 'literal_universal_cusp_constant')
    check(arb(3).log() < ball(Q(11, 10)), 'directed_log_three')
    check(ball(Q(21, 5)).log() < ball(Q(29, 20)), 'directed_log_four_point_two')
    constant = Q(550, 3)+Q(521, 3)*Q(11, 10)+Q(29, 20)-1+Q(7, 75)
    check(constant == Q(37491, 100) < 375, 'all_fan_slope_debit_below_375')
    check(ball(Q(3, 2)) < arb(5).log() < ball(Q(161, 100)), 'directed_log_five')
    omega_fifth = (550+521*arb(5).log())/5
    check(omega_fifth < 278, 'complete_even_cut_derivative_modulus')
    check(arb(5).log()-1-3*M/25 > 0, 'complete_even_cut_derivative_positive_terms')
    check(279-omega_fifth > 1, 'even_cut_gprime_at_least_one')
    # Literal regular coefficient, not a fitted scalar. Each nonzero
    # summand is negative; pairing also includes even n and n=1,2.
    source_signs = []
    for n in range(1, 65):
        value = arb(0)
        for k in range(1, n):
            if 2*k == n:
                continue
            term = (ball(Q(k, n))-arb(1)/2) / (arb.pi()*k/n).tan()
            check(term < 0, 'literal_cotangent_summand_negative')
            value += term
        value *= arb.pi()/n
        check(value < 0 if n >= 3 else value == 0, 'literal_T_one_over_n_sign')
        if n <= 8:
            source_signs.append({'n': n, 'T': outer(value)})
    for alpha in (Q(0), Q(1, 276), Q(1, 2), Q(1)):
        for m, n in [(2, 1)]+[(3, n) for n in range(5, 129)]:
            ratio = n*(m+alpha)+1
            u0 = Q(n)/ratio
            check(Q(5, 21) <= u0 <= Q(1, 3), 'entire_first_fan_normalized_domain')
            check(1/u0-alpha == m+Q(1, n), 'same_joint_periodic_tail')
            om = ball(u0)*(550+521*(1/ball(u0)).log())
            check(om-(ball(u0)).log()-1+3*M*ball(u0)**2 < 375,
                  'directed_entire_fan_slope_majorant')
        for n in range(5, 65):
            for gap in (1, 2, 17):
                rn, rm = n+alpha, n+gap+alpha
                check(rm**3*(1/rn-1/rm) == gap*rm*rm/rn > rm,
                      'first_negative_index_excludes_every_later_slab')

    # Reuse the actual original source acquisition without recomputing it.
    ctx.prec = 22000
    inp_path = ROOT/'r519/input.json'
    inp, sm, geo = [read(ROOT/name) for name in (
        'r519/input.json', 'r519/smooth.json', 'r519/anchor_exclusion.json')]
    source = read(ROOT/'r573/incremental_source.json')
    inherited = read(ROOT/'r558/joint_supplier.json')['physical']
    check(digest(inp_path) == source['input_sha256'] == sm['input_sha256']
          == 'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'same_original_input_and_fixed_height')
    check(source['program_sha256'] == digest(ROOT/'r573/incremental_source.py'),
          'same_completed_source_acquisition')
    scale = arb(10)**sm['smooth_floor_places']
    smooth = arb(2*int(sm['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(sm['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in sm['Green_error_components']), arb(0)).upper())
    F_anchor = smooth-arb(source['complete_source'])+arb(0, green)
    Y = arb(inherited['fresh_Y_ball_absolute_precision_retained'])
    yc = Q(int(inp['y_num']), int(inp['y_den']))
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p0, pp0, q0, qp0 = map(int, geo['surviving_root_candidate_odd_chart']['matrix'])
    z = (1+Q(253213163, 1337468359))/(2+Q(253213163, 1337468359))
    chart = (p0+pp0*z)/(q0+qp0*z)
    star = integer+(pn+pv*chart)/(qc+rc*chart)
    radius = Q(1, 2*star.denominator**2)
    dstar = ball(star-yc)
    omega = lambda h: h*(-h.log()+arb(3)/2)
    Fstar = F_anchor+Y*dstar+arb(0, (14*dstar+omega(dstar)).upper())
    slope_allow = -ball(6*radius).log()+arb(3)/2
    loR = (-Fstar.upper()/(Y.upper()+14+slope_allow)/ball(radius)).lower()
    hiR = (-Fstar.lower()/(Y.lower()-14-slope_allow)/ball(radius)).upper()
    low, high = star+exact(loR)*radius, star+exact(hiR)*radius
    spec = importlib.util.spec_from_file_location('original_root_r573', ROOT/'r573/original_root.py')
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    digits, nextdigits = helper.common_cf(low-integer, high-integer)
    check(len(digits) == 2779 and nextdigits == [2, 3], 'same_actual_first_unresolved_stage')
    pp, pn, qp, q = 1, 0, 0, 1
    for digit in digits:
        pp, pn, qp, q = pn, digit*pn+pp, q, digit*q+qp
    check(pp*q-pn*qp == -1, 'original_parent_negative_orientation')
    alpha = Q(qp, q)
    tail = lambda x: (pn-(x-integer)*q)/((x-integer)*qp-pp)
    Vlo, Vhi = sorted((1/tail(low), 1/tail(high)))
    check(Q(5, 2) < Vlo < 3 < Vhi < Q(16, 5), 'exact_actual_unresolved_digit_fan')
    cut = integer+Q(3*pn+pp, 3*q+qp)
    check(low < cut < high, 'original_even_cut_inside_acquired_band')
    check(Q(3*pn+pp, 3*q+qp) == Q((2*pn+pp)+pn, (2*q+qp)+q),
          'terminal_one_bank_and_even_cut_same_center')
    # Verify every parent-to-cut segment, hence every listed child segment,
    # lies in the original physical supplier interval and same cylinder.
    parent = integer+Q(pn, q)
    for point in (parent, cut):
        check(abs(arb(sm['original_window_coordinate'])+Y*ball(point-yc)) < 1,
              'entire_parent_cut_segment_in_original_physical_domain')
    ucut = 1/(3+alpha)
    check(0 < ucut < Q(1, 2), 'entire_parent_cut_in_same_ordered_cylinder')
    p_upper = -q*(Y-14-arb(q).log()-2)-(2*arb.pi()).log()+arb.const_euler()+1
    A_lower = -p_upper-375
    check(p_upper < -376 and A_lower > 1, 'original_parent_uniform_negative_slope_supplier')
    qcut = 3*q+qp
    pcut_lower = qcut*(Y-14-arb(qcut).log()-2)-(2*arb.pi()).log()+arb.const_euler()+1
    check(pcut_lower > 279, 'original_even_cut_gprime_supplier')
    for n in (5, 6, 100, 10**6):
        qchild = n*qcut+q
        child = integer+Q(n*(3*pn+pp)+pn, qchild)
        check(child-cut == Q(1, qcut*qchild), 'actual_even_cut_right_fan_geometry')
        check(Q(qcut, qchild) == 1/(n+Q(q, qcut)), 'actual_even_cut_full_denominator_scale')
    dcut = ball(abs(cut-yc))
    Fcut = F_anchor+Y*ball(cut-yc)+arb(0, (14*dcut+omega(dcut)).upper())
    check(Fcut.contains(0), 'original_even_cut_residual_still_unresolved')
    result = {
        'scope': 'conditional written suppliers and finite arithmetic; not Lean or original-root exclusion',
        'program_sha256': digest(Path(__file__)), 'input_sha256': digest(inp_path),
        'source_result_sha256': digest(ROOT/'r573/incremental_source.json'),
        'source_program_sha256': digest(ROOT/'r573/incremental_source.py'),
        'parent_stage': len(digits), 'parent_denominator_bits': q.bit_length(),
        'parent_alpha': outer(ball(alpha)), 'actual_V': [outer(ball(Vlo))[0], outer(ball(Vhi))[1]],
        'next_odd_banks': ['(2,1)', '(3,n), all integers n>=5'],
        'rational_cut': 'V=3, even stage2780; not assigned as a root',
        'F_even_cut': outer(Fcut), 'original_parent_p_upper': outer(p_upper),
        'uniform_A_lower': outer(A_lower), 'complete_slope_bound': 'p_child<=-A*R-C, A=-p_parent-375>0',
        'even_cut_p_lower': outer(pcut_lower),
        'complete_first_fan_reduction': 'at most one n>=5 slab candidate, its first strictly negative E_n=D_cut+g(1/(n+alpha_cut))',
        'both_banks_reduction': 'at most two candidate centers including the negative-side terminal-one cut; no exclusion claimed',
        'source_T_fixtures': source_signs, 'full_cusp_log_constant_retained': True,
        'fixed_T0_both_original_equations_literal_N_all_allowances_retained': True,
        'original_later_responsible_center_acquired': False,
        'Lean_verification_claimed': False, 'verified_metric_delta': 0,
        'assertions': dict(COUNTS), 'total_assertions': sum(COUNTS.values())}
    (HERE/'cylinder_transfer.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k not in (
        'original_parent_p_upper', 'uniform_A_lower', 'even_cut_p_lower', 'source_T_fixtures')}, indent=2))


if __name__ == '__main__':
    main()
