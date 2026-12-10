"""Independent exact/directed controls for a fixed-level root-free collar.

Python >=3.12, python-flint, SymPy. The BBLS identities and inherited
physical-source realization remain uncompiled analytic suppliers. The
true-Phi cusp controls refute only an unrestricted source-only sign bound.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx
import sympy as sp

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
C = Counter()


def check(ok, name):
    assert ok, name
    C[name] += 1


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ab(q):
    q = F(q)
    return arb(q.numerator)/q.denominator


def txt(x):
    return x.str(90, more=True)


def algebra():
    d, Q, Y, s0, kappa, V, ld, m, u, R = sp.symbols(
        'd Q Y s0 kappa V ld m u R', real=True)
    log_tau = -2*sp.log(Q)+1-kappa+sp.pi*V-Q*(Y+s0)
    left = m+d/Q*(log_tau-ld)+d*d/2+u-R
    split = (m-(Y+s0)*d+d/Q*(1-kappa+sp.pi*V-2*sp.log(Q)-ld)
             +d*d/2+u-R)
    check(sp.expand(left-split) == 0, 'fixed_tau_left_split')
    # Independent exact two-level elimination.
    a, b, la, lb, ua, ub, Ra, Rb = sp.symbols(
        'a b la lb ua ub Ra Rb', nonzero=True)
    h = b-a
    mu = a*b*(lb-la)/(Q*h)
    mm = -mu+a*b/2+(a*ub-b*ua)/h-(a*Rb-b*Ra)/h
    lt = (b*lb-a*la)/h-Q*(a+b)/2-Q*((ub-Rb)-(ua-Ra))/h
    for z, lz, uz, rz in ((a, la, ua, Ra), (b, lb, ub, Rb)):
        check(sp.cancel(mm+z/Q*(lt-lz)+z*z/2+uz-rz) == 0,
              'both_exact_same_level_equations')
    check(sp.cancel((Rb/b-Ra/a)-((a*Rb-b*Ra)/(a*b))) == 0,
          'divided_complete_remainder_identity')


def cusp_controls():
    # At a=1/[Q²(B+theta)], the genuine dual source phase is -B.
    # b=1/[Q²(B+theta-v)] has phase -B+v, v=2^(-j).
    # Phi(v)-Phi(0) = v(log v+kappa-1)-v²/2+O(v³)
    # with |O(v³)| <= (1/2)v³ from the same full BBLS operator.
    ctx.prec = 256
    log2 = arb(2).log()
    check(log2 > ab(F(1,2)), 'binary_cusp_entropy_lower_bound')
    check(arb.pi()**2/48 < ab(F(5,24)), 'centered_source_M')
    check(7*arb.pi()**2/162 < ab(F(1,2)), 'complete_cubic_C')
    check(arb(2*arb.pi()).log()-arb.const_euler() < 2, 'kappa_below_two')
    check((arb(17)/5).log() > 1, 'collar_entropy_positive')
    for Q in (5, 7, 19):
        for theta in (F(1,7), F(1,4), F(6,7)):
            for B in (4, 17, 32013):
                s = 1/(B+theta)
                a = s/(Q*Q)
                check(Q*Q*a < F(5,17), 'integer_dual_cusp_inside_collar')
                for j in (1, 2, 10, 100):
                    v = F(1, 2**j)
                    b = a/(1-s*v)
                    gap = b-a
                    check(1 < b/a < 2 and Q*Q*b < F(5,17),
                          'remote_pair_geometric_collar')
                    check(theta-1/(Q*Q*a) == -B and
                          theta-1/(Q*Q*b) == -B+v,
                          'exact_genuine_dual_integer_cusp')
                    check(gap/(Q*Q*a*b) == v,
                          'exact_correlated_dual_increment')
                    N = (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)
                    check(F(1,2) <= N*gap < 1, 'literal_native_cutoff')
                    # An exact finite upper bound for (R(b)/b-R(a)/a)/(Q*h).
                    # kappa-1<1, C<1/2 and M<5/24; the negative v/2 is dropped.
                    upper = ((1-ab(s*v))*(-j*log2+1+ab(v*v)/2)
                             +ab(F(5,6)*s*(1+b/a)))
                    check(upper < -j*log2+2,
                          'true_source_cusp_secant_upper_bound')
                j = 2*(B+3)
                check(ab(j)*log2 > 2+ab(1/s),
                      'forced_two_root_abstract_model_positive_level')
    # No m or tau in these source controls is identified with original F.


def actual_collar():
    ctx.prec = 60000
    band = read(ROOT/'r611/native_child.json')
    inp = read(ROOT/'r519/input.json')
    smooth = read(ROOT/'r519/smooth.json')
    physical = read(ROOT/'r558/joint_supplier.json')['physical']
    source = read(ROOT/'r619/refined_source.json')
    level = read(ROOT/'r619/fixed_parent_level.json')
    c = band['centers'][-1]
    q, qp = int(c['q']), int(c['qprev'])
    Q = 4*q+qp
    base = F(*map(int, c['r']))
    xi = base+F(1, q*Q)
    check(xi.denominator == Q and q*xi.numerator % Q == 1,
          'actual_primitive_parent_and_inverse')
    check(F(*map(int, level['xi'])) == xi,
          'same_fixed_parent_no_level_reselection')
    check(digest(ROOT/'r519/input.json') ==
          'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'immutable_original_input')
    check(len(source['error_components']) == 14,
          'fourteen_inherited_source_allowances_present')
    check(level['source_sha256'] == digest(ROOT/'r619/refined_source.json'),
          'level_uses_complete_same_source')
    check(level['smooth_sha256'] == digest(ROOT/'r519/smooth.json') and
          level['band_sha256'] == digest(ROOT/'r611/native_child.json'),
          'level_smooth_band_inputs_unchanged')
    for value in source['error_components'].values():
        check(arb(value).lower() >= 0, 'retained_allowance_nonnegative')
    yc = F(int(inp['y_num']), int(inp['y_den']))
    Y = arb(physical['fresh_Y_ball_absolute_precision_retained'])
    eps = 5/Y
    cap = F(5,17)
    radius = cap/(Q*Q)
    coordinate = arb(smooth['original_window_coordinate'])
    for x in (xi-radius, xi, xi+radius):
        check(abs(coordinate+Y*ab(x-yc)) < 1,
              'whole_symmetric_collar_in_Wphys')
    m_min = arb('1.94e-280')
    m_lo = arb(level['fixed_parent_level_bounds'][0])
    check(m_lo > m_min, 'conservative_fixed_level_lower_supplier')
    main_loss = ab(cap)*Y/(Q*Q)
    cot_loss = ab(cap)/Q
    smooth_loss = ab(cap)*(1+eps)/(Q*Q)
    green_loss = ab(cap**3)/(2*Q**3)
    margin = m_min-main_loss-cot_loss-smooth_loss-green_loss
    check(main_loss < arb('1.319e-280'), 'actual_smooth_main_loss')
    check(margin > arb('6e-281'), 'strict_whole_left_collar_positivity_margin')
    # The right collar has +L*d and uses the same adverse cotangent envelope.
    right_margin = m_min-cot_loss-ab(cap)*eps/(Q*Q)-green_loss
    check(Y > 1 and right_margin > arb('1.93e-280'),
          'strict_whole_right_collar_positivity_margin')
    for z in (F(1,10**6), F(1,17), F(1,4), cap):
        check(1-(2-0)-(ab(z)).log() > 0,
              'entropic_term_nonnegative_on_sampled_collar')
    # Genuine integer dual cusps also occur in the actual retained chart.
    theta = F(q,Q)
    for B in (32013, 64027):
        d = 1/(Q*Q*(B+theta))
        w = F(B,4*B+1)
        Xw = base+w/(q*(q+qp*w))
        check(xi-Xw == d, 'actual_integer_dual_cusp_physical_transport')
        check(F(1,5) < w < F(1,4), 'actual_cusp_within_retained_terminal_band')
        check(d < radius, 'actual_cusp_inside_positive_collar')
    return {'scope':'conditional fixed-level collar; no original-source realization or Lean acceptance',
            'Q':str(Q), 'Q_bits':Q.bit_length(), 'Y':txt(Y),
            'fixed_level_lower':'1.94e-280', 'smooth_main_loss':txt(main_loss),
            'cotangent_loss':txt(cot_loss), 'remaining_smooth_loss':txt(smooth_loss),
            'complete_green_loss':txt(green_loss), 'left_margin':txt(margin),
            'right_margin':txt(right_margin),
            'all_fourteen_allowances_retained':True,
            'source_only_uniform_signed_secant_refuted':True,
            'actual_original_root_pair_constructed':False,
            'Lean_acceptance_claimed':False}


if __name__ == '__main__':
    algebra()
    cusp_controls()
    out = actual_collar()
    out['assertions'] = dict(C)
    out['total_assertions'] = sum(C.values())
    out['program_sha256'] = digest(Path(__file__))
    (HERE/'independent_collar.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'assertions':sum(C.values()),'left_margin':out['left_margin'],
                      'right_margin':out['right_margin']}))
