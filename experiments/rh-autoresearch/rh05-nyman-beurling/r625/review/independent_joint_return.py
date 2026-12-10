"""Independent finite checks of the two-sided fixed-parent root return.

The infinite BBLS/source/smooth suppliers remain hypotheses. These checks
do not prove an actual original root pair exists, or exclude all such pairs.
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
DATA = HERE.parents[1]
COUNTS = Counter()


def check(value, name):
    assert value, name
    COUNTS[name] += 1


def read(path):
    return json.loads((DATA/path).read_text())


def digest(path):
    return hashlib.sha256((DATA/path).read_bytes()).hexdigest()


def ab(x):
    x = Rat(x)
    return arb(x.numerator)/x.denominator


def algebra():
    x, y, B = sp.symbols('x y B', positive=True)
    M, lam, c, em, ep = sp.symbols('M lam c em ep', real=True)
    hx = x*(c-sp.log(x))+x*x/(2*B)
    hy = y*(c-sp.log(y))+y*y/(2*B)
    fm, fp = M-lam*x+hx+em, M+lam*y+hy+ep
    core = x*y/(x+y)*(sp.log(x)+sp.log(y)-2*c)-x*y/(2*B)
    check(sp.simplify(y*fm+x*fp-(x+y)*(M-core)-y*em-x*ep) == 0,
          'exact_straddle_shared_level_elimination')
    check(sp.simplify(fp-fm-lam*(x+y)-hy+hx-ep+em) == 0,
          'exact_straddle_slope_elimination')
    for sigma in (-1, 1):
        fa, fb = M+sigma*lam*x+hx+em, M+sigma*lam*y+hy+ep
        ss_core = x*y/(2*B)-x*y/(y-x)*(sp.log(y)-sp.log(x))
        check(sp.simplify(y*fa-x*fb-(y-x)*(M-ss_core)-y*em+x*ep) == 0,
              'exact_same_side_shared_level_elimination')
        check(sp.simplify(fb-fa-sigma*lam*(y-x)-hy+hx-ep+em) == 0,
              'exact_same_side_slope_elimination')
    r = sp.symbols('r', real=True)
    check(sp.factor(sp.Rational(1, 8)-r*(1-r)*(r*r+(1-r)**2))
          == (2*r-1)**4/8, 'sharp_weighted_cubic_mass')
    ctx.prec = 512
    cval = 1-(2*arb.pi()).log()+arb.const_euler()
    check(cval+arb(4).log()-1 > 0, 'quarter_radius_entropy_increases')
    check(cval+arb(2).log()-1 < 0, 'half_radius_monotonicity_is_false')
    check(7*arb.pi()**2/162 < ab(Rat(1, 2)),
          'complete_Green_operator_constant_below_half')
    # Finite controls of the exact entropy identity and all weighted errors.
    for den in range(2, 32):
        for num in range(1, den):
            rr = ab(Rat(num, den))
            rho = ab(Rat(1, 1000))
            aa, bb = rr*rho, (1-rr)*rho
            S = cval-rho.log()
            ha = aa*(cval-aa.log())
            hb = bb*(cval-bb.log())
            hr = rho*S
            check(ha-hb < hr, 'finite_ratio_free_entropy_control')
            u = rr*(1-rr)
            check(u*(-u.log()) <= arb(2).log()/2+arb('1e-140'),
                  'weighted_entropy_mass')
            check(u*(rr*rr+(1-rr)**2) <= arb(1)/8+arb('1e-140'),
                  'weighted_Green_mass')


def fixed_data():
    ctx.prec = 60000
    inp = read('r519/input.json')
    smooth = read('r519/smooth.json')
    source = read('r619/refined_source.json')
    prior = read('r619/fixed_parent_level.json')
    native = read('r611/native_child.json')
    phys = read('r558/joint_supplier.json')['physical']
    check(digest('r519/input.json') == source['input_sha256'] ==
          'a0c8faa2cf3431d9532f3f3e7ffaef7de785c14f31ce3074fb98e7193f8b48a7',
          'unchanged_original_fixed_T0')
    for key, path in [('source_sha256', 'r619/refined_source.json'),
                      ('smooth_sha256', 'r519/smooth.json'),
                      ('band_sha256', 'r611/native_child.json')]:
        check(prior[key] == digest(path), 'unchanged_supplier_binding')
    chart = native['centers'][-1]
    q, q0 = int(chart['q']), int(chart['qprev'])
    u0 = int(Rat(*map(int, chart['r']))*q)
    u1 = (u0*q0+1)//q
    check(u1*q-u0*q0 == 1, 'unimodular_original_chart')
    A, B = 5*u0+u1, 5*q+q0
    alpha = Rat(A, B)
    check(alpha.denominator == B and A*q % B == 1,
          'actual_alpha_reduced_denominator_and_inverse')
    Q = 4*q+q0
    xi = Rat(4*u0+u1, Q)
    check(xi-alpha == Rat(1, Q*B), 'exact_adjacent_parent_displacement')
    original_arg = Rat(1000*A+B, 2001*A+2*B)
    check(len(str(B)) == 1456, 'physical_alpha_denominator_digits')
    check(len(str(original_arg.denominator)) == 4091,
          'original_autocorrelation_denominator_digits')
    check(original_arg.denominator != B and original_arg.denominator != Q,
          'denominators_not_conflated')
    check(len(source['error_components']) == 14, 'all_fourteen_debits_retained')
    for value in source['error_components'].values():
        check(arb(value) >= 0, 'nonnegative_retained_debit')
    total = sum((arb(v).upper() for v in source['error_components'].values()), arb(0))
    complete = (arb(source['finite_grid'])+arb(0, total.upper())).union(
        arb(source['complete_source']))
    scale = arb(10)**smooth['smooth_floor_places']
    check(smooth['smooth_floor_places'] == 4037, 'full_smooth_floor_retained')
    sm = arb(2*int(smooth['smooth_floor'])+1)/(2*scale)+arb(0, (1/(2*scale)).upper())
    green = max(arb(smooth['complete_Green_error']).upper(),
                sum((arb(v).upper() for v in smooth['Green_error_components']), arb(0)).upper())
    yc = Rat(int(inp['y_num']), int(inp['y_den']))
    Y = arb(phys['fresh_Y_ball_absolute_precision_retained'])
    eps = 5/Y
    displacement = ab(xi-yc)
    transport = abs(displacement)*(arb(31)/2-abs(displacement).log())
    mismatch = sm-complete+Y*displacement+arb(0, green)+arb(0, transport.upper())
    check(arb('1.94e-280') < mismatch < arb('4.51e-280'),
          'complete_fixed_xi_level_rebuilt')
    c = 1-(2*arb.pi()).log()+arb.const_euler()
    old = arb('3.42656959977568e4086')
    U = B*(Y-2-eps-arb(B).log())+2*arb(B).log()-c-1
    check(U > arb('1.77557081634494e4087'), 'directed_new_straddle_barrier_lower')
    check(U < arb('1.77557081634495e4087'), 'directed_new_straddle_barrier_upper')
    check(arb('5.18') < U/old < arb('5.19'), 'strict_straddle_barrier_gain')
    check(old-2*arb(B).log() > arb(4).log(), 'inherited_gap_forces_quarter_radius')
    check(U-2*arb(B).log() > B*eps+1,
          'joint_level_return_strictly_negative')
    check(ab(Rat(1, 4))/(2*B)+ab(Rat(1, 4))**2/2 < 1,
          'complete_return_debits_absorbed_below_one')
    check(ab(Rat(1, 4))/(4*B)+ab(Rat(1, 4))**2/8 < 1,
          'level_bound_quadratic_and_Green_debits')
    parent_envelope = 2*(2+arb(Q).log()+eps)/(Q*Q)+arb(8)/Q**3+arb(2)/Q**4
    parent_lo = arb('1.94e-280')-Y*ab(xi-alpha)-parent_envelope
    parent_hi = arb('4.51e-280')-Y*ab(xi-alpha)+parent_envelope
    check(parent_lo < 0 < parent_hi, 'existing_alpha_level_sign_unresolved')
    result = {
        'conditions': 'Infinite physical reconstruction, BBLS source and smooth suppliers remain hypotheses.',
        'input_sha256': digest('r519/input.json'),
        'B_digits': len(str(B)),
        'original_argument_denominator_digits': len(str(original_arg.denominator)),
        'B_times_Y': (B*Y).str(70, more=True),
        'straddle_log_gap_U': U.str(70, more=True),
        'U_over_old_barrier': (U/old).str(70, more=True),
        'log_level_bound': '-U-log(2B)+log(U-2log(B)+c+log(2)+B*epsilon+1)',
        'alpha_level_lower': parent_lo.str(70, more=True),
        'alpha_level_upper': parent_hi.str(70, more=True),
    }
    return result


if __name__ == '__main__':
    algebra()
    output = fixed_data()
    output['counts'] = dict(COUNTS)
    output['assertions'] = sum(COUNTS.values())
    (HERE/'independent_joint_return.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({'assertions': output['assertions'], 'counts': dict(COUNTS),
                      'straddle_log_gap_U': output['straddle_log_gap_U'],
                      'U_over_old_barrier': output['U_over_old_barrier']}, indent=2))
