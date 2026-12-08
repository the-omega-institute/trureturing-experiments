"""Signed rational-anchor necessity for the original two-root problem.

Supporting symbolic, exact rational and Arb checks, not Lean verification.
The literal BBLS cusp and original physical graph remain written suppliers.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as S
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
ROOT = Path(__file__).resolve().parent.parent
COUNT = 0


def check(value):
    global COUNT
    assert value
    COUNT += 1


def ball(x):
    return arb(x.numerator) / x.denominator


def algebra():
    h, q, slope, Dq, C, radius = S.symbols(
        'h q slope Dq C radius', positive=True)
    logh = S.symbols('logh', real=True)
    lam = q*(slope-Dq)-q*radius/2-C*q**4*radius**2
    upper = h*(logh/q-slope+Dq+h/2+C*q**3*h**2)
    envelope = h*(logh-lam)/q
    slack = h*(radius-h)*(S.Rational(1, 2)+C*q**3*(radius+h))
    check(S.factor(envelope-upper-slack) == 0)
    sharp = lam.subs(radius, q**(-2))
    check(S.factor(sharp-(q*(slope-Dq)-C-1/(2*q))) == 0)
    # Complete global cusp: cancel constants BEFORE taking absolute values.
    t = S.symbols('t', nonnegative=True)
    kernel = t*(3*t-h)
    mass = S.integrate(kernel, (t, 0, h))
    check(S.simplify(h**3-2*mass) == 0)
    absolute = -S.integrate(kernel, (t, 0, h/3)) + S.integrate(kernel, (t, h/3, h))
    check(S.simplify(absolute-S.Rational(29, 54)*h**3) == 0)
    check(S.simplify(h**3+2*absolute-S.Rational(56, 27)*h**3) == 0)
    check(S.Rational(1, 48)*S.Rational(56, 27) == S.Rational(7, 162))
    # Scalar barrier and its exact maximizer, with no tiny exponential formed.
    x = S.symbols('x', positive=True)
    phi = -x*S.log(x)
    check(S.diff(phi, x) == -S.log(x)-1)
    check(S.diff(phi, x, 2) == -1/x)
    check(S.simplify(phi.subs(x, S.exp(-1))-S.exp(-1)) == 0)
    # Root-segment integrating factor, retaining VARIABLE B.
    B, gp, g, source, lower, forcing, m = S.symbols('B gp g source lower forcing m')
    derivative = -B*m*(g-lower)+m*(forcing+B*(g-source))
    check(S.expand(derivative-m*(forcing-B*(source-lower))) == 0)


def scalar_tests():
    C = F(1, 2)  # A rational upper bound for the actual cusp constant.
    for q in range(1, 65):
        for numerator in range(1, 17):
            radius = F(numerator, 8*q*q)
            for j in (1, 2, 7, 16):
                h = radius*F(j, 16)
                slack = h*(radius-h)*(F(1, 2)+C*q**3*(radius+h))
                check(slack >= 0)
                check(h/2+C*q**3*h*h <= radius/2+C*q**3*radius*radius)
    for k in range(1, 81):
        x = arb(k)/81
        check(-x*x.log() <= arb(-1).exp())
    actual_C = 7*arb.pi()**2/162
    check(0 < actual_C < ball(C))


def original_data():
    raw = (ROOT/'r504/farey_strip.json').read_bytes()
    old = json.loads(raw)
    inp = json.loads((ROOT/'r502/input.json').read_text())
    lo, hi = (F(int(a), int(b)) for a, b in old['corridor'])
    anchor = F(*(int(v) for v in old['mediant']))
    q = anchor.denominator
    left, right = anchor-lo, hi-anchor
    check(0 < left < F(1, q*q) < right < 1)
    qc, rc = int(inp['chart_q']), int(inp['chart_r'])
    p, pp = int(inp['chart_P']), int(inp['chart_Pprev'])
    check(pp*qc-p*rc == 1)
    Q = qc+rc*anchor
    check(Q > 0)
    log10 = arb(10).log()
    Astar = (arb(old['log10_Astar'])*log10).exp()
    W, B0 = arb.pi()**2/24, arb(97)/32
    C = 7*arb.pi()**2/162
    Dq = 2*(1+arb(q).log())+(2*arb(q).log()+1)/q
    slope = Astar-B0*W
    rhoL, rhoR = ball(left), ball(right)
    T = slope-Dq-C*q**3*rhoR**2
    lam = q*(slope-Dq)-q*rhoL/2-C*q**4*rhoL**2
    symmetric_lam = q*(slope-Dq)-C-arb(1)/(2*q)
    # Compare shared leading terms before ball subtraction.
    lam_gain = C+arb(1)/(2*q)-q*rhoL/2-C*q**4*rhoL**2
    check(lam_gain > 0)
    check(T > Astar/2)
    check(lam > 1)
    neg_log_graph_cap = lam+1+arb(q).log()
    neg_log_physical_cap = neg_log_graph_cap+3*ball(Q).log()
    loglog_graph = neg_log_graph_cap.log()/log10
    loglog_physical = neg_log_physical_cap.log()/log10
    check(loglog_graph > arb('3987.76880046055823'))
    check(loglog_graph < arb('3987.76880046055824'))
    check(loglog_physical > arb('3987.76880046055823'))
    check(loglog_physical < arb('3987.76880046055824'))
    # The acquired original signed F interval contains the entire necessary
    # exponentially thin negative strip: this is NOT an actual error lower bound.
    Flo, Fhi = arb(old['transported_F_lower']), arb(old['transported_F_upper'])
    check(Flo < -arb('1e-82'))
    check(Fhi > arb('1e-83'))
    check(neg_log_physical_cap > -arb('1e-82').log())
    check(neg_log_physical_cap > -arb(old['necessary_straddling_width']).log())
    return {
        'inherited_r504_sha256': hashlib.sha256(raw).hexdigest(),
        'left_radius_times_q_squared': str(ball(left*q*q)),
        'right_radius_times_q_squared': str(ball(right*q*q)),
        'global_cusp_used_on_right': True,
        'Dq': str(Dq),
        'asymmetric_exponent_gain_over_symmetric': str(lam_gain),
        'log10_negative_log_graph_depth_cap': str(loglog_graph),
        'log10_negative_log_physical_depth_cap': str(loglog_physical),
        'log10_Qc_at_anchor': str(ball(Q).log()/log10),
        'inherited_physical_straddling_width': old['necessary_straddling_width'],
        'actual_signed_anchor_acquired': False,
        'new_source_grid_evaluated': False,
    }


def literal_cusp_sharpness():
    # Full-cusp sign certificates with an affine comparison graph. These refute
    # only uniqueness from INCOMPLETE ODE hypotheses, never the physical graph.
    C = 7*arb.pi()**2/162
    a = (2*arb.pi()).log()-arb.const_euler()-1
    check(-3 < a < 3)
    W = arb.pi()**2/24
    data = []
    for slope in (10, 12, 20, 50, 100):
        H = (-slope-a).exp()
        h = H/arb(1).exp()
        d = h/2
        check(H < arb(1)/100)
        outer_upper = -d+H**2/2+C*H**3
        inner_lower = h/2+h*h/2-C*h**3
        right_lower = (2*slope+arb(1)/2)*h+h*h/2-C*h**3
        check(outer_upper < 0)
        check(inner_lower > 0)
        check(-d < 0)
        check(right_lower > 0)
        check(slope*H+d+W < 1)
        data.append({'slope': slope, 'three_IVT_sign_intervals_certified': True})
    return data


def main():
    ctx.prec = 320
    algebra()
    scalar_tests()
    actual = original_data()
    sharpness = literal_cusp_sharpness()
    result = {
        'scope': 'supporting written mathematics, not Lean/kernel verification',
        'repo_input': 'dd00a190971a4162f6412ee7601c5951db55ab4e',
        'claim': 'actual straddling roots require exponentially small signed anchor depth',
        'hypotheses': 'literal complete global cusp, actual original root-segment ODE and zero endpoints',
        'graph_slope_lower_bound': 'S=Astar-B0*(source_max-source_min)',
        'Lambda': 'q*(S-Dq)-q*rho_left/2-C*q^4*rho_left^2',
        'right_slope': 'T=S-Dq-C*q^3*rho_right^2>0; rho_right<=1',
        'signed_depth': '0<-E(r)<exp(-Lambda-1)/q',
        'left_root_distance': 'h_left<exp(-Lambda)',
        'right_root_distance': 'h_right<(-E(r))/T',
        'physical_depth': '0<-F(y(r))<exp(-Lambda-1)/(q*Qc(r)^3)',
        'uniqueness_claimed': False,
        'same_side_pairs_covered': False,
        'original_physical_graph_replaced': False,
        'actual_original_chart': actual,
        'separate_incomplete_assumption_countermodel': sharpness,
        'supporting_assertions': COUNT,
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
