"""Complete-tail/common-anchor diagnostics; not Lean or physical-root evidence.

Python >=3.12, sympy and python-flint. Run from any working directory.
Input fixtures are the existing sibling r513, r514 and r516 data files.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import sympy as s
from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
COUNTS = {}


def check(condition, key):
    assert condition, key
    COUNTS[key] = COUNTS.get(key, 0) + 1


def zero(expr, key):
    check(s.cancel(expr) == 0, key)


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def symbolic():
    t = s.symbols('t', positive=True)
    f, i3, i4 = (s.Function(n) for n in ('f', 'i3', 'i4'))
    # f(t) denotes the whole centered source at 1/t, not its derivative.
    rules = {s.diff(i3(t), t): t*f(t),
             s.diff(i4(t), t): t**2*f(t)}
    j = 2*t*i3(t)-6*i4(t)
    zero(s.diff(j, t).subs(rules)-(2*i3(t)-4*t*t*f(t)),
         'complete_integral_derivatives')
    zero(s.diff(j/t, t).subs(rules)-(-4*t*f(t)+6*i4(t)/t**2),
         'complete_integral_derivatives')
    check(1+2*F(1, 2)-6*F(1, 3) == 0, 'constant_centering_cancellation')
    u, v = s.symbols('u v', positive=True)
    lu, lv, delta, alpha = s.symbols('lu lv delta alpha')
    g0, gu, gv, tu, tv = s.symbols('g0 gu gv tu tv')
    eu = delta+gu-g0+u*(lu+alpha)+u*u/2-tu
    ev = delta+gv-g0+v*(lv+alpha)+v*v/2-tv
    center = -u*v*(lu-lv)/(v-u)+u*v/2
    smooth = (u*(gv-g0)-v*(gu-g0))/(v-u)
    tail = (v*tu-u*tv)/(v-u)
    zero((v*eu-u*ev)/(v-u)-(delta-center-smooth-tail),
         'same_anchor_exact_elimination')
    zero(tail-u*v/(v-u)*(tu/u-tv/v), 'same_anchor_exact_elimination')
    a0, a1 = s.symbols('a0 a1')
    zero(smooth.subs({gu:g0+u*a0, gv:g0+u*a0+(v-u)*a1})
         -u*(a1-a0), 'smooth_average_identity')
    wrong_delta = s.symbols('wrong_delta')
    wrong = (v*eu-u*ev.subs(delta, wrong_delta))/(v-u)
    check(s.diff(wrong, wrong_delta) == -u/(v-u),
          'distinct_anchor_negative_control')
    zero((v**3-u**3)/(v-u)-(v*v+u*v+u*u), 'tail_secant_polynomial')
    zero((v*v-u*u)/(v-u)-(v+u), 'tail_secant_polynomial')
    sigma, beta = s.symbols('sigma beta', positive=True)
    kval = 8*beta*(u*u+u*v+v*v)/3
    exponent = v/u**2*(sigma-kval)-s.Rational(3, 2)
    zero(kval+u*u/v*(exponent+s.Rational(3, 2))-sigma,
         'exponential_threshold_rearrangement')


def b2(x):
    z = x-x.numerator//x.denominator
    return z*z-z+F(1, 6)


def complete_source_checks():
    ctx.prec = 192
    m = 2048
    # The omitted infinite difference is <=1/(4m); these fixtures use it.
    for denominator in (4, 9, 17, 33, 65, 129):
        d = F(1, denominator)
        om = ball(d)*((1/ball(d)).log()+ball(F(3, 2)))
        for x in (F(0), F(1, 7), F(-2, 11), F(5, 6)):
            diff = F(0)
            for n in range(1, m+1):
                term = b2(n*(x+d))-b2(n*x)
                check(abs(term) <= min(n*d, F(1, 4)),
                      'periodic_term_bound')
                diff += term/(n*n)
            check(ball(abs(diff)+F(1, 4*m)) < om,
                  'complete_infinite_difference_enclosure')
    # Exact floor split used in the universal written modulus proof.
    for denominator in range(1, 101):
        for numerator in (1, (denominator+1)//2, denominator):
            d = F(numerator, denominator)
            n0 = d.denominator//d.numerator
            check(n0 >= 1 and F(1, n0) <= 2*d, 'harmonic_split')
            check(F(1, 4*n0) <= d/2, 'harmonic_split')


def smooth_and_pair_checks():
    # C1 polynomial graph drift only: not a replacement source/model.
    for b in range(13, 53):
        u, v = F(1, b+1), F(1, b)
        for aa, bb, cc in ((1, 2, 3), (-7, 4, -3), (6, -5, 2)):
            gamma = lambda t: aa*t+bb*t*t+cc*t**3
            deriv = lambda t: aa+2*bb*t+3*cc*t*t
            locations = [F(0), v]
            if cc and 0 < F(-bb, 3*cc) < v:
                locations.append(F(-bb, 3*cc))
            values = list(map(deriv, locations))
            osc = max(values)-min(values)
            dg = (u*gamma(v)-v*gamma(u))/(v-u)
            check(abs(dg) <= u*osc, 'smooth_oscillation_control')
            lipschitz = max(abs(2*bb), abs(2*bb+6*cc*v))
            check(abs(dg) <= lipschitz*u*v/2, 'smooth_lipschitz_control')
    ctx.prec = 192
    beta = arb.pi()**2/48
    for b in (13, 20, 50, 100, 1000):
        for z0, z1 in ((F(0), F(1)), (F(1, 7), F(5, 7)),
                       (F(199, 200), F(1))):
            u, v = 1/(b+z1), 1/(b+z0)
            check((v-u)/(u*v) == z1-z0, 'reciprocal_child_distance')
            kuv = 8*beta/3*ball(u*u+u*v+v*v)
            check(kuv < 1, 'deep_child_constant')
            check(ball(v/(u*u))*(2-kuv) > b,
                  'concrete_exponential_collapse')
            logmean = ball(u*v/(v-u))*(ball(v/u)).log()
            check(ball(u) < logmean < ball(v), 'anchor_center_order')


def actual_geometry():
    inputs = {name: ROOT/name for name in
              ('r513/input.json', 'r514/transport_cell.json', 'r516/signed_descent.json')}
    data = json.loads(inputs['r513/input.json'].read_text())
    geom = json.loads(inputs['r516/signed_descent.json'].read_text())['geometry']
    corridor = json.loads(inputs['r514/transport_cell.json'].read_text())
    lo, hi = [F(int(a), int(b)) for a, b in corridor['certificates'][1]['corridor']]
    p, pp, q, r = map(int, geom['odd_prefix_matrix'])
    cj = int(geom['finite_U_prefix_cap'])
    check(pp*q-p*r == -1, 'actual_odd_prefix')
    check(cj == sum(a+3 for a in geom['odd_prefix_digits']), 'actual_prefix_cap')
    qc, rc, pn, pv, m0 = [int(data[k]) for k in
                           ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer')]
    check(pv*qc-pn*rc == 1, 'original_physical_chart')
    h = lambda t: F(p+pp*t, q+r*t)
    phys = lambda x: m0+F(pn+pv*x, qc+rc*x)
    qmax = q+r
    amax = (qc+rc)*(F(17, 16)*(m0+2)+8)
    dbar = qmax*(amax+cj)+(F(97, 32)*qmax+3*r*qmax*qmax)*F(5, 12)
    threshold = dbar+F(33, 10)
    check(threshold > F(33, 10), 'actual_depth_threshold')
    ctx.prec = 256
    check(arb.pi()**2/24 < ball(F(5, 12)), 'rational_source_width_cap')
    logdepth = ball(threshold).log()/arb(10).log()
    check(4046 < logdepth < 4047, 'directed_original_depth_threshold')
    for b in (13, 14, 100):
        for z0, z1 in ((F(0), F(1)), (F(2, 5), F(4, 5))):
            u, v = 1/(b+z1), 1/(b+z0)
            xu, xv = h(u), h(v)
            check(lo < xv < xu < F(p, q) < hi, 'unchanged_corridor_containment')
            dx = (v-u)/((q+r*u)*(q+r*v))
            check(xu-xv == dx, 'original_source_distance')
            check(phys(xu)-phys(xv) == dx/((qc+rc*xu)*(qc+rc*xv)),
                  'original_physical_distance')
    return {'input_sha256': {name: hashlib.sha256(path.read_bytes()).hexdigest()
                              for name, path in inputs.items()},
            'odd_prefix_length': len(geom['odd_prefix_digits']), 'Cj': cj,
            'containment_digit_lower_bound': '13',
            'depth_requirement': 'log b >= Dbar + 33/10; no huge b constructed',
            'Dbar': '(q+r)(Amax+Cj)+((97/32)(q+r)+3r(q+r)^2)*(5/12)',
            'log10_depth_log_b_threshold': logdepth.str(55),
            'actual_root_pair_constructed': False, 'anchor_residual_acquired': False}


if __name__ == '__main__':
    symbolic()
    complete_source_checks()
    smooth_and_pair_checks()
    actual = actual_geometry()
    out = {'scope': 'finite supporting diagnostics; not Lean/kernel acceptance',
           'repo_input': '8cdcee117274b27b2921d9016afb895fdd1f0d4e',
           'counts': COUNTS, 'assertions': sum(COUNTS.values()),
           'actual_geometry': actual,
           'retained_boundary': 'same physical graph and height; no uniqueness or new actual root',
           'pair_conclusion': '|z1-z2| < exp(3/2-b) under the stated deep-digit premise'}
    (HERE/'root_compatibility.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'assertions': out['assertions'], 'counts': COUNTS,
                      'log10_depth_log_b_threshold': actual['log10_depth_log_b_threshold']}))
