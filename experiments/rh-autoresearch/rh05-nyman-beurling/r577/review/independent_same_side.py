"""Independent exact-source controls for same-side center interpolation.

Finite controls support the written identities; they neither prove a universal
statement by enumeration nor acquire the original fixed-T0 root pair.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 768
HERE = Path(__file__).resolve().parent
COUNTS = Counter()
M = arb.pi()**2/36
C = (2*arb.pi()).log()-arb.const_euler()-1


def ck(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ab(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(65, more=True), x.upper().str(65, more=True)]


@cache
def phi(x):
    """Complete rational source by symmetric residue reflection."""
    x = Q(x) % 1
    p, q = x.numerator, x.denominator
    out = ab(Q(1, 36*q*q))
    for r in range(1, q):
        z = Q(p*r, q) % 1
        b = z*z-z+Q(1, 6)
        out += ab(b)/(2*q*q*(arb.pi()*r/q).sin()**2)
    return arb.pi()**2*out


def suffix(u, alpha):
    return ab(u**3)*phi(1/u-alpha)


def tail_intercept(s, t, alpha):
    return (ab(t)*suffix(s, alpha)-ab(s)*suffix(t, alpha))/ab(t-s)


def controls():
    fixtures = []
    points = [Q(i, 60) for i in range(1, 25)]
    for alpha in (Q(0), Q(1, 5), Q(1, 2), Q(4, 5), Q(1)):
        for i, s in enumerate(points):
            for t in points[i+1:]:
                d = t-s
                phase_gap = d/(s*t)
                a_s, a_t, a_d = ab(s), ab(t), ab(d)
                jr = tail_intercept(s, t, alpha)
                logplus = ab(s*t/d).log() if s*t>d else arb(0)
                radius = M*ab(s*t*(s+t))+ab(s*s)*(logplus+ab(Q(3, 2)))
                ck(abs(jr)<radius, 'complete_suffix_joint_intercept')
                # Exact smaller-square split, independent of root equations.
                rhs = ab(s*t/d)*(ab(s*s)*(phi(1/s-alpha)-phi(1/t-alpha))
                                        -ab(t*t-s*s)*phi(1/t-alpha))
                ck((jr-rhs).contains(0), 'smaller_square_split_identity')
                if phase_gap<=1:
                    fine = M*ab(s*t*(s+t))+ab(s*s)*(ab(s*t/d).log()+ab(Q(3, 2)))
                    ck(abs(jr)<fine, 'actual_width_small_branch')
                else:
                    fine = M*ab(s*t*(s+t))+2*M*ab(s**3*t/d)
                    ck(abs(jr)<fine, 'actual_width_large_branch')
                entropy = ab(s*t/d)*ab(t/s).log()
                ck(entropy>a_s and entropy<a_t, 'entropy_intercept_between_endpoints')
                # Construct two exact zero equations with a single affine part.
                for mu in (Q(-3), Q(0), Q(2, 3)):
                    vs, vt = ab(mu*s*s), ab(mu*t*t)
                    rs, rt = suffix(s, alpha), suffix(t, alpha)
                    linear = (a_t*a_t.log()-a_s*a_s.log()-vt+vs+rt-rs)/a_d
                    center = a_s*a_s.log()-linear*a_s-vs+rs
                    for u, vu, ru in ((a_s, vs, rs), (a_t, vt, rt)):
                        ck((center+linear*u-u*u.log()+vu-ru).contains(0),
                           'both_same_source_zero_equations')
                    predicted = -entropy+(a_s*vt-a_t*vs)/a_d+jr
                    ck((center-predicted).contains(0), 'signed_center_interpolation_identity')
                if len(fixtures)<8:
                    fixtures.append({'s':str(s), 't':str(t), 'alpha':str(alpha),
                                     'actual_width':str(phase_gap), 'tail_intercept':outer(jr),
                                     'bound':outer(radius)})
    return fixtures


def descendant_cusp_obstruction():
    """Literal P and one fixed affine S; not the original fixed-T0 S."""
    r, u, q = Q(1, 2), Q(7, 16), 16
    y_slope = arb(100)
    regular_bound = arb(q).log()+2
    log_inverse_h = q*(y_slope+regular_bound)+C+2*arb(q).log()+2
    h = (-log_inverse_h).exp()
    epsilon = h/q
    err = 30*q*q*h*h
    # S(x)=100(x-u)+P(u)-epsilon, fixed at both roots and the parent center.
    left_lower = -epsilon+2*h/q-err
    right_lower = -epsilon+(2*y_slope+arb(2)/q)*h-err
    center = y_slope*ab(r-u)+phi(u)-phi(r)-epsilon
    ck(h<ab(Q(1, 2*q*q)), 'descendant_complete_cusp_domain')
    ck(h<ab(Q(1, 1000)), 'descendant_roots_stay_on_parent_left')
    ck(ab(r-u)+h<ab(Q(1, 8)), 'parent_complete_cusp_domain')
    ck(left_lower>0, 'literal_descendant_left_positive_from_supplier')
    ck(right_lower>0, 'literal_descendant_right_positive_from_supplier')
    ck(-epsilon<0, 'literal_descendant_center_negative')
    ck(center>5, 'literal_parent_center_strictly_positive')
    ck(center>y_slope*ab(r-u)-2*M-epsilon,
       'literal_parent_center_range_lower_bound')
    # Continuity then supplies one root on each side of u, both left of r.
    return {'scope':'literal complete P with an affine S chosen once; not original S/T0',
            'parent_center':str(r), 'descendant_center':str(u),
            'slope':100, 'log_inverse_h':outer(log_inverse_h),
            'h':outer(h), 'epsilon':outer(epsilon),
            'F_u_minus_h_lower':outer(left_lower),
            'F_u_plus_h_lower':outer(right_lower),
            'F_parent':outer(center),
            'root_existence':'conditional on inherited complete rational cusp supplier and continuity'}


def sharp_ratio_controls():
    data = []
    # v(t)=7/2 is an actual rational cusp; its denominator is two.
    t, alpha = Q(1, 4), Q(1, 2)
    previous = None
    for m in (32, 64, 128, 256, 512, 1024):
        s = Q(m-1, 4*m)
        jr = tail_intercept(s, t, alpha)
        ck(jr<0, 'literal_descendant_negative_intercept')
        if previous is not None:
            ck(jr<previous, 'literal_intercept_diverges_with_gap_ratio')
        previous = jr
        data.append({'m':m, 's_over_gap':str(s/(t-s)),
                     'tail_intercept':outer(jr),
                     'minus_intercept_over_log_m':outer(-jr/arb(m).log())})
    positive_data = []
    previous = None
    for m in (32, 64, 128, 256, 512, 1024):
        s, t = Q(1, 4), Q(m+1, 4*m)
        jr = tail_intercept(s, t, alpha)
        ck(jr>0, 'literal_descendant_positive_intercept')
        if previous is not None:
            ck(jr>previous, 'literal_positive_intercept_increases_with_gap_ratio')
        previous = jr
        positive_data.append({'m':m, 's_over_gap':str(s/(t-s)),
                              'tail_intercept':outer(jr),
                              'intercept_over_log_m':outer(jr/arb(m).log())})
    return {'asymptotic_written_coefficient':'1/32', 'negative_fixtures':data,
            'positive_fixtures':positive_data}


if __name__=='__main__':
    result = {'scope':'supporting exact-source controls; no Lean proof or original root acquisition',
              'fixtures':controls(), 'descendant_obstruction':descendant_cusp_obstruction(),
              'ratio_controls':sharp_ratio_controls()}
    result['assertions'] = sum(COUNTS.values())
    result['counts'] = dict(COUNTS)
    result['source_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    target = HERE/'independent_same_side.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions':result['assertions'], 'result':str(target),
                      'counts':dict(COUNTS)}, indent=2))
