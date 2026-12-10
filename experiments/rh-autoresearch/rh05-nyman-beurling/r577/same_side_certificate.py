"""Exact/directed controls of a complete-source same-side certificate.

Synthetic root fixtures use the literal complete P, but their fitted affine
part is not the original fixed-T0 source. Enumeration is not a universal
proof, original-root acquisition, or Lean verification.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 512
HERE = Path(__file__).resolve().parent
COUNTS = Counter()
M = arb.pi()**2 / 36
C = (2*arb.pi()).log() - arb.const_euler() - 1


def ck(value, label):
    assert value, label
    COUNTS[label] += 1


def aa(x):
    x = Q(x)
    return arb(x.numerator)/x.denominator


def outer(x):
    return [x.lower().str(100, more=True), x.upper().str(100, more=True)]


@lru_cache(None)
def source(x):
    """Every residue and the infinite frequency tail by Hurwitz reflection."""
    x = Q(x) % 1
    a, b = x.numerator, x.denominator
    ans = arb(1)/(36*b*b)
    for r in range(1, b):
        v = Q((a*r) % b, b)
        bernoulli = v*v-v+Q(1, 6)
        ans += aa(bernoulli)/(2*b*b*(arb.pi()*aa(Q(r, b))).sin()**2)
    return arb.pi()**2*ans


def exact_algebra():
    rng = random.Random(577)
    for _ in range(2000):
        s = Q(rng.randint(1, 30), 100)
        t = s+Q(rng.randint(1, 20), 100)
        d = t-s
        ls, lt, vs, vt, ps, pt = [Q(rng.randint(-20, 20), 7) for _ in range(6)]
        ns, nt = -s*ls+vs-s**3*ps, -t*lt+vt-t**3*pt
        a = -(nt-ns)/d
        center = -a*s-ns
        expected = s*t/d*(ls-lt)+(s*vt-t*vs)/d+s*t/d*(s*s*ps-t*t*pt)
        ck(center == expected, 'exact_eliminated_center_identity')
        ck(center+a*s+ns == 0 and center+a*t+nt == 0,
           'same_affine_part_preserves_both_synthetic_roots')


def source_controls():
    ck(0 < C < aa(Q(1, 3)), 'classical_C_range')
    ck(M < aa(Q(7, 25)), 'classical_M_range')
    rng = random.Random(5771)
    rows = []
    for _ in range(240):
        den = rng.randint(4, 25)
        i = rng.randint(1, den-2)
        j = rng.randint(i+1, den)
        sq, tq = Q(i, 2*den), Q(j, 2*den)
        alpha = rng.choice([Q(0), Q(1, 3), Q(1, 2), Q(2, 3), Q(1)])
        s, t, d = aa(sq), aa(tq), aa(tq-sq)
        width_q = (tq-sq)/(sq*tq)
        width = aa(width_q)
        ps, pt = source(1/sq-alpha), source(1/tq-alpha)
        for phase, value in ((1/sq-alpha, ps), (1/tq-alpha, pt)):
            if phase.denominator == 1:
                ck((value-M).contains(0), 'complete_integer_source_value')
            else:
                ck(abs(value) < M, 'complete_rational_source_range')
        if width_q <= 1:
            lp = (1/width).log()
            mod = width*(lp+aa(Q(3, 2)))
        else:
            lp = arb(0)
            mod = 2*M
        ck(abs(ps-pt) < mod, 'complete_source_actual_reciprocal_width')
        tail = s*t/d*(s*s*ps-t*t*pt)
        sharp = M*s*t*(s+t)+s**3*t/d*mod
        uniform = M*s*t*(s+t)+s*s*(lp+aa(Q(3, 2)))
        ck(abs(tail) < sharp, 'joint_extrapolated_complete_suffix_sharp_bound')
        ck(sharp < uniform or (uniform-sharp).contains(0),
           'joint_extrapolated_complete_suffix_uniform_bound')
        # One fixed polynomial V for both points; its linear part cancels.
        b, c, e = aa(Q(3, 7)), aa(Q(-2, 9)), aa(Q(1, 5))
        vs, vt = b*s+c*s*s+e*s**3, b*t+c*t*t+e*t**3
        jv = (s*vt-t*vs)/d
        ck((jv-s*t*(c+e*(s+t))).contains(0), 'quadratic_cubic_smooth_interpolation')
        lip = 2*abs(c)+6*abs(e)*t
        ck(abs(jv) < lip*s*t/2, 'smooth_derivative_Lipschitz_supplier')
        ns, nt = -s*s.log()+vs-s**3*ps, -t*t.log()+vt-t**3*pt
        a = -(nt-ns)/d
        center = -a*s-ns
        entropy = s*t/d*(t/s).log()
        rhs = -entropy+jv+tail
        ck((center-rhs).contains(0), 'literal_P_synthetic_center_identity')
        ck(entropy > s, 'entropy_strict_lower_bound')
        omega = lip*t/2
        beta = 1-omega-M*t*(s+t)-aa(Q(3, 2))*s
        if beta > 0 and d > s*t*(-beta/s).exp():
            ck(center < 0, 'conditional_negative_center_test')
        if len(rows) < 4:
            rows.append({'s':str(sq), 't':str(tq), 'alpha':str(alpha),
                         'center':outer(center), 'tail':outer(tail),
                         'uniform_tail_bound':outer(uniform)})
    return rows


def prefix_derivative_controls():
    # Uniform analytic bound for K_alpha': complete G and G' retain their
    # separate worst-case bounds; no differentiation of the infinite P.
    for hden in range(2, 41):
        H = aa(Q(1, hden))
        envelope = H*(4*(1/H).log()+16)
        for k in range(1, 21):
            u = H*aa(Q(k, 20))
            for aq in [Q(0), Q(1, 4), Q(1, 2), Q(3, 4), Q(1)]:
                a = aa(aq)
                z = a*u
                # Each derivative term in the expanded K.
                mpart = M*(6*a*a*u-3*a**3*u*u)
                logpart = (-4*a*u+3*a*a*u*u)*u.log()+(-2*a*u+a*a*u*u)
                cpart = C*(-4*a*u+3*a*a*u*u)
                glog = -(1-z)*(1-3*z)*(1-z).log()+a*u*(1-z)
                quadratic = -u+aa(Q(3, 2))*a*u*u
                gbound = 5*a*M*u**3/(1-z)+5*M*u*u/(1-z)
                majorant = (abs(mpart)+abs(logpart)+abs(cpart)
                            +abs(glog)+abs(quadratic)+gbound)
                ck(majorant < envelope, 'uniform_complete_K_derivative_bound')


def ratio_obstruction():
    rows = []
    for aq in [Q(1, 100), Q(1, 1000), Q(1, 10000)]:
        s = aa(aq)
        d = s*s*(-2/s).exp()
        t = s+d
        # Evaluate via log1p to avoid loss of the small difference.
        entropy_over_s = t/s*(d/s).log1p()/(d/s)
        tail_over_s = M*t*(s+t)+s*((s*t/d).log()+aa(Q(3, 2)))
        ck(aa(Q(99, 100)) < entropy_over_s < aa(Q(101, 100)),
           'nearby_root_entropy_ratio_enclosure')
        ck(tail_over_s > entropy_over_s,
           'actual_gap_logarithm_can_defeat_parent_center_sign_allowance')
        rows.append({'s':str(aq), 'log_st_over_d':outer((s*t/d).log()),
                     'entropy_over_s':outer(entropy_over_s),
                     'complete_tail_allowance_over_s':outer(tail_over_s)})
    return rows


def signed_source_cusps():
    rows = []
    alpha = Q(1, 2)
    mid = Q(1, 4)
    for exponent in (8, 10, 12):
        gap = Q(1, 2**exponent)
        data = {}
        for name, sq, tq in [('right', mid, mid+gap), ('left', mid-gap, mid)]:
            s, t, d = aa(sq), aa(tq), aa(gap)
            ps, pt = source(1/sq-alpha), source(1/tq-alpha)
            tail = s*t/d*(s*s*ps-t*t*pt)
            data[name] = tail
            ck(tail > 0 if name == 'right' else tail < 0,
               'actual_complete_source_has_both_joint_intercept_signs')
        rows.append({'gap':str(gap), 'positive':outer(data['right']),
                     'negative':outer(data['left'])})
    return rows


def main():
    exact_algebra()
    fixtures = source_controls()
    prefix_derivative_controls()
    ratio = ratio_obstruction()
    signed = signed_source_cusps()
    result = {'scope':'supporting controls; not original root acquisition or Lean acceptance',
              'assertions':dict(COUNTS), 'total_assertions':sum(COUNTS.values()),
              'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'fixtures':fixtures, 'ratio_allowance_obstructions':ratio,
              'literal_source_signed_intercepts':signed,
              'tail_logarithm_coefficient':'s^2, not s^3'}
    (HERE/'same_side_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'total_assertions':result['total_assertions'],
                      'tail_logarithm_coefficient':'s^2', 'status':'passed'}))


if __name__ == '__main__':
    main()
