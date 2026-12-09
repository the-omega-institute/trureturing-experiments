"""Exact finite cusp covers and retained-model error envelopes.

These diagnostics test finite rational geometry and signed transport algebra.
They do not evaluate the original physical graph or certify any of its roots.
"""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import hashlib
import json
import sys

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(100000)
CHECKS = Counter()
HERE = Path(__file__).resolve().parent


def ck(test, label):
    assert test, label
    CHECKS[label] += 1


def radius(q, eps):
    return min(eps, F(1, 2*q*q))


def neighbors(x, order):
    """Accelerated Stern--Brocot bracketing, with exact-rational termination."""
    integer = x.numerator // x.denominator
    t = x-integer
    if not t:
        return (F(integer),)
    u, v = t.numerator, t.denominator
    a, b, c, d = 0, 1, 1, 1
    while b+d <= order:
        mid = F(a+c, b+d)
        if t == mid:
            return (mid+integer,)
        if mid < t:
            k = min((order-b)//d, (u*b-v*a)//(v*c-u*d))
            assert k >= 1
            a, b = a+k*c, b+k*d
            if a*v == b*u:
                return (F(a, b)+integer,)
        else:
            k = min((order-d)//b, (v*c-u*d)//(u*b-v*a))
            assert k >= 1
            c, d = c+k*a, d+k*b
            if c*v == d*u:
                return (F(c, d)+integer,)
    return (F(a, b)+integer, F(c, d)+integer)


def select_box(left, right, order, eps, domain):
    midpoint = (left+right)/2
    mu = F(1, 4*order**4)
    candidates = neighbors(midpoint, order)
    inside = [r for r in candidates if domain[0] <= r <= domain[1]]
    assert inside
    center = max(inside, key=lambda r: radius(r.denominator, eps)-abs(midpoint-r))
    slack = radius(center.denominator, eps)-abs(midpoint-center)
    ck(slack >= mu, 'exact_midpoint_slack')
    ck(max(abs(left-center), abs(right-center)) <= radius(center.denominator, eps)-mu/2,
       'whole_box_positive_margin')
    return center


def original_window_fixture():
    """Full original chart, at WINDOW resolution only; no actual-gap fixture."""
    root = HERE.parent
    paths = [root/'r519'/name for name in ('input.json', 'anchor_exclusion.json')]
    paths.append(root/'r521'/'complete_two_step.json')
    inp, old, terminal = [json.loads(p.read_text()) for p in paths]
    ck(old['input_sha256'] == hashlib.sha256(paths[0].read_bytes()).hexdigest(),
       'saved_original_input_digest')
    qc, rc, pn, pv, integer = (int(inp[k]) for k in
        ('chart_q', 'chart_r', 'chart_P', 'chart_Pprev', 'chart_integer'))
    p, pp, q, r = map(int, old['surviving_root_candidate_odd_chart']['matrix'])
    S0, S1 = qc*q+rc*p, qc*r+rc*pp
    ck(pv*qc-pn*rc == 1 and pp*q-p*r == -1, 'saved_full_chart_determinants')
    ck(S0 > 1 and S1 > 0, 'positive_original_physical_gap_factors')
    def physical(s):
        z = (1+s)/(2+s)
        t = (p+pp*z)/(q+r*z)
        return integer+(pn+pv*t)/(qc+rc*t)
    sleft, sright = map(F, terminal['terminal_s_box'])
    lo, hi = physical(sright), physical(sleft)
    ck(0 < lo < hi, 'original_physical_window_order')
    eps = (hi-lo)/1024
    order = max((2/eps).__ceil__(), lo.denominator, hi.denominator)
    mu = F(1, 4*order**4)
    selected = []
    for k in (0, 1, 2, 3, 4):
        point = lo+(hi-lo)*F(k, 4)
        left, right = max(lo, point-mu/2), min(hi, point+mu/2)
        center = select_box(left, right, order, eps, (lo, hi))
        ck(lo <= center <= hi, 'saved_physical_supplier_window_preserved')
        ck(center.numerator // center.denominator == integer,
           'saved_full_physical_integer_part')
        selected.append({'position_quarters': k,
                         'center_denominator_bits': center.denominator.bit_length()})
    return {'scope': 'saved_window_geometry_only_not_actual_gap_or_root_enclosures',
            'input_sha256': hashlib.sha256(paths[0].read_bytes()).hexdigest(),
            'endpoint_denominator_bits': [lo.denominator.bit_length(), hi.denominator.bit_length()],
            'farey_order_bits': order.bit_length(), 'selected': selected}


def main():
    # Independent enumeration checks the accelerated selection algorithm.
    samples = []
    for order in range(4, 49):
        farey = sorted({F(p, q) for q in range(1, order+1) for p in range(q+1)})
        mu = F(1, 4*order**4)
        for eps in (F(2, order), F(5, 2*order), F(3, order)):
            for left, right in zip(farey, farey[1:]):
                q, Q = left.denominator, right.denominator
                gap = right-left
                ck(right.numerator*q-left.numerator*Q == 1, 'farey_determinant')
                ck(q+Q > order and gap <= F(1, order), 'farey_height_and_gap')
                ck(radius(q, eps)+radius(Q, eps)-gap >= 2*mu,
                   'shrunk_neighbor_overlap')
            ck(radius(1, eps) > mu, 'integer_boundary_positive_radius')
        eps = F(2, order)
        points = [F(k, 97) for k in range(98)]
        points += [(a+b)/2 for a, b in zip(farey, farey[1:])]
        for point in points:
            got = neighbors(point, order)
            index = bisect_left(farey, point)
            expected = ((point,) if index < len(farey) and farey[index] == point
                        else (farey[index-1], farey[index]))
            ck(got == expected, 'accelerated_vs_enumerated_neighbors')
            left, right = max(F(0), point-mu/2), min(F(1), point+mu/2)
            center = select_box(left, right, order, eps, (F(0), F(1)))
            if order in (4, 17, 48) and len(samples) < 12:
                samples.append({'B': order, 'box': [str(left), str(right)],
                                'center': str(center), 'mu': str(mu)})
        # Restriction to an ORIGINAL rational supplier interval. Its endpoints
        # must occur in the bounded-height Farey set.
        if order >= 7:
            lo, hi = F(-7, 5), F(13, 7)
            for k in range(33):
                point = lo+(hi-lo)*F(k, 32)
                left, right = max(lo, point-mu/2), min(hi, point+mu/2)
                center = select_box(left, right, order, eps, (lo, hi))
                ck(lo <= center <= hi, 'original_supplier_interval_preserved')
        # Denominator-one exclusion is a false cover at integer endpoints.
        ck(all(abs(r) > F(1, 2*r.denominator**2)
               for r in farey if r.denominator >= 2), 'q_ge_two_misses_integer')

    # Exact signed root-equation algebra with arbitrary model variables.
    # These are algebra controls, not original physical-root fixtures.
    for q, Q in ((1, 2), (2, 3), (3, 5), (5, 4), (7, 9)):
        r1, r2 = F(1, q)+1, F(1, q)+F(1, 6)+1
        delta = r2-r1
        eps = delta/4096
        for h1 in (-eps, eps/3, eps):
            for h2 in (-eps, eps/2, eps):
                gap = delta+h2-h1
                ck(eps <= gap/1024, 'offsets_vs_actual_gap')
                ck(q*q*abs(h1) <= F(1, 2) and Q*Q*abs(h2) <= F(1, 2),
                   'both_local_cusp_domains')
                for W in (F(1), F(3, 2), F(2)):
                    rhs = 14*(W*abs(h1)+abs(h2))+30*(W*q*q*h1*h1+Q*Q*h2*h2)
                    ck(rhs <= 87*eps, 'linearized_local_remainder')
                    ck(rhs/delta <= F(87, 1022) < F(1, 8),
                       'normalized_corrected_model_bound')
                    for sign in (-1, 1):
                        Y, T1, T2, beta1, beta2 = F(103), F(-4, 3), F(7, 5), F(2, 7), F(9, 11)
                        ell1, ell2 = F(3, 7), F(5, 11)
                        u1, u2 = sign*14*abs(h1), -sign*14*abs(h2)
                        e1, e2 = sign*30*q*q*h1*h1, -sign*30*Q*Q*h2*h2
                        source1 = -ell1/q+T1*h1+beta1*abs(h1)+e1
                        source2 = -ell2/Q+T2*h2+beta2*abs(h2)+e2
                        signed_center = (Y*h2+u2)-W*(Y*h1+u1)+W*source1-source2
                        corrected = (signed_center+Y*(W*h1-h2)+W*ell1/q-ell2/Q
                                     -W*T1*h1+T2*h2-W*beta1*abs(h1)+beta2*abs(h2))
                        ck(corrected == u2-W*u1+W*e1-e2, 'all_corrected_model_signs')
                        ck(abs(corrected) <= rhs, 'signed_algebra_error_envelope')
    # Rational shell choices avoid a logarithm-evaluation prerequisite.
    for j in range(1, 65):
        eps = F(1, 2**(j+11))
        B = 2**(j+12)
        ck(B == 2/eps, 'dyadic_farey_order_exact')
        for gap in (F(1, 2**(j+1)), F(3, 2**(j+2)), F(1, 2**j)):
            ck(eps <= gap/1024, 'whole_gap_shell_covered')
        ck(F(1, 4*B**4) == F(1, 2**(4*j+50)), 'exact_box_slack_scale')
    physical_fixture = original_window_fixture()
    output = {'status': 'supporting_exact_checks_passed',
              'assertions': sum(CHECKS.values()), 'counts': dict(CHECKS),
              'samples': samples, 'normalized_remainder_bound': '87/1022 < 1/8',
              'physical_window_fixture': physical_fixture,
              'physical_roots_acquired': False, 'signed_physical_determinant_evaluated': False,
              'lean_compiled': False}
    (HERE/'farey_cusp_cover.json').write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({k: v for k, v in output.items() if k != 'samples'}))


if __name__ == '__main__':
    main()
