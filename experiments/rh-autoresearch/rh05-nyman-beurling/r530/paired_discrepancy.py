"""Ordered rational-rotation certificates for complete Bernoulli tail secants.

Exact finite identities and full omitted-tail enclosures support a written
argument. They do not verify physical roots or constitute Lean acceptance.
"""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import hashlib
import importlib.util
import json
from math import ceil, gcd
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(20000)
ctx.prec = 192
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def fract(t):
    return t - t.numerator // t.denominator


def b(t):
    u = fract(t)
    return u*u-u+F(1, 6)


def bp(t):
    return 2*fract(t)-1


def ball(t):
    t = F(t)
    return arb(t.numerator)/t.denominator


def cf(a, q):
    out = []
    while q:
        d, r = divmod(a, q)
        out.append(d)
        a, q = q, r
    return out


def discrepancy(a, q, start):
    """Exact CDF discrepancy relative to the complete q-grid, all prefixes."""
    counts = [0]*q
    largest = 0
    for m in range(1, q+1):
        counts[(a*(start+m)) % q] += 1
        acc = 0
        for k in range(q+1):
            if k:
                acc += counts[k-1]
            largest = max(largest, abs(q*acc-m*k))
    return F(largest, q)


def f(u, s, theta):
    return (b(u+(theta+1)*s)-b(u+theta*s))/s**2


def fp(u, s, theta):
    return (((theta+1)*bp(u+(theta+1)*s)-theta*bp(u+theta*s))/s**2
            -2*(b(u+(theta+1)*s)-b(u+theta*s))/s**3)


def mean(q, s, theta):
    return (b(q*(theta+1)*s)-b(q*theta*s))/(q*q*s*s)


def prefix(a, q, start, m, s, theta, derivative=False):
    fun = fp if derivative else f
    mu = sum((fun(F(j, q), s, theta) for j in range(q)), F(0))/q
    return sum((fun(F(a*(start+j), q), s, theta)-mu
                for j in range(1, m % q+1)), F(0))


def discrepancy_tests():
    rows = []
    for q in range(2, 42):
        for a in range(1, q):
            if gcd(a, q) != 1:
                continue
            digits = cf(a, q)
            bound = 3*sum(digits[1:])+1
            for start in sorted({0, 1, q//2}):
                c = discrepancy(a, q, start)
                check(c <= bound, 'continued_fraction_discrepancy_cap')
                check(c >= F(q-1, 2*q), 'nonzero_first_prefix_floor')
            # The numerator/order matters at an identical denominator.
            if a == 1:
                check(discrepancy(a, q, 0) >= F(q-2, 4),
                      'ordered_grid_linear_discrepancy')
    for a, q in [(1, 89), (34, 89), (55, 144), (89, 233)]:
        c = discrepancy(a, q, 7)
        rows.append({'a': a, 'q': q, 'N_mod_q': 7, 'C': str(c),
                     'CF_digit_sum': sum(cf(a, q)[1:]),
                     'old_over_new_rotation_radius': str(F(q)/(4*c))})
    return rows


def finite_identity_tests():
    for q in range(1, 14):
        for a in ([0] if q == 1 else range(1, q)):
            if gcd(a, q) != 1:
                continue
            for start in [0, 3]:
                c = discrepancy(a, q, start)
                for theta in [F(-1), F(-1, 2), F(0), F(1, 3), F(5, 4)]:
                    for s in [F(51, 101), F(79, 101), F(177, 101)]:
                        mu = sum((f(F(j, q), s, theta) for j in range(q)), F(0))/q
                        check(mu == mean(q, s, theta), 'literal_multiplication_mean')
                        for m in {1, q//2, q-1, q, q+1}:
                            check(abs(prefix(a, q, start, m, s, theta)) <= c/s**2,
                                  'prefix_variation_bound')
                            crossing = any(v and (q*v*s).denominator == 1
                                           for v in [theta, theta+1])
                            if not crossing:
                                majorant = c*(4*(abs(theta)+abs(theta+1))/s**2+2/s**3)
                                check(abs(prefix(a, q, start, m, s, theta, True))
                                      <= majorant, 'prefix_derivative_variation_bound')
                    n = start+2
                    delta = F(1, 2*n-1)
                    k = n+q+3
                    left = delta*sum((f(F(a*j, q), j*delta, theta)
                                      -mean(q, j*delta, theta)
                                      for j in range(n+1, k+1)), F(0))
                    right = delta*prefix(a, q, n, k-n, k*delta, theta)
                    right -= delta*sum((prefix(a, q, n, j-n, (j+1)*delta, theta)
                                         -prefix(a, q, n, j-n, j*delta, theta)
                                         for j in range(n+1, k)), F(0))
                    check(left == right, 'finite_signed_coboundary_identity')
    check(discrepancy(0, 1, 0) == 0, 'q_one_zero_discrepancy')


def complete_tail_tests():
    spec = importlib.util.spec_from_file_location('r529_profile', HERE.parent/'r529/moving_profile.py')
    previous = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(previous)
    rows = []
    for a, q in [(5, 13), (8, 21), (13, 34), (34, 89)]:
        n = 4*q
        for delta in [F(1, 2*n), F(1, 2*n-1)]:
            check(ceil(1/(2*delta)) == n, 'original_ceiling_cutoff')
            c = discrepancy(a, q, n)
            for theta in [F(0), F(1, 3), F(-1, 2)]:
                x = F(a, q)+theta*delta
                k = 64*n
                finite = arb(0)
                for j in range(n+1, k+1):
                    finite += ball((b(j*(x+delta))-b(j*x))/(delta*j*j))
                omitted = F(1, 4*k)/delta
                total_speed = abs(theta)+abs(theta+1)
                v = 2*total_speed+1
                radius = delta*(4*c*v+2*total_speed/q+F(2, q*q))
                center = previous.profile(q, theta)
                check(abs(finite-center)+ball(omitted) < ball(radius),
                      'complete_literal_tail_enclosure')
                old = delta*(q*v+F(1, q*q))
                check(radius < old, 'strict_numerator_sensitive_improvement')
                if len(rows) < 8:
                    rows.append({'a': a, 'q': q, 'N': n, 'delta': str(delta),
                                 'theta': str(theta), 'C': str(c),
                                 'finite_secant': finite.str(24),
                                 'entire_uncomputed_radius': str(omitted),
                                 'profile': center.str(24),
                                 'new_radius': str(radius), 'old_radius': str(old)})
    return rows


def residual_tests():
    for k in range(1, 25):
        n = max(1, k//2)
        for r, x, z in [(F(-1, 3), F(2, 7), F(5, 8)),
                        (F(1, 5), F(4, 9), F(7, 13))]:
            phi = lambda t, m: sum((b(j*t)/j**2 for j in range(1, m+1)), F(0))
            smooth = lambda t: t**3-2*t+F(1, 7)
            fun = lambda t: smooth(t)-phi(t, k)
            e = lambda t: phi(t, k)-phi(t, n)
            h, d = x-r, z-x
            cs = (h*(smooth(z)-smooth(r))-(h+d)*(smooth(x)-smooth(r)))/d
            finite = cs+phi(x, n)-phi(r, n)-h*(phi(z, n)-phi(x, n))/d
            tail = e(x)-e(r)-h*(e(z)-e(x))/d
            check(finite+tail-fun(r) == (h*fun(z)-(h+d)*fun(x))/d,
                  'same_anchor_two_endpoint_residual_identity')


def decade(t):
    assert t > 0
    k = len(str(t.numerator))-len(str(t.denominator))
    return k-(t < F(10)**k)


def physical_certificate():
    path = HERE.parent/'r529/review/scale_review.json'
    saved = json.loads(path.read_text())
    a, q = map(int, saved['minimum_fraction'])
    lo, hi = [F(*map(int, pair)) for pair in saved['physical_phase_box']]
    width = F(*map(int, saved['physical_phase_width']))
    check(lo <= F(a, q) <= hi, 'saved_physical_phase_rational_inside')
    check(hi-lo == width, 'saved_physical_phase_width')
    digits = cf(a, q)
    check(digits[-1] >= 2, 'canonical_finite_continued_fraction')
    # Reconstruct the enormous rational exactly from its digits.
    value = F(digits[-1])
    for d in reversed(digits[:-1]):
        value = d+1/value
    check(value == F(a, q), 'full_physical_fraction_cf_reconstruction')
    s = sum(digits[1:])
    c = 3*s+1
    check(s == 31423 and c == 94270, 'physical_cf_sum_and_safe_discrepancy')
    check(all(abs(t-F(a, q)) <= width for t in (lo, hi)), 'whole_box_theta_bound')
    # This is Delta=width and |theta|<=1, not an acquired root pair.
    new = width*(28*c+F(6, q)+F(2, q*q))
    old = width*(7*q+F(1, q*q))
    profile_max = F(1, 2*q*q)
    check(new < old, 'physical_box_radius_improvement')
    check(new > profile_max, 'improved_radius_still_exceeds_profile_maximum')
    return {'scope': 'conditional box-resolution diagnostic, no actual pair acquired',
            'source_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
            'q_digits': len(str(q)), 'CF_length': len(digits)-1,
            'CF_digit_sum': s, 'max_CF_digit': max(digits[1:]), 'safe_C': c,
            'Delta_decade': decade(width), 'old_radius_decade': decade(old),
            'new_radius_decade': decade(new), 'profile_max_decade': decade(profile_max),
            'old_over_new_decade': decade(old/new),
            'new_over_profile_max_decade': decade(new/profile_max)}


def main():
    order_rows = discrepancy_tests()
    finite_identity_tests()
    complete_rows = complete_tail_tests()
    residual_tests()
    physical = physical_certificate()
    result = {'scope': 'supporting finite mathematics, not Lean or physical root verification',
              'assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'ordered_discrepancy_rows': order_rows, 'complete_tail_rows': complete_rows,
              'saved_physical_box': physical, 'metric_delta': 0,
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'paired_discrepancy.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'assertions': result['assertions'], 'saved_physical_box': physical,
                      'ordered_discrepancy_rows': order_rows}))


if __name__ == '__main__':
    main()
