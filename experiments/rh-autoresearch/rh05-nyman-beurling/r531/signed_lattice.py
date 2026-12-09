"""Signed complete Bernoulli-tail acquisition by shifted lattice quadrature.

Exact floor-moment and finite-source checks support written mathematics.
No Lean acceptance or physical-root verification is supplied here.
"""

from collections import Counter
from fractions import Fraction as F
from math import comb, gcd, ceil
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import time
from types import SimpleNamespace

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(30000)
sys.setrecursionlimit(100000)
ctx.prec = 192
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def fract(x):
    return x-x.numerator//x.denominator


def b(x):
    v = fract(F(x))
    return v*v-v+F(1, 6)


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def psum(n, p):
    """Sum x**p over 0 <= x < n."""
    if p == 0:
        return n
    if p == 1:
        return n*(n-1)//2
    if p == 2:
        return n*(n-1)*(2*n-1)//6
    if p == 3:
        return (n*(n-1)//2)**2
    raise ValueError(p)


# Coefficients of P_p(L)=sum_{x=0}^{L-1} x^p, needed only for p<=2.
PCOEFF = {0: {1: F(1)}, 1: {1: F(-1, 2), 2: F(1, 2)},
          2: {1: F(1, 6), 2: F(-1, 2), 3: F(1, 3)}}


MOMENTS = {}
MISSES = 0


def moment_plan(key):
    n, m, a, beta, p, j = key
    assert n >= 0 and m > 0 and p >= 0 and j >= 0 and p+j <= 3
    if n == 0:
        return 0, []
    if j == 0:
        return psum(n, p), []
    qa, ar = divmod(a, m)
    qb, br = divmod(beta, m)
    if qa or qb:
        dependencies = []
        for k in range(j+1):
            for ell in range(j-k+1):
                coefficient = (comb(j, k)*comb(j-k, ell)
                               *qa**ell*qb**(j-k-ell))
                if coefficient:
                    dependencies.append((coefficient, (n, m, ar, br, p+ell, k)))
        return 0, dependencies
    if ar == 0:
        return 0, []
    y = (ar*(n-1)+br)//m
    if y == 0:
        return 0, []
    dependencies = []
    for k in range(j):
        for ell, coefficient in PCOEFF[p].items():
            dependencies.append((-comb(j, k)*coefficient,
                                 (y, ar, m, m+ar-1-br, k, ell)))
    return psum(n, p)*y**j, dependencies


def moment(n, m, a, beta, p, j):
    """Degree-three floor moments by an explicit Euclidean dependency stack."""
    global MISSES
    root = n, m, a, beta, p, j
    stack = [(root, None)]
    while stack:
        key, plan = stack.pop()
        if key in MOMENTS:
            continue
        if plan is None:
            plan = moment_plan(key)
        constant, dependencies = plan
        absent = [child for _, child in dependencies if child not in MOMENTS]
        if absent:
            stack.append((key, plan))
            stack.extend((child, None) for child in absent)
            continue
        value = F(constant)+sum((coefficient*MOMENTS[child]
                                for coefficient, child in dependencies), F(0))
        assert value.denominator == 1
        MOMENTS[key] = value.numerator
        MISSES += 1
    return MOMENTS[root]


def clear_moments():
    global MISSES
    MOMENTS.clear()
    MISSES = 0


moment.cache_clear = clear_moments
moment.cache_info = lambda: SimpleNamespace(misses=MISSES)


def bernoulli_sum(a, q, start, shift, p):
    """Sum j^p b(a*(start+j+1)/q+shift), j=0,...,q-1."""
    assert p in (0, 1)
    a %= q
    intercept = F(a*((start+1) % q))+q*shift
    beta = intercept.numerator//intercept.denominator
    t = intercept  # Preserve the noninteger shift in the polynomial.
    val = (a*a*moment(q, q, a, beta, p+2, 0)
           +2*a*t*moment(q, q, a, beta, p+1, 0)
           +t*t*moment(q, q, a, beta, p, 0))/q**2
    val -= F(2, q)*(a*moment(q, q, a, beta, p+1, 1)
                        +t*moment(q, q, a, beta, p, 1))
    val += moment(q, q, a, beta, p, 2)
    val -= (a*moment(q, q, a, beta, p+1, 0)
            +t*moment(q, q, a, beta, p, 0))/q
    val += moment(q, q, a, beta, p, 1)
    val += F(1, 6)*psum(q, p)
    return val


def weighted_b(a, q, start, shift):
    """The numerator-ordered signed sum, with its actual starting residue."""
    return ((F(1, 2)-F(1, q))*bernoulli_sum(a, q, start, shift, 0)
            -bernoulli_sum(a, q, start, shift, 1)/q)


def corrector(a, q, n, delta, theta):
    aa = n*delta
    return delta/aa**2*(weighted_b(a, q, n, (theta+1)*aa)
                         -weighted_b(a, q, n, theta*aa))


def variation(aa, theta):
    t = abs(theta)+abs(theta+1)
    u = theta**2+(theta+1)**2
    return 2*(abs(2*theta+1)+u)/aa+4*t/aa**2+F(1, 2)/aa**3


def remainder(a, q, n, delta, theta):
    return delta**2*q**2*variation(n*delta, theta)/8


def floor_tests():
    for n in range(0, 11):
        for m in range(1, 12):
            for a in [-m-1, -1, 0, 1, m//2, m-1, 2*m+3]:
                for beta in [-m-2, -1, 0, 1, m//2, m-1, 2*m+3]:
                    for p in range(4):
                        for j in range(4-p):
                            direct = sum(x**p*((a*x+beta)//m)**j for x in range(n))
                            check(moment(n, m, a, beta, p, j) == direct,
                                  'euclidean_floor_moment_vs_enumeration')
    moment.cache_clear()


def corrector_tests():
    for q in range(1, 34):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            for start in [0, 1, q//2]:
                for shift in [F(0), F(1, 4), F(-7, 13), F(5, 2*q), F(9, 7)]:
                    direct = sum(((F(1, 2)-F(r, q))*
                                  b(F(a*(start+r), q)+shift)
                                  for r in range(1, q+1)), F(0))
                    check(weighted_b(a, q, start, shift) == direct,
                          'weighted_shifted_bernoulli_vs_enumeration')
                    check(bernoulli_sum(a, q, start, shift, 0)
                          == b(q*shift)/q, 'literal_grid_mean')
    moment.cache_clear()


def affine_tests():
    for q in range(1, 20):
        for a in range(q):
            if gcd(a, q) != 1:
                continue
            for n in [13, 20]:
                delta = F(1, 2*n)
                aa = n*delta
                for j in range(-13, 14):
                    left, right = F(j, 17), F(j, 17)+F(1, 101*q)
                    floors = lambda t: (int((q*aa*t)//1), int((q*aa*(t+1))//1))
                    if floors(left) == floors(right):
                        for w in [F(1, 3), F(1, 2)]:
                            mid = (1-w)*left+w*right
                            check(corrector(a, q, n, delta, mid)
                                  == (1-w)*corrector(a, q, n, delta, left)
                                     +w*corrector(a, q, n, delta, right),
                                  'corrector_affine_between_literal_grid_crossings')
    moment.cache_clear()


def profile_module():
    path = HERE.parent/'r529/moving_profile.py'
    spec = importlib.util.spec_from_file_location('r529_profile', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def integral_mean(module, q, aa, theta):
    def term(c):
        if c == 0:
            return 1/(6*ball(q*aa))
        return ball(abs(c))*module.bernoulli_integral_tail(abs(c)*q*aa)
    return (term(theta+1)-term(theta))/q


def rational_source_tail(x, n):
    """Exact residue regrouping of E_n(x), enclosed with Hurwitz zeta."""
    q = x.denominator
    return sum((ball(b((n+r)*x))*arb(2).zeta(ball(F(n+r, q)))
                for r in range(1, q+1)), arb(0))/q**2


def complete_tail_tests():
    previous = profile_module()
    rows = []
    fixtures = [(0, 1, 14), (1, 2, 24), (1, 3, 100), (2, 3, 100),
                (3, 7, 45), (5, 13, 70)]
    for a, q, n in fixtures:
        for theta in [F(-1), F(-1, 2), F(0), F(1, 3)]:
            delta = F(1, 2*n)
            center = integral_mean(previous, q, n*delta, theta)
            corr = corrector(a, q, n, delta, theta)
            error = remainder(a, q, n, delta, theta)
            x = F(a, q)+theta*delta
            direct = (rational_source_tail(x+delta, n)-rational_source_tail(x, n))/ball(delta)
            check(abs(direct-center-ball(corr)) < ball(error),
                  'complete_hurwitz_source_inside_signed_quadrature_bound')
            k = 50000
            finite = arb(0)
            tail = F(1, 4*k)/delta
            if q != 3:
                for j in range(n+1, k+1):
                    finite += ball((b(j*(x+delta))-b(j*x))/(delta*j*j))
                check(abs(finite-center-ball(corr))+ball(tail) < ball(error),
                      'complete_finite_source_plus_omitted_tail_bound')
                check(abs(direct-finite) < ball(tail), 'hurwitz_vs_finite_with_full_tail')
            if q == 3 and theta == -F(1, 2):
                check(center.contains(0), 'symmetric_mean_zero')
                sign = 1 if a == 1 else -1
                check(sign*ball(corr) > ball(error), 'signed_analytic_tail_certificate')
                check(sign*direct > 0, 'signed_complete_source_enclosure')
                rows.append({'a': a, 'q': q, 'N': n, 'delta': str(delta),
                             'theta': str(theta), 'I': center.str(25),
                             'signed_corrector': str(corr), 'full_error': str(error),
                             'complete_hurwitz_source': direct.str(25)})
    return rows


def decade(t):
    assert t > 0
    k = len(str(t.numerator))-len(str(t.denominator))
    return k-(t < F(10)**k)


def physical_floor_diagnostic():
    source = HERE.parent/'r529/review/scale_review.json'
    saved = json.loads(source.read_text())
    a, q = map(int, saved['minimum_fraction'])
    width = F(*map(int, saved['physical_phase_width']))
    n = ceil(1/(2*width))
    aa = n*width
    check(F(1, 2) <= aa < F(1, 2)+width, 'saved_box_original_ceiling')
    # This is a source-phase diagnostic, not an acquired physical endpoint pair.
    # It measures a signed center at three prescribed theta values only.
    rows = []
    begin = time.monotonic()
    for theta in [F(-1, 2), F(0), F(1, 3)]:
        correction = corrector(a, q, n, width, theta)
        radius = remainder(a, q, n, width, theta)
        rows.append({'theta': str(theta),
                     'corrector_sign': (correction > 0)-(correction < 0),
                     'corrector_abs_decade': decade(abs(correction)) if correction else None,
                     'full_remainder_decade': decade(radius),
                     'remainder_over_profile_cap_decade': decade(radius*2*q*q)})
    # Uniform |theta|<=1 gives B<=84, not a target-sign certificate.
    uniform = F(21, 2)*width**2*q*q+width/q**2
    check(uniform > F(1, 2*q*q), 'saved_box_uniform_error_still_exceeds_profile_cap')
    stats = moment.cache_info()
    return {'scope': 'saved physical-phase rational at box resolution; no actual root pair',
            'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
            'q_digits': len(str(q)), 'N_mod_q': str(n % q),
            'euclidean_cache_misses': stats.misses,
            'elapsed_seconds': round(time.monotonic()-begin, 3),
            'uniform_remainder_decade': decade(uniform),
            'uniform_over_global_profile_cap_decade': decade(uniform*2*q*q),
            'rows': rows}


def main():
    floor_tests()
    corrector_tests()
    affine_tests()
    signed = complete_tail_tests()
    physical = physical_floor_diagnostic()
    result = {'scope': 'supporting finite mathematics, not Lean acceptance or physical roots',
              'counts': dict(COUNTS), 'assertions': sum(COUNTS.values()),
              'signed_complete_source_rows': signed,
              'saved_physical_phase_diagnostic': physical,
              'metric_delta': 0,
              'program_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'signed_lattice.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
