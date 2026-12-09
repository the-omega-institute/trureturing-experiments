"""Finite identities and complete-source cusp diagnostics, without physical roots."""

from collections import Counter
from fractions import Fraction as F
from math import floor
from pathlib import Path
import json
import random
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
ctx.prec = 192
counts = Counter()


def ck(test, name):
    assert test, name
    counts[name] += 1


def ar(t):
    if isinstance(t, F):
        return arb(t.numerator) / t.denominator
    return arb(t)


def b(t):
    u = t - floor(t)
    return u*u-u+F(1, 6)


def partial(t, limit):
    return sum((b(n*t)/(n*n) for n in range(1, limit+1)), F(0))


def full(t):
    # Regroup by the exact reduced period. No source terms are omitted.
    q = t.denominator
    return sum((ar(b(j*t))*arb(2).zeta(ar(F(j, q))) for j in range(1, q+1)), arb(0))/(q*q)


def det(fun, r, x, z):
    gap, h = z-x, x-r
    return gap*(fun(x)-fun(r))-h*(fun(z)-fun(x))


def cutoff(gap):
    return (gap.denominator+2*gap.numerator-1)//(2*gap.numerator)


def tent(t, r, x, z):
    if r < t <= x:
        return (z-x)*(t-r)
    if x < t < z:
        return (x-r)*(z-t)
    return F(0)


rng = random.Random(53816637)
for _ in range(1400):
    r = F(rng.randint(-12, 12), rng.randint(1, 11))
    h = F(rng.randint(1, 13), rng.randint(1, 16))
    gap = F(1, rng.randint(1, 24))
    x, z = r+h, r+h+gap
    n = cutoff(gap)
    m = n+rng.randint(1, 14)
    f = lambda t: partial(t, m)
    e = lambda t: partial(t, m)-partial(t, n)
    # A smooth S makes the finite-source functional exact but does not fit roots.
    s = lambda t: t**3-F(7, 5)*t*t+F(2, 3)*t+F(9, 7)
    v = lambda t: s(t)-f(t)
    c_s = -det(s, r, x, z)/gap
    b_n = c_s+det(lambda t: partial(t, n), r, x, z)/gap
    a = v(r)-b_n+h*(e(z)-e(x))/gap
    exact = (1+h/gap)*v(x)-(h/gap)*v(z)+e(x)-e(r)
    ck(a == exact, 'finite_complete_residual_identity')
    ck(b_n == -det(lambda t: v(t)+e(t), r, x, z)/gap,
       'finite_complete_B_identity')
    # The tent identity keeps every wall, with right/left endpoint weights zero.
    walls = F(0)
    for k in range(1, n+1):
        for j in range(floor(k*r), floor(k*z)+2):
            walls += 2*tent(F(j, k), r, x, z)/k
    peano = -n*h*gap*(h+gap)+walls
    ck(det(lambda t: partial(t, n), r, x, z) == peano,
       'exact_finite_tent_identity')
    ck(tent(x, r, x, z) == h*gap, 'middle_wall_full_tent')
    ck(tent(r, r, x, z) == tent(z, r, x, z) == 0,
       'anchor_final_walls_zero_tent')
    # Root-fitted finite polynomial checks both equations in the SAME source.
    slope = (f(z)-f(x))/gap
    fit = lambda t: f(x)+slope*(t-x)
    fv = lambda t: fit(t)-f(t)
    fit_b = -det(fit, r, x, z)/gap+det(lambda t: partial(t, n), r, x, z)/gap
    fit_a = fv(r)-fit_b+h*(e(z)-e(x))/gap
    ck(fv(x) == fv(z) == 0, 'coherent_two_root_fixture')
    ck(fit_a == e(x)-e(r), 'two_root_residual_exact_tail')

for q in range(1, 28):
    for a in range(-q, 2*q+1):
        t = F(a, q)
        if t.denominator != q:
            continue
        for j in (2, 3, 7, 11):
            eta = F(1, q*j)
            k = floor(1/(q*eta))
            harmonic = sum((F(1, n) for n in range(1, k+1)), F(0))
            centered = sum(((2*(n*t-floor(n*t))-1+F(1, q))/n
                            for n in range(1, k+1)), F(0))
            delta_finite = partial(t+eta, k)-partial(t, k)
            ck(delta_finite == -eta*harmonic/q+eta*centered+k*eta*eta,
               'rational_cusp_exact_prefix')
            ck(abs(centered) <= q, 'rational_centered_harmonic_bound')
        ck(sum((2*(n*t-floor(n*t))-1 for n in range(1, q+1)), F(0)) == -1,
           'rational_periodic_slope_mean')

fixtures = []
for q in (2, 6):
    r, x, z = F(-1), F(0), F(1, q)
    gap, h, n = z-x, x-r, cutoff(z-x)
    ck(n == q//2, 'prescribed_cutoff_unchanged')
    phi_r, phi_x, phi_z = full(r), full(x), full(z)
    old_j = ar(gap)*(phi_x-phi_r)-ar(h)*(phi_z-phi_x)
    old_source = -phi_r-ar(partial(x, n))+ar(partial(r, n))+ar(h/gap)*(phi_z-phi_x)
    for den in (256,):
        eta = F(1, den)
        xx, zz, hh = x+eta, z+eta, h+eta
        phix, phiz = full(xx), full(zz)
        new_j = ar(gap)*(phix-phi_r)-ar(hh)*(phiz-phix)
        new_source = -phi_r-ar(partial(xx, n))+ar(partial(r, n))+ar(hh/gap)*(phiz-phix)
        scale = ar(eta)*ar(1/eta).log()
        ratio_j = (new_j-old_j)/scale
        ratio_a = (new_source-old_source)/scale
        # Test exact complete-source residual and source-only relation.
        ex, er = phix-ar(partial(xx, n)), phi_r-ar(partial(r, n))
        direct_a = -phi_r-ar(partial(xx, n))+ar(partial(r, n))
        direct_a += ar(hh/gap)*(ar(partial(zz, n))-ar(partial(xx, n)))
        direct_a += ar(hh/gap)*((phiz-ar(partial(zz, n)))-ex)
        ck((direct_a-new_source).contains(0), 'complete_source_residual_formula')
        full_det_a = -new_j/ar(gap)-phi_r+ex-er
        ck((full_det_a-new_source).contains(0), 'determinant_tail_cusp_cancellation')
        # Explicit cusp remainder from finite prefix + all omitted source terms.
        for t, old_phi, now_phi in ((x, phi_x, phix), (z, phi_z, phiz)):
            qq = t.denominator
            error = now_phi-old_phi+ar(eta/F(qq))*ar(1/eta).log()
            bound = ar(eta)*(ar(F(3*qq, 2))+ar(F(2, qq))+ar(2*qq).log()/qq)
            ck(abs(error) < bound, 'complete_rational_cusp_remainder')
        fixtures.append({'q': q, 'eta': str(eta), 'N': n,
                         'J_increment_over_eta_log': str(ratio_j),
                         'J_limit': '-1',
                         'A_increment_over_eta_log': str(ratio_a),
                         'A_limit': str(q-1)})

result = {'scope': 'finite exact identities and directed complete-source fixtures; no physical endpoint acquisition or Lean check',
          'precision_bits': ctx.prec, 'supporting_assertions': sum(counts.values()),
          'counts': dict(counts), 'fixtures': fixtures}
Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({'supporting_assertions': result['supporting_assertions'],
                  'counts': result['counts'], 'fixtures': len(fixtures)}))
