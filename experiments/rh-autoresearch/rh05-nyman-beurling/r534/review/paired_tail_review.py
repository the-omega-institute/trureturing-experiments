"""Independent directed checks of a cutoff-scaled paired Bernoulli tail.

The scalar derivative recurrence retains the finite starting phase. These
supporting checks establish no Lean or physical-root acceptance.
"""

from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
import json
import sys
import time

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(40000)
ctx.prec = 384
COUNTS = Counter()
HERE = Path(__file__).resolve().parent


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def b(x):
    v = F(x) % 1
    return v*v-v+F(1, 6)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(a, b):
    return (a[0]*b[0], a[1]*b[0]+a[0]*b[1],
            a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2])


def inv(a):
    return (1/a[0], -a[1]/a[0]**2,
            2*a[1]**2/a[0]**3-a[2]/a[0]**2)


def neg(a):
    return tuple(-x for x in a)


class ScalarDerivativeFloor:
    def __init__(self, exponent, exact=False):
        self.exponent, self.exact = exponent, exact
        self.calls = 0
        self.denominator_count = 0

    def ex(self, c, d, minus_one=False):
        if self.exact:
            value = self.exponent**c
            return value-int(minus_one), value*d, value*d*d
        value = (-self.exponent*c).exp()
        d = ball(d)
        constant = (-self.exponent*c).expm1() if minus_one else value
        return constant, value*d, value*d*d

    def rec(self, n, a, beta, m, cu, du, cv, dv):
        self.calls += 1
        if n == 0:
            return F(0), F(0), F(0)
        qa, a = divmod(a, m)
        qb, beta = divmod(beta, m)
        factor = self.ex(qb*cv, qb*dv)
        cu, du = cu+qa*cv, du+qa*dv
        check(cu >= 1, 'normalized_positive_scalar_exponent')
        self.denominator_count += 1
        denominator = neg(self.ex(cu, du, minus_one=True))
        top = (a*(n-1)+beta)//m if a else 0
        numerator = neg(self.ex(n*cu+top*cv, n*du+top*dv,
                                minus_one=True))
        if top:
            child = self.rec(top, m, m+a-1-beta, a, cv, dv, cu, du)
            numerator = add(numerator, mul(self.ex(cv, dv, True), child))
        return mul(factor, mul(numerator, inv(denominator)))

    def source(self, s, n0, length, corrected=True):
        s = F(s) % 1
        a, m = s.numerator, s.denominator
        beta = (a*n0) % m
        value = self.rec(length, a, beta, m, 1, F(a, m), 0, F(-1))
        if corrected:
            value = mul(self.ex(0, F(beta, m)), value)
        return value[2]-value[1]+value[0]/6


def finite_source_checks():
    for den in range(1, 15):
        for a in range(den):
            for n0, length in ((1, 1), (2, 7), (5, 11), (19, 23)):
                phase = F(a, den)
                ev = ScalarDerivativeFloor(F(2, 3), exact=True)
                got = ev.source(phase, n0, length)
                expected = sum((b((n0+j)*phase)*F(2, 3)**j
                                for j in range(length)), F(0))
                check(got == expected, 'exact_shifted_jet_vs_literal_source')
    ev = ScalarDerivativeFloor(F(1, 2), exact=True)
    actual = b(F(2, 3))
    correct = ev.source(F(1, 3), 2, 1)
    wrong = ev.source(F(1, 3), 2, 1, corrected=False)
    check(correct == actual, 'outside_intercept_factor_restores_actual_phase')
    check(wrong != actual and wrong == F(1, 6), 'missing_intercept_countercontrol')
    return {'actual': str(actual), 'wrong_without_intercept_factor': str(wrong)}


def finite_integrand(x, z, n, k, delta, radial):
    ev = ScalarDerivativeFloor(radial/n)
    head = ev.source(z, n+1, k-n)-ev.source(x, n+1, k-n)
    return (radial**2*head*(-radial*ball(F(n+1, n))).exp()
            /ball(delta*n*n))


def complete_tail(x, z, n, delta):
    q = lcm(x.denominator, z.denominator)
    total = sum((ball(b((n+r)*z)-b((n+r)*x))
                 *arb(2).zeta(ball(F(n+r, q))) for r in range(1, q+1)), arb(0))
    return total/ball(delta*q*q)


def quadrature(x, z, n, delta, p):
    h = F(8, p+16)
    k = n*2**(p+8)
    # Safe rational targets, checked with Arb rather than rounded log values.
    left_target = (p+8)*F(3, 4)/h
    m = -(-left_target.numerator//left_target.denominator)
    target = ball(p+16)
    r = int((target.log()/ball(h)).ceil().unique_fmpz())
    T = (ball(r*h)).exp()
    approx = ball(h)*sum((finite_integrand(x, z, n, k, delta,
                                           ball(j*h).exp())
                          for j in range(-m, r+1)), arb(0))
    errors = {'discretization': 2/ball(delta*n)
              /((2*arb.pi()**2/(3*ball(h))).exp()-1),
              'left_grid': (-ball(m*h)).exp()/ball(4*delta*n),
              'right_grid': (-T).exp()/ball(4*delta*n),
              'source': ball(1/(4*delta*k))}
    radius = sum(errors.values(), arb(0))
    exact = complete_tail(x, z, n, delta)
    check((approx+arb(0, radius)).contains(exact),
          'complete_tail_inside_scaled_quadrature_certificate')
    check(radius < ball(F(1, 2**p)), 'full_schedule_error_below_requested_bits')
    if exact > 0:
        check(approx-arb(0, radius) > 0, 'positive_literal_tail_sign')
    elif exact < 0:
        check(approx+arb(0, radius) < 0, 'negative_literal_tail_sign')
    return {'N': n, 'delta': str(delta), 'x': str(x), 'z': str(z),
            'requested_bits': p, 'nodes': m+r+1,
            'center': approx.str(35), 'reference': exact.str(35),
            'total_analytic_radius': radius.str(15),
            'components': {key: value.str(15) for key, value in errors.items()}}


def envelope_checks():
    for n in (1, 2, 7, 50):
        delta = F(1, 2*n)
        for r in (F(1, 100), F(1, 2), F(1), F(2), F(10)):
            for c in (F(1, 2), F(2, 3), F(1)):
                rr, cc = ball(r), ball(c)
                series = (-rr*cc).exp()/((rr*cc/n).exp()-1)
                majorant = n*(-rr*cc).exp()/(rr*cc)
                check(series <= majorant, 'scaled_geometric_strip_majorant')
        for h in (F(1, 10), F(1, 2), F(1)):
            check(ball(h)/(ball(h).exp()-1) <= 1,
                  'discrete_left_geometric_endpoint_factor')
    # Majorant normalized by delta*N=1/2; phase and N play no role here.
    for h in (F(1, 10), F(1, 2), F(1)):
        for r in (0, 1, 5):
            stop = (ball(r*h)).exp()
            discrete = ball(h)*sum((ball(j*h).exp()
                      *(-ball(j*h).exp()).exp() for j in range(r+1, r+100)), arb(0))/2
            check(discrete < (-stop).exp()/2,
                  'discrete_right_majorant_inside_integral_from_retained_endpoint')


def large_start_check():
    old = ctx.prec
    ctx.prec = 4096
    n = 10**100
    k = n*2**30
    radial = arb(F(7, 5).numerator)/F(7, 5).denominator
    ev = ScalarDerivativeFloor(radial/n)
    got = ev.source(F(1, 2), n+1, k-n)-ev.source(F(0), n+1, k-n)
    # n is even: at j=0 the original n+j+1 is odd; d=-1/4 there.
    t = radial/n
    expected = -((-t*(k-n)).expm1())/(-(-2*t).expm1())/4
    check(got.overlaps(-expected), 'hundred_digit_start_exact_periodic_geometric_control')
    check(got.rel_accuracy_bits() > 3000, 'hundred_digit_start_directed_precision')
    ctx.prec = old
    return {'N_decimal_digits': len(str(n)), 'calls': ev.calls,
            'relative_accuracy_bits': got.rel_accuracy_bits()}


def main():
    begin = time.monotonic()
    countercontrol = finite_source_checks()
    envelope_checks()
    rows = [quadrature(F(397, 1200), F(403, 1200), 100, F(1, 200), 24),
            quadrature(F(403, 1200), F(397, 1200), 100, F(1, 200), 24),
            quadrature(F(0), F(1, 2), 2, F(1, 4), 20),
            quadrature(F(0), F(1), 7, F(1, 14), 16)]
    big = large_start_check()
    data = {'scope': 'Independent exact and Arb supporting tests; no Lean or physical-root claim',
            'counts': dict(COUNTS), 'assertions': sum(COUNTS.values()),
            'intercept_countercontrol': countercontrol, 'quadratures': rows,
            'large_start': big, 'seconds': round(time.monotonic()-begin, 6)}
    (HERE/'paired_tail_review.json').write_text(json.dumps(data, indent=2)+'\n')
    print(json.dumps(data, indent=2))


def audit_owner():
    """A fresh actual-endpoint acquisition; no enormous physical plan is run."""
    begin = time.monotonic()
    ctx.prec = 1536
    owner_path = HERE.parent/'scaled_paired_tail.json'
    owner = json.loads(owner_path.read_text())
    n, p = 10**20, 128
    delta = F(1, 2*n)
    x, z = F(1, 3)-delta/2, F(1, 3)+delta/2
    h, k = F(8, p+16), n*2**(p+8)
    left_target = (p+8)*F(3, 4)/h
    m = -(-left_target.numerator//left_target.denominator)
    r = int((ball(p+16).log()/ball(h)).ceil().unique_fmpz())
    T = ball(r*h).exp()
    value = ball(h)*sum((finite_integrand(x, z, n, k, delta,
                                          ball(j*h).exp())
                         for j in range(-m, r+1)), arb(0))
    errors = (2/ball(delta*n)/((2*arb.pi()**2/(3*ball(h))).exp()-1),
              (-ball(m*h)).exp()/ball(4*delta*n),
              (-T).exp()/ball(4*delta*n), ball(1/(4*delta*k)))
    radius = sum(errors, arb(0))
    weights = (F(1, 6), F(-1, 6), F(-1, 2))
    correction_sum = sum((weights[j-1]*(b(F((n+j) % 3, 3)+F(1, 4))
                          -b(F((n+j) % 3, 3)-F(1, 4)))
                          for j in range(1, 4)), F(0))
    correction = 4*delta*correction_sum
    peano = F(99, 16*n*n)
    check(correction == F(2, 9*n), 'huge_actual_cutoff_exact_Euler_center')
    check(abs(value-ball(correction))+radius < ball(peano),
          'independent_actual_endpoints_inside_complete_Euler_certificate')
    check(value-radius > 0, 'independent_huge_actual_cutoff_positive_sign')
    owner_row = owner['acquisitions'][-1]
    owner_value = arb(owner_row['value'])
    owner_radius = arb(owner_row['analytic_radius'])
    check((owner_value+arb(0, owner_radius.upper()))
          .overlaps(value+arb(0, radius.upper())),
          'independent_and_owner_huge_actual_certificates_overlap')
    saved = json.loads((HERE.parent.parent/'r529/review/scale_review.json').read_text())
    a, q = map(int, saved['minimum_fraction'])
    width = F(*map(int, saved['physical_phase_width']))
    nn = -(-(1/(2*width)).numerator//(1/(2*width)).denominator)
    pp = (2*q*q).bit_length()+4
    hh = F(8, pp+16)
    mm = int((ball(pp+8)*arb(2).log()/ball(hh)).ceil().unique_fmpz())
    rr = int(((ball(pp+8)*arb(2).log()).log()/ball(hh)).ceil().unique_fmpz())
    kk = nn*2**(pp+8)

    def depth(phase):
        phase %= 1
        aa, mod = phase.numerator, phase.denominator
        count, length, beta = 0, kk-nn, (aa*(nn+1)) % mod
        while True:
            aa, beta = aa % mod, beta % mod
            top = (aa*(length-1)+beta)//mod if aa else 0
            count += 1
            if not aa or not top:
                return count
            length, aa, beta, mod = top, mod, mod+aa-1-beta, aa

    levels = [depth(F(a, q)-width/2), depth(F(a, q)+width/2)]
    plan = owner['physical_diagnostic_plan']
    check(plan['p'] == pp and plan['nodes'] == mm+rr+1
          and plan['N_bits'] == nn.bit_length()
          and plan['K_bits'] == kk.bit_length() and plan['levels'] == levels,
          'independent_physical_plan_integer_counts_match')
    check(plan['executed'] is False, 'physical_plan_explicitly_unexecuted')
    result = {'scope': 'Fresh scalar-derivative actual endpoint acquisition and unexecuted plan audit; no Lean',
              'N': str(n), 'delta': str(delta), 'requested_bits': p,
              'independent_nodes': m+r+1, 'center': value.str(65),
              'analytic_radius': radius.str(20), 'arithmetic_radius': value.rad().str(20),
              'Euler_center': str(correction), 'Euler_radius': str(peano),
              'physical_plan_nodes': mm+rr+1, 'physical_plan_levels': levels,
              'physical_plan_total_level_visits': (mm+rr+1)*sum(levels),
              'assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'seconds': round(time.monotonic()-begin, 6)}
    path = HERE/'paired_tail_review.json'
    prior = json.loads(path.read_text())
    prior['final_owner_audit'] = result
    path.write_text(json.dumps(prior, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    audit_owner() if '--audit-owner' in sys.argv[1:] else main()
