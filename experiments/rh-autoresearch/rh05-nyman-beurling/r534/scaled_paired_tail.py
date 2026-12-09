"""Scaled, finite Euclidean--Laplace certificates for paired Bernoulli tails.

The analytic certificate includes discretization, both discrete grid tails,
and the entire omitted source tail. Arb supplies the additional rounding radius.
This is supporting computation, not Lean acceptance or a physical-root test.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, gcd
from pathlib import Path
import hashlib
import json
import sys
import time

from flint import arb, arb_series, ctx

assert sys.version_info >= (3, 12)
sys.set_int_max_str_digits(40000)
ctx.cap = 3
ctx.prec = 768
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, name):
    assert ok, name
    COUNTS[name] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator)/x.denominator


def b(x):
    x = F(x)
    v = x-floor(x)
    return v*v-v+F(1, 6)


def exact_int(x):
    value = x.unique_fmpz()
    assert value is not None
    return int(value)


class FiniteBernoulli:
    """Three-coefficient jet; normalized intercept is retained at every level."""

    def __init__(self, length, start, phase):
        assert length >= 1 and start >= 1
        phase = F(phase) % 1
        a, modulus = phase.numerator, phase.denominator
        intercept = (a*start) % modulus
        self.phase_offset = F(intercept, modulus)
        self.length, self.start, self.phase = length, start, phase
        self.levels = []
        n, slope, beta, m = length, a, intercept, modulus
        cu, eu, cv, ev = 1, a, 0, -modulus
        while True:
            qa, slope = divmod(slope, m)
            qb, beta = divmod(beta, m)
            factor_c, factor_e = cv*qb, ev*qb
            cu, eu = cu+qa*cv, eu+qa*ev
            assert cu >= 1 and cv >= 0
            top = (slope*(n-1)+beta)//m if slope else 0
            self.levels.append((n, top, cu, F(eu, modulus), cv,
                                F(ev, modulus), factor_c, F(factor_e, modulus)))
            if not slope or not top:
                break
            n, slope, beta, m, cu, eu, cv, ev = (
                top, m, m+slope-1-beta, slope, cv, ev, cu, eu)

    @staticmethod
    def ex(t, c, e, minus_one=False):
        scalar = (-t*c).exp()
        e = ball(e)
        return arb_series([(-t*c).expm1() if minus_one else scalar,
                           scalar*e, scalar*e*e/2], 3)

    def evaluate(self, t):
        child = None
        for n, top, cu, eu, cv, ev, fc, fe in reversed(self.levels):
            num = -self.ex(t, n*cu+top*cv, n*eu+top*ev, True)
            if child is not None:
                num += self.ex(t, cv, ev, True)*child
            child = self.ex(t, fc, fe)*num/(-self.ex(t, cu, eu, True))
        # The outside phase is indispensable for the actual shifted source.
        actual = self.ex(t, 0, self.phase_offset)*child
        return 2*actual[2]-actual[1]+actual[0]/6


def schedule(n, delta, p):
    assert n >= 1 and delta > 0 and p >= 1 and n*delta >= F(1, 2)
    h = F(8, p+16)
    m = exact_int((ball(F(p+8)*F(1, 1))*arb(2).log()/ball(h)).ceil())
    target = (p+8)*arb(2).log()
    rr = exact_int((target.log()/ball(h)).ceil())
    k = n*2**(p+8)
    t = (rr*ball(h)).exp()
    errors = {
        'discretization': 2/ball(delta*n)/((2*arb.pi()**2/(3*ball(h))).exp()-1),
        'left_discrete': (-m*ball(h)).exp()/ball(4*delta*n),
        'right_discrete': (-t).exp()/ball(4*delta*n),
        'source': 1/ball(4*delta*k),
    }
    check(sum(errors.values(), arb(0)) < arb(2)**(-p-6),
          'complete_uniform_analytic_schedule')
    return h, m, rr, k, errors


def acquire(x, z, n, delta, p, bits=768):
    ctx.prec = bits
    h, m, rr, k, errors = schedule(n, delta, p)
    first = n+1
    left, right = FiniteBernoulli(k-n, first, x), FiniteBernoulli(k-n, first, z)
    started = time.monotonic()
    total = arb(0)
    for j in range(-m, rr+1):
        r = (j*ball(h)).exp()
        t = r/n
        sequence = (-first*t).exp()*(right.evaluate(t)-left.evaluate(t))
        total += r*r*sequence/ball(delta*n*n)
    value = ball(h)*total
    analytic = sum(errors.values(), arb(0))
    check(value.is_finite(), 'finite_Arb_acquisition')
    check(value.rad()+analytic < arb(2)**(-p), 'complete_directed_radius_below_target')
    result = {
        'N': str(n), 'delta': str(delta), 'x': str(x), 'z': str(z),
        'p': p, 'bits': bits, 'nodes': m+rr+1,
        'levels': [len(left.levels), len(right.levels)],
        'value': value.str(max(48, ceil(p*.302)+18)),
        'analytic_radius': analytic.str(20),
        'arithmetic_radius': value.rad().str(20),
        'error_components': {key: val.str(20) for key, val in errors.items()},
        'K_bits': k.bit_length(), 'seconds': round(time.monotonic()-started, 6),
    }
    return value, analytic, result


@lru_cache(None)
def reference_tail(phase, n):
    phase = F(phase) % 1
    q = phase.denominator
    return sum((ball(b((n+r)*phase))*arb(2).zeta(ball(F(n+r, q)))
                for r in range(1, q+1)), arb(0))/q**2


def phase_tests():
    ctx.prec = 768
    for start in [1, 2, 7, 10**40+3]:
        for length in [1, 2, 9, 23]:
            for q in range(1, 12):
                for a in range(q):
                    if gcd(a, q) != 1:
                        continue
                    phase = F(a, q)
                    ev = FiniteBernoulli(length, start, phase)
                    for t in [ball(F(1, 16)), arb(2).log()]:
                        value = ev.evaluate(t)
                        direct = sum((ball(b((start+j)*phase))*(-j*t).exp()
                                      for j in range(length)), arb(0))
                        check(value.overlaps(direct), 'shifted_jet_vs_literal_finite_source')
    # Literal evidence that omitting the phase multiplier changes the answer.
    check(b(F(2, 5)) != b(0), 'outside_phase_omission_countercontrol')


def scale_plan():
    source = HERE.parent/'r529/review/scale_review.json'
    saved = json.loads(source.read_text())
    a, q = map(int, saved['minimum_fraction'])
    delta = F(*map(int, saved['physical_phase_width']))
    n = ceil(1/(2*delta))
    cap = F(1, 2*q*q)
    # Requested absolute accuracy safely below the specified profile cap.
    p = (2*q*q).bit_length()+4
    h, m, rr, k, errors = schedule(n, delta, p)
    x, z = F(a, q)-delta/2, F(a, q)+delta/2
    levels = [len(FiniteBernoulli(k-n, n+1, s).levels) for s in [x, z]]
    check(arb(2)**(-p) < ball(cap)/16, 'saved_box_plan_budget_below_profile_cap')
    return {
        'scope': 'saved box-width diagnostic, not an acquired actual endpoint pair',
        'input_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'q_digits': len(str(q)), 'N_bits': n.bit_length(), 'p': p,
        'nodes': m+rr+1, 'levels': levels, 'K_bits': k.bit_length(),
        'analytic_radius': sum(errors.values(), arb(0)).str(20),
        'profile_cap': ball(cap).str(20), 'executed': False,
    }


def main():
    phase_tests()
    acquisitions = []
    for n, a, p in [(99, 1, 32), (100, 1, 40), (101, 1, 32), (100, 2, 40)]:
        delta = F(1, 2*n)
        x, z = F(a, 3)-delta/2, F(a, 3)+delta/2
        value, radius, row = acquire(x, z, n, delta, p)
        ref = (reference_tail(z, n)-reference_tail(x, n))/ball(delta)
        check((value+arb(0, radius.upper())).contains(ref),
              'complete_Hurwitz_tail_inside_compressed_certificate')
        check((value-radius > 0) if (n == 100 and a == 1)
              else (value+radius < 0), 'certified_literal_source_sign')
        row['reference'] = ref.str(40)
        acquisitions.append(row)
    # An enormous actual original-cutoff index, with its literal nearby endpoints.
    n = 10**20
    delta = F(1, 2*n)
    x, z = F(1, 3)-delta/2, F(1, 3)+delta/2
    value, radius, row = acquire(x, z, n, delta, 128, bits=1536)
    correction, peano = ball(F(2, 9*n)), ball(F(99, 16*n*n))
    check(abs(value-correction)+radius < peano,
          'huge_original_cutoff_inside_independent_shifted_Euler_certificate')
    check(value-radius > 0, 'huge_original_cutoff_positive_signed_tail')
    row['Euler_center'] = correction.str(40)
    row['Euler_radius'] = peano.str(20)
    acquisitions.append(row)
    ctx.prec = 768
    plan = scale_plan()
    result = {'supporting_assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
              'acquisitions': acquisitions, 'physical_diagnostic_plan': plan,
              'scope': 'written-mathematics diagnostics; no Lean or physical-root acceptance'}
    (HERE/'scaled_paired_tail.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
