"""Independent finite checks of the complete signed Bernoulli secant.

Literal period polynomials and Hurwitz zeta provide independent references.
The earlier r534 evaluator is checked as a reusable library, not a reference.
This program supplies numerical diagnostics, not Lean/kernel acceptance.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from math import floor, gcd
from pathlib import Path
import hashlib
import json
import sys

from flint import arb, ctx

assert sys.version_info >= (3, 12)
sys.dont_write_bytecode = True
ctx.prec = 384
HERE = Path(__file__).resolve().parent
COUNTS = Counter()


def check(ok, label):
    assert ok, label
    COUNTS[label] += 1


def ball(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def bernoulli(x):
    v = F(x) - floor(x)
    return v*v - v + F(1, 6)


@lru_cache(None)
def coefficients(phase):
    phase = F(phase) % 1
    return tuple(bernoulli(n*phase) for n in range(1, phase.denominator+1))


def literal_source(phase, t):
    coeff = coefficients(F(phase) % 1)
    q = (-t).exp()
    poly = arb(0)
    for c in reversed(coeff):
        poly = poly*q + ball(c)
    return q*poly / (-(-len(coeff)*t).expm1())


@lru_cache(None)
def hurwitz_phi(phase):
    phase = F(phase) % 1
    size = phase.denominator
    return sum((ball(c)*arb(2).zeta(ball(F(n, size)))
                for n, c in enumerate(coefficients(phase), 1)), arb(0))/size**2


def unique_integer(value):
    result = value.unique_fmpz()
    assert result is not None, value
    return int(result)


def schedule(delta, p):
    assert 0 < delta <= 1 and p >= 1
    aa = -ball(delta).log()
    bb = aa+2
    kk = 1 if delta == 1 else unique_integer((bb.log()/arb(2).log()).ceil())
    ell = F(8, p+kk+16)
    mm = unique_integer(((aa+(p+10)*arb(2).log())/ball(ell)).ceil())
    rr = unique_integer((arb(2*(p+12)).log()/ball(ell)).ceil())
    tt = (rr*ball(ell)).exp()
    errors = {
        'strip': 8*bb / ((2*arb.pi()**2/(3*ball(ell))).exp()-1),
        'left': (-mm*ball(ell)).exp()/ball(4*delta),
        'right': 3*(tt+1)*(-tt).exp(),
    }
    check(tt >= 2, 'right_monotonicity_threshold')
    check(errors['strip'] < arb(2)**(-p-12), 'strip_schedule_margin')
    check(errors['left'] <= arb(2)**(-p-12), 'left_schedule_margin')
    check(errors['right'] < arb(2)**(-p-18), 'right_schedule_margin')
    check(sum(errors.values(), arb(0)) < arb(2)**(-p-10),
          'complete_analytic_schedule')
    return ell, mm, rr, kk, errors


def acquisition(x, z, p):
    delta = z-x
    ell, mm, rr, kk, errors = schedule(delta, p)
    total = arb(0)
    for j in range(-mm, rr+1):
        t = (j*ball(ell)).exp()
        total += t*t*(literal_source(z, t)-literal_source(x, t))/ball(delta)
    value = ball(ell)*total
    analytic = sum(errors.values(), arb(0))
    reference = (hurwitz_phi(z)-hurwitz_phi(x))/ball(delta)
    certified = value+arb(0, analytic.upper())
    check(certified.contains(reference), 'full_secant_contains_Hurwitz_reference')
    check(value.rad()+analytic < arb(2)**(-p), 'complete_total_radius')
    return {
        'x': str(x), 'z': str(z), 'delta': str(delta), 'p': p,
        'ell': str(ell), 'k': kk, 'M': mm, 'R': rr,
        'nodes': mm+rr+1,
        'value': value.str(45), 'reference': reference.str(45),
        'analytic_radius': analytic.str(20),
        'arithmetic_radius': value.rad().str(20),
        'error_components': {key: val.str(20) for key, val in errors.items()},
    }


def prior_evaluator_check():
    source = HERE.parents[1]/'r534/scaled_paired_tail.py'
    spec = spec_from_file_location('r534_prior_library', source)
    library = module_from_spec(spec)
    spec.loader.exec_module(library)
    ctx.prec = 384
    for size in range(1, 20):
        for numerator in range(size):
            if gcd(numerator, size) != 1:
                continue
            phase = F(numerator, size)
            evaluator = library.FiniteBernoulli(size, 1, phase)
            for t in [ball(F(1, 64)), ball(F(1, 2)), arb(3)]:
                compressed = (-t).exp()*evaluator.evaluate(t)/(-(-size*t).expm1())
                check(compressed.overlaps(literal_source(phase, t)),
                      'r534_start_one_whole_period_vs_literal')
    phase, t = F(1, 5), arb(2).log()
    q = (-t).exp()
    wrong = sum((ball(bernoulli(j*phase))*q**j for j in range(5)), arb(0))
    wrong *= q/(1-q**5)
    check(not wrong.overlaps(literal_source(phase, t)),
          'unrotated_start_zero_countercontrol')
    start_zero = sum((ball(bernoulli(j*phase))*q**j for j in range(5)), arb(0))
    corrected = start_zero/(1-q**5)-ball(F(1, 6))
    check(corrected.overlaps(literal_source(phase, t)),
          'correct_start_zero_conversion')
    return hashlib.sha256(source.read_bytes()).hexdigest(), library.FiniteBernoulli


def bbls_reference(numerator, denominator, delta):
    pi = arb.pi()
    kappa = (2*pi).log()-arb.const_euler()
    vv = sum((ball(F((j*numerator) % denominator, denominator))
              *(j*pi/denominator).cot() for j in range(1, denominator)), arb(0))
    main = (ball(delta).log()+pi*vv+2*arb(denominator).log()+kappa-1)/denominator
    main -= ball(delta)/2
    radius = 7*pi*pi/81*denominator**3*ball(delta)**2
    return main, radius, vv


def compressed_fixture(evaluator_class, x, z, p, symmetric=False):
    ctx.prec = 2048
    delta = z-x
    ell, mm, rr, kk, errors = schedule(delta, p)
    sizes = [phase.denominator for phase in [x, z]]
    evaluators = [evaluator_class(size, 1, phase) for phase, size in zip([x, z], sizes)]
    total = arb(0)
    for j in range(-mm, rr+1):
        t = (j*ball(ell)).exp()
        sources = [(-t).exp()*ev.evaluate(t)/(-(-size*t).expm1())
                   for size, ev in zip(sizes, evaluators)]
        total += t*t*(sources[1]-sources[0])/ball(delta)
    value = ball(ell)*total
    analytic = sum(errors.values(), arb(0))
    certificate = value+arb(0, analytic.upper())
    check(value.rad()+analytic < arb(2)**(-p), 'tiny_fixture_complete_total_radius')
    result = {
        'x': str(x), 'z': str(z), 'delta': str(delta), 'p': p,
        'arb_bits': ctx.prec, 'ell': str(ell), 'k': kk,
        'M': mm, 'R': rr, 'nodes': mm+rr+1,
        'euclidean_levels': [len(ev.levels) for ev in evaluators],
        'value': value.str(60), 'analytic_radius': analytic.str(25),
        'arithmetic_radius': value.rad().str(25),
    }
    if symmetric:
        check(x == -z, 'tiny_fixture_exact_phase_symmetry')
        check(certificate.contains(arb(0)), 'tiny_fixture_contains_exact_symmetric_zero')
        result['reference'] = '0 by Phi(-x)=Phi(x)'
    else:
        main, radius, vv = bbls_reference(x.numerator, x.denominator, delta)
        check(vv.overlaps(-1/(3*arb(3).sqrt())), 'literal_q_three_Vassiounine_normalization')
        check(certificate.contains(main+arb(0, radius.upper())),
              'tiny_fixture_contains_independent_primary_BBLS_enclosure')
        check(value+analytic < 0, 'tiny_fixture_signed_secant_negative')
        result['BBLS_main'] = main.str(60)
        result['BBLS_remainder_bound'] = radius.str(25)
    return result


def bbls_controls():
    delta_phi_half = hurwitz_phi(F(1, 2))-hurwitz_phi(F(0))
    check(delta_phi_half.overlaps(-arb.pi()**2/32),
          'exact_DeltaPhi_half_countercontrol')
    check(abs(delta_phi_half) > ball(F(1, 4)),
          'complete_DeltaPhi_quarter_bound_refuted')
    negative_mass = F(1, 54)
    positive_mass = F(14, 27)
    check(negative_mass+positive_mass == F(29, 54),
          'exact_BBLS_absolute_kernel_mass')
    check((1+2*(negative_mass+positive_mass))*F(1, 24) == F(7, 81),
          'safe_BBLS_cubic_coefficient')
    for numerator, denominator in [(0, 1), (1, 3), (2, 5), (3, 7)]:
        delta = F(1, 10*denominator)
        phase = F(numerator, denominator)
        full_secant = (hurwitz_phi(phase+delta)-hurwitz_phi(phase))/ball(delta)
        main, radius, _ = bbls_reference(numerator, denominator, delta)
        check(abs(full_secant-main) < radius,
              'primary_BBLS_complete_remainder_vs_Hurwitz')
    return {
        'DeltaPhi_half': '-pi^2/32',
        'uniform_DeltaPhi_bound': 'pi^2/24',
        'integral_v_abs_3v_minus_one': '29/54',
        'safe_secant_remainder': '(7*pi^2/81)*q^3*delta^2',
        'primary': 'BBLS arXiv:math/0306251v1, p35 Proposition 77',
        'primary_pdf_sha256': '4c786619a6d2a81b1de6808f489a8a4f8c85de42d4a50d5c20f58f4a518fd9f9',
        'reciprocal_remainder_anchor': 'modular inverse of p modulo q',
        'reciprocal_arguments': '1/(q^2*t) and 1/(q^2*u)',
    }


def main():
    prior_sha, evaluator_class = prior_evaluator_check()
    ctx.prec = 384
    for exponent in [*range(17), 32, 64, 128, 256, 512]:
        for p in range(1, 65):
            schedule(F(1, 2**exponent), p)
    cases = [
        (F(0), F(1), 1),
        (F(0), F(1, 2), 16),
        (F(1, 2), F(1), 16),
        (F(-1, 20), F(1, 20), 24),
        (F(1, 7), F(3, 7), 24),
        (F(11, 12), F(13, 12), 24),
        (F(-2, 9), F(5, 9), 8),
        (F(1, 3), F(7, 20), 24),
    ]
    acquisitions = [acquisition(*case) for case in cases]
    bbls = bbls_controls()
    tiny = [compressed_fixture(evaluator_class, F(1, 3), F(1, 3)+F(1, 10**50), 48),
            compressed_fixture(evaluator_class, -F(1, 2*10**100),
                               F(1, 2*10**100), 48, symmetric=True)]
    lower_a = arb('1.66')*arb(10)**4055
    check(lower_a.log()/arb(2).log() > 13471, 'gap_requires_k_at_least_13472')
    check(lower_a.log()/arb(2).log() < 13472, 'gap_logarithm_bracket')
    result = {
        'scope': 'Independent written-analysis diagnostics; no Lean and no actual-root acquisition',
        'python': sys.version.split()[0], 'main_arb_bits': 384, 'tiny_fixture_arb_bits': 2048,
        'supporting_assertions': sum(COUNTS.values()), 'counts': dict(COUNTS),
        'schedule_pairs': 22*64, 'acquisitions': acquisitions,
        'BBLS_primary_controls': bbls, 'tiny_fixtures': tiny,
        'r534_evaluator_sha256': prior_sha,
        'conditional_root_gap': {
            'premise': 'log(1/delta) > 1.66e4055',
            'k_minimum': 13472, 'ell_maximum_p_at_least_one': '8/13489',
            'node_count_strict_lower_bound': '2.7989675e4058',
            'actual_root_acquisition': False,
        },
    }
    (HERE/'independent_secant_review.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
