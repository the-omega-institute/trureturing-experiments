"""Replay the radial pole coefficients and the uniform resonant sampling rule."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import cos, isclose, pi, sin
from pathlib import Path
from runpy import run_path


def term_list_sum(*groups):
    result = defaultdict(Q)
    for terms in groups:
        for (q_power, lag_power, trig), coefficient in terms.items():
            result[q_power, lag_power, trig] += coefficient
    return {term: value for term, value in result.items() if value}


def differentiate(terms, kappa):
    result = defaultdict(Q)
    for (q_power, lag_power, trig), coefficient in terms.items():
        result[q_power + 1, lag_power, trig] -= q_power * coefficient
        result[q_power, lag_power + 1, trig] -= lag_power * coefficient
        other, slope = ('sin', -kappa) if trig == 'cos' else ('cos', kappa)
        result[q_power, lag_power, other] += slope * coefficient
    return {term: value for term, value in result.items() if value}


def multiply(terms, coefficients):
    result = defaultdict(Q)
    for (q_power, lag_power, trig), coefficient in terms.items():
        for (q_offset, lag_offset), value in coefficients.items():
            result[q_power + q_offset, lag_power + lag_offset, trig] += value * coefficient
    return {term: value for term, value in result.items() if value}


def stress_terms(source_time, kappa, gamma, slope, integral):
    s = source_time
    # q=1/t and R=1/(t-s). Each key gives the powers of q and R.
    covariance = {(0, 0): slope * s, (0, 1): integral - gamma / s,
                  (1, 1): gamma, (0, 2): -gamma}
    b = {(1, 1, 'cos'): Q(180), (1, 1, 'sin'): 2 * (integral - gamma / s) / kappa,
         (2, 1, 'sin'): 2 * gamma / kappa, (1, 2, 'sin'): -2 * gamma / kappa}
    trace = term_list_sum(differentiate(differentiate(b, kappa), kappa),
                          multiply(b, {(0, 0): kappa**2}))
    vacuum_energy = {(1, 2, 'cos'): Q(90), (2, 1, 'cos'): Q(90),
                     (0, 1, 'cos'): -30 * kappa**2, (1, 1, 'sin'): 90 * kappa}
    avg_subterms = {(1, 0): -slope * s, (1, 2): -gamma, (3, 0): gamma,
                    (0, 0): slope / 2 + gamma / s**3}
    derivative_subterms = {(0, 0): -slope * s + gamma / s**2}
    avg = {(0, 1, 'sin'): 1 / kappa}
    avg_prime = {(0, 1, 'cos'): Q(1), (0, 2, 'sin'): -1 / kappa}
    energy = term_list_sum(
        vacuum_energy,
        multiply(avg, avg_subterms),
        multiply(multiply(avg, {(2, -1): Q(1)}), covariance),
        multiply(avg_prime, derivative_subterms),
        multiply(multiply(avg_prime, {(1, 0): s}), covariance),
    )
    return trace, energy


def highest_pole(terms):
    order = max(lag_power for q_power, lag_power, trig in terms)
    return {term: value for term, value in terms.items() if term[1] == order}


def evaluate(terms, t, s, phase):
    factors = {'cos': cos(phase), 'sin': sin(phase)}
    return sum(coefficient * factors[trig] / (t**q_power * (t-s)**lag_power)
               for (q_power, lag_power, trig), coefficient in terms.items())


def require(condition, description):
    if not condition:
        raise ValueError(description)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('trace', type=Path)
    parser.add_argument('energy', type=Path)
    parser.add_argument('vacuum', type=Path)
    args = parser.parse_args()
    digest = '9b9026c86c0311fb746bb57f623194ee0ada29007584fac7ce1637a05613ed2f'
    require(sha256(args.source.read_bytes()).hexdigest() == digest, 'pinned preceding replay')
    previous = run_path(str(args.source))
    for path, value in zip((args.trace, args.energy, args.vacuum), previous['SOURCES']):
        require(sha256(path.read_bytes()).hexdigest() == value, f'pinned kernel: {path}')

    kappa = Q(5, 4)
    for s in (Q(9, 4), Q(17, 7)):
        t0 = 7.0
        for state, gamma, slope, integral in (('vacuum', Q(0), Q(0), Q(0)),
                                             ('Gaussian coefficients', Q(1), Q(7, 3), Q(11, 4))):
            trace, energy = stress_terms(s, kappa, gamma, slope, integral)
            if gamma:
                expected_trace = {(1, 4, 'sin'): -12 * gamma / kappa}
                expected_energy = {(1, 4, 'sin'): gamma * s / kappa}
            else:
                expected_trace = {(1, 3, 'cos'): Q(360)}
                expected_energy = {(1, 2, 'cos'): Q(90)}
            require(highest_pole(trace) == expected_trace, f'{state} highest trace pole')
            require(highest_pole(energy) == expected_energy, f'{state} highest energy pole')
            fixed_phase = float(kappa) * (t0 - float(s))
            for n in (0, 1, 2, 7, 15):
                t = t0 + n * pi / float(kappa)
                expected_trace_value = (-1)**n * previous['trace_kernel'](t, float(s), float(gamma),
                                                                          float(integral))
                expected_energy_value = (-1)**n * previous['energy_kernel'](t, float(s), float(gamma),
                                                                            float(slope), float(integral))
                require(isclose(evaluate(trace, t, s, fixed_phase), expected_trace_value,
                                rel_tol=1e-11, abs_tol=1e-13), f'{state} resonant trace')
                require(isclose(evaluate(energy, t, s, fixed_phase), expected_energy_value,
                                rel_tol=1e-11, abs_tol=1e-13), f'{state} resonant energy')
    print('Verified the four highest pole coefficients and uniform-grid phase substitution.')


if __name__ == '__main__':
    main()
