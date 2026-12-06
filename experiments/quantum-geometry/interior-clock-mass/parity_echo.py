"""Thermal clock echo and an energy detector saturating at K quanta."""

from cmath import exp
from fractions import Fraction
from itertools import permutations
from math import acos, exp as real_exp, isclose, log, pi, sqrt


def history_readouts(columns, probabilities, angle, cutoff):
    """Compare U V|n> and V U|n> directly in the mode basis."""
    levels = range(len(probabilities))
    free = [exp(-1j * angle * n) for n in levels]
    echo = 0j
    one_step = 0j
    initial_meter = 0.0
    final_meter = 0.0
    work = 0.0
    for n, column in enumerate(columns):
        first_free = [free[n] * value for value in column]
        last_free = [free[m] * value for m, value in enumerate(column)]
        echo += probabilities[n] * sum(
            left.conjugate() * right for left, right in zip(last_free, first_free)
        )
        one_step += probabilities[n] * free[n].conjugate() * column[n]
        initial_meter += probabilities[n] * min(n, cutoff)
        for m, value in enumerate(column):
            weight = probabilities[n] * abs(value)**2
            final_meter += weight * min(m, cutoff)
            work += weight * (m - n)
    return one_step, echo, final_meter - initial_meter, work


def validate_cut_flows():
    """Finite-dimensional unitaries with long jumps and arbitrary phases."""
    size = 6
    q = Fraction(1, 2)
    p = [(1-q)*q**n/(1-q**size) for n in range(size)]
    coefficient = (1-q)/(1+q)
    # All deterministic permutations include both orientations of long cycles.
    for mapping in permutations(range(size)):
        for cutoff in (2, 4):
            change = sum(w * (min(m, cutoff)-min(n, cutoff))
                         for n, (m, w) in enumerate(zip(mapping, p)))
            odd = sum(w for n, (m, w) in enumerate(zip(mapping, p)) if (m-n) % 2)
            assert change >= coefficient * (odd - sum(p[cutoff:]))
    fourier = [[exp(2j*pi*m*n/size)/sqrt(size) for m in range(size)]
               for n in range(size)]
    _, echo, clipped, _ = history_readouts(fourier, p, pi, 4)
    assert abs(echo.imag) < 1e-13
    assert clipped >= float(coefficient) * ((1-echo.real)/2 - float(sum(p[4:])))


def sharp_parity_meter():
    q = Fraction(1, 2)
    cutoff = 6
    s = Fraction(3, 8)
    coefficient = (1-q)/(1+q)
    odd = (1-s*s)/2
    budget = coefficient * (odd-q**cutoff)
    assert budget == Fraction(53, 384)
    # The last two basis entries represent the geometric sum over identical
    # adjacent pairs above the meter range. Each such pair has the same action.
    p = [(1-q)*q**n for n in range(cutoff)]
    p.extend((q**cutoff/(1+q), q**(cutoff+1)/(1+q)))
    assert sum(p) == 1
    mix = float((odd-q**cutoff)/(1-q**cutoff))
    diagonal = sqrt(1-mix)
    # Below the cutoff, level 0 carries weight a and the other levels b.
    # Their relative phase fixes the single-step contrast independently.
    a = float(p[0])
    b = float(sum(p[1:cutoff]))
    phase = acos(((float(s)/diagonal)**2 - a*a - b*b)/(2*a*b))
    columns = []
    for n in range(len(p)):
        same = diagonal if n < cutoff else 0.0
        jump = sqrt(mix) if n < cutoff else 1.0
        scalar = (-1)**n * exp(1j * (0 if n == 0 else phase))
        column = [0j] * len(p)
        column[n] = scalar * same
        column[n ^ 1] = scalar * (jump if n % 2 == 0 else -jump)
        columns.append(column)
    for n, column in enumerate(columns):
        for m, other in enumerate(columns):
            gram = sum(x.conjugate()*y for x, y in zip(column, other))
            assert abs(gram - int(n == m)) < 1e-13
    single, echo, clipped, work = history_readouts(columns, p, pi, cutoff)
    assert isclose(abs(single), float(s))
    assert abs(echo - float(s*s)) < 1e-13
    assert isclose(clipped, float(budget))
    assert isclose(work, float(coefficient*odd))
    ceiling = Fraction(1, 10)
    floor = 1-2*q**cutoff-2*ceiling/coefficient
    assert floor == Fraction(59, 160)
    print(f"Single-step magnitude {abs(single):.9f}, signed echo {echo.real:.9f}")
    print(f"Clipped cost {budget}, full cost {coefficient*odd} quanta")
    print(f"At clipped cost <= 1/10 the signed echo is >= {floor} = {float(floor):.6f}")


def thermal_displacement(q, number_increase):
    """Sum number-state diagonal elements of a displacement using Laguerre polynomials."""
    previous = 0.0
    current = 1.0
    overlap = 0.0
    for n in range(80):
        overlap += (1-q) * q**n * real_exp(-number_increase/2) * current
        following = ((2*n+1-number_increase)*current - n*previous)/(n+1)
        previous, current = current, following
    # Each omitted diagonal element of a unitary has modulus at most one.
    assert q**80 < 1e-20
    return overlap


def force_echo():
    q = 0.5
    s = 3/8
    number_increase = -2*log(s)*(1-q)/(1+q)
    single = thermal_displacement(q, number_increase)
    echo = thermal_displacement(q, 4*number_increase)
    assert isclose(single, s) and isclose(echo, s**4)
    print(f"Fixed-force calibration: {number_increase:.9f} quanta, echo {echo:.9f}")


if __name__ == "__main__":
    validate_cut_flows()
    sharp_parity_meter()
    force_echo()
