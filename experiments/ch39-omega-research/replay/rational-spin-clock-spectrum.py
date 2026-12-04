from pathlib import Path
from runpy import run_path

import sympy as sp
from mpmath import iv


def exact_interval(value):
    value = sp.Rational(value)
    return iv.mpf(int(value.p)) / iv.mpf(int(value.q))


def evaluate(polynomial, interval):
    value = iv.mpf(0)
    for coefficient in polynomial.all_coeffs():
        value = value * interval + exact_interval(coefficient)
    return value


def root_spectrum(branch_length=3):
    cases = {2: 'rational-spin-shared-triangles.py', 3: 'rational-spin-two-squares.py'}
    proof = run_path(str(Path(__file__).with_name(cases[branch_length])))
    q_sum = [sp.Rational(x + y) for x, y in zip(proof['left'], proof['right'])]
    z = sp.Symbol('z')
    previous, chain = 1, 2 - z
    for _ in range(branch_length - 2):
        previous, chain = chain, (2 - z)*chain - previous
    diagonal = (3 - z) * chain - 2 * previous
    denominator = sp.Poly(diagonal**2 - (chain + q_sum[0])**2 - sum(x**2 for x in q_sum[1:]), z)
    numerator = sp.Poly(chain * diagonal, z)

    # The endpoint compression of (L/6 - zI)^(-1) is numerator / denominator.
    assert denominator.degree() == 2*branch_length and sp.gcd(denominator, numerator).degree() == 0
    isolating_intervals = denominator.intervals(eps=sp.Rational(1, 10**42))
    assert len(isolating_intervals) == 2*branch_length
    poles = []
    masses = []
    for (lo, hi), multiplicity in isolating_intervals:
        assert multiplicity == 1 and sp.Rational(1, 1350) < lo <= hi < 6
        pole = iv.mpf([exact_interval(lo).a, exact_interval(hi).b])
        mass = -evaluate(numerator, pole) / evaluate(denominator.diff(), pole)
        assert mass.a > 0 and mass.b < 1
        poles.append(6 * pole)
        masses.append(mass)
    assert 1 in sum(masses)
    assert 18 in sum(energy * weight for energy, weight in zip(poles, masses))
    return denominator, poles, masses


if __name__ == '__main__':
    iv.dps = 50
    denominator, poles, masses = root_spectrum()
    print('Cleared characteristic polynomial of L/6:', denominator.clear_denoms()[1].primitive()[1].as_expr())
    for energy, weight in zip(poles, masses):
        print('Energy:', float(energy.mid), 'root mass:', float(weight.mid))
    print('All six intervals, root mass normalization, and first energy moment verified.')
