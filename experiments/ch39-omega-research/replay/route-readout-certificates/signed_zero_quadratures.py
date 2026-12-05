"""Enclose the width-one signed-zero clock quadratures and first-height bias."""
import hashlib
import sys
from fractions import Fraction
from pathlib import Path
from flint import arb, arb_series, ctx


def exact_marginals():
    masses = (Fraction(1, 2), Fraction(1, 3), Fraction(1, 6))
    bias = (Fraction(1, 2), Fraction(-1, 3), Fraction(1, 4))
    states = [(k, sign) for k in range(len(masses)) for sign in (-1, 1)]

    def mass(k, s, l, t):
        redraw = Fraction(1, 2) + s * bias[k]
        direct = Fraction(1, 4) - s * bias[k] / 2
        reflected = Fraction(1, 4) - s * bias[k] / 2
        p = redraw * masses[l] / 2
        if k == l:
            p += direct if t == s else reflected
        return masses[k] * p / 2

    for k, s in states:
        assert sum(mass(k, s, l, t) for l, t in states) == masses[k] / 2
        assert sum(mass(l, t, k, s) for l, t in states) == masses[k] / 2
    assert mass(0, 1, 1, 1) != mass(1, 1, 0, 1)


def certify(path):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == '3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632'
    ctx.prec = 150
    s = arb(3) / 2
    zeta = arb_series([s, 1], 2).zeta()
    normalization = 1/s + 1/(s-1) - arb.pi().log()/2 + (s/2).digamma()/2 + zeta[1]/zeta[0]
    a = arb(2).log() / 3
    mass_sum, x, y = arb(0), arb(0), arb(0)
    heights = [arb(row.decode().strip(), '0.000000003')
               for row in data.splitlines()[:10_000]]
    for height in heights:
        mass = 2 / ((1 + height**2)*normalization)
        mass_sum += mass
        x += mass*(height*a).cos()
        y += mass*(2*height*a).cos()
    tail = (1-mass_sum).upper()
    assert tail < arb('.006')
    x += arb(0, tail)
    y += arb(0, tail)
    assert abs(x) < arb('.144') and 1 + y - 2*x*x > arb('1.094')
    bound = arb('1.094') - 2*arb('.44')*(arb('.44') + 2*arb('.144'))
    assert bound > arb('.44')

    first, second = heights[:2]
    first_mass = 2 / ((1+first**2)*normalization)
    multiplier = x - (first*a).cos()
    separation = first_mass * (first*a/2).sin() * multiplier
    assert arb('.1829') < separation < arb('.1855')
    duration = arb(10)
    response = 1 - ((duration*first).sin()/(duration*first))**2
    leakage = (2*(1-first_mass)*(1+abs(x)) /
               ((duration*(second-first))**2*first_mass*abs(multiplier)*response))
    assert leakage < arb('.002063')
    print('Two-readout gap interval:', separation.lower(), separation.upper())
    print('First-height deterministic bias bound:', leakage.upper())


if __name__ == '__main__':
    exact_marginals()
    certify(Path(sys.argv[1]))
