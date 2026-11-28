"""Exact circle harmonics of a common-phase charged site and neutral copies."""
from fractions import Fraction
from math import gcd


def multiply(p, q):
    result = {}
    for j, a in p.items():
        for k, b in q.items():
            result[j+k] = result.get(j+k, 0) + a*b
    return {k: a for k, a in result.items() if a}


def chebyshev_modes(max_order):
    # X = (v+v^{-1})/2, v = exp(i(3 theta-phi)).
    twice_x = {1: 1, -1: 1}
    old = {0: 2}
    current = twice_x.copy()
    for k in range(1, max_order+1):
        assert current == {-k: 1, k: 1}
        following = multiply(twice_x, current)
        for exponent, coefficient in old.items():
            following[exponent] = following.get(exponent, 0) - coefficient
        old, current = current, {j: a for j, a in following.items() if a}


def read_density(moment, phi_sign, n, a, b):
    # phi_sign = +1 or -1 for phase zero or pi, respectively.
    weight = {0: 1}
    partition = {0: a, 1: b*phi_sign, -1: b*phi_sign}
    for _ in range(n):
        weight = multiply(weight, partition)
    return sum(v*moment.get(3*j-1, 0) for j, v in weight.items())


def main():
    chebyshev_modes(100)
    # 1 + 2 eps (cos(2 theta) - cos(4 theta)) with eps=1/8.
    eps = Fraction(1, 8)
    moments = {0: 1, 2: eps, -2: eps, 4: -eps, -4: -eps}
    for n in range(13):
        for sign in (1, -1):
            assert read_density(moments, sign, n, 5, 1) == 0
    # At phi=pi/2 the first angular row, divided by i, is -2 eps.
    assert -moments[2]+moments[-4] == -2*eps
    for limit in range(1, 41):
        period = limit+1
        for step in range(1, period):
            if gcd(step, period) == 1:
                residues = {k*step % period for k in range(1, limit+1)}
                assert residues == set(range(1, period))
    print("Chebyshev modes through order 100, resonant zero readings through order 12,")
    print("and optimal finite angular separations through order 40 verified.")


if __name__ == "__main__":
    main()
