"""Exact feedforward and covariance checks for a calibrated mean-source clock."""

from fractions import Fraction as Q
from math import comb


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def scale(value, factor):
    return tuple(factor * x for x in value)


def tidal_readout():
    # τ=1, a_i=2; mode p=(1,2,2,0), q=(1,2,0,2) in π/4 units.
    sin_squared = (0, Q(1, 2), 1, Q(1, 2))
    p = (1, 2, 2, 0)
    q = (1, 2, 0, 2)

    def shell(angles):
        return sum(sin_squared[angle % 4] / Q(4) for angle in angles[1:]) - sin_squared[angles[0] % 4]

    total = tuple(a + b for a, b in zip(p, q))
    assert shell(p) == shell(q) == 0
    assert shell(total) == Q(-1, 2)
    # B=(0,0,1/4,-1/4) lies on one screen axis. The two ordered
    # cosine pairs supply a factor 1/2 before dividing by R².
    screen_difference = Q(1, 2) * (2 * Q(1, 4)**2)
    perturbation_difference = screen_difference / shell(total)
    electric_difference = perturbation_difference * sin_squared[total[0] % 4] / 2
    assert electric_difference == Q(-1, 16)


def two_sources():
    # At a=π/2, the phases for empirical means -1, 0, 1 are rational pairs.
    outcomes = {
        (-1, -1): (Q(0), Q(-1)),
        (-1, 1): (Q(1), Q(0)),
        (1, -1): (Q(1), Q(0)),
        (1, 1): (Q(0), Q(1)),
    }
    for correlation, expected in ((Q(0), Q(1, 4)), (Q(1, 3), Q(1, 3)), (Q(1), Q(1, 2))):
        law = {
            key: (1 - correlation) / 4 + (correlation / 2 if key[0] == key[1] else 0)
            for key in outcomes
        }
        assert sum(law.values()) == 1
        assert all(sum(key[j] * weight for key, weight in law.items()) == 0 for j in range(2))
        assert sum(key[0] * key[1] * weight for key, weight in law.items()) == correlation
        clock = (Q(0), Q(0))
        for key, weight in law.items():
            clock = add(clock, scale(outcomes[key], weight))
        assert clock[1] == 0
        assert (1 - clock[0]) / 2 == expected
    print("The calibrated two-register clock has errors 1/4, 1/3, and 1/2 under the three covariance fixtures.")


def product_overlap():
    # Perfect-square sample counts make the two hard Bernoulli parameters rational.
    for root in (1, 2, 4, 8):
        count = root**2
        p = Q(1, 2) + Q(1, 4 * root)
        plus = [comb(count, k) * p**k * (1 - p)**(count-k) for k in range(count+1)]
        minus = list(reversed(plus))
        overlap = sum(min(a, b) for a, b in zip(plus, minus))
        assert sum(plus) == sum(minus) == 1
        assert overlap >= Q(1, 2)
        assert (1 - Q(1, 4 * count))**count >= Q(3, 4)
    print("Exact binomial overlaps meet the independent-copy lower-bound premise.")


if __name__ == "__main__":
    tidal_readout()
    two_sources()
    product_overlap()
