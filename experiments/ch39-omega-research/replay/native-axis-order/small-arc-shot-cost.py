"""Finite Bernoulli experiments for two indistinguishable split means at a small angle."""
from fractions import Fraction as Q
from itertools import product

# orientation = 1 (direct), 0 (reverse), or 1/2 (fair, independently per trial).
ARMS = tuple(product((-1, 1), (Q(0), Q(1, 2), Q(1))))


def hit(cosine, sine, arm, z):
    sign, direct_weight = arm
    d = cosine + sign*sine
    return d*d/4 + direct_weight*(d*z + z*z)


def chi_square(p, q):
    return sum((a-b)**2/b for a, b in zip(p, q, strict=True))


def transcript(cosine, sine, policy, law):
    first, after_miss, after_hit = policy
    cells = [Q(0)]*4
    for weight, z in law:
        first_hit = hit(cosine, sine, first, z)
        for bit, (prob, second) in enumerate(((1-first_hit, after_miss), (first_hit, after_hit))):
            second_hit = hit(cosine, sine, second, z)
            cells[2*bit] += weight*prob*(1-second_hit)
            cells[2*bit+1] += weight*prob*second_hit
    assert sum(cells) == 1
    return cells


def verify(k):
    # tan(L/2)=1/k, so cos L, sin L and Z=sin²(L/2) are rational.
    c, s = Q(k*k-1, k*k+1), Q(2*k, k*k+1)
    Z = (1-c)/2
    p = (2*c+Z)/(4*(c+Z))
    middle, extremes = [(Q(1), Z/2)], [(1-p, Q(0)), (p, Z)]

    def mean(law, f):
        return sum(weight*f(z) for weight, z in law)

    def bernoulli_divergence(f):
        a, b = mean(middle, f), mean(extremes, f)
        return chi_square((a, 1-a), (b, 1-b))

    assert mean(middle, lambda z: c*z+z*z) == mean(extremes, lambda z: c*z+z*z)
    assert mean(extremes, lambda z: z*z)-Z*Z/4 == c*Z*Z/(4*(c+Z))
    for arm in ARMS:
        f = lambda z: hit(c, s, arm, z)
        assert mean(middle, f)-mean(extremes, f) == arm[0]*arm[1]*s*Z**2/(4*(c+Z))
    fresh = max(bernoulli_divergence(lambda z: hit(c, s, arm, z)) for arm in ARMS)
    pairs = max(chi_square(transcript(c, s, policy, middle), transcript(c, s, policy, extremes))
                for policy in product(ARMS, repeat=3))
    pure_k = bernoulli_divergence(lambda z: z*z)
    return fresh, pairs, pure_k


if __name__ == '__main__':
    previous = None
    for k in (16, 32, 64, 128):
        distances = verify(k)
        if previous is not None:
            ratios = [a/b for a, b in zip(previous, distances, strict=True)]
            assert 1024 < ratios[0] < 1150
            assert 256 < ratios[1] < 290
            assert 15 < ratios[2] < 16
            print(f'{k//2} to {k}: reciprocal information ratios',
                  *(f'{float(r):.4f}' for r in ratios))
        previous = distances
