"""Compare orbit overlaps, reduced denominators and rational-angle candidates exactly."""
from fractions import Fraction
from math import gcd


def hamilton(l, r):
    a, b, c, d = l
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def overlaps(t, depth):
    values = [Fraction(1), Fraction(0), Fraction(0), t]
    while len(values) <= depth:
        values.append(t*(values[-1]+values[-3])-values[-4])
    return values


def check_rational(depth):
    left = (1, 1, -7, -7)
    right_conjugate = (7, 7, -1, 1)
    t = Fraction(7, 25)
    expected = overlaps(t, depth)
    quat = (1, 0, 0, 0)
    frames = [(1, 0, 0, 0), (1, 0, 0, 0)]
    for step, overlap in enumerate(expected):
        assert Fraction(quat[0], 100**step) == overlap
        assert all(Fraction(v[0], 25**step) == overlap for v in frames)
        if step >= 3:
            assert overlap.denominator == 25**(step-2)
        quat = hamilton(hamilton(left, quat), right_conjugate)
        for i, signed in enumerate((24, -24)):
            a, b, c, d = frames[i]
            frames[i] = (7*c-signed*d, 25*a, 25*b, signed*c+7*d)
    assert overlaps(Fraction(0), 4)[-1] == -1
    assert all(overlaps(Fraction(t), 3)[-1] == t for t in (-1, 1))


def polynomial_division(numerator, denominator):
    """Divide ascending integer coefficients by a monic integer polynomial."""
    assert denominator[-1] == 1
    quotient = [0]*max(0, len(numerator)-len(denominator)+1)
    remainder = list(numerator)
    for i in reversed(range(len(quotient))):
        factor = remainder[i+len(denominator)-1]
        quotient[i] = factor
        for j, v in enumerate(denominator):
            remainder[i+j] -= factor*v
    return quotient, remainder[:len(denominator)-1]


def check_orders(limit):
    cyclotomics = {}
    pairs = set()
    trials = 0
    for order in range(1, limit+1):
        poly = [-1]+[0]*(order-1)+[1]
        for divisor in range(1, order):
            if order % divisor == 0:
                poly, remainder = polynomial_division(poly, cyclotomics[divisor])
                assert not any(remainder)
        cyclotomics[order] = poly
        traces = []
        for i in range(order):
            value = [0]*order
            value[i] += 1
            value[-i % order] += 1
            traces.append(polynomial_division(value, poly)[1])
        for i, first in enumerate(traces):
            for j, second in enumerate(traces):
                trials += 1
                if all(a+b == (-2 if k == 0 else 0) for k, (a, b) in enumerate(zip(first, second, strict=True))):
                    pairs.add((order//gcd(i, order), order//gcd(j, order)))
    assert pairs == {(2, 4), (3, 3), (4, 2)}
    return trials, sorted(pairs)


if __name__ == '__main__':
    check_rational(64)
    trials, pairs = check_orders(64)
    print('Exact quaternion and both oriented frames through lag 64.')
    print(f'{trials} ordered angle pairs across common orders 1–64. Primitive-order pairs {pairs}.')
