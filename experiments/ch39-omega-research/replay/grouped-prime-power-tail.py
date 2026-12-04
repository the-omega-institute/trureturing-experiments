"""Replay the grouped prime-power certificate at U = T/32 using Python 3."""

from fractions import Fraction as F
from math import factorial, isqrt

PRIMES = (150001, 150011, 160001, 160009, 194483,
          194507, 234259, 234271, 279847, 279857)
SIGNS = (1, -1, -1, 1, 1, -1, -1, 1, 1, -1)
X = 300000**12
H = F(1, 4 * (X + 1))
U = 250 * (X + 1)
SCALE = 10**70


def bracket(value):
    lower = value.numerator // value.denominator
    upper = -(-value.numerator // value.denominator)
    return lower, upper


def coefficients():
    def weight(k, j):
        return sum(F(m, k**m - 1) for m in (8 + j, 12 + j))

    original = [[weight(k, j) for j in range(5)] for k in range(20, 24)]
    rows = [row[:4] + [-row[4]] for row in original]
    for j in range(4):
        pivot = next(i for i in range(j, 4) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [entry / rows[j][j] for entry in rows[j]]
        for i, row in enumerate(rows):
            if i != j:
                rows[i] = [entry - row[j] * value
                           for entry, value in zip(row, rows[j])]
    result = [row[-1] for row in rows] + [F(1)]
    assert all(sum(a * b for a, b in zip(row, result)) == 0 for row in original)
    return result


def prime_groups():
    weights = coefficients()
    root_scale, output_scale = 10**58, 10**72
    lo, hi, absolute, pole = ([0] * 12 for _ in range(4))
    for p, sign in zip(PRIMES, SIGNS):
        s = isqrt(p)
        assert p > 1 and all(p % d for d in range(2, s + 1))
        radicand = p * root_scale**4
        root = isqrt(isqrt(radicand))
        assert root**4 <= radicand < (root + 1)**4
        x_lo, x_hi = F(root_scale, root + 1), F(root_scale, root)
        for i in range(12):
            r = i + 1
            terms = [sorted((c * x_lo**(r * m), c * x_hi**(r * m)))
                     for j, c in enumerate(weights) for m in (8 + j, 12 + j)]
            lower, upper = map(sum, zip(*terms))
            assert 0 < lower <= upper
            p_lo, p_hi = sorted((sign * lower / r, sign * upper / r))
            lo_i, _ = bracket(output_scale * p_lo)
            _, hi_i = bracket(output_scale * p_hi)
            lo[i] += lo_i
            hi[i] += hi_i
            absolute[i] += bracket(output_scale * upper * (s + 1)**r / (22 * r))[1]
            pole[i] += bracket(output_scale * upper * p**r / (22 * r))[1]
    return tuple([F(entry, output_scale) for entry in row]
                 for row in (lo, hi, absolute, pole))


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def negate(x):
    return -x[1], -x[0]


def multiply(x, y):
    products = [a * b for a in x for b in y]
    return min(products) // SCALE, -(-max(products) // SCALE)


def scale(x, factor):
    a, b = sorted(factor * entry for entry in x)
    return bracket(a)[0], bracket(b)[1]


def fixed(value):
    return bracket(SCALE * value)


def series(x, start, terms, stride):
    # Evaluate the alternating Taylor series on the input interval.
    term = (SCALE, SCALE) if start == 0 else x
    total = term
    power = x if stride == 1 else multiply(x, x)
    for degree in range(start + stride, start + stride * terms, stride):
        divisor = degree if stride == 1 else degree * (degree - 1)
        term = scale(multiply(power, term), F(-1, divisor))
        total = add(total, term)
    # The first omitted term has magnitude below one fixed-point unit.
    return total[0] - 1, total[1] + 1


def integrand(x):
    z = x*x / (1 - x*x)
    if z >= 200:
        return scale((-1, 1), 1 / x)
    exponential = series(fixed(z / 256), 0, 65, 1)
    for _ in range(8):
        exponential = multiply(exponential, exponential)
    angle = fixed(F(125, 128) * x)
    sine = series(angle, 1, 33, 2)
    cosine = series(angle, 0, 33, 2)
    for _ in range(6):
        sine, cosine = (scale(multiply(sine, cosine), 2),
                        add(multiply(cosine, cosine), negate(multiply(sine, sine))))
    return scale(multiply(exponential, sine), 1 / x)


def quadrature():
    order, panels = 36, 1200
    nodes = [F(2*j + 1 - order, order) for j in range(order)]
    weights = []
    for node in nodes:
        # Integrate the Lagrange basis polynomial exactly.
        basis = [F(1)]
        for other in nodes:
            if node != other:
                basis = [-other * a + b
                         for a, b in zip(basis + [F(0)], [F(0)] + basis)]
        integral = sum(2 * basis[i] / (i + 1) for i in range(0, order, 2))
        denominator = sum(a * node**i for i, a in enumerate(basis))
        weights.append(integral / denominator)
    for i in range(order):
        moment = F(2, i + 1) if i % 2 == 0 else F(0)
        assert sum(w * x**i for w, x in zip(weights, nodes)) == moment
    result = (0, 0)
    for i in range(panels):
        for node, weight in zip(nodes, weights):
            x = (2*i + 1 + node) / (2 * panels)
            result = add(result, scale(integrand(x), weight / (2 * panels)))
    remainder = F(375, 2) * F(144, 2 * panels)**order
    return F(result[0], SCALE) - remainder, F(result[1], SCALE) + remainder


def pi_interval():
    def arctangent(k):
        terms = 64
        lower = sum(F((-1)**j, (2*j + 1) * k**(2*j + 1)) for j in range(terms))
        return lower, lower + F(1, (2*terms + 1) * k**(2*terms + 1))

    a, b = arctangent(5), arctangent(239)
    return 16*a[0] - 4*b[1], 16*a[1] - 4*b[0]


def main():
    e_lo = F(1359, 500)
    assert e_lo < sum(F(1, factorial(k)) for k in range(7))
    assert sum(F(1, factorial(k)) for k in range(5)) + F(1, 100) < F(11, 4)
    assert F(11, 4)**11 < min(PRIMES)
    assert 2*U < e_lo**161 and e_lo**200 > SCALE and H*U == F(125, 2)
    assert all(factorial(n) > SCALE for n in (65, 66, 67))

    p_lo, p_hi, absolute, pole = prime_groups()
    # Translation on the near and far regions, prime coefficient, continuous terms.
    errors = [F(0)] * 4
    for r, (lower, upper, mass) in enumerate(zip(p_lo, p_hi, absolute), 1):
        largest = max(PRIMES)**r
        band = F(1, 2 * (largest + 1))
        assert H + band < F(1, largest + 1)
        assert band*U > 1 and U - 4 >= 16 and 3*U + 12 < 4*U
        errors[0] += F(96, 15625) * 4 * H * mass * 1100 * (6 / band + 2)
        errors[1] += F(64, 3) * 10**6 * mass / (band*U/2)**3
        errors[2] += 4 * H * max(abs(lower), abs(upper)) / band
        errors[3] += 4 * (isqrt(largest + 1) + 1) * 4 * H * mass * 109
    limits = (F(5733, 10**64), F(7158, 10**67), F(4343, 10**68), F(2690, 10**80))
    assert all(error < limit for error, limit in zip(errors, limits))
    assert sum(errors) < F(6, 10**61)

    q_lo, q_hi = quadrature()
    pi_lo, pi_hi = pi_interval()
    assert q_lo > 0 and pi_lo > 3
    factor_lo, factor_hi = 1 - 2*q_hi/pi_lo, 1 - 2*q_lo/pi_hi
    assert factor_hi < 0 and sum(p_lo) > 0
    lower = -factor_hi * sum(p_lo) - sum(errors)
    upper = -factor_lo * sum(p_hi) + sum(errors)
    refined_lo = F(2731879038729397618745629725385244796, 10**66)
    refined_hi = F(2731879038729397618745629725385253362, 10**66)
    assert refined_hi - refined_lo == F(8566, 10**66)
    assert refined_lo < lower <= upper < refined_hi
    tail_lo = F(2731879038729397618745629725382, 10**60)
    tail_hi = F(2731879038729397618745629725389, 10**60)
    assert tail_lo < lower <= upper < tail_hi
    continuous = 16 * H * sum(pole) + 8 * H * sum(absolute)
    closed_lo = -sum(p_hi) - continuous - tail_hi
    closed_hi = -sum(p_lo) + continuous - tail_lo
    assert F(-9070752, 10**31) < closed_lo <= closed_hi < F(-9070751, 10**31)
    print("Tail endpoints at scale 10^66:", bracket(lower * 10**66)[0],
          bracket(upper * 10**66)[1])
    print("Closed-window endpoints at scale 10^37:", bracket(closed_lo * 10**37)[0],
          bracket(closed_hi * 10**37)[1])


if __name__ == "__main__":
    main()
