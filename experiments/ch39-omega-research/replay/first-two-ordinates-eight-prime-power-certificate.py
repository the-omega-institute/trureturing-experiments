"""Certify the first two positive zeta ordinates with windows of half bandwidth 64/25 < log 13.

Uses the frozen theorem D5/S3/Zeros/GRH.riemannHypothesis and the Guinand-Weil formula
S(H) = H(i/2) + (1/4 pi) int_R H D - (1/2 pi) sum_n Lambda(n) n^(-1/2) Hhat(log n),
D(u) = Re psi(1/4 + iu/2) - log pi.  Only the prime powers 2, 3, 4, 5, 7, 8, 9, 11 enter.
Run with Python and python-flint 0.9.0; an optional argument sets the Arb precision in bits."""
import sys
from math import comb, factorial

from flint import acb, arb, ctx, fmpq, fmpq_poly

BOXES = (
    ("14.134725139", "14.134725145"),
    ("21.022039636", "21.022039642"),
)
# Design roots in the variable y = u^2: exact decimal rationals, used only as polynomial coefficients.
ROOTS = (
    """
441.92615057408249032 625.54299689433105822 925.67308727389618655
1084.7182817881735564 1412.7207885869921338 1674.3415655956298892
1877.2352790946354067 2304.4945119782107032 2477.434405616833655
2805.8550027787954744 3186.1800004109266454 3522.1095984145372177
3700.5933259567257021 4240.6377484043406681 4505.2630171513371136
4850.5717914322158431 5214.5240729214649269 5806.8459579594913622
6248.0624304932402607 6960.6701163391534907 7651.0381358267925948
8691.7964099486302179 46144.382385666550594 49899.566731906700367
127276.87880624471046 187157.40755497787489
""".split(),
    """
199.79045483238685946 625.54299689433105823 925.67308727389618895
1084.7182817881735854 1412.7207885869940064 1674.3415655957262866
1877.2352790953535316 2304.4945120712236556 2477.434406212027958
2805.8550064231032974 3186.1800735521737185 3522.1116665204488341
3700.5976821420646934 4240.6733845255724572 4505.4328440273380215
4850.912089735800605 5214.9134891368105481 5807.2922805160733946
6249.0847202371474242 6962.2468282721388717 7654.6538425869402492
8709.5112258084098062 46144.996344683945845 49900.131028762218821
127331.58247676665332 187417.67652869027511
""".split(),
)
BAND = fmpq(64, 25)
POWER = 120
COUNT_POWER = 8
LAST_SHIFT = 23
PRIME_POWERS = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7),
                (8, 2), (9, 3), (11, 11), (13, 13))
GRID = 80
LOCATOR_CUTOFF = 2048
COUNT_CUTOFF = 80
EXPONENT_RATE = "0.153"


def decimal(text):
    whole, _, frac = text.partition(".")
    return fmpq(int(whole + frac), 10 ** len(frac))


def locator_polynomial(index):
    lo, hi = map(decimal, BOXES[index])
    roots = [decimal(r) for r in ROOTS[index]]
    poly = fmpq_poly([-lo**2, 1]) * fmpq_poly([hi**2, -1])
    for root in roots:
        poly *= fmpq_poly([-root, 1]) ** 2
    assert poly(lo**2) == 0 and poly(hi**2) == 0
    return poly, [lo**2, hi**2] + roots + roots


def spline(terms, power, scale, derivative):
    degree = power - 1 - derivative
    return sum(w * off**degree for w, off in terms) * scale / factorial(degree)


def prime_sum(band, power, coeffs, shifts=None):
    step = band / power
    scale = 2 * arb.pi() / (2 * step) ** power
    total, used = arb(0), []
    for n, p in PRIME_POWERS:
        freq = arb(n).log()
        if freq > band:
            continue
        if not freq < band:
            raise ArithmeticError("prime power not separated from the band edge")
        used.append(n)
        terms = []
        for k in range(power + 1):
            off = freq + band - 2 * step * k
            if off > 0:
                terms.append(((-1) ** k * comb(power, k), off))
            elif not off < 0:
                raise ArithmeticError("spline knot not separated")
        if coeffs is None:
            value = spline(terms, power, scale, 0) * (
                1 + 2 * sum((j * freq).cos() for j in range(1, shifts + 1)))
        else:
            value = sum((-1) ** r * c * spline(terms, power, scale, 2 * r)
                        for r, c in enumerate(coeffs))
        total += arb(p).log() * value / arb(n).sqrt()
    return total, used


def digamma_grid(cutoff):
    log_pi = arb.pi().log()
    return [acb(arb(1) / 4, arb(k) / (2 * GRID)).digamma().real - log_pi
            for k in range(GRID * cutoff + 1)]


def alias_factor():
    # e^(2 pi (1/4) / h) - 1 with h = 1 / GRID
    return (arb.pi() * GRID / 2).expm1()


def locator_error(band, factors):
    """Bound for the trapezoid rule, using |D(z)| <= 12 + |Re z| on |Im z| <= 1/4."""
    c = band / POWER
    v = 1 / c
    count = 2 * len(factors)
    edge = (band / 4).exp()
    near_prod, far_growth, tail_growth = arb(1), arb(1), arb(1)
    cutoff = arb(LOCATOR_CUTOFF)
    for a in factors:
        a = abs(arb(a))
        near_prod *= v * v + arb(1) / 16 + a
        far_growth *= 1 + (arb(1) / 16 + a) / (v * v)
        tail_growth *= 1 + a / cutoff**2
    near = edge * (12 + v) * near_prod * v
    far = edge * far_growth * c ** (-POWER) * (
        12 * v ** (count + 1 - POWER) / (POWER - count - 1)
        + v ** (count + 2 - POWER) / (POWER - count - 2))
    line = 2 * (near + far)
    tail = tail_growth * c ** (-POWER) * (
        12 * cutoff ** (count + 1 - POWER) / (POWER - count - 1)
        + cutoff ** (count + 2 - POWER) / (POWER - count - 2))
    return (2 * line / alias_factor() + 2 * tail) / (4 * arb.pi())


def count_error(band):
    v = COUNT_POWER / band
    edge = (band / 4).exp()
    terms = 2 * LAST_SHIFT + 1
    base = 12 + LAST_SHIFT
    line = 2 * terms * edge * (base * v + v * v / 2 + base * v / (COUNT_POWER - 1)
                               + v * v / (COUNT_POWER - 2))
    r = arb(1) / (COUNT_CUTOFF - LAST_SHIFT)
    tail = 2 * terms * v**COUNT_POWER * (base * r ** (COUNT_POWER - 1) / (COUNT_POWER - 1)
                                         + r ** (COUNT_POWER - 2) / (COUNT_POWER - 2))
    return (2 * line / alias_factor() + tail) / (4 * arb.pi())


def locator_sum(index, band, gamma):
    poly, factors = locator_polynomial(index)
    coeffs = [arb(x) for x in poly.coeffs()]
    step = band / POWER
    trap = arb(0)
    for k in range(GRID * LOCATOR_CUTOFF + 1):
        u = arb(k) / GRID
        y, q = u * u, arb(0)
        for c in reversed(coeffs):
            q = q * y + c
        value = q * (step * u).sinc() ** POWER * gamma[k]
        trap += value / 2 if k == 0 else value
    trap /= GRID
    pole = arb(poly(-fmpq(1, 4))) * ((step / 2).sinh() / (step / 2)) ** POWER
    primes, used = prime_sum(band, POWER, coeffs)
    center = pole + (trap - primes) / (2 * arb.pi())
    return center + arb(0, locator_error(band, factors).upper()), used


def count_sum(band, gamma):
    step = band / COUNT_POWER
    samples = [(step * arb(k) / GRID).sinc() ** COUNT_POWER
               for k in range(GRID * (COUNT_CUTOFF + LAST_SHIFT) + 1)]
    trap = arb(0)
    for k in range(GRID * COUNT_CUTOFF + 1):
        value = sum(samples[abs(k - GRID * j)]
                    for j in range(-LAST_SHIFT, LAST_SHIFT + 1)) * gamma[k]
        trap += value / 2 if k == 0 else value
    trap /= GRID
    pole = sum((step * acb(-j, arb(1) / 2)).sinc() ** COUNT_POWER
               for j in range(-LAST_SHIFT, LAST_SHIFT + 1)).real
    primes, used = prime_sum(band, COUNT_POWER, None, LAST_SHIFT)
    center = pole + (trap - primes) / (2 * arb.pi())
    return center + arb(0, count_error(band).upper()), used


def main():
    ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    band = arb(BAND)
    assert band < arb(13).log()
    gamma = digamma_grid(LOCATOR_CUTOFF)
    for index in range(2):
        value, used = locator_sum(index, band, gamma)
        assert used == [2, 3, 4, 5, 7, 8, 9, 11]
        assert value > 0
        print(f"S(H{index + 1}) = {value.str(12)}  prime powers {used}")
    value, used = count_sum(band, digamma_grid(COUNT_CUTOFF))
    assert used == [2, 3, 4, 5, 7, 8, 9, 11]
    c = band / COUNT_POWER
    rate = arb(EXPONENT_RATE)
    assert 8 * c**2 / (6 - (c * arb("2.5")) ** 2) < rate
    floor = (-rate / 4).exp() * (1 + 2 * (-rate).exp() + 2 * (-4 * rate).exp())
    assert value < 3 * floor
    print(f"S(HC) = {value.str(12)}  prime powers {used}")
    print(f"3m = {(3 * floor).str(12)}; S(HC) < 3m, so (0, 21.1] holds exactly two zeros")


if __name__ == "__main__":
    main()
