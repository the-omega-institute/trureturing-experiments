"""Enclose the first two positive zeta ordinates using the frozen theorem D5/S3/Zeros/GRH.riemannHypothesis."""
from math import comb, factorial

from flint import acb, arb, ctx, fmpq, fmpq_poly

BOXES = (
    ("14.134725139", "14.134725145"),
    ("21.022039636", "21.022039642"),
)
DESIGN = """
14.1347251417346938 21.022039638771555 25.0108575801456888
30.4248761258595132 32.9350615877391897 37.5861781588256713
40.9187190121474952 43.3270732809149995 48.0051508811671597
49.7738324776723022 52.9703214777144606 56.4462476970633948
59.3470440026023531 60.8317785246098098 65.1125440480816067
67.0798105294941737 69.5464017111739793
""".split()
LAST_SHIFT = 23
SHIFTS = range(-LAST_SHIFT, LAST_SHIFT + 1)
PRIME_POWERS = ((2, 2), (3, 3), (4, 2), (5, 5), (7, 7),
                (8, 2), (9, 3), (11, 11), (13, 13))
GRID = 80


def rational(decimal):
    """Parse a fixed-point decimal exactly."""
    whole, fraction = decimal.split(".")
    return fmpq(int(whole + fraction), 10 ** len(fraction))


def localization_polynomial(index):
    low, high = map(rational, BOXES[index])
    polynomial = fmpq_poly([-low**2, 1]) * fmpq_poly([high**2, -1])
    for k, constant in enumerate(DESIGN):
        if k != index:
            polynomial *= fmpq_poly([-rational(constant)**2, 1])**2
    return polynomial


def spline(terms, exponent, scale, derivative):
    degree = exponent - 1 - derivative
    return (sum(weight * offset**degree for weight, offset in terms)
            * scale / factorial(degree))


def prime_sum(bandwidth, exponent, coefficients):
    step = bandwidth / exponent
    scale = 2 * arb.pi() / (2 * step)**exponent
    total = arb(0)
    used = []
    for n, p in PRIME_POWERS:
        frequency = arb(n).log()
        if frequency > bandwidth:
            continue
        if not frequency < bandwidth:
            raise ArithmeticError("Prime frequency and support boundary overlap")
        used.append(n)
        terms = []
        for k in range(exponent + 1):
            offset = frequency + bandwidth - 2 * step * k
            if offset > 0:
                terms.append(((-1)**k * comb(exponent, k), offset))
            elif not offset < 0:
                raise ArithmeticError("Fourier frequency and spline knot overlap")
        if coefficients is None:
            transform = spline(terms, exponent, scale, 0)
            transform *= 1 + 2 * sum((j * frequency).cos() for j in range(1, LAST_SHIFT + 1))
        else:
            transform = sum(
                (-1)**r * coefficient * spline(terms, exponent, scale, 2 * r)
                for r, coefficient in enumerate(coefficients)
            )
        total += arb(p).log() * transform / arb(n).sqrt()
    return total, used


def gamma_grid(limit):
    pi_log = arb.pi().log()
    return [
        acb(arb(1) / 4, arb(k) / (2 * GRID)).digamma().real - pi_log
        for k in range(GRID * limit + 1)
    ]


def error_bound(bandwidth, exponent, limit):
    v = exponent / bandwidth
    if exponent == 104:
        k = 70**2 + arb(1) / 16
        edge = (2 * (bandwidth / 4).exp() * (v*v + k)**34
                * (12*v + v*v/2 + 12*v/35 + v*v/34))
        r = arb(1) / limit
        tail = 2 * v**104 * (12*r**35/35 + r**34/34)
    else:
        edge = 94 * (bandwidth / 4).exp() * (35*v + v*v/2 + 35*v/7 + v*v/6)
        r = arb(1) / (limit - LAST_SHIFT)
        tail = 94 * v**8 * (35*r**7/7 + r**6/6)
    strip_decay = (GRID * arb.pi() / 2).expm1()
    return (2 * edge / strip_decay + tail) / (4 * arb.pi())


def spectral_sum(bandwidth, limit, gamma, polynomial=None):
    """Return the enclosed spectral sum, with its finite part and error bound."""
    exponent = 8 if polynomial is None else 104
    step = bandwidth / exponent
    if polynomial is None:
        samples = [(step * k / GRID).sinc()**8 for k in range(GRID * (limit + LAST_SHIFT) + 1)]
        values = [
            sum(samples[abs(k - GRID * j)] for j in SHIFTS)
            for k in range(GRID * limit + 1)
        ]
        pole = sum((step * acb(-j, arb(1)/2)).sinc()**8 for j in SHIFTS).real
        coefficients = None
    else:
        coefficients = list(map(arb, polynomial.coeffs()))
        values = []
        # Horner evaluation with exact rational coefficients is enclosed by Arb.
        for k in range(GRID * limit + 1):
            u = arb(k) / GRID
            squared = u**2
            q = arb(0)
            for coefficient in reversed(coefficients):
                q = q * squared + coefficient
            values.append(q * (step*u).sinc()**104)
        pole = arb(polynomial(-fmpq(1, 4))) * (step/2).sinh()**104 / (step/2)**104
    trapezoid = gamma[0] * values[0] / 2 + sum(
        value * digamma for value, digamma in zip(values[1:], gamma[1:len(values)], strict=True)
    )
    primes, used = prime_sum(bandwidth, exponent, coefficients)
    center = pole + (trapezoid / GRID - primes) / (2 * arb.pi())
    error = error_bound(bandwidth, exponent, limit)
    return center + arb(0, error.upper()), center, error, used


def require(condition, description):
    if not condition:
        raise ArithmeticError(description)


def main():
    ctx.prec = 448
    bandwidth = arb(68) / 25
    narrow = arb(64) / 25
    require(arb(11).log() < narrow < arb(13).log() < bandwidth < arb(16).log(),
            "The band edges must separate the listed prime powers")
    require(all(0 < rational(value) < 70 for value in DESIGN), "Design heights must lie in (0,70)")
    c = arb(17) / 50
    require(8 * c**2 / (6 - (c * arb("2.5"))**2) < arb("0.176"), "Counting-window lower bound")
    low1, high1 = map(rational, BOXES[0])
    low2, high2 = map(rational, BOXES[1])
    require(0 < low1 < high1 < low2 < high2 < fmpq(211, 10), "Disjoint boxes below counting cutoff")
    gamma = gamma_grid(256)
    first, second = (localization_polynomial(j) for j in range(2))
    for name, polynomial, band, limit, low, high, powers in (
        ("H1", first, bandwidth, 256, "3.18528e88", "3.18530e88", 9),
        ("H2", second, bandwidth, 256, "1.14831e85", "1.14837e85", 9),
        ("HC", None, bandwidth, 80, "9.37738081", "9.37738144", 9),
        ("H2 (narrow)", second, narrow, 256, "-3.50159e88", "-3.50155e88", 8),
    ):
        result, finite, error, used = spectral_sum(band, limit, gamma, polynomial)
        require(len(used) == powers and arb(low) < result < arb(high),
                f"{name} failed: prime powers {used}, ball {result}")
        print(f"S({name}) in [{low}, {high}] with powers {used}")
        print(f"  finite part {finite.str(18)}, analytic radius {error.str(8)}")
    a = arb("0.176")
    three_m = 3 * (-a/4).exp() * (1 + 2*(-a).exp() + 2*(-4*a).exp())
    require(three_m > arb("10.52584804") > arb("9.37738144"), "Counting sum must be below 3m")
    print(f"3m={three_m.str(16)}")
    angle_bounds = []
    weights = []
    for j, (start, stop) in enumerate(BOXES):
        low, high = map(rational, (start, stop))
        midpoint = (low + high) / 2
        require((high - low) / 2 == fmpq(3, 10**9), "Box half-width")
        require((first, second)[j](low**2) == (first, second)[j](high**2) == 0,
                "Localization must vanish at both box endpoints")
        budget = ((high - low) / 2) / (low**2 + fmpq(1, 4))
        angle_bounds.append(budget)
        angle = 2 * (1 / (2 * arb(midpoint))).atan()
        weights.append(1 / (arb(midpoint)**2 + arb(1)/4))
        print(f"angle at midpoint {angle.str(13)} rad, error bound {arb(budget).str(16)} rad")
    require(angle_bounds[0] < rational("0.0000000000150"), "First angle budget")
    require(angle_bounds[1] < rational("0.00000000000679"), "Second angle budget")
    require(sum(angle_bounds) < rational("0.0000000000218"), "Two-step projection budget")
    normalized = [weight / (2 * sum(weights)) for weight in weights]
    print("Conditional Li weights at midpoints:", ", ".join(w.str(12) for w in normalized))


if __name__ == "__main__":
    main()
