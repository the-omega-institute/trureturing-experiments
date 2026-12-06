"""Exact finite-chain difference windows and interval-certified spectral constants."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, ctx


def chain_sum(n):
    return Fraction(n * (n + 1) * (n + 2), 12)


def check_separation(tau):
    q = 2 // tau
    rho = 2 - q * tau
    denominator = (tau - rho) * chain_sum(q) + rho * chain_sum(q + 1)
    expected_energy = 1 / denominator
    mass = Fraction(0)
    energy = Fraction(0)
    for width, n in ((rho, q + 1), (tau - rho, q)):
        if width == 0:
            continue
        nodes = [Fraction(0)]
        nodes.extend(Fraction(i * (n + 1 - i), 2) / denominator
                     for i in range(1, n + 1))
        nodes.append(Fraction(0))
        mass += width * sum(nodes)
        energy += width * sum((b - a) ** 2 for a, b in zip(nodes, nodes[1:]))
        for i in range(1, n + 1):
            assert 2 * nodes[i] - nodes[i - 1] - nodes[i + 1] == expected_energy
    assert mass == 1
    assert energy == expected_energy
    return energy


for tau in (Fraction(3), Fraction(2), Fraction(1), Fraction(2, 3),
            Fraction(3, 5), Fraction(1, 100), Fraction(1, 1000)):
    energy = check_separation(tau)
    if tau >= 2:
        assert energy == 1
    else:
        assert energy <= tau / 2
    print(f"separation={tau}; exact optimum={energy}; V/tau^2={float(energy / tau**2):.12f}")

def rising_product(i, k):
    return factorial(i + k - 1) // factorial(i - 1)


def check_inverse(n, k):
    nodes = {
        i: Fraction(rising_product(i, k) * rising_product(n + 1 - i, k),
                    factorial(2 * k))
        for i in range(1, n + 1)
    }
    expected_sum = Fraction(factorial(k) ** 2 * comb(n + 2 * k, 2 * k + 1),
                            factorial(2 * k))
    assert sum(nodes.values()) == expected_sum
    for i in range(1, n + 1):
        stencil = sum(
            (1 if j % 2 == 0 else -1) * comb(2 * k, k + j) * nodes.get(i + j, 0)
            for j in range(-k, k + 1)
        )
        assert stencil == 1


for k in range(1, 7):
    for n in range(1, 21):
        check_inverse(n, k)
    derivative_energy = Fraction(factorial(2 * k) * factorial(2 * k + 1),
                                 2 ** (2 * k + 1) * factorial(k) ** 2)
    print(f"order={k}; derivative optimal energy={derivative_energy}")


ctx.prec = 160
u = 1 / arb(2).sqrt()
pair_constant = arb(1) / 2 + u * u.cos() / u.sin()
assert arb("1.3274992963205883") < pair_constant < arb("1.3274992963205884")
assert pair_constant < arb(4) / 3
third_deficit = arb(1) / 2 - arb.pi() ** 2 / 24
assert arb("0.0887664832879433") < third_deficit < arb("0.0887664832879434")
print("Coherent pair bound:", pair_constant)
print("Counted RMS third-term deficit:", third_deficit)
