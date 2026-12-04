from flint import acb, arb, ctx

ctx.prec = 192
primes = (2, 3, 5, 7, 11, 13)
first, second = acb.zeta_zeros(1, 2)
gap = second.imag - first.imag
frequency = {p: 2 * arb(p).log() for p in primes}


def strength(p, d):
    return (frequency[p] * d).sin() ** 2


def slope(p, d):
    return frequency[p] * (2 * frequency[p] * d).sin()


def radius(d):
    return (1 - strength(7, d) / strength(11, d)).sqrt() / 2


for index in range(32):
    center = gap + arb(2 * index + 1 - 32) / 3200
    cell = center + arb(0, arb(1) / 3200)
    assert strength(11, cell) > strength(7, cell)
    assert all(strength(7, cell) > strength(p, cell)
               for p in primes if p not in (7, 11))
    numerator = slope(7, cell) * strength(11, cell) - strength(7, cell) * slope(11, cell)
    assert numerator < 0

for d in (gap, gap - arb(1) / 100):
    print(radius(d).str(27))
