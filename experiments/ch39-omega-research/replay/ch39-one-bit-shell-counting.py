"""一个固定短传播与总数读出，检验满费米壳重根重建及有限样本界。"""
from fractions import Fraction
from math import prod

from flint import arb, ctx, fmpq, fmpq_poly


def count_law(probabilities):
    law = [Fraction(1)]
    for probability in probabilities:
        updated = [Fraction(0)] * (len(law) + 1)
        for k, weight in enumerate(law):
            updated[k] += (1 - probability) * weight
            updated[k + 1] += probability * weight
        law = updated
    return law


def verify_polynomial():
    x = fmpq_poly([0, 1])
    for probabilities in ((Fraction(1, 2), Fraction(3, 5), Fraction(3, 5), Fraction(7, 10)),
                          (Fraction(5, 8),) * 37, (Fraction(9, 16),) * 43):
        n = len(probabilities)
        law = count_law(probabilities)
        assert sum(law) == 1
        poly = sum(fmpq(w.numerator, w.denominator) * x ** (n-k) * (x-1) ** k
                   for k, w in enumerate(law))
        expected = prod(x - fmpq(p.numerator, p.denominator) for p in probabilities)
        assert poly == expected


def verify():
    verify_polynomial()
    ctx.prec = 256
    n = 43
    time = Fraction(1, 2 ** 20)
    minimum = Fraction(1, 64)
    failure = 2 * (n + 1) * arb(-256).exp()
    assert failure < arb("6e-110")
    for bits, target in ((36, "6.26e-10"), (76, "5.70e-22")):
        radius = Fraction(1, 2 ** (bits + 36))
        accuracy_bits = n * (bits + 36) + 6
        tolerance = Fraction(1, 2 ** accuracy_bits)
        sample_exponent = 2 * accuracy_bits + 7
        assert (n + 1) * tolerance < radius ** n
        assert 2 * 2 ** sample_exponent * tolerance ** 2 == 256
        energy_error = (4*n + 1) * radius * 16 / (7 * time) + minimum / 2 ** (bits + 2)
        assert energy_error < minimum / 2 ** bits
        error = 40 * ((1 + arb(2) ** -bits).log() + failure * 25 * arb(2).log())
        assert error < arb(target)
        print("每粒子记忆位、单次时长、独立满壳次数的二进指数、跨壳误差上界",
              1, time, sample_exponent, error.str(12))


if __name__ == "__main__":
    verify()
