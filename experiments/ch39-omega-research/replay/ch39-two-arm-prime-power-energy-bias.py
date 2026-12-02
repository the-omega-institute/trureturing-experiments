"""Exact coefficients for the paired-height limit of [(2-U)/4]^j."""

import argparse
from fractions import Fraction
from math import comb


def cos_moment(power: int) -> Fraction:
    if power % 2:
        return Fraction(0)
    return Fraction(comb(power, power // 2), 2**power)


def first_angle_coefficients(order: int) -> list[Fraction]:
    """Return the Laurent coefficients c_0,...,c_j after averaging y."""
    shifted_moments = [
        sum(comb(power, k) * 2 ** (power - k) * cos_moment(k)
            for k in range(0, power + 1, 2))
        for power in range(order + 1)
    ]
    coefficients = [Fraction(0) for _ in range(order + 1)]
    for power in range(order + 1):
        scale = Fraction(comb(order, power) * (-1) ** power, 4**order * 2**power)
        scale *= shifted_moments[order - power]
        for harmonic in range(power % 2, power + 1, 2):
            coefficients[harmonic] += scale * comb(power, (power - harmonic) // 2)
    return coefficients


def haar_weight(order: int) -> Fraction:
    return sum(
        Fraction(comb(order, 2 * k) * comb(2 * k, k) ** 2, 2**order * 16**k)
        for k in range(order // 2 + 1)
    )


def coefficient_from_half_angles(order: int, harmonic: int) -> Fraction:
    total = sum(
        comb(order, a) * comb(2 * a, a + harmonic)
        * comb(2 * (order - a), order - a)
        for a in range(harmonic, order + 1)
    )
    return Fraction((-1) ** harmonic * total, 8**order)


def prime_power_base(carrier: int) -> int | None:
    """Return p for carrier=p^a, or None for a mixed-prime carrier."""
    divisor = 2
    while divisor * divisor <= carrier:
        if carrier % divisor == 0:
            remaining = carrier
            while remaining % divisor == 0:
                remaining //= divisor
            return divisor if remaining == 1 else None
        divisor = 3 if divisor == 2 else divisor + 2
    return carrier


def poisson_factor(coefficients: list[Fraction], carrier: int) -> tuple[Fraction, Fraction]:
    """Return (A,B) for -2 sum(c_h r^h)=A+B/sqrt(carrier), r=1/sqrt(carrier)."""
    rational = Fraction(0)
    radical = Fraction(0)
    for harmonic in range(1, len(coefficients)):
        term = -2 * coefficients[harmonic] / carrier ** (harmonic // 2)
        if harmonic % 2:
            radical += term
        else:
            rational += term
    return rational, radical


def positive(rational: Fraction, radical: Fraction, carrier: int) -> bool:
    if rational >= 0 and radical >= 0:
        return rational > 0 or radical > 0
    if rational <= 0 and radical <= 0:
        return False
    if rational > 0:
        return carrier * rational**2 > radical**2
    return radical**2 > carrier * rational**2


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[1, 2, 5])
    parser.add_argument("--carriers", type=int, nargs="+", default=[2, 4, 6])
    args = parser.parse_args()
    if min(args.orders) < 1 or min(args.carriers) < 2:
        parser.error("orders must be >= 1 and carriers must be >= 2")
    bases = {carrier: prime_power_base(carrier) for carrier in args.carriers}

    print("D = (log(p)/(2*pi)) * (A + B/sqrt(m)) for p > 0; D = 0 for p = 0")
    print("j\tm\tHaar\tp\tA\tB\tsign(D)")
    for order in args.orders:
        coefficients = first_angle_coefficients(order)
        if coefficients != [coefficient_from_half_angles(order, h) for h in range(order + 1)]:
            raise ArithmeticError(f"Independent coefficient check failed at j={order}")
        haar = haar_weight(order)
        if coefficients[0] != haar or not 0 < haar < 1:
            raise ArithmeticError(f"Haar normalization failed at j={order}")
        for carrier, base in bases.items():
            rational, radical = poisson_factor(coefficients, carrier)
            if not positive(rational, radical, carrier):
                raise ArithmeticError(f"Poisson sign failed at j={order}, m={carrier}")
            if base is None:
                print(order, carrier, haar, 0, 0, 0, "0", sep="\t")
            else:
                print(order, carrier, haar, base, rational, radical, "+", sep="\t")


if __name__ == "__main__":
    main()
