"""Verify the height-284 continuous and rational chord readings with python-flint 0.8."""
from fractions import Fraction
from flint import acb, arb, ctx


def certified_round(value):
    integer = (value + arb(1) / 2).floor().unique_fmpz()
    if integer is None:
        raise ArithmeticError("Ball does not isolate a rounding cell")
    return int(integer)


def chebyshev_four(cosine):
    return 8*cosine**4 - 8*cosine**2 + 1


def rational_reading(theta, precision):
    pi = arb.pi()
    turns = certified_round(theta / (2*pi))
    reduced = theta - turns * (2*pi)
    numerator = certified_round(precision * (reduced/4).tan())
    real = Fraction(precision**2 - numerator**2, precision**2 + numerator**2)
    return chebyshev_four(2*real**2 - 1)


def main():
    ctx.prec = 128
    height = 284
    zeros = [z.imag for z in acb.zeta_zeros(1, 129)]
    if not (zeros[0] > 0 and all(a < b for a,b in zip(zeros,zeros[1:]))
            and zeros[127] < height < zeros[128]):
        raise ArithmeticError("The height window did not isolate 128 positive ordinates")
    expected = [(2,-1192,-1122,70), (4,-2951,-3115,165), (6,-6245,-6458,213)]
    for base, continuous_digits, rational_digits, max_change in expected:
        angles = [gamma*arb(base).log() for gamma in zeros[:128]]
        continuous = sum((4*theta).cos() for theta in angles) / height
        rational = sum(rational_reading(theta, 32) for theta in angles) / height
        enclosed = arb(rational.numerator) / rational.denominator
        if (certified_round(10**5 * continuous) != continuous_digits
                or certified_round(10**5 * enclosed) != rational_digits
                or not abs(continuous - enclosed) < arb(max_change) / 10**5):
            raise ArithmeticError(f"Height-284 certificate failed for m={base}")
        print(base, continuous, enclosed, "absolute change below", Fraction(max_change,10**5))


if __name__ == "__main__":
    main()
