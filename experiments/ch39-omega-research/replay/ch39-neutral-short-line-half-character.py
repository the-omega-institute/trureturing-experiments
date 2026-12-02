"""Exact rational certificate for the neutral short magnetic line.

The analytic comparison of all Fourier coefficients is in the companion note.
No lattice or phase sampling is used as a substitute for the infinite tail.
"""
from fractions import Fraction as F


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def length(x, y):
    return 4*x*x + 4*y*y - 2*x*y


def certificate(radius):
    finite = F(0)
    for x in range(-radius, radius + 1):
        for y in range(-radius, radius + 1):
            if (x == y == 0) or (x+y) % 2:
                continue
            d = length(x, y)
            require(d >= 6, "nonzero even length")
            finite += F(x*x + abs(x*y), 2) * F(4, d)**3

    # Each even shell max(|x|, |y|)=r has 4r points.
    # D >= 15r²/4; the weighted summand is <= (16/15)^3/r^4.
    # Integral comparison of sum_{r>radius} r^-3.
    tail = 2 * F(16, 15)**3 / radius**2
    return finite, tail


def upper_decimal(value, digits):
    scale = 10**digits
    ceiling = -(-value.numerator*scale // value.denominator)
    return f"{ceiling//scale}.{ceiling%scale:0{digits}d}"


def main():
    finite, tail = certificate(20)
    bound = finite + tail
    require(bound < F(926125, 10**6), "uniform Fourier loss ratio")
    print("J=20 finite contribution <", upper_decimal(finite, 12))
    print("J=20 outside contribution <", upper_decimal(tail, 12))
    print("R <", upper_decimal(bound, 12))
    margin = F(73875, 10**6)
    require(1-bound > margin, "strict angular margin")

    # C_10 / |k| >= 125 sqrt(3/5)/(256 pi^7).
    # sqrt(3/5) > 774/1000; 3 < pi < 22/7.
    require(F(774, 1000)**2 < F(3, 5), "sqrt lower bound")
    c_lower = F(125, 256)*F(774, 1000)*F(7, 22)**7
    c_round = F(124, 10**6)
    require(c_lower > c_round, "first axis coefficient")
    require(4*c_round*margin > F(3664, 10**8), "mixed character energy")
    require(8*c_round >= F(992, 10**6), "integer character energy")
    require(8*9*c_round*margin > F(6595, 10**7), "angular Hessian")
    print("C_10/|k| > 0.000124")
    print("W(1/2,0)-W(1/2,1/2) > 0.00003664 |k|")
    print("W(0,0)-W(1/2,1/2) > 0.000992 |k|")
    print("lambda_min(Hess W at half/half) > 0.0006595 |k|")

    # H^{-1}=(1/3)[[4,1],[1,4]] >= I. Outside the four
    # nearest half-integer pairs the Euclidean norm² is >= 5/2.
    # Write shifted momenta as (x/2,y/2), with x,y odd.
    nearest = sorted(F(4*x*x+2*x*y+4*y*y, 12)
                     for x in (-1, 1) for y in (-1, 1))
    require(nearest == [F(1, 2), F(1, 2), F(5, 6), F(5, 6)],
            "lowest squared masses and multiplicities")
    print("lambda_min = 1/2; exactly two momentum labels")
    print("each inner chirality: 2|k| lowest states, 2|k| Dirac pairs")


if __name__ == "__main__":
    main()
