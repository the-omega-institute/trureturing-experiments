"""Prove that the three-edge initial marks in the certified boxes are irrational."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx, fmpq, fmpq_mpoly_ctx


def equations(first, mounting, original_three_arm, absolute):
    exact = run_path(str(Path(__file__).with_name("waist-right-loop-correction.py")))
    add, scale, dot, cross, circle = (
        exact[key] for key in ("add", "scale", "dot", "cross", "cosine_sine")
    )

    def rational(value):
        value = Fraction(value)
        return fmpq(value.numerator, value.denominator)

    def half_tangent(numerator, denominator):
        return tuple(map(rational, circle(Fraction(numerator, denominator))))

    ca, sa = half_tangent(1, 18)
    cb, sb = half_tangent(1, 21)
    cg, sg = half_tangent(11, 24)
    last = Fraction(1, 3) if first == Fraction(3, 14) else Fraction(3, 14)
    cp, sp = half_tangent(first.numerator, first.denominator)
    cq, _ = half_tangent(last.numerator, last.denominator)
    origin, endpoint = (ca, 0, sa), (cb * cg, sb * cg, sg)
    overlap = dot(origin, endpoint)
    original_angle_cosine = (ca * cb - sa * sb) * cg - (sa * cb + ca * sb) * sg
    comparison = scale(
        1 / (1 - overlap**2),
        add(add(scale(cp - overlap * cq, origin), scale(cq - overlap * cp, endpoint)),
            scale(-mounting*(overlap - original_angle_cosine), cross(origin, endpoint))),
    )
    incoming3 = (sa, 0, -ca)
    incoming4 = scale(1 / sp, add(comparison, scale(-cp, origin)))
    if not original_three_arm:
        incoming3, incoming4 = incoming4, incoming3
    direction3 = cross(origin, incoming3)
    direction4 = cross(origin, incoming4)
    ring = fmpq_mpoly_ctx.get(("t", "s"), "lex")
    t, s = ring.gens()
    h3, h4 = 1 + t*t, 1 + s*s

    y3 = add(scale(1 - t*t, origin), scale(2*t, direction3))
    tangent3 = add(scale(-2*t, origin), scale(1 - t*t, direction3))
    x3, k3, nu3 = dot(y3, endpoint), dot(tangent3, endpoint), dot(incoming3, endpoint)
    r_squared = x3*x3 + nu3*nu3*h3*h3
    first_transport = add(scale(k3, add(scale(x3, y3), scale(nu3*h3*h3, incoming3))),
                          scale(-r_squared, tangent3))
    second_transport = add(scale(x3, incoming3), scale(-nu3, y3))
    transported_numerator = add(scale(-dot(incoming4, direction3), first_transport),
                               scale(dot(incoming4, incoming3)*h3*h3, second_transport))
    p0 = tuple(component / h3 for component in transported_numerator)
    assert dot(p0, p0) == r_squared*h3*h3

    y4 = add(scale(1 - s*s, origin), scale(2*s, direction4))
    tangent4 = add(scale(-2*s, origin), scale(1 - s*s, direction4))
    m, n = dot(tangent4, endpoint), dot(tangent4, p0)
    edge4_square = m*m*r_squared*h3*h3 + n*n
    ell = dot(tangent4, cross(endpoint, p0))
    middle_cosine = dot(incoming4, endpoint)*n - m*dot(incoming4, p0)
    middle_sine = dot(y4, add(scale(-n, endpoint), scale(m, p0)))
    reset = ((1 - s*s)*m*(m*dot(y4, endpoint)*r_squared*h3*h3 + n*dot(y4, p0))*h3*h3
             - (1 - t*t)*x3*h4*h4*edge4_square)

    # Resolve signs by interval evaluation on the certified root box.
    pt, ps, pk, pm, pn, pell, pb, pb_sine = map(
        absolute, (t, s, k3, m, n, ell, middle_cosine, middle_sine)
    )
    a3_real = (1 - t*t)*x3 - 2*pt*abs(nu3)*h3
    a3_imag = 2*pt*x3 + (1 - t*t)*abs(nu3)*h3
    a4_real = (1 - s*s)*h4*pb - 2*ps*pb_sine
    a4_imag = 2*ps*h4*pb + (1 - s*s)*pb_sine
    phase_denom = h3*(a4_real*a4_real + a4_imag*a4_imag)
    phase_real = h4**3*edge4_square*(a3_real*a4_real + a3_imag*a4_imag)
    phase_imag = h4**3*edge4_square*(a3_imag*a4_real - a3_real*a4_imag)
    phase_constant = pell*edge4_square*phase_denom - phase_real*(pm*h3*r_squared + pk*pn)
    phase_linear = phase_imag*(pm*h3*pk - pn)
    phase = phase_constant**2 - phase_linear**2*r_squared
    return reset, phase, (h3, h4, edge4_square, r_squared)


def remove_nonzero_factors(polynomial, factors):
    for factor in factors:
        quotient, remainder = divmod(polynomial, factor)
        while not remainder:
            polynomial = quotient
            quotient, remainder = divmod(polynomial, factor)
    return polynomial


def certify(first, mounting, original_three_arm, centers):
    x, y = ((arb(center + " +/- 0.000000011") / 2).tan() for center in centers)

    def absolute(polynomial):
        value = sum(arb(coefficient)*x**int(i)*y**int(j)
                    for (i,j), coefficient in polynomial.to_dict().items())
        assert not value.contains(0)
        return polynomial if value > 0 else -polynomial

    reset, phase, nonzero = equations(first, mounting, original_three_arm, absolute)
    reset, phase = (remove_nonzero_factors(poly, nonzero) for poly in (reset, phase))
    elimination = reset.resultant(phase, "s")
    assert elimination.degrees()[0] > 0 and elimination.degrees()[1] == 0
    content, factors = elimination.factor()
    reconstructed = content
    for factor, exponent in factors:
        reconstructed *= factor**exponent
    assert reconstructed == elimination
    certificates = []
    for factor, _ in factors:
        degree = int(factor.degrees()[0])
        coefficients = [fmpq(0)]*(degree+1)
        for (power,no_second_variable), coefficient in factor.to_dict().items():
            assert no_second_variable == 0
            coefficients[int(power)] = coefficient
        for prime in range(2, 2000):
            if any(prime % divisor == 0 for divisor in range(2, isqrt(prime)+1)):
                continue
            try:
                residues = [int(c.numerator)*pow(int(c.denominator), -1, prime) % prime
                            for c in coefficients]
            except ValueError:
                continue
            if not residues[-1]:
                continue
            def evaluate_at(point):
                value = 0
                for coefficient in reversed(residues):
                    value = (value*point+coefficient) % prime
                return value
            if all(evaluate_at(point) for point in range(prime)):
                certificates.append((degree, prime))
                break
        else:
            raise AssertionError("No local nonroot certificate for a resultant factor")
    print(f"{first}, {mounting:+d}, original three-leg arm={original_three_arm}: "
          f"degree {elimination.degrees()[0]}, (factor degree, nonroot prime) {certificates}",
          flush=True)


def main():
    ctx.prec = 160
    replay = Path(__file__).with_name("waist-four-three-real.py")
    for case in run_path(str(replay))["CASES"]:
        certify(*case)
    print("The first three-edge mark in every certified box is irrational.")


if __name__ == "__main__":
    main()
