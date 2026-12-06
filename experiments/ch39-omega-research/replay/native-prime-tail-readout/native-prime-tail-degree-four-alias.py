"""Outward-Arb verification of the degree-four carrier alias at B/z=.00790."""

from fractions import Fraction
from math import comb, factorial

from flint import acb, arb, ctx


def raw_moment_error(power, rate, inverse_cutoff):
    # Both 1/z_j and d are at most inverse_cutoff.
    def moment(degree):
        return arb(factorial(degree)) / rate**(degree + 1)

    def derivative_integral(extra_power):
        degree = power + extra_power
        estimate = (rate + arb("2.02")) * moment(degree) + rate * inverse_cutoff * moment(degree + 1)
        if power:
            estimate += power * moment(degree - 1)
        return estimate

    return inverse_cutoff * (
        derivative_integral(2) / 32 + rate * moment(power + 2) / 2
        + 10 * (derivative_integral(0) + inverse_cutoff * derivative_integral(1))
    )


def verify_residual(coefficients, bound):
    def residual(argument):
        denominator = acb(2, -argument)
        ratio = acb(0, -argument) / denominator
        polynomial = acb(0)
        for coefficient in reversed(coefficients):
            polynomial = polynomial * ratio + coefficient
        return abs(1 / acb(1, -argument) - 2 * polynomial / denominator)

    def cover(left, right, depth):
        if residual(arb(str(left)).union(arb(str(right)))) < bound:
            return 1
        assert depth < 23, (left, right)
        middle = (left + right) / 2
        return cover(left, middle, depth + 1) + cover(middle, right, depth + 1)

    return cover(Fraction(".00999"), Fraction("2.01001"), 0)


def main():
    ctx.prec = 160
    coefficients = [
        acb(".911323758", ".041233881"),
        acb("-.284143311", "-.040516256"),
        acb("-.030428585", "-.114873915"),
        acb(".037778598", "-.030531724"),
        acb(".017700644", ".008991986"),
    ]
    degree = len(coefficients) - 1
    monomials = [
        sum((-2)**power * comb(index, power) * coefficients[index]
            for index in range(power, degree + 1)) / factorial(power)
        for power in range(degree + 1)
    ]
    residual_bound = arb(".09650")
    leaf_count = verify_residual(coefficients, residual_bound)
    inverse_cutoff = arb("1e-8")
    envelope_error = raw_moment_error(0, 1, inverse_cutoff)
    mass_error = raw_moment_error(0, 2, inverse_cutoff)
    assert 2 / (1 - envelope_error) < 3
    assert mass_error < arb(1) / 2
    normalized_errors = [
        (raw_moment_error(power, 2, inverse_cutoff) + mass_error * arb(factorial(power)) / 2**power)
        / (arb(1) / 2 - mass_error)
        for power in range(2 * degree + 1)
    ]
    norm_error = sum(abs(left) * abs(right) * normalized_errors[i + j]
                     for i, left in enumerate(monomials) for j, right in enumerate(monomials))
    transform_error = sum(abs(value) * error for value, error in zip(monomials, normalized_errors))

    band = arb(".00790")
    phase_cap = arb.pi() * band / (1 + band / 2) - arb(".004") + arb(".004") * inverse_cutoff
    assert 0 < phase_cap < arb.pi()
    chord_cap = 2 * (phase_cap / 2).sin()
    assert (2 * arb.pi() + arb(".004")) * arb("1.002") < arb("6.4")
    coefficient_norm = chord_cap * (sum(abs(c)**2 for c in coefficients) + norm_error).sqrt()
    amplitude = chord_cap * (residual_bound + 3 * envelope_error + transform_error) + arb("6.4") * inverse_cutoff
    assert arb(".02") - coefficient_norm > arb("2.02e-6")
    assert arb(".002") - amplitude > arb("3.54e-7")
    delta_times_cutoff = 2 * arb.pi() / (1 + band / 2)
    delta = delta_times_cutoff * inverse_cutoff
    assert delta_times_cutoff / 2 > arb(".027")
    assert arb(".01") - delta - arb(".002") * inverse_cutoff > arb(".00999")
    assert arb("2.01") + arb(".002") * inverse_cutoff < arb("2.01001")
    print(f"PASS: degree-four residual below .09650 on {leaf_count} outward-rounded intervals")
    print("Coefficient margin:", arb(".02") - coefficient_norm)
    print("Amplitude margin:", arb(".002") - amplitude)
    print("PASS: the two registered intercepts at gain one alias at B/z=.00790")


if __name__ == "__main__":
    main()
