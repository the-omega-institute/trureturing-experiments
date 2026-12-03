"""Enclose the truncated determinant and certify a bound for the full product."""

import json

from flint import acb, arb, ctx


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def main():
    ctx.prec = 128
    ctx.threads = 1
    height = 50
    prefix_size = 10
    endpoint = 3

    count = arb(height).zeta_nzeros().unique_fmpz()
    require(count == prefix_size, "unexpected zero count through height 50")
    zeros = acb.zeta_zeros(1, prefix_size)
    require(len(zeros) == prefix_size, "incomplete zero prefix")
    require(all(z.real == arb(1) / 2 for z in zeros), "unexpected critical-line enclosure")
    ordinates = [z.imag for z in zeros]
    require(0 < ordinates[0] and ordinates[-1] < height, "zero outside prefix window")
    require(all(lo < hi for lo, hi in zip(ordinates, ordinates[1:])),
            "zero enclosures are not strictly ordered")
    nodes = [ordinate**2 for ordinate in ordinates]

    def moment(shift, order):
        def integrand(s, _analytic):
            product = acb(1)
            for node in nodes:
                product *= (node - s) / (node + s + 2)
            # All factors are meromorphic. A ball meeting a pole is nonfinite.
            return (-shift * s).exp() * s**order * product**2 / (s + 2)**3

        enclosure = acb.integral(integrand, 0, endpoint)
        require(enclosure.is_finite() and enclosure.imag.contains(0),
                "missing real integral enclosure")
        return enclosure.real

    (a1, c1), (a2, c2) = columns = [
        (moment(shift, 1), moment(shift, 2)) for shift in (1, 2)
    ]
    determinant = a1 * c2 - a2 * c1
    require(all(x > 0 for column in columns for x in column), "moment sign inconclusive")
    require(determinant < 0, "truncated determinant sign inconclusive")

    # The cited zero-count estimate implies N(u) <= u log(u)/4 for u >= 50.
    log_height = arb(height).log()
    count_error = arb("0.1038") + arb("0.2573") + arb("9.3675") / log_height
    require(2 * arb.pi() > 6 and count_error < arb(height) / 12,
            "coarse zero-count bound failed")
    reciprocal_square_tail = (log_height + 1) / (2 * height)
    require(reciprocal_square_tail < arb(1) / 20, "reciprocal-square tail bound failed")
    squared_product_ratio = 1 - 4 * (endpoint + 1) * reciprocal_square_tail
    require(squared_product_ratio > arb(1) / 5, "product ratio bound failed")

    full_magnitude_lower = -determinant * squared_product_ratio**2
    floor = arb(1) / 1000000
    require(full_magnitude_lower > floor, "full determinant bound inconclusive")
    print(json.dumps({
        "precision_bits": ctx.prec,
        "zero_count_through_50": int(count),
        "ordinate_enclosures": [x.str(18) for x in ordinates],
        "truncation_s": [0, endpoint],
        "columns_at_shifts_1_and_2": [[x.str(18) for x in col] for col in columns],
        "truncated_determinant": determinant.str(18),
        "reciprocal_square_tail_upper_expression": reciprocal_square_tail.str(18),
        "squared_product_ratio_lower_expression": squared_product_ratio.str(18),
        "full_determinant": "< -1/1000000",
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
