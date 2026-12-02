"""Bound the probability that the two zero magnitudes differ at gain 1/540.

Use python-flint 0.9.0. The centered signed Poisson law has half-width 1/2.
For the normalized equal-gain deficit delta, twice delta is the mean squared
difference of the two cosine readings. On the first 512 positive ordinates,
distinct magnitudes give readings separated by at least the least adjacent
gap. The probability of either magnitude exceeding the cutoff is at most
twice the one-channel tail mass. This covers arbitrary joint couplings.
"""

from flint import acb, arb, ctx


def main():
    ctx.prec = 160
    gain = arb(1) / 540
    deficit_limit = arb(10) ** -11
    heights = [zero.imag for zero in acb.zeta_zeros(1, 512)]
    if not all(x < y for x, y in zip(heights, heights[1:])):
        raise ArithmeticError("The zero-height intervals must be strictly separated")
    if not 0 < gain * heights[0] < gain * heights[-1] < arb.pi() / 2:
        raise ArithmeticError("The first 512 phases must lie inside the first quadrant")

    readings = [(gain * x).cos() for x in heights]
    gaps = [x - y for x, y in zip(readings, readings[1:])]
    least = gaps[3]
    if not (least > 0 and all(least < g for i, g in enumerate(gaps) if i != 3)):
        raise ArithmeticError("Expected the unique closest readings at zero indices 4 and 5")

    # The sum of 1/(1/4 + gamma^2) over positive zeros with multiplicity
    # is xi'(1)/xi(1) by the paired product on the critical line.
    total_weight = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    retained = sum(1 / (arb(1) / 4 + g * g) for g in heights)
    tail = 1 - retained / total_weight
    mismatch_limit = 2 * tail + 2 * deficit_limit / least**2
    if not (0 < tail < 1 and mismatch_limit < arb(983) / 10000):
        raise ArithmeticError("The full-law mismatch bound must be below 9.83 percent")
    print("Minimum cosine separation (indices 4 and 5)", least)
    print("Marginal probability above the 512th zero", tail)
    print("Upper bound for mismatch at normalized deficit <= 1e-11", mismatch_limit)


if __name__ == "__main__":
    main()
