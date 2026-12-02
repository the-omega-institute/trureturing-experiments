"""Bound the loss of signed mismatches for independently randomized gains.

For signed RH ordinates, the calibrated cosine and sine acquisitions give
the gain-averaged response M = E[1 - K(Gamma_1 - Gamma_2)]. The kernel K is
the autocorrelation of the normalized cosine window of width u in frequency.
Its Fourier-squared gain law has RMS pi/u. For each retained ordinate, bound
the missed response for unequal signed partners by K at its nearest distinct
neighbor. Allow arbitrary coupling and retain the entire Poisson marginal
tail in the upper bound on P(Gamma_1 != Gamma_2) - M.

Replay with python-flint 0.9.0.
"""

from flint import acb, arb, ctx


def kernel(gap, width):
    if gap >= width:
        return arb(0)
    if not 0 < gap < width:
        raise ArithmeticError("Unable to separate indexed gap from the kernel cutoff")
    r = gap / width
    return (1 - r) * r.cos_pi() + r.sin_pi() / arb.pi()


def main():
    ctx.prec = 144
    retained = 2048
    heights = [zero.imag for zero in acb.zeta_zeros(1, retained + 1)]
    gaps = [y - x for x, y in zip(heights, heights[1:])]
    if len(gaps) != retained or not heights[0] > 0 or any(not g > 0 for g in gaps):
        raise ArithmeticError("Expected 2049 strictly increasing positive indexed heights")
    total = 1 + arb.const_euler() / 2 - (4 * arb.pi()).log() / 2
    weights = [1 / ((height * height + arb(1) / 4) * total) for height in heights[:-1]]
    tail = 1 - sum(weights)
    if not 0 < tail < 1:
        raise ArithmeticError("The unrenormalized full-law tail must be between zero and one")
    print("Full marginal tail after 2048 heights", tail)
    # Reference upper endpoints are rounded outwards.
    profiles = [
        (arb(31) / 100, 32, "0.018882"),
        (arb(1) / 2, 216, "0.019189"),
        (arb(1), 1320, "0.024712"),
        (arb(2), 2026, "0.076884"),
    ]
    for width, expected_count, upper in profiles:
        # The preceding neighbor of the least signed positive height is -g_1.
        left = [2 * heights[0], *gaps[:-1]]
        excess = tail
        near_count = 0
        for before, after, prob in zip(left, gaps, weights, strict=True):
            nearest = before.min(after)
            correction = kernel(nearest, width)
            excess += prob * correction
            near_count += int(nearest < width)
        if near_count != expected_count or not 0 < excess < arb(upper):
            raise ArithmeticError("The indexed gap count or the full-law bound changed")
        print("Width", width, "RMS gain", arb.pi() / width)
        print("Retained heights with a distinct neighbor inside the width", near_count)
        print("Uniform upper bound on signed mismatch probability minus reading", excess)


if __name__ == "__main__":
    main()
