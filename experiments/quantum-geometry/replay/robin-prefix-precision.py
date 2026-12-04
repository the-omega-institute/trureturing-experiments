"""Replay the phase and precision bounds for the three dyadic depth sequences."""

from bisect import bisect_left
from fractions import Fraction
from itertools import product

from flint import acb, arb, ctx


SCALE = 2**60
DEGREE = 6
MODES = 7
COUNT = 1000
WINDOW = 10**20


def combinations(phases):
    for powers in product(range(-DEGREE, DEGREE + 1), repeat=len(phases)):
        yield sum(k * a for k, a in zip(powers, phases)) % SCALE, powers


def frequency_separation(phases):
    """Smallest circular grid distance, omitting the 15 formal identities."""
    left = sorted(combinations(phases[:4]))
    assert len({value for value, _ in left}) == len(left)
    left = [(left[-1][0] - SCALE, left[-1][1])] + left + [(left[0][0] + SCALE, left[0][1])]
    values = [value for value, _ in left]
    right = list(combinations(phases[4:MODES]))
    targets = [(0, None, 0)] + [
        (sign * phase % SCALE, i, sign)
        for i, phase in enumerate(phases) for sign in (-1, 1)
    ]
    minimum = SCALE
    identities = 0
    for target, mode, sign in targets:
        for remainder, right_powers in right:
            query = (target - remainder) % SCALE
            pos = bisect_left(values, query)
            if values[pos] == query:
                powers = left[pos][1] + right_powers
                assert mode is None or mode < MODES
                assert all(k == (sign if i == mode else 0) for i, k in enumerate(powers))
                identities += 1
                # Skip this exact identity but retain the neighbor on each side.
                distance = min(query - values[pos - 1], values[pos + 1] - query)
            else:
                distance = min(query - values[pos - 1], values[pos] - query)
            minimum = min(minimum, distance)
    assert identities == 1 + 2 * MODES
    # Each true frequency differs from its downward grid rounding by < 1 unit.
    return Fraction(minimum - MODES * DEGREE - 1, SCALE)


def main():
    ctx.prec = 120
    heights = [zero.imag for zero in acb.zeta_zeros(1, COUNT)]
    pi = arb.pi()
    step = arb(4).log()
    h = arb(64).log()
    euler = arb.const_euler()
    weights = [2 / (arb(1) / 4 + g * g) for g in heights]
    weight_sum = sum(weights)
    tail = 2 + euler - (4 * pi).log() - weight_sum
    threshold = 2 * (arb(2).sqrt() - 1) - (2 * h).sqrt() / (2 * euler.exp())
    assert 0 < tail < arb("0.00143916")
    for j in (0, 213):
        argument = (2 * h).log() + j * step
        partial = sum(w * (g * argument).cos() for w, g in zip(weights, heights))
        print(f"j={j}, lower and upper phase bounds:", partial - tail, partial + tail)
        if j == 0:
            assert partial + tail < threshold
        else:
            assert partial - tail > threshold + h.sqrt() / 1000

    phases = [int((g * step * SCALE / (2 * pi)).floor().unique_fmpz()) % SCALE
              for g in heights]
    delta = frequency_separation(phases)
    signed = sorted([0] + [s * a % SCALE for a in phases for s in (-1, 1)])
    nearest = min(b - a for a, b in zip(signed, signed[1:] + [signed[0] + SCALE]))
    pair_delta = Fraction(nearest - 2, SCALE)
    assert delta > Fraction(4, 10**12)
    assert pair_delta > Fraction(14, 10**8)
    print("frequency separation bounds:", delta, pair_delta)

    # Average of exp(2 pi i f j) on any window is at most 1/(2 W ||f||).
    assert weight_sum < arb("0.044753")
    variance = sum(w * w for w in weights) / 2
    assert variance < arb("0.000074202")
    mean_error = Fraction(44753, 10**6) / (2 * WINDOW * pair_delta)
    second_error = Fraction(44753, 10**6)**2 / (2 * WINDOW * pair_delta)
    assert mean_error < Fraction(1, 10**12)
    assert second_error < Fraction(1, 10**12)
    low = Fraction(173, 10000)
    var_upper = Fraction(74202, 10**9) + second_error
    low_fraction = (low - mean_error)**2 / (var_upper + (low - mean_error)**2)
    assert low_fraction > Fraction(4, 5)
    assert arb("0.0173") + tail < threshold

    # The normalized seven-mode sine kernel has constant coefficient 1.
    tilted_mean = sum(weights[:MODES]) * (pi / 8).cos()
    peak = ((pi / 16).cot()**2 / 4)**MODES
    assert tilted_mean > arb("0.02247814") and peak < 402083
    high = Fraction(2232, 100000)
    weight_upper = Fraction(44753, 10**6)
    error = 402083 * (weight_upper + high) / (2 * WINDOW * delta)
    high_fraction = (Fraction(2247814, 10**8) - high - error) / (402083 * (weight_upper - high))
    assert high_fraction > Fraction(1, 10**8)
    assert arb("0.02232") - tail > threshold + h.sqrt() / 1000
    print("window length:", WINDOW)
    print("certified fractions above 4/5 (lower precision) and 1/10^8 (higher precision)")


if __name__ == "__main__":
    main()
