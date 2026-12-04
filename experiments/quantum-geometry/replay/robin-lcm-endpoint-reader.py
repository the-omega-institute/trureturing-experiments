"""Read the first Robin-minimum indices on a fiber of LCM endpoints.

Run from the repository root with
python3 experiments/quantum-geometry/replay/robin-lcm-endpoint-reader.py

The guard uses the explicit prime estimates in the endpoint-reader argument.
All calculations below use integers or exact fractions.
"""

from fractions import Fraction


def log_interval(numerator, denominator, depth):
    """Enclose the natural log of a ratio between 1 and 2."""
    assert denominator <= numerator <= 2 * denominator
    terms = depth + 4
    scale = 1 << (3 * depth + terms.bit_length() + 12)
    # ln(n/d) = 2 atanh(z). Each power update contracts by z² <= 1/9.
    difference = numerator - denominator
    total = numerator + denominator
    power = scale * difference // total
    series = 0
    for index in range(terms):
        series += 2 * power // (2 * index + 1)
        power = power * difference**2 // total**2

    lower = Fraction(series, scale)
    # Errors in a scaled power sum to less than 9/8 units. Rounding
    # each scaled summand loses less than four units, and the remaining
    # geometric tail is bounded by 3/9**terms in unscaled units.
    upper = lower + Fraction(4 * terms, scale) + Fraction(3, 9**terms)
    return lower, upper


def transition_interval(address, depth):
    """Enclose A_j = 21 u (s + log2(u)) / (256 * 64**j)."""
    s = 6 * depth
    layer_start = 1 << s
    assert depth >= 1 and layer_start <= address < 2 * layer_start
    index = ((s - 1).bit_length() - 1) // 6
    assert 64**index < s <= 64 ** (index + 1)
    log_u_low, log_u_high = log_interval(address, layer_start, depth)
    log_two_low, log_two_high = log_interval(2, 1, depth)
    factor = Fraction(21 * address, 256 * layer_start * 64**index)
    lower = factor * (s + log_u_low / log_two_high)
    upper = factor * (s + log_u_high / log_two_low)
    assert upper - lower <= Fraction(1, 8**depth)
    return index, lower, upper


def endpoint_index(address, depth):
    """Certify the first minimizing index for LCM(1,...,address)."""
    if depth < 2:
        return None
    index, lower, upper = transition_interval(address, depth)
    guard = Fraction(100 * (6 * depth + 1) ** 2, 8**depth)
    if upper < 1 - guard:
        return index
    if lower > 1 + guard:
        return index + 1
    return None


def extend(minimum, maximum, slot):
    first, second = slot
    if not all(type(i) is int and 0 <= i < 8 for i in (first, second)):
        raise ValueError("An octant index must be an integer from 0 through 7")
    small, large = sorted((first, second))
    return 64 * minimum + 8 * small + large, 64 * maximum + 8 * large + small


def attainable(left, right):
    if left is None or right is None:
        return None
    # Both addresses occur. Within one dyadic layer the index is
    # nondecreasing and can take only two consecutive values.
    return tuple(range(left, right + 1))


def read(slots):
    """Return the exact set of possible first indices, or None to abstain."""
    minimum = maximum = 1
    depth = 0
    for slot in slots:
        minimum, maximum = extend(minimum, maximum, slot)
        depth += 1
    return attainable(endpoint_index(minimum, depth), endpoint_index(maximum, depth))


def read_until_fixed(slots, depth):
    """For a valid stream of known length, return (full-reader answer, slots consumed)."""
    if type(depth) is not int or depth < 0:
        raise ValueError("Expected a nonnegative integer frame count")
    stream = iter(slots)
    minimum = maximum = 1
    remaining = 64**depth
    consumed = 0
    while True:
        # Every completion of a prefix lies between its zero and all-63 suffixes.
        # In the order lower index, inconclusive, upper index, the test is monotone.
        left = endpoint_index(minimum * remaining, depth)
        left_last = endpoint_index((minimum + 1) * remaining - 1, depth)
        right = endpoint_index(maximum * remaining, depth)
        right_last = endpoint_index((maximum + 1) * remaining - 1, depth)
        if left == left_last and right == right_last:
            return attainable(left, right), consumed

        try:
            slot = next(stream)
        except StopIteration as exc:
            raise ValueError("The stream ended before its answer was fixed") from exc
        minimum, maximum = extend(minimum, maximum, slot)
        consumed += 1
        remaining //= 64


def main():
    depth = 85
    for first, repeated, expected in [
        ((1, 6), (0, 0), (1, 2)),
        ((0, 0), (0, 0), (1,)),
        ((7, 7), (7, 7), (2,)),
    ]:
        slots = [first] + [repeated] * (depth - 1)
        result = read(slots)
        assert result == expected
        print(f"{first} then {depth - 1} copies of {repeated} gives {result}")

    # After its first slot, every possible suffix gives this same two-index answer.
    assert read_until_fixed([(1, 6)], depth) == ((1, 2), 1)

    # This single integer address lies inside the transition guard.
    # Its lower digits come from bisection in the 85-frame layer.
    boundary = int(
        "61c9faf81c4a0f38ee4aae9cd59d85070b861524b5226dfa754eb1b479"
        "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff", 16
    )
    assert endpoint_index(boundary, depth) is None
    assert read([]) is None and read([(0, 0)]) is None
    print("The individual boundary address gives no certificate.")


if __name__ == "__main__":
    main()
