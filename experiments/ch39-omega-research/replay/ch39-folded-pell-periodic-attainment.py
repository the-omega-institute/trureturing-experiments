"""Exact period filters, native state cycles, and one fixed Pell prepend."""

from dataclasses import dataclass
from fractions import Fraction
from math import ceil, floor
from pathlib import Path
from runpy import run_path


C_MIN = Fraction(16257, 20000)
C_MAX = Fraction(203233, 250000)
TRACE_CAP = Fraction(2, 125)
MINUS_CAP = Fraction(3, 200)
BASELINE = Fraction(14, 5)
CROSSING_NUMERATOR = 187069981436480798678220653021670177
GRID = 2**224
WITNESS = "3333" + "1" * 11 + "32"
PREPEND = "213131" * 4 + "31"
PREFIX_STATES = {
    "132": {4: 10, 7: 2, 8: 2, 14: 10, 15: 10},
    "231": {3: 0, 9: 4, 10: 4, 12: 4, 13: 0},
}


def side_factor(c, signed_ratio):
    e = (1 - c) / (1 + c)
    return (1 + e * signed_ratio) / (1 - e)


def check_period_bounds():
    side_min = side_factor(C_MAX, -MINUS_CAP)
    side_max = side_factor(C_MIN, MINUS_CAP)
    after_three = side_factor(C_MIN, TRACE_CAP * MINUS_CAP)
    assert 0 < C_MIN < C_MAX < 1 < side_min < side_max
    assert after_three < side_max
    counts = [(m, n) for m in range(1, 26) for n in range(1, 27 - m)]
    coarse = [
        (m, n) for m, n in counts
        if side_min**m * C_MIN**n <= 1 <= side_max**m * C_MAX**n
    ]
    assert coarse == [(15, 8), (17, 9)]
    assert after_three * side_max**14 * C_MAX**8 < Fraction(9993, 10000)

    # The derivative of A_+(c)^15 c^8 has the sign of this affine function.
    assert 8 * (1 - MINUS_CAP) * C_MAX - 7 * (1 + MINUS_CAP) < 0
    assert side_max**15 * C_MIN**8 < Fraction(999966, 10**6)
    assert side_min**29 * C_MIN**15 > Fraction(1005238, 10**6)
    assert [(m, n) for m, n in counts if 15 * n < 8 * m and 15 * m < 29 * n] == [(17, 9)]
    print("Periods 1–25 excluded. At 26 only 17 side rows and 9 row-3 steps survive.")
    print("Repeated-block drift is uniform for mixed counts outside (15/8, 29/15).")


def check_native_cycles(follow, transitions, accepting):
    states = tuple(range(len(transitions)))
    assert accepting == {0, 2, 4, 10}
    assert all(targets[2] not in accepting for targets in transitions)

    transformations = {states}
    frontier = [states]
    for transform in frontier:
        for row in "123":
            extended = tuple(follow(row, state) for state in transform)
            if extended not in transformations:
                transformations.add(extended)
                frontier.append(extended)
    assert len(transformations) == 43

    for suffix, prefix_states in PREFIX_STATES.items():
        destinations = tuple(follow(suffix, state) for state in states)
        assert {q: p for q, p in enumerate(destinations) if p in accepting} == prefix_states
        observed = {state: set() for state in accepting}
        for prefix in transformations:
            transform = tuple(destinations[state] for state in prefix)
            for state in accepting:
                current = state
                for period in range(1, len(states) + 1):
                    current = transform[current]
                    if current == state:
                        observed[state].add(period)
                        break
        assert observed == {
            state: {1, 2} if state in prefix_states.values() else set()
            for state in accepting
        }
        print(f"{suffix} prefix states {prefix_states}. Accepting cycle lengths are 1 and 2.")
    print(f"Checked all {len(transformations)} native DFA transformations.")


@dataclass(frozen=True)
class Interval:
    lower: Fraction
    upper: Fraction

    @classmethod
    def point(cls, value):
        return cls(Fraction(value), Fraction(value))

    @classmethod
    def outward(cls, lower, upper):
        assert lower <= upper
        return cls(Fraction(floor(lower * GRID), GRID), Fraction(ceil(upper * GRID), GRID))

    def __add__(self, other):
        return self.outward(self.lower + other.lower, self.upper + other.upper)

    def __sub__(self, other):
        return self.outward(self.lower - other.upper, self.upper - other.lower)

    def __mul__(self, other):
        products = [a * b for a in (self.lower, self.upper) for b in (other.lower, other.upper)]
        return self.outward(min(products), max(products))

    def __truediv__(self, other):
        assert other.lower > 0
        return self * self.outward(1 / other.upper, 1 / other.lower)


def payload(word, strength):
    """Propagate signed projective coordinates with outward dyadic enclosures."""
    zero, one, two = map(Interval.point, (0, 1, 2))
    u, v, t, d = Interval.point(Fraction(4, 5)), Interval.point(Fraction(3, 5)), zero, zero
    c = one - strength
    e = (one - c) / (one + c)
    for row in word:
        if row == "3":
            U, V, J, K = u, c * v, t, c * d
        else:
            sign_e = e if row == "1" else zero - e
            normalizer = one + e * t
            U = (one - e) * u / normalizer
            V = (v + sign_e * d) / normalizer
            J = (e + t) / normalizer
            K = (d + sign_e * v) / normalizer
        normalizer = one + U * U + V * V
        u = two * U / normalizer
        v = two * V / normalizer
        t = (J * J + K * K) / normalizer
        d = two * J * K / normalizer
    return u, v, t, d


def check_projective_coordinates(square_coordinates, seed):
    """Compare both signed side-row orientations and row 3 to the landed map."""
    c = C_MIN
    word = "31231"
    coordinates = seed
    for row in word:
        weighted = [
            value if retained == row else c * value
            for value, retained in zip(coordinates, "3123", strict=True)
        ]
        normalizer, *numerators = square_coordinates(1, *weighted)
        coordinates = tuple(value / normalizer for value in numerators)
    x, a, b, z = coordinates
    projective = tuple(value / (1 + z) for value in (2 * x, a + b, 1 - z, a - b))
    enclosures = payload(word, Interval.point(1 - c))
    assert all(
        bound.lower <= value <= bound.upper
        for bound, value in zip(enclosures, projective, strict=True)
    )


def excess(word, strength):
    u, v, t, _ = payload(word, strength)
    return Interval.point(2) * (u + v) / (Interval.point(1) + t) - Interval.point(BASELINE)


def check_fixed_prepend(follow):
    assert len(WITNESS) == 17
    assert (len(PREPEND) - PREPEND.count("3"), PREPEND.count("3")) == (17, 9)
    assert follow(PREPEND) == 0
    for word in (WITNESS, PREPEND + WITNESS):
        assert word.endswith("132")
        assert follow(word[:-3]) == 4
        assert follow(word) == 10

    left = Fraction(CROSSING_NUMERATOR, 10**36)
    right = Fraction(CROSSING_NUMERATOR + 1, 10**36)
    assert 1 - C_MAX < left < right < Fraction(467799, 2500000)
    assert excess(WITNESS, Interval.point(left)).lower > 0
    assert excess(WITNESS, Interval.point(right)).upper < 0
    prepended = excess(PREPEND + WITNESS, Interval(left, right))
    assert Fraction(-211428216, 10**12) < prepended.lower <= prepended.upper < Fraction(-211428215, 10**12)
    print("Signed projective intervals give opposite witness signs at the crossing endpoints.")
    print(f"Crossing interval ({CROSSING_NUMERATOR}, {CROSSING_NUMERATOR + 1}) / 10^36.")
    print("Prepended excess throughout the closed interval is in (-211428216, -211428215) / 10^12.")


def main():
    native_path = Path(__file__).with_name("ch39-folded-pell-native-language.py")
    native = run_path(str(native_path))
    check_period_bounds()
    check_native_cycles(native["follow"], native["TRANSITIONS"], native["ACCEPTING"])
    check_projective_coordinates(native["square_coordinates"], native["SEED_COORDINATES"])
    check_fixed_prepend(native["follow"])


if __name__ == "__main__":
    main()
