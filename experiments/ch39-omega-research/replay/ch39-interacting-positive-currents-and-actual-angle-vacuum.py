"""Replay the integer winding examples and rational short-line window bounds."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

# Signed angle boxes from 32a07d22, and the full gauge window from 7f4c9b98.
ANGLE_BOXES = (
    (1665780304, "-9.33795355399e-8", "-9.33795355397e-8"),
    (2852211511, "9.34152325953e-8", "9.34152325955e-8"),
)
WINDOW = (Fraction("93.34e-9"), Fraction("93.49e-9"))
SPECTRAL_RADIUS = Fraction("9.35e-8")

# (6Y, weak dimension, color dimension, multiplicity) from 32a07d22.
SCALAR_FIELDS = (
    (1, 2, 3, 10), (-4, 1, 3, 9), (2, 1, 3, 9), (-3, 2, 1, 15),
    (6, 1, 1, 9), (1, 2, 3, 2), (-4, 1, 3, 1),
)
STEPS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, -1, -1, -1))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_windows():
    low, high = WINDOW
    cap = 1 // (2 * high)
    require(cap == 5_348_165 and 2 * cap * high < 1 < 2 * (cap + 1) * high,
            "integer window cap and strict endpoint")
    spectral_cap = 1 // (2 * SPECTRAL_RADIUS)
    require(spectral_cap == 5_347_593 and 2 * spectral_cap * SPECTRAL_RADIUS < 1
            < 2 * (spectral_cap + 1) * SPECTRAL_RADIUS, "larger spectral radius cap")
    print(f"Gauge window: {low} <= |d| <= {high}, H <= {cap:,}; 2H|d| <= {2 * cap * high}")
    print(f"Larger spectral radius {SPECTRAL_RADIUS}: H <= {spectral_cap:,}")
    for ordinal, left, right in ANGLE_BOXES:
        left, right = Fraction(left), Fraction(right)
        abs_left, abs_right = sorted((abs(left), abs(right)))
        require(left * right > 0 and left < right and low < abs_left < abs_right < high,
                f"signed box and strict gauge-window membership at {ordinal}")
        sign = "+" if left > 0 else "-"
        print(f"Ordinal {ordinal}: d in ({left}, {right}), derivative sign {sign} when 0 < H <= {cap}")
    return cap


def move(site, step, length):
    return tuple((coordinate + increment) % length for coordinate, increment in zip(site, step))


def projection(vector):
    return vector[2] - vector[3]


def cycle_winding(word, origin, length, bonds):
    site = origin
    traversed = set()
    for step, sign in word:
        signed_step = tuple(sign * coordinate for coordinate in step)
        next_site = move(site, signed_step, length)
        bond = (site, next_site, step) if sign == 1 else (next_site, site, step)
        require(bond in bonds and bond not in traversed, "allowed distinct oriented bond on cycle")
        traversed.add(bond)
        site = next_site
    turns, remainder = divmod(sum(sign * projection(step) for step, sign in word), length)
    require(site == origin and remainder == 0, "cycle closes with integer winding")
    return turns


def check_five_step_grid(cap):
    length = 2
    sites = tuple(product(range(length), repeat=4))
    bonds = [(site, move(site, step, length), step) for site in sites for step in STEPS]
    endpoint_pairs = Counter(frozenset((tail, head)) for tail, head, _ in bonds)
    require(len(bonds) == 80 and len(endpoint_pairs) == 40
            and set(endpoint_pairs.values()) == {2}, "L=2 parallel bonds must be retained")
    require([projection(step) for step in STEPS] == [0, 0, 1, -1, 0],
            "short-line projection on five allowed steps")

    e3, e4, e5 = STEPS[2:]
    for word, winding in (
        ([(e3, 1)] * length, 1),
        ([(e3, 1), (e5, -1)] * length, 1),
        ([(e3, 1), (e4, -1)] * length, 2),
    ):
        reverse = [(step, -sign) for step, sign in reversed(word)]
        require(cycle_winding(word, sites[0], length, bonds) == winding
                and cycle_winding(reverse, sites[0], length, bonds) == -winding,
                "forward and reversed root winding")

    absolute_charge = sum(abs(q) * weak * color * count for q, weak, color, count in SCALAR_FIELDS)
    projected_bonds = sum(abs(projection(step)) for _, _, step in bonds)
    require(absolute_charge == 390 and projected_bonds == 32, "field table and projected bond count")
    require(absolute_charge * projected_bonds // length == 6240, "L=2 full-table harmonic bound")
    divergence = Counter()
    for tail, head, step in bonds:
        current = projection(step)
        divergence[tail] -= current
        divergence[head] += current
    require(all(value == 0 for value in divergence.values()), "uniform signed currents saturate the bound")
    harmonics_per_cube = absolute_charge * sum(abs(projection(step)) for step in STEPS)
    require(harmonics_per_cube * 18**3 == 4_548_960 <= cap
            < harmonics_per_cube * 19**3 == 5_350_020, "full table with one factor per positive bond")
    print("Five-step grid L=2: 80 bonds, 40 pairs; windings +/-1 via E3 or E3-E5, +/-2 via E3-E4")
    print("Full scalar table, one factor per bond: H <= 780 L^3, attained at common positive support")
    print("L=2,...,18 satisfy the full-window sufficient bound")


def two_site_weights(charges, portal_sign=0):
    """Integrate the two distinct forward links on a period-two circle."""
    radii = tuple(product((1, 2), repeat=len(charges)))
    link_currents = tuple(product((-1, 0, 1), repeat=len(charges)))
    weights = Counter()
    for left, right in product(radii, repeat=2):
        amplitude_weight = 1
        if portal_sign:
            for first, second in (left, right):
                offset = 16 if portal_sign > 0 else 0
                amplitude_weight *= 2 ** (offset - portal_sign * first**2 * second**2)
        parameters = [2 * r * s for r, s in zip(left, right)]
        # The phase integral identifies the currents on the two links.
        for current in link_currents:
            winding = sum(q * j for q, j in zip(charges, current))
            weight = prod(
                (1 + t*t)**2 if j == 0 else t*t for t, j in zip(parameters, current)
            )
            weights[winding] += amplitude_weight * weight
    return weights


def check_integer_examples():
    for sign, expected in (
        (1, (10_922_164_330_753, 1_060_355_584_064, 991_602_548_800, 68_753_035_264)),
        (-1, (76_672_993_930_500_676, 1_179_137_480_985_296, 1_161_540_932_594_320, 17_596_548_390_976)),
    ):
        weights = two_site_weights((1, -2), sign)
        require(weights == {m: expected[abs(m)] for m in range(-3, 4)},
                f"exact positive symmetric weight table for portal {sign:+}")
        require(gcd(*weights) == 1 and max(weights) == 3, "unit winding and degree three")
        require(sum((-1 if m % 2 else 1) * w for m, w in weights.items()) < sum(weights.values()),
                "strict decrease of Z at a half turn")
        # sin(2 pi |d|) >= 4 |d| on the window. Drop the other positive terms and use pi > 3.
        require(0 < WINDOW[0] <= WINDOW[1] < Fraction(1, 4), "sine lower bound range")
        slope = Fraction(48 * weights[1], sum(weights.values())) * WINDOW[0]
        require(slope > Fraction("6.49e-8"), "strict restoring derivative on both closed bands")
        print(f"Portal {sign:+}: W0,...,W3={expected}; Z(0)={sum(weights.values())}; "
              f"outward derivative > {slope}")

    even_weights = two_site_weights((-2,))
    require(even_weights == {-2: 100, 0: 4828, 2: 100} and gcd(*even_weights) == 2,
            "charge-two loop has equality at zero and half a turn")
    print("Charge -2 alone: gcd=2; equality at d=0 and d=1/2 modulo one turn")
    coprime_weights = two_site_weights((3, 5))
    require(set(coprime_weights) == {0, -2, 2, -3, 3, -5, 5, -8, 8}
            and gcd(*coprime_weights) == 1, "coprime support can omit winding one")
    print("Charges 3 and 5: no m=1, but gcd=1 and zero remains the unique minimum")


def main():
    cap = check_windows()
    check_five_step_grid(cap)
    check_integer_examples()


if __name__ == "__main__":
    main()
