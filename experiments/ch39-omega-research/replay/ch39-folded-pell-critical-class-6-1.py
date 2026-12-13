"""Replay the exact critical-band exclusion for Pell period-26 class (6,1)."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb, prod
from pathlib import Path
from runpy import run_path
import json


C_MIN = Fraction(812880400, 10**9)
C_MAX = Fraction(812899099, 10**9)
E_MIN = (1 - C_MAX) / (1 + C_MAX)
E_MAX = (1 - C_MIN) / (1 + C_MIN)
M = Fraction(137, 10000)
THETA = Fraction(51667097, 10**12)
DELTA = Fraction(47620758, 10**12)
CENSUS_GRID = 10**12
GRID = 10**16
SWAP = str.maketrans("12", "21")
SIDE_ROWS = 17
PREFACTOR = (1 + C_MIN)**SIDE_ROWS / (2**SIDE_ROWS * C_MIN**8)
RAW_PHASES = 6 * comb(7, 4) * 16 * comb(16, 6)

# Rows give k, f, census exclusions, first-pass exclusions and second-pass exclusions.
EXPECTED_COUNTS = (
    (1, 1, 0, 1215, 255),
    (1, 3, 0, 12244, 2456),
    (1, 5, 0, 6125, 1225),
    (2, 1, 39510, 180, 0),
    (2, 3, 396900, 0, 0),
    (2, 5, 198450, 0, 0),
)
EXPECTED_LEDGER = "19aa494f3289a3f9b152624e0821329f61c0416c0047cd2aa90141f25b914bef"


def ceil_div(numerator, denominator):
    assert denominator > 0
    return -(-numerator // denominator)


def floor_on(value, grid):
    return value.numerator * grid // value.denominator


def ceil_on(value, grid):
    return ceil_div(value.numerator * grid, value.denominator)


def census_down(value):
    return Fraction(floor_on(value, CENSUS_GRID), CENSUS_GRID)


def census_up(value):
    return Fraction(ceil_on(value, CENSUS_GRID), CENSUS_GRID)


def mobius(e, x):
    return (e + x) / (1 + e*x)


H = mobius(E_MAX, M)**2
LAMBDA = E_MIN * mobius(E_MIN, -M)
T = E_MIN**2 / 2
RADIUS_FLOOR = (2*C_MIN - 1) / C_MIN**2
START_RADIUS = Fraction(49, 50) * (1 + T)**2
A_MIN = (1 - E_MAX) / (1 + E_MAX*M)
D_MIN = (1 - E_MAX*H) / (1 + E_MAX*M)


def verify_bounds():
    assert Fraction(16257, 20000) <= C_MIN < C_MAX <= Fraction(203233, 250000)
    assert Fraction(1, 2) < C_MIN and 9*C_MAX < 8  # F decreases.
    assert 0 < DELTA < M*M < T < M < E_MIN < E_MAX < 1
    assert 0 < LAMBDA <= H < M
    assert 0 < RADIUS_FLOOR < 1 and 0 < START_RADIUS <= 1
    assert D_MIN >= A_MIN > C_MIN

    # The score and disk force R into [4/5, 5/4] at the mark.
    ratio = Fraction(5, 4)
    assert 4*(1 + ratio)**2 / ((1 + ratio**2)*(1 + T)**2) < Fraction(196, 25)

    # Seven streaks share ten repeat rows. For k >= 3, at least two
    # second rows start after gaps and at most one starts after a switch.
    repeat = 1 + E_MAX*H
    after_gap = 1 + E_MAX*mobius(E_MAX, 2*M*M)*mobius(E_MAX, M*M)
    after_switch = 1 + E_MAX*mobius(E_MAX, M)*mobius(E_MAX, -LAMBDA)
    assert 0 < after_gap < after_switch < repeat
    entries = (1 + E_MAX*M*M)**5 * (1 - E_MIN*DELTA) * (1 - E_MIN*LAMBDA)
    bound = PREFACTOR * entries * after_gap**2 * after_switch * repeat**7
    assert ceil_on(bound, CENSUS_GRID) == 999777823124 < CENSUS_GRID


@cache
def streak_upper(gap, flip, marked, length):
    # The inlet has the orientation of the preceding side output.
    t_lo, t_hi, h_lo, h_hi = T, M, LAMBDA, H
    for _ in range(gap):
        t_lo, t_hi, h_lo, h_hi = (
            census_down(t_lo*t_lo / 2),
            census_up(2*t_hi*t_hi),
            census_down(t_lo*h_lo),
            census_up(t_hi*h_hi),
        )
    if flip:
        h_lo, h_hi = -h_hi, -h_lo
    if marked:
        t_lo, h_hi = max(t_lo, THETA), min(h_hi, -DELTA)

    factors = []
    for _ in range(length):
        factors.append(census_up(1 + max(E_MIN*h_hi, E_MAX*h_hi)))
        j_lo, j_hi = mobius(E_MIN, t_lo), mobius(E_MAX, t_hi)
        g_lo, g_hi = mobius(E_MIN, h_lo), mobius(E_MAX, h_hi)
        assert 0 < g_lo <= g_hi
        trace_upper = max(j_hi*j_hi, (j_hi*j_hi + g_hi*g_hi) / 2)
        t_lo, t_hi, h_lo, h_hi = (
            census_down(j_lo*j_lo / 2),
            min(M, census_up(trace_upper)),
            census_down(j_lo*g_lo),
            min(H, census_up(j_hi*g_hi)),
        )
    return prod(factors)


@cache
def profile_upper(profile):
    return PREFACTOR * prod(streak_upper(*streak) for streak in profile)


def side_lengths():
    for position in range(7):
        lengths = [1] * 7
        lengths[position] = 11
        yield 1, tuple(lengths)
    for left, right in combinations(range(7), 2):
        for first in range(2, 11):
            lengths = [1] * 7
            lengths[left], lengths[right] = first, 12 - first
            yield 2, tuple(lengths)


def marked_word(gaps, lengths):
    side = "2"
    cycle = [side * lengths[0]]
    for (gap, flip, _), length in zip(gaps[1:], lengths[1:], strict=True):
        if flip:
            side = side.translate(SWAP)
        cycle.extend(("3" * gap, side * length))
    cycle.append("3")
    word = "".join(cycle)
    return word[1:] + word[0]


def census(follow):
    excluded, remaining = Counter(), Counter()
    survivors = {}
    max_excluded, min_surviving = Fraction(0), Fraction(2)
    length_cases = tuple(side_lengths())
    for cuts in combinations(range(1, 8), 4):
        parts = tuple(right - left for left, right in zip((0, *cuts), (*cuts, 8), strict=True))
        for mask in range(32):
            if mask.bit_count() % 2:
                continue
            f = 1 + mask.bit_count()
            unmarked = tuple((gap, bool(mask & (1 << i)), False) for i, gap in enumerate(parts))
            for switch in range(6):
                gaps = ((1, True, True), *unmarked[:switch], (0, True, False), *unmarked[switch:])
                for k, lengths in length_cases:
                    profile = tuple(sorted((*gap, length) for gap, length in zip(gaps, lengths, strict=True)))
                    upper = profile_upper(profile)
                    if upper < 1:
                        excluded[k, f] += 1
                        max_excluded = max(max_excluded, upper)
                        continue
                    min_surviving = min(min_surviving, upper)
                    word = marked_word(gaps, lengths)
                    mirror = word.translate(SWAP)
                    assert word not in survivors and len(word) == 26 and word.count("3") == 9
                    assert word.endswith("132") and mirror.endswith("231") and "33" in word
                    assert follow(word, 10) == 10 and follow(mirror, 4) == 4
                    survivors[word] = (k, f)
                    remaining[k, f] += 1

    assert sum(excluded.values()) == 634860 and len(survivors) == 23700
    assert all((excluded[k, f], remaining[k, f]) == (n, first + second)
               for k, f, n, first, second in EXPECTED_COUNTS)
    assert ceil_on(max_excluded, CENSUS_GRID) == 999987632424
    assert floor_on(min_surviving, CENSUS_GRID) == 1000000974776
    return survivors


E_LO, E_HI = floor_on(E_MIN, GRID), ceil_on(E_MAX, GRID)
C_LO, C_HI = floor_on(C_MIN, GRID), ceil_on(C_MAX, GRID)
T_LO, T_HI = floor_on(T, GRID), ceil_on(M, GRID)
H_LO, H_HI = floor_on(LAMBDA, GRID), ceil_on(H, GRID)
THETA_LO, NEG_DELTA_HI = floor_on(THETA, GRID), ceil_on(-DELTA, GRID)
A_LO, D_LO = floor_on(A_MIN, GRID), floor_on(D_MIN, GRID)
W_LO, START_W_LO = floor_on(RADIUS_FLOOR, GRID), floor_on(START_RADIUS, GRID)
START_RATIO = floor_on(Fraction(4, 5), GRID), ceil_on(Fraction(5, 4), GRID)
SIDE_GAIN = (
    floor_on((1 - E_MAX*H) / (1 - E_MIN), GRID),
    ceil_on((1 + E_MAX*H) / (1 - E_MAX), GRID),
)
ROW_GAIN = {"1": SIDE_GAIN, "2": SIDE_GAIN, "3": (C_LO, C_HI)}
LIMIT = PREFACTOR.denominator * GRID**SIDE_ROWS


def station_ratios(word):
    # Each station must be consistent with both appearances of the mark.
    prefix, suffix = [START_RATIO], [START_RATIO]
    for row in word:
        lo, hi = prefix[-1]
        gain_lo, gain_hi = ROW_GAIN[row]
        prefix.append((lo*gain_lo // GRID, ceil_div(hi*gain_hi, GRID)))
    for row in reversed(word):
        lo, hi = suffix[-1]
        gain_lo, gain_hi = ROW_GAIN[row]
        suffix.append((lo*GRID // gain_hi, ceil_div(hi*GRID, gain_lo)))
    return tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(prefix, reversed(suffix), strict=True))


def angular_fraction(ratio):
    # R is stored on the GRID scale. Return the ratio of integers for GRID*P.
    return ratio*ratio*GRID, GRID**2 + ratio*ratio


def pinch_floors(word, ratios):
    radial = START_W_LO
    floors = []
    for row, (lo, hi) in zip(word, ratios[:-1], strict=True):
        assert 0 < lo <= hi
        if row == "3":
            p = ceil_div(*angular_fraction(hi))
            a, d = GRID, C_LO
        else:
            numerator, denominator = angular_fraction(lo)
            p = numerator // denominator
            a, d = A_LO, D_LO
        blend = a*a*(GRID - p) + d*d*p
        z = radial*blend // GRID**3
        assert 0 < z <= GRID
        floors.append(z)
        radial = max(W_LO, 4*z*GRID**2 // (GRID + z)**2)
    return floors


def trace_pass(word, ratios, floors, inlet):
    t_lo, t_hi, h_lo, h_hi = inlet
    numerators = []
    for index, (row, z_lo) in enumerate(zip(word, floors, strict=True)):
        if index == len(word) - 1:
            t_lo, h_hi = max(t_lo, THETA_LO), min(h_hi, NEG_DELTA_HI)
            assert t_lo <= t_hi and h_lo <= h_hi
        if row == "3":
            sign_products = (t_lo*h_lo, t_lo*h_hi, t_hi*h_lo, t_hi*h_hi)
            t_lo, t_hi, h_lo, h_hi = (
                t_lo*t_lo // (2*GRID),
                ceil_div(2*t_hi*t_hi, GRID),
                min(sign_products) // GRID,
                ceil_div(max(sign_products), GRID),
            )
            continue
        if row == "1":
            h_lo, h_hi = -h_hi, -h_lo
        e_for_upper = E_HI if h_hi >= 0 else E_LO
        numerators.append(GRID + ceil_div(e_for_upper*h_hi, GRID))
        j_lo = (E_LO + t_lo)*GRID**2 // (GRID**2 + E_LO*t_lo)
        j_hi = ceil_div((E_HI + t_hi)*GRID**2, GRID**2 + E_HI*t_hi)
        g_lo = (E_LO + h_lo)*GRID**2 // (GRID**2 + E_LO*h_lo)
        g_hi = ceil_div((E_HI + h_hi)*GRID**2, GRID**2 + E_HI*h_hi)
        assert 0 < j_lo <= j_hi and 0 < g_lo <= g_hi

        # t' <= (J_hi^2 + G_hi^2 * P'_hi * Z) / (1 + Z).
        # The derivative has constant sign, so test both endpoints of Z.
        p = ceil_div(*angular_fraction(ratios[index + 1][1]))
        j_squared = j_hi*j_hi
        g_squared_p = g_hi*g_hi*p
        near = ceil_div(j_squared*GRID**2 + g_squared_p*z_lo, GRID**2*(GRID + z_lo))
        far = ceil_div(j_squared*GRID + g_squared_p, 2*GRID**2)
        t_lo, t_hi = j_lo*j_lo // (2*GRID), min(T_HI, max(near, far))
        h_lo, h_hi = j_lo*g_lo // GRID, min(H_HI, ceil_div(j_hi*g_hi, GRID))
        if row == "1":
            h_lo, h_hi = -h_hi, -h_lo
    assert len(numerators) == SIDE_ROWS and min(numerators) > 0
    return PREFACTOR.numerator * prod(numerators), (t_lo, t_hi, h_lo, h_hi)


def exclude(word):
    ratios = station_ratios(word)
    floors = pinch_floors(word, ratios)
    inlet = (T_LO, T_HI, H_LO, H_HI)
    for sweep in (1, 2):
        numerator, image = trace_pass(word, ratios, floors, inlet)
        if numerator < LIMIT:
            return sweep, ceil_div(numerator*GRID, LIMIT)
        t_lo, t_hi, h_lo, h_hi = inlet
        a, b, l, u = image
        inlet = (max(t_lo, a), min(t_hi, b), max(h_lo, l), min(h_hi, u))
        assert inlet[0] <= inlet[1] and inlet[2] <= inlet[3]
    raise ValueError(f"phase still open after two passes: {word}")


def main():
    if not __debug__:
        raise SystemExit("Run without -O. The replay requires assertions.")
    verify_bounds()
    native = Path(__file__).with_name("ch39-folded-pell-native-language.py")
    language = run_path(str(native))
    assert language["ACCEPTING"] == {0, 2, 4, 10}
    survivors = census(language["follow"])
    ledger = sha256()
    counts = Counter()
    max_upper = 0
    for word, (k, f) in sorted(survivors.items()):
        sweep, upper = exclude(word)
        counts[k, f, sweep] += 1
        max_upper = max(max_upper, upper)
        ledger.update(f"{word} {upper}\n".encode("ascii"))

    for k, f, _, first, second in EXPECTED_COUNTS:
        assert (counts[k, f, 1], counts[k, f, 2]) == (first, second)
    assert max_upper == 9999969531790525 < GRID
    assert ledger.hexdigest() == EXPECTED_LEDGER
    eligible = 634860 + len(survivors)
    first_count = sum(n for (_, _, sweep), n in counts.items() if sweep == 1)
    second_count = sum(n for (_, _, sweep), n in counts.items() if sweep == 2)
    passes = first_count + 2*second_count
    print(json.dumps({
        "class": [6, 1],
        "closed_retention_band": ["0.812880400", "0.812899099"],
        "minimum_score": "14/5",
        "closures": ["K_eta", "J_eta"],
        "orientations": {"132": 10, "231": 4},
        "per_orientation": {
            "raw": RAW_PHASES,
            "streak_exclusions": RAW_PHASES - eligible,
            "eligible_after_streak_test": eligible,
            "census_exclusions": 634860,
            "first_pass_exclusions": first_count,
            "second_pass_exclusions": second_count,
            "open": 0,
        },
        "excluded_after_streak_test_both_orientations": 2*eligible,
        "counts_by_k_f": EXPECTED_COUNTS,
        "angular_passes": passes,
        "angular_row_updates": 26*passes,
        "splits": 0,
        "max_angular_multiplier_upper_ceiling": [max_upper, GRID],
        "angular_ledger_sha256": ledger.hexdigest(),
    }, indent=2))


if __name__ == "__main__":
    main()
