"""Replay a lower bound for the deterministic paid cap under adaptive calibration."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

if not __debug__:
    raise SystemExit("Run with Python assertions enabled.")

BASE = Q(401, 400)
UNIT = 1 << 31
MASS_DENOMINATOR = 20000
SELECTED = sorted({*range(300, 1576, 25), *range(900, 1101, 10), 992, 1580, 1590})
ACTIONS = [(q, 3200) for q in SELECTED]
ACTIONS += [(q, other) for q in range(1000, 1600, 25) for other in range(2750, 3200, 50)]
SIGNAL = (1400, 600, 2000, 2400, 6400)
COMMON = 7200


def split(q, other):
    null = (q, q, 2 * q, 12800 - 4 * q - 2 * other, 2 * other)
    assert sum(null) + COMMON == sum(SIGNAL) + COMMON == MASS_DENOMINATOR
    assert all(mass > 0 for mass in null)
    atoms = []
    for null_mass, signal_mass in zip(null, SIGNAL, strict=True):
        ratio = Q(signal_mass, null_mass)
        pad = 6 * BASE.denominator
        lo, hi = -pad, pad
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if BASE**mid <= ratio:
                lo = mid
            else:
                hi = mid
        low = lo
        lower, upper = BASE**low, BASE**(low + 1)
        assert lower <= ratio <= upper and -pad <= low < pad
        mass0_upper = (signal_mass - lower * null_mass) / (upper - lower)
        mass0_lower = null_mass - mass0_upper
        mass1_lower = lower * mass0_lower
        mass1_upper = upper * mass0_upper
        assert mass0_lower >= 0 and mass0_upper >= 0
        assert mass1_lower + mass1_upper == signal_mass
        # Work above in units of 1/MASS_DENOMINATOR.
        weight0 = int(UNIT * mass1_lower / MASS_DENOMINATOR)
        weight1 = int(UNIT * mass1_upper / MASS_DENOMINATOR)
        atoms.append((low, weight0, weight1))
    total = (UNIT * COMMON // MASS_DENOMINATOR
             + sum(lower + upper for _, lower, upper in atoms))
    assert total <= UNIT <= total + 11
    return atoms


root = Path(__file__).resolve().parent
registered = run_path(str(root / "folded-singlet-herald-transport.py"))
assert len(ACTIONS) == len(set(ACTIONS)) == 287
flags = registered["check_herald"]()
registered["check_coherent_route_schedule"]()
ideal = registered["ideal_overlap"]
mul = registered["multiply"]

p = Q(16, 25)
signal_gain = (Q(47, 50), -Q(4, 50))
other_gain = (Q(423, 500), -Q(36, 500))
other_overlap = (Q(396, 625), -Q(1413, 2500))
assert ideal(1, 1) == (Q(4, 5), Q(3, 5))
assert ideal(1, -1) == (Q(4, 5), -Q(3, 5))
assert other_gain == tuple(Q(9, 10) * x for x in signal_gain)
assert mul(ideal(1, -1), other_gain) == other_overlap
assert sum(x*x for x in other_overlap) == Q(7209, 10000)
assert sum(x*x for x in (signal_gain[0] - 1, signal_gain[1])) == Q(1, 100)
assert mul(ideal(1, 1), signal_gain) == (Q(4, 5), Q(1, 2))
assert mul(ideal(1, 1), (Q(64, 125), -Q(48, 125))) == (Q(16, 25), 0)
assert sum(x*x for x in mul(ideal(1, 1), signal_gain)) == Q(89, 100)
assert Q(16, 25)**2 == Q(256, 625)
# The registered schedule translates by 256 ticks per trial at the same sites.
assert -97 + 256 - 65 == 94 and 94 > 32

fine_flags = {(i, j): Q(flags[i][j], 400) for i, j in product(range(4), repeat=2)}
is_herald = lambda ij: ij[0] < 2 and ij[1] < 2
assert sum(mass for flag, mass in fine_flags.items() if is_herald(flag)) == p


def make_laws(sectors):
    # Conditional on each accepted flag pair, equal path preparation and I/2
    # give 1/16 times the Born expression as the joint basis-and-return mass.
    # Then multiply by the flag mass. Erasure is computed before basis.
    retained = sum(left + right for left, right, _ in sectors.values()) / 4
    born = {}
    for z, (left, right, overlap) in sectors.items():
        assert 0 < left <= 1 and 0 < right <= 1
        assert sum(x*x for x in overlap) <= 1
        pair = left * right
        cross = Q(isqrt(pair.numerator), isqrt(pair.denominator))
        assert cross**2 == pair
        for basis, component in enumerate(overlap):
            for o in (1, -1):
                born[basis, z, o] = (left + right + 2*o*cross*component) / 16
    assert sum(born.values()) == retained

    fine = {}
    signs = defaultdict(Q)
    bits = defaultdict(Q)
    for flag, mass in fine_flags.items():
        herald = is_herald(flag)
        success_bits = tuple(x < 2 for x in flag)
        signs_flag = tuple(min(x, 2) for x in flag)
        for basis in range(2):
            erased = mass * (1 - retained if herald else 1) / 2
            fine[flag, basis, 0, 0] = erased
            signs[signs_flag, basis, 0, 0] += erased
            bits[success_bits, basis, 0, 0] += erased
            if herald:
                for z, o in product((1, -1), repeat=2):
                    returned = mass * born[basis, z, o]
                    fine[flag, basis, z, o] = returned
                    signs[signs_flag, basis, z, o] += returned
                    bits[success_bits, basis, z, o] += returned
    for law, count in ((fine, 64), (signs, 50), (bits, 16)):
        assert len(law) == count and sum(law.values()) == 1 and min(law.values()) > 0
        for basis in range(2):
            assert sum(m for (_, b, _, _), m in law.items() if b == basis) == Q(1, 2)
    return fine, signs, bits


def index(flag, basis, z, o, herald):
    if z == 0:
        return 3 if herald(flag) else 5
    if z == -1:
        return 4
    if basis == 0:
        return 2
    return 0 if o == 1 else 1


def reduce(law, herald):
    result = [Q(0) for _ in range(6)]
    for (flag, basis, z, o), mass in law.items():
        result[index(flag, basis, z, o, herald)] += mass
    return tuple(result)


signal = make_laws({
    1: (Q(1, 4), Q(1), (Q(4, 5), Q(1, 2))),
    -1: (Q(1), Q(1), other_overlap),
})
signal_bins = tuple(Q(x, 20000) for x in (*SIGNAL, COMMON))
assert signal_bins == (Q(7, 100), Q(3, 100), Q(1, 10), Q(3, 25), Q(8, 25), Q(9, 25))
assert sum(signal_bins[i] for i in (0, 1, 2, 4)) == Q(13, 25)
signal_rows = registered["check_fixed_sample_projection"](p)
for basis in range(2):
    for i, (z, o) in enumerate(product((1, -1), repeat=2)):
        assert 2 * signal[2][(True, True), basis, z, o] == signal_rows[basis][i]
    assert 2 * sum(m for ((_, b, z, _), m) in signal[2].items() if b == basis and z == 0) == signal_rows[basis][4]

shifts = set()

herald_for_interface = (is_herald, is_herald, all)
for q_units, b_units in ACTIONS:
    q, b = Q(q_units, 10000), Q(b_units, 10000)
    selected_arm, other_arm = 25*q/4, 25*b/8
    null = make_laws({
        1: (selected_arm, selected_arm, (Q(16, 25), Q(0))),
        -1: (other_arm, other_arm, other_overlap),
    })
    null_bins = (q/2, q/2, q, p - 2*q - b, b, 1 - p)
    assert q <= Q(4, 25) and null_bins[0] - null_bins[1] == 0
    weights = []
    for a, d, (shift, weight_low, weight_high) in zip(
        null_bins[:5], signal_bins[:5], split(q_units, b_units), strict=True,
    ):
        low, high = BASE**shift, BASE**(shift + 1)
        assert low <= d / a < high
        a_high = (d - low*a) / (high - low)
        a_low = a - a_high
        d_low, d_high = low*a_low, high*a_high
        assert a_low >= 0 and a_high >= 0 and d_low + d_high == d
        assert (weight_low, weight_high) == (int(UNIT*d_low), int(UNIT*d_high))
        shifts.update((shift, shift + 1))
        weights.extend((weight_low, weight_high))
    assert sum(weights) + int(UNIT*signal_bins[5]) <= UNIT
    for signal_law, null_law, herald in zip(signal, null, herald_for_interface, strict=True):
        assert signal_law.keys() == null_law.keys()
        assert reduce(signal_law, herald) == signal_bins
        assert reduce(null_law, herald) == null_bins
        for atom in signal_law:
            k = index(*atom, herald)
            assert null_law[atom] * signal_bins[k] == signal_law[atom] * null_bins[k]

assert min(shifts) >= -2400 and max(shifts) <= 2400
print(f"PASS exact refinement weights from physical bins, shift range [{min(shifts)},{max(shifts)}]")

# Negative control. Keeping the basis but erasing the committed flags mixes
# two different likelihood ratios at the action (q,b) = (300,3200)/10000.
q, b = Q(3, 100), Q(8, 25)
null_heralded = p - 2*q - b
assert null_heralded == Q(13, 50)
assert signal_bins[3] / null_heralded == Q(6, 13) != 1
assert null_heralded / (1 - 2*q - b) == Q(13, 31)
assert signal_bins[3] / (signal_bins[3] + signal_bins[5]) == Q(1, 4)
print("PASS 287 actions and 64 fine, 50 signed, 16 bit-level atoms per law with a common six-bin kernel")

def transition_header():
    lines = [
        f"constexpr int base_num = {BASE.numerator};",
        f"constexpr std::array<std::array<Split, 5>, {len(ACTIONS)}> actions" + "{{",
    ]
    for q, other in ACTIONS:
        cells = ", ".join(f"Split{{{shift}, {lo}, {hi}}}" for shift, lo, hi in split(q, other))
        lines.append("    std::array<Split, 5>{" + cells + "},")
    lines.append("}};")
    return ("\n".join(lines) + "\n").encode()


def check_cap():
    header = transition_header()
    assert sha256(header).hexdigest() == "6590ce1c7bb3ad161b16a8dc549914bb4e0420b1a6e36b9cfcb4c75aaa0ae7da"
    with TemporaryDirectory(prefix="folded-singlet-adaptive-converse-") as scratch:
        out = Path(scratch)
        (out / "splits.inc").write_bytes(header)
        binary = out / "lattice"
        run((
            "g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
            "-I", str(out), str(root / "folded-singlet-adaptive-converse.cpp"), "-o", str(binary),
        ), check=True)
        for n, deficit, numerator, below in (
            (1288, 43521554, 212595232655552, 1),
            (1289, 43416617, 212605726355552, 0),
        ):
            text = check_output((str(binary), str(n), "1024"), text=True)
            assert text == (f"n={n} deficit_lower={deficit}/2147483648 "
                            f"power_upper={numerator}/214748364800000 cutoff=1024/1000 "
                            f"below_99_percent={below}\n")
            assert Q(numerator, 214748364800000) == 1 + Q(128, 12500) - Q(deficit, UNIT)
            assert (Q(numerator, 214748364800000) < Q(99, 100)) == bool(below)
            print(text, end="", flush=True)
    assert Q(99, 100) - Q(3321800510243, 3355443200000) == Q(88257757, 3355443200000)


check_cap()
