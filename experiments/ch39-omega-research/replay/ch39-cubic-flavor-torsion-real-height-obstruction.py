"""复算三次味动能的扭点、二次型和公开 256 枚零点上的残差。"""

from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import isqrt
from pathlib import Path

from flint import arb, ctx


BASELINE = "230bdac434e472ee53883b3248662a42b920140e"
TRUTH_FILE = Path(__file__).with_name("ch39-raw-mirror-forward-256-reveal-truth.json")
TRUTH_SHA256 = "9e7fa2c3ad93326802a5194d247ce17abb26ebb6ec3195896657e5945cde7bbf"
INDICES = range(131073, 131329)
CHORDS = (244, 724, 804)
STRESS_COEFFICIENTS = (-1, 5, 4)
SUM_COEFFICIENTS = (1, 5, 6)
DECIMAL_SCALE = 10**12
TOLERANCES = {
    "raw": (Fraction(2), Fraction(1), Fraction(1, 2), Fraction(1, 10)),
    "normalized": (Fraction(1, 10), Fraction(1, 20), Fraction(1, 40), Fraction(1, 100)),
}


def exact_data():
    # Distinct quadratic subfields and nonintegral rational traces are the
    # arithmetic inputs of the Galois-character argument in the note.
    cos_numerators = [867 - chord // 2 for chord in CHORDS]
    discriminants = [867**2 - numerator**2 for numerator in cos_numerators]
    assert all(2 * numerator % 867 for numerator in cos_numerators)
    for i, discriminant in enumerate(discriminants):
        for other in discriminants[:i]:
            assert isqrt(discriminant * other)**2 < discriminant * other

    # A sixth root with exponent k has cubed phase (-1)**k.
    torsion = [
        (x, y) for x, y in product(range(6), repeat=2)
        if tuple(5 + 4 * (-1)**(k % 2) for k in (-x-y, x, y)) == (9, 1, 1)
    ]
    assert torsion == list(product((1, 3, 5), repeat=2))
    assert sum(c * w for c, w in zip(STRESS_COEFFICIENTS, (9, 1, 1), strict=True)) == 0
    normalization = sum(c * w for c, w in zip(SUM_COEFFICIENTS, (9, 1, 1), strict=True))
    assert normalization == 20

    # Any two rows of a permutation give independent same-height characters.
    frequencies = ((-1, -1), (1, 0), (0, 1))
    for _, (p, q), (r, s) in permutations(frequencies):
        assert abs(p*s - r*q) == 1
    # Independently permuting the two clock factors gives 36 assignments.
    # Twelve collapse the two independent characters to a single character.
    ranks = {1: 0, 2: 0}
    rank_one_roots = 0
    for first, second in product(permutations((-1, 1, 0)), repeat=2):
        determinant = first[0]*second[1] - first[1]*second[0]
        ranks[2 if determinant else 1] += 1
        rank_one_roots += determinant == 0 and first[0] == second[0] == 0
    assert ranks == {1: 12, 2: 24}
    assert rank_one_roots == 4
    assert tuple(5 + 4 * (-1)**(k % 2) for k in (0, 1, -1)) == (9, 1, 1)

    # The local phases are -a-b, pi+a, pi+b, modulo 2*pi.
    quadratic_weights = [-2*c*sign for c, sign in zip(
        STRESS_COEFFICIENTS, (1, -1, -1), strict=True
    )]
    shared, second, third = quadratic_weights
    q11, q12, q22 = shared + second, shared, shared + third
    determinant = q11*q22 - q12*q12
    assert (q11, q12, q22, determinant) == (12, 2, 10, 116)

    # Compare the (A**2, A*B, B**2) coefficients in the ratio identity.
    difference = tuple(h - 9*l for h, l in zip((1, 2, 1), (1, -2, 1), strict=True))
    assert difference == tuple(4*c for c in (-2, 5, -2))
    for first, second in ((1, 2), (2, 1), (7, 14)):
        high, low = (first + second)**2, (first - second)**2
        assert high == 9*low and low == min(first, second)**2

    # Nine ellipses, turn-coordinate Jacobian (6*pi)^-2, sqrt(116)=2*sqrt(29).
    slope_factor = Fraction(len(torsion), 6**2 * 2)
    assert slope_factor == Fraction(1, 8)
    return {
        "discriminants": discriminants,
        "torsion_turns_numerators_over_6": torsion,
        "independent_clock_factor_permutations_by_rank": ranks,
        "rank_one_clock_factor_permutations_with_real_roots": rank_one_roots,
        "quadratic_matrix": [[q11, q12], [q12, q22]],
        "quadratic_determinant": determinant,
        "torsion_denominator": normalization,
        "slopes_in_units_of_1_over_pi_sqrt_29": {
            "raw": str(slope_factor), "normalized": str(normalization * slope_factor),
        },
    }


def load_height_words():
    data = TRUTH_FILE.read_bytes()
    assert sha256(data).hexdigest() == TRUTH_SHA256
    document = json.loads(data)
    assert document["format"] == "ch39-raw-mirror-forward-256/truth-v1"
    assert document["fraction_bits"] == 40
    rows = [(index, word) for index, word, _, _ in document["rows"]]
    assert [index for index, _ in rows] == list(INDICES)
    return rows


def stress_readouts(word, frequencies):
    # The published true ordinate lies strictly between (2*word-1)/2^41
    # and (2*word+1)/2^41. Propagate the entire closed interval.
    height = arb(2*word, 1) / 2**41
    a, b = (3 * omega * height for omega in frequencies)
    weights = [5 + 4 * angle.cos() for angle in (a+b, a, b)]
    raw = sum(c * weight for c, weight in zip(STRESS_COEFFICIENTS, weights, strict=True))
    denominator = sum(c * weight for c, weight in zip(SUM_COEFFICIENTS, weights, strict=True))
    # Check the signed sum against its equivalent sum of nonnegative squares.
    nonnegative = 8 * ((a/2+b/2).sin()**2 + 5*(a/2).cos()**2 + 4*(b/2).cos()**2)
    assert raw.overlaps(nonnegative) and raw > 0 and denominator > 0
    return raw, raw / denominator


def outward(value):
    scaled = value * DECIMAL_SCALE
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def summarize(readings, tolerances):
    ordered = sorted(readings, key=lambda row: row[1].mid())
    first, second = ordered[:2]
    assert all(first[1] < value for _, value in ordered[1:])
    assert all(second[1] < value for _, value in ordered[2:])
    hits = {}
    for tolerance in tolerances:
        threshold = arb(tolerance.numerator) / tolerance.denominator
        qualifying = [index for index, value in readings if value < threshold]
        excluded = [index for index, value in readings if value > threshold]
        assert len(qualifying) + len(excluded) == len(readings)
        hits[str(tolerance)] = {
            "count": len(qualifying), "first_index": min(qualifying, default=None),
        }
    return {
        "minimum": {"index": first[0], "bounds_times_1e12": outward(first[1])},
        "runner_up": {"index": second[0], "bounds_times_1e12": outward(second[1])},
        "strictly_below": hits,
    }


def main():
    if not __debug__:
        raise SystemExit("运行时请保留断言。")
    ctx.prec, ctx.threads = 192, 1
    angles = [(1 - arb(chord) / 1734).acos() for chord in CHORDS]
    frequencies = (angles[1] - angles[0], angles[2] - angles[0])
    assert 0 < frequencies[0] < frequencies[1]
    raw, normalized = [], []
    for index, word in load_height_words():
        raw_value, normalized_value = stress_readouts(word, frequencies)
        raw.append((index, raw_value))
        normalized.append((index, normalized_value))
    print(json.dumps({
        "published_baseline": BASELINE,
        "exact": exact_data(),
        "fixed_block": {
            "first_index": INDICES.start, "last_index": INDICES[-1],
            "count": len(INDICES), "height_source_sha256": TRUTH_SHA256,
            "raw": summarize(raw, TOLERANCES["raw"]),
            "normalized": summarize(normalized, TOLERANCES["normalized"]),
        },
    }, indent=2))


if __name__ == "__main__":
    main()
