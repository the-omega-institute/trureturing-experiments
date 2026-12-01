"""Replay clock-induced twists of the homogeneous 003 Dirac background."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


ROOT = Path(__file__).resolve().parent
FLUX_COMMIT = "230bdac434e472ee53883b3248662a42b920140e"
SOURCES = {
    "native-three-flavor-flux-orbits-kinetic-gap.py":
        "e715275c039fce5e409d29b1e8f8881e8e6370921cf1f2bd20a9d2ab47c6507f",
    "three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "four-high-magnetic-targets.py":
        "68184ea614fd173af112efbad3708a9ef9f1fb313cce4840e697d59b2b044045",
    "raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
}
HEIGHT_SCALE = 2**24
HEIGHT_CUTS = {99596: (1252427438599, (1, -1)), 4194321: (37524902927578, (-1, 1))}
SCALE = 10**12
ZERO = (0,) * 4
FLAT_X = ((0, 0, 1, 0), (1, 0, -3, 0), (-1, 0, 2, 0))
FLAT_Y = ((0, 0, 0, 1), (0, 0, 1, 0), (0, 0, -1, -1))


def source_path(name):
    return ROOT / f"ch39-{name}"


def frequency_certificate():
    numerators = tuple(867 - chord // 2 for chord in (244, 724, 804))
    radicands = tuple(867**2 - a**2 for a in numerators)
    nonsquares = radicands + tuple(a * b for a, b in combinations(radicands, 2))
    assert all(value > 0 and isqrt(value)**2 < value for value in nonsquares)
    assert all(Fraction(2 * a, 867).denominator > 1 for a in numerators)
    base, first, second = ((arb(a) / 867).acos() for a in numerators)
    frequencies = tuple((angle - base) / (2 * arb.pi()) for angle in (first, second))
    assert all(value > 0 for value in frequencies)
    return frequencies, radicands


def geometry_certificate(flux, algebra):
    apply, dot, area = algebra["apply"], flux["dot"], flux["area"]
    inverse, transpose = algebra["inverse"], algebra["transpose"]
    phase, pairs = algebra["null_cycle_phase"], algebra["PAIRS"]
    metric = tuple(tuple(Fraction(int(i == j)) - Fraction(1, 5) for j in range(4))
                   for i in range(4))
    cotangent = inverse(metric)
    star = algebra["rational_star"](metric)
    short = flux["SHORT"]
    forms = flux["signed_triplet"](short, apply(star, short))
    assert forms[1] == (0, 1, -1, 1, -1, 3)
    assert tuple(algebra["index"](form) for form in forms) == (0, 0, 3)
    assert dot(short, apply(algebra["exterior_square"](cotangent), short)) == 3
    assert dot(forms[1], apply(algebra["exterior_square"](cotangent), forms[1])) == 15
    assert all(sum(column) == 0 for columns in (FLAT_X, FLAT_Y) for column in zip(*columns))

    stress = tuple(sum(algebra["stress"](metric, cotangent, form), ()) for form in forms)
    assert any(stress[0])
    assert stress[1] == flux["scale"](-5, stress[0])
    assert stress[2] == flux["scale"](-4, stress[0])

    bases, spins = flux["NULL_BASES"], flux["SPINS"]
    bare = tuple(tuple(phase(form, ZERO, cycle)[1] for cycle in basis)
                 for form, basis in zip(forms, bases))
    assert bare == ((0, 0), (0, Fraction(1, 2)))
    half_points = set(product((0, Fraction(1, 2)), repeat=2))
    for basis, x_coefficients, y_coefficients in zip(bases, FLAT_X, FLAT_Y):
        assert gcd(*area(*basis, pairs)) == 1
        assert tuple(dot(x_coefficients, cycle) for cycle in basis) == (1, 0)
        assert tuple(dot(y_coefficients, cycle) for cycle in basis) == (0, 1)
        assert {tuple(dot(spin, cycle) % 1 for cycle in basis) for spin in spins} == half_points

    grams = tuple(tuple(tuple(dot(left, apply(metric, right)) for right in basis)
                        for left in basis) for basis in bases)
    assert grams == (((Fraction(4, 5), Fraction(-1, 5)),
                      (Fraction(-1, 5), Fraction(4, 5))), ((2, 3), (3, 6)))

    # The five steps and the boundaries of the ten affine triangles.
    steps = tuple(flux["root"](i, 4) for i in range(4)) + ((-1,) * 4,)
    faces = []
    for left, right in combinations(steps, 2):
        chord = tuple(b - a for a, b in zip(left, right))
        assert flux["add"](flux["add"](left, chord), flux["scale"](-1, right)) == ZERO
        faces.append(tuple(dot(form, area(left, right, pairs)) for form in forms))
    assert sum((a % 2, b % 2, c % 2) == (1, 0, 1) for a, b, c in faces) == 3
    assert sum((a % 2, b % 2, c % 2) == (0, 1, 1) for a, b, c in faces) == 7

    orbit = set()
    stabilizer = []
    transfers = 0
    for order in permutations(range(5)):
        if algebra["parity"](order) == -1:
            continue
        transform = transpose(tuple(flux["root"](order[i], order[4]) for i in range(4)))
        assert algebra["determinant"](transform) == 1
        assert algebra["multiply"](algebra["multiply"](transpose(transform), cotangent),
                                   transform) == cotangent
        exterior = algebra["exterior_square"](transform)
        images = tuple(apply(exterior, form) for form in forms)
        orbit.add(images)
        if images == forms:
            stabilizer.append(order)
        assert tuple(algebra["index"](image) for image in images) == (0, 0, 3)
        corrections = tuple(flux["pullback_phase"](algebra, form, image, ZERO, transform)
                            for form, image in zip(forms, images))
        assert all(sum(column) == 0 for column in zip(*corrections))
        inverse_tangent = inverse(transpose(transform))
        for line, basis in enumerate(bases):
            for i, cycle in enumerate(basis):
                moved = apply(inverse_tangent, cycle)
                assert all(coordinate.denominator == 1 for coordinate in moved)
                assert dot(moved, apply(metric, moved)) == grams[line][i][i]
                original = bare[line][i]
                carried = phase(images[line], corrections[line], moved)[1]
                for generator in (FLAT_X[line], FLAT_Y[line]):
                    assert dot(apply(transform, generator), moved) == dot(generator, cycle)
                for spin, sign in product(spins, (-1, 1)):
                    assert (sign * carried + dot(apply(transform, spin), moved)) % 1 == (
                        sign * original + dot(spin, cycle)) % 1
                    transfers += 1
    assert len(orbit) == 20 and transfers == 60 * 2 * 2 * 16 * 2

    # Tangent (1 2 5) fixes the short form and rotates the long form's null lattice.
    tangent_order = (1, 4, 2, 3, 0)
    generator = transpose(tuple(steps[i] for i in tangent_order[:4]))
    assert tuple(apply(generator, cycle) for cycle in bases[0]) == bases[0]
    a, b = bases[1]
    columns = ((-2, 1), (-3, 1))
    assert tuple(apply(generator, cycle) for cycle in bases[1]) == tuple(
        flux["add"](flux["scale"](ca, a), flux["scale"](cb, b)) for ca, cb in columns)
    assert len(stabilizer) == 3
    assert tuple(apply(algebra["exterior_square"](transpose(generator)), form)
                 for form in forms) == forms
    difference = ((-3, -3), (1, 0))
    assert algebra["determinant"](difference) == 3
    fixed_characters = [(Fraction(k, 3), 0) for k in range(3)]
    assert all(all(dot(character, col) % 1 == 0 for col in transpose(difference))
               for character in fixed_characters)
    return grams, len(orbit), transfers, transpose(columns)


def torus_residue(value):
    return value - int(value.floor().unique_fmpz())


def interval_ticks(value):
    scaled = SCALE * value
    return [int(scaled.lower().floor().unique_fmpz()), int(scaled.upper().ceil().unique_fmpz())]


def enclose_extremum(extremum, values):
    return extremum(value.lower() for value in values).union(
        extremum(value.upper() for value in values))


def ball(rational):
    rational = Fraction(rational)
    return arb(rational.numerator) / rational.denominator


def dual_gram_minimum(clock, gram, inverse):
    # A coordinatewise nearest point has cost <= tr(gram^-1)/2 = 4/3.
    # Outside [-3,4]^2 the cost is >= 16/tr(gram) >= 2.
    assert sum(gram[i][i] for i in range(2)) <= 8
    precision = inverse(gram)
    assert sum(precision[i][i] for i in range(2)) == Fraction(8, 3)
    coefficients = tuple(ball(precision[i][j]) for i, j in ((0, 0), (0, 1), (1, 1)))
    a, b, c = coefficients
    trial = []
    for m, n in product(range(-3, 5), repeat=2):
        dx, dy = clock[0] - m, clock[1] - n
        trial.append(a * dx**2 + 2 * b * dx * dy + c * dy**2)
    return enclose_extremum(min, trial)


def height_readout(index, cut, expected_signs, hardy_z, frequencies, grams, inverse):
    left, right = (arb(tick) / HEIGHT_SCALE for tick in (cut, cut + 1))
    counts = tuple(int(value.zeta_nzeros().unique_fmpz()) for value in (left, right))
    assert counts == (index - 1, index)
    hardy = tuple(hardy_z(value) for value in (left, right))
    assert all(sign * value > 0 for sign, value in zip(expected_signs, hardy))

    height = left.union(right)
    turns = tuple(torus_residue(height * frequency) for frequency in frequencies)
    doubled = tuple(torus_residue(2 * v) for v in turns)
    distances = tuple(enclose_extremum(min, (v, 1 - v)) for v in doubled)
    assert all(0 < d < arb(1) / 2 for d in distances)
    delta = enclose_extremum(max, distances)
    assert delta > arb(1) / 4
    cycle_factors = [enclose_extremum(max, [d**2 / ball(gram[i][i])
                                           for i, d in enumerate(distances)]) for gram in grams]
    dual_factors = [dual_gram_minimum(doubled, gram, inverse) for gram in grams]
    third_line_lower = 4 * arb.pi() * arb(3).sqrt()
    assert third_line_lower > arb.pi()**2 * enclose_extremum(max, dual_factors)
    assert all(sharp.lower() > cycle.upper() for sharp, cycle in zip(dual_factors, cycle_factors))
    return {
        "index": index,
        "height_cut_ticks": [cut, cut + 1],
        "height_cut_denominator": HEIGHT_SCALE,
        "zero_counts": counts,
        "hardy_z_signs": expected_signs,
        "raw_turns_e12": [interval_ticks(v) for v in turns],
        "distance_of_doubled_turns_e12": [interval_ticks(d) for d in distances],
        "max_distance_e12": interval_ticks(delta),
        "D2_over_pi2_cycle_factors_uv_e12": [interval_ticks(v) for v in cycle_factors],
        "D2_over_pi2_dual_gram_factors_uv_e12": [interval_ticks(v) for v in dual_factors],
        "whole_gap_from_cycles_e12": interval_ticks(
            arb.pi() * enclose_extremum(min, cycle_factors).sqrt()),
        "whole_gap_from_dual_gram_e12": interval_ticks(
            arb.pi() * enclose_extremum(min, dual_factors).sqrt()),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the certificate without Python optimization.")
    for name, expected in SOURCES.items():
        if sha256(source_path(name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for {name}")
    flux = run_path(str(source_path("native-three-flavor-flux-orbits-kinetic-gap.py")))
    algebra = run_path(str(source_path("three-family-cartan-native-metric-discriminant.py")))
    hardy_z = run_path(str(source_path("four-high-magnetic-targets.py")))["hardy_z"]
    grams, orbit, transfers, stabilizer = geometry_certificate(flux, algebra)
    ctx.threads = 1
    with ctx.workprec(192):
        frequencies, radicands = frequency_certificate()
        samples = [height_readout(index, cut, signs, hardy_z, frequencies, grams, algebra["inverse"])
                   for index, (cut, signs) in HEIGHT_CUTS.items()]
    threshold = Fraction(1, 4)
    density = 1 - (2 * threshold)**2
    assert density == Fraction(3, 4)
    print(json.dumps({
        "flux_commit": FLUX_COMMIT,
        "source_sha256": SOURCES,
        "clock_imaginary_square_numerators": radicands,
        "clock_numerical_tick_denominator": SCALE,
        "A5_flux_orbit": orbit,
        "spin_flavor_cycle_transfers": transfers,
        "stabilizer_on_Nv": stabilizer,
        "prescribed_gap_trivial_or_order_two": "pi/(4*sqrt(6))",
        "certified_subset_density": str(density),
        "height_readouts": samples,
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
