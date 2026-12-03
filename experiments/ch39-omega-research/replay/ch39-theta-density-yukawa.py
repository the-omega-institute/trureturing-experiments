"""Check the magnetic translation arithmetic and certify the Bradlow-limit mass gaps."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from flint import __FLINT_VERSION__, __version__, acb, arb, ctx

MODEL_INPUTS = {
    "ch39-theta-triple-all-couplings.md": (
        "9edb59975631295c9f001a9a7f455b77d8dd8e75",
        "16d0826971062f93070cddb644d7572dbc55de3423b6e9fbdaab683f41901d25",
    ),
    "ch39-matched-neutral-yukawa.md": (
        "506bb234ef97b38d7e58aefc3809ac65da8b72d5",
        "c3fd71a1c9e69956b3eb1ee149ba915530fc741041381f2df9cc8f579c41778d",
    ),
    "ch39-vortex-zeta-holonomy.md": (
        "fdb8a8885802c8bed006956c2852e89b879b04ae",
        "bd8d5234c055fcec371095e09c6a6eb7aa4e51c2b553780b8eb8676f198162f6",
    ),
}
GENERATOR = (1, 1, 1, 2)
DEGREES = (3, 3, 9, 9)
CHARGED_SECTORS = {"up": 2, "down": -1, "lepton": -3}
CUTOFF = 13
PRECISION = 128
GAP_UNITS = 10**6
POSITIVE_COUPLING_UPPER = Fraction(1, 20_000_000)
EIGENVALUE_SHIFT_PER_COUPLING_UPPER = 140


def probe_translation(k, charge):
    x, y, X, Y = k
    return y, -Fraction(x) - Fraction(charge * Y, 3), Fraction(Y, 3), Fraction(-X + charge * y, 3)


def verify_symmetries():
    # Ninth-turn coordinates for the intersection of the scalar and probe groups.
    records = {}
    scalar_group = tuple(product(range(0, 9, 3), range(0, 9, 3), range(9), range(9)))
    for sector, charge in CHARGED_SECTORS.items():
        intersection = []
        for a, b, c, d in scalar_group:
            contraction = (-b - charge * c, a, charge * a - 3 * d, 3 * c)
            if all(value % 9 == 0 for value in contraction):
                intersection.append((a, b, c, d))
        image = {sum(k * t for k, t in zip(GENERATOR, shift)) % 9 for shift in intersection}
        assert len(intersection) == 9 and image == {0, 3, 6}
        stabilizer = [list(shift) for shift in intersection
                      if sum(k * t for k, t in zip(GENERATOR, shift)) % 9 == 0]
        assert len(stabilizer) == 3
        generator = probe_translation(GENERATOR, charge)
        assert [int(9 * value) % 9 for value in generator] in stabilizer
        assert generator[2] == Fraction(2, 3)
        assert [j for j in range(9) if (2 * j) % 9 in image] == [0, 3, 6]
        records[sector] = stabilizer
    return records


def phase_sign(k, generator, t, first_degree, second_degree):
    d = (first_degree, first_degree, second_degree, second_degree)
    differences = [x - t * v for x, v in zip(k, generator)]
    assert all(x % divisor == 0 for x, divisor in zip(differences, d))
    a, b, c, e = (x // divisor for x, divisor in zip(differences, d))
    g1, g2, g3, g4 = generator
    parity = t * (1 + a * g2 + b * g1 + c * g4 + e * g3) + first_degree * a * b + second_degree * c * e
    return (-1 if parity % 2 else 1)


def modes():
    for t in range(9):
        axes = [[k for k in range(-CUTOFF, CUTOFF + 1) if (k - t * g) % d == 0]
                for g, d in zip(GENERATOR, DEGREES)]
        for k in product(*axes):
            x, y, X, Y = k
            norm_sq = 3 * (x*x + y*y) + X*X + Y*Y
            yield t, k, norm_sq, phase_sign(k, GENERATOR, t, 3, 9)


def moments(charge, first_covector_weight, delta, pi, weights, mode_rows):
    # second_covector_weight is the reciprocal of first_covector_weight.
    first = first_covector_weight
    second = 1 / first
    frequency_sum = ((first + 3 * second)**2 + charge**2).sqrt()
    zero_twist = [arb(0) for _ in range(9)]
    prime_cos = [arb(0) for _ in range(9)]
    prime_sin = [arb(0) for _ in range(9)]
    angles = {}
    for t, k, norm_sq, scalar_sign in mode_rows:
        x, y, X, Y = k
        shifted_X = X - charge * y
        probe_sign = phase_sign((x, y, shifted_X, Y), (1, 1, 1-charge, 2), t, 1, 3)
        a = probe_translation(k, charge)
        # |a|_g^2 uses the inverse of the covector weights.
        a1, a2, a3, a4 = (arb(v.numerator) / v.denominator if isinstance(v, Fraction) else arb(v)
                          for v in a)
        k_norm = first * (x*x + y*y) + second * (X*X + Y*Y)
        a_norm = second * (a1*a1 + a2*a2) + first * (a3*a3 + a4*a4)
        probe_weight = (-pi * (k_norm + 3 * a_norm) / (2 * frequency_sum)).exp()
        coefficient = scalar_sign * probe_sign * weights[norm_sq] * probe_weight
        zero_twist[t] += coefficient
        if Y not in angles:
            angle = -2 * pi * delta * charge * Y / 3
            angles[Y] = angle.cos(), angle.sin()
        cos_angle, sin_angle = angles[Y]
        prime_cos[t] += coefficient * cos_angle
        prime_sin[t] += coefficient * sin_angle
    return zero_twist, prime_cos, prime_sin


def eigenvalues(real, imag, j, trig, tail):
    return [sum(real[t] * trig[(j*t - 3*s*t) % 9][0] -
                imag[t] * trig[(j*t - 3*s*t) % 9][1] for t in range(9)) + arb(0, tail)
            for s in range(3)]


def record_gaps(values, tie_index=None):
    gaps = []
    for a, b in combinations(range(3), 2):
        difference = values[a] - values[b]
        if tie_index is not None and tie_index not in (a, b):
            assert difference.contains(0)
            continue
        lower = difference.abs_lower()
        # Round the certified lower endpoint down to integer millionths for a stable record.
        bound = int((lower * GAP_UNITS).floor().unique_fmpz())
        assert Fraction(bound, GAP_UNITS) > 2 * EIGENVALUE_SHIFT_PER_COUPLING_UPPER * POSITIVE_COUPLING_UPPER
        assert lower > arb(bound) / GAP_UNITS
        gaps.append(bound)
    return min(gaps)


def main():
    for name, (_, expected) in MODEL_INPUTS.items():
        assert sha256(Path(__file__).with_name(name).read_bytes()).hexdigest() == expected, name
    assert (__version__, __FLINT_VERSION__) == ("0.9.0", "3.6.0")
    ctx.prec = PRECISION
    pi = arb.pi()
    assert pi > 3 and 1 + (6 * pi).sqrt() < 6
    assert 4 * pi**2 / arb(3).sqrt() > 20 > arb(100).log()
    assert 2 * pi * (5 - arb(13).sqrt()) > 4
    assert 2 * pi * (arb(21).sqrt() - 3) > 4
    assert Fraction(83, 17) < 5
    assert Fraction(83, 50) * (64 + 16) < EIGENVALUE_SHIFT_PER_COUPLING_UPPER
    assert 32 * POSITIVE_COUPLING_UPPER <= 1
    gamma = acb.zeta_zero(1).imag
    delta = gamma * arb(19).log() / (2 * pi)
    trig = [((2 * pi * t / 9).cos(), (2 * pi * t / 9).sin()) for t in range(9)]
    tail = 8 * 6**3 * (-arb((CUTOFF + 1)**2) / 6).exp() / (
        1 - (-arb(2 * CUTOFF + 3) / 6).exp())
    assert tail < arb(1) / 10**9
    weights = [(-pi * n / 18).exp() for n in range(8 * CUTOFF**2 + 1)]
    mode_rows = tuple(modes())
    assert len({k for _, k, _, _ in mode_rows}) == len(mode_rows)
    exact = verify_symmetries()
    output = {}
    for metric, scale in (("square", arb(1)), ("area_ratio_1_to_3", arb(3).sqrt())):
        output[metric] = {}
        for sector, charge in CHARGED_SECTORS.items():
            zero, prime_cos, prime_sin = moments(charge, scale, delta, pi, weights, mode_rows)
            untwisted = [record_gaps(eigenvalues(zero, [arb(0)] * 9, j, trig, tail),
                                     tie_index=j//3 if j % 3 == 0 else None)
                         for j in range(9)]
            prime = record_gaps(eigenvalues(prime_cos, prime_sin, 0, trig, tail))
            output[metric][sector] = {
                "zero_twist_by_theta_index": untwisted,
                "prime19_first_zero_theta_index_0": prime,
            }

    return {
        "model_inputs": MODEL_INPUTS,
        "engine": {"python_flint": __version__, "flint": __FLINT_VERSION__, "precision_bits": PRECISION},
        "spin_structure": "periodic",
        "wavevector_cutoff": CUTOFF,
        "finite_modes": len(mode_rows),
        "omitted_absolute_weight_upper": "1/1000000000",
        "probe_subgroup_in_ninth_turns": exact,
        "character_multiplicities": [1, 1, 1],
        "zero_twist_protected_theta_indices": [0, 3, 6],
        "unprotected_theta_indices": [1, 2, 4, 5, 7, 8],
        "prime19_first_zero": gamma.str(25, radius=True),
        "strict_lower_mass_gaps_in_millionths_at_bradlow_excluding_protected_pairs": output,
        "certified_positive_C_open_lower": "0",
        "certified_positive_C_inclusive_upper": str(POSITIVE_COUPLING_UPPER),
        "normalized_eigenvalue_shift_upper_per_C": EIGENVALUE_SHIFT_PER_COUPLING_UPPER,
        "all_coupling_singular_value_ratio_upper": str(Fraction(83, 17)**2),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    print(json.dumps(main(), indent=2))
