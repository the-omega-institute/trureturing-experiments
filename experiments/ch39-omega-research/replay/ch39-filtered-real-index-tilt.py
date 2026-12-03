"""Exact certificate for the sharp real index tilt and its two Pell branches."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


SOURCE = "ch39-five-step-orientation-loop.py"
SOURCE_SHA256 = "7dd54272e12009159946affc774989eca4bb9e764a7c04b2a430eadfc6e7a4c1"
MODULUS = 13**2
SEED = (-3, -1, 2, -2, -2, -2)


def dot(left, right):
    return sum(x * y for x, y in zip(left, right))


def action_certificate():
    source = Path(__file__).with_name(SOURCE)
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA256
    original = run_path(str(source))
    pairs = original["PAIRS"]
    steps = original["STEPS"]

    def faces(form):
        return tuple(
            sum(c * (left[i] * right[j] - left[j] * right[i])
                for c, (i, j) in zip(form, pairs))
            for left, right in combinations(steps, 2)
        )

    def co_metric(i, j):
        return 1 + int(i == j)

    metric = tuple(
        tuple(co_metric(i, k) * co_metric(j, l) - co_metric(i, l) * co_metric(j, k)
              for k, l in pairs)
        for i, j in pairs
    )
    basis = tuple(tuple(int(i == j) for i in range(6)) for j in range(6))
    assert metric == tuple(tuple(dot(faces(a), faces(b)) for b in basis) for a in basis)
    wedge = tuple(
        tuple((-1)**sum(x > y for x in a for y in b) if len(set(a + b)) == 4 else 0
              for b in pairs)
        for a in pairs
    )
    scaled_star = tuple(
        tuple(dot(row, column) for column in zip(*metric)) for row in wedge
    )

    def star_numerator(form):
        return tuple(dot(row, form) for row in scaled_star)

    def pfaffian(form):
        value = dot(form, (dot(row, form) for row in wedge))
        assert value == 2 * original["pfaffian"](form)
        return value // 2

    def line_energy(form):
        return sum(x*x for x in faces(form))

    def weights(form):
        return 17 + sum(x % MODULUS == 0 for x in faces(form))**2

    assert all(star_numerator(star_numerator(column)) == tuple(5*x for x in column)
               for column in basis)
    dual = star_numerator(SEED)
    assert pfaffian(SEED) == pfaffian(dual) == 0
    assert (line_energy(SEED), dot(faces(SEED), faces(dual)), line_energy(dual)) == (36, 0, 180)
    assert pfaffian(tuple(a + b for a, b in zip(SEED, dual))) == 36
    assert faces(SEED) == (-3, -1, 2, 2, -2, -2, 1, -2, -1, -2)
    assert all(faces(SEED)) and weights(SEED) == 17

    p, q = 1, 0
    order = 182
    for exponent in range(1, order + 1):
        p, q = (9*p + 20*q) % MODULUS, (4*p + 9*q) % MODULUS
        assert ((p, q) == (1, 0)) == (exponent == order)
        if exponent == 91:
            assert (p, q) == (168, 0)

    def pell_power(exponent):
        p, q = 1, 0
        for _ in range(exponent):
            p, q = 9*p + 20*q, 4*p + 9*q
        return p, q

    def check_branch(p, q, sign):
        form = tuple(p*a + sign*q*b for a, b in zip(SEED, dual))
        inverse = tuple(-x for x in form)
        assert tuple(x % MODULUS for x in form) == tuple(x % MODULUS for x in SEED)
        assert weights(form) == weights(inverse) == 17
        assert pfaffian(form) == sign * 36*p*q
        index = pfaffian(form) + pfaffian(inverse)
        energy = (weights(form) + weights(inverse)) * line_energy(form)
        assert index == sign * 72*p*q and energy == 1224*(p*p + 5*q*q)
        return index, energy

    pell_examples = []
    for n in (1, 2):
        p, q = pell_power(order*n)
        assert p*p - 5*q*q == 1 and p > q > 0
        assert (p % MODULUS, q % MODULUS) == (1, 0)
        positive, energy = check_branch(p, q, 1)
        assert check_branch(p, q, -1) == (-positive, energy)
        assert energy*energy - 34**2*5*positive*positive == 1224**2
        pell_examples.append({"n": n, "absolute_index_digits": len(str(positive)),
                              "weighted_energy_digits": len(str(energy))})

    # A small witness also checks the branch signs at the rational trial tilt 77.
    trial_index, trial_energy = check_branch(339, 169, 1)
    assert check_branch(339, 169, -1) == (-trial_index, trial_energy)
    assert trial_energy - 77*trial_index < 0
    threshold_low, threshold_high = Fraction(760263, 10000), Fraction(760264, 10000)
    assert threshold_low**2 < 34**2*5 < threshold_high**2

    reference = original["split_frame"](original["SHORT"], original["LONG"])
    reference_weights = list(map(weights, reference))
    reference_energy = sum(weight*line_energy(form) for weight, form in zip(reference_weights, reference))
    assert reference_weights == [66, 26, 17, 66, 66]
    assert reference_energy == 1290 and sum(map(pfaffian, reference)) == 3

    return {
        "source_sha256": SOURCE_SHA256,
        "coordinate_pair_order": [[i + 1, j + 1] for i, j in pairs],
        "face_pair_order": list(combinations(range(1, 6), 2)),
        "modulus": MODULUS,
        "seed": SEED,
        "seed_faces": faces(SEED),
        "seed_face_residues": [x % MODULUS for x in faces(SEED)],
        "sqrt5_star_seed": dual,
        "sqrt5_star_seed_faces": faces(dual),
        "pell_unit_power_mod_169": order,
        "pell_half_period_residue": [168, 0],
        "pell_examples": pell_examples,
        "weighted_action_formula": "1224*(p^2+5*q^2)",
        "signed_index_formula": "sign*72*p*q",
        "critical_tilt": "34*sqrt(5)",
        "critical_tilt_rational_bracket": [str(threshold_low), str(threshold_high)],
        "trial_abs_mu_77": {"p": 339, "q": 169, "absolute_index": trial_index,
                           "weighted_action": trial_energy, "tilted_action": trial_energy - 77*trial_index},
        "reference_line_weights": reference_weights,
        "reference_weighted_action": reference_energy,
        "reference_signed_index": 3,
    }


if __name__ == "__main__":
    print(json.dumps(action_certificate(), indent=2))
