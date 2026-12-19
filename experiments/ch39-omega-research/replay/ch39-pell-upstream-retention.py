"""Exact score-versus-yield certificate for one upstream measurement."""

from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path
import sys


# Load the sibling with its repository filename, which contains hyphens.
path = Path(__file__).with_name("ch39-pell-two-region-compatibility.py")
spec = spec_from_file_location("compatibility_3756", path)
assert spec is not None and spec.loader is not None
model = module_from_spec(spec)
sys.modules[spec.name] = model
spec.loader.exec_module(model)

I, I2 = model.I4, model.I2
add, scale, tensor = model.matsum, model.scale, model.tensor
mul, trace, expect = model.matmul, model.trace, model.expectation
contexts, signs = model.CONTEXTS, model.SIGN_PAIRS
r, q = model.SQRT2 / 2, model.Q
zero = scale(0, I)
left = model.local_projectors(model.LEFT)
right = model.local_projectors(model.RIGHT)
probes = {
    (i, j): {(s, t): tensor(left[i, s], right[j, t]) for s, t in signs}
    for i, j in contexts
}


def positive_semidefinite(matrix):
    """Use exact Schur complements, including the zero-pivot case."""
    rows = [[model.Quadratic.lift(entry) for entry in row] for row in matrix]
    for i in range(len(rows)):
        pivot = rows[i][i]
        if not pivot.nonnegative():
            return False
        if pivot == 0:
            if any(entry != 0 for entry in rows[i][i + 1:]):
                return False
            continue
        for j in range(i + 1, len(rows)):
            for k in range(i + 1, len(rows)):
                rows[j][k] -= rows[j][i] * rows[i][k] / pivot
    return True


def scan_policies():
    counts = Counter()
    tested = 0
    for policy in product((None, *signs), repeat=len(contexts)):
        kept = [(context, pair) for context, pair in zip(contexts, policy) if pair is not None]
        k = len(kept)
        operator = add(zero, *(probes[context][pair] for context, pair in kept))
        # Three affine upper supports of the total-win function, in units of k.
        last_slope = (4 * q * q - (1 + r)) / 2
        supports = (k, 1 + (k - 1) * r, 1 + r + (k - 2) * last_slope)
        for bound in supports:
            assert positive_semidefinite(add(scale(bound, I), scale(-1, operator))), policy
            tested += 1
        counts[k] += 1
    assert tuple(counts[k] for k in range(5)) == (1, 16, 96, 256, 256)
    return {"policies_by_kept_context_count": dict(sorted(counts.items())),
            "positive_semidefinite_slacks": tested}


def noisy_parent(axes):
    return {
        u: scale(F(1, 4), add(I2, *(scale(r * u[i], axis)
                                    for i, axis in enumerate(axes))))
        for u in signs
    }


def accepted_laws(records):
    assert add(*(effect for effect, _ in records)) == I
    assert all(positive_semidefinite(effect) for effect, _ in records)
    return {
        context: {
            pair: add(zero, *(effect for effect, policy in records if policy[index] == pair))
            for pair in signs
        }
        for index, context in enumerate(contexts)
    }


def check_vertices():
    left_parent = noisy_parent(model.LEFT)
    right_parent = noisy_parent(model.RIGHT)
    # At yield 1/4 both settings must match the upstream sharp choices.
    quarter_records = [
        (scale(F(1, 4), probes[chosen][pair]),
         tuple(pair if chosen == context else None for context in contexts))
        for chosen, pair in product(contexts, signs)
    ]
    # At yield 1/2 Alice's sharp choice must match, and Bob reports a parent bit.
    half_records = [
        (scale(F(1, 2), tensor(left[i, s], right_parent[v])),
         tuple((s, v[y]) if i == x else None for x, y in contexts))
        for i, s, v in product(model.AXES, model.SIGNS, signs)
    ]
    # At unit yield both terminals always report their parent bits.
    unit_records = [
        (tensor(left_parent[u], right_parent[v]), tuple((u[x], v[y]) for x, y in contexts))
        for u, v in product(signs, repeat=2)
    ]
    quarter, half, unit = (accepted_laws(records)
                           for records in (quarter_records, half_records, unit_records))
    vertices = []
    for law, h, score in zip((quarter, half, unit),
                             (F(1, 4), F(1, 2), F(1)), (1, q, q * q)):
        for context in contexts:
            assert add(*law[context].values()) == scale(h, I)
            for pair in signs:
                assert expect(law[context][pair], probes[context][pair]) / h == score
        vertices.append([str(h), str(score), str(16 * h * score)])
    assert quarter == {key: {pair: scale(F(1, 4), proj) for pair, proj in law.items()}
                       for key, law in probes.items()}
    # The ideal common quantum branch gives the sharp pair effects at half yield.
    for context in contexts:
        for pair in signs:
            ideal = scale(F(1, 2), probes[context][pair])
            assert scale(2, quarter[context][pair]) == ideal
            assert expect(ideal, probes[context][pair]) == F(1, 2)
    return vertices, quarter, half


def check_calibration(quarter, half):
    axes = (*[tensor(axis, I2) for axis in model.LEFT],
            *[tensor(I2, axis) for axis in model.RIGHT])
    left_sum, right_sum = add(*axes[:2]), add(*axes[2:])
    common = add(scale(16, I), scale(-4, mul(left_sum, right_sum)),
                 scale(-1, add(left_sum, right_sum)))
    states = [scale(F(1, 64), add(common, scale(4, axis))) for axis in axes]
    assert all(trace(state) == 1 for state in states)
    # Coherent branch weights for three groups of input states, in units of 1/64.
    # Contexts are ZZ, ZX, XZ, XX and signs are --, -+, +-, ++.
    alice_match = (5, 8, 12, 7)
    bob_match = (5, 12, 8, 7)
    neither_matches = (7, 10, 10, 5)
    reference = (
        (alice_match, alice_match, neither_matches, neither_matches),
        (neither_matches, neither_matches, alice_match, alice_match),
        (bob_match, neither_matches, bob_match, neither_matches),
        (neither_matches, bob_match, neither_matches, bob_match),
    )
    counts = Counter()
    errors = []
    quarter_weights = []
    for j, state in enumerate(states):
        quarter_row = []
        for index, context in enumerate(contexts):
            quarter_pair_weights = [expect(quarter[context][pair], state) for pair in signs]
            half_pair_weights = [expect(half[context][pair], state) for pair in signs]
            original_weights = [F(weight, 64) for weight in reference[j][index]]
            assert quarter_pair_weights == [p / 2 for p in original_weights]
            assert 1 - sum(quarter_pair_weights) == F(3, 4)
            counts["coherent_pair_weights_reproduced_after_thinning"] += len(signs)
            quarter_row.append(list(map(str, quarter_pair_weights)))
            for wing in (0, 1):
                i = 2 * wing + context[wing]
                target = F(19 if i == j else 15, 32)
                quarter_plus = sum(w for pair, w in zip(signs, quarter_pair_weights) if pair[wing] == 1)
                half_plus = sum(w for pair, w in zip(signs, half_pair_weights) if pair[wing] == 1)
                assert 4 * quarter_plus == target
                counts["quarter_yield_contextwise_marginals_exact"] += 1
                delta = 2 * half_plus - target
                expected_delta = 0 if wing == 0 else (r - 1) * (target - F(1, 2))
                assert delta == expected_delta
                errors.append(delta if delta.nonnegative() else -delta)
        quarter_weights.append(quarter_row)
    max_half_error = 3 * (1 - r) / 32
    assert max_half_error in errors
    assert all((max_half_error - error).nonnegative() for error in errors)
    necessary_half_error = (1 - r) * (1 - r) / 32
    assert (max_half_error - necessary_half_error).nonnegative()
    return {
        **counts,
        "quarter_yield_joint_weights": quarter_weights,
        "half_yield_attainer_max_plus_error": str(max_half_error),
        "half_yield_necessary_max_plus_error": str(necessary_half_error),
    }


def main():
    model.check_coordinates()
    scan = scan_policies()
    vertices, quarter, half = check_vertices()
    print(json.dumps({
        **scan,
        "attained_vertices_yield_score_win_sum": vertices,
        **check_calibration(quarter, half),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
