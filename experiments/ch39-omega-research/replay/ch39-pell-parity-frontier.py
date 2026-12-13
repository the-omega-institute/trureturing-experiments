"""Exact parity frontiers and original-score equality on the Pell panel."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path


PIN = "5b437c99433d7606b6a9eed2059d50a9da30e7b7"
INPUT_SHA256 = {
    "ch39-pell-upstream-retention.py":
        "8d7515e4cb95e443749e35baaa125faae8d28538c0b079241d300c888acbf8d2",
    "ch39-pell-two-region-compatibility.py":
        "46923a724825c6e20a225e577fa4acbac06736e4621893eaff55dccfbf59fcf1",
}

if not __debug__:
    raise SystemExit("This replay uses assertions. Run Python without -O.")
for filename, digest in INPUT_SHA256.items():
    if sha256(Path(__file__).with_name(filename).read_bytes()).hexdigest() != digest:
        raise SystemExit(f"{filename} differs from the input at {PIN}")

spec = spec_from_file_location(
    "pell_upstream_retention", Path(__file__).with_name("ch39-pell-upstream-retention.py")
)
assert spec is not None and spec.loader is not None
original = module_from_spec(spec)
spec.loader.exec_module(original)

model = original.model
I, zero = original.I, original.zero
add, scale, tensor = original.add, original.scale, original.tensor
expect = original.expect
contexts, signs = original.contexts, original.signs
bits, axes = model.SIGNS, model.AXES
r = original.r
d = (1 + 2 * r) / 3
selected_axes = tuple((x ^ y, 0) for x, y in contexts)

parity_axes = tuple(tensor(a, model.RIGHT[0]) for a in model.LEFT)
parity_projectors = {
    (axis, p): scale(F(1, 2), add(I, scale(p, parity_axes[axis])))
    for axis, p in product(axes, bits)
}


def check_panel():
    model.check_coordinates()
    first, second = parity_axes
    for operator in parity_axes:
        assert operator == model.transpose(operator)
        assert model.trace(operator) == 0
        assert model.matmul(operator, operator) == I
    assert add(model.matmul(first, second), model.matmul(second, first)) == zero
    for prepared in contexts:
        assert add(*original.probes[prepared].values()) == I
    for (axis, p), projector in parity_projectors.items():
        row = original.probes[axis, 0]
        assert projector == add(*(row[s, t] for s, t in signs if s * t == p))


def check_parity_slacks():
    # Zero denotes a local rejection or a communicating rejection.
    options = (0, *bits)
    local = (
        tuple(left[x] * right[y] for x, y in contexts)
        for left, right in product(product(options, repeat=2), repeat=2)
    )
    communicating = product(options, repeat=4)
    counts_by_class = {}
    for name, policies, knot, slope, expected_counts in (
        ("local", local, 1, d, [17, 16, 32, 0, 16]),
        ("communicating", communicating, 2, r, [1, 8, 24, 32, 16]),
    ):
        counts = Counter()
        slacks = 0
        for policy in policies:
            wins = [parity_projectors[x ^ y, p]
                    for (x, y), p in zip(contexts, policy) if p]
            k = len(wins)
            win_operator = add(zero, *wins)
            for bound in (k, knot + (k - knot) * slope):
                slack = add(scale(bound, I), scale(-1, win_operator))
                assert original.positive_semidefinite(slack), (name, policy, str(bound))
                slacks += 1
            counts[k] += 1
        assert [counts[k] for k in range(5)] == expected_counts
        assert slacks == 162
        counts_by_class[name] = {
            "policies_by_kept_context_count": expected_counts,
            "positive_semidefinite_slacks": slacks,
        }
    return counts_by_class


def local_pair_policy(left, right):
    return tuple((left[x], right[y]) if left[x] is not None and right[y] is not None
                 else None for x, y in contexts)


def factors_locally(policy):
    left, right = [None, None], [None, None]
    for (x, y), pair in zip(contexts, policy):
        if pair is not None:
            left[x], right[y] = pair
    return local_pair_policy(left, right) == policy


def control_records():
    # Use actual sharp product outcomes at both sharp controls, then keep their parity.
    quarter = []
    for (x0, y0), (s, t), fair in product(contexts, signs, bits):
        effect = scale(F(1, 8), original.probes[x0 ^ y0, 0][s, t])
        left = tuple(fair if x == x0 else None for x in axes)
        right = tuple(fair * s * t if y == y0 else None for y in axes)
        quarter.append((effect, local_pair_policy(left, right)))

    half = [
        (scale(F(1, 4), original.probes[axis, 0][s, t]),
         tuple((fair, fair * s * t) if x ^ y == axis else None for x, y in contexts))
        for axis, (s, t), fair in product(axes, signs, bits)
    ]

    # Measure the pinned Alice parent and sharp Bob Z before the settings.
    unit = []
    left_parent = original.noisy_parent(model.LEFT)
    for alice, bob, fair in product(signs, bits, bits):
        u, v = alice[0] * bob, alice[1] * bob
        effect = scale(F(1, 2), tensor(left_parent[alice], original.right[0, bob]))
        unit.append((effect, local_pair_policy((fair * u, fair * v), (fair, fair * u * v))))

    # The auxiliary score uses a fixed ZZ row and a setting-dependent sign flip.
    joint_sign = [
        (scale(F(1, 2), original.probes[0, 0][s, t]),
         tuple((fair, fair * s * t * (-1)**(x * y)) for x, y in contexts))
        for (s, t), fair in product(signs, bits)
    ]
    return quarter, half, unit, joint_sign


def check_control(records, h, visibility, scored_axes, parity_flips):
    law = original.accepted_laws(records)
    cells = scored_cells = 0
    win_weight = 0
    for index, (context, selected, flip) in enumerate(zip(contexts, scored_axes, parity_flips)):
        pair_effects = law[context]
        rejection = add(zero, *(effect for effect, policy in records if policy[index] is None))
        assert rejection == scale(1 - h, I)
        assert add(*pair_effects.values()) == scale(h, I)
        for (a, b), effect in pair_effects.items():
            expected = add(I, scale(visibility * a * b * flip, parity_axes[selected[0]]))
            assert effect == scale(h / 4, expected)
        for wing, sign in product(range(2), bits):
            marginal = add(*(effect for pair, effect in pair_effects.items() if pair[wing] == sign))
            assert marginal == scale(h / 2, I)

        for prepared, row in original.probes.items():
            for (s, t), probe in row.items():
                moment = s * t if prepared == selected else 0
                assert expect(rejection, probe) == 1 - h
                probs = {pair: expect(effect, probe) for pair, effect in pair_effects.items()}
                for (a, b), prob in probs.items():
                    assert prob == (h / 4) * (1 + visibility * a * b * flip * moment)
                    assert model.Quadratic.lift(prob).nonnegative()
                assert sum(probs.values()) == h
                for wing, sign in product(range(2), bits):
                    assert sum(prob for pair, prob in probs.items() if pair[wing] == sign) == h / 2
                if prepared == selected:
                    scored_cells += 1
                    win_weight += sum(p for (a, b), p in probs.items() if a * b == s * t * flip)
                cells += 1

    assert (cells, scored_cells) == (64, 16)
    w = win_weight / scored_cells
    assert w == h * (1 + visibility) / 2
    return {
        "probe_context_cells": cells,
        "scored_cells": scored_cells,
        "h": str(h),
        "w": str(w),
        "conditional_parity_score": str(w / h) if h else None,
    }


def check_controls():
    quarter, half, unit, joint_sign = control_records()
    positive_flips = (1,) * len(contexts)
    result = {}
    for name, records, h, visibility, local in (
        ("reject_all", [(I, (None,) * len(contexts))], F(0), 0, True),
        ("local_quarter", quarter, F(1, 4), 1, True),
        ("communicating_half", half, F(1, 2), 1, False),
        ("local_unit", unit, F(1), r, True),
    ):
        assert all(factors_locally(policy) == local for _, policy in records), name
        result[name] = check_control(records, h, visibility, selected_axes, positive_flips)

    flips = tuple((-1)**(x * y) for x, y in contexts)
    fixed_axes = ((0, 0),) * len(contexts)
    result["communicating_unit_joint_sign"] = check_control(joint_sign, F(1), 1, fixed_axes, flips)

    local_tables = list(product(signs, repeat=2))
    assert len(local_tables) == 16
    for p in bits:
        wins = [sum(a * b == p * flip
                    for (a, b), flip in zip(local_pair_policy(left, right), flips))
                for left, right in local_tables]
        assert max(wins) == 3
    return result, len(local_tables) * len(bits)


def singular_psd(matrix):
    """A positive semidefinite matrix is singular iff a Schur pivot vanishes."""
    rows = [[model.Quadratic.lift(entry) for entry in row] for row in matrix]
    for index, row in enumerate(rows):
        pivot = row[index]
        if pivot == 0:
            return True
        for lower in rows[index + 1:]:
            multiplier = lower[index] / pivot
            for col in range(index + 1, len(row)):
                lower[col] -= multiplier * row[col]
    return False


def check_original_equality():
    g = (0, 1, 1 + r, 1 + r + r / 2 + F(1, 4), (1 + r) * (1 + r))
    assert all(model.Quadratic.lift(upper - lower).nonnegative() and upper != lower
               for lower, upper in zip(g, g[1:]))
    strict, singular = Counter(), Counter()
    for policy in product((None, *signs), repeat=len(contexts)):
        wins = [original.probes[c][pair] for c, pair in zip(contexts, policy) if pair is not None]
        k = len(wins)
        slack = add(scale(g[k], I), scale(-1, add(zero, *wins)))
        assert original.positive_semidefinite(slack), policy
        can_saturate = singular_psd(slack)
        assert can_saturate == factors_locally(policy), policy
        (singular if can_saturate else strict)[k] += 1
    singular_counts = [singular[k] for k in range(5)]
    strict_counts = [strict[k] for k in range(5)]
    assert singular_counts == [1, 16, 32, 0, 16]
    assert strict_counts == [0, 0, 64, 256, 240]
    return {
        "tested": sum(singular_counts) + sum(strict_counts),
        "locally_factorable_singular_by_kept_context_count": singular_counts,
        "strict_by_kept_context_count": strict_counts,
    }


def main():
    check_panel()
    controls, joint_sign_cases = check_controls()
    local_half_win = (1 + d) / 4
    gap = F(1, 2) - local_half_win
    assert local_half_win == (2 + r) / 6 and gap == (1 - r) / 6
    print(json.dumps({
        "input_commit": PIN,
        "parity_affine_slacks": check_parity_slacks(),
        "controls": controls,
        "probe_context_control_cells": sum(row["probe_context_cells"] for row in controls.values()),
        "joint_sign_local_table_prepared_parity_cases": joint_sign_cases,
        "original_binary_policy_equality": check_original_equality(),
        "half_yield_local_parity_score": str(2 * local_half_win),
        "half_yield_win_weight_gap": str(gap),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
