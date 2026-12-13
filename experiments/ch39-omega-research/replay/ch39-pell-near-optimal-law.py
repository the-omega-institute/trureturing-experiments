"""Exact deficit-to-law certificate for the signed Pell panel (Book #8453)."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path


PIN = "271ac2f0724154c41ac753ef5bba1dc5d2126c2a"
source = Path(__file__).with_name("ch39-pell-parity-frontier.py")
if not __debug__:
    raise SystemExit("This replay uses assertions. Run Python without -O.")
if sha256(source.read_bytes()).hexdigest() != (
    "0e1d09c3eb9b7766c82b7d94bf12fd866c1685f51fb284366e02a0eb365e298a"
):
    raise SystemExit(f"{source.name} differs from the input at {PIN}")
spec = spec_from_file_location("pell_parity_frontier", source)
assert spec is not None and spec.loader is not None
frontier = module_from_spec(spec)
spec.loader.exec_module(frontier)

original, model = frontier.original, frontier.model
I, zero, r, d = frontier.I, frontier.zero, frontier.r, frontier.d
add, scale, mul, trace = original.add, original.scale, original.mul, original.trace
probes, psd = original.probes, original.positive_semidefinite
contexts, signs = frontier.contexts, frontier.signs
parity = frontier.parity_projectors
g = (0, 1, 1 + r, (5 + 6 * r) / 4, (1 + r) * (1 + r))
symbols = (-1, 0, 1)  # 0 is a wing erasure within an accepted report.


def kept(policy):
    return tuple(index for index, pair in enumerate(policy) if pair is not None)


def win_operator(policy, *, parity_score=False):
    terms = []
    for (x, y), pair in zip(contexts, policy):
        if pair in signs:
            terms.append(parity[x ^ y, pair[0] * pair[1]] if parity_score
                         else probes[x, y][pair])
    return add(zero, *terms)


def complete_reports(policy, indices):
    """Extend consistent reports on the given indices to a full local table."""
    left, right = [1, 1], [1, 1]
    for index in indices:
        x, y = contexts[index]
        left[x], right[y] = policy[index]
    return frontier.local_pair_policy(left, right)


def acceptance_contrast(rates):
    return sum(rates[:3]) - rates[3]


def check_tables():
    local = {frontier.local_pair_policy(left, right)
             for left, right in product(product((None, *symbols), repeat=2), repeat=2)}
    counts = Counter()
    checked_slacks = set()
    checked_repair_gaps = set()
    three_policy = ((1, 1), (1, 1), (1, 1), None)
    three_spectrum = traces_of_powers(win_operator(three_policy))
    # beta = (6r - sqrt(17))/4 is strictly between 0 and 3/100.
    lower = 6 * r - F(3, 25)
    assert 6 * r * (6 * r) == 18 and lower.nonnegative()
    assert (17 - lower * lower).nonnegative() and lower * lower != 17
    generic_gap = {2: F(1, 5), 3: F(1, 4), 4: F(1, 4)}
    for policy in product((None, *product(symbols, repeat=2)), repeat=4):
        indices = kept(policy)
        k = len(indices)
        binary = tuple(pair if pair in signs else None for pair in policy)
        gap = add(scale(g[k], I), scale(-1, win_operator(binary)))
        key = (k, binary)
        if key not in checked_slacks:
            parity_win = win_operator(binary, parity_score=True)
            assert psd(gap), policy
            assert psd(add(scale(2 + (k - 2) * r, I), scale(-1, parity_win))), policy
            assert psd(add(scale(1 + (k - 1) * d, I), scale(F(2, 3), gap),
                           scale(-1, parity_win))), policy
            checked_slacks.add(key)
        counts["tables"] += 1

        contrast = acceptance_contrast(tuple(pair is not None for pair in policy))
        if policy in local:
            assert contrast <= 2
            counts["local_tables"] += 1
            continue
        assert k in (2, 3, 4)
        full = complete_reports(policy, indices)
        consistent_three = k == 3 and binary == policy and all(full[i] == policy[i] for i in indices)
        if consistent_three:
            assert traces_of_powers(win_operator(policy)) == three_spectrum
            edge = next((i, j) for i, j in product(indices, repeat=2)
                        if i < j and sum(a != b for a, b in zip(contexts[i], contexts[j])) == 1)
            restricted = tuple(pair if i in edge else None for i, pair in enumerate(full))
            assert full in local and restricted in local
            repair = ((F(1, 2), full), (F(1, 2), restricted))
            full_bound, accepted_bound = 1, F(1, 2)
            counts["three_context_repairs"] += 1
        else:
            floor = generic_gap[k]
            if key not in checked_repair_gaps:
                assert psd(add(gap, scale(-floor, I))), policy
                checked_repair_gaps.add(key)
            assert floor >= F(3, 100) * max(1, F(k, 3), 4, 2 * k)
            repair = ((F(k, 4), ((0, 0),) * 4), (F(4 - k, 4), (None,) * 4))
            assert all(candidate in local for _, candidate in repair)
            full_bound, accepted_bound = 4, k
            counts["generic_repairs"] += 1

        full_cost = accepted_cost = repaired_count = 0
        for weight, candidate in repair:
            repaired_count += weight * len(kept(candidate))
            for old, new in zip(policy, candidate):
                if old != new:
                    full_cost += weight
                    accepted_cost += weight * F(int(old is not None) + int(new is not None), 2)
        assert repaired_count == k
        assert full_cost <= full_bound and accepted_cost <= accepted_bound

        # Opposite contexts touch distinct wing settings. A joint gate can
        # preserve the whole mask while completing reports on its larger class.
        preserved = max((tuple(i for i in indices if frontier.selected_axes[i][0] == axis)
                         for axis in model.AXES), key=len)
        completed = complete_reports(policy, preserved)
        gated = tuple(completed[i] if i in indices else None for i in range(4))
        assert completed in local and kept(gated) == indices
        changed = sum(old != new for old, new in zip(gated, policy))
        assert changed <= {2: 1, 3: 1, 4: 2}[k]
        if changed:
            assert not consistent_three
            assert changed <= 8 * generic_gap[k]
        counts["joint_gate_repairs"] += 1

    assert len(checked_slacks) == 1125
    assert counts == {
        "tables": 10000, "local_tables": 226, "three_context_repairs": 64,
        "generic_repairs": 9710, "joint_gate_repairs": 9774,
    }
    return {**counts, "distinct_operator_cases": len(checked_slacks),
            "distinct_generic_repair_gaps": len(checked_repair_gaps),
            "parity_deficit_multiplier": "2/3"}


def traces_of_powers(operator):
    power = I
    traces = []
    for _ in range(4):
        power = mul(power, operator)
        traces.append(trace(power))
    return tuple(traces)


def check_gram_extremizers():
    pair = (1, 1)
    opposite = win_operator((pair, None, None, pair))
    three = win_operator((pair, pair, pair, None))
    four = win_operator((pair, (-1, 1), pair, pair))
    three_gram = ((1, r, r, 0), (r, 1, F(1, 2), 0), (r, F(1, 2), 1, 0), (0, 0, 0, 0))
    four_gram = ((1, 0, r, F(1, 2)), (0, 1, F(1, 2), r),
                 (r, F(1, 2), 1, r), (F(1, 2), r, r, 1))
    assert traces_of_powers(opposite) == (2, F(5, 2), F(7, 2), F(41, 8))
    assert traces_of_powers(three) == traces_of_powers(three_gram)
    assert traces_of_powers(four) == traces_of_powers(four_gram)
    return 3


def record_stats(records):
    """Read exact context acceptance and both pooled score numerators."""
    assert add(*(effect for effect, _ in records)) == I
    assert all(psd(effect) for effect, _ in records)
    acceptance = tuple(add(zero, *(effect for effect, policy in records if i in kept(policy)))
                       for i in range(4))
    rates = tuple(F(1, 4) * trace(effect) for effect in acceptance)
    wins = tuple(sum(original.expect(effect, win_operator(policy, parity_score=score))
                     for effect, policy in records) * F(1, 16) for score in (False, True))
    return acceptance, rates, wins


def check_rank_two_spectrum(operator, plane, center, discriminant):
    """Certify the top projector plane/2 + 2*centered/sqrt(discriminant)."""
    centered = add(mul(operator, plane), scale(-center, plane))
    assert plane == model.transpose(plane) and mul(plane, plane) == plane and trace(plane) == 2
    assert centered == model.transpose(centered) and trace(centered) == 0
    assert mul(centered, plane) == centered
    assert mul(centered, centered) == scale(F(discriminant, 16), plane)
    return centered


def check_sharpness():
    # Check all 16 spectral effects coefficientwise in 1 and 1/sqrt(17).
    mask = (0, 1, 2)
    paulis = (model.I2, model.X, model.Z, mul(model.X, model.Z))
    planes, centered_terms, policies = [], [], set()
    for left, right in product(signs, repeat=2):
        full = frontier.local_pair_policy(left, right)
        policy = (*full[:3], None)
        operator = win_operator(policy)
        polynomial = add(mul(operator, operator), scale(F(-5, 2), operator), scale(F(1, 2), I))
        plane = add(I, scale(-4, mul(polynomial, polynomial)))
        centered = check_rank_two_spectrum(operator, plane, F(5, 4), 17)
        complement = add(I, scale(-1, plane))
        other = mul(operator, complement)
        assert mul(other, other) == scale(F(1, 2), other)
        assert acceptance_contrast(tuple(i in mask for i in range(4))) == 3
        assert kept(policy) == mask and frontier.factors_locally(full)
        policies.add(policy)
        planes.append(plane)
        centered_terms.append(centered)
    assert len(policies) == 16
    assert add(*planes) == scale(8, I) and add(*centered_terms) == zero
    # The tensor Pauli conjugates depolarize each real matrix unit.
    unitaries = [model.tensor(left, right) for left, right in product(paulis, repeat=2)]
    for row, col in product(range(4), repeat=2):
        unit = tuple(tuple(int((i, j) == (row, col)) for j in range(4)) for i in range(4))
        assert add(*(mul(mul(u, unit), model.transpose(u)) for u in unitaries)) == (
            scale(4 * int(row == col), I)
        )

    # The local frontier mixture uses one fixed contained edge and the full grid.
    left_parent, right_parent = map(original.noisy_parent, (model.LEFT, model.RIGHT))
    edge_records = [
        (model.tensor(original.left[0, s], right_parent[v]),
         frontier.local_pair_policy((s, None), v))
        for s, v in product(model.SIGNS, signs)
    ]
    full_records = [(model.tensor(left_parent[u], right_parent[v]),
                     frontier.local_pair_policy(u, v)) for u, v in product(signs, repeat=2)]
    for records, k in ((edge_records, 2), (full_records, 4)):
        _, rates, (win, _) = record_stats(records)
        assert sum(rates) == k and acceptance_contrast(rates) == 2
        assert 4 * win == g[k]
    assert g[3] == (g[2] + g[4]) / 2
    return {
        "spectral_effects": len(policies),
        "mixed_yield": "3/4",
        "deficit": "t*(3*sqrt(2)-sqrt(17))/16",
        "bad_record_masses": "t",
        "distances_full_accepted_subprobability_conditional": ["t/4", "t/8", "t/6"],
    }


def check_perfect_parity():
    planes, centered_terms, scalar_records = [], [], []
    for axis, (s, t), (u, v) in product(model.AXES, signs, signs):
        if s * t != u * v:
            continue
        matched = (axis, 0)
        opposite = (1 - axis, 1)
        policy = tuple((s, t) if c == matched else (u, v) if c == opposite else None
                       for c in contexts)
        plane = parity[axis, s * t]
        assert win_operator(policy, parity_score=True) == scale(2, plane)
        operator = win_operator(policy)
        compressed = mul(mul(plane, operator), plane)
        centered = check_rank_two_spectrum(compressed, plane, F(3, 4), 5)
        planes.append(plane)
        centered_terms.append(centered)

        aligned = probes[matched][s, t]
        product_axis = model.tensor(model.LEFT[opposite[0]], model.RIGHT[opposite[1]])
        correction = mul(mul(product_axis, frontier.parity_axes[axis]), plane)
        assert trace(mul(product_axis, frontier.parity_axes[axis])) == 0
        assert mul(aligned, plane) == aligned and psd(add(plane, scale(-1, aligned)))
        assert compressed == add(aligned, scale(F(1, 4), add(plane, correction)))
        if (s, t) == (u, v):
            scalar_records.append((scale(F(1, 2), aligned), policy))

    assert len(planes) == 16
    assert add(*planes) == scale(8, I) and add(*centered_terms) == zero
    acceptance, rates, wins = record_stats(scalar_records)
    assert acceptance == (scale(F(1, 2), I),) * 4
    assert rates == (F(1, 2),) * 4 and wins == (F(5, 16), F(1, 2))
    _, half, _, _ = frontier.control_records()
    _, _, wins = record_stats(half)
    assert wins == (F(3, 16), F(1, 2))
    return {"spectral_effects": len(planes), "pooled_original_score": "(3+sqrt(5))/8",
            "pooled_deficit": "(1+2*sqrt(2)-sqrt(5))/16",
            "scalar_success_original_score": "5/8", "frontier_control_original_score": "3/8"}


def main():
    frontier.check_panel()
    assert all((a - b).nonnegative()
               for a, b in zip((1, r, g[3] - g[2]), (r, g[3] - g[2], 0)))
    assert g[4] - g[3] == g[3] - g[2]
    print(json.dumps({
        "input_commit": PIN,
        "tables_and_repairs": check_tables(),
        "gram_extremizers": check_gram_extremizers(),
        "sharpness": check_sharpness(),
        "perfect_parity_at_half_yield": check_perfect_parity(),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
