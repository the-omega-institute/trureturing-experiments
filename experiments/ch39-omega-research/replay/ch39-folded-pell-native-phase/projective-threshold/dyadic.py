"""Verify the fixed Pell frame identities and complete dyadic residue closures."""
import argparse
from collections import Counter, deque
from fractions import Fraction
from functools import reduce
from hashlib import sha256
import json
from math import comb, gcd
from pathlib import Path
from runpy import run_path


SEED = (4, 1, 2, 0, 0)
H = ((1, 0, 1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (-1, 0, 1, 0))
W = (2, 1, 1, -2)
BELL = ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))
NATIVE_COMMIT = "33b070763fe518b562f133e8d4abe9b2ea54f734"
NATIVE_TREE = "73d769caf4c5e6f478f8b8202b703f81be32292d"
INPUT_SHA256 = "bce6f90e0a24e3f2ad0577061167adf7bc1716245f13bb3a1afc8ef298768224"
DIRECTORY = Path(__file__).resolve().parent


def scale(matrix, multiplier):
    return tuple(tuple(multiplier * entry for entry in row) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix))


def product(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in transpose(right)) for row in left)


def diagonal(matrix):
    return tuple(tuple(matrix[i][j] if i == j else 0 for j in range(4))
                 for i in range(4))


def expand(state):
    u, v, z, h, k = state
    return ((u, z, 0, 0), (z, v, 0, 0), (0, 0, h, 0), (0, 0, 0, k))


def pinch(state, row, t):
    u, v, z, h, k = state
    s = 1 - t
    if row == 1:
        return (s*u+t*h, s*v+t*k, (1-2*t)*z, t*u+s*h, t*v+s*k)
    if row == 2:
        return (s*u+t*k, s*v+t*h, (1-2*t)*z, t*v+s*h, t*u+s*k)
    return (s*u+t*v, t*u+s*v, z, s*h+t*k, t*h+s*k)


def square(state):
    u, v, z, h, k = state
    return (u*u+z*z, v*v+z*z, z*(u+v), h*h, k*k)


def readout(state):
    u, v, z, h, k = state
    return 10*z - 2*u - 12*v - 7*(h+k)


def verify_frames(model):
    identity = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    root = scale(identity, 2)
    gates = tuple(tuple(map(tuple, g)) for g in model["gates_twice"])
    assert len(gates) == len(set(gates)) == 64
    assert tuple(map(tuple, model["bell"])) == BELL
    assert all(product(gate, transpose(gate)) == scale(identity, 4) for gate in gates)
    assert product(transpose(H), H) == root
    assert product(product(transpose(H), tuple(tuple(i*j for j in W) for i in W)), H) == scale(expand(SEED), 4)
    assert product(gates[16], gates[11]) == scale(identity, 4)
    assert product(gates[11], tuple((i,) for i in W)) == ((6,), (0,), (0,), (2,))

    seen = {root}
    queue = deque([root])
    while queue:
        frame = queue.popleft()
        for gate in gates:
            doubled = product(gate, frame)
            assert all(entry % 2 == 0 for row in doubled for entry in row)
            successor = tuple(tuple(entry // 2 for entry in row) for row in doubled)
            if successor not in seen:
                seen.add(successor)
                queue.append(successor)
    assert len(seen) == 576

    units = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))
    expected = {
        tuple(scale(expand(pinch(unit, row, Fraction(1, 2))), 64) for unit in units): row
        for row in (1, 2, 3)
    }
    assert len(expected) == 3
    row_counts = Counter()
    matching = Counter()
    block_bell = ((2, 2, 0, 0), (2, -2, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0))
    assert product(product(transpose(H), BELL), H) == scale(block_bell, 2)
    assert readout(SEED) == 0
    assert all(
        2*readout(unit) == 5*(2*unit[0] - 2*unit[1] + 4*unit[2])
                           - 14*(unit[0] + unit[1] + unit[3] + unit[4])
        for unit in units
    )

    for frame in seen:
        assert product(frame, transpose(frame)) == scale(identity, 4)
        block_to_lab_twice = product(frame, H)
        lab_to_block_twice = transpose(block_to_lab_twice)
        row = expected[projections_for(block_to_lab_twice, units)]
        row_counts[row] += 1
        bell = product(product(lab_to_block_twice, BELL), block_to_lab_twice)
        if bell in (scale(block_bell, 8), scale(block_bell, -8)):
            sign = 1 if bell == scale(block_bell, 8) else -1
            matching[row, sign] += 1
        else:
            u, v, h, k = (bell[i][i] for i in range(4))
            assert u+v+h+k == 0
            coefficients = (
                Fraction(bell[0][1], 8),
                Fraction(u-v+h-k, 32),
                Fraction(u-v-h+k, 32),
                Fraction(u+v-h-k, 32),
            )
            assert sum(max(x, 0) for x in coefficients) <= 2
            assert sum(max(-x, 0) for x in coefficients) <= 2

    assert row_counts == {1: 192, 2: 192, 3: 192}
    assert matching == {(row, sign): 4 for row in (1, 2) for sign in (-1, 1)}
    assert expected[projections_for(product(gates[11], H), units)] == 3
    assert expected[projections_for(scale(H, 2), units)] == 1
    return {
        "gates": len(gates),
        "frames": len(seen),
        "frame_edges": len(seen)*len(gates),
        "retained_row_counts": {str(row): row_counts[row] for row in (1, 2, 3)},
        "matching_frames_per_side_row_and_sign": 4,
        "other_frame_absolute_upper_bound": 2,
        "native_endpoint_witness_prefix": [11, 16],
    }


def projections_for(block_to_lab, units):
    lab_to_block = transpose(block_to_lab)
    return tuple(
        product(product(lab_to_block,
                        diagonal(product(product(block_to_lab, expand(unit)), lab_to_block))),
                block_to_lab)
        for unit in units
    )


def close_graph(t, modulus, include_graphs):
    seen = {SEED}
    queue = deque([SEED])
    readouts = set()
    edges = {}
    while queue:
        state = queue.popleft()
        assert state[2] % 2 == 0
        assert sum(state[i] % 2 for i in (0, 1, 3, 4)) == 1
        successors = tuple(
            tuple(x % modulus for x in square(pinch(state, row, t)))
            for row in (1, 2, 3)
        )
        edges[state] = successors
        for row, successor in enumerate(successors, start=1):
            if row in (1, 2):
                residue = readout(successor) % modulus
                assert residue != 0, (modulus, t, state, row)
                readouts.add(residue)
            if successor not in seen:
                seen.add(successor)
                queue.append(successor)
    states = sorted(seen)
    graph_bytes = json.dumps(states, separators=(",", ":")).encode()
    summary = {
        "t_residue": t, "c_residue_mod_twice_modulus": (1-2*t) % (2*modulus),
        "states": len(seen), "edges": 3*len(seen),
        "side_readout_residues": sorted(readouts), "states_sha256": sha256(graph_bytes).hexdigest(),
    }
    if not include_graphs:
        return summary, None
    indices = {state: index for index, state in enumerate(states)}
    return summary, {
        "modulus": modulus,
        "t_residue": t,
        "root": indices[SEED],
        "states": states,
        "successors": [[indices[target] for target in edges[state]] for state in states],
    }


def valuations(n, prime):
    assert n != 0
    count = 0
    while n % prime == 0:
        n //= prime
        count += 1
    return count


def witness_examples(lower, upper):
    target = (lower + upper) / 2
    j = 70
    b = 41**j
    samples = []
    for degree in (1, 2, 3, 8):
        q = 2**(4 + valuations(degree, 2))
        modulus = q*7*9*41
        congruences = ((b*pow(5**degree, -1, q) % q, q), (0, 7), (3, 9), (1, 41))
        progression = sum(r*(modulus//m)*pow(modulus//m, -1, m)
                          for r, m in congruences) % modulus
        estimate = b / target**degree
        a = progression + modulus*round((estimate - progression)/modulus)
        assert a > b and a > 12437271391710742955387748
        assert all(a % m == r for r, m in congruences)
        assert lower**degree < Fraction(b, a) < upper**degree
        assert gcd(a, b) == 1
        transformed = [a-b] + [a*comb(degree, k)*(-2)**k for k in range(1, degree+1)]
        content = reduce(gcd, transformed)
        assert content == 2**valuations(content, 2)
        assert valuations(content, 2) <= 1 + valuations(degree, 2)
        assert sum((value//content) * 6**k for k, value in enumerate(transformed)) % 8 == 0
        difference = a - b
        assert gcd(difference, 7*41) == 1
        assert 2*difference > j.bit_length()
        samples.append({
            "degree": degree, "leading_coefficient": str(a), "absolute_constant": str(b),
            "pair_repetitions": str(difference), "M_at_one": str(difference),
            "dyadic_transform_content": content,
            "dyadic_transform_content_valuation_upper_bound": 1 + valuations(degree, 2),
            "transformed_root_mod_8": 6,
        })
    return samples


def verify_dyadic(gates, model, source_commit, source_hashes, *, include_graphs=False):
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")
    raw_inputs = (DIRECTORY / "dyadic-inputs.json").read_bytes()
    assert sha256(raw_inputs).hexdigest() == INPUT_SHA256
    inputs = json.loads(raw_inputs)
    assert inputs["native_commit"] == source_commit == NATIVE_COMMIT
    assert inputs["native_tree"] == NATIVE_TREE
    assert inputs["native_source_sha256"] == source_hashes
    gate_bytes = json.dumps(gates, separators=(",", ":")).encode()
    assert sha256(gate_bytes).hexdigest() == inputs["address_ordered_doubled_gates_sha256"]
    literals = (DIRECTORY.parent / "phase-envelope" / "model.json").read_bytes()
    assert sha256(literals).hexdigest() == inputs["phase_model_sha256"]
    assert json.loads(literals) == model
    assert tuple(model["seed_vector"]) == W
    lower, upper = map(Fraction, inputs["retention_closed"])
    assert 0 < lower < upper < 1
    family = (
        (8, 2, 4, 5, 8),
        (16, 1, 4, 7, 8),
        (64, 7, 8, 3, 16),
    )
    closures = []
    graphs = []
    for state_modulus, t, t_step, c, c_step in family:
        cases = []
        for residue in range(t, state_modulus, t_step):
            summary, graph = close_graph(residue, state_modulus, include_graphs)
            cases.append(summary)
            if include_graphs:
                graphs.append(graph)
        assert {item["c_residue_mod_twice_modulus"] for item in cases} == set(
            range(c, 2*state_modulus, c_step))
        closures.append({"modulus": state_modulus, "cases": cases})
    result = {
        "frames": verify_frames(model),
        "closures": closures,
        "endpoint_admissible_examples": witness_examples(lower, upper),
    }
    assert result == inputs["expected"], "Dyadic replay differs from the pinned certificate"
    if include_graphs:
        result["graphs"] = graphs
    return result


def main():
    if not __debug__:
        raise SystemExit("Run this replay with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graphs", action="store_true", help="include sorted states and all labelled edges")
    args = parser.parse_args()
    replay = run_path(str(DIRECTORY / "replay.py"))
    gates = tuple(replay["doubled_gates"]())
    model = replay["load_phase_model"](gates)
    evidence = json.loads((DIRECTORY / "evidence.json").read_bytes())
    native = evidence["root_polynomial"]["original"]
    print(json.dumps(verify_dyadic(
        gates, model, native["source_commit"], native["source_hashes"], include_graphs=args.graphs
    ), indent=None if args.graphs else 2))


if __name__ == "__main__":
    main()
