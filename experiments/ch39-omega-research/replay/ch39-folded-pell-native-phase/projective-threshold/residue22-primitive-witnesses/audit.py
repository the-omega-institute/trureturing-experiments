"""Check the addressed polynomial identities and the complete point-47 language."""

from collections import defaultdict, deque
from fractions import Fraction
from functools import reduce
from itertools import product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path.cwd()))
from classify import ROW, SEED, SIDE, compare, load_native, normalize, step
from relations import add, evaluate, multiply, scale, signed_comparison


def closure(seed, successors):
    pending = deque([seed])
    graph = {}
    while pending:
        state = pending.popleft()
        if state in graph:
            continue
        outgoing, hits = successors(state)
        graph[state] = outgoing, hits
        pending.extend(target for _, target in outgoing if target not in graph)
    return graph


def productive(graph):
    parents = defaultdict(set)
    live = set()
    for state, (outgoing, hits) in graph.items():
        if hits:
            live.add(state)
        for _, target in outgoing:
            parents[target].add(state)
    pending = deque(live)
    while pending:
        for parent in parents[pending.popleft()] - live:
            live.add(parent)
            pending.append(parent)
    return live


def point_language(lab):
    transitions, matching = lab.row_automaton()

    def advance(state, row, point, modulus):
        block, tag = state
        return step(block, row, point, modulus), transitions[tag][int(row) - 1]

    def hits(row, state, modulus):
        block, tag = state
        return row in SIDE and matching[tag] and compare(block) % modulus == 0

    def project(state):
        block, tag = state
        return normalize(block, 25), tag

    def mod25(state):
        outgoing = [(row, project(advance(state, row, 22, 25))) for row in ROW]
        return outgoing, [row for row, target in outgoing if hits(row, target, 25)]

    base = closure(project((SEED, 0)), mod25)
    live25 = productive(base)
    assert (len(base), len(live25)) == (1602, 25)

    # The raw mod-125 graph retains every proper prefix of a possible hit.
    # A pruned successor cannot reach a later hit, by projection to mod 25.
    def mod125(state):
        outgoing = [(row, advance(state, row, 47, 125)) for row in ROW]
        return ([(row, target) for row, target in outgoing if project(target) in live25],
                [row for row, target in outgoing if hits(row, target, 125)])

    seed = (SEED, 0)
    lifted = closure(seed, mod125)
    live125 = productive(lifted)

    def words(state, ancestors):
        if state not in live125:
            return []
        if state in ancestors:
            raise AssertionError("productive mod-125 cycle")
        outgoing, accepted_sides = lifted[state]
        return accepted_sides + [
            row + suffix
            for row, target in outgoing
            for suffix in words(target, ancestors | {state})
        ]

    language = sorted(words(seed, set()))
    assert language == ["112", "222"]
    return {
        "point": 47,
        "modulus": 125,
        "all_finite_nonempty_row_words": language,
        "mod25_product_states": len(base),
        "mod25_productive_states": len(live25),
        "mod125_raw_product_states_after_mod25_pruning": len(lifted),
        "mod125_productive_states": len(live125),
        "mod125_zero_edges": sum(len(hits) for _, hits in lifted.values()),
        "productive_mod125_cycle": False,
    }


def polynomial_matrix_multiply(left, right):
    return tuple(
        tuple(reduce(add, (multiply(a, b) for a, b in zip(row, column)))
              for column in zip(*right))
        for row in left
    )


def interval_horner(coefficients, lo, hi):
    lower = upper = Fraction(0)
    for coefficient in reversed(coefficients):
        endpoints = (lo * lower, lo * upper, hi * lower, hi * upper)
        lower = coefficient + min(endpoints)
        upper = coefficient + max(endpoints)
    return lower, upper


def addressed_identity(lab, claim, addresses):
    word = claim["word"]
    rows = tuple(map(int, word))
    assert lab.addresses(rows) == addresses
    state = tuple(tuple([value] for value in row) for row in lab.seed)
    frame = tuple(tuple(2 * (i == j) for j in range(4)) for i in range(4))
    laboratory_scale = 2
    for row, address in zip(rows, addresses, strict=True):
        frame = lab.outgoing[frame][address]
        assert lab.row_labels[frame] == row
        gate = tuple(tuple([value] for value in row) for row in lab.gates[address])
        rotated = polynomial_matrix_multiply(polynomial_matrix_multiply(gate, state), tuple(zip(*gate)))
        pinched = tuple(
            tuple(rotated[i][j] if i == j else multiply([1, -2], rotated[i][j])
                  for j in range(4))
            for i in range(4)
        )
        state = polynomial_matrix_multiply(pinched, pinched)
        laboratory_scale = 16 * laboratory_scale**2

    reader_sign = lab.matching_signs[frame]
    assert reader_sign == 1
    trace = reduce(add, (state[i][i] for i in range(4)))
    numerator = reduce(add, (scale(state[j][i], lab.bell[i][j])
                             for i, j in product(range(4), repeat=2)))
    laboratory_comparison = add(scale(numerator, 5 * reader_sign), scale(trace, -14))
    relation = claim["relation_coefficients_low_first"]
    block_comparison = signed_comparison(word)
    assert block_comparison == multiply([0, -1], relation)
    assert laboratory_comparison == scale(block_comparison, 2 * laboratory_scale)

    lo, hi = map(Fraction, claim["real_root_interval"])
    assert 0 < lo < hi < Fraction(1, 2)
    assert evaluate(relation, lo) < 0 < evaluate(relation, hi)
    derivative = [n * coefficient for n, coefficient in enumerate(relation) if n]
    derivative_lower, _ = interval_horner(derivative, lo, hi)
    assert derivative_lower > 0
    assert all(evaluate(relation, point) % int(modulus) == 0
               for modulus, point in claim["point_roots"].items())
    return {
        **claim,
        "addresses_zero_based": addresses,
        "terminal_reader_sign": reader_sign,
        "retention_interval": [str(1 - 2 * hi), str(1 - 2 * lo)],
        "one_root_in_displayed_interval": True,
        "laboratory_trace_coefficients_low_first": trace,
        "laboratory_numerator_coefficients_low_first": numerator,
        "laboratory_comparison_coefficients_low_first": laboratory_comparison,
        "laboratory_scale": laboratory_scale,
        "primitive_relation_degree": len(relation) - 1,
        "squared_score": "196/25",
    }


def main():
    lab = load_native()
    restriction = point_language(lab)
    claims = {row["word"]: row for row in (
        json.loads(line) for line in Path("runs/relations/stdout").read_text().splitlines()
    ) if "relation_coefficients_low_first" in row}
    assert sorted(claims) == restriction["all_finite_nonempty_row_words"]
    addresses = {"112": (0, 9, 26), "222": (1, 0, 9)}
    witnesses = [addressed_identity(lab, claims[word], addresses[word]) for word in sorted(claims)]
    assert witnesses[0]["relation_coefficients_low_first"] != witnesses[1]["relation_coefficients_low_first"]
    restriction["possible_primitive_relations_up_to_sign"] = sorted(claims)
    restriction["remaining_factor"] = "X"
    restriction["remaining_factor_inverse_mod125"] = pow(47, -1, 125)
    print(json.dumps({"point_47_restriction": restriction, "witnesses": witnesses}, sort_keys=True))


if __name__ == "__main__":
    main()
