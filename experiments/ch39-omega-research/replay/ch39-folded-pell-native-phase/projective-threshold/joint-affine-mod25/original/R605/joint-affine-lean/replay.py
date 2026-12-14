"""Rebuild the root affine table and audit it against individual raw closures."""

import importlib.util
import json
from collections import deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE / "inputs" / "root"
SPEC = importlib.util.spec_from_file_location("root_affine", ROOT / "affine-residue-closure.py")
root = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(root)

PAIRS = (((0, 3), (1, 4)), ((0, 4), (1, 3)), ((0, 1), (3, 4)))
SEED = (4, 1, 2, 0, 0)
UNITS = tuple(n for n in range(25) if n % 5)


def raw_step(residue, state, row):
    mixed = list(state)
    for i, j in PAIRS[row]:
        mixed[i] += residue * (state[j] - state[i])
        mixed[j] += residue * (state[i] - state[j])
    u, v, z, h, k = mixed
    if row < 2:
        z -= 2 * residue * z
    return tuple(x % 25 for x in (u*u + z*z, v*v + z*z, z*(u+v), h*h, k*k))


def comparison(state):
    return sum(a * b for a, b in zip((-2, -12, 10, -7, -7), state)) % 25


def scale(factor, state):
    return tuple(factor * x % 25 for x in state)


def canonical(state):
    # Independent orbit representative for the per-point search.
    return min(scale(factor, state) for factor in UNITS)


def raw_closure(residue):
    # Traverse literal raw states and retain a shortest chronological witness.
    words = {SEED: ()}
    pending = deque(words)
    first_zero = None
    while pending:
        state = pending.popleft()
        for row in range(3):
            nxt = raw_step(residue, state, row)
            word = words[state] + (row + 1,)
            if row < 2 and comparison(nxt) == 0 and first_zero is None:
                first_zero = word
            if nxt not in words:
                words[nxt] = word
                pending.append(nxt)
    return {canonical(s) for s in words}, len(words), first_zero


def pack(left, right, successors):
    assert all(0 <= x < 25 for x in left + right)
    difference = [(b - a) % 25 for a, b in zip(left, right)]
    assert all(v % 5 == 0 for v in difference)
    slopes = [v // 5 for v in difference]
    assert all(0 <= i < 512 for i in successors)
    word = sum(x << (5*j) for j, x in enumerate(left))
    word |= sum(x << (25 + 3*j) for j, x in enumerate(slopes))
    word |= sum(i << (40 + 9*j) for j, i in enumerate(successors))
    for digit in range(5):
        decoded = tuple(
            (((word >> (5*j)) & 31) + 5*digit*((word >> (25 + 3*j)) & 7)) % 25
            for j in range(5)
        )
        assert decoded == root.affine(left, right, digit)
    assert tuple((word >> (40 + 9*j)) & 511 for j in range(3)) == successors
    assert word < 1 << 67
    return word


def table(base, report):
    start = root.normalized(SEED)
    states = [(start, start)]
    indexes = {states[0]: 0}
    packed = []
    projections = [set() for _ in range(5)]
    zeros = [0]*5
    for left, right in states:
        successors = []
        for digit in range(5):
            projections[digit].add(root.affine(left, right, digit))
        for row in range(3):
            lhs = root.step(base, left, row)
            rhs = root.step(base + 5, right, row)
            nxt = (root.normalized(lhs), root.normalized(rhs))
            if nxt not in indexes:
                indexes[nxt] = len(states)
                states.append(nxt)
            successors.append(indexes[nxt])
            for digit in range(5):
                residue = base + 5*digit
                src = root.affine(left, right, digit)
                actual = raw_step(residue, src, row)
                assert actual == root.affine(lhs, rhs, digit)
                dst = root.affine(*nxt, digit)
                pivot_index = next(i for i, x in enumerate(lhs) if x % 5)
                assert pivot_index == next(i for i, x in enumerate(actual) if x % 5)
                factor = actual[pivot_index]
                inverse = pow(factor, -1, 25)
                assert factor * inverse % 25 == 1
                assert scale(factor, dst) == actual
                assert scale(inverse, actual) == dst
                assert all(root.normalized(scale(unit, actual)) == dst for unit in UNITS)
                if row < 2 and comparison(actual) == 0:
                    zeros[digit] += 1
        packed.append(pack(left, right, tuple(successors)))

    points = []
    for digit, projection in enumerate(projections):
        residue = base + 5*digit
        orbit_set, raw_size, witness = raw_closure(residue)
        assert {canonical(state) for state in projection} == orbit_set
        assert len(orbit_set) == len(projection) == report["projections"][str(residue)]
        reported = report["shortest_zero_side"].get(str(residue))
        assert (list(witness) if witness else None) == reported
        assert bool(zeros[digit]) == bool(witness)
        witness_read = None
        witness_state = None
        if witness:
            witness_state = SEED
            for row in witness:
                witness_state = raw_step(residue, witness_state, row - 1)
            witness_read = comparison(witness_state)
            assert witness_read == 0
        points.append(dict(residue=residue, raw_states=raw_size,
                           normalized_states=len(orbit_set), zero_side_edges=zeros[digit],
                           first_zero=reported, witness_state=witness_state, witness_read=witness_read))

    assert len(packed) == report["jet_states"]
    assert 3*len(packed) == report["edges"]
    return packed, points


def main():
    original = (ROOT / "affine-residue-closure.original.json").read_bytes()
    root_replay = (json.dumps(root.main()) + "\n").encode()
    assert root_replay == original
    tables = []
    audits = []
    for report in json.loads(original):
        rows, points = table(report["base"], report)
        tables.append((report["base"], rows))
        audits.append(dict(base=report["base"], states=len(rows), edges=3*len(rows), points=points))
    template = (HERE / "JointAffine.template").read_text()
    for base, rows in tables:
        chunks = [
            sum(row << (67*j) for j, row in enumerate(rows[start:start+16]))
            for start in range(0, len(rows), 16)
        ]
        assert all(((chunks[i//16] >> (67*(i%16))) & ((1 << 67) - 1)) == row
                   for i, row in enumerate(rows))
        assert all(chunk < (1 << (16*67)) for chunk in chunks)
        literal = ",\n".join(f"  {chunk:#x}" for chunk in chunks)
        template = template.replace(f"@@TABLE_{base}@@", literal)
    print(json.dumps(dict(root_replay_byte_identical=True, classes=audits), indent=2))
    (HERE / "JointAffine.lean").write_text(template)


if __name__ == "__main__":
    main()
