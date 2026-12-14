from collections import deque
from hashlib import sha256
from itertools import product
import json
from math import gcd
from pathlib import Path
import re

INPUTS = Path("inputs")
ROOT = INPUTS / "root"
SEED = (4, 1, 2, 0, 0)
ROWS = (1, 2, 3)
PARTNERS = {
    1: (3, 4, 2, 0, 1),
    2: (4, 3, 2, 1, 0),
    3: (1, 0, 2, 4, 3),
}


def read_json(path):
    return json.loads(path.read_bytes())


def scale(vector, factor, modulus):
    return tuple(factor * entry % modulus for entry in vector)


def step(state, row, point, modulus):
    mixed = tuple(a + point * (state[j] - a)
                  for a, j in zip(state, PARTNERS[row]))
    u, v, z, h, k = mixed
    if row in (1, 2):
        z -= 2 * point * z
    return tuple(x % modulus for x in (u*u + z*z, v*v + z*z, z * (u+v), h*h, k*k))


def comparison(state):
    u, v, z, h, k = state
    return 10*z - 2*u - 12*v - 7*(h+k)


def witness_json(word):
    return None if word is None else list(word)


def close(seed, advance, is_zero, stop=False):
    pending = deque([seed])
    prefixes = {seed: ()}
    first_zero = None
    zeros = 0
    edges = 0
    while pending:
        state = pending.popleft()
        for row in ROWS:
            target = advance(state, row)
            edges += 1
            if is_zero(target, row):
                zeros += 1
                if first_zero is None:
                    first_zero = prefixes[state] + (row,)
                    if stop:
                        return prefixes, first_zero, zeros, edges
            if target not in prefixes:
                prefixes[target] = prefixes[state] + (row,)
                pending.append(target)
    assert edges == 3 * len(prefixes)
    return prefixes, first_zero, zeros, edges


def analyze(modulus):
    units = tuple(i for i in range(modulus) if gcd(i, modulus) == 1)

    def orbit(state):
        # Enumerating the full unit orbit also works when every coordinate is a nonunit.
        return min(scale(state, unit, modulus) for unit in units)

    summaries = []
    raw_sets = []
    for point in range(modulus):
        def advance(state, row):
            return step(state, row, point, modulus)

        def advance_orbit(state, row):
            return orbit(advance(state, row))

        def is_zero(state, row):
            return row in (1, 2) and comparison(state) % modulus == 0

        raw, raw_zero, raw_side_edges, _ = close(SEED, advance, is_zero)
        quotient_seed = orbit(SEED)
        full, full_zero, projective_side_edges, _ = close(quotient_seed, advance_orbit, is_zero)
        early, early_zero, _, _ = close(quotient_seed, advance_orbit, is_zero, stop=True)
        assert raw_zero == full_zero == early_zero
        assert set(full) == {orbit(state) for state in raw}
        nonunit_words = [word for state, word in raw.items() if all(x % 5 == 0 for x in state)]
        summaries.append({
            "residue": point,
            "states_seen": len(early),
            "shortest_zero_side": witness_json(early_zero),
            "all_sides_nonzero": early_zero is None,
            "full_projective_states": len(full),
            "full_raw_states": len(raw),
            "projective_zero_side_edges": projective_side_edges,
            "raw_zero_side_edges": raw_side_edges,
            "first_all_nonunit_state_word": witness_json(
                min(nonunit_words, key=lambda word: (len(word), word), default=None)),
        })
        raw_sets.append(set(raw))
    return summaries, raw_sets


def normalize(state):
    first_unit = next(entry for entry in state if entry % 5)
    return scale(state, pow(first_unit, -1, 25), 25)


def joint_closure(base, raw_sets):
    points = tuple(base + 5*d for d in range(5))
    first_zeros = {}
    projections = {point: set() for point in points}
    seed = normalize(SEED)
    visited = {(seed, (0,)*5): ()}
    pending = deque(visited)
    edges = 0

    def lift(state, digit):
        constant, slope = state
        return tuple((a + 5*digit*b) % 25 for a, b in zip(constant, slope))

    while pending:
        state = pending.popleft()
        columns = [lift(state, d) for d in range(5)]
        for point, column in zip(points, columns):
            projections[point].add(column)
        for row in ROWS:
            raw_next = [step(column, row, point, 25) for point, column in zip(points, columns)]
            pivots = {next(i for i, x in enumerate(column) if x % 5) for column in raw_next}
            assert len(pivots) == 1
            normalized = [normalize(column) for column in raw_next]
            constant = normalized[0]
            differences = tuple(b - a for a, b in zip(constant, normalized[1]))
            assert all(difference % 5 == 0 for difference in differences)
            target = constant, tuple((difference // 5) % 5 for difference in differences)
            assert [lift(target, d) for d in range(5)] == normalized
            for point, column in zip(points, raw_next):
                if row in (1, 2) and comparison(column) % 25 == 0 and point not in first_zeros:
                    first_zeros[point] = visited[state] + (row,)
            if target not in visited:
                visited[target] = visited[state] + (row,)
                pending.append(target)
            edges += 1

    assert edges == 3 * len(visited)
    for point in points:
        assert projections[point] == {normalize(state) for state in raw_sets[point]}
    return {
        "base": base,
        "jet_states": len(visited),
        "edges": edges,
        "projections": {str(point): len(projections[point]) for point in points},
        "shortest_zero_side": {str(k): witness_json(v) for k, v in first_zeros.items()},
    }


def multiply(left, right):
    columns = list(zip(*right))
    return tuple(tuple(sum(a*b for a, b in zip(row, column)) for column in columns)
                 for row in left)


def transpose(matrix):
    return tuple(zip(*matrix))


def matrix_map(matrix, fn):
    return tuple(tuple(fn(entry) for entry in row) for row in matrix)


def conjugate(matrix, state):
    return multiply(multiply(matrix, state), transpose(matrix))


BASIS = ((1, 0, 1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (-1, 0, 1, 0))
IDENTITY_TWICE = tuple(tuple(2 * (i == j) for j in range(4)) for i in range(4))
COORDINATE_SLOTS = (((0, 0),), ((1, 1),), ((0, 1), (1, 0)), ((2, 2),), ((3, 3),))
BLOCK_BASIS = [
    tuple(tuple(int((i, j) in slots) for j in range(4)) for i in range(4))
    for slots in COORDINATE_SLOTS
]


class NativeLab:
    def __init__(self):
        data = read_json(INPUTS / "r603/mod25-suffix-independent/frame-model.json")
        self.gates = data["gates_twice"]
        self.bell = data["bell"]
        self.seed = tuple(tuple(a*b for b in data["seed_vector"]) for a in data["seed_vector"])
        assert data["seed_vector"] == [2, 1, 1, -2]
        assert len(self.gates) == 64
        expected_seed = tuple(
            tuple(sum(value * element[i][j] for value, element in zip(SEED, BLOCK_BASIS))
                  for j in range(4))
            for i in range(4)
        )
        assert matrix_map(expected_seed, lambda x: 4*x) == conjugate(transpose(BASIS), self.seed)
        self.outgoing = {}
        self.row_labels = {}
        self.matching_signs = {}
        self.build_frames()

    def build_frames(self):
        pending = deque([IDENTITY_TWICE])
        self.row_labels[IDENTITY_TWICE] = self.projected_row(IDENTITY_TWICE)
        while pending:
            frame = pending.popleft()
            targets = []
            for gate in self.gates:
                doubled_target = multiply(gate, frame)
                assert all(x % 2 == 0 for row in doubled_target for x in row)
                target = matrix_map(doubled_target, lambda x: x // 2)
                targets.append(target)
                if target not in self.row_labels:
                    self.row_labels[target] = self.projected_row(target)
                    pending.append(target)
            self.outgoing[frame] = targets
            pullback = conjugate(transpose(frame), self.bell)
            for sign in (1, -1):
                if pullback == matrix_map(self.bell, lambda x: 4*sign*x):
                    self.matching_signs[frame] = sign
        assert len(self.outgoing) == 576
        assert sum(map(len, self.outgoing.values())) == 36864
        assert all(self.row_labels[frame] in (1, 2) for frame in self.matching_signs
                   if frame != IDENTITY_TWICE)

    @staticmethod
    def projected_row(frame):
        transported = multiply(frame, BASIS)
        assert multiply(transpose(transported), transported) == matrix_map(
            IDENTITY_TWICE, lambda x: 4*x)
        columns = transpose(transported)
        partner, = (j for j in (1, 2, 3)
                    if sum(x*x*y*y for x, y in zip(columns[0], columns[j])))
        row = {1: 3, 2: 1, 3: 2}[partner]
        coordinate_map = (0, 1, 3, 4)
        squared_columns = matrix_map(columns, lambda x: x*x)
        for coordinate, basis_element in enumerate(BLOCK_BASIS):
            if coordinate != 2:
                j = coordinate_map.index(coordinate)
                diagonal = squared_columns[j]
            else:
                diagonal = tuple(2*a*b for a, b in zip(columns[0], columns[1]))
            pulled_back = tuple(
                tuple(sum(x*d*y for x, d, y in zip(a, diagonal, b)) for b in columns)
                for a in columns
            )
            if coordinate == 2:
                expected = matrix_map(basis_element, lambda x: (64 if row == 3 else 0)*x)
            else:
                partner_coordinate = PARTNERS[row][coordinate]
                expected = tuple(
                    tuple(32 * (a+b) for a, b in zip(r, s))
                    for r, s in zip(basis_element, BLOCK_BASIS[partner_coordinate])
                )
            assert pulled_back == expected
        return row

    def addresses(self, word):
        prefixes = {IDENTITY_TWICE: ()}
        for row in word:
            after = {}
            for frame, prefix in prefixes.items():
                for address, target in enumerate(self.outgoing[frame]):
                    if self.row_labels[target] == row:
                        candidate = prefix + (address,)
                        if target not in after or candidate < after[target]:
                            after[target] = candidate
            prefixes = after
        return min((prefix for frame, prefix in prefixes.items() if frame in self.matching_signs),
                   default=None)

    def row_automaton(self):
        start = frozenset((IDENTITY_TWICE,))
        known = {start: 0}
        pending = deque([start])
        transitions = []
        accepting = []
        while pending:
            frames = pending.popleft()
            accepting.append(bool(frames.intersection(self.matching_signs)))
            targets = []
            successors = [set() for _ in ROWS]
            for frame in frames:
                for successor in self.outgoing[frame]:
                    successors[self.row_labels[successor] - 1].add(successor)
            for successors_for_row in successors:
                target = frozenset(successors_for_row)
                if target not in known:
                    known[target] = len(known)
                    pending.append(target)
                targets.append(known[target])
            transitions.append(targets)
        assert len(transitions) == len(accepting) == len(known) == 24
        return transitions, accepting

    def replay(self, modulus, point, word, addresses):
        frame = IDENTITY_TWICE
        laboratory = self.seed
        block = SEED
        retention = (1 - 2*point) % modulus
        laboratory_scale = 2
        trace = []
        for row, address in zip(word, addresses, strict=True):
            frame = self.outgoing[frame][address]
            assert self.row_labels[frame] == row
            rotated = conjugate(self.gates[address], laboratory)
            mixed = tuple(tuple(rotated[i][j] if i == j else retention * rotated[i][j]
                                for j in range(4)) for i in range(4))
            laboratory = matrix_map(multiply(mixed, mixed), lambda x: x % modulus)
            laboratory_scale = 16 * laboratory_scale**2 % modulus
            block = step(block, row, point, modulus)
            u, v, z, h, k = block
            embedded = ((u, z, 0, 0), (z, v, 0, 0), (0, 0, h, 0), (0, 0, 0, k))
            lifted = conjugate(multiply(frame, BASIS), embedded)
            assert matrix_map(lifted, lambda x: laboratory_scale*x % modulus) == matrix_map(
                laboratory, lambda x: 8*x % modulus)
            trace.append(block)

        sign = self.matching_signs.get(frame)
        numerator = sum(self.bell[i][j] * laboratory[j][i] for i, j in product(range(4), repeat=2))
        denominator = sum(laboratory[i][i] for i in range(4))
        cleared = None if sign is None else (5*sign*numerator - 14*denominator) % modulus
        readout = comparison(block) % modulus
        assert gcd(laboratory_scale, modulus) == 1
        if sign is not None:
            assert cleared == (2*laboratory_scale*readout) % modulus
        return {
            "modulus": modulus, "point": point, "row_word": "".join(map(str, word)),
            "addresses_zero_based": addresses, "terminal_reader_sign": sign,
            "block_states": trace, "comparison": readout, "laboratory_comparison": cleared,
            "laboratory_trace": denominator % modulus,
        }


def check_lean_tables(raw5, raw25):
    text5 = (ROOT / "Mod5RootThree.lean").read_text()
    states = [(1, 1, 0, 0, 0), (1, 1, 0, 1, 1), SEED, (4, 4, 0, 0, 0), (4, 4, 0, 4, 4)]
    assert "#v[⟨1, 1, 0, 0, 0⟩, ⟨1, 1, 0, 1, 1⟩, seed, ⟨4, 4, 0, 0, 0⟩, ⟨4, 4, 0, 4, 4⟩]" in text5
    next_indices = [tuple(map(int, group)) for group in re.findall(r"#v\[(\d), (\d), (\d)\]", text5)]
    assert set(states) == raw5[3] and len(next_indices) == 5
    raw_table = []
    for i, state in enumerate(states):
        side_readouts = []
        for row, target in zip(ROWS, next_indices[i]):
            dst = step(state, row, 3, 5)
            assert dst == states[target]
            if row in (1, 2):
                readout = comparison(dst) % 5
                assert readout
                side_readouts.append(readout)
        raw_table.append({"state": state, "targets": next_indices[i], "side_readouts": side_readouts})

    text25 = (ROOT / "Mod25UnitClosure.lean").read_text()
    consolidated = (ROOT / "PellLaboratoryMod25Threshold.lean").read_text()
    def table_source(text):
        return text.split("private def table", 1)[1].split("private def entry", 1)[0]
    table25 = table_source(text25)
    assert table25 == table_source(consolidated)
    entries = [tuple(map(int, re.findall(r"\d+", line))) for line in table25.splitlines()
               if "⟨⟨" in line]
    assert len(entries) == 221 and all(len(entry) == 14 for entry in entries)
    states25 = [entry[:5] for entry in entries]
    assert set(states25) == {normalize(state) for state in raw25[12]}
    assert scale(states25[168], 4, 25) == SEED
    side_readouts = set()
    for entry in entries:
        for row, offset in zip(ROWS, (5, 8, 11)):
            target, factor, inverse = entry[offset:offset+3]
            assert factor * inverse % 25 == 1
            dst = step(entry[:5], row, 12, 25)
            assert dst == scale(states25[target], factor, 25)
            if row in (1, 2):
                readout = comparison(dst) % 25
                assert readout
                side_readouts.add(readout)
    return {
        "mod5_point_3": {"states": raw_table, "edges": 15, "side_comparisons": 10},
        "mod25_point_12": {"projective_states": len(entries), "edges": 663,
                           "side_comparisons": 442, "representative_side_readouts": sorted(side_readouts)},
    }


def check_inputs():
    manifest = read_json(INPUTS / "manifest.json")
    snapshots = {record["original"]: record for record in manifest}
    for record in manifest:
        data = Path(record["snapshot"]).read_bytes()
        assert len(data) == record["bytes"]
        assert sha256(data).hexdigest() == record["sha256"]
    for name in ("followup.original-inputs.sha256", "consolidated-inputs.sha256"):
        for line in (ROOT / name).read_text().splitlines():
            digest, original = line.split(maxsplit=1)
            assert snapshots[original]["sha256"] == digest
    return len(manifest)


def main():
    verified_input_files = check_inputs()
    mod5, raw5 = analyze(5)
    mod25, raw25 = analyze(25)
    for summary, name in ((mod5, "residue-sweep-mod5.original.json"),
                          (mod25, "residue-sweep.original.json")):
        originals = read_json(ROOT / name)
        assert len(summary) == len(originals)
        comparison_rows = [{key: row[key] for key in original} for row, original in zip(summary, originals)]
        assert comparison_rows == originals

    joint = [joint_closure(base, raw25) for base in (2, 4)]
    assert joint == read_json(ROOT / "affine-residue-closure.original.json")
    tables = check_lean_tables(raw5, raw25)

    lab = NativeLab()
    transitions, accepting = lab.row_automaton()
    witnesses = []
    native_witnesses = []
    for modulus, summary in ((5, mod5), (25, mod25)):
        for entry in summary:
            point = entry["residue"]

            def advance(state, row):
                raw, index = state
                return step(raw, row, point, modulus), transitions[index][row-1]

            def is_zero(state, row):
                raw, index = state
                return row in (1, 2) and accepting[index] and comparison(raw) % modulus == 0

            states, first_zero, zeros, edges = close((SEED, 0), advance, is_zero)
            entry["addressable_matching_zero"] = witness_json(first_zero)
            entry["raw_and_frame_subset_states"] = len(states)
            entry["raw_and_frame_subset_edges"] = edges
            entry["matching_zero_edges"] = zeros
            assert entry["all_sides_nonzero"] == (first_zero is None)
            if first_zero is None:
                continue
            word = tuple(entry["shortest_zero_side"])
            addresses = lab.addresses(word)
            raw = SEED
            block_trace = []
            for row in word:
                raw = step(raw, row, point, modulus)
                block_trace.append(raw)
            assert comparison(raw) % modulus == 0
            witnesses.append({
                "modulus": modulus, "point": point, "row_word": "".join(map(str, word)),
                "block_states": block_trace, "comparison": 0,
                "matching_addresses_zero_based": addresses,
            })
            native = lab.replay(modulus, point, first_zero, lab.addresses(first_zero))
            assert native["comparison"] == native["laboratory_comparison"] == 0
            native_witnesses.append(native)
    controls = []
    for modulus, point, addresses, expected in (
        (25, 22, (8, 8), 0),
        (25, 12, (11, 16), 10),
        (5, 2, (11, 16), 0),
    ):
        witness = lab.replay(modulus, point, (3, 1), addresses)
        assert witness["comparison"] == expected
        controls.append(witness)

    print(json.dumps({
        "verified_input_files": verified_input_files,
        "native_frames": len(lab.outgoing),
        "native_edges": sum(map(len, lab.outgoing.values())),
        "mod5": mod5, "mod25": mod25, "joint_affine": joint, "lean_tables": tables,
        "frame_subset_states": len(transitions),
        "shortest_row_collisions": witnesses,
        "shortest_addressed_collisions": native_witnesses,
        "prior_witnesses": controls,
    }, indent=2))


if __name__ == "__main__":
    main()
