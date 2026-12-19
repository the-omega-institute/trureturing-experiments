"""Check the exact submitted packed tables against independent integer arithmetic."""

from collections import deque
from hashlib import sha256
import json
from pathlib import Path
import re

here = Path(__file__).resolve().parent
r605 = here.parents[1] / "sshx-r605-c18-residue-followup.qjrvdkLH"
source = r605 / "joint-affine-lean"
old = here.parents[1] / "43990-mod25-unit-quotient.oMgxBYM4"
module = Path("D5/S3/Quantum/AURICOmega/SheetBeat")
seed = (4, 1, 2, 0, 0)
units = tuple(n for n in range(25) if n % 5)
pairs = (((0, 3), (1, 4)), ((0, 4), (1, 3)), ((0, 1), (3, 4)))


def scale(unit, state):
    return tuple(unit * x % 25 for x in state)


def pivot(state):
    return next(i for i, x in enumerate(state) if x % 5)


def normalize(state):
    return scale(pow(state[pivot(state)], -1, 25), state)


def step(state, point, row):
    out = list(state)
    for i, j in pairs[row]:
        change = point * (state[j] - state[i])
        out[i] += change
        out[j] -= change
    u, v, z, h, k = out
    z *= 1 - 2 * point if row < 2 else 1
    return tuple(x % 25 for x in (u*u + z*z, v*v + z*z, z*(u+v), h*h, k*k))


def read(state):
    u, v, z, h, k = state
    return (10*z - 2*u - 12*v - 7*(h+k)) % 25


def raw_closure(point):
    words = {seed: ()}
    queue = deque([seed])
    first = None
    while queue:
        current = queue.popleft()
        for row in range(3):
            successor = step(current, point, row)
            word = words[current] + (row + 1,)
            if row < 2 and read(successor) == 0 and first is None:
                first = word, successor
            if successor not in words:
                words[successor] = word
                queue.append(successor)
    return set(words), first


def decoded_table(lean, base, size):
    encoding = re.search(rf"def table{base} : Fin {size} → Nat := readChunk #\[(.*?)\]", lean, re.S)[1]
    chunks = [int(token.strip(), 16) for token in encoding.split(",")]
    assert len(chunks) == (size + 15) // 16
    assert all(number < 1 << (67 * min(16, size - i*16)) for i, number in enumerate(chunks))

    def field(word, start, width):
        return (word >> start) & ((1 << width) - 1)

    decoded = []
    for i in range(size):
        word = field(chunks[i // 16], 67 * (i % 16), 67)
        starts = tuple(field(word, 5*j, 5) for j in range(5))
        slopes = tuple(field(word, 25 + 3*j, 3) for j in range(5))
        successors = tuple(field(word, 40 + 9*j, 9) for j in range(3))
        assert max(starts) < 25 and max(slopes) < 5 and max(successors) < size
        lanes = tuple(tuple((a + 5*d*b) % 25 for a, b in zip(starts, slopes)) for d in range(5))
        decoded.append((lanes, successors))
    return decoded


def check_class(lean, report):
    base = report["base"]
    size = report["jet_states"]
    table = decoded_table(lean, base, size)
    assert len({lanes for lanes, _ in table}) == size
    assert table[0][0] == (normalize(seed),) * 5
    assert scale(4, table[0][0][0]) == seed
    reached = {0}
    queue = deque([0])
    while queue:
        for i in table[queue.popleft()][1]:
            if i not in reached:
                reached.add(i)
                queue.append(i)
    assert len(reached) == size

    zero_edges = [0] * 5
    pivot_tests = 0
    for lanes, edges in table:
        assert all(normalize(s) == s for s in lanes)
        for row, index in enumerate(edges):
            successors = table[index][0]
            raw = [step(state, base + 5*digit, row) for digit, state in enumerate(lanes)]
            common_pivot = pivot(raw[0])
            for digit, (before, after, expected) in enumerate(zip(lanes, raw, successors)):
                assert pivot(after) == common_pivot
                factor = after[common_pivot]
                assert scale(factor, expected) == after and normalize(after) == expected
                for unit in units:
                    point = base + 5*digit
                    scaled = scale(unit * unit % 25, after)
                    assert step(scale(unit, before), point, row) == scaled
                    assert normalize(scaled) == expected
                    assert read(scaled) == unit * unit * read(after) % 25
                    pivot_tests += 1
                if row < 2 and read(after) == 0:
                    zero_edges[digit] += 1

    points = []
    for digit in range(5):
        point = base + 5*digit
        raw, witness = raw_closure(point)
        projected = {lanes[digit] for lanes, _ in table}
        assert projected == {normalize(s) for s in raw}
        assert len(projected) == report["projections"][str(point)]
        expected = report["shortest_zero_side"].get(str(point))
        assert bool(witness) == bool(zero_edges[digit])
        assert (list(witness[0]) if witness else None) == expected
        points.append({
            "point": point, "raw_states": len(raw), "projected_states": len(projected),
            "zero_side_edges": zero_edges[digit], "shortest_side_word": expected,
            "witness_state": witness[1] if witness else None,
            "witness_read": read(witness[1]) if witness else None,
        })
    assert size * 3 == report["edges"]
    return {"base": base, "states": size, "edges": size * 3, "lane_edges": size * 15,
            "unit_scaling_checks": pivot_tests, "points": points}


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


snapshots = json.loads((source / "inputs/manifest.json").read_text())
for entry in snapshots:
    snapshot = source / entry["snapshot"]
    assert snapshot.stat().st_size == entry["bytes"] and sha(snapshot) == entry["sha256"], snapshot

for name in ("JointAffine.lean", "NativeConsumer.lean"):
    assert (here / name).read_bytes() == (source / name).read_bytes()

root_report = old / "affine-residue-closure.original.json"
assert root_report.read_bytes() == (source / "inputs/root" / root_report.name).read_bytes()
assert (here / "runs/root-original/stdout").read_bytes() == root_report.read_bytes()
assert (here / "runs/root-original/exit").read_bytes() == b"0\n"
assert (here / "runs/root-original/stderr").read_bytes() == b""
assert (old / "affine-residue-closure.exit").read_bytes() == b"0\n"

prototype = old / "consolidated-src" / module / "PellLaboratoryMod25Threshold.lean"
registered = Path("/home/heca/trureturing-ch39-mod25-threshold-43990") / module / prototype.name
assert prototype.read_bytes() == registered.read_bytes()
assert prototype.read_bytes() == (here / "fresh" / module / prototype.name).read_bytes()
assert sha(prototype) == "3d60d943709ea55c307b5f016cdb7bd7de1a714bf91adbb7cb0c0c7623964e20"
assert (old / "PellLaboratoryMod25Threshold.consolidated.exit").read_bytes() == b"0\n"

lean = (here / "JointAffine.lean").read_text()
classes = [check_class(lean, report) for report in json.loads(root_report.read_bytes())]
print(json.dumps({"r605_snapshots_verified": len(snapshots), "root_report_byte_identical": True,
                  "one_point_source_sha256": sha(prototype), "classes": classes}, indent=2))
