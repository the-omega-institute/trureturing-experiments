"""Rebuild the native graph, chart projection and reader checks from the pinned literals."""
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import re


def matrix(rows):
    return tuple(tuple(row) for row in rows)


def transpose(a):
    return tuple(zip(*a, strict=True))


def mul(a, b):
    columns = transpose(b)
    return matrix([sum(x * y for x, y in zip(row, column, strict=True)) for column in columns]
                  for row in a)


def scale(a, c):
    return matrix([c * x for x in row] for row in a)


def pull(a, b):
    return mul(transpose(a), mul(b, a))


def doubled_matrices(text):
    for literal in re.findall(r"!!\[([^\]]+)\]", text):
        entries = [2 * Q(entry.strip()) for entry in re.split("[,;]", literal)]
        assert len(entries) == 16 and all(entry.denominator == 1 for entry in entries)
        yield matrix(map(int, entries[i:i + 4]) for i in range(0, 16, 4))


def diagonal(a):
    return matrix([row[j] if i == j else 0 for j in range(4)] for i, row in enumerate(a))


def chart(p, q, u, v, t):
    return ((p + v, u, 0, 0), (u, p - v, 0, 0), (0, 0, q + t, 0), (0, 0, 0, q - t))


def native(pinned):
    source_bytes = pinned.read_bytes()
    assert sha256(source_bytes).hexdigest() == (
        "5f36daf71d2d4159c4a7863e8293ce9ccf014599f52e733def01335cb22fc2f7")
    source = source_bytes.decode()
    identity = matrix([int(i == j) for j in range(4)] for i in range(4))
    start = scale(identity, 2)
    gates = list(doubled_matrices(source.split("private def gateTable")[1].split("private theorem")[0]))
    frames = [start, *doubled_matrices(source.split("def frame :")[1].split("/--")[0])]
    assert len(gates) == len(set(gates)) == 64 and len(frames) == 3
    assert all(pull(m, identity) == scale(identity, 4) for m in gates + frames)

    basis = ((1, 0, 1, 0), (0, 1, 0, 1), (0, 1, 0, -1), (-1, 0, 1, 0))
    assert mul(transpose(basis), basis) == start
    spin_x, spin_z = ((0, 1), (1, 0)), ((1, 0), (0, -1))
    pairs = list(product(range(2), repeat=2))
    reader = matrix([spin_z[i][j] * (spin_z[k][l] + spin_x[k][l])
                     + spin_x[i][j] * (spin_z[k][l] - spin_x[k][l])
                     for j, l in pairs] for i, k in pairs)
    assert reader == transpose(reader) and mul(mul(reader, reader), reader) == scale(reader, 8)
    assert pull(basis, reader) == chart(0, 0, 4, 4, 0)
    seed = (2, 1, 1, -2)
    assert pull(basis, matrix([Q(i * j, 10) for j in seed] for i in seed)) == (
        chart(1, 0, Q(4, 5), Q(3, 5), 0)
    )
    for label, frame in enumerate(frames):
        rotation = mul(transpose(basis), frame)
        for i in range(5):
            p, q, u, v, t = (int(i == j) for j in range(5))
            projection = mul(rotation, mul(diagonal(pull(rotation, chart(p, q, u, v, t))),
                                          transpose(rotation)))
            e = (-1)**label
            if label == 2:
                expected = chart(p, q, u, 0, 0)
            else:
                expected = chart(Q(p + q, 2), Q(p + q, 2), 0, Q(v + e * t, 2), Q(t + e * v, 2))
            assert projection == scale(expected, 64)

    def advance(gate, old):
        raw = mul(gate, old)
        assert all(value % 2 == 0 for row in raw for value in row)
        return matrix([value // 2 for value in row] for row in raw)

    seen = {start}
    queue = deque([start])
    labels = {}
    compatible = {sign: Counter() for sign in (1, -1)}
    incompatible = {sign: 0 for sign in (1, -1)}
    min_slack = {sign: None for sign in (1, -1)}
    transitions = 0
    while queue:
        state = queue.popleft()
        label, = (i for i, frame in enumerate(frames)
                  if sum(value != 0 for row in mul(state, frame) for value in row) == 4)
        # An orthogonal 4 by 4 matrix with exactly four nonzero entries has
        # one per row and column, so the test identifies a signed permutation.
        labels[state] = str(label)
        for gate in gates:
            nxt = advance(gate, state)
            transitions += 1
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)

        pulled = pull(state, reader)
        for sign in compatible:
            if scale(pulled, sign) == scale(reader, 4):
                compatible[sign][label] += 1
                continue
            m = pull(basis, scale(pulled, Q(sign, 4)))
            c, d, e = (m[0][0] + m[1][1]) / 4, (m[0][0] - m[1][1]) / 4, m[0][1] / 2
            slack = (2 - c)**2 - max(d, 0)**2 - max(e, 0)**2
            assert c <= 2 and slack >= 0
            incompatible[sign] += 1
            min_slack[sign] = slack if min_slack[sign] is None else min(min_slack[sign], slack)
    assert len(seen) == 576 and transitions == 36864
    assert all(counts == {0: 4, 1: 4} for counts in compatible.values())
    assert incompatible == {1: 568, -1: 568}

    attachments = []
    for repetitions in (52, 54):
        state, rows, chronology = start, [], []
        addresses = [0, 10, 0, 0, 0] + [8] * repetitions + [1, 37]
        for address in addresses:
            state = advance(gates[address], state)
            row = labels[state]
            rows.append(row)
            chronology.append(dict(address=address, row=row,
                                   doubled_frame=[value for line in state for value in line]))
        assert pull(state, reader) == scale(reader, 4)
        attachments.append(dict(addresses=addresses, rows="".join(rows), suffix="".join(rows[-56:]),
                                preceding_row=rows[-57], chronology=chronology))
    assert attachments[0]["chronology"][-1]["doubled_frame"] == attachments[1]["chronology"][-1]["doubled_frame"]
    return dict(states=len(seen), transitions=transitions, compatible=compatible,
                incompatible=incompatible, min_slack=min_slack, attachments=attachments)
