"""Enumerate chronological native words by their doubled orthogonal products."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import re

IDENTITY = tuple(int(i == j) for i, j in product(range(4), repeat=2))


def scale(factor, matrix):
    return tuple(factor * entry for entry in matrix)


def times(a, b):
    return tuple(sum(x*y for x, y in zip(a[4*i:4*i+4], b[j::4], strict=True))
                 for i, j in product(range(4), repeat=2))


def transpose(a):
    return tuple(a[4*j+i] for i, j in product(range(4), repeat=2))


def pull(frame, matrix):
    return times(transpose(frame), times(matrix, frame))


def doubled_literals(text):
    result = []
    for literal in re.findall(r"!!\[([^\]]+)\]", text):
        twice = [2*Q(x.strip()) for x in re.split("[,;]", literal)]
        assert len(twice) == 16 and all(x.denominator == 1 for x in twice)
        result.append(tuple(map(int, twice)))
    return result


def signed_permutation(matrix, magnitude):
    targets = (-magnitude, magnitude)
    return (all(entry == 0 or entry in targets for entry in matrix)
            and all(sum(bool(x) for x in matrix[4*i:4*i+4]) == 1 for i in range(4))
            and all(sum(bool(x) for x in matrix[j::4]) == 1 for j in range(4)))


def chart(p, q, u, v, t):
    return (p+v,u,0,0, u,p-v,0,0, 0,0,q+t,0, 0,0,0,q-t)


def tensor(a, b):
    return tuple(a[(i//2)*2+j//2] * b[(i%2)*2+j%2] for i, j in product(range(4), repeat=2))


def audit_native(pinned, winning_suffix):
    source = Path(pinned).read_text()
    gates = doubled_literals(source.split("private def gateTable")[1].split("private theorem")[0])
    frame0 = scale(2, IDENTITY)
    frames = [frame0, *doubled_literals(source.split("def frame :")[1].split("/--")[0])]
    assert (len(gates), len(set(gates)), len(frames)) == (64, 64, 3)
    assert all(pull(matrix, IDENTITY) == scale(4, IDENTITY) for matrix in gates + frames)
    x, z = (0,1,1,0), (1,0,0,-1)
    reader = tuple(zz+zx+xz-xx for zz,zx,xz,xx in
                   zip(tensor(z,z), tensor(z,x), tensor(x,z), tensor(x,x), strict=True))
    assert transpose(reader) == reader and times(times(reader, reader), reader) == scale(8, reader)
    basis = (1,0,1,0, 0,1,0,1, 0,1,0,-1, -1,0,1,0)
    assert pull(basis, IDENTITY) == scale(2, IDENTITY)
    assert pull(basis, reader) == chart(0,0,4,4,0)
    seed_vector = (2,1,1,-2)
    seed = tuple(Q(a*b, 10) for a, b in product(seed_vector, repeat=2))
    assert pull(basis, seed) == chart(1,0,Q(4,5),Q(3,5),0)
    for label, frame in enumerate(frames):
        rotation = times(transpose(basis), frame)
        for index in range(5):
            p,q,u,v,t = (int(index == i) for i in range(5))
            rotated = pull(rotation, chart(p,q,u,v,t))
            diagonal = tuple(rotated[i] if i % 5 == 0 else 0 for i in range(16))
            projected = pull(transpose(rotation), diagonal)
            sign = (-1)**label
            expected = (chart(p,q,u,0,0) if label == 2 else
                        chart(Q(p+q,2),Q(p+q,2),0,Q(v+sign*t,2),Q(t+sign*v,2)))
            assert projected == scale(64, expected)

    states = [frame0]
    rows = {frame0: 0}
    edges = {}
    compatible = {1: Counter(), -1: Counter()}
    incompatible = 0
    minimum_slack = None
    for state in states:
        destinations = []
        for gate in gates:
            raw = times(gate, state)
            assert all(entry % 2 == 0 for entry in raw)
            nxt = tuple(entry//2 for entry in raw)
            if nxt not in rows:
                row, = (label for label, frame in enumerate(frames)
                        if signed_permutation(times(nxt, frame), 4))
                rows[nxt] = row
                states.append(nxt)
            destinations.append(nxt)
        edges[state] = destinations

        pulled = scale(Q(1,4), pull(state, reader))
        for sign in compatible:
            signed = scale(sign, pulled)
            row = rows[state]
            if signed == reader:
                compatible[sign][row] += 1
            else:
                blocks = pull(basis, signed)
                c, d, e = (blocks[0]+blocks[5])/4, (blocks[0]-blocks[5])/4, blocks[1]/2
                slack = (2-c)**2 - max(d, 0)**2 - max(e, 0)**2
                assert c <= 2 and slack >= 0
                incompatible += 1
                minimum_slack = slack if minimum_slack is None else min(slack, minimum_slack)
    assert (len(states), sum(map(len, edges.values())), incompatible) == (576, 36864, 1136)
    assert all(counts == {0:4, 1:4} for counts in compatible.values())

    def trace(addresses):
        state = frame0
        labels = []
        for address in addresses:
            state = edges[state][address]
            labels.append(str(rows[state]))
        return state, "".join(labels)

    attachments = []
    for eight_count in (50, 52):
        addresses = [0, 10] + [0]*3 + [8]*eight_count + [1, 37]
        end, trace_rows = trace(addresses)
        assert pull(end, reader) == scale(4, reader)
        attachments.append(dict(addresses=addresses, rows=trace_rows, suffix=trace_rows[-55:],
                                terminal_doubled_frame=end, reader_pullback="+B"))
    assert attachments[0]["terminal_doubled_frame"] == attachments[1]["terminal_doubled_frame"]
    assert attachments[1]["suffix"] == winning_suffix
    return dict(states=len(states), addressed_transitions=sum(map(len, edges.values())),
                signed_incompatible_checks=incompatible, compatible_by_sign_and_last_row=compatible,
                incompatible_minimum_squared_slack=minimum_slack, attachments=attachments)
