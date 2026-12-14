"""Replay the exact native block and correlation checks from R586."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path


IDENTITY = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
A, F_PAIR = (0, 10), (1, 26)
JOIN, SPLIT = (8, 0, 1, 58), (11, 16, 11, 16)
TAILS = ((0, 0, 0, 8, 1, 37), (0, 0, 0, 8, 8, 1, 37))
ROW_A, ROW_F = (0, 0), (1, 0)
ROW_JOIN, ROW_SPLIT = (2, 2, 0, 0), (2, 0, 2, 0)
ROW_TAILS = ((0, 0, 0, 1, 2, 0), (0, 0, 0, 1, 0, 2, 1))
SIGNS = (1, -1, 0)


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in columns) for row in left)


def conjugate(matrix, state):
    return multiply(multiply(matrix, state), transpose(matrix))


def frame_key(lines):
    return frozenset(frozenset((line, tuple(-x for x in line))) for line in lines)


def read_model():
    raw = (Path(__file__).resolve().parent.parent / "phase-envelope" / "model.json").read_bytes()
    model = json.loads(raw)
    gates, frames = (
        tuple(tuple(tuple(F(entry, 2) for entry in row) for row in matrix)
              for matrix in model[key])
        for key in ("gates_twice", "frames_twice")
    )
    reader = tuple(map(tuple, model["bell"]))
    assert len(set(gates)) == 64 and len(frames) == 3
    assert all(multiply(gate, transpose(gate)) == IDENTITY for gate in gates)
    assert model["seed_vector"] == [2, 1, 1, -2]
    assert reader == ((1, 1, 1, -1), (1, -1, -1, -1), (1, -1, -1, -1), (-1, -1, -1, 1))
    keys = {frame_key(transpose(frame)): row for row, frame in enumerate(frames)}
    assert len(keys) == 3
    return gates, keys, reader, sha256(raw).hexdigest()


def cluster(count):
    assert count > 0 and count % 2 == 1
    return (11,) + A * ((count - 1) // 2) + (16,)


def correlation(rows, lag):
    return sum(SIGNS[x] * SIGNS[y] for x, y in zip(rows, rows[lag:]))


def verify_blocks(gates, keys, reader):
    blocks = (
        (A, ROW_A), (F_PAIR, ROW_F), (JOIN, ROW_JOIN), (SPLIT, ROW_SPLIT),
        *((cluster(j), (2,)*j + (0,)) for j in (1, 3, 5)),
        *zip(TAILS, ROW_TAILS),
    )
    exact = []
    for addresses, expected in blocks:
        prefix, rows = IDENTITY, []
        for address in addresses:
            prefix = multiply(gates[address], prefix)
            rows.append(keys[frame_key(prefix)])
        assert tuple(rows) == expected
        assert conjugate(transpose(prefix), reader) == reader
        assert (prefix == IDENTITY) == (addresses not in TAILS)
        exact.append({"addresses": addresses, "rows": rows, "identity": prefix == IDENTITY})
    assert frame_key(gates[0]) == frame_key(IDENTITY)
    assert multiply(gates[10], gates[0]) == multiply(gates[16], gates[11]) == IDENTITY
    u = ROW_A*8 + ROW_F*8
    v = (ROW_A + ROW_F)*8
    assert u[:2] == v[:2] and u[-2:] == v[-2:]
    assert correlation(u, 1) == correlation(v, 1) == -1
    assert correlation(u, 2) - correlation(v, 2) == 28
    for parity, tail in enumerate(ROW_TAILS):
        for count in (9, 10):
            centers = count - 7
            sizes = (centers,) if centers % 2 else (1, centers - 1)
            prefix = sum(((2,)*size + (0,) for size in sizes), ())
            for joins in range(4):
                strip = (ROW_A + ROW_JOIN)*joins + (ROW_A + ROW_SPLIT)*(3-joins) + ROW_A
                for h in range(4):
                    for j in range(h+1):
                        for reserve in ((), v*2, u + v, u*2):
                            rows = prefix + strip + reserve + ROW_A*(h-j) + ROW_F*j + tail
                            assert correlation(rows, 1) == 2*h - 4*j + joins + 10 - parity
    return exact


def main():
    gates, keys, reader, digest = read_model()
    blocks = verify_blocks(gates, keys, reader)
    assert TAILS[1][-6:] == (0, 0, 8, 8, 1, 37)
    assert ROW_TAILS[1][-6:] == (0, 0, 1, 0, 2, 1)
    assert F(4, 7) - F(1, 2) == F(1, 14)
    reserve_step = F(28, 16)
    reserve_span = F(5, 2) / 32 * reserve_step
    assert reserve_span - F(1, 8) == F(3, 256)
    print(json.dumps({
        "model_sha256": digest,
        "reader_matrix": reader,
        "exact_blocks": blocks,
        "odd_tail_suffix": "001021",
        "even_tail_suffix": "000120",
        "adjacent_correlation_formula": "2*h-4*j+t+10-parity",
        "reserve_lag_two_gain": 28,
        "reserve_step_over_eta_limit": str(reserve_step),
        "reserve_span_limit": str(reserve_span),
        "reserve_span_minus_coarse_step_limit": str(reserve_span - F(1, 8)),
    }, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
