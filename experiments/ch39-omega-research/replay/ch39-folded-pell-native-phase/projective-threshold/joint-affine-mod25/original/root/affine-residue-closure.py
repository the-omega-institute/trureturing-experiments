from collections import deque
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).parent))
import count as model

def affine(left, right, digit):
    return tuple((a + digit * (b - a)) % 25 for a, b in zip(left, right))

def normalized(state):
    pivot = next(value for value in state if value % 5)
    return model.scale(state, pow(pivot, -1, 25))

def step(t, state, row):
    model.RET = t
    return model.step(state, row)

def main():
    output = []
    for base in (2, 4):
        start = normalized(model.SEED)
        pending = deque([((start, start), ())])
        seen = {(start, start)}
        zero_witnesses = {}
        projections = [set() for digit in range(5)]
        edges = 0
        residues = [base + 5 * digit for digit in range(5)]
        while pending:
            (left, right), prefix = pending.popleft()
            for digit, values in enumerate(projections):
                values.add(affine(left, right, digit))
            for row in range(3):
                edges += 1
                s0 = step(residues[0], left, row)
                s1 = step(residues[1], right, row)
                pair = (normalized(s0), normalized(s1))
                for digit, residue in enumerate(residues):
                    actual = step(residue, affine(left, right, digit), row)
                    assert actual == affine(s0, s1, digit)
                    assert normalized(actual) == affine(*pair, digit)
                    if row < 2 and model.read(actual) == 0:
                        zero_witnesses.setdefault(residue, prefix + (row + 1,))
                if pair not in seen:
                    pending.append((pair, prefix + (row + 1,)))
                    seen.add(pair)
        output.append({"base": base, "jet_states": len(seen), "edges": edges,
                       "projections": {r: len(s) for r, s in zip(residues, projections)},
                       "shortest_zero_side": zero_witnesses})
    return output

if __name__ == "__main__":
    print(json.dumps(main()))
