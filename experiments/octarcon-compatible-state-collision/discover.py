"""Generate candidate collision certificates with CVXPY and Clarabel."""
import argparse
import json
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

from verify import GROUP, PLANES, POINTS, TARGET, bound, constraints, image, orbit_label

SCALE = 10**8


def integer_witness(matrix):
    rounded = np.rint((matrix + matrix.T) * (SCALE / 2)).astype(np.int64)
    shift = max(0, int(np.ceil(-np.linalg.eigvalsh(rounded)[0])) + 3)
    rounded += shift * np.eye(len(rounded), dtype=np.int64)
    return [row[:i + 1].tolist() for i, row in enumerate(rounded)]


def generate(h, i, k, j):
    stabilizer = [g for g in GROUP if image(g, PLANES[h]) == PLANES[h] and g[i] == i
                  and image(g, PLANES[k]) == PLANES[k] and g[j] == j]
    slots = {}
    indices = []
    for a, b, c, d in product(POINTS, repeat=4):
        key = min((orbit_label(g[a], g[c]), orbit_label(g[b], g[d])) for g in stabilizer)
        indices.append(slots.setdefault(key, len(slots)))

    entries = cp.Variable(len(slots))
    tensor = cp.reshape(entries[indices], (64, 64), order="C")
    positive = [tensor >> 0]
    for weights in constraints(PLANES[h], i):
        positive.append(sum(w * tensor[8*x:8*x+8, 8*x:8*x+8]
                            for x, w in enumerate(weights) if w) >> 0)
    for weights in constraints(PLANES[k], j):
        positive.append(sum(w * tensor[x::8, x::8]
                            for x, w in enumerate(weights) if w) >> 0)
    trace = cp.trace(tensor) == 1
    objective = sum(tensor[9*x, 9*x] for x in POINTS)
    problem = cp.Problem(cp.Minimize(objective), [positive[0], trace, *positive[1:]])
    problem.solve(solver="CLARABEL", tol_gap_abs=8e-9, tol_feas=8e-9)
    if problem.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"Solver status for {(h, i, k, j)}: {problem.status}")
    return {
        "H": h, "i": i, "K": k, "j": j, "D": SCALE,
        "lambda": int(round(-float(trace.dual_value) * SCALE)),
        "matrices": [integer_witness(con.dual_value) for con in positive],
    }


def main(output):
    pending = set(product(range(7), range(1, 8), range(7), range(1, 8)))
    output.mkdir(parents=True, exist_ok=True)
    while pending:
        h, i, k, j = min(pending)
        candidate = generate(h, i, k, j)
        lower = bound(candidate)
        if lower <= TARGET:
            raise ArithmeticError(f"Candidate for {(h, i, k, j)} gives only {lower}")
        path = output / f"{h}-{i}-{k}-{j}.json"
        path.write_text(json.dumps(candidate, separators=(",", ":")) + "\n")
        print(path.name, lower, flush=True)
        for g in GROUP:
            a = PLANES.index(image(g, PLANES[h]))
            b = PLANES.index(image(g, PLANES[k]))
            pending.discard((a, g[i], b, g[j]))
            pending.discard((b, g[j], a, g[i]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="directory for the generated certificates")
    main(parser.parse_args().output)
