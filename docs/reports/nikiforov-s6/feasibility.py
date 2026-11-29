from fractions import Fraction
from itertools import combinations, permutations, product

import numpy as np
from scipy.optimize import least_squares

indices = list(combinations(range(1, 6), 2)) + [(i, i) for i in range(1, 6)]
encoders = 1 << np.arange(len(indices))
locations = tuple(np.asarray(i) for i in zip(*indices))
perms = np.array([(0, *p) for p in permutations(range(1, 6))])
types = np.array([(1, *signs) for signs in product((1, -1), repeat=5)])


def cores():
    matrices = np.ones((1 << len(indices), 6, 6), dtype=np.int64)
    bit_rows = np.arange(len(matrices))[:, None] & encoders
    matrices[:, locations[0], locations[1]] = np.where(bit_rows, -1, 1)
    matrices[:, locations[1], locations[0]] = matrices[:, locations[0], locations[1]]
    ev = np.linalg.eigvalsh(matrices)
    eligible = set(np.flatnonzero((ev[:, 2] < -1e-8) & (ev[:, 3] > 1e-8)))
    print("nonsingular sign cores", len(eligible), flush=True)
    while eligible:
        code = min(eligible)
        core = matrices[code]
        orbit = ((core[perms[:, locations[0]], perms[:, locations[1]]] < 0)
                 @ encoders)
        eligible.difference_update(orbit.tolist())
        yield core


def maximal_cliques(candidates, neighbors):
    def visit(chosen, todo, considered):
        if not todo and not considered:
            yield chosen
            return
        pivot = max(todo | considered, key=lambda i: len(todo & neighbors[i]))
        for v in sorted(todo - neighbors[pivot]):
            yield from visit(chosen + [v], todo & neighbors[v], considered & neighbors[v])
            todo.remove(v)
            considered.add(v)

    yield from visit([], set(candidates), set())


def possible_cores():
    for core in cores():
        det = round(np.linalg.det(core))
        adj = np.rint(det * np.linalg.inv(core)).astype(np.int64)
        assert np.array_equal(core @ adj, det * np.eye(6, dtype=np.int64))
        gram = types @ adj @ types.T
        compatibles = np.abs(gram) == abs(det)
        mandatory = [int(np.flatnonzero(np.all(types == row, axis=1))[0]) for row in core]
        candidates = set(np.flatnonzero(np.all(compatibles[:, mandatory], axis=1)))
        candidates = {i for i in candidates if compatibles[i, i]} - set(mandatory)
        neighbors = {i: set(np.flatnonzero(compatibles[i])) - {i} for i in candidates}
        for extension in maximal_cliques(candidates, neighbors):
            selection = mandatory + extension
            yield core, adj, det, types[selection], np.sign(gram.diagonal()[selection] * det)


def solve(core, adj, det, vectors, signs):
    if min(sum(signs > 0), sum(signs < 0)) < 3:
        return None
    outer = vectors[:, :, None] * vectors[:, None, :]
    inverse = adj / det
    rows, cols = np.triu_indices(6)

    def values(weights):
        covariance = np.einsum("i,ijk->jk", weights, outer)
        eq = covariance @ inverse @ covariance - core / 6
        return np.append(eq[rows, cols], (weights.sum() - 1, weights @ signs))

    def jacobian(weights):
        covariance = np.einsum("i,ijk->jk", weights, outer)
        first = outer @ inverse @ covariance
        return np.vstack(((first + first.transpose(0, 2, 1))[:, rows, cols].T,
                          np.ones(len(weights)), signs))

    start = np.where(signs > 0, 0.5 / sum(signs > 0), 0.5 / sum(signs < 0))
    fit = least_squares(values, start, jac=jacobian, bounds=(0, 1 / 6),
                        max_nfev=65, gtol=1e-12, ftol=1e-12, xtol=1e-12)
    return np.linalg.norm(fit.fun), fit.x


def exact_residual(core, adj, det, vectors, weights):
    qa = [Fraction(float(w)).limit_denominator(2400) for w in weights]
    if sum(qa) != 1 or min(qa) < 0:
        return None
    covariance = [[sum(w * int(v[i]) * int(v[j]) for w, v in zip(qa, vectors))
                   for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            r = sum(covariance[i][k] * int(adj[k, l]) * covariance[l][j]
                    for k in range(6) for l in range(6))
            if 6 * r != det * int(core[i, j]):
                return None
    return qa


if __name__ == "__main__":
    best = (float("inf"), None)
    count = 0
    for core, adj, det, vectors, signs in possible_cores():
        count += 1
        result = solve(core, adj, det, vectors, signs)
        if result is None:
            continue
        score, weights = result
        if score < best[0]:
            best = score, len(vectors)
        if score < 1e-7 and (exact := exact_residual(core, adj, det, vectors, weights)):
            print("EXACT_WITNESS", count, core.tolist(), vectors.tolist(), list(map(str, exact)), flush=True)
            break
    else:
        print("NUMERICAL_ONLY", count, best, flush=True)
