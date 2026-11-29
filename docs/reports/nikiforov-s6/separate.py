from collections import Counter
import json

import numpy as np
from scipy.optimize import linprog

from feasibility import possible_cores

NUMERATOR = 408
DENOMINATOR = 1000
CUT_CUTOFF = NUMERATOR / DENOMINATOR


def certify(vectors, signs, cuts, weights):
    coefficients = [0] * len(vectors)
    lower = 0
    retained = []
    for (a, b, size, test, sign), weight in zip(cuts, weights):
        integer_weight = round(weight * 10**10 / size)
        if integer_weight <= 0:
            continue
        coefficients = [previous + integer_weight * int(v)
                        for previous, v in zip(coefficients, a)]
        lower += integer_weight * b
        retained.append((test.tolist(), sign, integer_weight))
    upper = sum(sum(sorted((x for x, s in zip(coefficients, signs) if s == sign),
                           reverse=True)[:3]) for sign in (-1, 1))
    if 6 * lower > DENOMINATOR * upper:
        return retained
    return None


def separate(core, vectors, signs):
    positive = int(sum(signs > 0))
    negative = int(sum(signs < 0))
    if min(positive, negative) < 3:
        return 'sign-class', None
    moment_basis = vectors[:, :, None] * vectors[:, None, :]
    initial = np.where(signs > 0, 0.5 / positive, 0.5 / negative)
    equalities = np.stack([np.append(signs > 0, False), np.append(signs < 0, False)])
    objective = np.zeros(len(vectors) + 1)
    objective[-1] = -1
    cuts = []
    weights = initial
    for iteration in range(50):
        covariance = np.einsum('i,ijk->jk', weights, moment_basis)
        for sign in (-1, 1):
            spectrum, basis = np.linalg.eigh(covariance + sign * CUT_CUTOFF * core)
            if spectrum[0] >= -1e-8:
                continue
            test = np.rint(100 * basis[:, 0]).astype(np.int64)
            a = (vectors @ test)**2
            b = -sign * NUMERATOR * int(test @ core @ test)
            size = int(test @ test)
            cuts.append((a, b, size, test, sign))
        if len(cuts) == 0:
            return 'possible', None
        inequalities = [np.append(-a / size, 1) for a, _, size, _, _ in cuts]
        bounds = [-b / (DENOMINATOR * size) for _, b, size, _, _ in cuts]
        opt = linprog(objective, A_ub=inequalities, b_ub=bounds, A_eq=equalities,
                      b_eq=(0.5, 0.5), bounds=[(0, 1/6)] * len(vectors) + [(None, None)],
                      method='highs')
        if not opt.success:
            return 'solver', None
        if opt.x[-1] < -1e-8:
            certificate = certify(vectors, signs, cuts, -opt.ineqlin.marginals)
            if certificate is not None:
                return 'certificate', certificate
        weights = opt.x[:-1]
    return 'unresolved', None


counts = Counter()
with open('separators.jsonl', 'w') as out:
    for core, _, _, vectors, signs in possible_cores():
        verdict, certificate = separate(core, vectors, signs)
        counts[verdict] += 1
        if certificate is not None:
            print(json.dumps([core.tolist(), vectors.tolist(), signs.tolist(), certificate]), file=out)
        if sum(counts.values()) % 300 == 0:
            print('checkpoint', counts, flush=True)
print('RESULT', counts, flush=True)
