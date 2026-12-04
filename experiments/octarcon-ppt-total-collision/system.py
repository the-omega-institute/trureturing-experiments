"""Integer coefficient equations for a matching separable and PPT collision bound."""
from collections import Counter
from itertools import combinations_with_replacement, product

LABELS = range(8)
CELLS = tuple(product(LABELS, repeat=2))
UNIT = {(0, 0, 0, 0): 1}
DUAL_VARIABLES = 14


def constant(value):
    return {(0, 0, 0, 0): value} if value else {}


def variable(index):
    return {tuple(int(j == index) for j in range(4)): 1}


def add(*polynomials):
    result = Counter()
    for polynomial in polynomials:
        result.update(polynomial)
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def scale(factor, polynomial):
    if not factor:
        return {}
    return {powers: factor * coefficient for powers, coefficient in polynomial.items()}


def multiply(left, right):
    result = Counter()
    for u, x in left.items():
        for v, y in right.items():
            powers = tuple(i + j for i, j in zip(u, v))
            result[powers] += x * y
    return {powers: coefficient for powers, coefficient in result.items() if coefficient}


def pattern(indices):
    """Fix zero and number nonzero labels in order of first appearance."""
    renaming = {0: 0}
    return tuple(renaming.setdefault(index, len(renaming)) for index in indices)


def orbit(a, b, c, d):
    """Quotient by register exchange and partial transposition on either register."""
    arrangements = ((a, b, c, d), (c, b, a, d), (a, d, c, b), (c, d, a, b),
                    (b, a, d, c), (b, c, d, a), (d, a, b, c), (d, c, b, a))
    return min(pattern(indices) for indices in arrangements)


def feature_columns(a, b):
    """Five explicitly chosen families of test vectors, evaluated at cell (a,b)."""
    u, v = int(a != 0), int(b != 0)
    x, y = int(a == 1) - int(a == 2), int(b == 1) - int(b == 2)
    h, k = int(a == 3) - int(a == 4), int(b == 3) - int(b == 4)
    r, s = int(a == 2) - int(a == 3), int(b == 2) - int(b == 3)
    return (
        (int(a == b == 0), int(u != v), int(a == b != 0), int(a != b and u and v)),
        (int(a == 0)*y + int(b == 0)*x, x*int(a == b), (x*v + y*u)*int(a != b)),
        (int(a == 0)*y - int(b == 0)*x, u*y - v*x),
        (x*k + h*y,),
        (x*s - r*y,),
    )


def product_rays(special, swap=False):
    left = [variable(0) if i == 0 else variable(1) if i == special else UNIT for i in LABELS]
    right = [variable(2) if i == 0 else variable(3) if i == special else UNIT for i in LABELS]
    return (right, left) if swap else (left, right)


def annihilating_rows():
    """Produce test vectors orthogonal to the product seed at special label one."""
    left, right = product_rays(1)
    seed = [multiply(left[a], right[b]) for a, b in CELLS]
    blocks = []
    for columns in zip(*(feature_columns(a, b) for a, b in CELLS)):
        features = list(zip(*columns))
        overlap = [add(*(scale(k, entry) for k, entry in zip(row, seed))) for row in features]
        if len(features) == 1:
            if overlap[0]:
                raise ValueError("A one-row feature must annihilate the seed")
            rows = [[constant(k) for k in features[0]]]
        else:
            # Form h_0 f_j - h_j f_0, where h_j is the overlap of f_j with the seed.
            rows = [[add(scale(fj, overlap[0]), scale(-f0, hj))
                     for fj, f0 in zip(feature, features[0])]
                    for feature, hj in zip(features[1:], overlap[1:])]
        blocks.append(rows)
    return blocks


def verify_seed_orbit(blocks):
    """Contract the five polynomial row families with every unnormalized product seed."""
    for special, swap in product(range(1, 8), (False, True)):
        left, right = product_rays(special, swap)
        seed = [multiply(left[a], right[b]) for a, b in CELLS]
        for rows in blocks:
            for row in rows:
                if add(*(multiply(weight, amplitude) for weight, amplitude in zip(row, seed))):
                    raise ValueError(f"Nonzero compression on seed {(special, swap)}")


def with_dual_variables(offset, coefficients):
    polynomial = {m + (0,)*DUAL_VARIABLES: v for m, v in offset.items()}
    for j, coefficient in enumerate(coefficients):
        dual_power = tuple(int(k == j) for k in range(DUAL_VARIABLES))
        for powers, value in coefficient.items():
            polynomial[powers + dual_power] = value
    return polynomial


def coefficients(blocks):
    keys = sorted({orbit(a, b, c, d) for a, b in CELLS for c, d in CELLS})
    if len(keys) != 17:
        raise ValueError("Expected 17 independent orbit coefficients")
    lookup = {key: i for i, key in enumerate(keys)}
    slots = [[lookup[orbit(a, b, c, d)] for c, d in CELLS] for a, b in CELLS]
    weights = [[] for _ in keys]
    for rows in blocks:
        for j, k in combinations_with_replacement(range(len(rows)), 2):
            entries = [{} for _ in keys]
            factor = 1 if j == k else 2
            for r, first in enumerate(rows[j]):
                for s, second in enumerate(rows[k]):
                    slot = slots[r][s]
                    entries[slot] = add(entries[slot], scale(factor, multiply(first, second)))
            for coefficients_by_slot, entry in zip(weights, entries):
                coefficients_by_slot.append(entry)
    trace = Counter(slots[i][i] for i in range(64))
    collision = Counter(slots[9*i][9*i] for i in LABELS)
    moment = Counter(slots[i][8*j+i] for i, j in CELLS)
    equations = [
        with_dual_variables(constant(-collision[i]),
                            coefficients_by_slot + [constant(trace[i]), constant(moment[i])])
        for i, coefficients_by_slot in enumerate(weights)
    ]
    left, right = product_rays(1)
    norm_left = add(*(multiply(p, p) for p in left))
    norm_right = add(*(multiply(p, p) for p in right))
    moment_left = multiply(left[0], add(*left))
    moment_right = multiply(right[0], add(*right))
    marginal = add(multiply(moment_left, norm_right), multiply(moment_right, norm_left),
                   scale(-2, multiply(norm_left, norm_right)))
    equations.append(with_dual_variables(marginal, []))
    return equations
