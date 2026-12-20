"""Exact three-bit dephasing rates from independent real diagonal jumps."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import prod

AXES = (1, 2, 4)
DIAGONALS = (3, 5, 6, 7)


def check(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: got {actual}, expected {expected}")


def measurements(jumps):
    # Each term is (squared amplitude, diagonal profile).
    classes = {s: [] for s in range(1, 8)}
    for i, j in combinations(range(8), 2):
        classes[i ^ j].append(sum(w * (v[i] - v[j])**2 for w, v in jumps))
    means = {}
    for s, rates in classes.items():
        check("pairs per class", len(rates), 4)
        means[s] = Q(sum(rates), 4)
    return classes, means


def interval(edges):
    total = sum(edges)
    if 2 * max(edges) > total:
        return None
    return max(Q(total, 4), Q(total, 2) - min(edges)), Q(total, 2)


def realize(edges, target):
    # Split each axis budget into common and opposite signs on every parallel edge.
    slack = target - sum(abs(target - a) for a in edges)
    powers = {}
    for axis, a in zip(AXES, edges):
        delta = target - a
        budget = abs(delta) + Q(slack, 3)
        powers[axis] = (budget + delta) / 4, (budget - delta) / 4
    return edge_jumps(powers)


def edge_jumps(powers):
    jumps = []
    for axis, pair in powers.items():
        for sign, weight in zip((1, -1), pair):
            check("nonnegative intensity", weight >= 0, True)
            if not weight:
                continue
            for i in range(8):
                if i & axis == 0:
                    profile = [0] * 8
                    profile[i], profile[i ^ axis] = 1, sign
                    jumps.append((weight, profile))
    return jumps


def check_grid():
    check("unit interval", interval((1, 1, 1)), (Q(3, 4), Q(3, 2)))
    check("smallest edge active", interval((1, 3, 3)), (Q(5, 2), Q(7, 2)))
    check("unique", interval((0, 1, 1)), (1, 1))
    check("zero", interval((0, 0, 0)), (0, 0))
    check("inconsistent", interval((1, 1, 3)), None)
    realized = 0
    for edges in product(range(5), repeat=3):
        bounds = interval(edges)
        for numerator in range(26):
            target = Q(numerator, 4)
            inside = bounds is not None and bounds[0] <= target <= bounds[1]
            check("interval vs budget", inside,
                  sum(abs(target - a) for a in edges) <= target)
            if not inside:
                continue
            realized += 1
            classes, means = measurements(realize(edges, target))
            check("edge means", tuple(means[s] for s in AXES), edges)
            for s in DIAGONALS:
                check("diagonal witnesses", classes[s], [target]*4)
            if edges == (1, 1, 1) and target in bounds:
                # At t=4 log 2 the uniform input has <XXX> = 2^(-4 r7).
                check("integer exponents", [(4*r).denominator for r in classes[7]], [1]*4)
                xxx = sum(Q(1, 2)**int(4*r) for r in classes[7]) / 4
                check("three-site flip", xxx, Q(1, 8) if target == bounds[0] else Q(1, 64))
                print(f"unit edges: T={target} XXX={xxx}")
    print(f"125 edge triples, 26 targets each, {realized} exact realizations")


def check_asymmetric():
    # Two unequal jumps on disjoint parallel edges. No translation symmetry.
    jumps = [(1, (1, 2, 0, 0, 0, 0, 0, 0)), (1, (0, 0, 2, 1, 0, 0, 0, 0))]
    classes, means = measurements(jumps)
    check("edge means", tuple(means[s] for s in AXES), (Q(1, 2), Q(5, 2), Q(5, 2)))
    for s in DIAGONALS:
        check("common diagonal mean", means[s], Q(5, 2))
    for s, expected in ((3, Q(577, 1024)), (7, Q(9, 32))):
        factors = [Q(1, 2)**r for r in classes[s]]
        check("attenuation product", prod(factors), Q(1, 1024))
        check("arithmetic mean", sum(factors)/4, expected)
        print(f"difference {s}: rates={classes[s]} product={prod(factors)} mean={sum(factors)/4}")


def parity_jumps(weights):
    return [(w, [(m & i).bit_count() % 2 for i in range(8)])
            for m, w in weights.items() if w]


def parity_control(scale):
    return parity_jumps({m: scale * (Q(1, 2) if m == 7 else Q(1, 4)) for m in DIAGONALS})


def check_nonlocal():
    classes, means = measurements(parity_control(1))
    edges = tuple(means[s] for s in AXES)
    for s in AXES:
        check("same edge rates", classes[s], [1]*4)
    for s in DIAGONALS:
        check("nonlocal rates", classes[s], [Q(1, 2)]*4)
        check("violates local lower bound", means[s] < interval(edges)[0], True)
    print(f"nonlocal control: unit edges, T={means[7]}")


def fit(edge_ranges, diagonal_ranges):
    lo = max(0, *(a for a, _ in diagonal_ranges))
    hi = min(b for _, b in diagonal_ranges)
    if lo > hi:
        return None
    fourth = sorted(x for bounds in edge_ranges for x in bounds)[3]
    target = min(hi, max(lo, fourth))
    edges = tuple(min(b, max(a, target)) for a, b in edge_ranges)
    if sum(abs(target - x) for x in edges) <= target:
        return edges, target
    return None


def check_intervals():
    ranges = list(combinations_with_replacement(range(-1, 3), 2))
    for first, second, third, (lo, hi) in product(ranges, repeat=4):
        bands = [first, second, third]
        # Scan all breakpoints, including the physical boundary at zero.
        points = {0, lo, hi, *first, *second, *third}
        feasible = any(sum(max(a-r, 0, r-b) for a, b in bands) <= r
                       for r in points if lo <= r <= hi and r >= 0)
        result = fit(bands, [(lo, hi)]*4)
        check("all breakpoints", result is not None, feasible)
        if result:
            edges, target = result
            check("edge observations", all(a <= x <= b for x, (a, b) in zip(edges, bands)), True)
            check("non-edge observations", lo <= target <= hi, True)
            lower, upper = interval(edges)
            check("interval witness", lower <= target <= upper, True)
    check("disjoint diagonals", fit([(0, 2)]*3, [(0, 1)]*3 + [(2, 3)]), None)
    for error in (Q(1, 8), Q(1, 7), Q(1, 6)):
        result = fit([(1-error, 1+error)]*3, [(Q(1, 2)-error, Q(1, 2)+error)]*4)
        check("rate error threshold", result is not None, error >= Q(1, 7))
        if error == Q(1, 7):
            check("threshold witness", result, ((Q(6, 7),)*3, Q(9, 14)))
        print(f"radius {error}: feasible={result is not None}")


def walsh_weights(means):
    return {m: Q(-sum(rate * (-1)**((s & m).bit_count())
                      for s, rate in means.items()), 4) for m in range(1, 8)}


def decompose(weights):
    """Return an edge realization and residual power for the seven class means."""
    if min(weights.values()) < 0:
        raise ValueError("negative Walsh weight")
    x = [weights[i] for i in AXES]
    y = [weights[7 ^ i] for i in AXES]
    z = weights[7]
    total = min(min(a+b for a, b in zip(x, y)), sum(x), sum(y),
                Q(z+sum(x), 2), z+sum(x)-max(x))
    singles = [max(0, total-b) for b in y]
    opposite = min(z, total, 2*total-sum(singles))
    common = total-opposite
    missing = 2*total-opposite-sum(singles)
    for j, a in enumerate(x):
        add = min(missing, min(total, a)-singles[j])
        singles[j] += add
        missing -= add
    check("allocated single masks", missing, 0)
    slack = common - sum(max(0, common-u) for u in singles)
    check("unassigned power", slack >= 0, True)
    powers = {i: (max(0, common-u) + Q(slack, 3), max(0, u-common) + Q(slack, 3))
              for i, u in zip(AXES, singles)}
    return edge_jumps(powers), sum(weights.values()) - 3*total - opposite


def dual_prices():
    # Each edge sign uses either the three masks avoiding its axis or the four
    # masks meeting it. Work in half units and keep only undominated prices.
    masks = (*AXES, *(7 ^ i for i in AXES), 7)
    supports = [tuple(j for j, m in enumerate(masks) if bool(m & i) == hit)
                for i in AXES for hit in (False, True)]
    for x in product(range(9), repeat=3):
        # The three-mask inequalities give a lower bound on each double.
        ranges = [range(max(0, 6-sum(x)+u), 9) for u in x]
        for y in product(*ranges):
            z = max(0, max(8-u-sum(y)+v for u, v in zip(x, y)))
            prices = (*x, *y, z)
            tight = set()
            for support in supports:
                paid = sum(prices[j] for j in support)
                check("covers edge sign", paid >= 2*len(support), True)
                if paid == 2*len(support):
                    tight.update(support)
            if all(not p or j in tight for j, p in enumerate(prices)):
                yield tuple(zip(masks, prices))


def check_decomposition(weights, prices):
    local, power = decompose(weights)
    _, measured = measurements(local)
    used = walsh_weights(measured)
    residual = {m: w-used[m] for m, w in weights.items()}
    check("residual feasible", min(residual.values()) >= 0, True)
    check("residual total", sum(residual.values()), power)
    _, rebuilt = measurements(local + parity_jumps(residual))
    check("seven weights recovered", walsh_weights(rebuilt), weights)
    doubled = 2*sum(used.values())
    check("matching dual certificate",
          any(sum(p*weights[m] for m, p in price) == doubled for price in prices), True)
    return power


def check_seven_masks(prices):
    for values in product((0, 1), repeat=7):
        power = check_decomposition(dict(enumerate(values, 1)), prices)
        if sum(values) <= 1:
            check("zero or one mask", power, sum(values))
    asymmetric = dict(enumerate([Q(n, 3) for n in (1, 5, 7, 2, 3, 4, 6)], 1))
    power = check_decomposition(asymmetric, prices)
    check("asymmetric", power, Q(8, 3))
    fractional = {m: 2 if m < 7 else 1 for m in range(1, 8)}
    half = check_decomposition(fractional, prices)
    check("half-integral bound", half, Q(3, 2))
    print(f"128 binary spectra, asymmetric minimum={power}, fractional minimum={half}")
    try:
        decompose({**asymmetric, 7: -1})
    except ValueError:
        return
    raise AssertionError("negative weight accepted")


def check_residual(prices):
    feasible = positive = 0
    for edges in product(range(5), repeat=3):
        for numerator in range(26):
            target = Q(numerator, 4)
            means = dict(zip(AXES, edges))
            means.update(dict.fromkeys(DIAGONALS, target))
            weights = walsh_weights(means)
            if min(weights.values()) < 0:
                continue
            feasible += 1
            excess = max(Q(0), sum(edges) - 4*target)
            positive += excess > 0
            local = realize([a-excess for a in edges], target-excess/2)
            remainder = parity_control(excess)
            _, measured = measurements(local + remainder)
            check("full reconstruction", measured, means)
            _, residual = measurements(remainder)
            power = sum(residual.values()) / 4
            check("attained minimum", power, 5*excess/4)
            check("seven-mask reduction", check_decomposition(weights, prices), power)
            # Directly compute four times each profile's variance.
            centered = sum(w * sum((z - Q(sum(v), 8))**2 for z in v) / 2
                           for w, v in remainder)
            check("shift-invariant power", centered, power)
            # Slack in P >= 5(S-4T)/4, valid for any equally grouped rates.
            check("power bound identity", sum(means.values())/4 - 5*(sum(edges)-4*target)/4,
                  4*sum(weights[m] for m in AXES))
    print(f"Walsh-compatible cases={feasible}, positive minimum={positive}")


def check_contrast():
    # The product expectation uses independent signs on all 28 prepared pairs.
    for jumps, expected in ((parity_control(1), Q(4, 27)),
                            (realize([1]*3, Q(3, 4)), 0)):
        classes, _ = measurements(jumps)
        products = []
        for group in (DIAGONALS, AXES):
            exponent = Q(sum(sum(classes[s]) for s in group), 4)
            check("integer block exponent", exponent.denominator, 1)
            products.append(Q(2, 3)**int(exponent))
        contrast = products[0] - products[1]
        check("calibrated contrast", contrast, expected)
        print(f"nonedge product={products[0]} edge product={products[1]} contrast={contrast}")


if __name__ == "__main__":
    check_grid()
    check_asymmetric()
    check_nonlocal()
    check_intervals()
    covers = list(dual_prices())
    check_residual(covers)
    check_seven_masks(covers)
    check_contrast()
