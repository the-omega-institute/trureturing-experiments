"""Check the new closed guards and their joins using directed rational arithmetic."""

import json
from fractions import Fraction as Q
from hashlib import sha1, sha256
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCES = {
    "actual-coefficient-gram-panel.py": "ac77b20a02de3068117d24aab23d56b615575623",
    "adjacent-central-continuity.py": "c0816c0d38c84ca4efd4748ce8177ca10c536995",
    "closed-tail-cover.py": "6d7ba0be086aa1517ce6ba5b51fc81bc1b8e01fc",
}
TAU = Q(1429, 100)
M = TAU / 5
B = Q(14340243, 40000000)
Y = Q(".3055"), B
Z = Q(".055"), Q(".065")
MARGIN = Q(1, 1000)


def interval(lo, hi):
    return Q(lo), Q(hi)


GRAM_ROWS = (
    ("low_fifth", Q(".9999"), interval(".05", ".07"), interval(".0035", ".04"), Q("1.007")),
    ("middle_fifth", Q(".9988"), interval(".05", ".085"), interval(".035", ".08"), Q("1.02")),
    ("outer_fifth", Q(".9988"), interval(".08", ".125"), interval(".075", ".113"), Q("1.02")),
)
POOLED_ROOT = (
    (Q(".35"), B), Z, interval(".9988", "1"),
    interval(".9988", ".9989"), interval(".1117", ".137"), interval(".1117", ".113"),
)
POOLED_K = Q(41, 40)


def check_sources():
    pins = {}
    for name, expected in SOURCES.items():
        data = (HERE / name).read_bytes()
        blob = sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest()
        assert blob == expected, name
        pins[name] = {"git_blob": blob, "sha256": sha256(data).hexdigest()}
    return pins


PINS = check_sources()
bridge = run_path(str(HERE / "asymmetric-connected-bridge.py"))
directional = bridge["directional"]
outer = run_path(str(HERE / "closed-tail-cover.py"))
roots = bridge["roots"]
restrict = bridge["restrict"]
assert bridge["TAU0"] == outer["TAU"] == TAU
assert bridge["Z"] == outer["Z"] == Z and bridge["MARGIN"] == MARGIN


def gram_gap(cell, head, k):
    ordered = restrict(cell)
    if ordered is None:
        return None
    (tl, th), (bl, bh), (cl, ch) = ordered
    yl = max(Y[0], M + Z[0] - th)
    yh = min(Y[1], M + Z[1] - tl)
    assert 0 < Z[0] <= Z[1] < yl <= yh
    budget = 10 * (3 - M)**2 - Q(5, 8) * yl**2
    gram_cap = Q(5, 8) * Z[1] * (2 * yh - Z[1])
    delta = 2 * (1 - head)
    u = bh + ch
    a = tl - 2 - u
    ah = th - 2 + delta - bl - cl
    assert 0 <= cl <= ch <= bh < a <= ah < head
    assert 0 <= delta < 1 and th - 2 + delta < 1
    tails = a, bl, cl
    caps = tuple(2 * directional["rectangle"](head, tail) for tail in tails)
    charge, costs = bridge["charge_bounds"](head, delta, tails, k)
    null_mass = bridge["tail_mass_lower"](delta, u, caps[0])
    error = bridge["gram_error"](delta, 15, tl, gram_cap)
    base = 2 * (a * (bl + cl) + bl * cl) + 8 * (3 - th) - error - budget
    h = (2 - delta) * delta
    perturbation = (roots(h)[1] + roots(gram_cap)[1])**2

    def slope_credit(theta):
        penalty = theta * u * (1 - a) / (a - theta)
        denominator = (a - u)**2 - a * theta
        if a > u and denominator > 0:
            # Include the actual coefficient Gram completion from the bridge.
            penalty = min(penalty, theta * u * perturbation / denominator)
        return theta * null_mass - penalty

    slopes = tuple((slope_credit(theta), theta) for theta in
                   (Q(i, 100) for i in range(10, 61, 2)) if theta < a)
    best = None
    for r in dict.fromkeys((bl, cl, Q(0), Q(".10"), Q(".15"), Q(".20"))):
        if r >= a:
            continue
        credit, theta = max([(slope_credit(r), r)] + [(v, t) for v, t in slopes if t >= r])
        tail = r * (TAU - 3 - 2 * delta - u - null_mass)
        tail += credit - 2 * (max(0, r - bl) + max(0, r - cl))
        weights = 1 + delta - bl - cl + r, 3 - tl + bh + r, 3 - tl + ch + r
        assert min(weights) > 0
        _, price = bridge["priced_loss"](weights, costs, caps, charge)
        assert price >= 0
        loss = price * charge + sum(max(0, w - price * cost) * cap
                                    for w, cost, cap in zip(weights, costs, caps, strict=True))
        record = base + tail - loss, r, theta, price
        best = record if best is None else max(record, best)
        if best[0] >= MARGIN:
            break
    return best


def check_cover(root, comparator, split_weights, eligible):
    pending = [(root, 0)]
    digest = sha256()
    leaves = splits = empty = max_depth = 0
    covered_volume = empty_volume = Q(0)
    minimum = None
    corners = {p for p in product(*root) if eligible(p)}
    seen = set()
    while pending:
        cell, depth = pending.pop()
        volume = prod(hi - lo for lo, hi in cell)
        verdict = comparator(cell)
        max_depth = max(max_depth, depth)
        if verdict is None:
            empty += 1
            empty_volume += volume
        elif verdict[0] >= MARGIN:
            leaves += 1
            covered_volume += volume
            seen.update(p for p in corners if all(lo <= v <= hi for v, (lo, hi) in zip(p, cell)))
            record = verdict, cell, depth
            minimum = record if minimum is None else min(minimum, record)
            digest.update((json.dumps(record, default=str) + "\n").encode())
        else:
            assert depth < 25, (cell, verdict)
            axis = max(range(len(cell)), key=lambda j: split_weights[j] * (cell[j][1] - cell[j][0]))
            lo, hi = cell[axis]
            mid = (lo + hi) / 2
            assert lo < mid < hi
            splits += 1
            for half in ((mid, hi), (lo, mid)):
                pending.append((cell[:axis] + (half,) + cell[axis+1:], depth+1))
    assert leaves + empty == splits + 1 and seen == corners
    assert covered_volume + empty_volume == prod(hi - lo for lo, hi in root)
    floor = Q((minimum[0][0] * 10**6).__floor__(), 10**6)
    return dict(root=root, leaves=leaves, empty=empty, splits=splits, max_depth=max_depth,
                corner_hits=len(seen), covered_hull_volume=covered_volume, empty_volume=empty_volume,
                minimum=minimum, floor=floor, leaf_sha256=digest.hexdigest())


def pooled_gap(cell):
    ordered = outer["restricted"](cell)
    return None if ordered is None else outer["compare"](ordered, POOLED_K)


def main():
    assert Q(".306") < POOLED_ROOT[0][0] < B
    trace = M - Y[1] + Z[0], M - Y[0] + Z[1]
    rows = []
    for name, head, fourth, fifth, k in GRAM_ROWS:
        root = trace, fourth, fifth
        result = check_cover(root, lambda cell: gram_gap(cell, head, k), (3, 1, 5),
                             lambda p: p[2] <= p[1])
        rows.append(dict(name=name, head=(head, 1), y=Y, z=Z, k=k, **result))
    pooled = check_cover(POOLED_ROOT, pooled_gap, (2, 1, 7, 7, 1, 2),
                         lambda p: p[3] <= p[2] and p[5] <= p[4])
    assert sum(row["leaves"] for row in rows) + pooled["leaves"] == 71_068
    assert sum(row["empty"] for row in rows) + pooled["empty"] == 13
    print(json.dumps(dict(pins=PINS, gram_rows=rows, pooled=dict(k=POOLED_K, **pooled)),
                     default=str, indent=2, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
