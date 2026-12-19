"""Directed rational cover of two closed low fifth-square panels."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from json import dumps
from math import prod
from pathlib import Path
from runpy import run_path

gram = run_path(str(Path(__file__).with_name("actual-coefficient-gram-panel.py")))
directional = gram["directional"]
TAU = directional["TAU"]
T_RANGE = directional["T_RANGE"]
BUDGET = directional["BUDGET"]
MARGIN = directional["MARGIN"]
charge_bounds = directional["charge_bounds"]
rectangle = directional["rectangle"]
priced_loss = directional["priced_loss"]
tail_mass_lower = directional["tail_mass_lower"]
directional_credit = directional["directional_credit"]
bisect = directional["bisect"]
gram_error = gram["gram_error"]
Q_CAP = gram["Q_CAP"]
Y = directional["Y_MIN"], gram["Y_MAX"]
Z = gram["Z_MIN"], gram["Z_MAX"]

PANELS = (
    ("higher_head", Q(".99999"), (T_RANGE, (Q(".050"), Q(".137")), (Q(".001"), Q(".004"))), Q("1.002")),
    ("adjacent_head", Q(".9999"), (T_RANGE, (Q(".030"), Q(".137")), (Q(".0035"), Q(".011"))), Q("1.007")),
)
THETA_VALUES = tuple(Q(i, 100) for i in range(14, 53, 2))
R_VALUES = tuple(map(Q, ("0", ".05", ".075", ".10", ".115", ".125", ".135", ".15", ".175", ".2")))
GUARD_3707 = tuple((Q(head), Q(fifth)) for head, fifth in (
    ("1", ".074"), (".99999", ".076"), (".9999", ".082"), (".9995", ".094"),
    (".999", ".104"), (".9985", ".112"), ("0", ".113"),
))


def cell_gap(cell, head, k):
    (tl, th), (bl, bh), (cl, ch) = cell
    delta = 2 * (1 - head)
    al, ah = tl - 2 - bh - ch, th - 2 + delta - bl - cl
    assert 0 <= cl <= ch <= bl <= bh < al <= ah < head <= 1
    assert 0 <= delta <= 1 and th - 2 + delta < 1
    assert k > 1 and ah < k**2
    tails = al, bl, cl
    caps = tuple(2 * rectangle(head, tail) for tail in tails)
    charge, costs = charge_bounds(head, delta, tails, k)
    mass = tail_mass_lower(delta, bh + ch, caps[0])
    base = 2 * (al * (bl + cl) + bl * cl) + 8 * (3 - th) - gram_error(delta, 15, tl, Q_CAP) - BUDGET

    best = None
    for r in dict.fromkeys((bl, *R_VALUES)):
        assert 0 <= r < al
        tail, theta = directional_credit(r, THETA_VALUES, delta, al, (bl, bh), (cl, ch), mass)
        # The trace identity gives the tighter third weight exactly.
        weights = 1 + delta - bl - cl + r, 3 - tl + bh + r, 3 - tl + ch + r
        loss, price = priced_loss(weights, costs, caps, charge)
        candidate = base + tail - loss, r, theta, price
        best = candidate if best is None else max(best, candidate)
        if best[0] >= MARGIN:
            break
    return best


def cell_volume(cell):
    return prod(hi - lo for lo, hi in cell)


def verify_cover(name, head, root, k):
    stack = [(root, 0)]
    digest = sha256()
    leaves = splits = max_depth = 0
    volume = Q(0)
    min_leaf = None
    face_hits = [0] * 6
    corners = tuple(product(*root))
    covered_corners = set()
    while stack:
        cell, depth = stack.pop()
        gap, r, theta, price = cell_gap(cell, head, k)
        if gap >= MARGIN:
            record = gap, cell, depth, r, theta, price
            min_leaf = record if min_leaf is None else min(min_leaf, record)
            leaves += 1
            max_depth = max(max_depth, depth)
            volume += cell_volume(cell)
            for axis in range(3):
                for end in range(2):
                    face_hits[2 * axis + end] += cell[axis][end] == root[axis][end]
            covered_corners.update(
                point for point in corners
                if all(lo <= value <= hi for (lo, hi), value in zip(cell, point, strict=True))
            )
            digest.update((dumps(record, default=str) + "\n").encode())
            continue
        assert depth < 26, (name, cell, gap)
        splits += 1
        stack.extend((child, depth + 1) for child in bisect(cell, weights=(3, 1, 5)))
    assert leaves == splits + 1 and volume == cell_volume(root)
    assert len(covered_corners) == 8 and min(face_hits) > 0
    return dict(name=name, head=[head, 1], trace_fourth_fifth=root, k=k,
                leaves=leaves, splits=splits, max_depth=max_depth, volume=volume,
                face_hits=face_hits, corners=len(covered_corners), min_leaf=min_leaf,
                floor=Q((min_leaf[0] * 10**6).__floor__(), 10**6),
                leaf_sha256=digest.hexdigest())


def point_gap(x, k, r, theta, y, z):
    h1, h2, a, b, c = x
    trace = sum(x)
    delta = 2 - h1 - h2
    assert trace == TAU / 5 - y + z
    assert 0 <= r <= theta < a
    gram_cap = Q(5, 8) * z * (2 * y - z)
    f0 = 2 * sum(x[i] * x[j] for i in range(5) for j in range(i + 1, 5)) - 4 * trace + 6
    tails = a, b, c
    charge, costs = charge_bounds(h2, delta, tails, k)
    caps = tuple(rectangle(h1, tail) + rectangle(h2, tail) for tail in tails)
    weights = tuple(3 - trace + tail + r for tail in tails)
    loss, price = priced_loss(weights, costs, caps, charge)
    mass = tail_mass_lower(delta, b + c, caps[0])
    tail, selected_theta = directional_credit(r, (theta,), delta, a, (b, b), (c, c), mass)
    assert selected_theta == theta
    gap = f0 + 8 * (3 - trace) - gram_error(delta, 15, trace, gram_cap) + tail - loss - BUDGET
    assert gap > 0
    return dict(x=x, y=y, z=z, trace=trace, delta=delta, gram_cap=gram_cap, k=k, r=r,
                theta=theta, price=price, margin=gap, floor=Q((gap * 10**6).__floor__(), 10**6))


def old_guard_membership(y, x):
    _, h2, _, b, c = x
    gram_head = gram["HEAD"]
    gram_fourth = gram["FOURTH"]
    gram_fifth = gram["FIFTH"]
    return dict(
        r451_boxes=[h2 >= Q(head) and b <= Q(limit) for head, limit in directional["BOXES"]],
        r451_strips=[h2 >= Q(head) and Q(low) <= c <= Q(high)
                     for head, low, high, _ in directional["STRIPS"]],
        pr3707=[h2 >= head and c >= fifth for head, fifth in GUARD_3707],
        pr3709=y <= Q(21, 50) and h2 >= 1 - Q(1, 10**12) and b <= Q(1, 10**12),
        r451_wider_double_zero=max(1 - h2, b) <= Q(1, 40000),
        r450_gram=gram_head[0] <= h2 <= gram_head[1] and gram_fourth[0] <= b <= gram_fourth[1]
                  and gram_fifth[0] <= c <= gram_fifth[1],
        r451_extended_upper_gap=Q(".294") <= y <= Q(14340243, 40000000)
                  and Q(".9988") <= h2 <= Q(".9989") and Q(".111") <= c <= Q(".1119"),
        pr3702_rank_four=c == 0,
        pr3705=h2 >= Q(".9999") and Q(".085") <= c <= b <= Q(".095"),
        pr3699=c >= Q(".114"),
        pr3698=c >= Q(".12"),
        pr_lower_latitudes=y <= Q(507, 2000),
        pr_upper_latitudes=y >= Q(14340243, 40000000),
    )


def samples():
    saturated = (Q(1), Q(1), Q(".556"), Q(".06"), Q(".002"))
    point0 = point_gap(saturated, PANELS[0][3], Q(".06"), Q(".4"), Q(".300"), Q(".060"))
    y, z = Q(3, 10), Q(59671, 10**6)
    x = tuple(map(Q, (".99991", ".999905", ".492756", ".121", ".0041")))
    between = x[:2] + (Q(".573756"), Q(".040"), x[-1])
    strict = []
    for spectrum, r, theta in ((x, Q(".15"), Q(".22")), (between, Q(".05"), Q(".45"))):
        assert 1 > spectrum[0] > spectrum[1] > spectrum[2] > spectrum[3] > spectrum[4] > 0
        assert Y[0] < y < Y[1] and Z[0] < z < Z[1]
        assert PANELS[1][1] < spectrum[1] < PANELS[0][1]
        _, fourth, fifth = PANELS[1][2]
        assert fourth[0] < spectrum[3] < fourth[1] and fifth[0] < spectrum[4] < fifth[1]
        strict.append(point_gap(spectrum, PANELS[1][3], r, theta, y, z))
    assert Q(".030") < between[3] < Q(".050")
    for record in (point0, *strict):
        guards = old_guard_membership(record["y"], record["x"])
        assert not any(any(member) if isinstance(member, list) else member for member in guards.values())
        record["old_exclusion_membership"] = guards
    return dict(r451_named_survivor=point0, strict=strict[0], strict_between_box_bounds=strict[1])


if __name__ == "__main__":
    assert 0 < Z[0] <= Z[1] < Y[0] <= Y[1]
    assert T_RANGE == (TAU / 5 - Y[1] + Z[0], TAU / 5 - Y[0] + Z[1])
    higher, adjacent = PANELS
    seam = tuple((max(a, c), min(b, d)) for (a, b), (c, d) in zip(higher[2], adjacent[2], strict=True))
    assert all(lo < hi for lo, hi in seam)
    print(dumps(dict(budget=BUDGET, gram_cap=Q_CAP, overlap_trace_fourth_fifth=seam,
                     overlap_x2=(max(higher[1], adjacent[1]), 1), samples=samples(),
                     panels=[verify_cover(*panel) for panel in PANELS]), default=str, indent=2))
