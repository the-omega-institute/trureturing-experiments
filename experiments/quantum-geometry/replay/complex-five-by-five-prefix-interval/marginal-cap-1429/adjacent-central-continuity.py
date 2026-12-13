"""Replay closed central panels using Fraction and directed integer square roots."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from json import dumps
from math import isqrt

TAU = Q(1429, 100)
Y_MIN = Q(147, 500)
T_RANGE = Q('2.607'), Q('2.629')
FOURTH = Q('.137')
MARGIN = Q(1, 1000)
ROOT_SCALE = 10**10
BUDGET = 15 * (Q(2, 3) * (3 - TAU / 5)**2 - Y_MIN**2 / 24)
assert BUDGET == Q(59047, 400000)

# The fourth entry is the older fifth-square threshold. Their common
# boundary is included in both panels. The last entry names the seam.
STRIPS = (
    ('.99999', '.003', '.076', '3707'),
    ('.9999', '.011', '.082', '3707'),
    ('.9995', '.050', '.094', '3707'),
    ('.999', '.085', '.104', '3707'),
    ('.9985', '.105', '.112', '3707'),
)
BOXES = (('.9999', '.030'), ('.99999', '.050'))
RADII = tuple(1 + Q(p) for p in (
    '.006', '.010', '.014', '.018', '.024', '.032', '.045', '.003', '.002',
))
CONJUGATE_SLOPES = tuple(map(Q, ('.30', '.45', '.18', '.22', '.27', '.35', '.40', '.50', '.55', '.58', '.60')))


@lru_cache(maxsize=8192)
def roots(value):
    root = isqrt(value.numerator * ROOT_SCALE**2 // value.denominator)
    lower, upper = Q(root, ROOT_SCALE), Q(root + 1, ROOT_SCALE)
    assert lower**2 <= value < upper**2
    return lower, upper


def rectangle(head_lower, tail_lower):
    product = roots(head_lower * tail_lower)[0]
    deficit = roots((1 - head_lower) * (1 - tail_lower))[1]
    return 2 - 2 * max(0, product - deficit)


def charge_bounds(head_lower, delta_upper, tails_lower, k):
    rho = roots(tails_lower[-1])[0] / k
    radical = roots(1 + rho**2)[1]
    charge = (3 + (radical - rho)**2) * (2 + delta_upper / (k**2 - 1))
    numerator = k * (k + roots(head_lower)[0])
    costs = tuple(numerator / (2 * (k**2 - lo)) for lo in tails_lower)
    return charge, costs


def priced_loss(losses, costs, caps, charge):
    """Return the fractional fill and the smallest minimizing dual price."""
    ratios = tuple(loss / cost for loss, cost in zip(losses, costs, strict=True))
    upper = Q(0)
    for j in sorted(range(len(ratios)), key=ratios.__getitem__, reverse=True):
        capacity = costs[j] * caps[j]
        # At exact saturation, the next positive capacity sets the lower
        # endpoint of the optimal price interval.
        if charge < capacity:
            return upper + ratios[j] * charge, ratios[j]
        upper += ratios[j] * capacity
        charge -= capacity
    return upper, Q(0)


def tail_mass_lower(delta_upper, tail_sum_upper, third_cap):
    cross_cap = 14 - 2 * roots(Q(5))[0]
    return max(0, TAU - 3 - 2 * delta_upper - tail_sum_upper - cross_cap - third_cap)


def directional_credit(r, slopes, delta_upper, third_lower, fourth, fifth, null_mass_lower):
    bl, bh = fourth
    cl, ch = fifth
    tail_sum_upper = bh + ch
    tail_base = (r * (TAU - 3 - 2 * delta_upper - tail_sum_upper)
                 - 2 * (max(0, r - cl) + max(0, r - bl)))
    gain, theta = max(
        ((theta - r) * null_mass_lower
         - theta * tail_sum_upper * (1 - third_lower) / (third_lower - theta), theta)
        for theta in (r, *slopes) if r <= theta < third_lower
    )
    return tail_base + gain, theta


def bisect(cell):
    weights = (3, 1, 2)
    axis = max(range(3), key=lambda i: (cell[i][1] - cell[i][0]) * weights[i])
    lo, hi = cell[axis]
    mid = (lo + hi) / 2
    assert lo < mid < hi
    # Push the high half first so the low half is visited first.
    return tuple(cell[:axis] + (interval,) + cell[axis+1:] for interval in ((mid, hi), (lo, mid)))


def cell_gap(cell, head, delta):
    (tl, th), (bl, bh), (cl, ch) = cell
    al = tl - 2 - bh - ch
    ah = th - 2 + delta - bl - cl
    assert 0 <= cl <= bl <= bh < al <= ah < head
    sl = tl - 2
    sh = th - 2 + delta
    assert 0 < sl <= sh < 1
    third_cap, fourth_cap, fifth_cap = (2 * rectangle(head, lo) for lo in (al, bl, cl))

    f_lower = 2 * (al * (bl + cl) + bl * cl)
    null_mass_lower = tail_mass_lower(delta, bh + ch, third_cap)
    error = 6 * delta + delta * (15 - tl) + 2 * roots(2 * delta * sh * (3 - sh))[1]
    base = f_lower + 8 * (3 - th) - error - BUDGET
    base_losses = tuple(3 - tl + endpoint for endpoint in (ah, bh, ch))
    caps = third_cap, fourth_cap, fifth_cap
    best = None
    prices = [charge_bounds(head, delta, (al, bl, cl), k) for k in RADII]

    # Pay for the two third-to-tail masses at common slope r. Candidates
    # are rational constants within the cell. Any one positive gap suffices.
    for r in dict.fromkeys((cl, bl, Q(0), Q('.15'), Q('.20'), Q('.25'), Q('.30'))):
        if r >= al:
            continue
        tail, _ = directional_credit(
            r, CONJUGATE_SLOPES, delta, al, (bl, bh), (cl, ch), null_mass_lower
        )
        losses = tuple(loss + r for loss in base_losses)
        for charge, costs in prices:
            upper, _ = priced_loss(losses, costs, caps, charge)
            gap = base + tail - upper
            if gap >= MARGIN:
                return gap
            best = gap if best is None else max(best, gap)
    assert best is not None
    return best


def restrict(cell):
    t, (bl, bh), (cl, ch) = cell
    if bh < cl:
        return None
    return t, (max(bl, cl), bh), (cl, min(ch, bh))


def panel(head, fourth_upper, fifth_range):
    delta = 2 * (1 - head)
    stack = [((T_RANGE, (fifth_range[0], fourth_upper), fifth_range), 0)]
    counts = Counter()
    min_gap = None
    max_depth = 0
    leaves = sha256()
    while stack:
        raw, depth = stack.pop()
        cell = restrict(raw)
        if cell is None:
            counts['empty'] += 1
            continue
        gap = cell_gap(cell, head, delta)
        if gap >= MARGIN:
            counts['closed'] += 1
            max_depth = max(max_depth, depth)
            min_gap = gap if min_gap is None else min(gap, min_gap)
            leaves.update((dumps((cell, gap), default=str) + '\n').encode())
            continue

        assert depth < 24, (head, fourth_upper, fifth_range, cell, gap)
        stack.extend((child, depth + 1) for child in bisect(cell))
    assert min_gap is not None and min_gap >= MARGIN
    return dict(head_lower=head, fifth=fifth_range, fourth_upper=fourth_upper,
                counts=dict(counts), max_depth=max_depth,
                margin_floor=Q((min_gap * 10**6).__floor__(), 10**6),
                leaf_digest=leaves.hexdigest())


if __name__ == '__main__':
    results = []
    for head, fourth in BOXES:
        results.append(panel(Q(head), Q(fourth), (Q(0), Q(fourth))))
        print(dumps(results[-1], default=str), flush=True)
    for head, fifth, seam, _ in STRIPS:
        results.append(panel(Q(head), FOURTH, (Q(fifth), Q(seam))))
        print(dumps(results[-1], default=str), flush=True)
