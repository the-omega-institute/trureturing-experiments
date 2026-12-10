"""Exclude the scalar constraints for p5 >= 951029/50000 by exact bisection."""

GRID = 1 << 24
GRID2 = GRID**2
GRID3 = GRID**3
ETA_NUM, ETA_DEN = 1029, 50000
ETA = ETA_NUM * GRID2
UNIT = ETA_DEN * GRID2


def energy_excluded(tl, th, rl, rh, sl):
    # On the monotone region use F(tl, rh). Else separate the three terms.
    if 4 * rh <= GRID - th and 4 * th <= GRID - rh:
        difference = rh - tl
    else:
        difference = max(0, rl - th)
    c2 = (GRID - tl) * rh
    b2 = tl * (GRID - rh)
    den = ETA_DEN * GRID
    bound = ETA + 3 * ETA_DEN * sl**2 + den * difference
    # Equivalent to sqrt(c2) < sqrt(b2) + bound/den, with bound > 0.
    residual = (c2 - b2) * den**2 - bound**2
    return residual < 0 or residual**2 < 4 * b2 * (bound * den)**2


def angle_excluded(tl, sh, u, v, gap):
    # T=tl/GRID and E=sh²/GRID². The projected squares are U=u/gap, V=v/gap.
    e = sh**2
    if tl * GRID <= e or u + v >= gap:
        return False

    gap2 = gap**2
    # Difference of the rational terms before the radical cross terms.
    delta = (tl * GRID2 + e * (GRID - 2 * tl)) * gap2
    delta -= ((u + v) * gap - 2 * u * v) * GRID3
    if delta <= 0:
        return False

    # Both squared cross terms use denominator (GRID³ gap²)².
    left = tl * (GRID - tl) * e * (GRID2 - e) * gap2**2
    right = u * (gap - u) * v * (gap - v) * GRID3**2
    residual = delta**2 - 4 * (left + right)
    return residual > 0 and residual**2 > 64 * left * right


def exclusion(box):
    sl, sh, tl, th, rl, rh = box
    peak = min(sh, max(sl, GRID // 8))
    v = ETA_DEN * (peak * GRID - 4 * peak**2) - ETA
    q_hi = min(th, 2 * th - rl)
    u = ETA_DEN * (q_hi * GRID - 4 * sl**2) - ETA
    if v < 0 or u < 0 or rh <= tl or rl + tl > GRID:
        return 0
    if energy_excluded(tl, th, rl, rh, sl):
        return 1
    gap = UNIT - ETA - 5 * ETA_DEN * sl**2
    if angle_excluded(tl, sh, u, v, gap):
        return 2
    return None


def cover(split_limit=600_000):
    pending = [(0, GRID // 4, 0, GRID // 2, 0, GRID)]
    leaves = [0, 0, 0]
    splits = 0
    while pending:
        box = pending.pop()
        reason = exclusion(box)
        if reason is not None:
            leaves[reason] += 1
            continue

        axis = max(
            (0, 2, 4),
            key=lambda i: (box[i + 1] - box[i]) * (2 if i == 0 else 1),
        )
        lo, hi = box[axis:axis + 2]
        if hi - lo <= 1:
            raise RuntimeError(f"grid exhausted at {box}")
        if splits >= split_limit:
            raise RuntimeError(f"split limit reached at {box}")
        mid = (lo + hi) // 2
        pending.append(box[:axis] + (mid, hi) + box[axis + 2:])
        pending.append(box[:axis] + (lo, mid) + box[axis + 2:])
        splits += 1

    if sum(leaves) != splits + 1:
        raise RuntimeError("incomplete binary cover")
    return (*leaves, splits)


if __name__ == "__main__":
    linear, energy, angular, splits = cover()
    print(f"PASS eta >= 1029/50000: {linear=} {energy=} {angular=} {splits=}")
