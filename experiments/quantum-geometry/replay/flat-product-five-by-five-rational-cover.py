"""Exclude p5 >= 950991/50000 by exact closed-box bisection."""

from fractions import Fraction as Q
from math import isqrt

# This grid represents both thresholds and the outer endpoints exactly.
GRID = 50000 * (1 << 24)
GRID2 = GRID**2
ETA = 991 * (GRID // 50000)
PREVIOUS_ETA = 41 * (GRID // 2000)


def ceil_div(n, d):
    assert n >= 0 and d > 0
    return (n + d - 1) // d


def above_root(n, d=1):
    root = isqrt(n // d)
    return root + (d * root * root < n)


def clipped_sum_sine(a, b):
    # Increasing in each argument, with angle capped at pi/2.
    if a*a + b*b >= GRID2:
        return GRID
    return min(GRID, above_root(a*a*(GRID2-b*b), GRID2)
               + above_root(b*b*(GRID2-a*a), GRID2))


def energy_excluded(tl, th, rl, rh, e, eta):
    # On the monotone region use F(tl, rh). Else separate the three terms.
    if 4 * rh <= GRID - th and 4 * th <= GRID - rh:
        difference = rh - tl
    else:
        difference = max(0, rl - th)
    c = above_root((GRID - tl) * rh)
    b = isqrt(tl * (GRID - rh))
    return c - b - difference < eta + 3 * e


def check_guard_constants():
    assert 64 * ETA >= GRID
    for a, b, delta, d, rho, cap in [
        (Q(1, 750), Q(1, 500), Q(1, 2200), Q(11, 100), Q(31, 1000), Q(27, 50)),
        (Q(1, 3000), Q(1, 2000), Q(1, 9000), Q(55, 1000), Q(15, 1000), Q(3, 5)),
    ]:
        smin, smax = Q(1, 25), Q(1, 20)
        epsilon, h = Q(51, 1000), Q(71, 100)
        assert Q(56, 43)*a < b
        assert Q(3, 10)*(a + Q(9, 8)*4*b*b/(7*smin)) < delta
        assert delta/(smin-smin*smin) < d*d
        assert smax*smax + Q(8, 7)*b*b < epsilon*epsilon
        assert (1+smin-delta-4*epsilon*epsilon-d*d)/2 > h*h
        assert 2*delta < rho*rho and 1-delta/2 > h*h
        lower = h-d/2-epsilon-2*rho
        assert lower > cap
        print(f"minor constants {a} {lower}")


def exclusion(box, eta=ETA, *, concentration=True):
    sl, sh, tl, th, rl, rh = box
    e = sl*sl // GRID
    m = eta + 4*e
    q_hi = min(th, 2*th-rl)
    if sh < m or rh <= tl or rl + tl > GRID or q_hi < m or th <= m:
        return 0
    if energy_excluded(tl, th, rl, rh, e, eta):
        return 1
    gap = GRID - eta - 5*e
    assert gap > 0
    v = min(GRID, above_root((sh-m)*GRID2, gap))
    u = min(GRID, above_root((q_hi-m)*GRID2, gap))
    theta = clipped_sum_sine(v, u)
    angle = clipped_sum_sine(sh, theta)
    if tl*GRID > angle*angle:
        return 2

    # The same physical plane controls the fourth singular value of W.
    t_lower = isqrt(tl*GRID)
    if (25*sl >= GRID and 20*sh <= GRID and 20*v <= 3*GRID
            and 3*angle <= GRID and 6750*(angle-t_lower) <= 8*GRID):
        fourth = clipped_sum_sine(above_root(th*GRID), theta)
        if (50*fourth <= 27*GRID
                or (27000*(angle-t_lower) <= 8*GRID and 5*fourth <= 3*GRID)):
            return 3

    # Bound the retained symmetric corner using the shared completion weights.
    if concentration and sl > 0 and 3*angle <= GRID:
        slack = ceil_div(9*(angle-t_lower), 8)
        border = min(ceil_div(56*slack, 43), ceil_div(3*sh, 4))
        delta = ceil_div(2*v*(slack + ceil_div(9*border*border, 14*sl)), GRID)
        delta = min(delta, sh-m)
        for _ in range(3):
            if delta >= sl:
                break
            border = min(border, delta + ceil_div(delta*delta, 2*(sl-delta)))
            delta = min(delta, ceil_div(2*v*(slack + ceil_div(9*border*border, 14*sl)), GRID))

        deficit = ceil_div(2*sh*delta, GRID-2*sh)
        multiplier = sl - ceil_div(sl*sl, GRID) - above_root(deficit*GRID)
        if multiplier > 0:
            retained = ceil_div(sh*sh, GRID) + ceil_div(8*border*border, 7*GRID)
            missing_mass = min(GRID, ceil_div(delta*GRID, multiplier))
            edge_weight = 2*retained*missing_mass
            if 64*retained <= 15*GRID:
                edge_weight = ceil_div(23*retained*missing_mass, 15)
            residual = min(GRID, above_root(deficit*GRID + edge_weight))
            trial = clipped_sum_sine(residual, theta)
            if tl*GRID > trial*trial:
                return 4
    return None


def cover(split_limit=1_500_000, *, eta=ETA, concentration=True):
    assert 64 * eta >= GRID
    pending = [(0, GRID // 4, 0, GRID // 2, 0, GRID)]
    leaves = [0] * (5 if concentration else 4)
    splits = 0
    while pending:
        box = pending.pop()
        reason = exclusion(box, eta, concentration=concentration)
        if reason is not None:
            leaves[reason] += 1
            continue

        axis = max(
            (4, 2, 0),
            key=lambda i: (box[i + 1] - box[i]) * (3 if i == 0 else 2),
        )
        lo, hi = box[axis:axis + 2]
        if hi - lo <= 1:
            raise RuntimeError(f"grid exhausted at {box} after {splits} splits, leaf counts {leaves}")
        if splits >= split_limit:
            raise RuntimeError(f"split limit reached at {box}")
        mid = (lo + hi) // 2
        pending.append(box[:axis] + (mid, hi) + box[axis + 2:])
        pending.append(box[:axis] + (lo, mid) + box[axis + 2:])
        splits += 1

    if sum(leaves) != splits + 1:
        raise RuntimeError("incomplete binary cover")
    return (*leaves, splits)


def check_regressions():
    # R69's exact scalar survivor and equal-spectrum plane comparison.
    scale = 1 << 32

    def roots(value):
        assert value >= 0
        radicand = value.numerator * scale**2
        lower = isqrt(radicand // value.denominator)
        exact = lower**2 * value.denominator == radicand
        return Q(lower, scale), Q(lower + (not exact), scale)

    def sine_sum_lower(x, y):
        if x*x + y*y >= 1:
            return Q(1)
        return x*roots(1-y*y)[0] + y*roots(1-x*x)[0]

    eta, s, t, r = Q(41,2000), Q(11,250), Q(169,2000), Q(1261,10000)
    e = s*s
    m = eta + 4*e
    gap = 1-eta-5*e
    assert Q(1,64) < eta and 0 < s < Q(1,4)
    assert 0 < t < r < 1-t and m < s and m < 2*t-r
    assert s-e > eta+3*e and gap > 0
    # r0=e, d0=1 realizes the leading-edge scalar with b0=0.
    energy_slack = roots((1-t)*r)[0]-roots(t*(1-r))[1]-(r-t)-(eta+3*e)
    witness_sine = roots((s-m)/gap)[0]
    collision_sine = roots((2*t-r-m)/gap)[0]
    sine_slack = sine_sum_lower(sine_sum_lower(s,witness_sine),collision_sine)-roots(t)[1]
    assert energy_slack > Q(1,10000) and sine_slack > Q(1,10000)
    print('scalar witness certified, floor slacks at 10^-7:',
          int(10**7*energy_slack), int(10**7*sine_slack))

    dimension = 5
    indices = range(dimension)
    I = [[Q(i==j) for j in indices] for i in indices]
    U = [[(Q(1) if i<3 else Q(1,3))*I[i][j] for j in indices] for i in indices]
    good = [[Q(0) for j in indices] for i in indices]
    bad = [[Q(0) for j in indices] for i in indices]
    good[0][1], good[1][0] = -Q(1,2), Q(1,2)
    bad[0][0], bad[1][1] = Q(1,2), -Q(1,2)

    def cross_gram(A,B):
        return [[sum(A[k][i]*B[k][j] for k in indices)
                 for j in indices] for i in indices]

    D = cross_gram(U,U)
    assert [D[i][i] for i in indices] == [1,1,1,Q(1,9),Q(1,9)]
    assert cross_gram(good,good) == cross_gram(bad,bad)
    for W in (good,bad):
        cross = cross_gram(U,W)
        assert sum(cross[i][i] for i in indices) == 0
    G = cross_gram(good,good)
    good_cross = cross_gram(U,good)
    assert all(good_cross[i][j] == -good_cross[j][i] for i in indices for j in indices)
    assert all((I[i][j]-K[i][j]) == 0 if i != j else (I[i][j]-K[i][j]) >= 0
               for K in (D,G) for i in indices for j in indices)
    slope = Q(1,2)
    bad_margin = 1+slope*slope-(U[0][0]+slope*bad[0][0])**2
    assert bad_margin == -Q(5,16)
    print('same spectra and Frobenius coupling, exact bad-plane minor:',bad_margin)

    # The three old tests leave this row, and the fourth test excludes it.
    row = tuple(int(x * GRID) for x in (s, t, r))
    assert all(Q(x, GRID) == y for x, y in zip(row, (s, t, r)))
    box = tuple(x for x in row for _ in range(2))
    assert exclusion(box, PREVIOUS_ETA, concentration=False) == 3
    print("PASS scalar survivor excluded by same-frame fourth-singular-value minor")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_guard_constants()
    check_regressions()
    linear, energy, angular, minor, splits = cover(eta=PREVIOUS_ETA, concentration=False)
    assert (linear, energy, angular, minor, splits) == (804, 280596, 22135, 376080, 679614)
    print(f"PASS eta >= 41/2000: {linear=} {energy=} {angular=} {minor=} {splits=}")
    linear, energy, angular, minor, completion, splits = cover()
    assert (linear, energy, angular, minor, completion, splits) == (802, 78289, 41494, 22389, 30451, 173424)
    print(f"PASS eta >= 991/50000: {linear=} {energy=} {angular=} {minor=} {completion=} {splits=}")
