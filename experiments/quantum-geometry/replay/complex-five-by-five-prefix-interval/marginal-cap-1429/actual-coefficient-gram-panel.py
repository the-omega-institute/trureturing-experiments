"""Directed rational certificate for the coefficient-Gram refinement."""
from fractions import Fraction as Q
from hashlib import sha256
from json import dumps
from pathlib import Path
from runpy import run_path

directional = run_path(str(Path(__file__).with_name("adjacent-central-continuity.py")))
TAU = directional["TAU"]
Y_MIN = directional["Y_MIN"]
T_RANGE = directional["T_RANGE"]
BUDGET = directional["BUDGET"]
roots = directional["roots"]
rectangle = directional["rectangle"]
charge_bounds = directional["charge_bounds"]
priced_loss = directional["priced_loss"]
tail_mass_lower = directional["tail_mass_lower"]
directional_credit = directional["directional_credit"]
bisect = directional["bisect"]

Y_MAX = Q(".306")
Z_MIN, Z_MAX = Q(".055"), Q(".065")
HEAD = Q(".9995"), Q(".9998")
DELTA_MAX = 2 * (1 - HEAD[0])
FOURTH = Q(".040"), Q(".137")
FIFTH = Q(".020"), Q(".040")
Q_CAP = Q(5, 8) * (2 * Y_MAX * Z_MAX - Z_MAX**2)
MARGIN = Q(".01")
K = Q("1.018")
R_VALUES = tuple(map(Q, ("0", ".075", ".1", ".125", ".15", ".175", ".2")))
THETA_VALUES = tuple(map(Q, (".18", ".22", ".27", ".30", ".35", ".40", ".45", ".5")))


def gram_error(delta, tau, trace, gram_cap):
    head_norm_sq = (2 - delta) * delta
    return delta * (6 + tau - trace) + 2 * (head_norm_sq + roots(head_norm_sq * gram_cap)[1])


def panel_gap(cell):
    (tl, th), (bl, bh), (cl, ch) = cell
    al = tl - 1 - HEAD[1] - bh - ch
    ah = th - 2 * HEAD[0] - bl - cl
    assert 0 <= cl <= ch <= bl <= bh < al <= ah < HEAD[0]
    assert 0 < tl - 2 <= th - 2 + DELTA_MAX < 1
    caps = tuple(2 * rectangle(HEAD[0], lo) for lo in (al, bl, cl))
    charge, costs = charge_bounds(HEAD[0], DELTA_MAX, (al, bl, cl), K)

    # F_0 >= 2 e_2(x_3,x_4,x_5) because s<1.
    f_lower = 2 * (al * (bl + cl) + bl * cl)
    m_lower = tail_mass_lower(DELTA_MAX, bh + ch, caps[0])
    error = gram_error(DELTA_MAX, 15, tl, Q_CAP)
    base = f_lower + 8 * (3 - th) - error - BUDGET

    best = None
    for r in dict.fromkeys((cl, bl, *R_VALUES)):
        assert 0 <= r < al
        tail, theta = directional_credit(
            r, THETA_VALUES, DELTA_MAX, al, (bl, bh), (cl, ch), m_lower
        )
        weights = tuple(3 - tl + x + r for x in (ah, bh, ch))
        upper, p = priced_loss(weights, costs, caps, charge)
        candidate = (base + tail - upper, r, theta, p)
        if best is None or candidate > best:
            best = candidate
    return best


def panel_receipt():
    assert T_RANGE == (TAU / 5 - Y_MAX + Z_MIN, TAU / 5 - Y_MIN + Z_MAX)
    delta_min = 1 - HEAD[1]
    s_min = T_RANGE[0] - 2
    assert s_min*(3-s_min) > Q('1.2')**2
    assert (2-delta_min)*delta_min > Q('.0199')**2
    assert (2-DELTA_MAX)*DELTA_MAX < Q('.045')**2 and Q_CAP < Q('.15')**2
    error_gain_floor = Q('.039')
    assert 2*Q('.0199')*(Q('1.2')-Q('.045')-Q('.15')) > error_gain_floor
    stack = [((T_RANGE, FOURTH, FIFTH), 0)]
    digest = sha256()
    count, max_depth, min_gap = 0, 0, None
    while stack:
        cell, depth = stack.pop()
        gap, r, theta, p = panel_gap(cell)
        if gap >= MARGIN:
            count += 1
            max_depth = max(max_depth, depth)
            min_gap = gap if min_gap is None else min(min_gap, gap)
            digest.update((dumps((cell, gap, r, theta, p), default=str) + "\n").encode())
            continue
        assert depth < 24, (cell, gap)
        stack.extend((child, depth + 1) for child in bisect(cell))
    assert count and min_gap >= MARGIN
    return dict(head=HEAD, fourth=FOURTH, fifth=FIFTH, trace=T_RANGE, k=K,
                gram_cross_square_cap=Q_CAP, budget=BUDGET, cells=count, max_depth=max_depth,
                error_gain_floor=error_gain_floor,
                margin_floor=Q((min_gap * 10**6).__floor__(), 10**6),
                leaf_sha256=digest.hexdigest())


def rectangle_lower(head, tail):
    product = roots(head * tail)[1]
    deficit = roots((1 - head) * (1 - tail))[0]
    return 2 - 2 * max(0, product - deficit)


def all_radius_charge(head, tails, masses, delta, minimum_slack):
    """Certify the scalar charge at every k > 1 using v = 1/k."""
    c = tails[-1]
    # On [lo,hi], the trace costs increase with v. The first factor of E
    # decreases and the second increases, so their directed endpoint product
    # is a lower bound even on the last interval that ends at v=1.
    d_h_upper, d_c_upper = roots(head)[1], roots(c)[1]
    count, max_depth, min_slack = 0, 0, None
    digest = sha256()
    stack = [(Q(0), Q(1), 0)]
    while stack:
        lo, hi, depth = stack.pop()
        lhs_upper = sum(n_j*(1+d_h_upper*hi)/(2*(1-j*hi**2))
                        for j,n_j in zip(tails, masses, strict=True))
        rho_upper = d_c_upper*hi
        radical_difference = roots(1+rho_upper**2)[0]-rho_upper
        assert radical_difference > 0 and lo < 1
        rhs_lower = (3+radical_difference**2)*(2+delta*lo**2/(1-lo**2))
        slack = rhs_lower-lhs_upper
        if slack >= minimum_slack:
            count += 1
            max_depth = max(max_depth, depth)
            min_slack = slack if min_slack is None else min(min_slack, slack)
            digest.update((dumps((lo, hi, slack), default=str) + "\n").encode())
            continue
        assert depth < 24, (lo,hi,slack)
        mid = (lo+hi)/2
        stack.extend(((mid,hi,depth+1), (lo,mid,depth+1)))

    return count, max_depth, min_slack, digest.hexdigest()


def witness_receipt():
    y, z = Y_MIN, Q(".060")
    h = HEAD[0]
    a, b, c = map(Q, (".525", ".08", ".02"))
    x = (h, h, a, b, c)
    t, delta, u = sum(x), 2*(1-h), b+c
    assert t == TAU/5-y+z
    assert 1 > x[0] == x[1] > a > b > c > 0
    assert Z_MIN <= z <= Z_MAX and FOURTH[0] <= b <= FOURTH[1] and FIFTH[0] <= c <= FIFTH[1]
    assert h < Q(".9999") and c < Q(".05")
    assert HEAD[1] < Q(".9999") and FIFTH[1] < Q(".05")
    n = tuple(map(Q, (".435", "2.95", "3.52")))
    m = Q(".497")
    for j, n_j in zip((a,b,c), n, strict=True):
        assert n_j < 2 * rectangle_lower(h, j)

    # An upper enclosure of M_* uses the lower #3707 rectangle V_3.
    v3_lower = 2 * rectangle_lower(h, a)
    m_star_upper = max(0, TAU - 3 - 2*delta - u - (14-2*roots(Q(5))[1]) - v3_lower)
    assert m >= m_star_upper
    assert m <= 4-u

    count, max_depth, min_slack, leaf_sha256 = all_radius_charge(
        h, (a, b, c), n, delta, Q(".001")
    )

    # Check the leading-two scalar lower bound with the same witness latitude.
    leading_pooled = 4 + sum(n)
    physical_budget = BUDGET * Q(2, 15)
    gamma = 2-Q(4,25)*(3+Q(25,2)*physical_budget)
    lam = Q(1,10)+gamma/180
    leading_floor = 2*TAU-18-3*physical_budget/(2*lam)
    assert leading_pooled > leading_floor > 0

    # Upper bound R449 (1) over all r,theta for the fixed scalar mass data.
    # The r part attains its unrestricted maximum at r=b.
    s = a+b+c
    alpha = TAU-3-2*delta-u-sum(n)-m
    assert 2 < alpha < 4
    r_upper = b*alpha-2*(b-c)
    penalty = u*(1-a)
    theta_upper = a*m+penalty-2*roots(a*penalty*m)[0]
    f0 = 2*(a*u+b*c+delta*(1-s)+(1-h)**2)
    old_error_lower = delta*(6+TAU-t) + 2*roots((2-delta)*delta*s*(3-s))[0]
    old_lhs_upper = (f0+8*(3-t)-old_error_lower+r_upper+theta_upper
                     - sum((3-t+j)*n_j for j,n_j in zip((a,b,c),n,strict=True)))
    assert old_lhs_upper < Q(".129") < BUDGET

    # Isolate the improvement at the exact same directional price.
    r, theta = Q(".125"), Q(".30")
    charge, costs = charge_bounds(h, delta, (a, b, c), K)
    weights = tuple(3-t+j+r for j in (a,b,c))
    p = weights[0]/costs[0]
    caps = tuple(2 * rectangle(h, j) for j in (a, b, c))
    upper = p*charge + sum(max(0,w-p*cost)*V
                           for w,cost,V in zip(weights,costs,caps,strict=True))
    m_lower = tail_mass_lower(delta, u, caps[0])
    assert 0 <= r <= theta < a
    tail, selected_theta = directional_credit(r, (theta,), delta, a, (b, b), (c, c), m_lower)
    assert selected_theta == theta
    q_actual_upper = Q(5,8)*(2*y*z-z*z)
    new_error_upper = gram_error(delta, TAU, t, q_actual_upper)
    new_gap = f0+8*(3-t)-new_error_upper+tail-upper-BUDGET
    assert new_gap > Q(".05")
    return dict(y=y, z=z, tau=TAU, delta=delta, x=x,
                scalar_N=n, scalar_M=m, z_head_pair_mass=0, scalar_spread_gap=0,
                leading_trace=leading_pooled, leading_floor=leading_floor,
                all_radius_cells=count, all_radius_max_depth=max_depth,
                all_radius_slack_floor=Q((min_slack*10**6).__floor__(), 10**6),
                all_radius_leaf_sha256=leaf_sha256,
                old_r449_lhs_upper=Q((old_lhs_upper*10**6).__ceil__(),10**6),
                budget=BUDGET, new_r449_gap_floor=Q((new_gap*10**6).__floor__(),10**6),
                new_r449_witness_k=K, new_r449_witness_r=r, new_r449_witness_theta=theta)


if __name__ == "__main__":
    print(dumps(dict(panel=panel_receipt(), witness=witness_receipt()), default=str, indent=2))
