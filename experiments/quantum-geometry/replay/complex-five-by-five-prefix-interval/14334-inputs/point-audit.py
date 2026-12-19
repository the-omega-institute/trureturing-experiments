"""Verify the R255 local replay and check full-cap consequences at rational points."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path
import runpy
import subprocess
import sys

EVIDENCE = Path(__file__).resolve().parents[3]
R255 = EVIDENCE / "sshx-r255-stronger-certificates.6bSEFjq2/raw14334-coupled-frontier/scratch"
R255_FIXTURE_SHA = "730a34b17548e62af8990d8fc877c06db195a8aca9c79cad7acd10316744dd70"
R255_VERIFIER_SHA = "b50982e817e9876764b83448fee803f302f110aa4fa52ac1b9f03866307d551f"
TRIAL, S = F(7167, 500), F(5427, 20000)
A, GAMMA, D = 3 - TRIAL / 5, F(25, 24), F(1, 20)
B, H = 50 * A**2 / 3, 1 - A - S
SCALE, ROOT_SCALE = 10**12, 10**10
PARTS = 64
POINTS = (
    (F(83, 250), F(0), F(13, 20)),
    (F(83, 250), F(1, 1000), F(57, 100)),
    (F(341, 1000), F(1, 500), F(57, 100)),
)


def lo(x):
    assert x >= 0
    return F(isqrt(x.numerator * ROOT_SCALE**2 // x.denominator), ROOT_SCALE)


def hi(x):
    floor = lo(x)
    return floor if floor**2 == x else floor + F(1, ROOT_SCALE)


def rho(y):
    return F(5, 9) / (3 + F(7, 40) + (B - GAMMA * y**2) / F(21, 20))


def repeat(point):
    return tuple(edge for value in point for edge in (value, value))


def inside(point, bounds):
    return all(bounds[2 * i] <= value <= bounds[2 * i + 1]
               for i, value in enumerate(point))


def preliminary(fixture):
    assert (A, B, H) == tuple(F(fixture["preliminary"][k])
                              for k in ("a_max", "budget_max", "h"))
    c = S * (2 + 1 / (9 * (3 + F(9, 20))))
    defect = B - c * H + c**2 / (4 * GAMMA)
    r_upper = (B - GAMMA * F(59, 500)**2) / c
    assert defect == F(fixture["preliminary"]["defect_upper"])
    assert r_upper == F(fixture["preliminary"]["R_upper"]) < F(13, 25)
    assert F(6, 125) < F(6, 5) * defect < F(49, 1000)
    assert defect < 2 * D * (1 - D - F(13, 25))
    levels = (F(3339, 10000), F(53, 250), S)
    for s in levels:
        assert 0 < s < F(1, 2)
        assert 2 < 3 - A - A / s and 3 + A * (1 / s - 1) < 4
        assert 1 - 5 * A - s > 0
    excesses = []
    for s, y, sign in zip(levels, (F(59, 500), F(111, 250)), (1, -1)):
        c_ref = s * (2 + 1 / (9 * (3 + F(9, 20))))
        assert sign * (c_ref - 2 * GAMMA * y) > 0
        excess = GAMMA * y**2 + c_ref * (1 - A - s - y) - B
        assert excess > 0
        excesses.append(excess)
    assert excesses == [F(row["excess"]) for row in fixture["preliminary"]["reference_checks"]]
    assert F(1, 50) == F(fixture["spread_cut"]) < F(fixture["spread_upper"])
    return c


def independent_cover(evaluate, box, margin, depth_limit):
    rows, floors = [], []
    volume = F(0)
    methods = Counter()
    max_depth = 0
    pending = [(box, 0)]
    while pending:
        cell, depth = pending.pop()
        floor, selected = evaluate(cell)
        if floor > margin:
            assert len(selected) == 8
            assert inside(cell[::2], box) and inside(cell[1::2], box)
            rows.append([*map(str, cell), "coupled with retained r3", str(floor)])
            volume += prod(cell[i + 1] - cell[i] for i in (0, 2, 4))
            floors.append((floor, cell))
            methods.update(selected)
            max_depth = max(max_depth, depth)
            continue
        assert depth < depth_limit
        widths = (cell[1] - cell[0], 2 * (hi(cell[3]) - lo(cell[2])), (cell[5] - cell[4]) / 4)
        axis = max(range(3), key=widths.__getitem__)
        i = 2 * axis
        left, right = cell[i:i + 2]
        mid = ((lo(left) + lo(right)) / 2)**2 if axis == 1 else (left + right) / 2
        assert left < mid < right
        pending.append((cell[:i + 1] + (mid,) + cell[i + 2:], depth + 1))
        pending.append((cell[:i] + (mid,) + cell[i + 1:], depth + 1))
    assert volume == prod(box[i + 1] - box[i] for i in (0, 2, 4))
    floor, worst_cell = min(floors, key=lambda entry: entry[0])
    return {
        "closed_leaves": len(rows),
        "max_depth": max_depth,
        "minimum_cell": list(map(str, worst_cell)),
        "minimum_floor_down_1e12": str(F(floor * SCALE // 1, SCALE)),
        "exact_leaf_sha256": sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest(),
        "small_spread_slice_counts": dict(methods),
    }


def diagonal_first_minor_coefficient(w, f):
    """Pointwise minimum of the normalized sum of the five principal minor squares."""
    if f == 0:
        return 2 + 1 / S + 1 / w
    # Here U=k M_33/sqrt(s), V=k M_44/sqrt(w), and V=-(f ell+s U)/w.
    rows = (
        (1 - S / w, -f / w, 1 / f),
        (1 - S / w, 1 - f / w, F(2)),
        (-S / w, 1 - f / w, 1 / S),
        (F(1), F(1), 1 / w),
    )
    norm_u = sum(weight * u**2 for u, _, weight in rows)
    inner = sum(weight * u * ell for u, ell, weight in rows)
    norm_ell = sum(weight * ell**2 for _, ell, weight in rows)
    assert norm_u > 0
    return norm_ell - inner**2 / norm_u


def bottom_direction_amplitude(q, upper):
    signal = lo((1 - q) * max(0, 1 - q - upper))
    debit = hi(q) * upper / 2
    return max(0, (signal - debit) / (1 - q))


def zero_f_all_slacks(point):
    y, f, q = point
    assert f == 0 and 0 < q < 1
    w = H - y
    m = min(S, w)
    t = F(1, 8) + S + w
    n_plus = 25 * F(99, 100) * S / 8
    surplus = n_plus / t - 1
    assert m > S * D and surplus > 0 and F(1, 8) + 2 * S + D < n_plus
    assert F(1, 20) == D and w <= S

    base = GAMMA * y**2 - B + 2 * S * w
    base += rho(y) * (S * w / 5 + S * w + m * (w + S + surplus * q) / 2)
    delta_credit = 2 * (1 - F(13, 25) - D) - rho(y) * (
        S / 2 + q * (S * surplus + 15 * m * n_plus / (16 * t**2)) / 2
    )
    z_credit = 2 * S + rho(y) * (S / 5 - q * m * n_plus / (2 * t**2))
    spread_credit = F(5, 6) - rho(y) * S / (5 * y)
    assert delta_credit > 0 and z_credit > 0 and spread_credit > 0

    slope = F(2, 5) / y
    cut = F(1, 50)
    x3 = 2 - A - y
    assert 1 <= x3 - slope * cut <= x3 < 2
    large_spread = base + spread_credit * cut
    small_spread = []
    p_min = S * w
    for i in range(PARTS):
        lower = 2 * (1 - q) * F(i, PARTS)
        upper = 2 * (1 - q) * F(i + 1, PARTS)
        gain = min(F(1), lower)
        signal = (x3**2 + (x3 - 1)**2 + (2 * x3 - 1) * gain) / 12
        loss = (4 * x3 - 2 + 2 * gain) * slope / 12
        assert spread_credit >= 3 * rho(y) * p_min * loss
        axis = bottom_direction_amplitude(q, upper)
        small_spread.append(base + rho(y) * p_min * (3 * signal + axis**2 / 2))
    floor = min(large_spread, *small_spread)
    assert floor > 0
    return {
        "large_spread_floor_down_1e12": int(large_spread * SCALE // 1),
        "small_spread_floor_down_1e12": int(min(small_spread) * SCALE // 1),
        "all_slacks_floor_down_1e12": int(floor * SCALE // 1),
    }


def point_cap(point, c, evaluate):
    y, f, q = point
    # Fix a=A, delta=z=Delta=0. Then the squared spectrum is (1,1,s,w,f).
    r, w, p = H - y, H - y - f, S * (H - y - f)
    spectrum = (F(1), F(1), S, w, f)
    assert 0 <= f <= w <= S < 1 and 0 <= q <= 1 - f
    assert F(59, 500) <= y <= F(111, 250) and r < F(13, 25)
    for level in (F(3339, 10000), F(53, 250), S):
        c_level = level * (2 + 1 / (9 * (3 + F(9, 20))))
        assert GAMMA * y**2 + c_level * (1 - A - level - y) <= B
    defect = 2 + r**2 - sum(x**2 for x in (F(1), F(1), w, f))
    assert defect == 2 * f * w
    preliminary_excess = GAMMA * y**2 - B + defect + c * r
    assert preliminary_excess < 0
    old_floor, _ = evaluate(repeat(point))
    assert old_floor < 0

    e4 = sum(prod(subset) for subset in combinations(spectrum, 4))
    m = min(S, w)
    first_off_diagonal = S * w + m * (w + S - q) / 2 + (m - S * w) * lo(f)
    first_principal = p * q * diagonal_first_minor_coefficient(w, f) / 4
    base = GAMMA * y**2 - B + defect + 2 * S * r
    base += rho(y) * (e4 / 5 + first_off_diagonal + first_principal)

    b = q / (1 - f)
    shift = f * b
    x = 3 - A - y - f
    xi = x - q
    x3 = x - 1
    assert F(3, 2) <= xi <= 3 and 1 <= x3 < 2
    assert 4 - x + 1 >= 2 * q
    inv = hi(1 / m)
    k = hi(f)
    kernel_trace = hi((1 - w) / w) * abs(S - w) / S
    full_trace = kernel_trace + k * hi(q) / S
    theta3 = k * (inv + hi(F(3, 5)) * kernel_trace)
    theta4 = k * (inv + hi(F(1, 2)) * full_trace)
    full_weight = p / (1 - q / 3 + q**2 / 21)

    gains, used = [], Counter()
    for i in range(PARTS):
        lower = 2 * (1 - b) * F(i, PARTS)
        upper = 2 * (1 - b) * F(i + 1, PARTS)
        gain = min(F(1), lower + 2 * shift)
        h3 = (x3**2 + (x3 - 1)**2 + (2 * x3 - 1) * gain) / 12
        c3 = ((3 - x3)**2 + (2 - x3)**2 + (2 * x3 - 5) * gain) / 12
        assert h3 > 0 and c3 > 0
        ceiling3 = c3 if theta3 <= 1 and theta3**2 * h3 <= c3 else (
            ((3 - x3)**2 + 1 + (2 - x3)**2) / 12
        )
        amplitude = max(0, lo(h3) - theta3 * hi(ceiling3))
        kernel_floor = F(3, 5) * p * amplitude**2
        if f == 0:
            # The monomial along e is orthogonal to the entire kernel restriction.
            kernel_floor += p * bottom_direction_amplitude(q, upper)**2 / 10
        candidates = [(kernel_floor, "kernel plus bottom direction" if f == 0 else "kernel")]

        full_r = 4 - x
        h4 = (xi**2 + 2 * (xi - 2) + b**2 + b * lower) / 20
        c4 = ((4 - xi)**2 + b**2 + b * lower) / 20
        s_lo, s_hi = lower + 2 * shift, upper + 2 * shift
        assert 0 <= s_lo <= s_hi <= 2 * (1 - q)
        # Bound the concave quadratic over the exact slice, including its vertex.
        peak = (full_r + 1 - q) * (1 - q) / q
        arg = min(max(s_lo, peak), s_hi)
        quadratic = (full_r + 1 - q) * arg - q * arg**2 / (2 * (1 - q))
        brackets = [(full_r**2 + shift * upper + shift**2 + quadratic, F(1))]
        for lam in (F(1, 2), F(1), F(3, 2)):
            bracket = full_r**2 + full_r * s_hi + s_hi**2 / (4 * lam)
            bracket += (1 + lam) * (shift * upper + shift**2)
            brackets.append((bracket, 1 + lam))
        for bracket, lambda_plus in brackets:
            factor = lambda_plus / 6
            derivative = hi(max(q * factor, 120 * factor**2 * q * h4 / bracket))
            derivative += theta4 * hi(max(1, h4 / c4))
            if derivative <= 1:
                amp = max(0, lo(h4) - hi(q * bracket / 120) - theta4 * hi(c4)
                          - k * hi(q / 10) * full_trace)
                candidates.append((full_weight * amp**2, "full-space"))
        floor, method = max(candidates)
        used[method] += 1
        gains.append(floor)
    excess = base + 5 * rho(y) * min(gains)
    return {
        "point_y_f_q": point,
        "a_delta_z_Delta": (A, F(0), F(0), F(0)),
        "crossing_spectrum": spectrum,
        "preliminary_excess_up_1e12": -int((-preliminary_excess * SCALE) // 1),
        "r255_evaluator_up_1e12": -int((-old_floor * SCALE) // 1),
        "exact_slack_first_minor_floor_down_1e12": int((first_off_diagonal + first_principal) * SCALE // 1),
        "exact_slack_cap_floor_down_1e12": int(excess * SCALE // 1),
        "deficit_slice_methods": dict(used),
    }


def main():
    assert __debug__
    fixture_path = R255 / "exact.json"
    prior = R255 / "verify.py"
    assert sha256(fixture_path.read_bytes()).hexdigest() == R255_FIXTURE_SHA
    assert sha256(prior.read_bytes()).hexdigest() == R255_VERIFIER_SHA
    fixture = json.loads(fixture_path.read_bytes())
    assert (F(fixture["trial"]), F(fixture["crossing"])) == (TRIAL, S)
    c = preliminary(fixture)
    if "--replay-r255" in sys.argv:
        raw = subprocess.check_output([sys.executable, "-IBS", str(prior)], cwd=R255.parent)
        assert raw == fixture_path.read_bytes()
    src = runpy.run_path(str(prior))
    _, old, new = src["load"]()
    point = repeat(tuple(map(F, fixture["comparison"]["point_y_f_q"])))
    old_floor, _ = old["coupled_floors"](point)
    new_floor, methods = new["coupled_floors"](point)
    assert len(methods) == 8
    assert -F((-old_floor * SCALE) // 1, SCALE) == F(fixture["comparison"]["original_floor_rounded_up"])
    assert F(new_floor * SCALE // 1, SCALE) == F(fixture["comparison"]["new_floor_rounded_down"])

    margin = F(fixture["working_margin"])
    assert margin == F(1, 10**7)
    boxes, covers = [], []
    for row in fixture["closed_boxes"]:
        box = tuple(map(F, row["root_y_f_q"]))
        assert box[3] + box[5] < 1
        assert min(S, H - box[1] - box[3]) > S * D
        n_plus = 25 * F(99, 100) * S / 8
        assert F(1, 8) + 2 * S + D + F(9, 4) * box[3] < n_plus
        assert F(1, 8) + S + H - box[0] + F(5, 4) * box[3] < n_plus
        cover = independent_cover(new["coupled_floors"], box, margin, 16)
        assert all(value == row[key] for key, value in cover.items())
        covers.append({"box_y_f_q": box, **cover})
        boxes.append(box)
    base_box = tuple(map(F, fixture["r254_box"]))
    assert inside(base_box[::2], boxes[0]) and inside(base_box[1::2], boxes[0])
    assert all(boxes[0][i] < base_box[i] if i % 2 == 0 else base_box[i] < boxes[0][i]
               for i in (0, 1, 3, 4, 5))
    checks = []
    for witness in POINTS:
        assert not any(inside(witness, box) for box in boxes)
        checked = point_cap(witness, c, new["coupled_floors"])
        assert checked["exact_slack_cap_floor_down_1e12"] > 0
        checks.append(checked)
    all_slacks = zero_f_all_slacks(POINTS[0])
    print(json.dumps({
        "trial": TRIAL,
        "crossing": S,
        "r255_fixture_sha256": R255_FIXTURE_SHA,
        "r255_verifier_sha256": R255_VERIFIER_SHA,
        "preliminary": fixture["preliminary"],
        "comparison": fixture["comparison"],
        "independent_closed_covers": covers,
        "scalar_points_outside_union": checks,
        "zero_f_point_all_slacks": {"point_y_f_q": POINTS[0], **all_slacks},
    }, default=str, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
