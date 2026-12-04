#!/usr/bin/env python3
"""Certify finite-angle overlap and logarithmic clock minima for right joins."""
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


folder = Path(__file__).parent
baseline = run_path(str(folder / "short-orthogonal-clock-minimax.py"))
Interval = baseline["Interval"]
Jet = baseline["Differentiable"]
SCALE = baseline["SCALE"]
ZERO = baseline["ZERO"]
ONE = baseline["ONE"]
C_RANGE = Interval(997_000_000_000, SCALE)
E_RANGE = Interval(536_800_000_000, 538_300_000_000)
X_RANGE = Interval(232_000_000_000, 238_000_000_000)
COORDINATE_LOWER = -540_300_000_000
FOUR_STEP_LIMIT = 538_500_000_000
SIGNS = (1, -1, 1, 1)
REVERSE = (1, 1, -1, 1)
COEFFICIENT_BOX = (
    Interval(460_000_000_000, 560_000_000_000),
    Interval(460_000_000_000, 560_000_000_000),
    Interval(150_000_000_000, 315_000_000_000),
    Interval(-560_000_000_000, -460_000_000_000),
)


def variable(value, index, dimension):
    return Jet(value, tuple(ONE if j == index else ZERO for j in range(dimension)))


def inverse(variable):
    value = variable.value.reciprocal()
    return Jet(value, tuple(-(derivative * value * value) for derivative in variable.derivatives))


def lift(variable, sign):
    value = variable.value.missing_circle_coordinate(sign)
    inverse_value = value.reciprocal()
    return Jet(value, tuple(-(variable.value * derivative * inverse_value) for derivative in variable.derivatives))


def blocks(c, a, t, zero):
    c2 = c * c
    c3 = c2 * c
    b = [t[i] * t[i + 1] for i in range(3)]
    d = [a[i] * a[i + 2] - a[i + 1] * t[i] * t[i + 2] for i in range(2)]
    p = a[3] * b[0] + t[3] * (a[2] * a[1] * t[0] + t[2] * a[0])
    cross0 = a[0] * a[2]
    cross1 = a[1] * a[3]
    far = a[0] * a[3] + a[0] * b[2] + a[3] * b[0]
    four = [c * (a[i] + a[i + 1]) + b[i] for i in range(3)]
    five = [
        c2 * sum(a[i:i + 3], zero) + c * (b[i] + b[i + 1])
        + d[i] + (c * a[i] - a[i]) * a[i + 2]
        for i in range(2)
    ]
    six = (
        c3 * sum(a, zero)
        + c2 * (cross0 + cross1 + a[0] * a[3] + sum(b, zero))
        + c * (-cross0 - cross1 + a[0] * b[2] + a[3] * b[0] + sum(d, zero))
        + p - far
    )
    return four, five, six


def active(c_value, e_value, x_value, logarithmic):
    c, e, x = (variable(value, i, 3) for i, value in enumerate((c_value, e_value, x_value)))
    zero, one = Jet(ZERO, (ZERO,) * 3), Jet(ONE, (ZERO,) * 3)
    c2 = c * c
    c3 = c2 * c
    R = inverse(one - (one - c2) * inverse(c3) * e) if logarithmic else one
    a = (e, e, x, -(R * e))
    t = tuple(lift(value, sign) for value, sign in zip(a, SIGNS, strict=True))
    four, five, full = blocks(c, a, t, zero)
    target_f = R * c2 * e if logarithmic else e
    target_g = c3 * e if logarithmic else e
    return R, four, five[1], five[0] + target_f, full - target_g


def has_sign(bounds, positive):
    return bounds.low > 0 if positive else bounds.high < 0


def point(value):
    return Interval(value, value)


def certify_active(c_range, logarithmic):
    _, _, _, f, g = active(c_range, E_RANGE, X_RANGE, logarithmic)
    assert g.derivatives[1].low > 0
    assert g.derivatives[2].low > 0
    assert (f.derivatives[1] * g.derivatives[2] - f.derivatives[2] * g.derivatives[1]).low > 0

    for upper in (False, True):
        endpoint = X_RANGE.high if upper else X_RANGE.low
        e_endpoint = E_RANGE.low if upper else E_RANGE.high
        _, _, _, _, bound = active(c_range, point(e_endpoint), point(endpoint), logarithmic)
        assert has_sign(bound.value, upper)

    for upper in (False, True):
        endpoint = E_RANGE.high if upper else E_RANGE.low
        e = point(endpoint)
        low, high = X_RANGE.low, X_RANGE.high
        # Tighten two separate endpoint enclosures for every permitted c.
        left_high = high
        while left_high - low > 1:
            middle = (left_high + low) // 2
            _, _, _, _, value = active(c_range, e, point(middle), logarithmic)
            if value.value.high < 0:
                low = middle
            else:
                left_high = middle
        right_low = X_RANGE.low
        while high - right_low > 1:
            middle = (right_low + high) // 2
            _, _, _, _, value = active(c_range, e, point(middle), logarithmic)
            if value.value.low > 0:
                high = middle
            else:
                right_low = middle
        _, _, _, bound, _ = active(c_range, e, Interval(low, high), logarithmic)
        assert has_sign(bound.value, upper)

    R, four, other_five, _, _ = active(c_range, E_RANGE, X_RANGE, logarithmic)
    c, e = c_range, E_RANGE
    for block, exponent in [*((value, 1) for value in four), (other_five, 2)]:
        lower = ((c if exponent == 1 else c * c) * e * R.value) if logarithmic else e
        upper = ((c if exponent == 1 else c * c) * e) if logarithmic else e
        assert (block.value + lower).low > 0
        assert (upper - block.value).low > 0
    assert X_RANGE.low > 0 and X_RANGE.high < E_RANGE.low
    assert (R.value * E_RANGE).high < -COORDINATE_LOWER
    assert (c * R.value * E_RANGE).high < FOUR_STEP_LIMIT
    assert (c * c * c).low > E_RANGE.high  # c²R <= 1 when E <= c³.


def derivative_test(coordinates):
    c = Jet(C_RANGE, (ZERO,) * 4)
    a = tuple(variable(coord, i, 4) for i, coord in enumerate(coordinates))
    b = tuple(lift(value, sign) for value, sign in zip(a, SIGNS, strict=True))
    _, five, full = blocks(c, a, b, Jet(ZERO, (ZERO,) * 4))
    df = five[0].derivatives
    dg = full.derivatives
    return (
        all(df[i].low > 0 for i in (0, 1, 2))
        and all(dg[i].low > 0 for i in (2, 3))
        and all((dg[i] * df[2] - dg[2] * df[i]).high < 0 for i in (0, 1))
    )


def certify_broad_box():
    pending = [COEFFICIENT_BOX]
    visits = 0
    while pending:
        box = pending.pop()
        visits += 1
        if derivative_test(box):
            continue
        index = max(range(4), key=lambda i: box[i].high - box[i].low)
        low, high = box[index].low, box[index].high
        assert high > low + 1 and visits < 100_000
        midpoint = (low + high) // 2
        for half in (Interval(low, midpoint), Interval(midpoint, high)):
            pending.append(box[:index] + (half,) + box[index + 1:])
    print(f"Finite-c derivative sign certificate covered {visits:,} boxes.")


def finite_bounds(c, a, t):
    four, five, six = blocks(ONE, a, t, ZERO)
    b = [t[i] * t[i + 1] for i in range(3)]
    d = [a[i] * a[i + 2] - a[i + 1] * t[i] * t[i + 2] for i in range(2)]
    cross0 = a[0] * a[2]
    cross1 = a[1] * a[3]
    difference = c - ONE
    four = [four[i] + difference * (a[i] + a[i + 1]) for i in range(3)]
    five = [
        five[i] + difference * (
            (c + ONE) * sum(a[i:i + 3], ZERO) + b[i] + b[i + 1] + a[i] * a[i + 2]
        )
        for i in range(2)
    ]
    six = six + difference * (
        (c * c + c + ONE) * sum(a, ZERO)
        + (c + ONE) * (cross0 + cross1 + a[0] * a[3] + sum(b, ZERO))
        - cross0 - cross1 + a[0] * b[2] + a[3] * b[0] + sum(d, ZERO)
    )
    return (*four, *five, six)


def certify_finite_localization():
    boxes = {SIGNS: COEFFICIENT_BOX, REVERSE: COEFFICIENT_BOX[::-1]}
    cut = E_RANGE.high
    total = 0
    for tail in product((1, -1), repeat=3):
        signs = (1, *tail)
        target = boxes.get(signs)
        pending = [(Interval(COORDINATE_LOWER, cut),) * 4]
        while pending:
            box = pending.pop()
            total += 1
            tangent = tuple(
                value.missing_circle_coordinate(sign)
                for value, sign in zip(box, signs, strict=True)
            )
            values = finite_bounds(C_RANGE, box, tangent)
            if any(value.disjoint_from_symmetric(FOUR_STEP_LIMIT if i < 3 else cut)
                   for i, value in enumerate(values)):
                continue
            if target and all(x.inside(y) for x, y in zip(box, target, strict=True)):
                continue
            index = max(range(4), key=lambda i: box[i].high - box[i].low)
            low, high = box[index].low, box[index].high
            assert high > low + 1
            mid = (low + high) // 2
            for half in (Interval(low, mid), Interval(mid, high)):
                pending.append(box[:index] + (half,) + box[index + 1:])
    print(f"Finite localization at 0.5383 covered {total:,} boxes.")


def certify_five():
    c_low = Fraction(99, 100)
    lower = Fraction(2, 5)
    upper = Fraction(447, 1000)
    outer = Fraction(9, 20)
    assert c_low**2 > (5 + Fraction(9, 4)) / 8  # sqrt(5) < 9/4.
    assert 5 * upper**2 < 1
    assert c_low**2 * (1 - outer**2) > outer**2
    assert 2 * c_low * (1 - outer**2) > 3 * outer + outer**3
    assert 2 * c_low * (1 - lower**2) > 3 * lower + lower**2 + lower**3
    for limit, endpoint, sign in ((lower, 1, -1), (upper, c_low, 1)):
        assert 6 * limit * c_low + 3 * limit**2 - 2 > 0
        assert sign * ((endpoint + limit)**3 - endpoint**3 - 2 * endpoint) > 0
    assert (2 * c_low + 1) * lower + lower**2 - 1 > 0
    assert upper + upper**2 - 1 < 0

    c_low = Fraction(997, 1000)
    lower = Fraction(44, 100)
    upper = Fraction(445, 1000)
    R_high = Fraction(1003, 1000)
    outer = R_high * upper
    k_max = (1 - c_low**2) / c_low**3
    assert 1 / (1 - k_max * upper) < R_high
    assert outer < Fraction(447, 1000)
    assert (3 - c_low**2) / c_low**4 < Fraction(204, 100)
    assert (
        3 * lower**2 + 6 * c_low * lower - 2 + 2 * c_low * lower
        - upper**2 * R_high**2 * Fraction(204, 100)
    ) > 0

    def root_function(c, e):
        k = (1 - c**2) / c**3
        return e**3 + 3 * c * e**2 + (3 * c**2 - 1) * e - 2 * c + c**2 * e / (1 - k * e)

    assert root_function(Fraction(1), lower) < 0 < root_function(c_low, upper)
    small_outer = Fraction(402, 1000)
    assert Fraction(2, 5) * R_high < small_outer
    assert 3 * small_outer + small_outer**2 + small_outer**3 < 2 * c_low * (1 - small_outer**2)
    assert 1 - outer**2 > Fraction(4, 5)**2
    assert (R_high**2 - 1) / Fraction(8, 5) < Fraction(1, 200)
    assert 2 * c_low * (c_low - outer) > 1
    assert c_low**2 - 1 + Fraction(2, 5)**2 > Fraction(3, 20)
    assert 2 * c_low * lower + lower**2 - 1 > 0
    assert upper + upper**2 - 1 < 0
    print("Five-leg rational endpoint and derivative bounds certified.")


if __name__ == "__main__":
    certify_five()
    for logarithmic in (False, True):
        print("logarithmic" if logarithmic else "overlap")
        step = 10_000_000
        for begin in range(C_RANGE.low, C_RANGE.high, step):
            certify_active(Interval(begin, begin + step), logarithmic)
        print("All active roots and inactive constraints certified.")
    certify_broad_box()
    certify_finite_localization()
