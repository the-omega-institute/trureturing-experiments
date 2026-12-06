"""Replay the unique pole optimum, its minimizing rolls and its noise sublevel."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

import mpmath as mp


def check_derivative_constants():
    speed = Fraction(8, 5)
    for value, derivative, second_bound in (
        (Fraction(64, 25), Fraction(16, 5), 32),
        (Fraction(12, 25), Fraction(8, 5), 12),
    ):
        bound = 2 + 2 * derivative * speed + 2 * value + 2 * value * speed**2
        assert bound < second_bound
    assert Fraction(16, 5) + Fraction(64, 25) * speed < 8
    assert 1 - 8 * Fraction(1, 1024) == Fraction(127, 128)
    assert 2 * 1024 * Fraction(127, 128) == 2032


def check_roots(k, lam, r, panel, *, check_noise=False):
    diagonal = mp.sqrt(mp.mpf("0.5"))

    def pieces(x, y):
        T, h, q = x**2 + y**2, x + y, x - y
        A, P = (h - r) * h / T, (h - r) * q / T
        B = mp.sqrt((T - 1) * (k**2 - T)) / k
        return T, h, q, A, P, B

    def corner(x, y):
        _, h, _, A, P, B = pieces(x, y)
        return (1 + lam) * (h - r) + lam * r * (A - P * B)

    def slope(x, y):
        T, h, q, A, P, B = pieces(x, y)
        A_prime = (2 * h - r - 2 * y * A) / T
        P_prime = (r - 2 * y - 2 * y * P) / T
        B_prime = y * (k**2 + 1 - 2 * T) / (k**2 * B)
        return 1 + lam + lam * r * (A_prime - P_prime * B - P * B_prime)

    def aligned_gap(x):
        h = x + mp.sqrt(1 - x**2)
        return (h - r) * (1 + lam * (1 + r * h)) - 2 * x

    def bisect_down(function, lo, hi, count=152):
        for _ in range(count):
            mid = (lo + hi) / 2
            if function(mid) > 0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    x_A = bisect_down(aligned_gap, diagonal, mp.mpf("0.8"))

    def stationary_y(x):
        lo, hi = mp.sqrt(1 - x**2), min(x, mp.sqrt(k**2 - x**2))
        return bisect_down(lambda y: -slope(x, y), lo, hi, count=185)

    def capped_gap(x):
        return corner(x, stationary_y(x)) - 2 * x

    assert capped_gap(x_A) < 0
    x = bisect_down(capped_gap, diagonal, x_A, count=125)
    y = stationary_y(x)
    T, _, _, _, _, B = pieces(x, y)
    assert diagonal < x < x_A and 1 < T < min(k**2, 2 * x**2)
    assert abs(corner(x, y) - 2 * x) < mp.mpf("1e-35")
    assert abs(slope(x, y)) < mp.mpf("1e-20")
    B_prime = y * (k**2 + 1 - 2 * T) / (k**2 * B)
    assert B_prime >= 2032 and mp.diff(lambda value: slope(x, value), y) > 0
    check_minimizers(x, y, T, B, lam, r, panel)
    angle = 2 * mp.asin(mp.sqrt((T - 1) / (k**2 - 1)))
    print(f"k={k}, lambda={lam}, r={r}, unique radius/g={mp.nstr(2*x, 12)}, "
          f"roll angle={mp.nstr(angle, 8)}, aligned gain/g={mp.nstr(2*(x_A-x), 8)}")
    if check_noise:
        curvature = (k**2 - 1) / (4 * mp.sqrt(2))
        noise = (x_A - x) / 4
        width = mp.sqrt(2 * noise / curvature)

        def value_at(relative_angle):
            u = mp.sqrt(k**2 - 1) * mp.sin(relative_angle / 2)
            norm_squared = 1 + u**2
            offset = u * mp.sqrt(k**2 - norm_squared) / k

            def gap(difference):
                total = mp.sqrt(2 * norm_squared - difference**2)
                corner_value = (total - r) * (
                    1 + lam + lam * r * (total - difference * offset) / norm_squared
                )
                return total + difference - corner_value

            difference = mp.findroot(gap, mp.sqrt(2) * lam)
            return mp.sqrt(2 * norm_squared - difference**2) + difference

        endpoint = bisect_down(lambda a: 2 * (x + noise) - value_at(a),
                               angle, angle + 2 * width, count=96)
        ratio = (endpoint - angle) / width
        assert abs(ratio - 1) < mp.mpf("0.01")
        assert abs(value_at(endpoint) - 2 * (x + noise)) < mp.mpf("1e-44")
        print(f"  normalized noise={mp.nstr(noise, 8)}, "
              f"sublevel width/asymptotic width={mp.nstr(ratio, 9)}")


def check_minimizers(x, y, T, B, lam, r, panel):
    # Use units with w^2=1 and g=2 lambda r/k. The value of g cancels
    # from the half-differences, so d is represented in units of g.
    selected = (13, 22, 48, 82)
    tolerance = mp.mpf("1e-32")
    for parity in (-1, 1):
        for first, second in ((x, y), (y, x)):
            horizontal = (parity * first, second)
            corner = (parity, 1)
            perp = (-horizontal[1], horizontal[0])
            corner_projection = mp.fdot(corner, perp)
            assert corner_projection != 0
            offset = -mp.sign(corner_projection) * lam * r * B / T
            mean = tuple(lam * r / T * value + offset * transverse
                         for value, transverse in zip(horizontal, perp)) + (lam,)
            delta = (*horizontal, -r)
            for axial_sign in (1, -1):
                signed_mean = tuple(axial_sign * value for value in mean)
                signed_delta = tuple(axial_sign * value for value in delta)
                forward, paired = [], []
                for odd_row, left, right in zip(*panel):
                    odd = mp.fdot(odd_row, signed_delta)
                    even = 2 * (mp.fdot(left, signed_delta) * mp.fdot(right, signed_mean)
                                + mp.fdot(left, signed_mean) * mp.fdot(right, signed_delta))
                    forward.append(abs(odd + even))
                    paired.append(abs(odd) + abs(even))
                panels = (paired, forward) if axial_sign == 1 else (paired,)
                for values in panels:
                    assert abs(max(values[index - 1] for index in selected) - 2*x) < tolerance
                    assert abs(max(values[:87]) - 2*x) < tolerance
                    if parity == 1:
                        assert values[87] > 2*x + tolerance
                    else:
                        assert abs(max(values) - 2*x) < tolerance


if __name__ == "__main__":
    check_derivative_constants()
    directory = Path(__file__).parent
    observer = run_path(str(directory / "cubic-clock-fibre-off-section.py"))
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    with mp.workdps(70):
        panel = tuple([tuple(mp.mpf(float(value)) for value in row) for row in array]
                      for array in observer["native_panel"](hamilton))
        for k, lam, r in (
            ("1.00000001", "0.0625", "0.015625"),
            ("2", "0.0625", "0.015625"),
            ("1000000", "0.0625", "0.015625"),
            ("1.25", "0.02", "0.0001"),
        ):
            check_roots(mp.mpf(k), mp.mpf(lam), mp.mpf(r), panel)
        for k in ("1.00000001", "2", "1000000"):
            lam = mp.mpf("0.0025")
            check_roots(mp.mpf(k), lam, lam**2 / 4, panel, check_noise=True)
