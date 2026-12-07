"""Check separate trace errors with different centers on the two rolls."""

from pathlib import Path
from runpy import run_path

import mpmath as mp


def check(k, panel, optimal_roll):
    lam = mp.mpf("0.02")
    r = lam**2 / 4
    g = 2 * lam * r / k
    radii = ((k + 1) * g / 2, (k - 1) * g / 2)
    axial = (lam - r * g / 2, lam + r * g / 2)
    tol = mp.mpf("1e-60")

    def traces(route, angle):
        p = (radii[route] * mp.cos(angle), radii[route] * mp.sin(angle), axial[route])
        return [(mp.fdot(c, p) + 2 * mp.fdot(left, p) * mp.fdot(right, p)) / g
                for c, left, right in panel]

    def radius(first, second):
        return max(abs(a - b) for a, b in zip(first, second))

    def best_rolls(delta):
        u = mp.sqrt(k**2 - 1) * mp.sin(delta / 2)
        T = 1 + u**2
        offset = u * mp.sqrt(k**2 - T) / k

        def gap(y):
            h = mp.sqrt(2 * T - y**2)
            return h + y - (h - r) * (1 + lam + lam * r * (h - offset * y) / T)

        y = mp.findroot(gap, mp.sqrt(2) * lam)
        h = mp.sqrt(2 * T - y**2)
        direction = mp.pi - mp.atan2(h - y, h + y)
        options = []
        for signed in (-delta, delta):
            angle = direction - mp.arg(radii[0] - radii[1] * mp.expj(signed))
            options.append((angle, angle + signed))
        rolls = min(options, key=lambda pair: radius(traces(0, pair[0]), traces(1, pair[1])))
        assert abs(radius(traces(0, rolls[0]), traces(1, rolls[1])) - (h + y)) < tol
        return rolls, h + y

    _, optimal_angle, _ = optimal_roll(k, lam, r)
    optimum, optimal_radius = best_rolls(optimal_angle)
    for delta in (optimal_angle * 3 / 2, lam**2 / (4 * k)):
        center, target = best_rolls(delta)
        allowance = (target - optimal_radius) / 2
        assert allowance > 0

        def measured(route, angle):
            distance = abs(mp.atan2(mp.sin(angle - center[route]), mp.cos(angle - center[route])))
            bump = max(0, 1 - 4 * k * distance / allowance)
            sign = 1 - 2 * route
            one, two = traces(0, angle), traces(1, angle)
            return [raw + sign * allowance * (1 - 2 * bump) * min(1, max(-1, 2 * (a - b))) / 2
                    for raw, a, b in zip(traces(route, angle), one, two)]

        expected = target - allowance
        assert abs(radius(measured(0, center[0]), measured(1, center[1])) - expected) < tol
        assert abs(radius(measured(0, optimum[0]), measured(1, optimum[1])) - expected) < tol
        for shift in (delta / 8, -delta / 8, allowance / (8 * k), -allowance / (8 * k)):
            assert radius(traces(0, center[0] + shift), traces(1, center[1])) > target
            assert radius(traces(0, center[0]), traces(1, center[1] + shift)) > target
            assert radius(measured(0, center[0] + shift), measured(1, center[1])) >= expected - tol
            assert radius(measured(0, center[0]), measured(1, center[1] + shift)) >= expected - tol
        print(f"k={k}, target angle={mp.nstr(delta, 9)}, error/g={mp.nstr(allowance, 9)}")


if __name__ == "__main__":
    directory = Path(__file__).parent
    observer = run_path(str(directory / "cubic-clock-fibre-off-section.py"))
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    pole = run_path(str(directory / "cubic-clock-fibre-zero-transverse-pole.py"))
    with mp.workdps(75):
        forward = [tuple(tuple(mp.mpf(float(value)) for value in row) for row in channel)
                   for channel in zip(*observer["native_panel"](hamilton))]
        inverse = [(tuple(-value for value in c), left, right) for c, left, right in forward]
        for k in ("1.000001", "1.25", "2", "6", "10000"):
            for rows in (forward, forward + inverse):
                check(mp.mpf(k), rows, pole["optimal_relative_roll"])
