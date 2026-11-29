"""空间每边两点时，对已标定最低极点的对数质量差给有限耦合证书。"""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

from flint import arb

variation = run_path(str(Path(__file__).with_name("ch39-shell-pole-mass-first-variation.py")))
previous = variation["previous"]
heights = variation["common"]["heights"]
coupling_limit = arb(1) / 40000


def log_mass_bounds(scale, grid, height):
    model = previous["model"]
    matrix, _ = model["density_kernel"](scale, height, grid)
    sites = 8 * matrix.nrows()
    spectrum = model["density_spectrum"](arb(0), scale, height, grid)
    slope, squared_mass = variation["first_variation"](scale, height, grid)
    mass = squared_mass.sqrt()
    assert mass > 1 and slope > 0
    next_gap = min(spectrum[1].sqrt() - mass, 2 * mass)
    vacuum_mean = sites / (4 * arb(5).sqrt())
    charged_mean = vacuum_mean + mass * slope
    vacuum_margin = mass - coupling_limit * vacuum_mean
    charged_margin = next_gap - coupling_limit * charged_mean
    assert vacuum_margin > 0 and charged_margin > 0
    vacuum_error = (3 * sites) / (80 * vacuum_margin)
    charged_error = (3 * sites + 7) / (80 * charged_margin)
    # 极点能量至少为自由质量，因此对数的 Lipschitz 系数至多为 1/mass。
    lower_error = charged_error / mass + slope**2 / 2
    upper_error = vacuum_error / mass
    return mass.log(), slope, lower_error, upper_error


def subtract(left, right):
    value, slope, down, up = left
    other, other_slope, other_down, other_up = right
    return value - other, slope - other_slope, down + other_up, up + other_down


def verify():
    data = {(scale, grid, height): log_mass_bounds(scale, grid, height)
            for scale, grids in zip((37257, 78597), previous["options"])
            for grid, height in product(grids, heights)}
    windows = []
    closer = [0] * 8
    three_height_errors = {limit: [] for limit in ("1e-5", "2.5e-5")}
    # 与全体积证书比较时，两壳和三个高度使用同一耦合。
    for small, large in product(*previous["options"]):
        ratios = {z: subtract(data[78597, large, z], data[37257, small, z])
                  for z in heights}
        for z in heights[1:]:
            gap, slope, down, up = subtract(ratios[z], ratios[35])
            assert not gap.contains(0) and not slope.contains(0)
            # 有限移动与斜率同号，且移动量小于原始偏差，排除越过标定值。
            leading = abs(slope)
            adverse = down if slope > 0 else up
            maximum = max(down, up)
            window = min(coupling_limit, leading / adverse,
                         abs(gap) / (leading + coupling_limit * maximum))
            windows.append(window.lower())
            closer[z - 36] += int(gap * slope < 0)
        for label, errors in three_height_errors.items():
            limit = arb(label)
            bounds = []
            for a, b in combinations((38, 41, 43), 2):
                if ratios[a][0] < ratios[b][0]:
                    a, b = b, a
                gap, slope, down, _ = subtract(ratios[a], ratios[b])
                assert gap > 0
                bounds.append(gap + min(arb(0), slope) * limit - down * limit**2)
            errors.append(max(v.lower() for v in bounds) / 2)
    assert closer == [9, 11, 2, 2, 6, 6, 8, 13]
    print("256项维持相对于零耦合的净变化方向的共同窗口下限", min(windows))
    print("各高度相对零耦合靠近的项数", closer)
    for limit, errors in three_height_errors.items():
        print("三高度共同耦合上界与最坏对数误差下界", limit, min(errors))
    assert min(windows) > arb("2.47e-12")
    assert min(three_height_errors["1e-5"]) > arb("1.56e-7")
    assert min(three_height_errors["2.5e-5"]) > arb("1.33e-7")


if __name__ == "__main__":
    verify()
