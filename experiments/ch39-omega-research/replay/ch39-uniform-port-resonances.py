"""全图共用两种被动响应时，三个目标窗的锐范数与两个相邻窗的排除。"""
from pathlib import Path
from runpy import run_path

from flint import acb, arb


def folded_tangent(t):
    shifted = t + arb(".5")
    turns = shifted.floor().unique_fmpz()
    assert turns is not None
    angle = arb.pi() * (shifted - turns)
    assert 0 < angle < arb.pi()
    return (angle / 2).tan()


def branch_data(modes, t):
    _, singular = modes(t)
    beta = arb.pi() * (t + arb(".5"))
    # 在整个时间格上固定三个傅里叶标号，避免在奇异值交叉时重新排序。
    labels = [arb(0), *singular, *[-s for s in singular]]
    return beta.cos(), beta.sin(), labels


def response_ratio(t, reference, mass):
    # 每个正极点的 X(t)/X(reference) 位于 h=0 与 h=M 两端之间。
    return (reference / t).union((reference - mass) / (t - mass))


def frequency_window(modes, center, reference, mass, halfwidth):
    points = [center + halfwidth * (arb(k) / 8 - 1) for k in range(17)]
    # 整窗处在同一正切分支。折叠角正切递增，每一种非零被动响应递减。
    folded_tangent(points[0].union(points[-1]))

    def dark_coordinate(t):
        response = folded_tangent(t) / response_ratio(t, reference, mass)
        return response / (1 + response)

    dark = dark_coordinate(points[0]).union(dark_coordinate(points[-1]))
    bright = []
    for low, high in zip(points[:-1], points[1:], strict=True):
        t = low.union(high)
        bright.append((response_ratio(t, reference, mass), *branch_data(modes, t)))
    return bright, dark


def certify_empty(windows, numbers, bright_only=()):
    visits = 0
    deepest = 0

    def visit(left, bottom, width, depth):
        nonlocal visits, deepest
        visits += 1
        deepest = max(depth, deepest)
        u, v = left.union(left + width), bottom.union(bottom + width)
        base, both = (1 - u) * (1 - v), u * v
        one_p, one_d = u * (1 - v), (1 - u) * v

        for number in numbers:
            rows, dark = windows[number]
            if number not in bright_only and dark.overlaps(v):
                continue
            for ratio, cosine, sine, labels in rows:
                product = ratio**2 * both
                left_side = (base - product) * cosine + ratio * (one_p + one_d) * sine
                right_factor = base + product
                if any((left_side - right_factor * lam).contains(0) for lam in labels):
                    break
            else:
                return
        if depth >= 18:
            raise AssertionError(f"仍有未排除闭格 {u}, {v}")
        step = width / 2
        for x in (left, left + step):
            for y in (bottom, bottom + step):
                visit(x, y, step, depth + 1)

    visit(arb(0), arb(0), arb(1), 0)
    print("已排除", numbers, "限亮支", bright_only, "闭格数", visits, "最大深度", deepest)


def verify():
    root = Path(__file__).resolve().parent
    shell = run_path(str(root / "ch39-three-spoke-visible-spectrum.py"))
    mass = run_path(str(root / "ch39-finite-pole-clock-scattering.py"))["mass_bound"](shell)
    modes = run_path(str(root / "ch39-kirchhoff-circle-spectrum.py"))["circle_modes"]()
    centers = {n: acb.zeta_zero(n).imag for n in range(11429, 11434)}
    eps = arb(".005")
    windows = {n: frequency_window(modes, h, centers[11431], mass, eps)
               for n, h in centers.items()}
    target = (11430, 11431, 11432)
    certify_empty(windows, target, bright_only=(11432,))
    for neighbor in (11429, 11433):
        certify_empty(windows, (*target, neighbor))

    left = centers[11432] - eps
    g_d_sq = 2 * (left - mass) * folded_tangent(left)
    g_d = g_d_sq.sqrt()
    assert arb("286.16627858057033") < g_d < arb("286.16627858057035")
    g_p = arb("107.5")
    print("达到范数", g_d.str(22), "等幅增益", g_p)
    for n, label in ((11430, 4), (11431, 2)):
        residual = []
        for t in (centers[n] - eps, centers[n] + eps):
            x, y = g_p**2 / (2 * (t - mass)), g_d_sq / (2 * (t - mass))
            cosine, sine, labels = branch_data(modes, t)
            residual.append((1 - x*y)*cosine + (x + y)*sine - (1 + x*y)*labels[label])
        assert residual[0] * residual[1] < 0
        print(n, "固定分支两端残差", *(r.str(12) for r in residual))


if __name__ == "__main__":
    verify()
