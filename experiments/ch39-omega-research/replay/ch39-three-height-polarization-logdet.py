"""用原质量矩阵的行列式与两级迹，控制三高度极化在有限动量的误差。"""
from pathlib import Path
from runpy import run_path

from flint import acb_mat, arb, ctx

ROOT = Path(__file__).resolve().parent
three = run_path(str(ROOT / "ch39-three-height-heavy-dirac-trace.py"))
graph = run_path(str(ROOT / "ch39-three-ray-chiral-boundary.py"))
kernel = run_path(str(ROOT / "ch39-three-height-polarization-sign.py"))["subtracted_kernel"]


def verify():
    ctx.prec = 320
    heights, boundary, _, _, weights = three["three_height_weights"](graph)
    coefficients = [a - 2 * b for a, b in zip(three["A"], three["B"])]
    assert sum(coefficients) == 0
    interior = [i for i in range(19) if i not in boundary]
    p = arb(100_000)
    constants = [arb(0), arb(0)]
    readings = [arb(0), arb(0)]
    # 按带号权的正、负两部，分别累计一阶与二阶质量矩。
    moments = [[[arb(0), arb(0)] for _ in range(2)] for _ in range(2)]
    for height, weight in zip(heights, weights):
        traces = [[], []]
        for charge, coefficient in zip(three["CHARGES"], coefficients):
            original = graph["laplacian"](charge, height)
            rows = acb_mat([[original[i, j] for j in range(19)] for i in interior])
            heavy = rows * rows.conjugate().transpose()
            factor = weight * coefficient
            assert factor > 0 or factor < 0
            for model, mass in enumerate((original, heavy)):
                determinant = mass.det()
                assert determinant.imag.contains(0) and determinant.real > 0
                constants[model] += factor * determinant.real.log() / 6
                trace = mass.trace().real
                traces[model].append(trace)
                first_second = moments[model][int(factor < 0)]
                first_second[0] += abs(factor) * trace
                first_second[1] += abs(factor) * (mass * mass).trace().real
                eigenvalues = mass.eig(algorithm="rump")
                assert all(v.imag.contains(0) and v.real > 0 for v in eigenvalues)
                readings[model] -= factor * sum(kernel(v.real, p) for v in eigenvalues)
        # 正文用边权的模长解释两个迹为何在同一高度与场荷无关。
        assert all(all(trace.overlaps(group[0]) for trace in group) for group in traces)
    numeric_bounds = (
        ("十九站", "-.513798123", "-.513798121", ".00003174", "-.513798112", "-.513798111"),
        ("十六重", ".383446479", ".383446481", ".004338", ".383430415", ".383430416"),
    )
    for model, (label, *limits) in enumerate(numeric_bounds):
        deviations = []
        for first, second in moments[model]:
            deviations.append(second / p**2 * (arb(1) / 2 + (2 + p * first / second).log()))
        upper, lower = deviations
        difference = readings[model] - constants[model]
        assert -lower < difference < upper
        left, right, tolerance, reading_low, reading_high = map(arb, limits)
        assert left < constants[model] < right
        assert lower < tolerance and upper < tolerance
        assert reading_low < readings[model] < reading_high
        print(label, "行列式常数", constants[model].str(20), "误差界", lower.str(10), upper.str(10),
              "p=100000 的极化", readings[model].str(20))


if __name__ == "__main__":
    verify()
