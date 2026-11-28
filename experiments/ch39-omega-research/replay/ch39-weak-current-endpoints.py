"""原十二钟边零模的局域带电弱流，经十九站静态传播的共轭奇响应。"""
from pathlib import Path
from runpy import run_path

from flint import acb, acb_mat, acb_poly, arb, ctx

ROOT = Path(__file__).resolve().parent
graph = run_path(str(ROOT / "ch39-three-ray-chiral-boundary.py"))
clock = run_path(str(ROOT / "ch39-clock-kernel-geometric-phase.py"))
adj = clock["adjoint"]


def currents(height):
    phases = graph["geo"]["phases"](height)
    relative = phases[724] * phases[804].conjugate()
    modes = []
    incidence = clock["incidence_at"](relative)
    for basis, v, w, _ in clock["character_data"]():
        mode = basis * (relative.conjugate() * v + w)
        mode /= (adj(mode) * mode)[0, 0].real.sqrt()
        assert clock["pole"]["zero"](adj(incidence) * mode)
        modes.append(mode)
    sources = {}
    for choice in (0, 724, 804):
        source = acb_mat(19, 3)
        for j, ((outer, inner), length) in enumerate(clock["edges"]):
            site = inner if length == choice else outer
            for k in range(3):
                source[site, k] += modes[k][j, 0].conjugate() * modes[(k + 1) % 3][j, 0]
        assert all(sum(source[i, k] for i in range(19)).contains(0) for k in range(3))
        sources[choice] = source
    return sources


def time_link_dilation():
    # 两个非对易 SU(2) 原边输运；以下 Hermitian 共轭、加减和 1/2 都是精确高斯有理运算。
    direct = acb_mat([[0, 1], [-1, 0]])
    detour = acb_mat([[acb(0, 1), 0], [0, acb(0, -1)]])
    eye = clock["identity"]
    assert direct * detour != detour * direct
    for other in (detour, -direct):
        mean = (direct + other) / 2
        diff = (direct - other) / 2
        extended = acb_mat([[mean[i % 2, j % 2] if i // 2 == j // 2 else diff[i % 2, j % 2]
                             for j in range(4)] for i in range(4)])
        assert adj(extended) * extended == eye(4)
        if other == -direct:
            assert mean == acb_mat(2, 2) and diff == direct


def verify():
    ctx.prec = 256
    time_link_dilation()
    projector = acb_mat([[arb(1) / 19 for _ in range(19)] for _ in range(19)])
    intervals = {2346312: (".8969543158", ".8969543160"),
                 2346314: (".8707669538", ".8707669541")}
    for index, (left, right) in intervals.items():
        height = acb.zeta_zero(index).imag
        sources = currents(height)
        propagator = (graph["laplacian"](0, height) + projector).inv()
        for choice, source in sources.items():
            exchange = adj(source) * propagator * source
            product = exchange[0, 1] * exchange[1, 2] * exchange[2, 0]
            assert abs(product) > 0
            normalized = product.imag / abs(product)
            if choice == 0:
                assert abs(normalized) < arb("1e-40")
                assert arb(".0048") < abs(exchange[0, 1]) < arb(".0050")
            else:
                observed = normalized if choice == 724 else -normalized
                assert arb(left) < observed < arb(right)
        center = (sources[724] + sources[804]) / 2
        bias = (sources[724] - sources[804]) / 2
        k0 = adj(center) * propagator * center
        k1 = adj(center) * propagator * bias + adj(bias) * propagator * center
        k2 = adj(bias) * propagator * bias
        cycle = acb_poly([1])
        for i, j in ((0, 1), (1, 2), (2, 0)):
            cycle *= acb_poly([k0[i, j], k1[i, j], k2[i, j]])
        coeff = [cycle[k].imag for k in range(7)]
        # |s|≤1。保留正的常数和二次导数项，对余下各项的一阶导数取绝对值界。
        error = sum(k * abs(coeff[k]) for k in (2, 4, 5, 6))
        assert coeff[3] > 0
        assert coeff[1] - error > arb("1.32e-8")
        assert coeff[1] + 3 * coeff[3] + error < arb("4.28e-8")
        assert abs(coeff[0]) < arb("1e-50")
        print(index, "724 头站的归一读数区间", left, right,
              "连续接入偏置的一、三次系数", coeff[1].str(10), coeff[3].str(10))


if __name__ == "__main__":
    verify()
