"""精确复算原生连续 Dirac 塔的规范迹、投影与平坦和乐见证。"""

import hashlib
import json
import runpy
from fractions import Fraction as F
from pathlib import Path


SOURCES = {
    "ch39-native-five-link-coupled-seven-weight-obstruction.py":
        "3cad83c388278e34ae55e1587b33777dfa7cf6966f3e9b0579dbf19db0838a55",
    "ch39-three-family-cartan-native-metric-discriminant.py":
        "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    "ch39-native-plaquette-finite-wilson-flavor-kinetic.py":
        "3cc48a317e085117412dc2f7b4e14677fdc3d8c959f162a70048426c8d707131",
}

# (d_3, d_2, 6Y) 与示例的普通 Yukawa 味符号。
FIELDS = {
    "Q": (3, 2, 1, 1),
    "u^c": (3, 1, -4, -1),
    "d^c": (3, 1, 2, -1),
    "L": (1, 2, -3, 1),
    "e^c": (1, 1, 6, -1),
    "N^c": (1, 1, 0, -1),
}
ONE = (1, 1, 1)


def project(vector):
    a1, a2, a3 = vector
    return a1 - a2, a2 - a3


def det2(first, second):
    return first[0] * second[1] - first[1] * second[0]


def check_gauge(determinant):
    traces, casimirs = {}, {}
    for name, (d3, d2, charge, _) in FIELDS.items():
        c1 = F(3, 5) * F(charge, 6) ** 2
        t2 = F(d3, 2) if d2 == 2 else F(0)
        t3 = F(d2, 2) if d3 == 3 else F(0)
        traces[name] = (d3 * d2 * c1, t2, t3)
        casimirs[name] = (c1, F(3, 4) * (d2 == 2), F(4, 3) * (d3 == 3))

    assert tuple(traces.values()) == (
        (F(1, 10), F(3, 2), 1), (F(4, 5), 0, F(1, 2)),
        (F(1, 5), 0, F(1, 2)), (F(3, 10), F(1, 2), 0),
        (F(3, 5), 0, 0), (0, 0, 0),
    )
    trace_10 = tuple(map(sum, zip(*(traces[name] for name in ("Q", "u^c", "e^c")))))
    trace_bar5 = tuple(map(sum, zip(traces["d^c"], traces["L"])))
    family = tuple(map(sum, zip(*traces.values())))
    assert trace_10 == (F(3, 2),) * 3 and trace_bar5 == (F(1, 2),) * 3
    assert family == (2, 2, 2) and project(family) == (0, 0)
    b_weyl = tuple(F(2, 3) * value for value in family)
    b_dirac = tuple(2 * value for value in b_weyl)
    assert b_weyl == (F(4, 3),) * 3 and b_dirac == (F(8, 3),) * 3

    names = tuple(FIELDS)[:-1]
    projected_traces = tuple(project(traces[name]) for name in names)
    assert tuple(2 * second for _, second in projected_traces) == (1, -1, -1, 1, 0)
    assert tuple((5 * first + 2 * second) / 3 for first, second in projected_traces) == (-2, 1, 0, 0, 1)
    splitting_minor = det2(project(traces["e^c"]), project(traces["L"]))
    assert splitting_minor == F(3, 10)

    adjoint = (0, 2, 3)
    matrix = tuple(
        tuple(
            2 * sum(traces[name][i] * casimirs[name][j] for name in names)
            + F(10, 3) * adjoint[i] * family[i] * (i == j)
            for j in range(3)
        )
        for i in range(3)
    )
    assert matrix == (
        (F(19, 15), F(3, 5), F(44, 15)),
        (F(1, 5), F(49, 3), 4),
        (F(11, 30), F(3, 2), F(76, 3)),
    )
    projected_matrix = tuple(zip(*(project(column) for column in zip(*matrix))))
    matrix_det = determinant(matrix)
    minor = det2(*projected_matrix)
    row_totals = tuple(map(sum, matrix))
    common_inverse_beta = tuple(-value for value in project(row_totals))
    assert matrix_det == F(111976, 225) and minor == F(66, 5)
    assert row_totals == (F(24, 5), F(308, 15), F(136, 5))
    assert common_inverse_beta == (F(236, 15), F(20, 3))
    first, second = common_inverse_beta
    assert first - 2 * second == F(12, 5)
    assert second - F(115, 333) * (first + second) == -F(356, 333)

    return {
        "dynkin_traces": traces,
        "T_10": trace_10,
        "T_bar5": trace_bar5,
        "b_weyl": b_weyl,
        "b_dirac": b_dirac,
        "projected_trace_minor_e_L": splitting_minor,
        "B_weyl": matrix,
        "det_B_weyl": matrix_det,
        "P_B_weyl": projected_matrix,
        "minor_P_B_weyl": minor,
        "minus_P_B_times_one": common_inverse_beta,
    }


def check_holonomy(native, metric, fluxes):
    apply, inverse = native["apply"], native["inverse"]
    null_cycle_phase = native["null_cycle_phase"]
    e3, e4 = (0, 0, 1, 0), (0, 0, 0, 1)
    v_cycle = (1, -1, 0, 0)
    quarter = F(1, 4)
    eta_u, eta_v = (0, 0, quarter, 0), (quarter, 0, 0, 0)
    gram = tuple(tuple(sum(a * b for a, b in zip(x, apply(metric, y)))
                       for y in (e3, e4)) for x in (e3, e4))
    dual_gram = inverse(gram)
    assert dual_gram == ((F(4, 3), F(1, 3)), (F(1, 3), F(4, 3)))
    assert sum(a * b for a, b in zip(v_cycle, apply(metric, v_cycle))) == 2
    # U(1) 中心线在第三坐标圆上的周数，定义表示 V,W 的指数为 -2,3。
    turns = F(1, 30)
    assert 3 * (-2) + 2 * 3 == 0
    assert tuple(FIELDS[name][2] for name in FIELDS) == (-2 + 3, -4, 2, -3, 6, 0)
    assert FIELDS["Q"][2] + FIELDS["u^c"][2] + 3 == 0
    assert FIELDS["Q"][2] + FIELDS["d^c"][2] - 3 == 0
    assert FIELDS["L"][2] + FIELDS["e^c"][2] - 3 == 0
    assert FIELDS["L"][2] + FIELDS["N^c"][2] + 3 == 0

    u_ground, u_turns = {}, {}
    for name, (_, _, charge, sign) in FIELDS.items():
        for flavor_sign in (-1, 1):
            for flux, eta, cycle in ((fluxes[0], eta_u, e3), (fluxes[1], eta_v, v_cycle)):
                twisted_flux = tuple(flavor_sign * value for value in flux)
                total = tuple(flavor_sign * a + charge * turns * b for a, b in zip(eta, e3))
                # 原证书返回遍历 16 种自旋结构后的最小距离。
                _, _, distance = null_cycle_phase(twisted_flux, total, cycle)
                assert distance > 0
                if cycle == v_cycle:
                    assert distance == quarter

        phase = sign * quarter + charge * turns
        # 非零第二整数动量的平方范数至少为 1。最小点在原点平移所得的格点。
        assert abs(phase) < F(1, 2)
        u_turns[name] = phase
        u_ground[name] = dual_gram[0][0] * phase**2
    assert tuple(u_ground.values()) == (F(289, 2700), F(529, 2700), F(121, 2700),
                                        F(3, 100), F(1, 300), F(1, 12))
    v_lower = quarter**2 / 2
    e_ground, l_ground = u_ground["e^c"], u_ground["L"]
    assert 0 < e_ground < l_ground < v_lower < min(u_ground[name] for name in ("Q", "u^c", "d^c", "N^c"))
    # 任意次小的 e^c / L 零方向动量，及磁振子激发，都高于这两个阈值。
    assert all(dual_gram[0][0] * (1 - abs(u_turns[name]))**2 > v_lower for name in ("e^c", "L"))
    assert v_lower < F(1, 4)  # 磁激发的归一化谱隙至少 sqrt(3)/pi > 1/4。

    return {
        "wilson_turns_on_E3": turns,
        "native_line_indices": (0, 0, 3),
        "spin_structures_with_kernel_3_0": 16,
        "u_character_periodic_spin": u_turns,
        "u_ground_D2_over_4_pi2": u_ground,
        "v_lower_D2_over_4_pi2": v_lower,
        "first_two_charged_mass_thresholds": ("e^c", "L"),
    }


def main():
    if not __debug__:
        raise SystemExit("请用启用 assert 的 Python 运行。")
    paths = {name: Path(__file__).with_name(name) for name in SOURCES}
    for name, path in paths.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCES[name]:
            raise ValueError(f"证书摘要不符：{name}")
    native = runpy.run_path(str(paths["ch39-three-family-cartan-native-metric-discriminant.py"]))
    seven = runpy.run_path(str(paths["ch39-native-five-link-coupled-seven-weight-obstruction.py"]))
    metric, inverse, star = seven["check_native_metric"](native)
    background = seven["check_counterexample"](native, metric, inverse, star)
    gauge = check_gauge(native["determinant"])
    holonomy = check_holonomy(native, metric, background["fluxes"])
    print(json.dumps({"gauge": gauge, "holonomy": holonomy}, default=str, sort_keys=True))


if __name__ == "__main__":
    main()
