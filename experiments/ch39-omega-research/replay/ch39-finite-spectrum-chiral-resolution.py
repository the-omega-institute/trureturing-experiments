"""用整数与有理数复算有限频谱下的连续指标充分格距。"""

from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path
from runpy import run_path


DIRECTORY = Path(__file__).resolve().parent
FLOOR = 17
CEILING = 117
ACTION = 1290
DELTA = Fraction(1, 1000)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def sqrt_interval(value):
    scale = 10**6
    scaled = Fraction(value) * scale**2
    n = isqrt(scaled.numerator // scaled.denominator)
    low, high = Fraction(n, scale), Fraction(n + 1, scale)
    require(low**2 <= value < high**2, "平方根的有理夹逼")
    return low, high


def threshold(m, rho, reference_comass_sq, max_energy, tail=0):
    # η 是 (1-u²/4)^(-1/2) 从 0 到 δ 的积分。π 取 (3, 22/7)。
    eta_hi = DELTA / (1 - DELTA**2 / 4)
    root5_lo, root5_hi = sqrt_interval(5)
    denominator_lo = 1 - 2 * root5_hi * eta_hi / 3
    denominator_hi = 1 - 2 * root5_lo * DELTA / Fraction(22, 7)
    require(0 < denominator_lo < denominator_hi, "严格判据可除以正分母")
    ref_lo, ref_hi = sqrt_interval(reference_comass_sq)
    cap_lo, cap_hi = sqrt_interval(rho * (max_energy + tail))
    lo = 3 * (ref_lo + m**2 * cap_lo) / denominator_hi
    hi = 3 * (ref_hi + m**2 * cap_hi) / denominator_lo
    n = max(2, isqrt(hi.numerator // hi.denominator) + 1)
    require((n - 1)**2 < lo < hi < n**2, "当前区间须严格判定前后两档")
    thousandths = (lo * 1000, hi * 1000)
    outward = [
        thousandths[0].numerator // thousandths[0].denominator,
        -(-thousandths[1].numerator // thousandths[1].denominator),
    ]
    require((n - 1)**2 * 1000 < outward[0] <= outward[1] < n**2 * 1000,
            "展示区间仍严格分离两档")
    return {
        "threshold_for_N_squared_rational_interval": [str(lo), str(hi)],
        "outward_threshold_for_N_squared_in_thousandths": outward,
        "last_failing_N_squared": (n - 1)**2,
        "least_sufficient_N": n,
        "passing_N_squared": n**2,
        "vertices": n**4,
        "positive_marked_edges": 4 * n**4,
    }


def aliased(coefficients, m):
    return {k: value for k, value in coefficients.items() if all(a % m == 0 for a in k)}


def fejer(m):
    one_axis = {}
    for a, b in product(range(m), repeat=2):
        one_axis[a - b] = one_axis.get(a - b, Fraction(0)) + Fraction(1, m)
    coefficients = {k: one_axis[k[0]] * one_axis[k[1]] * one_axis[k[2]] * one_axis[k[3]]
                    for k in product(one_axis, repeat=4)}
    zero = (0,) * 4
    average = aliased(coefficients, m)
    peak = sum(coefficients.values())
    require(average == {zero: 1}, "Fejér 乘积的平移平均为一")
    require(peak == m**4 and len(coefficients) == (2 * m - 1)**4, "峰值与频谱")
    return {"nonzero_coefficients": len(coefficients), "average": 1, "peak_at_zero": int(peak)}


def matmul(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)


def commutator(a, b):
    return tuple(tuple(x - y for x, y in zip(row_a, row_b))
                 for row_a, row_b in zip(matmul(a, b), matmul(b, a)))


def trace(matrix):
    return sum(row[k] for k, row in enumerate(matrix))


def periodic_witness(wedge_sq):
    h = ((1, 0), (0, -1))
    j = ((0, 1), (1, 0))
    hj = commutator(h, j)
    double = commutator(j, hj)
    require(double == ((-4, 0), (0, 4)), "局部与周期见证的曲率和协变导数不交换")
    tr_j2 = trace(matmul(j, j))
    tr_k2 = -Fraction(trace(matmul(hj, hj)), 4)  # K=-i[H,J]/2
    require(trace(matmul(j, hj)) == 0 and tr_j2 == tr_k2 == 2, "Pauli 迹配对")
    q = 5
    cosine_sq = wedge_sq * tr_j2
    sine_sq = wedge_sq * tr_k2 / (2 * q)**2
    mean = (cosine_sq + sine_sq) / 2
    side = (cosine_sq - sine_sq) / 4
    modes = {(0, 0, 0, 0): mean, (2*q, 0, 0, 0): side, (-2*q, 0, 0, 0): side}
    require((mean, side) == (Fraction(303, 100), Fraction(297, 200)), "周期例的实际密度系数")
    tail2 = sum(map(abs, aliased(modes, 2).values())) - mean
    tail3 = sum(map(abs, aliased(modes, 3).values())) - mean
    require((tail2, tail3) == (Fraction(297, 100), 0), "混叠格与消混叠格")
    require(CEILING * 3 * (1 + Fraction(1, 4)) < ACTION, "所有 q≥1 的 t=1 都在作用预算内")
    return {
        "q": q,
        "amplitude": 1,
        "curvature_norm_factor_dx12_squared": str(wedge_sq),
        "complex_fourier_coefficients": [
            {"frequency": k, "coefficient": str(modes[k])} for k in sorted(modes)
        ],
        "alias_tail_m2": str(tail2),
        "alias_tail_m3": str(tail3),
        "canonical_real_double_commutator_on_rank_two_block": double,
        "index": 0,
        "t_squared_at_equal_action_bracket": [
            str(Fraction(ACTION, CEILING) / mean), str(Fraction(ACTION, FLOOR) / mean)
        ],
    }


def replay():
    model = run_path(str(DIRECTORY / "ch39-five-step-orientation-loop.py"))
    finite_links = run_path(str(DIRECTORY / "ch39-curvature-cap-link-index.py"))
    filtered = run_path(str(DIRECTORY / "ch39-filtered-action-chiral-budget.py"))["replay"]()
    frame = model["split_frame"](model["SHORT"], model["LONG"])
    metric = finite_links["gram_data"](frame)
    cap_sq = max(metric["two_form_comass_squared"])
    rho_su5 = Fraction(len(frame) - 1, len(frame))
    max_energy = Fraction(ACTION, FLOOR)
    require(
        filtered["uniform_weight_bounds"] == [FLOOR, CEILING]
        and filtered["reference_weighted_action"] == ACTION
        and metric["continuum_dirac_index"] == filtered["reference_index"] == 3
        and cap_sq == 15
        and metric["pair_cone_rms_coefficient_squared"] == "9/16"
        and rho_su5 == Fraction(4, 5),
        "固定输入的权、度量和指标",
    )
    rows = []
    for b in range(5):
        m = b + 1
        rows.append({
            "coordinate_bandwidth": b,
            "translate_grid": m,
            "density_terms_per_offset": m**4,
            "fejer": fejer(m),
            "general_bound": threshold(m, 1, cap_sq, max_energy),
            "su5_trace_zero_bound": threshold(m, rho_su5, cap_sq, max_energy),
        })
    require([r["general_bound"]["least_sufficient_N"] for r in rows] == [7, 11, 16, 21, 26],
            "一般帽等分数")
    require([r["su5_trace_zero_bound"]["least_sufficient_N"] for r in rows] == [6, 11, 15, 20, 25],
            "迹零帽等分数")

    reference_link_replays = []
    for label in ("su5_trace_zero_bound", "general_bound"):
        n = rows[0][label]["least_sufficient_N"]
        points, links = finite_links["reference_links"](frame, n)
        require(len(points) == n**4 and len(links) == 4*n**4, "包含周期接缝的完整正向边")
        for phases in links.values():
            first_four = [(Fraction(p, n**2) + Fraction(1, 2)) % 1 - Fraction(1, 2)
                          for p in phases[:4]]
            lifts = (*first_four, -sum(first_four))
            require(sum(lifts) == 0 and all((lift * n**2 - p) % n**2 == 0
                                           for lift, p in zip(lifts, phases)), "迹零实相位提升")
        reference_link_replays.append({
            "N": n, "vertices": len(points), "positive_marked_edges": len(links),
            "positive_seam_edges": sum(point[axis] == n - 1 for point, axis in links),
            "plaquettes_checked_by_pinned_formula": 6 * len(points),
            "trace_zero_phase_lifts_checked": len(links),
        })

    return {
        "reference": {
            "G": metric["G"],
            "det_G": metric["det_G"],
            "coordinate_unit_face_area_squared": metric["coordinate_unit_plaquette_area_squared"],
            "rms_coefficient_squared": metric["pair_cone_rms_coefficient_squared"],
            "curvature_comass_squared_in_turns": cap_sq,
            "pfaffians": metric["pfaffians"],
            "index": metric["continuum_dirac_index"],
            "filtered_action": ACTION,
        },
        "weighted_action_upper": ACTION,
        "plain_energy_upper": str(max_energy),
        "matrix_error": str(DELTA),
        "bandwidth_rows": rows,
        "reference_link_replays_at_constant_density_threshold": reference_link_replays,
        "periodic_nonsplit_trivial_bundle_witness": periodic_witness(
            Fraction(metric["cotangent_wedge_gram"][0][0])
        ),
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, ensure_ascii=False))
