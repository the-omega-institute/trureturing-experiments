"""固定满反馈，认证两枚实际参考的最早双钟命中及三元组差。"""
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb, arb, arb_mat, ctx
import numpy as np

HERE = Path(__file__).resolve().parent
STEM = "ch39-full-feedback-first-actual-reference-pair"
PINS = {
    "ch39-unity-feedback-common-three-observables.md":
        "821c9e84314e90013c2328427dd0a64e7e6194de637fe4f407e330a1e5768a70",
    "ch39-unity-feedback-common-three-observables.py":
        "39789c62f8059629be26b4721311aeb90190018f940c78b53373f2c8a314ae81",
    "ch39-first-actual-references-near-gauge-triple.py":
        "6c324e69475cee2380e72130f31bac2b8288aac5bf3bc849df48f240ed893fe0",
}
TARGETS = (99596, 4194321)
# 公版表中原钟周数的精确有理端点。搜索前固定双倍周数容差。
ROOT_PHASES = (
    (("0.269233339026339743", "0.269233339026339786"),
     ("0.376672235651405075", "0.376672235651405303")),
    (("0.249598824182", "0.249598824182"),
     ("0.375666465612949638", "0.375666465612949833")),
)
TOLERANCE_DENOMINATOR = 1000
HEIGHT_CAP = 2300000


def emit(record):
    print(json.dumps(record, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


def first_hit(old, frequencies, phase):
    nu1, nu2 = frequencies
    u, v = phase
    tolerance = arb(1)/TOLERANCE_DENOMINATOR
    ratio = nu2/nu1
    scale = old["HEIGHT_SCALE"]
    floor_int, ceil_int = old["floor_int"], old["ceil_int"]
    count = old["zero_count"]
    enclose = old["enclose_ticks"]
    assert tolerance < u < 1-tolerance and tolerance < v < 1-tolerance
    last = ceil_int((nu1*HEIGHT_CAP).upper())
    empty = 0
    for k in old["candidate_windings"](last, ratio, u, v, tolerance):
        second = ratio*(k+u)-v
        slack = (1+ratio)*tolerance
        ell_min = ceil_int((second-slack).lower())
        ell_max = floor_int((second+slack).upper())
        assert ell_max-ell_min <= 0
        for ell in range(ell_min, ell_max+1):
            starts = [(k+u-tolerance)/nu1, (ell+v-tolerance)/nu2]
            ends = [(k+u+tolerance)/nu1, (ell+v+tolerance)/nu2]
            left = max(t.lower() for t in starts)
            right = min(t.upper() for t in ends)
            if left > right:
                continue
            outer_ticks = [floor_int(left*scale)-1, ceil_int(right*scale)+1]
            outer = [arb(tick)/scale for tick in outer_ticks]
            assert 0 < outer[0] < outer[1]
            before, after = map(count, outer)
            if before == after:
                empty += 1
                continue
            inner_ticks = [ceil_int(max(t.upper() for t in starts)*scale)+1,
                           floor_int(min(t.lower() for t in ends)*scale)-1]
            inner = [arb(tick)/scale for tick in inner_ticks]
            assert outer[0] < inner[0] < inner[1] < outer[1] < HEIGHT_CAP
            assert before+1 == after
            assert [count(t) for t in inner] == [before, after]
            with ctx.workprec(192):
                zero = acb.zeta_zero(after)
                assert zero.real == arb(1)/2 and inner[0] < zero.imag < inner[1]
            errors = [nu1*zero.imag-k-u, nu2*zero.imag-ell-v]
            assert all(abs(error) < tolerance for error in errors)
            return zero.imag, {
                "ordinal": after, "windings": [k, ell],
                "empty_preceding_slabs": empty,
                "height_tick_denominator": scale,
                "outer_height_ticks": outer_ticks, "inner_height_ticks": inner_ticks,
                "strip_counts": [before, after],
                "height_e12": enclose(zero.imag, 10**12),
                "height_ticks_2^-100": enclose(zero.imag, 2**100),
                "doubled_phase_errors_e12": [enclose(x, 10**12) for x in errors],
                "earliest": True,
            }
    raise ArithmeticError("指定高度内没有通过认证的命中")


def certify_root(full, triple, paired, model, integrator, table, reference_levels, target_levels):
    gauge = model.gauge
    bounds, dot = full["bounds"], full["dot"]
    column, identity = full["column"], full["identity"]
    # 实际谱上的浮点流提出中心。所有存在性和误差界由后续 Arb 检验决定。
    proposal = model.raw["float_root"](gauge, model.point,
                                       np.array(integrator.mixing_ball.tolist(), dtype=complex),
                                       np.array(reference_levels, dtype=float),
                                       np.array(target_levels, dtype=float), 1)
    center = tuple(arb(str(x)).mid() for x in proposal["parameters"])
    assert all(axis.contains_interior(value) for axis, value in zip(gauge.window, center, strict=True))
    # 点积流和点变分给一次 Newton 修正。
    at = integrator.full_endpoint(table, *center, order=32)
    state = paired["ValidatedFlow"](integrator, table, (*center, arb(1)), degree=16).endpoint()
    jac = arb_mat([[(dot(row, [v.partials[k] for v in state])) for k in range(2)]
                   for row in gauge.rows])
    C = arb_mat([[v.mid() for v in row] for row in jac.tolist()]).inv()
    C = arb_mat([[v.mid() for v in row] for row in C.tolist()])
    assert not C.det().contains(0)
    correction = C*column([dot(row, at) for row in gauge.rows])
    center = tuple((x-delta).mid() for x, delta in zip(center, correction.entries(), strict=True))

    # 再用同一预条件矩阵修正一次，以便缩小变分盒、控制区间传播宽度。
    at = integrator.full_endpoint(table, *center, order=32)
    correction = C*column([dot(row, at) for row in gauge.rows])
    center = tuple((x-delta).mid() for x, delta in zip(center, correction.entries(), strict=True))

    radii = tuple(map(arb, ("1e-13", "2e-12")))
    box = tuple(x+full["symmetric"](r) for x, r in zip(center, radii, strict=True))
    assert all(axis.contains_interior(value) for axis, value in zip(gauge.window, box, strict=True))
    gap = triple["event_order"](gauge, table, *box)
    at = integrator.full_endpoint(table, *center, order=32)
    state = paired["ValidatedFlow"](integrator, table, (*box, arb(1)), degree=16).endpoint()
    jac = arb_mat([[dot(row, [v.partials[k] for v in state]) for k in range(2)]
                   for row in gauge.rows])
    assert not jac.det().contains(0)
    C = arb_mat([[v.mid() for v in row] for row in jac.tolist()]).inv()
    C = arb_mat([[v.mid() for v in row] for row in C.tolist()])
    assert not C.det().contains(0)
    defect = identity(2)-C*jac
    correction = C*column([dot(row, at) for row in gauge.rows])
    norm = max((sum(abs(v)*r for v, r in zip(row, radii, strict=True))/rad).upper()
               for row, rad in zip(defect.tolist(), radii, strict=True))

    def image(domain):
        return full["vector_image"](center, correction, defect, domain)

    mapped = image(box)
    assert norm < 1 and all(x.contains_interior(y) for x, y in zip(box, mapped, strict=True)), (
        "二维区间像未严格内含", str(norm), [str(v) for v in box],
        [str(v) for v in mapped], [str(v) for v in correction.entries()])
    root = box
    for _ in range(8):
        root = tuple(x.intersection(y) for x, y in zip(root, image(root), strict=True))
    inverse_alpha = at[1]+dot(state[1].partials[:2],
                              [x-y for x, y in zip(root, center, strict=True)])
    assert inverse_alpha > 0
    values = (*root, inverse_alpha, 1000*root[1].exp())
    return values, {
        "proposal": proposal["parameters"], "trial_w_L_e18": [bounds(x, 10**18) for x in box],
        "image_w_L_e18": [bounds(x, 10**18) for x in mapped],
        "point_residual_e18": [bounds(dot(row, at), 10**18) for row in gauge.rows],
        "jacobian_det_e12": bounds(jac.det()), "contraction_upper_e12": bounds(norm)[1],
        "event_gap_e12": bounds(gap), "threshold_count": 90,
        "w_L_c_e12": [bounds(x) for x in values[:3]],
        "Q_GeV": bounds(values[3], 1),
    }


def main():
    assert __debug__
    ctx.prec, ctx.threads = 160, 1
    for name, digest in PINS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    full = run_path(str(HERE/"ch39-unity-feedback-common-three-observables.py"))
    for name, digest in full["SOURCES"].items():
        assert sha256((HERE/name).read_bytes()).hexdigest() == digest, name
    old = run_path(str(HERE/"ch39-first-actual-references-near-gauge-triple.py"))
    theta = old["upstream"]["theta"]
    frequencies = [(theta(d)-theta(244))/arb.pi() for d in (724, 804)]
    actual = []
    for target, endpoints in zip(TARGETS, ROOT_PHASES, strict=True):
        phase = [2*arb(lo).union(arb(hi)) for lo, hi in endpoints]
        height, hit = first_hit(old, frequencies, phase)
        actual.append((height, hit))
        emit({"stage": "reference", "target": target, "tolerance_denominator": TOLERANCE_DENOMINATOR, **hit})

    triple = run_path(str(HERE/"ch39-two-target-full-gauge-triple-reference-domain.py"))
    paired = run_path(str(HERE/"ch39-actual-reference-common-scale-and-threshold.py"))
    forecast, model, seed, _, integrator, hashes = triple["load_public"](HERE)
    results = []
    for target, (reference_height, hit) in zip(TARGETS, actual, strict=True):
        target_height, target_certificate = triple["actual_zero"](seed, forecast, target)
        target_levels = paired["refined_spectra"](model, target_height, seed["spectra"])
        reference_levels = paired["refined_spectra"](model, reference_height, seed["spectra"])
        ref_logs, target_logs = map(triple["logarithms"], (reference_levels, target_levels))
        table, thresholds = model.raw["threshold_table"](model.gauge, ref_logs, target_logs)
        values, proof = certify_root(full, triple, paired, model, integrator, table,
                                     reference_levels, target_levels)
        results.append(values)
        emit({"stage": "actual_flow", "target": target, "reference": hit["ordinal"],
              "target_ordinal_certificate": target_certificate,
              "strength": 1, "thresholds": thresholds, **proof})
    differences = [a-b for a, b in zip(*results, strict=True)]
    assert all(not x.contains(0) for x in differences)
    emit({
        "format": STEM+"/v1", "certified": True, "targets": TARGETS,
        "references": [hit["ordinal"] for _, hit in actual], "strengths": [1, 1],
        "difference_a_minus_b_w_L_c_e12": [full["bounds"](x) for x in differences[:3]],
        "difference_a_minus_b_Q_GeV": full["bounds"](differences[3], 1),
        "sources_sha256": hashes | full["SOURCES"] | PINS,
    })


if __name__ == "__main__":
    main()
