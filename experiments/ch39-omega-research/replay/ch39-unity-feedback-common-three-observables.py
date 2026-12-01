"""固定满反馈的两个实际靶点：规范三元组横截相交与实际参考逼近。"""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

for variable in ("BLIS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
                 "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from flint import acb_mat, arb, arb_mat, ctx

STEM = "ch39-unity-feedback-common-three-observables"
SOURCES = {
    "ch39-two-target-full-gauge-triple-reference-domain.py":
        "4a7fbccb36c7f8bace54ac0e916edc65408f81eeb3a3fe51fa0921909d7fcea1",
    "ch39-actual-reference-common-scale-and-threshold.py":
        "b6ca59c22d1a58ae48e1093a58443cd04148951a685e4b324c99cd8c966a02f7",
    "ch39-actual-reference-paired-observables-at-triple.py":
        "51dae0ffb8fae932a0bff2ffedfc6bc625f0bb0c965c91879a060b9defcc001e",
    "ch39-dilated-zero-phase-independence.md":
        "0ce557a438eed6721e33bbbd47111fbff5c41fc5a6c737174e93345657d45bd2",
    "ch39-two-target-reference-existence-domain.md":
        "4b4da809d9fb8428e966967044abe6d10ca26e6ae67992f316adca17804877cc",
    "ch39-raw-mirror-gauge-density-at-99596.md":
        "46c9f4f83babe82dc215daf5a5dc104f6f266a9b0f4dd5bbc5cc4e9cd57b4171",
    "ch39-4194321-actual-joint-continuation.md":
        "11fc661d2b1728589f7b96215c68bdb9c49ab0f09cd938027cccd040679346fb",
}
# 浮点搜索提出锚点与预条件矩阵。第二参考的第一角固定为精确十进制有理数。
CENTER = ("-.4065942222714243017663539495231187458", "28.3499524141038827610219287846111263507",
          ".2692333390263406452605614753560876740", ".3766722356514073930157097043037138506",
          ".249598824182", ".3756664656129498550221035119257525538")
RADII = ("1e-15", "2e-14", "2e-14", "2e-14", "2e-14", "2e-14")
FREE = (0, 1, 2, 3, 5)
PRECONDITIONER = [
    (".23385802", "-.73486587", "-.29196539", ".73648610", ".18374028"),
    ("-3.45482000", "10.85628512", "3.70267839", "-9.37250886", "-2.71442313"),
    ("-.46072997", ".01960534", ".46070745", "-.01961698", "13.23495060"),
    ("-6.08613108", "12.43919331", "6.08606444", "-12.43929469", "30.65173540"),
    ("6.10056093", "-19.17015327", "-6.10057725", "19.17024534", "4.79315962"),
]
TARGETS = (99596, 4194321)
AXES = range(3)
SCALE = 10**12


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def symmetric(value):
    return arb(0, abs(value).upper())


def bounds(value, scale=SCALE):
    x = value*scale
    return [int(x.lower().floor().unique_fmpz()), int(x.upper().ceil().unique_fmpz())]


def encode(values):
    return [bounds(x) for x in values]


def identity(n):
    return arb_mat([[int(i == j) for j in range(n)] for i in range(n)])


def column(values):
    return arb_mat([[x] for x in values])


def norm_inf(matrix):
    return max(sum(abs(x).upper() for x in row).upper() for row in matrix.tolist())


def vector_image(center, correction, defect, box):
    offsets = column([x-y for x, y in zip(box, center, strict=True)])
    return tuple(a+b for a, b in zip(center, (defect*offsets-correction).entries(), strict=True))


def phase_flow_class(paired):
    """复用公版 Jet Taylor 系数和 Picard 检验，添加双钟阈值偏导。"""
    Jet = paired["Jet"]

    class PhaseFlow(paired["ValidatedFlow"]):
        def __init__(self, integrator, table, box, rates):
            super().__init__(integrator, table, (*box, arb(1)), degree=16)
            zeros = (arb(0),)*4
            self.initial = [
                Jet(v.value, zeros if isinstance(v.value, arb) else (acb_mat(3, 3),)*4)
                for v in self.initial
            ]
            self.length = Jet(box[1], (arb(0), arb(1), arb(0), arb(0)))
            w = box[0]
            shifts = self.gauge.flow["mass_shifts"](w)
            slopes = (0, 5/(1+5*w), -5/(1-5*w),
                      -1/(1-w)-4/(1+4*w), 0)
            events = []
            for q, row in enumerate(table):
                for j, mass in enumerate(row[:18]):
                    copies = 1 if j < 9 else 12
                    gradient = rates[q][j] if j < 9 else (arb(0), arb(0))
                    event = Jet(box[1]+mass+shifts[q],
                                (arb(slopes[q]), arb(1), *gradient))
                    events.append((event, q, copies))
            self.events = sorted(events, key=lambda event: event[0].value.mid())
            assert all(a[0].value < b[0].value for a, b in zip(self.events, self.events[1:]))
            self.d = [[Jet(v/(32*self.pi**3), zeros) for v in row]
                      for row in self.gauge.flow["sm"]["D"]]

        def endpoint(self):
            beta = list(self.gauge.b0)
            matrix = [list(row) for row in self.gauge.m0]
            state = self.initial
            time = Jet(arb(0), (arb(0),)*4)
            for end, q, copies in [*self.events, (self.length, 0, 0)]:
                total = end-time
                assert total.value > 0
                steps = max(1, int((total.value.upper()*8).ceil().unique_fmpz()))
                for _ in range(steps):
                    state = self.step(state, beta, matrix, total/steps)
                beta = [v+copies*b for v, b in zip(beta, self.gauge.b[q], strict=True)]
                matrix = [[v+copies*b for v, b in zip(row, add, strict=True)]
                          for row, add in zip(matrix, self.gauge.m[q], strict=True)]
                time = end
            return state[:3]

    return PhaseFlow


def replay(sources):
    ctx.prec, ctx.threads = 160, 1
    for file, expected in SOURCES.items():
        assert sha256((sources/file).read_bytes()).hexdigest() == expected, file
    triple = run_path(str(sources/"ch39-two-target-full-gauge-triple-reference-domain.py"))
    paired = run_path(str(sources/"ch39-actual-reference-common-scale-and-threshold.py"))
    refined = run_path(str(sources/"ch39-actual-reference-paired-observables-at-triple.py"))
    forecast, model, seed, _, integrator, hashes = triple["load_public"](sources)
    gauge = model.gauge
    logs, ordinals = {}, {}
    for number in TARGETS:
        height, ordinals[number] = triple["actual_zero"](seed, forecast, number)
        levels = paired["refined_spectra"](model, height, seed["spectra"])
        logs[number] = triple["logarithms"](levels)
    center = tuple(arb(x).mid() for x in CENTER)
    radii = tuple(map(arb, RADII))

    def spectrum(phase, gradient):
        arcs = model.arcs
        certify = arcs.certify_levels
        with patch.object(arcs, "certify_levels",
                          side_effect=lambda links, candidates: refined["refine_levels"](
                              arcs, certify, links, candidates)):
            return triple["reference_spectrum"](model, phase, gradient=gradient)

    rows = (*gauge.rows, (0, 1, 0))
    C = arb_mat([[arb(v).mid() for v in row] for row in PRECONDITIONER])
    assert not C.det().contains(0)

    # 高阶点流重定位中心。此修正只决定试探盒，并不承担证明。
    point_values = []
    for i, number in enumerate(TARGETS):
        reference, _ = spectrum(center[2+2*i:4+2*i], False)
        table, _ = model.raw["threshold_table"](gauge, reference, logs[number])
        endpoint = integrator.full_endpoint(table, *center[:2], order=32)
        point_values.append([dot(row, endpoint) for row in rows])
    a, b = point_values
    shift = (C*column([*a[:2], *b[:2], a[2]-b[2]])).entries()
    updated = list(center)
    for k, delta in zip(FREE, shift, strict=True):
        updated[k] = (center[k]-delta).mid()
    center = tuple(updated)
    full_box = tuple(x+symmetric(r) for x, r in zip(center, radii, strict=True))
    assert all(axis.contains_interior(x) for axis, x in zip(gauge.window, full_box[:2]))
    assert all(0 < x < arb(1)/2 for x in full_box[2:])

    PhaseFlow = phase_flow_class(paired)
    anchors, derivatives, gaps, thresholds = [], [], [], []
    for i, number in enumerate(TARGETS):
        phase_slice = slice(2+2*i, 4+2*i)
        reference, _ = spectrum(center[phase_slice], False)
        reference_box, rates = spectrum(full_box[phase_slice], True)
        table, _ = model.raw["threshold_table"](gauge, reference, logs[number])
        wide, record = model.raw["threshold_table"](gauge, reference_box, logs[number])
        thresholds.append(record)
        gaps.append(triple["event_order"](gauge, wide, *full_box[:2]))
        endpoint = integrator.full_endpoint(table, *center[:2], order=32)
        anchors.append([dot(row, endpoint) for row in rows])
        state = PhaseFlow(integrator, wide, full_box[:2], rates).endpoint()
        derivatives.append(arb_mat([[dot(row, [v.partials[k] for v in state])
                                     for k in range(4)] for row in rows]))
        print(json.dumps({"stage": "derivatives", "target": number,
                          "center_residual_and_alpha_e12": encode(anchors[-1]),
                          "derivative_e12": [encode(row) for row in derivatives[-1].tolist()],
                          "event_gap_e12": bounds(gaps[-1])}), flush=True)

    a, b = anchors
    da, db = [d.tolist() for d in derivatives]
    residual = [*a[:2], *b[:2], a[2]-b[2]]
    # 固定第二参考第一角，只用其余五个变量做方程组。
    jac = arb_mat([[*row, 0] for row in da[:2]]+
                  [[*row[:2], 0, 0, row[3]] for row in db[:2]]+
                  [[da[2][0]-db[2][0], da[2][1]-db[2][1],
                    da[2][2], da[2][3], -db[2][3]]])
    defect = identity(5)-C*jac
    chosen = tuple(center[k] for k in FREE)
    box = tuple(full_box[k] for k in FREE)
    chosen_radii = tuple(radii[k] for k in FREE)
    # 固定的相位是精确有理数。其 Arb 球与中点之差纳入锚点残差。
    fixed_phase_error = arb(CENTER[4])-center[4]
    residual = [residual[0], residual[1], residual[2]+db[0][2]*fixed_phase_error,
                residual[3]+db[1][2]*fixed_phase_error, residual[4]-db[2][2]*fixed_phase_error]
    correction = C*column(residual)
    image = vector_image(chosen, correction, defect, box)
    norm = max((sum(abs(v)*r for v, r in zip(row, chosen_radii, strict=True))/radius).upper()
               for row, radius in zip(defect.tolist(), chosen_radii, strict=True))
    print(json.dumps({"stage": "fixed_point", "image_e12": encode(image),
                      "box_e12": encode(box), "norm_e12": bounds(norm),
                      "correction_e18": [bounds(x, 10**18) for x in correction.entries()],
                      "defect_e12": [encode(row) for row in defect.tolist()]}), flush=True)
    assert norm < 1 and all(x.contains_interior(y) for x, y in zip(box, image, strict=True))
    root = box
    for _ in range(8):
        root = tuple(x.intersection(y) for x, y in zip(
            root, vector_image(chosen, correction, defect, root), strict=True))
    full_root = (*root[:4], arb(CENTER[4]), root[4])
    inverse_alpha = a[2]+dot(da[2], [x-y for x, y in zip(
        full_root[:4], center[:4], strict=True)])
    assert inverse_alpha > 0

    # 每组自身规范根的隐函数导数，和整个三元组面的秩。
    tangent, local_maps = [], []
    phase_radius = arb("1e-17")
    for i, (d, anchor) in enumerate(zip(derivatives, anchors, strict=True)):
        Dp = arb_mat([row[:2] for row in d.tolist()[:2]])
        Dr = arb_mat([row[2:] for row in d.tolist()[:2]])
        assert not Dp.det().contains(0)
        implicit = -Dp.solve(Dr)
        phase_det = Dr.det()/Dp.det()
        assert not phase_det.contains(0)
        c_tangent = arb_mat([d.tolist()[2][2:]])+arb_mat([d.tolist()[2][:2]])*implicit
        tangent.append(arb_mat(implicit.tolist()+c_tangent.tolist()))
        # 对根附近任意双钟变动，固定点像仍留在原 p 盒，
        # 从而在显式的局部相位邻域内可沿隐函数积分。
        phase_slice = slice(2+2*i, 4+2*i)
        phase_box = [x+symmetric(phase_radius) for x in full_root[phase_slice]]
        assert all(x.contains_interior(y) for x, y in zip(full_box[phase_slice], phase_box))
        P = arb_mat([[v.mid() for v in row] for row in Dp.tolist()]).inv()
        delta_r = column([x-y for x, y in zip(phase_box, center[phase_slice], strict=True)])
        image_p = vector_image(center[:2], P*(column(anchor[:2])+Dr*delta_r),
                               identity(2)-P*Dp, full_box[:2])
        assert all(x.contains_interior(y) for x, y in zip(full_box[:2], image_p))
        local_maps.append({"gauge_det_e12": bounds(Dp.det()),
                           "phase_to_w_L_det_e12": bounds(phase_det),
                           "p_image_e12": encode(image_p),
                           "tangent_e12": [encode(row) for row in tangent[-1].tolist()]})
    # 两面横截：单面秩二来自其 w,L 子式，差的三列子式非零。
    first, second = [t.tolist() for t in tangent]
    minor = arb_mat([[*row_a, -row_b[1]] for row_a, row_b in zip(first, second)])
    determinant = minor.det()
    assert not determinant.contains(0)
    lip = max(norm_inf(t) for t in tangent)
    ceil_lip = int(lip.ceil().unique_fmpz())+1
    assert lip < ceil_lip

    result = {
        "format": STEM+"/v1", "certified": True, "sources_sha256": hashes | SOURCES,
        "targets": TARGETS, "strengths": [1, 1], "actual_ordinal_certificates": ordinals,
        "trial_box_w_L_r1_r2_e12": encode(full_box), "root_w_L_r1_r2_e12": encode(full_root),
        "trial_box_w_L_r1_r2_e18": [bounds(v, 10**18) for v in full_box],
        "root_w_L_r1_r2_e18": [bounds(v, 10**18) for v in full_root],
        "common_inverse_alpha_e18": bounds(inverse_alpha, 10**18),
        "common_inverse_alpha_e12": bounds(inverse_alpha), "common_Q_GeV": bounds(1000*root[1].exp(), 1),
        "fixed_second_reference_first_phase": CENTER[4],
        "contraction_upper_e12": bounds(norm)[1], "derivative_determinant_e12": bounds(jac.det()),
        "local_maps": local_maps, "intersection_difference_minor_det_e12": bounds(determinant),
        "local_phase_radius": "1e-17", "local_R_lipschitz_supnorm": ceil_lip,
        "thresholds": thresholds, "ordered_event_gap_e12": encode(gaps),
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False), flush=True)


if __name__ == "__main__":
    assert __debug__
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=Path(__file__).resolve().parent)
    replay(parser.parse_args().sources.resolve())
