"""用冻结满反馈输出和精确有理数复算局部坐标域及三次密度系数。"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor
from pathlib import Path


UPSTREAM = "ch39-unity-feedback-common-three-observables"
SOURCE_SHA256 = "39789c62f8059629be26b4721311aeb90190018f940c78b53373f2c8a314ae81"
OUTPUT_SHA256 = "0470ca31fecb807319e645620f5beee52e443bfbc84de987a85b2caba090cb34"
PRECONDITIONER_E3 = (
    (-8267, -8874, 13235),
    (-140587, -28772, 30651),
    (159240, 9534, 4793),
)
STATE_RADIUS = Fraction("8e-18")
HALF_LENGTH = Fraction("4e-18")
TRANSVERSE_RADIUS = Fraction("1e-20")


def linear_bounds(weights, intervals):
    products = [sorted((w * lo, w * hi))
                for w, (lo, hi) in zip(weights, intervals, strict=True)]
    return sum(lo for lo, _ in products), sum(hi for _, hi in products)


def replay(certificate):
    source = Path(__file__).with_name(UPSTREAM + ".py")
    assert sha256(source.read_bytes()).hexdigest() == SOURCE_SHA256, source
    raw = certificate.read_bytes()
    assert sha256(raw).hexdigest() == OUTPUT_SHA256, certificate
    lines = raw.splitlines()
    assert len(lines) == 4
    report = json.loads(lines[-1])
    assert report["format"] == UPSTREAM + "/v1" and report["certified"] is True
    assert report["targets"] == [99596, 4194321] and report["strengths"] == [1, 1]
    assert report["fixed_second_reference_first_phase"] == ".249598824182"
    local_radius = Fraction(report["local_phase_radius"])
    assert max(STATE_RADIUS, 2 * HALF_LENGTH) < local_radius
    for lo, hi in report["root_w_L_r1_r2_e18"][2:]:
        assert 10**18 * local_radius < lo <= hi < 10**18 * (1 - local_radius)

    # A = D_z F，z = (u_a,v_a,v_b)。b = ∂_(u_b) F。
    first, second = (entry["tangent_e12"] for entry in report["local_maps"])
    col_ub = [(-hi, -lo) for (lo, hi), _ in second]
    col_vb = [(-hi, -lo) for _, (lo, hi) in second]
    columns = ([row[0] for row in first], [row[1] for row in first], col_vb)
    defect_rows = []
    product_scale = 10**15
    for i, row in enumerate(PRECONDITIONER_E3):
        defect_row = []
        for j, column in enumerate(columns):
            lo, hi = linear_bounds(row, column)
            diagonal = (i == j) * product_scale
            defect_row.append(max(abs(diagonal - lo), abs(diagonal - hi)))
        defect_rows.append(sum(defect_row))
    defect_e15 = max(defect_rows)
    free_angle_e15 = max(abs(bound) for row in PRECONDITIONER_E3
                         for bound in linear_bounds(row, col_ub))
    preconditioner_e3 = max(sum(map(abs, row)) for row in PRECONDITIONER_E3)
    assert Fraction(defect_e15, product_scale) < Fraction("0.005")
    assert Fraction(free_angle_e15, product_scale) < Fraction("0.43")
    assert Fraction(preconditioner_e3, 1000) < 201

    # 扩至两倍输出砖，四维闭砖的六个面和两个端面都留在坐标域内。
    image_radius = (Fraction("0.005") * STATE_RADIUS
                    + Fraction("0.43") * (2 * HALF_LENGTH)
                    + 201 * (2 * TRANSVERSE_RADIUS))
    assert image_radius < STATE_RADIUS

    det_lo, det_hi = report["intersection_difference_minor_det_e12"]
    assert det_lo <= det_hi < 0
    numerator = 8 * (2 * HALF_LENGTH) * 10**12
    bounds = [floor(numerator / -det_lo * 10**17),
              ceil(numerator / -det_hi * 10**17)]
    assert 0 < bounds[0] <= bounds[1]
    return {
        "targets": report["targets"],
        "strengths": report["strengths"],
        "source_sha256": SOURCE_SHA256,
        "upstream_output_sha256": OUTPUT_SHA256,
        "state_radius": "8e-18",
        "u_b_half_length": "4e-18",
        "transverse_radius": "1e-20",
        "contraction_upper_e15": defect_e15,
        "preconditioned_u_b_derivative_upper_e15": free_angle_e15,
        "preconditioner_norm_e3": preconditioner_e3,
        "expanded_brick_image_radius_upper_e20": ceil(image_radius * 10**20),
        "minor_e12": [det_lo, det_hi],
        "C_bounds_e17": bounds,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("复算需要启用断言")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path, help="原满反馈程序的四行 JSONL")
    args = parser.parse_args()
    print(json.dumps(replay(args.certificate), sort_keys=True, separators=(",", ":")))
