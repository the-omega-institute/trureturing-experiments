"""复算精确能标下的有限容差矩形及单图面积界。"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import product
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch


ROOT_PIN = "6389f53789bf6c134d7a56dc4dbccfd5ea3fc121"
DENSITY_PIN = "75cb57af384203e6bb8d91156af9b110bfa74736"
SCALE = 10**12
A0, B0 = Q("3.7e-10"), Q("5.6e-9")
EXTENSION = Q(201, 200)
INNER_PHASE = Q("9e-10")
CONTRACTION = Q("0.141")
AREA_LOWER, AREA_UPPER = Q("111.848"), Q("169.542")


def fixed_source(directory, name, digest):
    path = directory / (name + ".py")
    assert sha256(path.read_bytes()).hexdigest() == digest, path
    return run_path(str(path))


def rational(value):
    return Q(str(value.fmpq()))


def ticks(interval):
    return tuple(Q(x, SCALE) for x in interval)


def magnitude(interval):
    return max(map(abs, interval))


def det3(entries):
    a, b, c, d, e, f, g, h, i = entries
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def verify(sources):
    root = fixed_source(sources, "ch39-two-target-full-gauge-triple-reference-domain",
                        "4a7fbccb36c7f8bace54ac0e916edc65408f81eeb3a3fe51fa0921909d7fcea1")
    density = fixed_source(sources, "ch39-local-density-exact-energy-triple",
                           "7519b0cfbe6354ac0ac09cf0ed569bcb3706e32529c0d6c646e1c8635eeffaa6")
    arb, ctx = root["arb"], root["ctx"]
    second_rows = []

    def capture(gauge, row, w, profile, strength, rates):
        response = root["variations"](gauge, row, w, profile, strength, rates)
        if rates is not None:
            second_rows.append((tuple(row), response[0]))
        return response

    output = StringIO()
    with patch.dict(root["replay"].__globals__, variations=capture), redirect_stdout(output):
        root["replay"](sources)
    raw = output.getvalue().encode("ascii")
    published = density["replay"](raw)
    record = json.loads(raw)
    assert record["norm_upper_e12"] < CONTRACTION * SCALE
    assert len(second_rows) == 6 and second_rows[2][0] == root["COUPLING"]

    # 按原复算的顺序记录 F、G、B2 和三行预条件投影的第二组 w 响应。
    encode = density["encode"]
    with ctx.workprec(160):
        center = [arb(x).mid() for x in root["CENTER"]]
        box = [x + root["symmetric"](arb(r))
               for x, r in zip(center, root["RADII"], strict=True)]
        centers = list(map(Q, root["CENTER"]))
        radii = list(map(Q, root["RADII"]))
        for axis, c, r in zip(box, centers, radii, strict=True):
            for edge in (c-r, c+r):
                assert axis.contains(arb(edge.numerator)/edge.denominator)
        c3 = [[rational(arb(x).mid()) for x in row[2:]]
              for row in root["PRECONDITIONER"][2:]]
        second_w = [encode((rational(value.lower()), rational(value.upper())))
                    for _, value in second_rows]

    f, g, mismatch = [[ticks(interval) for interval in row] for row in record["jacobian_e12"][2:]]
    for i, (lo, hi) in enumerate(second_w[:2], 2):
        public_lo, public_hi = record["jacobian_e12"][i][0]
        assert public_lo <= lo <= hi <= public_hi, (lo, hi, public_lo, public_hi)
    p_radii = [r/2 for r in radii[2:]]
    widths = [EXTENSION*A0, 0, *p_radii]
    slack = []
    for c, r, bracket, width in zip(centers, radii, record["root_e12"], widths, strict=True):
        distance = max(abs(x-c) for x in ticks(bracket))
        slack.append(r-distance-width)
    assert min(slack) > 0
    for axis in box[2:]:
        assert 0 < rational(axis.lower()) < rational(axis.upper()) < 1

    defects = [[ticks(entry) for entry in row[2:]] for row in record["defect_e12"][2:]]
    block_norms = [
        sum(magnitude(entry)*r for entry, r in zip(row, p_radii, strict=True))/ri
        for row, ri in zip(defects, p_radii, strict=True)
    ]
    assert max(block_norms) < CONTRACTION

    w_bounds = [magnitude(f[0]), magnitude(g[0]), magnitude(ticks(second_w[2]))]
    unsigned = [sum(abs(c)*w for c, w in zip(row, w_bounds, strict=True)) for row in c3]
    signed = [magnitude(ticks(interval)) for interval in second_w[3:]]
    unsigned_load = [(w*Q("1e-10")+abs(row[2])*Q("2e-9"))/ri
                     for row, w, ri in zip(c3, unsigned, p_radii, strict=True)]
    extended_load = [EXTENSION*(w*A0+abs(row[2])*B0)/ri
                     for row, w, ri in zip(c3, signed, p_radii, strict=True)]
    assert max(unsigned_load) < 1-CONTRACTION
    assert max(extended_load) < 1-CONTRACTION

    # 行列式对九个独立条目分别仿射，在区间矩阵的顶点取极值。
    block = [(int(i == j)-hi, int(i == j)-lo)
             for i, row in enumerate(defects) for j, (lo, hi) in enumerate(row)]
    precond_det = det3([entry for row in c3 for entry in row])
    assert precond_det < 0
    determinants = [det3(corner)/precond_det for corner in product(*block)]
    h = min(determinants), max(determinants)
    m = density["det2"]((f[0], f[2]), (g[0], g[2]))
    assert m[1] < 0 and h[1] < 0
    assert encode(m) == published["gauge_det_w_t_e12"]
    public_h = ticks(published["mismatch_det_t_u_v_preconditioned_e12"])
    assert public_h[0] <= h[0] <= h[1] <= public_h[1]
    area = 4*m[1]/h[0], 4*m[0]/h[1]
    assert AREA_LOWER < area[0] <= area[1] < AREA_UPPER

    # 取从根到图内任一点的平均导数，用 Cramer 法界定投影的边界。
    fu, gu = (sum(map(magnitude, row[3:])) for row in (f, g))
    w_slope = (magnitude(g[2])*fu+magnitude(f[2])*gu)/abs(m[1])
    t_slope = (magnitude(g[0])*fu+magnitude(f[0])*gu)/abs(m[1])
    inverse_alpha_slope = (w_bounds[2]*w_slope + magnitude(mismatch[2])*t_slope
                           + sum(map(magnitude, mismatch[3:])))
    assert INNER_PHASE*w_slope < EXTENSION*A0
    assert INNER_PHASE*inverse_alpha_slope < EXTENSION*B0

    return {
        "root_commit": ROOT_PIN,
        "density_commit": DENSITY_PIN,
        "root_stdout_sha256": sha256(raw).hexdigest(),
        "targets": record["targets"],
        "first_reference": record["fixed_actual_reference"],
        "first_strength": record["fixed_strength"],
        "a0": str(A0), "b0": str(B0), "extension": str(EXTENSION),
        "p_radii": list(map(str, p_radii)),
        "trial_inclusion_slack": list(map(str, slack)),
        "inner_phase_half_width": str(INNER_PHASE),
        "B2_w_e12": second_w[2],
        "signed_second_preconditioned_w_e12": second_w[3:],
        "p_contraction_rows_upper_e12": [encode((0, q))[1] for q in block_norms],
        "unsigned_load_upper_e12": [encode((0, q))[1] for q in unsigned_load],
        "extended_load_upper_e12": [encode((0, q))[1] for q in extended_load],
        "gauge_det_w_t_e12": encode(m),
        "mismatch_det_t_u_v_e12": encode(h),
        "area_coefficient_e12": encode(area),
        "area_lower": str(AREA_LOWER), "area_upper": str(AREA_UPPER),
        "phase_to_w_t_A_abs_slope_upper_e12":
            [encode((0, x))[1] for x in (w_slope, t_slope, inverse_alpha_slope)],
    }


def main():
    if not __debug__:
        raise SystemExit("复算需要启用 Python 断言。")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.sources.resolve()), sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
